//! Recipes: small parametric programs that describe a part, its prior
//! features and one direct edit under test.
//!
//! A recipe serialises to JSON and is the unit of reproduction: the
//! generator turns `(family, seed, case index)` into a recipe, and every
//! later stage (the edit, its twin, shrinking, the repro bundle) reads only
//! the recipe.

use serde::{Deserialize, Serialize};

use crate::rng::SplitMix64;

/// A block with a vertical boss at or near a corner.
pub const BLOCK_BOSS: &str = "block-boss";

/// The `block-boss` recipes, read back from STEP before the edit.
///
/// The finished part is written to STEP and read back before the edit under
/// test, so the edit meets an imported body with no construction history or
/// journal, as a part from another CAD system would arrive.
pub const BLOCK_BOSS_STEP: &str = "block-boss-step";

/// Every family the generator knows.
pub const FAMILIES: [&str; 2] = [BLOCK_BOSS, BLOCK_BOSS_STEP];

/// Rungs on every edit ladder; the case index selects one.
pub const LADDER_LEN: usize = 6;

/// A part, its prior features and one edit under test.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Recipe {
    /// Part family (`block-boss` or `block-boss-step`).
    pub family: String,
    /// The block: `min` is its `(x, y)` corner, it stands on `z = 0`.
    pub block: Block,
    /// The boss: a vertical cylinder standing on `z = 0`.
    pub boss: Boss,
    /// When true, prior face offsets are applied to the part as direct face
    /// moves in feature order; when false they are folded into the block's
    /// construction and only the blends are applied after the fuse.
    pub history: bool,
    /// Prior features in application order.
    pub features: Vec<Feature>,
    /// The edit under test, applied last.
    pub edit: Edit,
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

/// A planar block face, named by its outward normal.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BlockFace {
    /// Outward normal `−x`.
    XMin,
    /// Outward normal `+x`.
    XMax,
    /// Outward normal `−y`.
    YMin,
    /// Outward normal `+y`.
    YMax,
    /// The block top, outward normal `+z`.
    ZMax,
}

impl BlockFace {
    /// Every movable block face (the bottom is shared with the boss).
    pub const ALL: [Self; 5] = [Self::XMin, Self::XMax, Self::YMin, Self::YMax, Self::ZMax];

    /// Outward unit normal.
    #[must_use]
    pub const fn normal(self) -> [f64; 3] {
        match self {
            Self::XMin => [-1.0, 0.0, 0.0],
            Self::XMax => [1.0, 0.0, 0.0],
            Self::YMin => [0.0, -1.0, 0.0],
            Self::YMax => [0.0, 1.0, 0.0],
            Self::ZMax => [0.0, 0.0, 1.0],
        }
    }

    /// Stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::XMin => "x_min",
            Self::XMax => "x_max",
            Self::YMin => "y_min",
            Self::YMax => "y_max",
            Self::ZMax => "z_max",
        }
    }
}

/// Which edges a blend feature rounds or chamfers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Target {
    /// Vertical concave edges where the boss wall meets the block's sides.
    BossSeams,
    /// The convex circle (or arc) bounding the boss top.
    BossTopRim,
    /// The concave arc where a boss taller than the block meets the block top.
    BossFootRing,
    /// The block's top edge on its `x_min` side.
    TopEdgeXMin,
    /// The block's top edge on its `x_max` side.
    TopEdgeXMax,
    /// The block's top edge on its `y_min` side.
    TopEdgeYMin,
    /// The block's top edge on its `y_max` side.
    TopEdgeYMax,
    /// All four top edges of the block.
    TopEdges,
}

impl Target {
    /// Stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::BossSeams => "boss_seams",
            Self::BossTopRim => "boss_top_rim",
            Self::BossFootRing => "boss_foot_ring",
            Self::TopEdgeXMin => "top_edge_x_min",
            Self::TopEdgeXMax => "top_edge_x_max",
            Self::TopEdgeYMin => "top_edge_y_min",
            Self::TopEdgeYMax => "top_edge_y_max",
            Self::TopEdges => "top_edges",
        }
    }

    /// The block sides whose top edges this target selects.
    #[must_use]
    pub fn top_sides(self) -> &'static [BlockFace] {
        match self {
            Self::TopEdgeXMin => &[BlockFace::XMin],
            Self::TopEdgeXMax => &[BlockFace::XMax],
            Self::TopEdgeYMin => &[BlockFace::YMin],
            Self::TopEdgeYMax => &[BlockFace::YMax],
            Self::TopEdges => &[
                BlockFace::XMin,
                BlockFace::XMax,
                BlockFace::YMin,
                BlockFace::YMax,
            ],
            Self::BossSeams | Self::BossTopRim | Self::BossFootRing => &[],
        }
    }
}

/// A prior feature.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
pub enum Feature {
    /// Move a block face along its outward normal (positive grows the block).
    Offset {
        /// The face.
        face: BlockFace,
        /// Signed distance along the outward normal.
        distance: f64,
    },
    /// Round the target's edges.
    Fillet {
        /// The edges.
        target: Target,
        /// Blend radius.
        radius: f64,
    },
    /// Chamfer the target's edges with equal setbacks.
    Chamfer {
        /// The edges.
        target: Target,
        /// Setback distance.
        distance: f64,
    },
}

/// The direct edit under test.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
pub enum Edit {
    /// Resize the boss wall to a new radius.
    BossRadius {
        /// New wall radius.
        value: f64,
    },
    /// Move a block face along its outward normal.
    MoveFace {
        /// The face.
        face: BlockFace,
        /// Signed distance along the outward normal.
        distance: f64,
    },
    /// Change the radius of a prior fillet feature.
    BlendRadius {
        /// Index into [`Recipe::features`]; must be a fillet.
        feature: usize,
        /// New blend radius.
        value: f64,
    },
}

impl Edit {
    /// Stable operation name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::BossRadius { .. } => "boss_radius",
            Self::MoveFace { .. } => "move_face",
            Self::BlendRadius { .. } => "blend_radius",
        }
    }
}

/// The part's parameters at one point in a recipe's sequence.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Params {
    /// Block `x` extent.
    pub x0: f64,
    /// Block `x` extent.
    pub x1: f64,
    /// Block `y` extent.
    pub y0: f64,
    /// Block `y` extent.
    pub y1: f64,
    /// Block top height.
    pub top: f64,
    /// Boss axis `x`.
    pub cx: f64,
    /// Boss axis `y`.
    pub cy: f64,
    /// Boss radius.
    pub r: f64,
    /// Boss top height.
    pub h: f64,
}

impl Params {
    /// The recipe's starting parameters, before any feature.
    #[must_use]
    pub const fn from_recipe(recipe: &Recipe) -> Self {
        Self {
            x0: recipe.block.min[0],
            x1: recipe.block.min[0] + recipe.block.size[0],
            y0: recipe.block.min[1],
            y1: recipe.block.min[1] + recipe.block.size[1],
            top: recipe.block.size[2],
            cx: recipe.boss.center[0],
            cy: recipe.boss.center[1],
            r: recipe.boss.radius,
            h: recipe.boss.height,
        }
    }

    /// Move one block face along its outward normal. A boss top flush with
    /// the block top is one face with it after the fuse, so it moves too.
    pub fn offset(&mut self, face: BlockFace, distance: f64) {
        if face == BlockFace::ZMax && same(self.h, self.top) {
            self.h += distance;
        }
        match face {
            BlockFace::XMin => self.x0 -= distance,
            BlockFace::XMax => self.x1 += distance,
            BlockFace::YMin => self.y0 -= distance,
            BlockFace::YMax => self.y1 += distance,
            BlockFace::ZMax => self.top += distance,
        }
    }

    /// The outward plane offset `normal · p` of a block face.
    #[must_use]
    pub const fn face_offset(&self, face: BlockFace) -> f64 {
        match face {
            BlockFace::XMin => -self.x0,
            BlockFace::XMax => self.x1,
            BlockFace::YMin => -self.y0,
            BlockFace::YMax => self.y1,
            BlockFace::ZMax => self.top,
        }
    }

    /// Diagonal of the part's bounding box.
    #[must_use]
    pub fn diagonal(&self) -> f64 {
        let lo = [
            self.x0.min(self.cx - self.r),
            self.y0.min(self.cy - self.r),
            0.0,
        ];
        let hi = [
            self.x1.max(self.cx + self.r),
            self.y1.max(self.cy + self.r),
            self.top.max(self.h),
        ];
        (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(hi[2] - lo[2])
    }

    /// Distance from the boss axis to the block's footprint rectangle
    /// (zero when the axis stands over the block).
    #[must_use]
    pub fn axis_to_footprint(&self) -> f64 {
        let dx = (self.x0 - self.cx).max(self.cx - self.x1).max(0.0);
        let dy = (self.y0 - self.cy).max(self.cy - self.y1).max(0.0);
        dx.hypot(dy)
    }

    /// Why no valid single solid has these parameters, if none does: a block
    /// or boss with no extent, or a boss detached from or only touching the
    /// block.
    ///
    /// Only proven impossibilities count, at [`IMPOSSIBLE_TOL`] (generated
    /// values sit on a 1/8 grid, so this separates rounding from geometry). A
    /// thin but positive block or a boss joined by a narrow neck is a valid
    /// solid: the twin tries to build it, and if the construction fails the
    /// case is inconclusive, never a proven limit.
    #[must_use]
    pub fn impossible(&self) -> Option<&'static str> {
        if self.x1 - self.x0 <= IMPOSSIBLE_TOL
            || self.y1 - self.y0 <= IMPOSSIBLE_TOL
            || self.top <= IMPOSSIBLE_TOL
        {
            return Some("block_collapsed");
        }
        if self.r <= IMPOSSIBLE_TOL || self.h <= IMPOSSIBLE_TOL {
            return Some("boss_collapsed");
        }
        let gap = self.axis_to_footprint();
        if gap > self.r + IMPOSSIBLE_TOL {
            return Some("boss_detached");
        }
        if gap >= self.r - IMPOSSIBLE_TOL {
            return Some("boss_touches_block");
        }
        None
    }
}

/// Tolerance of [`Params::impossible`]: far below the generator's 1/8 grid,
/// far above the rounding of its sums and square roots.
pub const IMPOSSIBLE_TOL: f64 = 1e-9;

/// One step of a recipe's evaluation order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Step {
    /// A prior face offset replayed as a direct face move.
    Offset {
        /// Index into [`Recipe::features`].
        feature: usize,
        /// The face.
        face: BlockFace,
        /// Signed distance.
        distance: f64,
    },
    /// A prior fillet or chamfer.
    Blend {
        /// Index into [`Recipe::features`].
        feature: usize,
        /// The edges.
        target: Target,
        /// Radius or setback.
        value: f64,
        /// Fillet (`true`) or chamfer.
        fillet: bool,
    },
    /// The edit under test.
    Edit(Edit),
}

impl Step {
    /// Stable operation name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Offset { .. } => "move_face",
            Self::Blend { fillet: true, .. } => "fillet",
            Self::Blend { fillet: false, .. } => "chamfer",
            Self::Edit(edit) => edit.name(),
        }
    }

    /// Whether this step is a direct edit (a face move, resize or blend
    /// radius change) rather than construction.
    #[must_use]
    pub const fn is_direct_edit(&self) -> bool {
        matches!(self, Self::Offset { .. } | Self::Edit(_))
    }
}

impl Recipe {
    /// The construction parameters and the steps applied after the fuse.
    ///
    /// Without history, prior offsets are folded into the construction; with
    /// it, each becomes a face move at its place in the sequence.
    #[must_use]
    pub fn plan(&self) -> (Params, Vec<Step>) {
        let mut params = Params::from_recipe(self);
        let mut steps = Vec::new();
        for (feature, item) in self.features.iter().enumerate() {
            match *item {
                Feature::Offset { face, distance } => {
                    if self.history {
                        steps.push(Step::Offset {
                            feature,
                            face,
                            distance,
                        });
                    } else {
                        params.offset(face, distance);
                    }
                }
                Feature::Fillet { target, radius } => steps.push(Step::Blend {
                    feature,
                    target,
                    value: radius,
                    fillet: true,
                }),
                Feature::Chamfer { target, distance } => steps.push(Step::Blend {
                    feature,
                    target,
                    value: distance,
                    fillet: false,
                }),
            }
        }
        steps.push(Step::Edit(self.edit));
        (params, steps)
    }

    /// The twin's parameters and blends after the first `upto` steps of
    /// [`Self::plan`]: every face offset and parameter change folded into
    /// the construction, then the blends in order, with an edited blend at
    /// its new radius.
    #[must_use]
    pub fn twin_state(&self, upto: usize) -> (Params, Vec<(Target, f64, bool)>) {
        let (mut params, steps) = self.plan();
        let mut blend_override = None;
        for step in steps.iter().take(upto) {
            match *step {
                Step::Offset { face, distance, .. } => params.offset(face, distance),
                Step::Edit(Edit::BossRadius { value }) => params.r = value,
                Step::Edit(Edit::MoveFace { face, distance }) => params.offset(face, distance),
                Step::Edit(Edit::BlendRadius { feature, value }) => {
                    blend_override = Some((feature, value));
                }
                Step::Blend { .. } => {}
            }
        }
        let blends = steps
            .iter()
            .take(upto)
            .filter_map(|step| match *step {
                Step::Blend {
                    feature,
                    target,
                    value,
                    fillet,
                } => {
                    let value = match blend_override {
                        Some((edited, new)) if edited == feature => new,
                        _ => value,
                    };
                    Some((target, value, fillet))
                }
                _ => None,
            })
            .collect();
        (params, blends)
    }

    /// Whether the finished part goes through STEP before the edit.
    #[must_use]
    pub fn through_step(&self) -> bool {
        self.family == BLOCK_BOSS_STEP
    }

    /// Structural problems that make the recipe unusable as written (not a
    /// geometric verdict): a blend-radius edit that names no fillet.
    #[must_use]
    pub fn structural_error(&self) -> Option<String> {
        if !FAMILIES.contains(&self.family.as_str()) {
            return Some(format!("unknown family {}", self.family));
        }
        if let Edit::BlendRadius { feature, .. } = self.edit
            && !matches!(self.features.get(feature), Some(Feature::Fillet { .. }))
        {
            return Some(format!(
                "blend_radius edit names feature {feature}, not a fillet"
            ));
        }
        None
    }
}

/// Equality of generated values, which are multiples of 1/8 and exact.
#[must_use]
pub fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9
}

fn quantize(value: f64, step: f64) -> f64 {
    (value / step).round() * step + 0.0
}

/// Where a boss wall of `radius` about inward offsets `(ox, oy)` from a
/// corner crosses the corner's two side planes within the block (so the fuse
/// has a vertical seam there). `span` is the block's extent along each side.
fn seams_exist(ox: f64, oy: f64, radius: f64, span: [f64; 2]) -> bool {
    let crosses = |offset: f64, other: f64, length: f64| {
        offset.abs() < radius - 1e-3 && {
            let half = radius.mul_add(radius, -offset * offset).sqrt();
            other + half > 1e-3 && other - half < length - 1e-3
        }
    };
    crosses(ox, oy, span[1]) || crosses(oy, ox, span[0])
}

/// Generate the recipe for `(seed, case)` of `family`.
///
/// Every family draws the same parts, features and edits as `block-boss`
/// for a seed, so the families differ only in what their name says.
///
/// # Errors
///
/// An unknown family.
pub fn generate_in(family: &str, seed: u64, case: usize) -> Result<Recipe, String> {
    let name = FAMILIES
        .iter()
        .find(|&&known| known == family)
        .ok_or_else(|| format!("unknown family {family}"))?;
    let mut recipe = generate(seed, case);
    (*name).clone_into(&mut recipe.family);
    Ok(recipe)
}

/// Generate the recipe for `(seed, case)` of the block-and-corner-boss family.
///
/// The seed fixes the part, its prior features and the edit kind; the case
/// index picks a rung of that edit's ladder.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn generate(seed: u64, case: usize) -> Recipe {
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
    let (cx, inward_x) = if corner_x_max {
        (x0 + sx - ox, BlockFace::XMax)
    } else {
        (x0 + ox, BlockFace::XMin)
    };
    let (cy, inward_y) = if corner_y_max {
        (y0 + sy - oy, BlockFace::YMax)
    } else {
        (y0 + oy, BlockFace::YMin)
    };
    let corner_faces = [inward_x, inward_y];
    let history = rng.chance(0.35);

    let mut features = Vec::new();
    let mut used = Vec::new();
    let count = rng.pick(&[0_usize, 0, 1, 1, 2, 2, 3]);
    let mut rim_radius = 0.0_f64;
    for _ in 0..count {
        let roll = rng.next_f64();
        if roll < 0.35 {
            let face = if rng.chance(0.5) {
                rng.pick(&corner_faces)
            } else {
                rng.pick(&BlockFace::ALL)
            };
            let length = match face {
                BlockFace::XMin | BlockFace::XMax => sx,
                BlockFace::YMin | BlockFace::YMax => sy,
                BlockFace::ZMax => sz,
            };
            let magnitude = quantize(rng.range(1.0, (0.15 * length).max(1.5)), 0.5).max(0.5);
            let distance = if rng.chance(0.5) {
                magnitude
            } else {
                -magnitude
            };
            features.push(Feature::Offset { face, distance });
            continue;
        }
        let fillet = roll < 0.8;
        // Blends the kernel cannot construct on the fresh part most of the
        // time never reach a direct edit (a baseline run of seeds 0..1000
        // refused 70–95 % of them), so they are not drawn: a rim or seam
        // blend on a boss lower than the block (its ends die into the side
        // faces), a rim blend on a boss level with it, and all four top
        // edges once the boss reaches the top.
        let mut targets = Vec::new();
        if h > sz {
            targets.push(Target::BossTopRim);
        }
        if h >= sz && seams_exist(ox, oy, r, [sx, sy]) {
            targets.push(Target::BossSeams);
        }
        if h > sz + 1.0 {
            targets.push(Target::BossFootRing);
        }
        let mut sides = vec![
            Target::TopEdgeXMin,
            Target::TopEdgeXMax,
            Target::TopEdgeYMin,
            Target::TopEdgeYMax,
        ];
        if h < sz {
            sides.push(Target::TopEdges);
        }
        targets.push(rng.pick(&sides));
        targets.retain(|target| !used.contains(target));
        if targets.is_empty() {
            continue;
        }
        let target = rng.pick(&targets);
        let cap = match target {
            Target::BossSeams => 0.3 * r.min(h.min(sz)),
            Target::BossTopRim if h > sz => 0.4 * r.min(h - sz),
            Target::BossTopRim => 0.3 * r.min(h),
            Target::BossFootRing => 0.4 * r.min(h - sz) - rim_radius,
            _ => 0.3 * sz.min(sx).min(sy),
        };
        let choices: &[f64] = if fillet {
            &[0.5, 1.0, 1.5, 2.0, 3.0]
        } else {
            &[0.5, 1.0, 1.5, 2.0]
        };
        let feasible: Vec<f64> = choices
            .iter()
            .copied()
            .filter(|&value| value <= cap)
            .filter(|&value| {
                // Fillet radii stay distinct, so a blend-radius edit can
                // tell its band from the others.
                !fillet
                    || !features.iter().any(
                        |feature| matches!(feature, Feature::Fillet { radius, .. } if same(*radius, value)),
                    )
            })
            .collect();
        if feasible.is_empty() {
            continue;
        }
        let value = rng.pick(&feasible);
        if matches!(target, Target::BossTopRim | Target::BossFootRing) {
            rim_radius += value;
        }
        used.push(target);
        features.push(if fillet {
            Feature::Fillet {
                target,
                radius: value,
            }
        } else {
            Feature::Chamfer {
                target,
                distance: value,
            }
        });
    }

    let fillets: Vec<usize> = features
        .iter()
        .enumerate()
        .filter(|(_, feature)| matches!(feature, Feature::Fillet { .. }))
        .map(|(index, _)| index)
        .collect();
    let roll = rng.next_f64();
    let rung = case % LADDER_LEN;
    let edit = if roll < 0.2 && !fillets.is_empty() {
        let feature = rng.pick(&fillets);
        let radius = match features[feature] {
            Feature::Fillet { radius, .. } => radius,
            _ => 1.0,
        };
        let factor = [0.5, 0.75, 0.9, 1.15, 1.4, 2.0][rung];
        let mut value = quantize(radius * factor, 0.125).max(0.125);
        if same(value, radius) {
            value += 0.125;
        }
        Edit::BlendRadius { feature, value }
    } else if roll < 0.6 {
        let factor = [0.6, 0.85, 0.95, 1.05, 1.2, 1.5][rung];
        let mut value = quantize(r * factor, 0.25).max(0.25);
        if same(value, r) {
            value += 0.25;
        }
        Edit::BossRadius { value }
    } else {
        let face = if rng.chance(0.5) {
            rng.pick(&corner_faces)
        } else {
            rng.pick(&BlockFace::ALL)
        };
        let length = match face {
            BlockFace::XMin | BlockFace::XMax => sx,
            BlockFace::YMin | BlockFace::YMax => sy,
            BlockFace::ZMax => sz,
        };
        let factor = [-0.3, -0.1, -0.02, 0.02, 0.1, 0.3][rung];
        let mut distance = quantize(length * factor, 0.25);
        if distance == 0.0 {
            distance = 0.25_f64.copysign(factor);
        }
        Edit::MoveFace { face, distance }
    };

    Recipe {
        family: BLOCK_BOSS.to_owned(),
        block: Block {
            min: [x0, y0],
            size: [sx, sy, sz],
        },
        boss: Boss {
            center: [cx, cy],
            radius: r,
            height: h,
        },
        history,
        features,
        edit,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;

    #[test]
    fn generation_is_deterministic_and_round_trips() {
        for seed in 0..200 {
            for case in 0..LADDER_LEN {
                let recipe = generate(seed, case);
                assert_eq!(recipe, generate(seed, case));
                assert!(recipe.structural_error().is_none(), "{seed}/{case}");
                let json = serde_json::to_string(&recipe).unwrap();
                let back: Recipe = serde_json::from_str(&json).unwrap();
                assert_eq!(back, recipe);
            }
        }
    }

    #[test]
    fn the_step_family_draws_the_block_boss_recipes() {
        for seed in 0..50 {
            for case in 0..LADDER_LEN {
                let plain = generate_in(BLOCK_BOSS, seed, case).unwrap();
                assert_eq!(plain, generate(seed, case));
                assert!(!plain.through_step());
                let step = generate_in(BLOCK_BOSS_STEP, seed, case).unwrap();
                assert!(step.through_step());
                assert!(step.structural_error().is_none(), "{seed}/{case}");
                assert_eq!(
                    Recipe {
                        family: BLOCK_BOSS.to_owned(),
                        ..step
                    },
                    plain
                );
            }
        }
        assert!(generate_in("block-boss-iges", 0, 0).is_err());
        let mut unknown = generate(0, 0);
        unknown.family = "block-boss-iges".to_owned();
        assert!(unknown.structural_error().is_some());
    }

    #[test]
    fn every_edit_kind_and_layout_appears() {
        let mut kinds = std::collections::BTreeSet::new();
        let (mut history, mut overhang, mut above, mut below, mut equal) = (0, 0, 0, 0, 0);
        for seed in 0..200 {
            let recipe = generate(seed, 0);
            kinds.insert(recipe.edit.name());
            history += usize::from(recipe.history);
            let params = Params::from_recipe(&recipe);
            overhang += usize::from(params.axis_to_footprint() > 0.0);
            above += usize::from(params.h > params.top);
            below += usize::from(params.h < params.top);
            equal += usize::from(same(params.h, params.top));
            assert!(params.impossible().is_none(), "seed {seed}: {params:?}");
        }
        assert_eq!(kinds.len(), 3, "{kinds:?}");
        for count in [history, overhang, above, below, equal] {
            assert!(count > 10, "{history} {overhang} {above} {below} {equal}");
        }
    }

    #[test]
    fn twin_state_folds_the_edit() {
        let mut recipe = generate(3, 2);
        recipe.history = true;
        recipe.features = vec![
            Feature::Offset {
                face: BlockFace::XMax,
                distance: 2.0,
            },
            Feature::Fillet {
                target: Target::TopEdges,
                radius: 1.0,
            },
        ];
        recipe.edit = Edit::BlendRadius {
            feature: 1,
            value: 2.0,
        };
        let (base, steps) = recipe.plan();
        assert_eq!(steps.len(), 3);
        let (before, blends_before) = recipe.twin_state(2);
        let (after, blends_after) = recipe.twin_state(3);
        assert!((before.x1 - base.x1 - 2.0).abs() < 1e-12);
        assert_eq!(before, after);
        assert_eq!(blends_before, vec![(Target::TopEdges, 1.0, true)]);
        assert_eq!(blends_after, vec![(Target::TopEdges, 2.0, true)]);
    }
}
