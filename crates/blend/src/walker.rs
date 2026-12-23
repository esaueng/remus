// Modified for Remus by Esau Engineering. See NOTICE for attribution.
// Walking engine infrastructure — used progressively as more blend paths are wired up.
#![allow(dead_code)]
//! Newton-Raphson walking engine.
//!
//! Traces the blend surface along a spine by solving a 4×4 constraint system
//! at each step using Newton-Raphson iteration with adaptive step control.
//!
//! The walker produces a sequence of [`CircSection`]s that can be assembled
//! into a NURBS surface via [`approximate_blend_surface`].

use remus_math::nurbs::surface::NurbsSurface;
use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;

use crate::BlendError;
use crate::blend_func::{BlendContext, BlendFunction, BlendParams};
use crate::section::CircSection;
use crate::spine::Spine;

/// Run the stable perpendicular-plane walker fixture repeatedly.
///
/// This is exposed only by the `bench-internals` feature so the Criterion
/// suite can measure actual continuation steps without making the walker's
/// implementation types part of the normal public API.
#[cfg(feature = "bench-internals")]
#[doc(hidden)]
pub fn benchmark_plane_pair_walk(repetitions: usize) -> Result<usize, BlendError> {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    struct BenchPlane {
        origin: Point3,
        u_dir: Vec3,
        v_dir: Vec3,
        normal: Vec3,
    }

    impl ParametricSurface for BenchPlane {
        fn evaluate(&self, u: f64, v: f64) -> Point3 {
            self.origin + self.u_dir * u + self.v_dir * v
        }

        fn normal(&self, _u: f64, _v: f64) -> Vec3 {
            self.normal
        }

        fn project_point(&self, point: Point3) -> (f64, f64) {
            let displacement = point - self.origin;
            (displacement.dot(self.u_dir), displacement.dot(self.v_dir))
        }

        fn partial_u(&self, _u: f64, _v: f64) -> Vec3 {
            self.u_dir
        }

        fn partial_v(&self, _u: f64, _v: f64) -> Vec3 {
            self.v_dir
        }
    }

    let plane_xy = BenchPlane {
        origin: Point3::new(0.0, 0.0, 0.0),
        u_dir: Vec3::new(1.0, 0.0, 0.0),
        v_dir: Vec3::new(0.0, 1.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let plane_yz = BenchPlane {
        origin: Point3::new(0.0, 0.0, 0.0),
        u_dir: Vec3::new(0.0, 1.0, 0.0),
        v_dir: Vec3::new(0.0, 0.0, 1.0),
        normal: Vec3::new(1.0, 0.0, 0.0),
    };

    let mut topology = Topology::new();
    let start_vertex = topology.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
    let end_vertex = topology.add_vertex(Vertex::new(Point3::new(0.0, 10.0, 0.0), 1e-7));
    let edge = topology.add_edge(Edge::new(start_vertex, end_vertex, EdgeCurve::Line));
    let spine = Spine::from_single_edge(&topology, edge)?;
    let blend = crate::blend_func::ConstRadBlend { radius: 1.0 };
    let walker = Walker::new(
        &blend,
        &plane_xy,
        &plane_yz,
        &spine,
        &topology,
        WalkerConfig::default(),
    );
    let start_params = walker.find_start(0.0)?;

    let mut sections = 0_usize;
    for _ in 0..repetitions {
        sections = sections.saturating_add(
            walker
                .walk(start_params, 0.0, spine.length())?
                .sections
                .len(),
        );
    }
    Ok(sections)
}

// ──────────────────────────── 4×4 linear solver ────────────────────────────

/// Solve a 4×4 linear system `Ax = b` using Gaussian elimination with partial
/// pivoting.
///
/// Returns `None` if the matrix is singular (pivot below `1e-30`).
#[must_use]
pub fn solve_4x4(a: &[[f64; 4]; 4], b: &[f64; 4]) -> Option<[f64; 4]> {
    let mut m = [[0.0_f64; 5]; 4];
    for i in 0..4 {
        for j in 0..4 {
            m[i][j] = a[i][j];
        }
        m[i][4] = b[i];
    }

    // Forward elimination with partial pivoting.
    for col in 0..4 {
        let mut max_abs = m[col][col].abs();
        let mut max_row = col;
        for row in (col + 1)..4 {
            let abs_val = m[row][col].abs();
            if abs_val > max_abs {
                max_abs = abs_val;
                max_row = row;
            }
        }

        if max_abs < 1e-30 {
            return None;
        }

        if max_row != col {
            m.swap(col, max_row);
        }

        let pivot = m[col][col];
        for row in (col + 1)..4 {
            let factor = m[row][col] / pivot;
            for j in col..5 {
                m[row][j] -= factor * m[col][j];
            }
        }
    }

    // Back substitution.
    let mut x = [0.0_f64; 4];
    for i in (0..4).rev() {
        let mut sum = m[i][4];
        for j in (i + 1)..4 {
            sum -= m[i][j] * x[j];
        }
        x[i] = sum / m[i][i];
    }

    Some(x)
}

// ──────────────────────────── WalkerConfig ────────────────────────────

/// Configuration for the walking engine.
#[derive(Debug, Clone, Copy)]
pub struct WalkerConfig {
    /// Convergence tolerance in 3D space.
    pub tol_3d: f64,
    /// Maximum Newton iterations per step.
    pub max_newton_iters: usize,
    /// Maximum step size as a fraction of total spine length.
    pub max_step_fraction: f64,
    /// Minimum step size before declaring failure.
    pub min_step: f64,
    /// Maximum number of walking steps.
    pub max_steps: usize,
}

impl Default for WalkerConfig {
    fn default() -> Self {
        Self {
            tol_3d: 1e-7,
            max_newton_iters: 20,
            max_step_fraction: 0.05,
            min_step: 1e-10,
            max_steps: 1000,
        }
    }
}

// ──────────────────────────── WalkResult ────────────────────────────

/// Result of a successful walk along the spine.
#[derive(Debug)]
pub struct WalkResult {
    /// Cross-sections collected during the walk.
    pub sections: Vec<CircSection>,
    /// Surface parameters at the walk endpoint.
    pub end_params: BlendParams,
}

/// `x` brought into the knot domain `(lo, hi)` of a closed direction, a
/// whole number of periods away.
fn wrap_period(x: f64, (lo, hi): (f64, f64)) -> f64 {
    let period = hi - lo;
    if period.is_nan() || period <= 0.0 || !x.is_finite() || (lo..=hi).contains(&x) {
        return x;
    }
    lo + (x - lo).rem_euclid(period)
}

/// `(u, v)` with each closed direction of a NURBS support wrapped into its
/// knot domain.
///
/// A NURBS surface clamps a parameter outside its knot domain, so a Newton
/// step across a closed surface's seam (a swept circle's tube, the
/// rolling-ball contact just past `u = 0`) would land on the clamped edge,
/// where the derivatives no longer follow the surface, and stall. The
/// surface is the same point set a period away, so the step continues on the
/// other side of the seam instead. Analytic supports are periodic in their
/// own trigonometry and open NURBS are left alone.
pub fn wrap_closed(surface: &dyn ParametricSurface, u: f64, v: f64) -> (f64, f64) {
    let Some(nurbs) = surface.as_nurbs() else {
        return (u, v);
    };
    let u = if nurbs.is_periodic_u() {
        wrap_period(u, nurbs.domain_u())
    } else {
        u
    };
    let v = if nurbs.is_periodic_v() {
        wrap_period(v, nurbs.domain_v())
    } else {
        v
    };
    (u, v)
}

// ──────────────────────────── Walker ────────────────────────────

/// Newton-Raphson walking engine that traces a blend surface along a spine.
///
/// At each step the walker solves a 4×4 nonlinear system to find surface
/// parameters `(u1, v1, u2, v2)` satisfying the blend constraints, then
/// advances along the spine with adaptive step control.
pub struct Walker<'a, F: BlendFunction> {
    /// The blend constraint function to solve.
    func: &'a F,
    /// First support surface.
    surf1: &'a dyn ParametricSurface,
    /// Second support surface.
    surf2: &'a dyn ParametricSurface,
    /// Spine (edge chain) to walk along.
    spine: &'a Spine,
    /// Topology arena for spine evaluation.
    topo: &'a Topology,
    /// Walker configuration.
    config: WalkerConfig,
}

impl<'a, F: BlendFunction> Walker<'a, F> {
    /// Create a new walker.
    #[must_use]
    pub fn new(
        func: &'a F,
        surf1: &'a dyn ParametricSurface,
        surf2: &'a dyn ParametricSurface,
        spine: &'a Spine,
        topo: &'a Topology,
        config: WalkerConfig,
    ) -> Self {
        Self {
            func,
            surf1,
            surf2,
            spine,
            topo,
            config,
        }
    }

    /// Build a [`BlendContext`] for the given spine parameter.
    fn make_context(&self, s: f64) -> Result<BlendContext, BlendError> {
        let guide_point = self.spine.evaluate(self.topo, s)?;
        let nplan = self.spine.tangent(self.topo, s)?;
        let t = if self.spine.length() > f64::EPSILON {
            s / self.spine.length()
        } else {
            0.0
        };
        // The law reads the station where `locate` puts it on the unmoved
        // spine (the same wrap, so the two never straddle the seam).
        let law_t = if self.spine.origin() > 0.0 && self.spine.length() > f64::EPSILON {
            self.spine.unrotated(s) / self.spine.length()
        } else {
            t
        };
        Ok(BlendContext {
            guide_point,
            nplan,
            t,
            law_t,
        })
    }

    /// Compute the L2 norm of a 4-element residual vector.
    fn residual_norm(f: &[f64; 4]) -> f64 {
        (f[0] * f[0] + f[1] * f[1] + f[2] * f[2] + f[3] * f[3]).sqrt()
    }

    /// Run Newton-Raphson iteration to convergence from an initial guess.
    ///
    /// Returns the converged parameters, or `None` if convergence fails.
    fn newton_solve(&self, initial: BlendParams, ctx: &BlendContext) -> Option<BlendParams> {
        let mut params = initial;

        for _iter in 0..self.config.max_newton_iters {
            let f = self.func.value(self.surf1, self.surf2, &params, ctx);
            if Self::residual_norm(&f) < self.config.tol_3d {
                return Some(params);
            }

            let j = self.func.jacobian(self.surf1, self.surf2, &params, ctx);
            let neg_f = [-f[0], -f[1], -f[2], -f[3]];
            let delta = solve_4x4(&j, &neg_f)?;

            params.u1 += delta[0];
            params.v1 += delta[1];
            params.u2 += delta[2];
            params.v2 += delta[3];
            (params.u1, params.v1) = wrap_closed(self.surf1, params.u1, params.v1);
            (params.u2, params.v2) = wrap_closed(self.surf2, params.u2, params.v2);
        }

        let f = self.func.value(self.surf1, self.surf2, &params, ctx);
        if Self::residual_norm(&f) < self.config.tol_3d {
            Some(params)
        } else {
            None
        }
    }

    /// Find initial blend parameters at spine parameter `s0`.
    ///
    /// Projects the guide point onto both surfaces to form an initial guess,
    /// then refines with Newton-Raphson.
    ///
    /// # Errors
    ///
    /// Returns [`BlendError::StartSolutionFailure`] if Newton iteration fails
    /// to converge.
    pub fn find_start(&self, s0: f64) -> Result<BlendParams, BlendError> {
        let ctx = self.make_context(s0)?;
        self.func.validate_context(&ctx)?;

        // Initial guess: project guide point onto both surfaces.
        let (u1, v1) = self.surf1.project_point(ctx.guide_point);
        let (u2, v2) = self.surf2.project_point(ctx.guide_point);

        let initial = BlendParams { u1, v1, u2, v2 };
        self.newton_solve(initial, &ctx)
            .ok_or_else(|| BlendError::StartSolutionFailure {
                edge: self.spine.edges()[0],
                t: ctx.t,
            })
    }

    /// Solve the blend at spine station `s` and return both the converged
    /// parameters and the resulting cross-section.
    ///
    /// `guess` seeds Newton from a previous station's solution (continuation),
    /// falling back to a fresh guide-point projection when `None`. Returns
    /// `None` if Newton fails to converge.
    pub(crate) fn solve_section(
        &self,
        s: f64,
        guess: Option<BlendParams>,
    ) -> Option<(BlendParams, CircSection)> {
        let ctx = self.make_context(s).ok()?;
        self.func.validate_context(&ctx).ok()?;
        let initial = guess.unwrap_or_else(|| {
            let (u1, v1) = self.surf1.project_point(ctx.guide_point);
            let (u2, v2) = self.surf2.project_point(ctx.guide_point);
            BlendParams { u1, v1, u2, v2 }
        });
        let params = self.newton_solve(initial, &ctx)?;
        let sec = self.func.section(self.surf1, self.surf2, &params, &ctx);
        Some((params, sec))
    }

    /// [`Self::solve_section`] with the converged parameters refined by up to
    /// three further Newton steps, each kept only while it lowers the
    /// residual.
    ///
    /// The walker's convergence gate accepts any residual under `tol_3d`,
    /// which leaves neighbouring stations with independent errors of that
    /// size. Resampling differentiates across stations, so it needs them
    /// converged to rounding instead.
    pub(crate) fn solve_section_polished(
        &self,
        s: f64,
        guess: Option<BlendParams>,
    ) -> Option<(BlendParams, CircSection)> {
        let ctx = self.make_context(s).ok()?;
        self.func.validate_context(&ctx).ok()?;
        let initial = guess.unwrap_or_else(|| {
            let (u1, v1) = self.surf1.project_point(ctx.guide_point);
            let (u2, v2) = self.surf2.project_point(ctx.guide_point);
            BlendParams { u1, v1, u2, v2 }
        });
        let mut params = self.newton_solve(initial, &ctx)?;
        let mut residual =
            Self::residual_norm(&self.func.value(self.surf1, self.surf2, &params, &ctx));
        for _ in 0..3 {
            let f = self.func.value(self.surf1, self.surf2, &params, &ctx);
            let j = self.func.jacobian(self.surf1, self.surf2, &params, &ctx);
            let Some(delta) = solve_4x4(&j, &[-f[0], -f[1], -f[2], -f[3]]) else {
                break;
            };
            let candidate = BlendParams {
                u1: params.u1 + delta[0],
                v1: params.v1 + delta[1],
                u2: params.u2 + delta[2],
                v2: params.v2 + delta[3],
            };
            let next =
                Self::residual_norm(&self.func.value(self.surf1, self.surf2, &candidate, &ctx));
            if next.partial_cmp(&residual) != Some(std::cmp::Ordering::Less) {
                break;
            }
            params = candidate;
            residual = next;
        }
        let sec = self.func.section(self.surf1, self.surf2, &params, &ctx);
        Some((params, sec))
    }

    /// The topology the spine is evaluated in.
    pub(crate) const fn topo(&self) -> &Topology {
        self.topo
    }

    /// The configuration this walker solves with.
    pub(crate) const fn config(&self) -> &WalkerConfig {
        &self.config
    }

    /// The spine this walker follows.
    pub(crate) const fn spine(&self) -> &Spine {
        self.spine
    }

    /// Walk the blend along the spine from `s_start` to `s_end`.
    ///
    /// Uses adaptive step control: starts with a large step, halves on Newton
    /// failure, increases by 1.5× on success.
    ///
    /// # Errors
    ///
    /// Returns [`BlendError::WalkingFailure`] if the step size shrinks below
    /// `min_step` or the step count exceeds `max_steps`.
    #[allow(clippy::too_many_lines)]
    pub fn walk(
        &self,
        start_params: BlendParams,
        s_start: f64,
        s_end: f64,
    ) -> Result<WalkResult, BlendError> {
        let span = (s_end - s_start).abs();
        let direction = if s_end >= s_start { 1.0 } else { -1.0 };
        let mut step = self.config.max_step_fraction * span;
        let mut s = s_start;
        let mut params = start_params;
        let mut sections = Vec::new();
        let mut step_count = 0_usize;

        let ctx0 = self.make_context(s)?;
        self.func.validate_context(&ctx0)?;
        let sec0 = self.func.section(self.surf1, self.surf2, &params, &ctx0);
        sections.push(sec0);

        // Previous params for linear extrapolation (predictor).
        let mut prev_params: Option<BlendParams> = None;
        let mut prev_s = s;

        #[allow(clippy::while_float)]
        while (s - s_end).abs() > self.config.min_step {
            // The operation's cooperative cancellation and step budget
            // (`governor`): a no-op outside a governed blend.
            crate::governor::charge_step()?;
            step_count += 1;
            if step_count > self.config.max_steps {
                let ctx = self.make_context(s)?;
                let f = self.func.value(self.surf1, self.surf2, &params, &ctx);
                return Err(BlendError::WalkingFailure {
                    edge: self.spine.edges()[0],
                    t: ctx.t,
                    residual: Self::residual_norm(&f),
                });
            }

            // Clamp step to not overshoot the end.
            let clamped_step = step.min((s_end - s).abs());
            let s_next = s + direction * clamped_step;
            let closes_loop =
                self.spine.is_closed() && (s_next - s_end).abs() <= self.config.min_step;

            // Predictor: linear extrapolation from last two solutions.
            let predicted = if closes_loop {
                // The geometric station is exactly the start again. Reusing
                // its solved parameters prevents periodic surfaces from
                // converging onto a nearby lifted branch and leaving a small
                // but topologically fatal gap in the closed contact curves.
                start_params
            } else if let Some(prev) = prev_params {
                let ds_old = s - prev_s;
                if ds_old.abs() > f64::EPSILON {
                    let ds_new = s_next - s;
                    let ratio = ds_new / ds_old;
                    BlendParams {
                        u1: params.u1 + ratio * (params.u1 - prev.u1),
                        v1: params.v1 + ratio * (params.v1 - prev.v1),
                        u2: params.u2 + ratio * (params.u2 - prev.u2),
                        v2: params.v2 + ratio * (params.v2 - prev.v2),
                    }
                } else {
                    params
                }
            } else {
                params
            };

            // Corrector: Newton at the new spine station. Periodic analytic
            // supports can cross a parameter seam between adjacent stations;
            // the extrapolated parameters then name the wrong lifted branch
            // even though projecting the new guide point gives a valid local
            // seed. Retry that independent seed before shrinking the geometric
            // step toward zero.
            let ctx_next = self.make_context(s_next)?;
            self.func.validate_context(&ctx_next)?;
            let converged = self.newton_solve(predicted, &ctx_next).or_else(|| {
                let (u1, v1) = self.surf1.project_point(ctx_next.guide_point);
                let (u2, v2) = self.surf2.project_point(ctx_next.guide_point);
                self.newton_solve(BlendParams { u1, v1, u2, v2 }, &ctx_next)
            });
            if let Some(converged) = converged {
                prev_params = Some(params);
                prev_s = s;
                params = converged;
                s = s_next;

                let mut sec = self
                    .func
                    .section(self.surf1, self.surf2, &params, &ctx_next);
                if closes_loop
                    && sections.first().is_some_and(|first| {
                        (first.radius - sec.radius).abs() <= self.config.tol_3d
                    })
                {
                    let station = sec.t;
                    sec = sections[0].clone();
                    sec.t = station;
                    params = start_params;
                }
                sections.push(sec);

                step = (step * 1.5).min(self.config.max_step_fraction * span);
            } else {
                step *= 0.5;
                if step < self.config.min_step {
                    let f = self.func.value(self.surf1, self.surf2, &params, &ctx_next);
                    return Err(BlendError::WalkingFailure {
                        edge: self.spine.edges()[0],
                        t: ctx_next.t,
                        residual: Self::residual_norm(&f),
                    });
                }
            }
        }

        Ok(WalkResult {
            sections,
            end_params: params,
        })
    }
}

/// A walker with its blend function erased: its spine, topology and
/// configuration, and the polished section solve.
///
/// Resampling a walk ([`crate::closed_walk`]) and building its band solve a
/// few dozen stations at most, each a Newton solve, so they reach the solve
/// through this trait and are compiled once for every blend function instead
/// of once per function. The walk itself stays monomorphic.
pub trait Stations {
    /// The spine the walker follows.
    fn spine(&self) -> &Spine;
    /// The topology the spine is evaluated in.
    fn topo(&self) -> &Topology;
    /// The configuration the walker solves with.
    fn config(&self) -> &WalkerConfig;
    /// [`Walker::solve_section_polished`].
    fn solve_section_polished(
        &self,
        s: f64,
        guess: Option<BlendParams>,
    ) -> Option<(BlendParams, CircSection)>;
}

impl<F: BlendFunction> Stations for Walker<'_, F> {
    fn spine(&self) -> &Spine {
        self.spine
    }

    fn topo(&self) -> &Topology {
        self.topo
    }

    fn config(&self) -> &WalkerConfig {
        &self.config
    }

    fn solve_section_polished(
        &self,
        s: f64,
        guess: Option<BlendParams>,
    ) -> Option<(BlendParams, CircSection)> {
        Walker::solve_section_polished(self, s, guess)
    }
}

// ──────────────────────── NURBS surface approximation ──────────────────────

/// Build a NURBS surface from a sequence of circular-arc cross-sections.
///
/// Each section becomes a rational quadratic arc in the U direction (degree 2,
/// 3 control points). The V direction interpolates through the sections with
/// degree `min(n-1, 3)` using a uniform knot vector.
///
/// # Errors
///
/// Returns [`BlendError::Math`] if the NURBS surface construction fails
/// (e.g., too few sections).
pub fn approximate_blend_surface(sections: &[CircSection]) -> Result<NurbsSurface, BlendError> {
    approximate_blend_surface_with_v_degree(sections, 3)
}

/// Build a section-interpolating walking surface for a segmented closed rim.
///
/// The contact edges for these rims are degree-1 NURBS through the same
/// stations. Keeping the surface degree linear in V makes both surface
/// boundaries exactly those stored contact curves.
pub fn approximate_blend_surface_linear_v(
    sections: &[CircSection],
) -> Result<NurbsSurface, BlendError> {
    approximate_blend_surface_with_v_degree(sections, 1)
}

fn approximate_blend_surface_with_v_degree(
    sections: &[CircSection],
    max_v_degree: usize,
) -> Result<NurbsSurface, BlendError> {
    let n = sections.len();
    if n < 2 {
        return Err(BlendError::Math(remus_math::MathError::EmptyInput));
    }

    // U direction: rational quadratic arc (degree 2, 3 control points).
    let degree_u = 2;
    let knots_u = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];

    // V direction: degree = min(n-1, 3).
    let degree_v = (n - 1).min(max_v_degree);
    let knots_v = build_uniform_knots(n, degree_v);

    // Build the control-point grid indexed `[row_u][col_v]`: U is the rational
    // quadratic arc (3 rows — start / apex / end), V interpolates through the
    // `n` sections (n columns). Each section contributes one column entry to
    // each arc row. Laying the grid out section-major would transpose U and V,
    // making `knots_u` (length 6) be validated against the section count — the
    // source of `InvalidKnotVector { expected: n+3, got: 6 }` for n != 3.
    let mut arc_start = Vec::with_capacity(n); // cp0 per section
    let mut arc_apex = Vec::with_capacity(n); // cp1 per section
    let mut arc_end = Vec::with_capacity(n); // cp2 per section
    let mut w_start = Vec::with_capacity(n);
    let mut w_apex = Vec::with_capacity(n);
    let mut w_end = Vec::with_capacity(n);

    for sec in sections {
        let (cp0, cp1, cp2, w_mid) = section_arc(sec);
        arc_start.push(cp0);
        arc_apex.push(cp1);
        arc_end.push(cp2);
        w_start.push(1.0);
        w_apex.push(w_mid);
        w_end.push(1.0);
    }

    let control_points = vec![arc_start, arc_apex, arc_end];
    let weights = vec![w_start, w_apex, w_end];

    let surf = NurbsSurface::new(
        degree_u,
        degree_v,
        knots_u,
        knots_v,
        control_points,
        weights,
    )?;

    Ok(surf)
}

/// A section's rational quadratic arc: start, apex and end control points
/// and the apex weight `cos(half_angle)`.
///
/// For the standard circular-arc representation (apex weight = cos θ), the
/// apex is the tangent intersection at distance r/cos θ from the center along
/// the chord-midpoint bisector. The chord midpoint M sits at distance r·cos θ
/// from the center, so
///   apex = center + (M − center) / cos²θ = center + (M − center) / w_mid²
/// Using 1/w_mid (instead of 1/w_mid²) places the apex on the arc and yields
/// a non-circular conic. Falls back to the chord midpoint when the arc
/// approaches a half-turn (cos θ → 0).
pub fn section_arc(sec: &CircSection) -> (Point3, Point3, Point3, f64) {
    let w_mid = sec.half_angle().cos();
    let cp0 = sec.p1;
    let cp2 = sec.p2;
    let midpoint = Point3::new(
        (cp0.x() + cp2.x()) * 0.5,
        (cp0.y() + cp2.y()) * 0.5,
        (cp0.z() + cp2.z()) * 0.5,
    );
    let cp1 = if w_mid.abs() > 1e-15 {
        let center_to_mid = Vec3::new(
            midpoint.x() - sec.center.x(),
            midpoint.y() - sec.center.y(),
            midpoint.z() - sec.center.z(),
        );
        let scale = 1.0 / (w_mid * w_mid);
        Point3::new(
            sec.center.x() + center_to_mid.x() * scale,
            sec.center.y() + center_to_mid.y() * scale,
            sec.center.z() + center_to_mid.z() * scale,
        )
    } else {
        midpoint
    };
    (cp0, cp1, cp2, w_mid)
}

/// Build a uniform clamped knot vector for `n` control points and `degree`.
fn build_uniform_knots(n: usize, degree: usize) -> Vec<f64> {
    // Clamped knot vector: degree+1 zeros, internal knots, degree+1 ones.
    let num_knots = n + degree + 1;
    let mut knots = Vec::with_capacity(num_knots);

    knots.extend(std::iter::repeat_n(0.0, degree + 1));

    let num_internal = num_knots.saturating_sub(2 * (degree + 1));
    for i in 1..=num_internal {
        #[allow(clippy::cast_precision_loss)]
        let val = i as f64 / (num_internal + 1) as f64;
        knots.push(val);
    }

    knots.extend(std::iter::repeat_n(1.0, degree + 1));

    knots
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use crate::blend_func::{ConstRadBlend, EvolRadBlend};
    use crate::radius_law::RadiusLaw;
    use remus_math::traits::ParametricSurface;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    struct TestPlane {
        origin: Point3,
        u_dir: Vec3,
        v_dir: Vec3,
        norm: Vec3,
    }

    impl ParametricSurface for TestPlane {
        fn evaluate(&self, u: f64, v: f64) -> Point3 {
            Point3::new(
                self.origin.x() + u * self.u_dir.x() + v * self.v_dir.x(),
                self.origin.y() + u * self.u_dir.y() + v * self.v_dir.y(),
                self.origin.z() + u * self.u_dir.z() + v * self.v_dir.z(),
            )
        }

        fn normal(&self, _u: f64, _v: f64) -> Vec3 {
            self.norm
        }

        fn project_point(&self, point: Point3) -> (f64, f64) {
            let d = point - self.origin;
            let dv = Vec3::new(d.x(), d.y(), d.z());
            (dv.dot(self.u_dir), dv.dot(self.v_dir))
        }

        fn partial_u(&self, _u: f64, _v: f64) -> Vec3 {
            self.u_dir
        }

        fn partial_v(&self, _u: f64, _v: f64) -> Vec3 {
            self.v_dir
        }
    }

    fn make_perpendicular_planes() -> (TestPlane, TestPlane) {
        // XY plane (z=0, normal +Z) and XZ plane (y=0, normal +Y)
        let plane1 = TestPlane {
            origin: Point3::new(0.0, 0.0, 0.0),
            u_dir: Vec3::new(1.0, 0.0, 0.0),
            v_dir: Vec3::new(0.0, 1.0, 0.0),
            norm: Vec3::new(0.0, 0.0, 1.0),
        };
        let plane2 = TestPlane {
            origin: Point3::new(0.0, 0.0, 0.0),
            u_dir: Vec3::new(0.0, 1.0, 0.0),
            v_dir: Vec3::new(0.0, 0.0, 1.0),
            norm: Vec3::new(1.0, 0.0, 0.0),
        };
        (plane1, plane2)
    }

    fn make_line_edge(topo: &mut Topology, a: Point3, b: Point3) -> remus_topology::edge::EdgeId {
        let v0 = topo.add_vertex(Vertex::new(a, 1e-7));
        let v1 = topo.add_vertex(Vertex::new(b, 1e-7));
        topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line))
    }

    #[test]
    fn solve_4x4_identity() {
        let a = [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ];
        let b = [1.0, 2.0, 3.0, 4.0];
        let x = solve_4x4(&a, &b).unwrap();
        for i in 0..4 {
            assert!(
                (x[i] - b[i]).abs() < 1e-12,
                "x[{i}] = {}, expected {}",
                x[i],
                b[i]
            );
        }
    }

    #[test]
    fn solve_4x4_known_system() {
        // A * [1, 2, 3, 4]^T = b
        let a = [
            [2.0, 1.0, -1.0, 3.0],
            [1.0, 3.0, 2.0, -1.0],
            [-1.0, 2.0, 4.0, 1.0],
            [3.0, -1.0, 1.0, 2.0],
        ];
        let x_exact = [1.0, 2.0, 3.0, 4.0];
        let mut b = [0.0; 4];
        for i in 0..4 {
            for j in 0..4 {
                b[i] += a[i][j] * x_exact[j];
            }
        }
        let x = solve_4x4(&a, &b).unwrap();
        for i in 0..4 {
            assert!(
                (x[i] - x_exact[i]).abs() < 1e-10,
                "x[{i}] = {}, expected {}",
                x[i],
                x_exact[i]
            );
        }
    }

    #[test]
    fn solve_4x4_singular_returns_none() {
        // Row 2 = Row 0, so matrix is singular.
        let a = [
            [1.0, 2.0, 3.0, 4.0],
            [0.0, 1.0, 0.0, 0.0],
            [1.0, 2.0, 3.0, 4.0],
            [0.0, 0.0, 0.0, 1.0],
        ];
        let b = [1.0, 1.0, 1.0, 1.0];
        assert!(solve_4x4(&a, &b).is_none());
    }

    #[test]
    fn find_start_converges_for_perpendicular_planes() {
        let (p1, p2) = make_perpendicular_planes();
        let mut topo = Topology::new();
        // Edge along Y axis (the intersection line of the two planes).
        let eid = make_line_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        );
        let spine = Spine::from_single_edge(&topo, eid).unwrap();
        let blend = ConstRadBlend { radius: 1.0 };
        let config = WalkerConfig::default();

        let walker = Walker::new(&blend, &p1, &p2, &spine, &topo, config);
        let params = walker.find_start(5.0).unwrap();

        // Verify: the solution points should lie on the two planes.
        let pt1 = p1.evaluate(params.u1, params.v1);
        let pt2 = p2.evaluate(params.u2, params.v2);

        // Both points should be at distance `radius` from the ball center.
        let ctx = walker.make_context(5.0).unwrap();
        let sec = blend.section(&p1, &p2, &params, &ctx);
        let d1 = (pt1 - sec.center).length();
        let d2 = (pt2 - sec.center).length();
        assert!((d1 - 1.0).abs() < 1e-5, "d1 = {d1}, expected 1.0");
        assert!((d2 - 1.0).abs() < 1e-5, "d2 = {d2}, expected 1.0");
    }

    #[test]
    fn walk_straight_edge_uniform_sections() {
        let (p1, p2) = make_perpendicular_planes();
        let mut topo = Topology::new();
        let eid = make_line_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        );
        let spine = Spine::from_single_edge(&topo, eid).unwrap();
        let blend = ConstRadBlend { radius: 1.0 };
        let config = WalkerConfig::default();

        let walker = Walker::new(&blend, &p1, &p2, &spine, &topo, config);
        let start = walker.find_start(0.0).unwrap();
        let result = walker.walk(start, 0.0, 10.0).unwrap();

        // Should have at least a few sections.
        assert!(
            result.sections.len() >= 3,
            "expected >=3 sections, got {}",
            result.sections.len()
        );

        // All sections should have the same radius (constant-radius blend).
        for sec in &result.sections {
            assert!(
                (sec.radius - 1.0).abs() < 0.1,
                "section radius = {}, expected ~1.0",
                sec.radius
            );
        }

        // Sections should span the spine (first near y=0, last near y=10).
        let first_y = result.sections[0].p1.y();
        let last_y = result.sections.last().unwrap().p1.y();
        assert!(first_y < 1.0, "first section y = {first_y}");
        assert!(last_y > 9.0, "last section y = {last_y}");
    }

    fn assert_plane_pair_section_invariants(
        section: &CircSection,
        law: &RadiusLaw,
        edge_length: f64,
    ) {
        let expected_radius = law.evaluate(section.t);
        assert!(
            (section.radius - expected_radius).abs() < 1e-9,
            "t={}: section radius {} != law radius {expected_radius}",
            section.t,
            section.radius
        );
        assert!(
            section.p1.z().abs() < 1e-9,
            "first contact left z=0 support: {:?}",
            section.p1
        );
        assert!(
            section.p2.x().abs() < 1e-9,
            "second contact left x=0 support: {:?}",
            section.p2
        );
        assert!((section.p1.y() - section.t * edge_length).abs() < 1e-8);
        assert!((section.p2.y() - section.t * edge_length).abs() < 1e-8);

        let radial1 = section.center - section.p1;
        let radial2 = section.center - section.p2;
        assert!((radial1.length() - expected_radius).abs() < 1e-9);
        assert!((radial2.length() - expected_radius).abs() < 1e-9);
        assert!(
            radial1.normalize().unwrap().dot(Vec3::new(0.0, 0.0, 1.0)) > 1.0 - 1e-10,
            "blend is not tangent to the first support at t={}",
            section.t
        );
        assert!(
            radial2.normalize().unwrap().dot(Vec3::new(1.0, 0.0, 0.0)) > 1.0 - 1e-10,
            "blend is not tangent to the second support at t={}",
            section.t
        );
    }

    #[test]
    fn linear_law_straight_edge_matches_closed_form_band_volume() {
        let (p1, p2) = make_perpendicular_planes();
        let mut topo = Topology::new();
        let edge_length = 10.0;
        let eid = make_line_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, edge_length, 0.0),
        );
        let spine = Spine::from_single_edge(&topo, eid).unwrap();
        let law = RadiusLaw::Linear {
            start: 0.5,
            end: 1.5,
        };
        let blend = EvolRadBlend {
            law: RadiusLaw::Linear {
                start: 0.5,
                end: 1.5,
            },
        };
        let walker = Walker::new(&blend, &p1, &p2, &spine, &topo, WalkerConfig::default());
        let start = walker.find_start(0.0).unwrap();
        let result = walker.walk(start, 0.0, edge_length).unwrap();

        for section in &result.sections {
            assert_plane_pair_section_invariants(section, &law, edge_length);
        }

        // The fitted surface itself is the exact ruled quarter-circle band:
        // at every point, its Y coordinate fixes the linear-law station and
        // its XZ distance from that station's rolling-ball center is r(Y).
        let surface = approximate_blend_surface(&result.sections).unwrap();
        for u_step in 0..=16 {
            for v_step in 0..=16 {
                let u = f64::from(u_step) / 16.0;
                let v = f64::from(v_step) / 16.0;
                let point = surface.evaluate(u, v);
                let t = point.y() / edge_length;
                let radius = law.evaluate(t);
                let radial_distance =
                    ((point.x() - radius).powi(2) + (point.z() - radius).powi(2)).sqrt();
                assert!(
                    (radial_distance - radius).abs() < 1e-9,
                    "U={u} V={v}: point {point:?} is not on the closed-form variable-radius band"
                );
            }
        }

        // A convex right-angle fillet removes A(r)=(1-pi/4)r^2 from every
        // section. Radius is linear between every pair of walker stations, so
        // integrating each interval is exact, independent of adaptive steps.
        let area_factor = 1.0 - std::f64::consts::FRAC_PI_4;
        let integrated = result
            .sections
            .windows(2)
            .map(|pair| {
                let dt = pair[1].t - pair[0].t;
                let r0 = pair[0].radius;
                let r1 = pair[1].radius;
                edge_length * dt * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
            })
            .sum::<f64>()
            * area_factor;
        let expected =
            area_factor * edge_length * (0.5_f64.powi(2) + 0.5 * 1.5 + 1.5_f64.powi(2)) / 3.0;
        assert!((integrated - expected).abs() < 1e-10);
    }

    #[test]
    fn scurve_law_sections_preserve_radius_and_support_tangency() {
        let (p1, p2) = make_perpendicular_planes();
        let mut topo = Topology::new();
        let edge_length = 10.0;
        let eid = make_line_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, edge_length, 0.0),
        );
        let spine = Spine::from_single_edge(&topo, eid).unwrap();
        let law = RadiusLaw::SCurve {
            start: 0.5,
            end: 1.5,
        };
        let blend = EvolRadBlend {
            law: RadiusLaw::SCurve {
                start: 0.5,
                end: 1.5,
            },
        };
        let walker = Walker::new(&blend, &p1, &p2, &spine, &topo, WalkerConfig::default());
        let start = walker.find_start(0.0).unwrap();
        let result = walker.walk(start, 0.0, edge_length).unwrap();

        assert!(result.sections.len() >= 5);
        for section in &result.sections {
            assert_plane_pair_section_invariants(section, &law, edge_length);
        }
    }

    #[test]
    fn custom_law_is_evaluated_at_each_station_and_refuses_a_collapsed_section() {
        let (p1, p2) = make_perpendicular_planes();
        let mut topo = Topology::new();
        let edge_length = 10.0;
        let eid = make_line_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, edge_length, 0.0),
        );
        let spine = Spine::from_single_edge(&topo, eid).unwrap();
        let blend = EvolRadBlend {
            law: RadiusLaw::Custom(Box::new(|t| 1.0 + t * t)),
        };
        let walker = Walker::new(&blend, &p1, &p2, &spine, &topo, WalkerConfig::default());
        let start = walker.find_start(0.0).unwrap();
        let result = walker.walk(start, 0.0, edge_length).unwrap();
        let interior = result
            .sections
            .iter()
            .find(|section| section.t > 0.05 && section.t < 0.95)
            .unwrap();
        assert!((interior.radius - (1.0 + interior.t * interior.t)).abs() < 1e-9);
        assert!(
            (interior.radius - (1.0 + interior.t)).abs() > 1e-3,
            "custom quadratic law was reduced to endpoint-linear interpolation"
        );

        let invalid = EvolRadBlend {
            law: RadiusLaw::Custom(Box::new(|t| if t < 0.05 { 1.0 } else { 0.0 })),
        };
        let walker = Walker::new(&invalid, &p1, &p2, &spine, &topo, WalkerConfig::default());
        let start = walker.find_start(0.0).unwrap();
        assert!(matches!(
            walker.walk(start, 0.0, edge_length),
            Err(BlendError::InvalidInput { .. })
        ));
    }

    #[test]
    fn the_law_reads_the_station_locate_puts_on_a_moved_spine() {
        // A closed unit square, its origin moved to the start of its last
        // side: walk station 1 + 4 ulp counted from there lies just past the
        // unmoved spine's start, where `locate` puts it, so a law along the
        // spine is read near its start, never at its end.
        let (p1, p2) = make_perpendicular_planes();
        let mut topo = Topology::new();
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
            .map(|(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)));
        let edges = [0, 1, 2, 3]
            .map(|i| topo.add_edge(Edge::new(corners[i], corners[(i + 1) % 4], EdgeCurve::Line)));
        let unmoved = Spine::from_chain(&topo, edges.to_vec()).unwrap();
        let moved = unmoved.clone().with_origin(3.0);
        let blend = ConstRadBlend { radius: 0.1 };
        let s = 1.0 + 4.0 * f64::EPSILON;

        let walker = Walker::new(&blend, &p1, &p2, &moved, &topo, WalkerConfig::default());
        let ctx = walker.make_context(s).unwrap();
        assert_eq!(ctx.t.to_bits(), (s / 4.0).to_bits());
        assert!(ctx.law_t > 0.0 && ctx.law_t < 1e-12, "{}", ctx.law_t);
        assert_eq!(moved.locate(s).0, 0);

        let walker = Walker::new(&blend, &p1, &p2, &unmoved, &topo, WalkerConfig::default());
        let ctx = walker.make_context(s).unwrap();
        assert_eq!(ctx.law_t.to_bits(), ctx.t.to_bits());
    }

    #[test]
    fn walk_respects_max_steps() {
        let (p1, p2) = make_perpendicular_planes();
        let mut topo = Topology::new();
        let eid = make_line_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        );
        let spine = Spine::from_single_edge(&topo, eid).unwrap();
        let blend = ConstRadBlend { radius: 1.0 };

        // Tiny max_step_fraction to force many steps, but cap at 5.
        let config = WalkerConfig {
            max_steps: 5,
            max_step_fraction: 0.001,
            ..WalkerConfig::default()
        };

        let walker = Walker::new(&blend, &p1, &p2, &spine, &topo, config);
        let start = walker.find_start(0.0).unwrap();
        let result = walker.walk(start, 0.0, 10.0);

        // Should fail with WalkingFailure due to max_steps exceeded.
        assert!(result.is_err(), "expected WalkingFailure");
        match result.unwrap_err() {
            BlendError::WalkingFailure { .. } => {} // expected
            other => panic!("expected WalkingFailure, got {other:?}"),
        }
    }

    /// Build `n` identical quarter-circle sections of a radius-1 fillet between
    /// the planes `z = 0` and `y = 0`, swept along +X.
    fn quarter_circle_sections(n: usize) -> Vec<CircSection> {
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let x = i as f64;
                CircSection {
                    p1: Point3::new(x, 1.0, 0.0),
                    p2: Point3::new(x, 0.0, 1.0),
                    center: Point3::new(x, 1.0, 1.0),
                    radius: 1.0,
                    uv1: (0.0, 0.0),
                    uv2: (0.0, 0.0),
                    t: x,
                }
            })
            .collect()
    }

    /// Assert that the arc cross-section (U direction) of `surf` at parameter
    /// `v` is an exact radius-1 circular arc from `p1` to `p2` about `center`.
    fn assert_circular_arc(surf: &NurbsSurface, v: f64, sec: &CircSection) {
        let start = surf.evaluate(0.0, v);
        let end = surf.evaluate(1.0, v);
        assert!(
            (start - sec.p1).length() < 1e-9,
            "arc start {start:?} != p1 {:?}",
            sec.p1
        );
        assert!(
            (end - sec.p2).length() < 1e-9,
            "arc end {end:?} != p2 {:?}",
            sec.p2
        );
        // Every point along U must lie on the circle of radius 1 about center.
        for k in 0..=8 {
            let u = f64::from(k) / 8.0;
            let p = surf.evaluate(u, v);
            let r = (p - sec.center).length();
            assert!(
                (r - 1.0).abs() < 1e-9,
                "U={u} V={v}: radius {r} != 1 (point {p:?} not on the fillet arc)"
            );
        }
    }

    /// Assert circularity across the *whole* (U, V) grid, including interior
    /// sections. For `quarter_circle_sections` every cross-section is a unit
    /// circle centred on the line `(·, 1, 1)` parallel to X — only X shifts
    /// between sections — so every surface sample must sit at distance 1 from
    /// that axis: `sqrt((y-1)^2 + (z-1)^2) == 1`. This catches V-interpolation
    /// regressions (knot vector / evaluator) that endpoint-only sampling misses.
    fn assert_circular_over_grid(surf: &NurbsSurface) {
        for ku in 0..=8 {
            for kv in 0..=8 {
                let u = f64::from(ku) / 8.0;
                let v = f64::from(kv) / 8.0;
                let p = surf.evaluate(u, v);
                let r = ((p.y() - 1.0).powi(2) + (p.z() - 1.0).powi(2)).sqrt();
                assert!(
                    (r - 1.0).abs() < 1e-9,
                    "U={u} V={v}: off-axis radius {r} != 1 (point {p:?})"
                );
            }
        }
    }

    /// Regression for the transposed control-point grid: the surface must build
    /// for any section count, not only `n == 3`. With the U/V axes swapped, the
    /// arc's 6-knot vector was validated against the section count, so every
    /// `n != 3` failed with `InvalidKnotVector { expected: n + 3, got: 6 }`.
    #[test]
    fn approximate_blend_surface_handles_many_sections() {
        for n in [2usize, 3, 4, 5, 8, 21] {
            let sections = quarter_circle_sections(n);
            let surf = approximate_blend_surface(&sections)
                .unwrap_or_else(|e| panic!("n={n} sections should build a surface, got {e:?}"));

            // U is the rational quadratic arc; V interpolates the sections.
            assert_eq!(surf.degree_u(), 2, "U (arc) must be degree 2 for n={n}");
            assert_eq!(
                surf.degree_v(),
                (n - 1).min(3),
                "V (sections) degree for n={n}"
            );

            // The arc shape must be preserved at both ends of the section span
            // (clamped knots interpolate the first and last section exactly).
            assert_circular_arc(&surf, 0.0, &sections[0]);
            assert_circular_arc(&surf, 1.0, &sections[n - 1]);

            // ...and at every interior section, not just the endpoints.
            assert_circular_over_grid(&surf);
        }
    }
}
