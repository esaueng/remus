//! Exact moments of a cylinder face trimmed by exact curves, by Green's
//! theorem on its own boundary.
//!
//! The general trimmed path samples each trim edge into a 128-point
//! polygon in `(u, v)` and integrates the cells inside it. A curved trim
//! (the ellipses two equal crossing cylinders cut into each other) then
//! costs O(1/N²): a Steinmetz bicylinder r = 10 read 5333.2664 against
//! 16r³/3 = 5333.3333 (1.25e-5 low) although its B-rep is exact.
//!
//! Exact trims (lines, circles, ellipses) take this path, and so does a
//! fitted NURBS trim (the quartic section of unequal crossing cylinders)
//! whose every quadrature point lies on the cylinder within
//! [`NURBS_ON_SURFACE`] of its radius (and at least [`NURBS_ON_SURFACE_ABS`]).
//! Such a trim is read on the surface: each point is projected onto the
//! cylinder and its angular rate taken at the projected radius, so the face
//! is measured on the trim the B-rep stores. A fitted trim further off the
//! surface has no boundary on the cylinder to integrate, and the sampled
//! path keeps measuring it.
//!
//! Fitted trims are read here only for a moment (not area-only) reading. An
//! area-only request on a fitted face (`integrate_face_area`) is answered by
//! the moment reading, so it takes this path under the same guard.
//!
//! A caller that collects the vector area (the shell-closure and
//! order-convergence certificates of `solid_volume`) qualifies the reading it
//! is handed, so a fitted reading also reports what certifies it
//! ([`FittedBoundaryReading`]): how far its span-by-span and halved-span
//! volume terms differ (the convergence certificate an order comparison
//! cannot give, since this reading does not depend on the order), and how
//! far its vector area can stand from the one the stored boundary bounds:
//! every fitted point is read at its projection onto this surface, up to its
//! fit error off the neighbouring face's own reading of the edge (see
//! [`FittedEdges::add`]).
//!
//! The sampled path cannot be trusted on such trims either: when two
//! unequal crossing cylinders cut a single closed loop (a drill r 7.3 at
//! 3 mm off the axis of a bar r 10, so the drill breaks out through the
//! bar's top), both trimmed walls read about 1.1 mm³ high and the total
//! moved with the bar's seam (2.16, 2.03 or 2.07 mm³ high, esaueng/OpenZCAD
//! K10). On its boundary the same faces read within 0.01 mm³.
//!
//! On a cylinder `P(u, v) = O + r ρ(u) + v a` every integrand the
//! [`Accumulator`] sums is a polynomial of degree at most three in `v`
//! times a function of `u`. With `F(u, v) = ∫₀ᵛ f(u, s) ds`,
//! `∬_D f du dv = −∮_{∂D} F du` (Green, the boundary run counter-clockwise
//! in `(u, v)`, which is how the kernel orients a face's wires on its own
//! surface). `F` is single-valued and periodic in `u`, so the identity also
//! holds for bands whose loops wind the axis, and a seam traversed both
//! ways cancels. Each edge is integrated by composite Gauss–Legendre on its
//! own parameter, `F` by three Gauss points in `s` (exact for cubics), and
//! `du/dt` is the edge velocity projected on `∂P/∂u`. No `u` unwrapping is
//! needed: `u` enters only through the periodic surface point.

mod exact_readings;
mod fitted_clearance;
mod fitted_readings;
use fitted_clearance::Span;
pub use fitted_readings::with_fitted_edge_readings;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::DerivativeScratch;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::{ParametricCurve, ParametricSurface};
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;
use remus_topology::wire::WireId;

use super::{Accumulator, FaceContribution, FittedBoundaryReading, IntegrationRule};
use crate::CheckError;

/// Composite pieces per edge and Gauss points per piece. A conic trim's
/// integrand is a trigonometric polynomial of low order in its parameter (a
/// cubic on a line), resolved to round-off well before this.
pub(super) const EDGE_PIECES: usize = 16;
pub(super) const EDGE_ORDER: usize = 16;
/// Gauss points in the axial integration variable `s ∈ [0, 1]`.
pub(super) const AXIAL_ORDER: usize = 3;
/// How far a fitted NURBS trim's quadrature points may lie off the cylinder
/// for the face to integrate on its boundary: the larger of
/// [`NURBS_ON_SURFACE_ABS`] and this fraction of the radius. Every point is
/// projected onto the cylinder before it is integrated, so the bound only
/// rejects trims that are not curves on this surface; the sampled path reads
/// the same projected trim. The kernel's crossing-cylinder sections sit up
/// to 1.4e-3 off a r 10 wall (1.4e-4 of the radius).
pub(super) const NURBS_ON_SURFACE: f64 = 1e-3;
/// Absolute floor of the on-surface bound, in model units.
pub(super) const NURBS_ON_SURFACE_ABS: f64 = 1e-3;
/// Relative agreement a fitted trim's span-by-span and halved-span readings
/// must reach in every term (see `readings_agree`).
const FITTED_CONVERGENCE: f64 = 1e-9;
/// Margin [`FittedEdges::add`] puts on its vector-area bound: the offsets it
/// is built from are read at the quadrature points only, and twice the bound
/// covers an offset between them up to twice the largest one read. It is no
/// certificate between the points (an excursion a parameterization crowds
/// between them goes unseen, as it does by the sampled trim and the
/// boundary-gap check); see [`FittedEdges::add`] for why an underestimate is
/// safe.
const CLOSURE_ALLOWANCE_MARGIN: f64 = 2.0;

/// A face's reading on its own boundary.
#[derive(Clone)]
pub(super) struct GreenReading {
    pub(super) contribution: FaceContribution,
    /// The vector area `∫ n dA` from the same quadrature points.
    pub(super) flux: Vec3,
    /// What certifies the reading of its fitted edges; `None` when the face
    /// has none (exact trims only).
    pub(super) fitted: Option<FittedBoundaryReading>,
}

/// What one reading of an edge measured of it besides its integrals.
#[derive(Debug, Default, Clone, Copy)]
pub(super) struct EdgeMeasure {
    /// Largest distance of a quadrature point from its projection onto the
    /// surface (zero for an exact trim, which is read where it lies).
    pub(super) offset: f64,
    /// The stored edge's arc length, by the same quadrature.
    pub(super) length: f64,
    /// The arc length of its projection onto the surface.
    pub(super) projected_length: f64,
}

impl EdgeMeasure {
    /// Record one quadrature point: its weight `w` (the interval map
    /// included), its distance `offset` off the surface, and the speeds of
    /// the stored point and of its projection.
    pub(super) fn add(&mut self, w: f64, offset: f64, speed: f64, projected_speed: f64) {
        self.offset = self.offset.max(offset);
        self.length += w * speed;
        self.projected_length += w * projected_speed;
    }
}

/// The certificate of a face's fitted edges, summed edge by edge.
#[derive(Debug, Default)]
pub(super) struct FittedEdges {
    span_disagreement: f64,
    closure_allowance: f64,
    count: usize,
}

impl FittedEdges {
    /// Add one fitted edge from its span-by-span (`coarse`) and halved-span
    /// (`fine`) readings, what they measured of it, and the distances of its
    /// two end points from the integration reference.
    ///
    /// The volume disagreement is `|V_coarse − V_fine|`.
    ///
    /// The closure allowance bounds how far this face's vector area moves
    /// because the edge is read at its projection `C + a` onto the surface
    /// rather than where it is stored, `C`. A vector area is
    /// `½ ∮ (P − R) × dP` over the boundary, and with `∫ (C − R) × da`
    /// integrated by parts the edge moves it by
    /// `∫ a × dC + ½ [(C − R) × a] + ½ ∫ a × da`, which is at most
    /// `|a| (ℓ + ½ (ℓ + ℓₐ) + ½ (|C₀ − R| + |C₁ − R|))`, `ℓ` and `ℓₐ` being
    /// the stored and projected arc lengths (`∫ |da| ≤ ℓ + ℓₐ`). The stored
    /// edges bound a closed shell, whose vector areas cancel exactly, so a
    /// shell read this way closes to within the sum of its faces' allowances
    /// plus whatever its other faces' readings leave. `|a|` is the largest
    /// offset read, and the bound carries [`CLOSURE_ALLOWANCE_MARGIN`].
    ///
    /// It is an estimate from the offsets read, not a certified bound: an
    /// excursion between quadrature points, and an exact trim (line, circle,
    /// ellipse) that stands off the surface, are not counted. Exact trims are
    /// read where they lie, as the exact-trim boundary path always read them,
    /// and are left to the base closure bound as before. The allowance only
    /// ever adds to that bound, for faces read on a fitted boundary, so where
    /// it falls short the closure check is no looser than it was without
    /// it.
    pub(super) fn add(
        &mut self,
        coarse: (&Accumulator, EdgeMeasure),
        fine: (&Accumulator, EdgeMeasure),
        end_reach: [f64; 2],
    ) {
        let offset = coarse.1.offset.max(fine.1.offset);
        let (length, projected) = (fine.1.length, fine.1.projected_length);
        let bound = offset
            * 0.5f64.mul_add(
                end_reach[0] + end_reach[1],
                1.5f64.mul_add(length, 0.5 * projected),
            );
        self.span_disagreement += (coarse.0.vol - fine.0.vol).abs();
        self.closure_allowance += CLOSURE_ALLOWANCE_MARGIN * bound;
        self.count += 1;
    }

    /// The face's certificate, `None` when it has no fitted edge or a
    /// measure is not finite.
    pub(super) fn summary(&self) -> Option<FittedBoundaryReading> {
        (self.count > 0 && self.span_disagreement.is_finite() && self.closure_allowance.is_finite())
            .then_some(FittedBoundaryReading {
                span_disagreement: self.span_disagreement,
                closure_allowance: self.closure_allowance,
            })
    }
}

/// The edge's velocity `dP/dt` at `t` for an exact trim (line, circle,
/// ellipse); `None` for anything else.
pub(super) fn velocity(curve: &EdgeCurve, t: f64, start: Point3, end: Point3) -> Option<Vec3> {
    match curve {
        EdgeCurve::Line => Some(end - start),
        EdgeCurve::Circle(c) => ParametricCurve::derivative_pair(c, t).map(|(d1, _)| d1),
        EdgeCurve::Ellipse(e) => ParametricCurve::derivative_pair(e, t).map(|(d1, _)| d1),
        // A fitted trim is read on the surface; `integrate` checks it lies
        // there (see the module docs).
        EdgeCurve::NurbsCurve(n) => ParametricCurve::derivative_pair(n, t).map(|(d1, _)| d1),
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
    }
}

/// `[lo, hi]` cut at every distinct interior knot, each knot span then into
/// `per_span` equal pieces.
pub(super) fn knot_pieces(knots: &[f64], lo: f64, hi: f64, per_span: usize) -> Vec<(f64, f64)> {
    let mut breaks = vec![lo];
    for &knot in knots {
        if knot > lo && knot < hi && breaks.last().is_none_or(|&last| knot > last) {
            breaks.push(knot);
        }
    }
    breaks.push(hi);
    breaks
        .windows(2)
        .flat_map(|w| pieces(w[0], w[1], per_span))
        .collect()
}

/// `count` equal quadrature pieces of `[lo, hi]`.
pub(super) fn pieces(lo: f64, hi: f64, count: usize) -> impl Iterator<Item = (f64, f64)> {
    let step = (hi - lo) / count as f64;
    (0..count).map(move |k| (step.mul_add(k as f64, lo), step.mul_add((k + 1) as f64, lo)))
}

fn placement_rounding(cylinder: &CylindricalSurface) -> impl Fn(Point3) -> f64 + '_ {
    // Surface evaluation adds two radial components and the axial
    // step to the origin. Allow four epsilons at that construction
    // scale per stored position (three additions and the products).
    // Coordinate roundoff never increases the edge tolerance itself.
    let origin_scale = (cylinder.origin() - Point3::new(0., 0., 0.)).length();
    move |p: Point3| {
        4. * f64::EPSILON * (origin_scale + (p - cylinder.origin()).length() + cylinder.radius())
    }
}

/// Qualify the angular grid used only when the ordinary trim exceeds its
/// budget. A conic section projects normally to a circle about the axis,
/// so its parameter advances the cylinder angle one for one, either way.
/// Check the whole carrier: two endpoints on the wall are insufficient.
/// Return whether the conic centers need the placement allowance, so
/// their angular rates must be read at their projected radii.
pub(super) fn check_sections(
    topo: &Topology,
    face: &Face,
    cylinder: &CylindricalSurface,
) -> Result<bool, CheckError> {
    let mut project_sections = false;
    let axis = cylinder.axis();
    let radial = |d: Vec3| d - axis * d.dot(axis);
    let r = cylinder.radius();
    let tol = remus_math::tolerance::Tolerance::new();
    let rounding = placement_rounding(cylinder);
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let (center, u, v) = match edge.curve() {
                EdgeCurve::Line => {
                    let a = topo.vertex(edge.start())?;
                    let b = topo.vertex(edge.end())?;
                    let limit = edge.effective_tolerance(a.tolerance().max(b.tolerance()));
                    let (a, b) = (a.point(), b.point());
                    // Translation of a ruling changes its radial offset,
                    // not its direction. Bound departure over the segment
                    // by the triangle inequality, but never give a chord
                    // the full positional tolerance for its radial drift.
                    let step = b - a;
                    let drift = radial(step).length();
                    let error = (radial(a - cylinder.origin()).length() - r).abs() + drift;
                    let noise = rounding(a) + rounding(b);
                    let resolution = tol.relative * r + noise;
                    if !limit.is_finite()
                        || !error.is_finite()
                        || !resolution.is_finite()
                        || resolution >= r
                        || error > limit
                        || drift > resolution
                        || step.dot(axis).abs() <= noise.max(drift)
                    {
                        return Err(CheckError::IntegrationFailed(
                            "cannot qualify line trim as a generator of its cylinder".into(),
                        ));
                    }
                    continue;
                }
                EdgeCurve::Circle(c) => {
                    (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius())
                }
                EdgeCurve::Ellipse(e) => (
                    e.center(),
                    e.u_axis() * e.semi_major(),
                    e.v_axis() * e.semi_minor(),
                ),
                EdgeCurve::NurbsCurve(_) | EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => {
                    continue;
                }
            };
            // For c + u cos(t) + v sin(t), replace v by a quarter-turn
            // of u. The replacement traces a circle of radius |u| and
            // moves every point by at most the basis mismatch.
            let u = radial(u);
            let v = radial(v);
            let quarter = axis.cross(u);
            let basis_error =
                (u.length() - r).abs() + (v - quarter).length().min((v + quarter).length());
            let error = radial(center - cylinder.origin()).length() + basis_error;
            let resolution = tol.relative * r + rounding(center);
            let limit = edge.tolerance().unwrap_or(tol.linear).min(resolution);
            if !error.is_finite()
                || !resolution.is_finite()
                || resolution >= r
                || basis_error > tol.relative * r
                || error > limit
            {
                return Err(CheckError::IntegrationFailed(
                    "cannot qualify conic trim as a section of its cylinder".into(),
                ));
            }
            project_sections |= error > tol.relative * r;
        }
    }
    Ok(project_sections)
}

/// A collapsed seam may be split at intermediate vertices. Start at a
/// turnaround (which need not be the wire's start). One half must be a
/// connected, straight, monotone chain of qualified rulings. The other
/// half must retrace those very edges, so every boundary term cancels.
pub(super) fn retraced_ruling(
    topo: &Topology,
    face: &Face,
    wire: WireId,
) -> Result<bool, CheckError> {
    let remus_topology::face::FaceSurface::Cylinder(s) = face.surface() else {
        return Ok(false);
    };

    let uses = topo.wire(wire)?.edges();
    let n = uses.len();
    if !n.is_multiple_of(2) {
        return Ok(false);
    }
    let Some(turn) = (0..n).find(|&i| uses[i].edge() == uses[(i + n - 1) % n].edge()) else {
        return Ok(false);
    };
    let first = uses[turn];
    let edge = topo.edge(first.edge())?;
    let mut vertex = first.oriented_start(edge);
    let origin = topo.vertex(vertex)?.point();
    let last = uses[(turn + n / 2 - 1) % n];
    let tip = topo
        .vertex(last.oriented_end(topo.edge(last.edge())?))?
        .point();
    let chord = tip - origin;
    let rise = chord.dot(s.axis());
    let rounding = placement_rounding(s);
    for i in 0..n / 2 {
        let out = uses[(turn + i) % n];
        let back = uses[(turn + n - 1 - i) % n];
        let edge = topo.edge(out.edge())?;
        if out.edge() != back.edge()
            || out.is_forward() == back.is_forward()
            || !matches!(edge.curve(), EdgeCurve::Line)
            || out.oriented_start(edge) != vertex
        {
            return Ok(false);
        }
        let start = topo.vertex(vertex)?.point();
        vertex = out.oriented_end(edge);
        let end = topo.vertex(vertex)?.point();
        if n > 2 {
            // Each segment already meets the ruling drift limit. Check
            // collinearity with the complete chord, so splitting a slightly
            // inclined ruling does not tighten that limit or admit a jog.
            let step = (end - start).dot(s.axis());
            let span = end - origin;
            let t = span.dot(s.axis()) / rise;
            let noise = rounding(end) + (1. - t) * rounding(origin) + t * rounding(tip);
            if step.signum() != rise.signum()
                || !(0.0..=1.0).contains(&t)
                || (span - chord * t).length() > noise
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Geometric carrier, independent of the parameter seam and traversal.
struct Section {
    center: Point3,
    normal: Vec3,
    x: Vec3,
    y: Vec3,
    major: f64,
    minor: f64,
}

impl Section {
    fn read(curve: &EdgeCurve) -> Option<Self> {
        match curve {
            EdgeCurve::Circle(c) => Some(Self {
                center: c.center(),
                normal: c.normal(),
                x: c.u_axis(),
                y: c.v_axis(),
                major: c.radius(),
                minor: c.radius(),
            }),
            EdgeCurve::Ellipse(e) => Some(Self {
                center: e.center(),
                normal: e.normal(),
                x: e.u_axis(),
                y: e.v_axis(),
                major: e.semi_major(),
                minor: e.semi_minor(),
            }),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => None,
        }
    }

    fn same_carrier(&self, other: &Self) -> bool {
        self.center == other.center
            && self.major.to_bits() == other.major.to_bits()
            && self.minor.to_bits() == other.minor.to_bits()
            && same_axis(self.normal, other.normal)
            && ((same_axis(self.x, other.x) && same_axis(self.y, other.y))
                || (self.level() && other.level()))
    }

    fn level(&self) -> bool {
        self.major.to_bits() == self.minor.to_bits()
            && self.x.dot(self.normal).abs() <= 8. * f64::EPSILON
            && self.y.dot(self.normal).abs() <= 8. * f64::EPSILON
    }

    /// With radial unit vector d at angle u, the axial coordinate is
    /// center height + g.d. Compare both rims in this same frame, even
    /// when their seams, senses and major directions differ.
    fn harmonic(&self, s: &CylindricalSurface) -> (Vec3, f64, f64) {
        let z = s.axis();
        let radial = |v: Vec3| v - z * v.dot(z);
        let u = self.x * self.major;
        let v = self.y * self.minor;
        let x = radial(u);
        let sign = z.cross(x).dot(v).signum();
        let y = z.cross(x) * sign;
        let r = s.radius();
        let g = (x * u.dot(z) + y * v.dot(z)) * x.length().recip();
        // As in check_sections, replace the projected basis by a circle.
        // For a radius-r vector q and perturbation e, normalizing q+e
        // moves its direction by at most 2 |e| / r (triangle inequality).
        // Account for rounding the center difference, radial projections,
        // dots, cross and normalization at the input, not residual, scale.
        let d = self.center - s.origin();
        let rounding = 32. * f64::EPSILON * (d.length() + self.major + r);
        let drift = radial(d).length() + (x.length() - r).abs() + (radial(v) - y).length();
        let displacement = (drift + rounding) / r;
        // A chord on the unit circle subtends at most pi/2 times
        // its length. Enclose both ends of the projected arc too.
        (
            g,
            rounding + 2. * (drift + rounding) * g.length() / r,
            std::f64::consts::PI * displacement,
        )
    }

    /// Witness the plane of v = base + h (1 - cos(u - phi)). Its
    /// unnormalised normal is z + d h/r and its major radius vector
    /// is r d - h z. Check the actual stored plane, axes and radii,
    /// independently of which end of either axis comes first.
    fn tangent(&self, s: &CylindricalSurface, d: Vec3, base: f64, h: f64) -> bool {
        let z = s.axis();
        let r = s.radius();
        let Ok(n) = (z + d * (h / r)).normalize() else {
            return false;
        };
        if !same_axis(self.normal, n)
            || self.minor.to_bits() != r.to_bits()
            || !same_axis(self.y, n.cross(self.x))
            // A rounded sum that erases the entire level displacement
            // cannot witness contact (the subtraction residual matters).
            || (base != 0. && (base + h).to_bits() == h.to_bits())
        {
            return false;
        }
        let center = s.origin() + z * (base + h);
        let major = d * r - z * h;
        // Primal form: the radial diameter's lift in the plane.
        if center == self.center
            && self.major.to_bits() == major.length().to_bits()
            && (major - n * major.dot(n))
                .normalize()
                .is_ok_and(|x| same_axis(self.x, x))
        {
            return true;
        }
        // Dual form: intersect the axis with n.P = n.center and project
        // the axis into that plane. Require an exact match here too,
        // including the independent radius r/|n.z|. Never use a large
        // world offset to turn a resolved local gap into a contact.
        let nz = n.dot(z);
        let world = Point3::new(0., 0., 0.);
        let t = (n.dot(center - world) - n.dot(s.origin() - world)) / nz;
        self.major.to_bits() == (r / nz.abs()).to_bits()
            && s.origin() + z * t == self.center
            && (center - self.center).length() <= 16. * f64::EPSILON * (self.major + base.abs())
            && (z - n * nz).normalize().is_ok_and(|x| same_axis(self.x, x))
    }

    fn tangent_height(&self, s: &CylindricalSurface, d: Vec3, base: f64) -> Option<f64> {
        let z = s.axis();
        if self.level() {
            return (self.center == s.origin() + z * base
                && self.major.to_bits() == s.radius().to_bits()
                && same_axis(self.normal, z.normalize().ok()?))
            .then_some(0.);
        }
        // The signed excursion is the axial component of the lifted
        // radius, the centre displacement and the plane slope times r.
        // Spend at most the original 34 candidates across all three:
        // each projection can lose bits by cancellation.
        let sense = self.x.dot(d).signum();
        let heights = [
            -sense * self.x.dot(z) * self.major,
            (self.center - s.origin()).dot(z) - base,
            s.radius() * self.normal.dot(d) / self.normal.dot(z),
        ];
        heights
            .into_iter()
            .flat_map(|v| nearby(v).take(11))
            .find(|&h| self.tangent(s, d, base, h))
    }
}

/// Exact equality up to sense, not an angular tolerance.
fn same_axis(x: Vec3, y: Vec3) -> bool {
    x == y || x == -y
}

/// Compare the whole carrier of every trimmed arc. A difference in
/// parameter origins, signs or the last bit of a turn does not change
/// these bounds. Green still integrates the original strict domains.
struct Rim {
    section: Section,
    g: Vec3,
    error: f64,
    single: bool,
}

impl Rim {
    /// A full conic section must run in one physical direction.
    fn read(topo: &Topology, s: &CylindricalSurface, wire: WireId, turn: f64) -> Option<Self> {
        let edges = topo.wire(wire).ok()?.edges();
        let mut rim: Option<Self> = None;
        for oriented in edges {
            let edge = topo.edge(oriented.edge()).ok()?;
            let section = Section::read(edge.curve())?;
            let (a, b) = edge.strict_domain().ok()?;
            let along = section.x.cross(section.y).dot(s.axis()) * (b - a);
            if !along.is_finite() || along == 0. || (along * turn > 0.) != oriented.is_forward() {
                return None;
            }
            let (g, error, _) = section.harmonic(s);
            if let Some(rim) = &mut rim {
                // Bound the change of height at *every* angle by the
                // change of intercept plus the norm of the harmonic difference.
                let offset = (section.center - rim.section.center).dot(s.axis()).abs();
                let bound = error + offset + (g - rim.g).length();
                if !bound.is_finite() {
                    return None;
                }
                rim.error = rim.error.max(bound);
                rim.single &= section.same_carrier(&rim.section);
            } else {
                rim = Some(Self {
                    section,
                    g,
                    error,
                    single: true,
                });
            }
        }
        rim
    }
}

/// Bounded inverse search around a rounded projection. This only selects
/// candidates for exact reconstruction. Missing the input means refusal.
fn nearby(value: f64) -> impl Iterator<Item = f64> {
    let (mut lo, mut hi) = (value, value);
    std::iter::once(value).chain((0..8).flat_map(move |_| {
        lo = lo.next_down();
        hi = hi.next_up();
        [lo, hi]
    }))
}

/// A periodic angular interval and an enclosure of the height there:
/// h + g.normal(u) ± error. A ruling carries its entire height range.
struct Piece<'a> {
    span: Option<Span<'a>>,
    mid: f64,
    half: f64,
    // Inner angular half-width guaranteed to be covered by the arc.
    core: f64,
    h: f64,
    g: Vec3,
    error: f64,
}

impl Piece<'_> {
    fn read(
        topo: &Topology,
        s: &CylindricalSurface,
        edge: &remus_topology::edge::Edge,
    ) -> Option<Self> {
        use std::f64::consts::PI;
        let (a, b) = edge.strict_domain().ok()?;
        let z = s.axis();
        if matches!(edge.curve(), EdgeCurve::Line) {
            let p = topo.vertex(edge.start()).ok()?.point();
            let q = topo.vertex(edge.end()).ok()?.point();
            let (mid, lo) = s.project_point(p);
            let hi = (q - s.origin()).dot(z);
            let step = q - p;
            let drift = (step - z * step.dot(z)).length();
            let offset = p - s.origin();
            let radius = (offset - z * lo).length();
            let noise = 32. * f64::EPSILON * (offset.length() + step.length() + s.radius());
            if radius <= noise + drift {
                return None;
            }
            return Some(Self {
                mid,
                span: None,
                half: PI * (noise + drift) / radius,
                core: 0.,
                h: lo.midpoint(hi),
                g: Vec3::new(0., 0., 0.),
                error: (hi - lo).abs() * 0.5 + noise,
            });
        }
        let section = Section::read(edge.curve())?;
        let (g, error, pad) = section.harmonic(s);
        if !pad.is_finite() || pad >= PI {
            return None;
        }
        let phase = section.x.dot(s.y_axis()).atan2(section.x.dot(s.x_axis()));
        let sense = section.x.cross(section.y).dot(z).signum();
        // Reduce the first parameter before adding the span. A large
        // stored period branch can otherwise swallow the midpoint.
        let mid = phase + sense * (a.sin().atan2(a.cos()) + (b - a) * 0.5);
        Some(Self {
            mid,
            span: None,
            half: ((b - a).abs() * 0.5 + pad).min(PI),
            core: (b - a).abs() * 0.5 - pad,
            h: (section.center - s.origin()).dot(z),
            g,
            error,
        })
    }

    /// Test all common angular intervals, including the second overlap
    /// of two long arcs on opposite sides of the seam. On each interval
    /// the difference is a constant plus a cosine. Its only interior
    /// extrema are at the phase of the difference and its antipode.
    fn compare(
        &self,
        other: &Self,
        s: &CylindricalSurface,
        order: &mut Option<bool>,
    ) -> Option<()> {
        use std::f64::consts::{PI, TAU};
        let shift = super::unwrap_turns(self.mid - other.mid);
        let gap = self.h - other.h;
        let error = self.error + other.error;
        let g = self.g - other.g;
        let amplitude = g.length();
        if !gap.is_finite() || !error.is_finite() || !amplitude.is_finite() {
            return None;
        }
        for turn in [shift - 1., shift, shift + 1.] {
            let mid = other.mid + turn * TAU;
            let lo = (self.mid - self.half).max(mid - other.half);
            let hi = (self.mid + self.half).min(mid + other.half);
            if lo > hi {
                continue;
            }
            let above = if gap.abs() > amplitude + error {
                gap > 0.
            } else {
                let value = |u| gap + g.dot(s.normal(u, 0.));
                let (a, b) = (value(lo), value(hi));
                let phase = g.dot(s.y_axis()).atan2(g.dot(s.x_axis()));
                let contains = |p: f64| {
                    let u = p + TAU * super::unwrap_turns(lo.midpoint(hi) - p);
                    lo <= u && u <= hi
                };
                let min = if contains(phase + PI) {
                    gap - amplitude
                } else {
                    a.min(b)
                };
                let max = if contains(phase) {
                    gap + amplitude
                } else {
                    a.max(b)
                };
                if min > error {
                    true
                } else if max < -error {
                    false
                } else {
                    return None;
                }
            };
            if order.replace(above).is_some_and(|prior| prior != above) {
                return None;
            }
        }
        Some(())
    }
}

/// Compare each stored arc and ruling independently. For a wrapping
/// boundary a disjoint pocket must stay on one side for all its pieces.
/// For two contractible loops only require disjoint boundaries here;
/// their nesting and winding are checked separately.
struct Outline<'a> {
    pieces: Vec<Piece<'a>>,
    ruled: bool,
}

impl<'a> Outline<'a> {
    fn read(
        topo: &'a Topology,
        s: &CylindricalSurface,
        wire: WireId,
        wraps: bool,
        remaining: &mut usize,
    ) -> Option<Self> {
        let mut pieces = Vec::new();
        let mut ruled = false;
        let edges = topo.wire(wire).ok()?.edges();
        let last = edges.last()?;
        let mut previous = last.oriented_end(topo.edge(last.edge()).ok()?);
        for usage in edges {
            let edge = topo.edge(usage.edge()).ok()?;
            if wraps {
                // Do not let inserting a ruling bypass the connectivity
                // and endpoint checks on the adjacent conic pieces.
                if previous != usage.oriented_start(edge) {
                    return None;
                }
                previous = usage.oriented_end(edge);
                if !matches!(edge.curve(), EdgeCurve::Line) {
                    let (a, b) = edge.strict_domain().ok()?;
                    for (t, id) in [(a, edge.start()), (b, edge.end())] {
                        let v = topo.vertex(id).ok()?;
                        let p = edge
                            .curve()
                            .evaluate_with_endpoints(t, v.point(), v.point());
                        let distance = (p - v.point()).length();
                        if !distance.is_finite()
                            || distance > edge.effective_tolerance(v.tolerance())
                        {
                            return None;
                        }
                    }
                }
            }
            if !wraps && let EdgeCurve::NurbsCurve(curve) = edge.curve() {
                Span::append(curve, edge.strict_domain().ok()?, s, &mut pieces, remaining)?;
                continue;
            }
            ruled |= matches!(edge.curve(), EdgeCurve::Line);
            let piece = Piece::read(topo, s, edge)?;
            if !piece.mid.is_finite()
                || !piece.half.is_finite()
                || !piece.h.is_finite()
                || !piece.error.is_finite()
                || !piece.g.length().is_finite()
            {
                return None;
            }
            pieces.push(piece);
        }
        Some(Self { pieces, ruled })
    }

    fn above(&self, other: &Self, s: &CylindricalSurface) -> Option<bool> {
        let mut order = None;
        for a in &self.pieces {
            for b in &other.pieces {
                a.compare(b, s, &mut order)?;
            }
        }
        order
    }

    /// A pocket can sit entirely between a chord and its arc. After
    /// proving disjointness, determine nesting from one axial ray
    /// through the pocket, avoiding uncertain endpoint directions.
    /// A fitted span need not be monotone: inside its core the ends
    /// straddle the ray, so the crossing count is odd. All crossings
    /// are on the same side in height or this trial is inconclusive.
    fn encloses(&self, other: &Self, s: &CylindricalSurface) -> Option<bool> {
        use remus_math::compact_sort::CompactSort;
        use std::f64::consts::TAU;
        let trial = |p: &Piece<'_>, u: f64| {
            let d = s.normal(u, 0.);
            let mut inside = false;
            for arc in &self.pieces {
                let diff = u - arc.mid;
                let distance = (diff - TAU * super::unwrap_turns(diff)).abs();
                if distance > arc.half {
                    continue;
                }
                if distance >= arc.core {
                    return None;
                }
                let gap = (arc.h - p.h) + (arc.g - p.g).dot(d);
                if !gap.is_finite() || gap.abs() <= arc.error + p.error {
                    return None;
                }
                inside ^= gap > 0.;
            }
            Some(inside)
        };
        let fitted = self.pieces.iter().any(|arc| arc.span.is_some());
        let sources = || other.pieces.iter().filter(|p| p.core > 0.);
        for p in sources() {
            let offsets = [0., -0.5, 0.5, -1. / 3., 1. / 3.];
            let count = if fitted || p.span.is_some() { 5 } else { 3 };
            for offset in &offsets[..count] {
                if let Some(inside) = trial(p, p.mid + offset * p.core) {
                    return Some(inside);
                }
            }
        }
        if !fitted {
            return None;
        }

        // Earlier pockets can split a fitted outline at every trial
        // angle. Find the widest gap between uncertain endpoint bands
        // in each source core. These are candidates only: recheck the
        // entire ray with the same test, including near a periodic seam.
        // With centres reduced to [-π, π), three copies cover all source
        // cores (half-width at most π). Sort at most six bands per arc
        // once, then one linear scan and at most one extra ray per source.
        let reduce = |u| u - TAU * super::unwrap_turns(u);
        let mut bands = Vec::new();
        for arc in &self.pieces {
            let core = arc.core.max(0.);
            let mid = reduce(arc.mid);
            for u in [mid - TAU, mid, mid + TAU] {
                bands.push((u - arc.half, u - core));
                bands.push((u + core, u + arc.half));
            }
        }
        bands.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        for p in sources() {
            let mid = reduce(p.mid);
            let (mut left, end) = (mid - p.core, mid + p.core);
            let mut widest = (left, left);
            for &(lo, hi) in &bands {
                let right = lo.min(end);
                if right - left > widest.1 - widest.0 {
                    widest = (left, right);
                }
                left = left.max(hi);
                if left >= end {
                    break;
                }
            }
            if end - left > widest.1 - widest.0 {
                widest = (left, end);
            }
            let u = widest.0.midpoint(widest.1);
            if widest.0 < u
                && u < widest.1
                && reduce(u - p.mid).abs() < p.core
                && let Some(inside) = trial(p, u)
            {
                return Some(inside);
            }
        }
        None
    }

    fn disjoint(
        &mut self,
        other: &mut Self,
        s: &CylindricalSurface,
        outer: bool,
        remaining: &mut usize,
    ) -> Option<()> {
        // Keep the refined partition of both outlines. A trial ray
        // through a sloping span needs the same local height bounds
        // that proved separation, including on the ray's source wire.
        // A split retains one child at the current index and appends
        // its sibling. Retry the current pair. Earlier clearances of
        // the parent hold for both children, so never restart a scan.
        let mut i = 0;
        while i < self.pieces.len() {
            let mut j = 0;
            while j < other.pieces.len() {
                let a = &self.pieces[i];
                let b = &other.pieces[j];
                if a.compare(b, s, &mut None).is_some() {
                    j += 1;
                } else if b.span.is_some()
                    && (a.span.is_none()
                        || b.half * s.radius() + b.error > a.half * s.radius() + a.error)
                {
                    Span::split(&mut other.pieces, j, s, remaining)?;
                } else {
                    Span::split(&mut self.pieces, i, s, remaining)?;
                }
            }
            i += 1;
        }
        if self.encloses(other, s)? != outer || (!outer && other.encloses(self, s)?) {
            return None;
        }
        Some(())
    }
}

/// None refuses the reading. Only a lone, fully qualified pair of
/// conics can establish contact and bypass the disjoint polygon test.
fn section_order(
    topo: &Topology,
    face: &Face,
    outer_turn: Option<f64>,
    bands: &[(WireId, f64)],
    pockets: &[WireId],
) -> Option<bool> {
    let remus_topology::face::FaceSurface::Cylinder(s) = face.surface() else {
        return None;
    };
    // Separate work cap for whole-span bounds. These do not sample
    // the trim or change the point count used for integration.
    let mut remaining = super::MAX_TRIM_POINTS;
    let mut rims: Vec<(Outline<'_>, Option<Rim>)> = Vec::new();
    let mut contact = false;
    for (wire, turn) in outer_turn
        .map(|t| (face.outer_wire(), t))
        .into_iter()
        .chain(bands.iter().copied())
    {
        if (turn.abs() - std::f64::consts::TAU).abs() > super::WRAP_EPS {
            return None;
        }
        let outline = Outline::read(topo, s, wire, true, &mut remaining)?;
        let rim = if outline.ruled {
            None
        } else {
            Some(Rim::read(topo, s, wire, turn)?)
        };
        for (other, section) in &rims {
            if let (Some(a), Some(b)) = (section, &rim) {
                if bands.len() == 1 {
                    if outer_turn? * turn >= 0. {
                        return None;
                    }
                    let result = if turn < 0. {
                        pair_order(s, a, b)
                    } else {
                        pair_order(s, b, a)
                    };
                    match result {
                        Some(false) => return None,
                        Some(true) => contact = true,
                        None => (),
                    }
                } else {
                    let gap = (a.section.center - b.section.center).dot(s.axis()).abs();
                    let bound = (a.g - b.g).length() + a.error + b.error;
                    if !gap.is_finite() || !bound.is_finite() || gap <= bound {
                        return None;
                    }
                }
            } else {
                let above = outline.above(other, s)?;
                if bands.len() == 1 && (outer_turn? * turn >= 0. || above != (turn < 0.)) {
                    return None;
                }
            }
        }
        rims.push((outline, rim));
    }
    let mut patches = Vec::new();
    if outer_turn.is_none() {
        patches.push(Outline::read(
            topo,
            s,
            face.outer_wire(),
            false,
            &mut remaining,
        )?);
    }
    for &wire in pockets {
        let mut pocket = Outline::read(topo, s, wire, outer_turn.is_some(), &mut remaining)?;
        let mut inside = outer_turn.is_none();
        for (rim, _) in &rims {
            inside ^= rim.above(&pocket, s)?;
        }
        if !inside {
            return None;
        }
        for (i, other) in patches.iter_mut().enumerate() {
            other.disjoint(
                &mut pocket,
                s,
                i == 0 && outer_turn.is_none(),
                &mut remaining,
            )?;
        }
        patches.push(pocket);
    }
    Some(contact)
}

fn pair_order(s: &CylindricalSurface, low: &Rim, high: &Rim) -> Option<bool> {
    let gap = (high.section.center - low.section.center).dot(s.axis());
    let amplitude = (high.g - low.g).length();
    let margin = low.error + high.error;
    if gap.is_finite() && gap > amplitude + margin {
        // Preserve the ordinary disjointness and orientation checks.
        return None;
    }
    if !low.single
        || !high.single
        || !gap.is_finite()
        || !margin.is_finite()
        || !amplitude.is_finite()
        || gap < amplitude - margin
        || gap <= 0.
    {
        return Some(false);
    }

    let (low, high) = (&low.section, &high.section);
    // A gap within roundoff is not evidence of contact. Seek two
    // sections with a common extremum, so their difference is
    // (h2-h1)(1-cos(u-phi)), nonnegative for every angle.
    let z = s.axis();
    let (ellipse, sign, other) = if high.level() {
        (low, -1., high)
    } else if low.level() {
        (high, 1., low)
    } else {
        (high, (high.center - s.origin()).dot(z).signum(), low)
    };
    let base = if other.level() {
        let projection = (other.center - s.origin()).dot(z) / z.dot(z);
        nearby(projection)
            .find(|&v| s.origin() + z * v == other.center)
            .unwrap_or(projection)
    } else {
        0.
    };
    let (x, y) = (s.x_axis(), s.y_axis());
    let major = ellipse.x * (-sign * ellipse.x.dot(s.axis()).signum());
    let minor = ellipse.y * s.axis().cross(major).dot(ellipse.y).signum();
    let phases = [
        major.dot(y).atan2(major.dot(x)),
        (-minor.dot(x)).atan2(minor.dot(y)),
    ];
    let angles = phases
        .into_iter()
        .flat_map(|p| nearby(p).chain(nearby(p - std::f64::consts::TAU.copysign(p))));
    for d in std::iter::once(x).chain(angles.map(|p| s.normal(p, 0.))) {
        if let Some(l) = low.tangent_height(s, d, base)
            && let Some(h) = high.tangent_height(s, d, base)
            && l < h
        {
            return Some(true);
        }
    }

    // Resolve a level rim against a coordinate-aligned excursion directly
    // when the center difference clears the extremum. At equality check
    // the subtraction residual before accepting the rounded product.
    if let Some(k) =
        z.0.iter()
            .position(|x| x.abs().to_bits() == 1_f64.to_bits())
        && z.0.iter().filter(|&&x| x != 0.).count() == 1
        && low.y.dot(z) == 0.
        && high.y.dot(z) == 0.
        && (low.x.dot(z) == 0. || high.x.dot(z) == 0.)
    {
        let height = (low.x.dot(z) * low.major).abs() + (high.x.dot(z) * high.major).abs();
        if gap > height {
            return None;
        }
        if gap.to_bits() == height.to_bits() {
            let a = high.center.0[k] * z.0[k];
            let b = low.center.0[k] * z.0[k];
            let tail = if a.abs() >= b.abs() {
                (a - gap) - b
            } else {
                a - (gap + b)
            };
            return Some(tail >= 0.);
        }
    }

    Some(false)
}

/// The whole-face area check cannot distinguish a tiny extra subtraction.
/// Check the guard polygons themselves. Once their boundaries are disjoint,
/// one point per pocket suffices to check containment and nesting. A wrapping
/// rim separates bands instead of enclosing a planar polygon.
pub(super) fn valid_pockets(
    topo: &Topology,
    face: &Face,
    uv: &super::FaceUv,
    band_windings: &[(WireId, f64)],
    pocket_wires: &[WireId],
) -> bool {
    use std::f64::consts::TAU;
    let winding = uv.boundary.u_winding();
    let wraps = winding.abs() >= TAU - super::WRAP_EPS;
    let rim = wraps.then(|| uv.boundary.clone().oriented_along_u());
    let Some(contact) = section_order(
        topo,
        face,
        wraps.then_some(winding),
        band_windings,
        pocket_wires,
    ) else {
        return false;
    };
    if let Some(rim) = &rim {
        if !contact && !valid_bands(rim, winding, &uv.bands, band_windings) {
            return false;
        }
    } else if !uv.bands.is_empty() || signed_area(&uv.boundary) <= 0. {
        // A full turn cannot be enclosed by a contractible patch.
        return false;
    }
    for (i, pocket) in uv.pockets.iter().enumerate() {
        // UvTrim excludes every pocket (no planar island parity).
        // Green must subtract each one before applying the face sense.
        if signed_area(pocket) >= 0. {
            return false;
        }
        let p = pocket.points[0];
        let contains = |other: &super::UvLoop| other.encloses_with(None, p.x(), p.y(), true);
        if !wraps && (!contains(&uv.boundary) || outlines_touch(pocket, &uv.boundary, false, false))
        {
            return false;
        }
        let mut inside = !wraps;
        for band in rim.iter().chain(&uv.bands) {
            if outlines_touch(pocket, band, false, true) {
                return false;
            }
            inside ^= band.strands_above(None, p.x(), p.y()) % 2 == 1;
        }
        if !inside {
            return false;
        }
        for other in &uv.pockets[..i] {
            let q = other.points[0];
            if contains(other)
                || pocket.encloses_with(None, q.x(), q.y(), true)
                || outlines_touch(pocket, other, false, false)
            {
                return false;
            }
        }
    }
    true
}

fn signed_area(outline: &super::UvLoop) -> f64 {
    let Some(&origin) = outline.points.first() else {
        return 0.;
    };
    let area = outline
        .points
        .windows(2)
        .map(|pair| remus_math::predicates::orient2d(origin, pair[0], pair[1]))
        .sum::<f64>()
        * 0.5;
    if area.is_finite() { area } else { 0. }
}

/// Disjoint single-turn rims enclose material in alternate bands. Each
/// must run in +u below material and -u above it. Count the other rims
/// above a point on this one, using the same parity as the trim.
fn valid_bands(
    rim: &super::UvLoop,
    winding: f64,
    bands: &[super::UvLoop],
    windings: &[(WireId, f64)],
) -> bool {
    use std::f64::consts::TAU;
    if bands.len().is_multiple_of(2) {
        return false;
    }
    let rims = || std::iter::once(rim).chain(bands);
    for (i, (band, turn)) in rims()
        .zip(std::iter::once(winding).chain(windings.iter().map(|&(_, turn)| turn)))
        .enumerate()
    {
        if (turn.abs() - TAU).abs() > super::WRAP_EPS {
            return false;
        }
        let p = band.points[0];
        let mut above = 0;
        for (j, other) in rims().enumerate() {
            if j < i && outlines_touch(band, other, true, true) {
                return false;
            }
            if j != i {
                above += other.strands_above(None, p.x(), p.y());
            }
        }
        if (turn > 0.) == above.is_multiple_of(2) {
            return false;
        }
    }
    true
}

/// Compare each pair of segments in the nearest periodic image. Shortest
/// angular steps span at most pi, so no farther image can overlap the pair.
/// Closed boxes and strict sidedness reject coincident and touching edges.
fn outlines_touch(
    first: &super::UvLoop,
    other: &super::UvLoop,
    first_wraps: bool,
    wraps: bool,
) -> bool {
    use remus_math::predicates::orient2d;
    use std::f64::consts::TAU;
    let (lo, hi) = other.v_extent();
    let same_side = |x: f64, y: f64| (x > 0. && y > 0.) || (x < 0. && y < 0.);
    for i in 0..first.points.len() {
        let (a, b) = first.crossing_segment(i, first_wraps);
        let bottom = a.y().min(b.y());
        let top = a.y().max(b.y());
        if top < lo || bottom > hi {
            continue;
        }
        for j in 0..other.points.len() {
            let (c, d) = other.crossing_segment(j, wraps);
            if top < c.y().min(d.y()) || bottom > c.y().max(d.y()) {
                continue;
            }
            let shift = TAU * super::unwrap_turns(a.x().midpoint(b.x()) - c.x().midpoint(d.x()));
            let c = Point2::new(c.x() + shift, c.y());
            let d = Point2::new(d.x() + shift, d.y());
            if a.x().max(b.x()) < c.x().min(d.x()) || a.x().min(b.x()) > c.x().max(d.x()) {
                continue;
            }
            if !same_side(orient2d(a, b, c), orient2d(a, b, d))
                && !same_side(orient2d(c, d, a), orient2d(c, d, b))
            {
                return true;
            }
        }
    }
    false
}

/// The face's contribution and vector area by Green's theorem, with the
/// certificate of its fitted edges.
///
/// `None` when a boundary edge is not a line, circle or ellipse (or, for a
/// moment reading, an on-surface NURBS curve; see the module docs), has no
/// stored domain, a fitted edge's two readings disagree or measure something
/// non-finite, or the boundary does not enclose positive area (an
/// orientation outside the convention this relies on): the caller keeps its
/// sampled path then.
pub(super) fn integrate<const AREA_ONLY: bool>(
    topo: &Topology,
    face: &Face,
    cylinder: &CylindricalSurface,
    rule: &IntegrationRule<'_>,
    sign: f64,
) -> Result<Option<GreenReading>, CheckError> {
    // The reading does not depend on the rule's order: within an operation
    // that keeps exact-trim readings, a second order reads the first's.
    exact_readings::read(topo, face, cylinder, rule, sign, AREA_ONLY, || {
        integrate_boundary(topo, face, cylinder, rule, sign, AREA_ONLY, false)
    })
}

// Select the edge accumulator after the shared domain and orientation checks.
#[inline(never)]
pub(super) fn integrate_boundary(
    topo: &Topology,
    face: &Face,
    cylinder: &CylindricalSurface,
    rule: &IntegrationRule<'_>,
    sign: f64,
    area_only: bool,
    project_sections: bool,
) -> Result<Option<GreenReading>, CheckError> {
    let fresh = || Accumulator {
        moments: rule.moments,
        ..Accumulator::default()
    };
    let mut acc = fresh();
    let Ok(axis) = cylinder.axis().normalize() else {
        return Ok(None);
    };
    let reading = Reading {
        cylinder,
        axis,
        reference: rule.reference,
        off_surface_limit: (NURBS_ON_SURFACE * cylinder.radius()).max(NURBS_ON_SURFACE_ABS),
    };
    // Fitted trims only for a moment reading (module docs).
    // `integrate_face_area` never asks for one area-only: it reads a fitted
    // face with its moments, whose volume the guard needs.
    let fitted_trims_allowed = !area_only;
    let mut fitted = FittedEdges::default();
    // Every term compared at its own dimension of this length: the radius,
    // plus how far the integration reference lies from the cylinder.
    let length_scale = cylinder.radius() + (cylinder.origin() - rule.reference).length();

    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let span = EdgeSpan {
                curve: edge.curve(),
                start: topo.vertex(edge.start())?.point(),
                end: topo.vertex(edge.end())?.point(),
            };
            let Ok((t0, t1)) = edge.strict_domain() else {
                return Ok(None);
            };
            let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
            // A reversed use runs the domain backwards.
            let direction = if oriented.is_forward() == (t0 <= t1) {
                1.0
            } else {
                -1.0
            };
            if !matches!(span.curve, EdgeCurve::NurbsCurve(_)) {
                let intervals: Vec<_> = pieces(lo, hi, EDGE_PIECES).collect();
                if !by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    reading.edge::<AREA_ONLY>(
                        &span,
                        direction,
                        &intervals,
                        &mut acc,
                        &mut EdgeMeasure::default(),
                        project_sections,
                    )
                ) {
                    return Ok(None);
                }
                continue;
            }
            if !fitted_trims_allowed {
                return Ok(None);
            }
            // A fitted trim is a spline: the rule is exact-to-round-off only
            // inside one knot span, and a parameterization that crowds its
            // turn into a few spans is under-resolved by equal pieces. Read
            // it span by span, then with every span halved, and keep it only
            // where the two agree.
            let EdgeCurve::NurbsCurve(nurbs) = span.curve else {
                return Ok(None);
            };
            let Some(((coarse, coarse_measure), (fine, fine_measure))) =
                fitted_readings::read(&reading, nurbs, lo, hi, direction, || {
                    reading.fitted_pair(&span, nurbs, lo, hi, direction, length_scale)
                })
            else {
                return Ok(None);
            };
            fitted.add(
                (&coarse, coarse_measure),
                (&fine, fine_measure),
                span.end_reach(lo, hi, rule.reference),
            );
            acc.absorb(&fine);
        }
    }
    Ok(finish(acc, sign, &fitted))
}

/// The reading `acc` sums, `None` when it encloses no positive area or its
/// fitted edges measured something non-finite.
pub(super) fn finish(acc: Accumulator, sign: f64, fitted: &FittedEdges) -> Option<GreenReading> {
    if !acc.area.is_finite() || acc.area <= 0.0 {
        return None;
    }
    let fitted_reading = fitted.summary();
    if fitted.count > 0 && fitted_reading.is_none() {
        return None;
    }
    let flux = acc.flux(sign);
    Some(GreenReading {
        contribution: acc.finish(sign),
        flux,
        fitted: fitted_reading,
    })
}

/// Whether two readings of one fitted edge agree in every term they carry
/// to [`FITTED_CONVERGENCE`], each against its own dimension of `length`:
/// area and vector area as length², volume and the surface-centroid sums as
/// length³, the first volume moments as length⁴ and the second as length⁵.
/// Comparing every term, not only area and volume, keeps a reading whose
/// higher moments are under-resolved from passing on a lucky cancellation.
pub(super) fn readings_agree(coarse: &Accumulator, fine: &Accumulator, length: f64) -> bool {
    let close = |a: f64, b: f64, power: i32| {
        (a - b).abs() <= FITTED_CONVERGENCE * (b.abs() + length.powi(power))
    };
    close(coarse.area, fine.area, 2)
        && close(coarse.nx, fine.nx, 2)
        && close(coarse.ny, fine.ny, 2)
        && close(coarse.nz, fine.nz, 2)
        && close(coarse.vol, fine.vol, 3)
        && close(coarse.cx, fine.cx, 3)
        && close(coarse.cy, fine.cy, 3)
        && close(coarse.cz, fine.cz, 3)
        && close(coarse.mx, fine.mx, 4)
        && close(coarse.my, fine.my, 4)
        && close(coarse.mz, fine.mz, 4)
        && close(coarse.qxx, fine.qxx, 5)
        && close(coarse.qyy, fine.qyy, 5)
        && close(coarse.qzz, fine.qzz, 5)
        && close(coarse.qxy, fine.qxy, 5)
        && close(coarse.qxz, fine.qxz, 5)
        && close(coarse.qyz, fine.qyz, 5)
}

/// One boundary edge's curve and end points.
pub(super) struct EdgeSpan<'a> {
    pub(super) curve: &'a EdgeCurve,
    pub(super) start: Point3,
    pub(super) end: Point3,
}

impl EdgeSpan<'_> {
    /// How far the edge's points at `lo` and `hi` lie from `reference`.
    pub(super) fn end_reach(&self, lo: f64, hi: f64, reference: Point3) -> [f64; 2] {
        [lo, hi].map(|t| {
            (self.curve.evaluate_with_endpoints(t, self.start, self.end) - reference).length()
        })
    }
}

/// Two adjacent control points of a unit-weight, degree-one fitted edge.
/// An integration piece can traverse the span in either direction.
struct LinearTrim<'a> {
    knots: &'a [f64],
    span: usize,
    points: &'a [Point3],
}

impl<'a> LinearTrim<'a> {
    fn containing(edge: &'a EdgeCurve, middle: f64) -> Option<Self> {
        let EdgeCurve::NurbsCurve(curve) = edge else {
            return None;
        };
        if curve.degree() != 1
            || curve.max_weight().to_bits() != 1.0_f64.to_bits()
            || !middle.is_finite()
        {
            return None;
        }
        let knots = curve.knots();
        let span =
            remus_math::nurbs::basis::find_span(curve.control_points().len(), 1, middle, knots);
        let range = span - 1..=span;
        if curve.weights()[range.clone()]
            .iter()
            .any(|w| w.to_bits() != 1.0_f64.to_bits())
        {
            return None;
        }
        let points = &curve.control_points()[range];
        // Two scaled basis terms have magnitude at most one each. Outside
        // this range evaluate() can choose its compensated position instead.
        if !points
            .iter()
            .flat_map(|p| p.0)
            .all(|x| x.abs() < f64::MAX / 8.0)
        {
            return None;
        }
        Some(Self {
            knots,
            span,
            points,
        })
    }

    fn sample(&self, parameter: f64) -> Option<(Point3, Vec3)> {
        if !(self.knots[self.span] < parameter && parameter < self.knots[self.span + 1]) {
            return None;
        }
        let mut basis = [0.0; 4];
        remus_math::nurbs::basis::ders_basis_funs_first_into(
            self.span, parameter, 1, self.knots, &mut basis,
        );
        let [left, right, d_left, d_right] = basis;
        if !left.is_normal() || !right.is_normal() || !d_right.is_finite() {
            return None;
        }
        // Curve evaluation scales by the largest homogeneous position term.
        // Derivatives use the curve's largest weight, which is one here.
        let scale = left.max(right);
        let (a, b) = (left / scale, right / scale);
        let (start, end) = (self.points[0], self.points[1]);
        let position = remus_math::vec::Position(std::array::from_fn(|axis| {
            ((0.0 + a * start.0[axis]) + b * end.0[axis]) / (a + b)
        }));
        let weight = left + right;
        let weight_derivative = (0.0 + d_left) + d_right;
        let tangent = remus_math::vec::Vector(std::array::from_fn(|axis| {
            let value = ((0.0 + left * start.0[axis]) + right * end.0[axis]) / weight;
            let derivative = (0.0 + d_left * start.0[axis]) + d_right * end.0[axis];
            (derivative - weight_derivative * value) / weight
        }));
        Some((position, tangent))
    }
}

/// What every edge of one face is read against.
struct Reading<'a> {
    cylinder: &'a CylindricalSurface,
    axis: Vec3,
    reference: Point3,
    off_surface_limit: f64,
}

impl Reading<'_> {
    fn fitted_pair(
        &self,
        span: &EdgeSpan<'_>,
        nurbs: &NurbsCurve,
        lo: f64,
        hi: f64,
        direction: f64,
        length_scale: f64,
    ) -> Option<fitted_readings::Pair> {
        let (coarse_pieces, fine_pieces) = (
            knot_pieces(nurbs.knots(), lo, hi, 1),
            knot_pieces(nurbs.knots(), lo, hi, 2),
        );
        // Every term, even for a volume-only rule: the edge is kept on
        // the same agreement whatever the request, so a volume-only
        // reading takes the path the full one takes, bit for bit.
        let (mut coarse, mut fine) = (Accumulator::default(), Accumulator::default());
        let (mut coarse_measure, mut fine_measure) =
            (EdgeMeasure::default(), EdgeMeasure::default());
        if !self.edge::<false>(
            span,
            direction,
            &coarse_pieces,
            &mut coarse,
            &mut coarse_measure,
            true,
        ) || !self.edge::<false>(
            span,
            direction,
            &fine_pieces,
            &mut fine,
            &mut fine_measure,
            true,
        ) {
            return None;
        }
        let converged = readings_agree(&coarse, &fine, length_scale);
        if !converged {
            return None;
        }
        Some(((coarse, coarse_measure), (fine, fine_measure)))
    }

    /// Add `−∮ F du` along `span` over `intervals` (run in `direction`), one
    /// Gauss–Legendre rule per interval, and what its points read of the edge
    /// to `measure`. `false` when the edge is not a curve this path reads, or
    /// a fitted point lies off the surface.
    fn edge<const AREA_ONLY: bool>(
        &self,
        span: &EdgeSpan<'_>,
        direction: f64,
        intervals: &[(f64, f64)],
        acc: &mut Accumulator,
        measure: &mut EdgeMeasure,
        project: bool,
    ) -> bool {
        let mut scratch = DerivativeScratch::new();
        let edge_points = gauss_legendre_points(EDGE_ORDER);
        let axial_points = gauss_legendre_points(AXIAL_ORDER);
        let cylinder = self.cylinder;
        for &(p0, p1) in intervals {
            let half = (p1 - p0) / 2.0;
            let mid = p0 + half;
            let linear = LinearTrim::containing(span.curve, mid);
            for gp in edge_points {
                let t = half.mul_add(gp.x, mid);
                let (point, dp_dt) =
                    if let Some(sample) = linear.as_ref().and_then(|line| line.sample(t)) {
                        sample
                    } else {
                        let point = span.curve.evaluate_with_endpoints(t, span.start, span.end);
                        let Some(tangent) = velocity(span.curve, t, span.start, span.end) else {
                            return false;
                        };
                        (point, tangent)
                    };
                // The angular rate of the projected point: ∂P/∂u has the
                // radius's length, so a point at radial distance ρ moves in u
                // at r/ρ times `dp·∂P/∂u / |∂P/∂u|²`. Exact trims lie on the
                // surface (ρ = r) and keep the plain quotient. A center
                // displaced by placement rounding needs the same correction
                // as a fitted section: even a small rate bias accumulates
                // across the rims of several narrow pockets.
                let (rate_scale, off) = if project {
                    let offset = point - cylinder.origin();
                    let rho = (offset - self.axis * offset.dot(self.axis)).length();
                    let off = (rho - cylinder.radius()).abs();
                    if off > self.off_surface_limit {
                        return false;
                    }
                    (cylinder.radius() / rho, off)
                } else {
                    (1.0, 0.0)
                };
                let (u, v) = cylinder.project_point(point);
                let (_, du_vec, dv_vec, _, _) =
                    cylinder.span_hinted_point_and_partials_with_scratch(u, v, &mut scratch);
                let du_dt = rate_scale * dp_dt.dot(du_vec) / du_vec.dot(du_vec);
                // The radial projection keeps the axial rate.
                let dv_dt = dp_dt.dot(dv_vec) / dv_vec.dot(dv_vec);
                measure.add(
                    gp.w * half,
                    off,
                    dp_dt.length(),
                    (du_vec * du_dt + dv_vec * dv_dt).length(),
                );
                // −∮ F du, F(u, v) = v ∫₀¹ f(u, v s) ds.
                let line_weight = -(direction * gp.w * half) * du_dt * v;
                for sp in axial_points {
                    let s = 0.5 * (sp.x + 1.0);
                    acc.add::<_, AREA_ONLY>(
                        cylinder,
                        u,
                        v * s,
                        line_weight * 0.5 * sp.w,
                        self.reference,
                        &mut scratch,
                    );
                }
            }
        }
        true
    }
}

#[cfg(test)]
mod linear_span_tests {
    #![allow(clippy::unwrap_used)]

    use super::gauss_legendre_points;
    use super::{EdgeCurve, LinearTrim, Point3, velocity};
    use remus_math::nurbs::curve::NurbsCurve;

    #[test]
    fn unit_linear_samples_match_curve_and_velocity_across_internal_breaks() {
        for (origin, width, scale) in [
            (0.0, 1.0, 1.0),
            (-2.0, 0.125, 1e-180),
            (1e90, 1e80, 1e120),
            (-1e-90, 1e-90, 1e-75),
        ] {
            let mid = origin + width;
            let end = mid + width;
            let e = EdgeCurve::NurbsCurve(
                NurbsCurve::new(
                    1,
                    vec![origin, origin, mid, mid, end, end],
                    vec![
                        Point3::new(-0.0, -scale, 0.5 * scale),
                        Point3::new(scale, 0.0, 0.75 * scale),
                        Point3::new(-scale, scale, -0.5 * scale),
                        Point3::new(scale, -scale, -0.75 * scale),
                    ],
                    vec![1.0; 4],
                )
                .unwrap(),
            );
            let dummy = Point3::new(0.0, 0.0, 0.0);
            for (lo, hi) in [(origin, mid), (mid, end)] {
                let half = (hi - lo) / 2.0;
                let center = lo + half;
                let span = LinearTrim::containing(&e, center).unwrap();
                assert!(span.sample(lo).is_none() && span.sample(hi).is_none());
                for gp in gauss_legendre_points(16) {
                    let t = half.mul_add(gp.x, center);
                    let (p, v) = span.sample(t).unwrap();
                    assert_eq!(
                        p.0.map(f64::to_bits),
                        e.evaluate_with_endpoints(t, dummy, dummy)
                            .0
                            .map(f64::to_bits)
                    );
                    assert_eq!(
                        v.0.map(f64::to_bits),
                        velocity(&e, t, dummy, dummy).unwrap().0.map(f64::to_bits)
                    );
                }
            }
        }
    }

    #[test]
    fn rational_and_extreme_position_inputs_retain_general_evaluation() {
        for (scale, weights) in [(1.0, vec![0.5, 1.0]), (f64::MAX / 4.0, vec![1.0; 2])] {
            let e = EdgeCurve::NurbsCurve(
                NurbsCurve::new(
                    1,
                    vec![0.0, 0.0, 1.0, 1.0],
                    vec![Point3::new(scale, 1.0, 2.0), Point3::new(scale, 2.0, 1.0)],
                    weights,
                )
                .unwrap(),
            );
            assert!(LinearTrim::containing(&e, 0.5).is_none());
        }
    }
}
