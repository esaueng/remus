//! Faces of two perpendicular cylinders read on their exact sections,
//! against independent closed forms.
//!
//! Whole faces are composed here from edge readings, as a face's own wires
//! would compose them: the bicylinder (the solid inside both cylinders) from
//! the smaller cylinder's band between both sections and the larger one's
//! two caps, each bounded by one; its half above the crossing plane (towards
//! the branch's axis) with the plane's circle, arcs and rulings added. The
//! oracles share nothing with the reading:
//!
//! * the bicylinder's volume and both cylinders' areas inside it in complete
//!   elliptic integrals, computed by the arithmetic–geometric mean;
//! * the half's volume by #2456's oracle of the pipe tee
//!   (`crates/io/tests/regress_pipe_tee_wall_resize.rs`): the run–branch
//!   overlap by cross-sections in closed form, one Simpson quadrature along
//!   the branch's axis, ported verbatim;
//! * which side of a trim a face lies on, by the cylinders' inequalities.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::analytic_intersection::{
    PerpendicularCylinderSection, PerpendicularCylinderSectionCurve,
    exact_perpendicular_cylinder_sections,
};
use remus_math::curves::Circle3D;
use remus_math::nurbs::surface::DerivativeScratch;
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::{ParametricCurve, ParametricSurface};
use remus_math::vec::{Point3, Vec3};

use super::super::{EDGE_PIECES, FittedEdges, GreenReading, finish, pieces};
use super::{
    Accumulator, MAX_PIECES, NumericalQuadrature, OrientedTrim, Reader, SECTION_TOLERANCE,
    SectionEdgeReading, SectionRefusal, SectionUse, read_curve, read_section_edge, supports,
};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

// ---------------------------------------------------------------------------
// Independent oracles.

/// `(K(k), E(k))` for modulus `k` and complementary modulus `kp`, by the
/// arithmetic–geometric mean.
fn complete_elliptic(k: f64, kp: f64) -> (f64, f64) {
    let (mut a, mut b) = (1.0_f64, kp);
    let mut weight = 0.5;
    let mut sum = weight * k * k;
    for _ in 0..64 {
        let c = 0.5 * (a - b);
        let next = 0.5 * (a + b);
        b = (a * b).sqrt();
        a = next;
        weight *= 2.0;
        sum += weight * c * c;
        if c.abs() <= 1e-17 * a {
            break;
        }
    }
    let big_k = PI / (2.0 * a);
    (big_k, big_k * (1.0 - sum))
}

/// The bicylinder of radii `r ≤ R`: its volume, the smaller cylinder's area
/// inside the larger, and the larger's inside the smaller.
///
/// With `k = r / R`: `V = (8/3) R ((R² + r²) E − (R² − r²) K)`, the band
/// `∫₀^{2π} 2 √(R² − r² sin² t) r dt = 8 r R E`, and the two caps
/// `8 R² (E − k'² K)`.
pub(super) fn bicylinder(r1: f64, r2: f64) -> (f64, f64, f64) {
    let (r, big) = (r1.min(r2), r1.max(r2));
    if r.to_bits() == big.to_bits() {
        // k = 1: E = 1, and (R² − r²) K vanishes with k'.
        return (16.0 * r.powi(3) / 3.0, 8.0 * r * r, 8.0 * r * r);
    }
    let k = r / big;
    let kp = ((big - r) * (big + r)).sqrt() / big;
    let (big_k, e) = complete_elliptic(k, kp);
    let volume = 8.0 / 3.0 * big * ((big * big + r * r) * e - (big - r) * (big + r) * big_k);
    (
        volume,
        8.0 * r * big * e,
        8.0 * big * big * kp.mul_add(-kp * big_k, e),
    )
}

/// #2456's oracle, verbatim: `A(a, R)`, the area of the disc of radius `R`
/// within the strip `|y| ≤ a`.
fn disc_within_strip(a: f64, big_r: f64) -> f64 {
    if a >= big_r {
        PI * big_r * big_r
    } else {
        2.0 * (a * (big_r * big_r - a * a).sqrt() + big_r * big_r * (a / big_r).asin())
    }
}

/// #2456's oracle, verbatim: `∫₀^r A(√(r² − z²), R) dz`, the volume of a
/// run of radius `r` and a branch of radius `R` both hold on the branch's
/// side of the crossing plane.
fn strip_disc_overlap(r: f64, big_r: f64) -> f64 {
    let integrand = |theta: f64| disc_within_strip(r * theta.cos(), big_r) * r * theta.cos();
    let simpson = |from: f64, to: f64| {
        const PANELS: usize = 1 << 14;
        #[allow(clippy::cast_precision_loss)]
        let h = (to - from) / PANELS as f64;
        let mut sum = integrand(from) + integrand(to);
        for i in 1..PANELS {
            #[allow(clippy::cast_precision_loss)]
            let t = (i as f64).mul_add(h, from);
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * integrand(t);
        }
        sum * h / 3.0
    };
    if r > big_r {
        let kink = (big_r / r).acos();
        simpson(0.0, kink) + simpson(kink, PI / 2.0)
    } else {
        simpson(0.0, PI / 2.0)
    }
}

#[test]
fn oracles_agree() {
    // Equal radii: the Steinmetz solid 16r³/3, each cylinder's part 8r².
    let (v, band, caps) = bicylinder(15.0, 15.0);
    assert!((v - 16.0 * 15.0_f64.powi(3) / 3.0).abs() < 1e-12 * v);
    assert!((band - 8.0 * 225.0).abs() < 1e-12 * band);
    assert!((caps - 8.0 * 225.0).abs() < 1e-12 * caps);
    // `8 r² R ∫₀^{π/2} cos² θ √(1 − k² sin² θ) dθ` (with `t = r sin θ`) by
    // composite Simpson on its smooth integrand.
    for (r, big) in [(1.0, 40.0), (7.3, 10.0), (12.0, 15.0)] {
        let k = r / big;
        let f = |theta: f64| {
            let (s, c) = theta.sin_cos();
            c * c * (1.0 - k * k * s * s).sqrt()
        };
        let panels = 4096;
        let h = FRAC_PI_2 / f64::from(panels);
        let mut sum = f(0.0) + f(FRAC_PI_2);
        for i in 1..panels {
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(h * f64::from(i));
        }
        let simpson = 8.0 * r * r * big * sum * h / 3.0;
        let (v, _, _) = bicylinder(r, big);
        assert!(
            (v - simpson).abs() < 1e-12 * v,
            "{r} {big}: {v} vs {simpson}"
        );
    }
    // The two volume oracles, in both orders.
    for (r, big) in [(12.0, 15.0), (15.0, 12.0), (7.3, 10.0), (5.0, 25.0)] {
        let (v, _, _) = bicylinder(r, big);
        let half = strip_disc_overlap(r, big);
        assert!(
            (2.0 * half - v).abs() < 1e-9 * v,
            "{r} {big}: {half} vs {v}"
        );
    }
}

// ---------------------------------------------------------------------------
// Composition.

/// A straight segment from `from` to `to` over `[0, 1]`.
struct Segment {
    from: Point3,
    to: Point3,
}

impl ParametricCurve for Segment {
    fn evaluate(&self, t: f64) -> Point3 {
        self.from + (self.to - self.from) * t
    }
    fn tangent(&self, _t: f64) -> Vec3 {
        self.to - self.from
    }
    fn domain(&self) -> (f64, f64) {
        (0.0, 1.0)
    }
    fn derivative_pair(&self, _t: f64) -> Option<(Vec3, Vec3)> {
        Some((self.to - self.from, Vec3::new(0.0, 0.0, 0.0)))
    }
}

/// `p`'s distance from `cylinder`'s axis less its radius.
fn radial_excess(cylinder: &CylindricalSurface, p: Point3) -> f64 {
    let axis = cylinder.axis();
    let d = p - cylinder.origin();
    (d - axis * d.dot(axis)).length() - cylinder.radius()
}

/// The trim of `curve` over `[lo, hi]` run so the face lies on its left in
/// `support`'s `(u, v)`, the face being where `inside` holds: a step off
/// the trim to the left and to the right, on the support, decides where
/// exactly one lands in the face (a face can be thinner than a step where a
/// section nears its other branch, so smaller steps and other points along
/// the trim are tried).
fn orient(
    support: &CylindricalSurface,
    curve: &dyn ParametricCurve,
    lo: f64,
    hi: f64,
    inside: &dyn Fn(Point3) -> bool,
) -> OrientedTrim {
    let mut scratch = DerivativeScratch::new();
    for fraction in [0.5, 0.3, 0.7, 0.15, 0.85] {
        let t = (hi - lo).mul_add(fraction, lo);
        let p = curve.evaluate(t);
        let (dp, _) = curve.derivative_pair(t).unwrap();
        let (u, v) = support.project_point(p);
        let (_, su, sv, _, _) =
            support.span_hinted_point_and_partials_with_scratch(u, v, &mut scratch);
        let (du, dv) = (dp.dot(su) / su.dot(su), dp.dot(sv) / sv.dot(sv));
        let (a, b) = (-dv, du);
        for size in [1e-3, 1e-5, 1e-7] {
            let step = size * support.radius() / (su * a + sv * b).length();
            let left = inside(support.evaluate(u + a * step, v + b * step));
            let right = inside(support.evaluate(u - a * step, v - b * step));
            if left != right {
                return if left {
                    OrientedTrim { start: lo, end: hi }
                } else {
                    OrientedTrim { start: hi, end: lo }
                };
            }
        }
    }
    panic!("no step off the trim [{lo}, {hi}] decides its side");
}

/// A face of `support` read on `boundary`, with the sign that makes its
/// normal point out of material lying inside `support`.
struct FaceReading {
    reading: GreenReading,
    quadrature: NumericalQuadrature,
}

fn read_face(
    support: &CylindricalSurface,
    boundary: &[(&dyn ParametricCurve, OrientedTrim)],
    reference: Point3,
) -> Result<Option<FaceReading>, SectionRefusal> {
    let mut acc = Accumulator::default();
    let mut quadrature = NumericalQuadrature::default();
    for &(curve, trim) in boundary {
        let edge = read_curve(support, curve, trim, reference, MAX_PIECES)?;
        acc.absorb(&edge.reading);
        quadrature.merge(&edge.quadrature);
    }
    // Material inside the support: the outward normal points away from the
    // axis. `Su × Sv` at any point says which way the chart's normal runs.
    let mut scratch = DerivativeScratch::new();
    let (p, su, sv, _, _) =
        support.span_hinted_point_and_partials_with_scratch(0.3, 0.0, &mut scratch);
    let d = p - support.origin();
    let radial = d - support.axis() * d.dot(support.axis());
    let sign = if su.cross(sv).dot(radial) > 0.0 {
        1.0
    } else {
        -1.0
    };
    Ok(
        finish(acc, sign, &FittedEdges::default()).map(|reading| FaceReading {
            reading,
            quadrature,
        }),
    )
}

/// The run (axis `a`) and branch (axis `b`) cylinders crossing at `center`,
/// and their two sections.
struct Pair {
    run: CylindricalSurface,
    branch: CylindricalSurface,
    center: Point3,
    sections: [PerpendicularCylinderSection; 2],
}

fn pair(run: f64, branch: f64, center: Point3, a: Vec3, b: Vec3) -> Pair {
    let run = CylindricalSurface::with_ref_dir(center - a * 24.0, a, run, b).unwrap();
    let branch = CylindricalSurface::with_ref_dir(center + b * 15.0, b, branch, a).unwrap();
    let sections = exact_perpendicular_cylinder_sections(&run, &branch)
        .unwrap()
        .expect("a qualified pair");
    Pair {
        run,
        branch,
        center,
        sections,
    }
}

/// The stored edge carrier of one of `pair`'s sections.
fn carrier(pair: &Pair, s: &PerpendicularCylinderSection) -> PerpendicularCylinderSectionCurve {
    PerpendicularCylinderSectionCurve::from_section(&pair.run, &pair.branch, s)
        .unwrap()
        .expect("unequal radii give a quartic carrier")
}

/// `trim` of `carrier` read on `support` through the edge entry point, used
/// between the points the trim's ends evaluate to.
fn read_use(
    support: &CylindricalSurface,
    carrier: &PerpendicularCylinderSectionCurve,
    trim: OrientedTrim,
    reference: Point3,
) -> Result<SectionEdgeReading, SectionRefusal> {
    let section = carrier.section();
    let edge = SectionUse {
        carrier,
        trim,
        closed: false,
        from: (section.evaluate(trim.start), 0.0),
        to: (section.evaluate(trim.end), 0.0),
    };
    read_section_edge(support, &edge, reference)
}

/// Another chart of `cylinder`: its origin `shift` along the axis, its
/// axis reversed when `flip`, its seam toward `ref_dir`.
fn chart(
    cylinder: &CylindricalSurface,
    shift: f64,
    flip: bool,
    ref_dir: Vec3,
) -> CylindricalSurface {
    let axis = if flip {
        -cylinder.axis()
    } else {
        cylinder.axis()
    };
    CylindricalSurface::with_ref_dir(
        cylinder.origin() + cylinder.axis() * shift,
        axis,
        cylinder.radius(),
        ref_dir,
    )
    .unwrap()
}

/// The charts each pipe is read in: `(small, large)` when given, else the
/// pair's own.
struct Charts {
    small: CylindricalSurface,
    large: CylindricalSurface,
}

impl Pair {
    fn small_large(&self) -> (&CylindricalSurface, &CylindricalSurface) {
        if self.branch.radius() < self.run.radius() {
            (&self.branch, &self.run)
        } else {
            (&self.run, &self.branch)
        }
    }

    fn charts(&self) -> Charts {
        let (small, large) = self.small_large();
        Charts {
            small: small.clone(),
            large: large.clone(),
        }
    }

    /// The bicylinder's three faces, read about `reference`: the smaller
    /// cylinder's band between both sections (each trimmed from `phase`
    /// over a whole turn) and the larger one's caps. `(volume, band area,
    /// caps area, vector area, first moments)`.
    fn read_bicylinder(&self, charts: &Charts, reference: Point3, phase: f64) -> Bicylinder {
        let (small, large) = self.small_large();
        let (small, large) = (small.clone(), large.clone());
        let in_small = move |p: Point3| radial_excess(&small, p) < 0.0;
        let in_large = move |p: Point3| radial_excess(&large, p) < 0.0;
        let trims: Vec<_> = self
            .sections
            .iter()
            .map(|s| {
                let curve: &dyn ParametricCurve = s;
                (
                    curve,
                    orient(&charts.small, curve, phase, phase + TAU, &in_large),
                    orient(&charts.large, curve, phase, phase + TAU, &in_small),
                )
            })
            .collect();
        let band = read_face(
            &charts.small,
            &[(trims[0].0, trims[0].1), (trims[1].0, trims[1].1)],
            reference,
        )
        .unwrap()
        .expect("the band encloses positive area");
        let caps: Vec<_> = trims
            .iter()
            .map(|&(curve, _, trim)| {
                read_face(&charts.large, &[(curve, trim)], reference)
                    .unwrap()
                    .expect("a cap encloses positive area")
            })
            .collect();
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let mut total = Bicylinder {
            volume: 0.0,
            band_area: band.reading.contribution.area,
            caps_area: 0.0,
            flux: zero,
            moments: zero,
            pieces: 0,
        };
        for face in std::iter::once(&band).chain(&caps) {
            let c = &face.reading.contribution;
            total.volume += c.volume;
            total.flux += face.reading.flux;
            total.moments += Vec3::new(c.volume_moment_x, c.volume_moment_y, c.volume_moment_z);
            assert!(face.quadrature.estimated_error <= 3.0 * SECTION_TOLERANCE);
            total.pieces += face.quadrature.pieces;
        }
        total.caps_area = caps.iter().map(|f| f.reading.contribution.area).sum();
        total
    }

    /// The bicylinder's half on the branch's side of the crossing plane,
    /// read about the crossing (where the plane's own face adds no volume):
    /// the smaller cylinder's band and the larger one's caps, each cut at
    /// the plane by the section's upper trims, the plane's circle, arcs of
    /// it and rulings.
    #[allow(clippy::too_many_lines)]
    fn read_upper_half(&self, charts: &Charts) -> f64 {
        let up = self.branch.axis();
        let center = self.center;
        let height = move |p: Point3| (p - center).dot(up);
        let (run, branch) = (self.run.clone(), self.branch.clone());
        let in_run = move |p: Point3| radial_excess(&run, p) < 0.0 && height(p) > 0.0;
        let in_branch = move |p: Point3| radial_excess(&branch, p) < 0.0 && height(p) > 0.0;
        let mut volume = 0.0;
        if self.branch.radius() < self.run.radius() {
            // The branch's band up to its one upper loop, the run's cap
            // inside it.
            let loop_ = &self.sections[0];
            let (lo, hi) = loop_.upper_domain().unwrap();
            assert_eq!((lo, hi), (0.0, TAU));
            assert_eq!(self.sections[1].upper_domain(), None);
            let rim = Circle3D::new(center, up, self.branch.radius()).unwrap();
            let band = read_face(
                &charts.small,
                &[
                    (loop_, orient(&charts.small, loop_, lo, hi, &in_run)),
                    (&rim, orient(&charts.small, &rim, 0.0, TAU, &in_run)),
                ],
                center,
            )
            .unwrap()
            .unwrap();
            let cap = read_face(
                &charts.large,
                &[(loop_, orient(&charts.large, loop_, lo, hi, &in_branch))],
                center,
            )
            .unwrap()
            .unwrap();
            volume += band.reading.contribution.volume + cap.reading.contribution.volume;
            return volume;
        }
        // The run is the smaller (or equal) pipe: each section has one upper
        // arc between two feet on the plane.
        let arcs: Vec<_> = self
            .sections
            .iter()
            .map(|s| {
                let (lo, hi) = s.upper_domain().unwrap();
                let side = (s.evaluate(lo.midpoint(hi)) - center).dot(self.run.axis());
                assert!(side.abs() > 0.5 * self.run.radius());
                (s, lo, hi, side.signum())
            })
            .collect();
        // The run's band: both arcs and the rulings joining their feet.
        let mut band: Vec<(&dyn ParametricCurve, OrientedTrim)> = Vec::new();
        for &(s, lo, hi, _) in &arcs {
            band.push((s, orient(&charts.small, s, lo, hi, &in_branch)));
        }
        let feet = |i: usize| {
            let (s, lo, hi, _) = arcs[i];
            [s.evaluate(lo), s.evaluate(hi)]
        };
        let rulings: Vec<Segment> = feet(0)
            .into_iter()
            .filter_map(|from| {
                let to = feet(1)
                    .into_iter()
                    .min_by(|p, q| (*p - from).length().total_cmp(&(*q - from).length()))
                    .unwrap();
                // Equal radii pinch: the arcs share their feet.
                ((to - from).length() > 1e-9 * self.run.radius()).then_some(Segment { from, to })
            })
            .collect();
        let ruling_trims: Vec<_> = rulings
            .iter()
            .map(|r| orient(&charts.small, r, 0.0, 1.0, &in_branch))
            .collect();
        for (r, &trim) in rulings.iter().zip(&ruling_trims) {
            band.push((r, trim));
        }
        volume += read_face(&charts.small, &band, center)
            .unwrap()
            .unwrap()
            .reading
            .contribution
            .volume;
        // The branch's caps: each arc and the plane circle's arc through its
        // side of the run's axis.
        for &(s, lo, hi, side) in &arcs {
            let rim =
                Circle3D::new_with_ref(center, up, self.branch.radius(), self.run.axis() * side)
                    .unwrap();
            let wrap = |t: f64| if t > PI { t - TAU } else { t };
            let (a, b) = (
                wrap(rim.project(s.evaluate(lo))),
                wrap(rim.project(s.evaluate(hi))),
            );
            let (from, to) = (a.min(b), a.max(b));
            assert!(from < 0.0 && to > 0.0);
            let cap = read_face(
                &charts.large,
                &[
                    (s, orient(&charts.large, s, lo, hi, &in_run)),
                    (&rim, orient(&charts.large, &rim, from, to, &in_run)),
                ],
                center,
            )
            .unwrap()
            .unwrap();
            volume += cap.reading.contribution.volume;
        }
        volume
    }
}

#[derive(Debug)]
struct Bicylinder {
    volume: f64,
    band_area: f64,
    caps_area: f64,
    flux: Vec3,
    moments: Vec3,
    pieces: usize,
}

/// A direction square to `axis`, `angle` round it from a fixed one.
fn turned(axis: Vec3, angle: f64) -> Vec3 {
    let p = axis
        .cross(if axis.x().abs() < 0.9 { X } else { Y })
        .normalize()
        .unwrap();
    let q = axis.cross(p);
    p * angle.cos() + q * angle.sin()
}

fn rotated_axes() -> (Vec3, Vec3) {
    (
        Vec3::new(1.0, 2.0, 2.0).normalize().unwrap(),
        Vec3::new(2.0, 1.0, -2.0).normalize().unwrap(),
    )
}

fn assert_close(label: &str, value: f64, target: f64, relative: f64) {
    assert!(
        (value - target).abs() <= relative * target.abs(),
        "{label}: {value} vs {target} ({:.2e} relative)",
        (value - target).abs() / target.abs()
    );
}

// ---------------------------------------------------------------------------
// Readings.

#[test]
fn bicylinder_matches_its_elliptic_closed_forms_in_both_radius_orders() {
    let (a, b) = rotated_axes();
    let placements = [
        (Point3::new(0.0, 0.0, 0.0), X, Z),
        (Point3::new(11.0, -7.0, 9.0), a, b),
        (Point3::new(2e4, -3e4, 1e4), a, -b),
    ];
    for (run, branch) in [
        (10.0, 15.0),
        (15.0, 10.0),
        (12.0, 15.0),
        (15.0, 12.0),
        (7.3, 10.0),
        (1.0, 40.0),
        (40.0, 1.0),
    ] {
        let (volume, band_area, caps_area) = bicylinder(run, branch);
        for &(center, a, b) in &placements {
            let pair = pair(run, branch, center, a, b);
            for offset in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(3.0, -4.0, 5.0)] {
                let reference = center + offset;
                let label = format!("run {run} branch {branch} at {center:?} about +{offset:?}");
                let read = pair.read_bicylinder(&pair.charts(), reference, 0.0);
                assert_close(&format!("{label}: volume"), read.volume, volume, 1e-11);
                assert_close(&format!("{label}: band"), read.band_area, band_area, 1e-11);
                assert_close(&format!("{label}: caps"), read.caps_area, caps_area, 1e-11);
                // A closed surface: no vector area, and the first moments of
                // a solid symmetric about the crossing.
                let size = run.max(branch);
                assert!(
                    read.flux.length() <= 1e-11 * size * size,
                    "{label}: {:?}",
                    read.flux
                );
                let moments = (center - reference) * volume;
                assert!(
                    (read.moments - moments).length() <= 1e-10 * volume * (size + offset.length()),
                    "{label}: moments {:?} vs {moments:?}",
                    read.moments
                );
            }
        }
    }
}

#[test]
fn upper_half_matches_the_pipe_tee_oracle() {
    // The tee's radii (outer 15, bore 12) and #2456's resized walls.
    for (run, branch) in [
        (15.0, 15.0),
        (12.0, 12.0),
        (15.0, 12.0),
        (12.0, 15.0),
        (14.0, 15.0),
        (15.0, 20.0),
        (15.0, 25.0),
        (12.0, 5.0),
        (12.0, 11.5),
        (15.5, 15.0),
    ] {
        let target = strip_disc_overlap(run, branch);
        let (whole, _, _) = bicylinder(run, branch);
        for (center, a, b) in [
            (Point3::new(0.0, 0.0, 0.0), X, Z),
            (
                Point3::new(11.0, -7.0, 9.0),
                rotated_axes().0,
                rotated_axes().1,
            ),
        ] {
            let pair = pair(run, branch, center, a, b);
            let half = pair.read_upper_half(&pair.charts());
            let label = format!("run {run} branch {branch} at {center:?}");
            assert_close(&format!("{label}: #2456 oracle"), half, target, 1e-9);
            assert_close(
                &format!("{label}: half the bicylinder"),
                half,
                0.5 * whole,
                1e-11,
            );
        }
    }
}

#[test]
fn seams_charts_and_trim_phases_read_alike() {
    let (a, b) = rotated_axes();
    for (run, branch) in [(12.0, 15.0), (15.0, 12.0)] {
        let pair = pair(run, branch, Point3::new(11.0, -7.0, 9.0), a, b);
        let (volume, band_area, caps_area) = bicylinder(run, branch);
        let (small, large) = pair.small_large();
        let reference = pair.center + Vec3::new(1.0, 2.0, -3.0);
        // The seam turned round the axis (through the middle of every
        // trim), the origin slid along it, the axis reversed.
        for (k, angle) in [0.0, 1.0, 2.5, 4.0, 5.5, -0.7].into_iter().enumerate() {
            for (shift, flip) in [(0.0, false), (1e3, false), (-250.0, true), (37.5, true)] {
                let charts = Charts {
                    small: chart(small, shift, flip, turned(small.axis(), angle)),
                    large: chart(large, -shift, !flip, turned(large.axis(), 0.5 - angle)),
                };
                for phase in [0.0, 0.3, -1.0, 2.0, -3.0] {
                    let label =
                        format!("{run}/{branch} chart {k} shift {shift} flip {flip} phase {phase}");
                    let read = pair.read_bicylinder(&charts, reference, phase);
                    // A chart origin 1e3 along the axis reads every edge with
                    // `v` that large, which the faces then cancel.
                    let relative = if shift.abs() > 100.0 { 1e-9 } else { 1e-11 };
                    assert_close(&format!("{label}: volume"), read.volume, volume, relative);
                    assert_close(
                        &format!("{label}: band"),
                        read.band_area,
                        band_area,
                        relative,
                    );
                    assert_close(
                        &format!("{label}: caps"),
                        read.caps_area,
                        caps_area,
                        relative,
                    );
                }
                let half = pair.read_upper_half(&charts);
                assert_close(
                    &format!("{run}/{branch} chart {k} shift {shift} flip {flip}: half"),
                    half,
                    0.5 * volume,
                    if shift.abs() > 100.0 { 1e-9 } else { 1e-11 },
                );
            }
        }
    }
}

#[test]
fn near_equal_radii_hold_the_closed_form() {
    let (a, b) = rotated_axes();
    for small in [15.0_f64, 12.0] {
        let mut larges: Vec<f64> = [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14]
            .iter()
            .map(|d| small * (1.0 + d))
            .collect();
        // One, four and 24 units in the last place apart: a corner narrower
        // than a seed piece's first Gauss node, which ungraded seeds read
        // `gap / 4r` low in whole and halves alike.
        let mut large = small;
        for ulps in 1..=24 {
            large = large.next_up();
            if matches!(ulps, 1 | 4 | 24) {
                larges.push(large);
            }
        }
        for large in larges {
            for (run, branch) in [(small, large), (large, small)] {
                let (volume, band_area, caps_area) = bicylinder(run, branch);
                for (center, a, b) in [
                    (Point3::new(0.0, 0.0, 0.0), X, Z),
                    (Point3::new(11.0, -7.0, 9.0), a, b),
                ] {
                    let pair = pair(run, branch, center, a, b);
                    let label = format!("run {run} branch {branch} at {center:?}");
                    for phase in [0.0, 0.3] {
                        let read = pair.read_bicylinder(&pair.charts(), center, phase);
                        assert_close(
                            &format!("{label} phase {phase}: volume"),
                            read.volume,
                            volume,
                            1e-11,
                        );
                        assert_close(
                            &format!("{label} phase {phase}: band"),
                            read.band_area,
                            band_area,
                            1e-11,
                        );
                        assert_close(
                            &format!("{label} phase {phase}: caps"),
                            read.caps_area,
                            caps_area,
                            1e-11,
                        );
                        assert!(read.pieces <= 3 * MAX_PIECES);
                    }
                    let half = pair.read_upper_half(&pair.charts());
                    assert_close(&format!("{label}: half"), half, 0.5 * volume, 1e-11);
                }
            }
        }
    }
}

/// The parent module's fixed rule for conic trims ([`EDGE_PIECES`] equal
/// pieces of the 16-point rule) on the same per-point reduction.
fn fixed_rule(
    support: &CylindricalSurface,
    curve: &dyn ParametricCurve,
    trim: OrientedTrim,
    reference: Point3,
) -> Accumulator {
    let (lo, hi, direction) = trim.interval(false).unwrap();
    let reader = Reader {
        support,
        axis: support.axis(),
        curve,
        reference,
        direction,
        length: 1.0,
    };
    let mut scratch = DerivativeScratch::new();
    let mut acc = Accumulator::default();
    for (p0, p1) in pieces(lo, hi, EDGE_PIECES) {
        acc.absorb(&reader.piece(p0, p1, &mut scratch).unwrap());
    }
    acc
}

/// Assessment: the fixed conic rule reads a near-tangent section well only
/// where a piece break happens to fall on its closest approach. The
/// bicylinder's caps (on the larger cylinder, where `du/dt = r cos t / h`
/// turns across the corner) read with the rule's pieces aligned to the
/// closest approaches (`phase` 0) and not (`phase` 0.3); the adaptive
/// reading holds the closed form in both.
#[test]
fn fixed_conic_rule_misreads_a_near_tangent_section_off_its_breaks() {
    let mut worst_fixed: f64 = 0.0;
    for delta in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8] {
        let (run, branch) = (12.0, 12.0 * (1.0 + delta));
        let pair = pair(run, branch, Point3::new(0.0, 0.0, 0.0), X, Z);
        let (_, _, caps_area) = bicylinder(run, branch);
        let small = pair.run.clone();
        let in_small = move |p: Point3| radial_excess(&small, p) < 0.0;
        for phase in [0.0, 0.3] {
            let mut fixed = 0.0;
            let mut adaptive = 0.0;
            for s in &pair.sections {
                let trim = orient(&pair.branch, s, phase, phase + TAU, &in_small);
                fixed += fixed_rule(&pair.branch, s, trim, pair.center).area;
                adaptive += read_use(&pair.branch, &carrier(&pair, s), trim, pair.center)
                    .unwrap()
                    .reading
                    .area;
            }
            let fixed_error = (fixed - caps_area).abs() / caps_area;
            let adaptive_error = (adaptive - caps_area).abs() / caps_area;
            eprintln!(
                "delta {delta:.0e} phase {phase}: fixed rule {fixed_error:.2e}, adaptive {adaptive_error:.2e}"
            );
            assert!(
                adaptive_error < 1e-12,
                "delta {delta} phase {phase}: {adaptive_error}"
            );
            if phase != 0.0 {
                worst_fixed = worst_fixed.max(fixed_error);
            }
        }
    }
    assert!(
        worst_fixed > 1e-6,
        "the fixed rule held the closed form: {worst_fixed}"
    );
}

#[test]
fn reversed_trims_negate_an_edge_and_a_reversed_face_is_refused() {
    let pair = pair(
        12.0,
        15.0,
        Point3::new(11.0, -7.0, 9.0),
        rotated_axes().0,
        rotated_axes().1,
    );
    let reference = pair.center + Vec3::new(1.0, 0.0, 0.0);
    for s in &pair.sections {
        let s = &carrier(&pair, s);
        for support in [&pair.run, &pair.branch] {
            let forward = read_use(
                support,
                s,
                OrientedTrim {
                    start: -0.5,
                    end: 4.0,
                },
                reference,
            )
            .unwrap()
            .reading;
            let backward = read_use(
                support,
                s,
                OrientedTrim {
                    start: 4.0,
                    end: -0.5,
                },
                reference,
            )
            .unwrap()
            .reading;
            let scale = forward.area.abs().max(1.0);
            assert!((forward.area + backward.area).abs() <= 1e-13 * scale);
            assert!((forward.vol + backward.vol).abs() <= 1e-13 * scale * 30.0);
        }
    }
    // A cap whose loop runs clockwise encloses negative area: refused.
    let small = pair.run.clone();
    let in_small = move |p: Point3| radial_excess(&small, p) < 0.0;
    let s = &pair.sections[0];
    let trim = orient(&pair.branch, s, 0.0, TAU, &in_small);
    assert!(
        read_face(&pair.branch, &[(s, trim)], reference)
            .unwrap()
            .is_some()
    );
    let reversed = OrientedTrim {
        start: trim.end,
        end: trim.start,
    };
    assert!(
        read_face(&pair.branch, &[(s, reversed)], reference)
            .unwrap()
            .is_none()
    );
}

/// A curve with no analytic derivative, or one that leaves `f64`.
struct Opaque(Option<f64>);

impl ParametricCurve for Opaque {
    fn evaluate(&self, t: f64) -> Point3 {
        let r = self.0.unwrap_or(f64::NAN);
        Point3::new(r * t.cos(), r * t.sin(), 0.0)
    }
    fn tangent(&self, t: f64) -> Vec3 {
        Vec3::new(-t.sin(), t.cos(), 0.0)
    }
    fn domain(&self) -> (f64, f64) {
        (0.0, TAU)
    }
}

/// `(3 cos t, 3 sin t, |t − 1|)`: a curve on the radius-3 wall about z whose
/// height has a corner at `t = 1`.
struct Kinked;

impl ParametricCurve for Kinked {
    fn evaluate(&self, t: f64) -> Point3 {
        Point3::new(3.0 * t.cos(), 3.0 * t.sin(), (t - 1.0).abs())
    }
    fn tangent(&self, t: f64) -> Vec3 {
        self.derivative_pair(t).unwrap().0
    }
    fn domain(&self) -> (f64, f64) {
        (0.0, 2.0)
    }
    fn derivative_pair(&self, t: f64) -> Option<(Vec3, Vec3)> {
        let (s, c) = t.sin_cos();
        Some((
            Vec3::new(-3.0 * s, 3.0 * c, (t - 1.0).signum()),
            Vec3::new(-3.0 * c, -3.0 * s, 0.0),
        ))
    }
}

/// A circle of radius 3 about z, not finite for `t` in `(0.5, 0.6)`: between
/// the seeds of the trim `[0, 1]`, at some of their Gauss points.
struct Wild;

impl ParametricCurve for Wild {
    fn evaluate(&self, t: f64) -> Point3 {
        if t > 0.5 && t < 0.6 {
            Point3::new(f64::NAN, 0.0, 0.0)
        } else {
            Point3::new(3.0 * t.cos(), 3.0 * t.sin(), 0.0)
        }
    }
    fn tangent(&self, t: f64) -> Vec3 {
        Vec3::new(-t.sin(), t.cos(), 0.0) * 3.0
    }
    fn domain(&self) -> (f64, f64) {
        (0.0, 1.0)
    }
    fn derivative_pair(&self, t: f64) -> Option<(Vec3, Vec3)> {
        let (s, c) = t.sin_cos();
        Some((self.tangent(t), Vec3::new(-3.0 * c, -3.0 * s, 0.0)))
    }
}

#[test]
fn invalid_off_support_and_exhausted_readings_are_refused() {
    let pair = pair(12.0, 12.0 * (1.0 + 1e-8), Point3::new(0.0, 0.0, 0.0), X, Z);
    let s = &pair.sections[0];
    let center = pair.center;
    let stored = carrier(&pair, s);
    let read = |trim: OrientedTrim| read_use(&pair.branch, &stored, trim, center).err();
    let trim = |start: f64, end: f64| OrientedTrim { start, end };
    for bad in [
        trim(f64::NAN, 1.0),
        trim(0.0, f64::INFINITY),
        trim(1.0, 1.0),
        trim(0.0, TAU.next_up()),
        trim(-4.0, 3.0),
        trim(f64::MAX, -f64::MAX),
    ] {
        assert_eq!(read(bad), Some(SectionRefusal::InvalidTrim), "{bad:?}");
    }
    assert_eq!(read(trim(-PI, PI)), None);
    assert_eq!(read(trim(0.0, TAU)), None);
    // The reference must be finite.
    assert_eq!(
        read_use(
            &pair.branch,
            &stored,
            trim(0.0, 1.0),
            Point3::new(f64::NAN, 0.0, 0.0)
        )
        .err(),
        Some(SectionRefusal::NonFinite)
    );
    // Not this section's cylinder: another radius, or another axis. The
    // edge entry point refuses it from the defining numbers; the quadrature
    // points' own check refuses it too.
    for wrong in [
        CylindricalSurface::new(center, Z, 12.0 * (1.0 + 1e-6)).unwrap(),
        CylindricalSurface::new(center, Y, pair.branch.radius()).unwrap(),
        pair.branch.translated(X * 1e-6),
    ] {
        assert_eq!(
            read_use(&wrong, &stored, trim(0.0, 1.0), center).err(),
            Some(SectionRefusal::Unsupported)
        );
        assert_eq!(
            read_curve(&wrong, s, trim(0.0, 1.0), center, MAX_PIECES).err(),
            Some(SectionRefusal::OffSupport)
        );
    }
    // The piece budget spent before a trim converges, in its seeds or in
    // its refinement: the trim is refused, never read to a looser
    // tolerance. The near-tangent section converges on its graded seeds.
    let read = read_curve(&pair.branch, s, trim(0.3, 0.3 + TAU), center, MAX_PIECES).unwrap();
    let seeds = super::seed_breaks(s, 0.3, 0.3 + TAU).unwrap().len() - 1;
    assert!(seeds <= read.quadrature.pieces && read.quadrature.pieces <= MAX_PIECES);
    assert!(read.quadrature.estimated_error <= SECTION_TOLERANCE);
    assert!(read.quadrature.volume_disagreement.is_finite());
    for budget in [1, seeds / 2, seeds - 1] {
        assert_eq!(
            read_curve(&pair.branch, s, trim(0.3, 0.3 + TAU), center, budget).err(),
            Some(SectionRefusal::Exhausted),
            "budget {budget}"
        );
    }
    // A kink off every quarter turn is found by refinement alone: the
    // height `|t − 1|` on a radius-3 wall about z reads area
    // `−3 ∫₀² |t − 1| dt = −3`.
    let wall = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Z, 3.0).unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let read = read_curve(&wall, &Kinked, trim(0.0, 2.0), origin, MAX_PIECES).unwrap();
    assert!(
        (read.reading.area + 3.0).abs() < 1e-11,
        "{}",
        read.reading.area
    );
    let seeds = super::seed_breaks(&Kinked, 0.0, 2.0).unwrap().len() - 1;
    let needed = read.quadrature.pieces;
    assert!(seeds < needed, "{seeds} seeds, {needed} pieces");
    for budget in [seeds - 1, seeds, needed - 1] {
        assert_eq!(
            read_curve(&wall, &Kinked, trim(0.0, 2.0), origin, budget).err(),
            Some(SectionRefusal::Exhausted),
            "budget {budget}"
        );
    }
    let again = read_curve(&wall, &Kinked, trim(0.0, 2.0), origin, needed).unwrap();
    assert_eq!(again.reading.area.to_bits(), read.reading.area.to_bits());
    // No derivative, and a curve that leaves f64.
    let disc = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Z, 3.0).unwrap();
    assert_eq!(
        read_curve(
            &disc,
            &Opaque(Some(3.0)),
            trim(0.0, 1.0),
            center,
            MAX_PIECES
        )
        .err(),
        Some(SectionRefusal::NoDerivative)
    );
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Z, 3.0).unwrap();
    assert!(read_curve(&disc, &circle, trim(0.0, 1.0), center, MAX_PIECES).is_ok());
    // Not finite where the seeds are read, or only between them.
    for curve in [&Opaque(None) as &dyn ParametricCurve, &Wild] {
        assert_eq!(
            read_curve(&disc, curve, trim(0.0, 1.0), center, MAX_PIECES).err(),
            Some(SectionRefusal::NonFinite)
        );
    }
    assert!(Opaque(None).tangent(0.0).length().is_finite());
    assert_eq!(
        (Opaque(None).domain(), Wild.domain()),
        ((0.0, TAU), (0.0, 1.0))
    );
}

/// The support is proven from the carrier's defining numbers, not from where
/// its points fall: every chart of either cylinder (origin slid, axis
/// reversed, seam turned) is one of the section's, aligned, rotated and far
/// out, in both radius orders; a cylinder a relative 5e-13 wider, whose
/// every quadrature point the reading's own check still accepts, is not.
#[test]
fn the_support_is_proven_from_the_defining_numbers() {
    let (a, b) = rotated_axes();
    for (center, run_axis, branch_axis) in [
        (Point3::new(0.0, 0.0, 0.0), X, Z),
        (Point3::new(11.0, -7.0, 9.0), a, b),
        (Point3::new(2e4, -3e4, 1e4), a, -b),
    ] {
        for (run, branch) in [(12.0, 15.0), (15.0, 12.0), (12.0, 12.0 * (1.0 + 1e-8))] {
            let pair = pair(run, branch, center, run_axis, branch_axis);
            for s in &pair.sections {
                let stored = carrier(&pair, s);
                for cylinder in [&pair.run, &pair.branch] {
                    for (k, (shift, flip)) in [(0.0, false), (-37.5, true), (1e3, false)]
                        .into_iter()
                        .enumerate()
                    {
                        let other = chart(
                            cylinder,
                            shift,
                            flip,
                            turned(cylinder.axis(), 0.7 * k as f64),
                        );
                        assert_eq!(supports(&stored, &other), Ok(true));
                    }
                    let wider = CylindricalSurface::with_ref_dir(
                        cylinder.origin(),
                        cylinder.axis(),
                        cylinder.radius() * (1.0 + 5e-13),
                        turned(cylinder.axis(), 0.0),
                    )
                    .unwrap();
                    assert_eq!(supports(&stored, &wider), Ok(false));
                    let trim = OrientedTrim {
                        start: 0.2,
                        end: 1.4,
                    };
                    assert_eq!(
                        read_use(&wider, &stored, trim, center).err(),
                        Some(SectionRefusal::Unsupported)
                    );
                    if center.x() == 0.0 {
                        // Near the origin the points' own check is the
                        // looser one: it reads the wider cylinder.
                        assert!(read_curve(&wider, s, trim, center, MAX_PIECES).is_ok());
                    }
                }
            }
        }
    }
}

/// An edge use whose trim does not end at the vertices it runs between is
/// refused: the face's boundary would not close where Green's theorem needs
/// it to. Ends within the vertices' tolerance are read.
#[test]
fn a_trim_off_its_vertices_is_refused() {
    let pair = pair(12.0, 15.0, Point3::new(0.0, 0.0, 0.0), X, Z);
    let stored = carrier(&pair, &pair.sections[0]);
    let section = stored.section();
    let trim = OrientedTrim {
        start: -0.5,
        end: 2.0,
    };
    let (from, to) = (section.evaluate(trim.start), section.evaluate(trim.end));
    let read = |from: (Point3, f64), to: (Point3, f64)| {
        read_section_edge(
            &pair.run,
            &SectionUse {
                carrier: &stored,
                trim,
                closed: false,
                from,
                to,
            },
            pair.center,
        )
    };
    assert!(read((from, 0.0), (to, 0.0)).is_ok());
    let off = Vec3::new(0.0, 1e-6, 0.0);
    assert!(read((from + off, 2e-6), (to, 0.0)).is_ok());
    assert_eq!(
        read((from + off, 1e-7), (to, 0.0)).err(),
        Some(SectionRefusal::LooseEnd)
    );
    // The ends swapped: the use runs the trim from the other vertex.
    assert_eq!(
        read((to, 1e-7), (from, 1e-7)).err(),
        Some(SectionRefusal::LooseEnd)
    );
}

/// A closed use of `carrier` on `support`: from the point `trim.start`
/// evaluates to and back to it.
fn read_closed_use(
    support: &CylindricalSurface,
    carrier: &PerpendicularCylinderSectionCurve,
    trim: OrientedTrim,
    reference: Point3,
) -> Result<SectionEdgeReading, SectionRefusal> {
    let vertex = (carrier.section().evaluate(trim.start), 1e-7);
    read_section_edge(
        support,
        &SectionUse {
            carrier,
            trim,
            closed: true,
            from: vertex,
            to: vertex,
        },
        reference,
    )
}

/// A trim whose parameter is too large to count its quarter turns one by
/// one (`[2^54 + 4, 2^54 + 8]`, where `k + 1 == k`) is refused as
/// unresolved instead of seeding forever, and so is one narrower than the
/// parameter's resolution, whose seed breaks would keep only one end and
/// read it as nothing. Large but resolvable parameters still read, as the
/// same trim nearer zero reads them.
#[test]
fn unresolvable_trims_are_refused_and_seeding_is_bounded() {
    let pair = pair(12.0, 15.0, Point3::new(0.0, 0.0, 0.0), X, Z);
    let stored = carrier(&pair, &pair.sections[0]);
    let s = stored.section();
    let big = 2.0_f64.powi(54);
    assert_eq!(
        (big + 4.0 + 1.0).to_bits(),
        (big + 4.0).to_bits(),
        "a step of one is lost here"
    );
    let trim = |start: f64, end: f64| OrientedTrim { start, end };
    for (lo, hi) in [
        (big + 4.0, big + 8.0),
        (-(big + 8.0), -(big + 4.0)),
        // Ends within the parameter's resolution of each other.
        (1.0, 1.0 + 4.0 * f64::EPSILON),
        (0.0, 1e-300),
        (2.0_f64.powi(51), 2.0_f64.powi(51) + 4.0),
    ] {
        assert!(
            lo < hi && hi - lo <= TAU,
            "[{lo}, {hi}] is a valid open trim"
        );
        assert_eq!(
            super::seed_breaks(s, lo, hi),
            Err(SectionRefusal::Unresolved),
            "[{lo}, {hi}]"
        );
        for support in [&pair.run, &pair.branch] {
            for t in [trim(lo, hi), trim(hi, lo)] {
                assert_eq!(
                    read_curve(support, s, t, pair.center, MAX_PIECES).err(),
                    Some(SectionRefusal::Unresolved),
                    "{t:?}"
                );
            }
        }
    }
    // Resolvable: whole periods away, the reading is the one near zero to
    // the rounding of the shifted parameter.
    let near = read_use(&pair.branch, &stored, trim(0.2, 1.4), pair.center)
        .unwrap()
        .reading;
    let shifted = |turns: f64| {
        let shift = TAU * turns;
        read_curve(
            &pair.branch,
            s,
            trim(0.2 + shift, 1.4 + shift),
            pair.center,
            MAX_PIECES,
        )
    };
    let far = shifted(1e3).unwrap().reading;
    assert!(
        (far.area - near.area).abs() <= 1e-9 * near.area.abs().max(1.0),
        "{} vs {}",
        far.area,
        near.area
    );
    // Further out the shifted parameter no longer names the same phase
    // (`TAU` is not `2π`) and the section's points jitter with it: the
    // seeding still ends, and the reading converges or is refused, typed.
    for turns in [1e9, 1e12] {
        match shifted(turns) {
            Ok(read) => assert!(read.reading.area.is_finite()),
            Err(refusal) => assert!(
                matches!(
                    refusal,
                    SectionRefusal::Exhausted | SectionRefusal::Unresolved
                ),
                "{turns} turns: {refusal:?}"
            ),
        }
    }
}

/// A closed loop stored as `[1.8, 1.8 + TAU]` subtracts to an ulp over
/// `TAU`, which topology accepts for a closed edge that closes. Its use is
/// read, in both directions, as the loop anchored at zero; the same span
/// on an open use is still refused, and a closed use must span one period.
#[test]
fn a_closed_trim_spans_one_period_to_topology_rounding() {
    let pair = pair(
        12.0,
        15.0,
        Point3::new(11.0, -7.0, 9.0),
        rotated_axes().0,
        rotated_axes().1,
    );
    let reference = pair.center + Vec3::new(1.0, -2.0, 0.5);
    let anchor = 1.8;
    let end = anchor + TAU;
    assert!(end - anchor > TAU, "the anchored turn rounds over TAU");
    let trim = |start: f64, end: f64| OrientedTrim { start, end };
    for section in &pair.sections {
        let stored = carrier(&pair, section);
        for support in [&pair.run, &pair.branch] {
            let forward = read_closed_use(support, &stored, trim(anchor, end), reference).unwrap();
            let backward = read_closed_use(support, &stored, trim(end, anchor), reference).unwrap();
            let whole = read_closed_use(support, &stored, trim(0.0, TAU), reference).unwrap();
            let scale = whole.reading.area.abs().max(1.0);
            // A closed loop reads alike from any anchor.
            assert!(
                (forward.reading.area - whole.reading.area).abs() <= 1e-10 * scale,
                "{} vs {}",
                forward.reading.area,
                whole.reading.area
            );
            assert!((forward.reading.area + backward.reading.area).abs() <= 1e-12 * scale);
            assert!(forward.quadrature.estimated_error <= SECTION_TOLERANCE);
            // Never lent to an open use.
            assert_eq!(
                read_use(support, &stored, trim(anchor, end), reference).err(),
                Some(SectionRefusal::InvalidTrim)
            );
            // A closed use spans one period, to topology's rounding only.
            for bad in [
                trim(0.0, PI),
                trim(anchor, end + 1e-9),
                trim(anchor, anchor + TAU * (1.0 - 1e-14)),
            ] {
                assert_eq!(
                    read_closed_use(support, &stored, bad, reference).err(),
                    Some(SectionRefusal::InvalidTrim),
                    "{bad:?}"
                );
            }
        }
    }
}

/// A cylinder parallel to the section's but `1e-4` off its axis is not the
/// section's however far along the axis its chart's origin lies: a far
/// origin must not widen either the defining-number check or the
/// quadrature points' own residual. The same cylinder with its origin on
/// the axis, as far out, reversed or with its seam turned, is the
/// section's; so are rotated and translated pairs read in charts far along
/// their axes, where the origin's own rounding is what widens the checks.
#[test]
fn a_far_chart_origin_does_not_widen_the_support_checks() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let trim = OrientedTrim {
        start: 0.2,
        end: 1.4,
    };
    // The pair at the origin, and moved 1e6 along the radius-4 cylinder's
    // axis (as far as the section is qualified at these radii).
    for center in [origin, Point3::new(0.0, 0.0, 1e6)] {
        // Radius 4 about z, radius 5 about x.
        let pair = pair(5.0, 4.0, center, X, Z);
        for s in &pair.sections {
            let stored = carrier(&pair, s);
            let cylinders = [
                (&pair.branch, Z, Vec3::new(1e-4, 0.0, 0.0)),
                (&pair.run, X, Vec3::new(0.0, 1e-4, 0.0)),
            ];
            for (cylinder, axis, off) in cylinders {
                let radius = cylinder.radius();
                for far in [1e10, -1e10, 1e6] {
                    let foot = center + axis * far;
                    for flip in [false, true] {
                        let axis = if flip { -axis } else { axis };
                        let shifted = CylindricalSurface::new(foot + off, axis, radius).unwrap();
                        assert_eq!(supports(&stored, &shifted), Ok(false), "{foot:?} {flip}");
                        assert_eq!(
                            read_use(&shifted, &stored, trim, center).err(),
                            Some(SectionRefusal::Unsupported)
                        );
                        assert_eq!(
                            read_curve(&shifted, s, trim, center, MAX_PIECES).err(),
                            Some(SectionRefusal::OffSupport),
                            "{foot:?} {flip}"
                        );
                        // On the axis: the section's cylinder.
                        let on_axis = CylindricalSurface::new(foot, axis, radius).unwrap();
                        assert_eq!(supports(&stored, &on_axis), Ok(true));
                        assert!(read_use(&on_axis, &stored, trim, center).is_ok());
                        assert!(read_curve(&on_axis, s, trim, center, MAX_PIECES).is_ok());
                    }
                }
            }
        }
    }
    // Rotated and translated pairs, their cylinders in charts slid far along
    // their axes, reversed and turned.
    let (a, b) = rotated_axes();
    for (center, run_axis, branch_axis) in [
        (Point3::new(11.0, -7.0, 9.0), a, b),
        (Point3::new(2e4, -3e4, 1e4), a, -b),
        (Point3::new(0.0, 0.0, 1e6), b, a),
    ] {
        let pair = pair(12.0, 15.0, center, run_axis, branch_axis);
        for s in &pair.sections {
            let stored = carrier(&pair, s);
            for cylinder in [&pair.run, &pair.branch] {
                for (shift, flip) in [(1e10, false), (-1e10, true), (1e6, true)] {
                    let other = chart(cylinder, shift, flip, turned(cylinder.axis(), 1.1));
                    assert_eq!(supports(&stored, &other), Ok(true), "{center:?} {shift}");
                    assert!(read_use(&other, &stored, trim, center).is_ok());
                    assert!(read_curve(&other, s, trim, center, MAX_PIECES).is_ok());
                }
            }
        }
    }
}
