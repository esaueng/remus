//! A trace whose exits land on a band edge ends on that edge, also where a
//! step's prediction stays in the band but its correction onto both carriers
//! leaves it. That corrected sample was kept, the next step began outside the
//! band, and the exit bisection (which starts in the band) could not land
//! it: the base rim of a frustum (R0.2 → R0.15 over 0.1, standing on
//! `z = 0.1`) crossing an R0.12 bore along `x` ended `7e-5` past the rim on
//! the bore's `x ≥ 0` piece, and the boolean refused the open section.

#![allow(clippy::unwrap_used, clippy::panic)]

use super::*;

/// The frustum's cone (apex `(0, 0, 0.5)`, widening down) and its band from
/// the top rim (R0.15) to the base rim (R0.2).
fn frustum_wall() -> (ConicalSurface, (f64, f64)) {
    let cone = ConicalSurface::new(
        Point3::new(0.0, 0.0, 0.5),
        Vec3::new(0.0, 0.0, -1.0),
        2.0_f64.atan(),
    )
    .unwrap();
    let slant = 5.0_f64.sqrt();
    (cone, (0.15 * slant, 0.2 * slant))
}

/// The bore: R0.12 along `x` from `x = -0.52`.
fn bore() -> CylindricalSurface {
    CylindricalSurface::new(Point3::new(-0.52, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0.12).unwrap()
}

#[test]
fn frustum_rim_section_ends_on_the_rim() {
    let (cone, cone_band) = frustum_wall();
    let cylinder = bore();
    // The bore in two pieces as the tee's seam splits it, and whole; each
    // pair in both orders.
    for band in [(0.52, 1.02), (0.02, 0.52), (0.0, 1.04)] {
        for cone_first in [false, true] {
            let hint_cone = VRangeHint::new(Some(cone_band), BandCoverage::Rims);
            let hint_bore = VRangeHint::new(Some(band), BandCoverage::Bounded);
            let curves = if cone_first {
                intersect_analytic_analytic_hinted(
                    AnalyticSurface::Cone(&cone),
                    AnalyticSurface::Cylinder(&cylinder),
                    32,
                    hint_cone,
                    hint_bore,
                )
            } else {
                intersect_analytic_analytic_hinted(
                    AnalyticSurface::Cylinder(&cylinder),
                    AnalyticSurface::Cone(&cone),
                    32,
                    hint_bore,
                    hint_cone,
                )
            }
            .unwrap_or_else(|e| panic!("band {band:?}: the section was refused: {e}"));
            assert!(!curves.is_empty(), "band {band:?}: no section");
            for curve in &curves {
                let (t0, t1) = curve.curve.domain();
                for p in [curve.curve.evaluate(t0), curve.curve.evaluate(t1)] {
                    // Each end is on the base rim (the plane z = 0.1, the
                    // circle of radius 0.2 there) to the marcher's 1e-9 fit
                    // residual.
                    let radius = p.x().hypot(p.y());
                    assert!(
                        (p.z() - 0.1).abs() <= 1e-9 && (radius - 0.2).abs() <= 1e-9,
                        "band {band:?}, cone first {cone_first}: an end at {p:?} is off the rim"
                    );
                }
            }
        }
    }
}
