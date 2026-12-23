//! A hole's outline and the domain it is read in are each unwrapped from a
//! sample of their own, so they may lie any number of turns apart. Wherever
//! they lie, every side of the hole breaks the `u` quadrature.

use std::f64::consts::TAU;

use super::*;
use remus_math::surfaces::CylindricalSurface;

/// Half the angle a hole centred on `u = 0` takes up, and its heights.
const HALF: f64 = 2.3;
const LOW: f64 = 0.4;
const HIGH: f64 = 7.1;

/// The hole `turns` whole turns round, with samples along its rims.
fn hole(turns: f64) -> UvLoop {
    let at = |share: f64, v: f64| Point2::new(turns * TAU + share * HALF, v);
    let across = (-8..=8).map(|k| f64::from(k) / 8.0);
    let mut points: Vec<Point2> = across.clone().map(|s| at(s, LOW)).collect();
    points.extend(across.rev().map(|s| at(s, HIGH)));
    UvLoop::new(points, true, false)
}

#[test]
fn a_hole_breaks_the_domain_wherever_the_two_were_unwrapped() {
    let knots = [3.0];
    for turns in -3..=3 {
        let pockets = [hole(f64::from(turns))];
        let trim = UvTrim::new(None, &pockets, &[], true);
        for k in 0..24 {
            let lo = (f64::from(k) + 0.37) * TAU / 8.0 - 1.5 * TAU;
            let range = (lo, lo + TAU);
            let breaks = trim.u_breaks(range);
            let smooth = trim
                .smooth_u_breaks(range, &[], &knots, usize::MAX)
                .unwrap_or_default();
            let crossed = trim
                .knot_crossing_breaks(range, &knots, usize::MAX)
                .unwrap_or_default();
            for side in [-HALF, HALF] {
                // The side's one place in the domain.
                let u = lo + (side - lo).rem_euclid(TAU);
                for (what, found) in [
                    ("breaks", &breaks),
                    ("smooth breaks", &smooth),
                    ("crossed knots", &crossed),
                ] {
                    assert!(
                        found.iter().any(|b| (b - u).abs() < 1e-12),
                        "{what} from {lo}, hole {turns} turns on: {u} in {found:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_wall_less_a_hole_reads_the_same_wherever_the_two_were_unwrapped() -> Result<(), CheckError> {
    let radius = 1.3;
    let origin = Point3::new(0.0, 0.0, 0.0);
    let Ok(wall) = CylindricalSurface::new(origin, Vec3::new(0.0, 0.0, 1.0), radius) else {
        unreachable!("a cylinder about z");
    };
    let height = 8.4;
    let want = radius * (TAU * height - 2.0 * HALF * (HIGH - LOW));
    for turns in -3..=3 {
        let pockets = [hole(f64::from(turns))];
        let trim = UvTrim::new(None, &pockets, &[], true);
        for k in 0..24 {
            let lo = (f64::from(k) + 0.37) * TAU / 8.0 - 1.5 * TAU;
            let read = integrate_parametric::<_, true>(
                &wall,
                (lo, lo + TAU),
                (0.0, height),
                IntegrationRule {
                    order: 5,
                    adaptive: None,
                    knots: None,
                    reference: origin,
                    moments: MomentRequest::Full,
                    ruled_guard: false,
                    flux: None,
                    cone_apex: None,
                    boundary: None,
                },
                1.0,
                &trim,
                PatchScale::ANGULAR,
            )?;
            assert!(
                (read.area - want).abs() < 1e-11 * want,
                "from {lo}, hole {turns} turns on: {} for {want}",
                read.area
            );
        }
    }
    Ok(())
}
