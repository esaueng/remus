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

/// A round wall about `z`.
fn wall() -> Result<CylindricalSurface, CheckError> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    Ok(CylindricalSurface::new(
        origin,
        Vec3::new(0.0, 0.0, 1.0),
        1.3,
    )?)
}

/// The hole `turns` whole turns round, with samples along its rims.
fn hole(turns: f64) -> UvLoop {
    let at = |share: f64, v: f64| Point2::new(turns * TAU + share * HALF, v);
    let across = (-8..=8).map(|k| f64::from(k) / 8.0);
    let mut points: Vec<Point2> = across.clone().map(|s| at(s, LOW)).collect();
    points.extend(across.rev().map(|s| at(s, HIGH)));
    UvLoop::new(points, true, false)
}

/// Domains of one turn, from one and a half turns back to one and a half on.
fn domains() -> impl Iterator<Item = (f64, f64)> {
    (0..24).map(|k| {
        let lo = (f64::from(k) + 0.37) * TAU / 8.0 - 1.5 * TAU;
        (lo, lo + TAU)
    })
}

#[test]
fn a_hole_breaks_the_domain_wherever_the_two_were_unwrapped() -> Result<(), CheckError> {
    let wall = wall()?;
    for turns in -2..=2 {
        let pockets = [hole(f64::from(turns))];
        let trim = UvTrim::new(None, &pockets, &[], true);
        for range in domains() {
            let breaks = trim.u_breaks_on(&wall, range);
            for side in [-HALF, HALF] {
                // The side's one place in the domain.
                let u = range.0 + (side - range.0).rem_euclid(TAU);
                assert!(
                    breaks.iter().any(|b| (b - u).abs() < 1e-12),
                    "from {}, hole {turns} turns on: {u} in {breaks:?}",
                    range.0
                );
            }
        }
    }
    Ok(())
}

/// A spline's chart may close after any length: its loops are looked for one
/// turn either way, however wide the domain.
#[test]
fn a_loop_on_a_spline_is_looked_for_one_turn_either_way() -> Result<(), CheckError> {
    let spline = wall()?.to_nurbs(0.0, 8.4)?;
    let pockets = [hole(0.0)];
    let trim = UvTrim::new(None, &pockets, &[], true);
    let range = (-1000.0 * TAU, 1000.0 * TAU);
    assert_eq!(trim.u_breaks_on(&spline, range), trim.u_breaks(range));
    assert_eq!(trim.u_breaks(range).len(), 2 + 3 * pockets[0].points.len());
    Ok(())
}

#[test]
fn a_wall_less_a_hole_reads_the_same_wherever_the_two_were_unwrapped() -> Result<(), CheckError> {
    let wall = wall()?;
    let radius = wall.radius();
    let height = 8.4;
    let want = radius * (TAU * height - 2.0 * HALF * (HIGH - LOW));
    for turns in -2..=2 {
        let pockets = [hole(f64::from(turns))];
        let trim = UvTrim::new(None, &pockets, &[], true);
        for range in domains() {
            let read = integrate_parametric::<_, true>(
                &wall,
                range,
                (0.0, height),
                IntegrationRule {
                    order: 5,
                    adaptive: None,
                    knots: None,
                    reference: Point3::new(0.0, 0.0, 0.0),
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
                "from {}, hole {turns} turns on: {} for {want}",
                range.0,
                read.area
            );
        }
    }
    Ok(())
}
