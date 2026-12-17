//! Oracles for [`sphere_loops_separate`], the gate that lets several closed
//! section loops on an upper hemisphere take the disc-per-loop internal-loops
//! split (remus#2305) and keeps nested or overlapping loops on their
//! previous path (review of remus#2322).
//!
//! Every verdict is decided by hand from the loops' circles: a circle on the
//! sphere `|p| = R` about a unit axis `a` with radius `ρ` is the rim of a cap
//! of angular radius `asin(ρ/R)` about `a`, and two such caps are apart
//! exactly when the angle between their axes exceeds the sum of their radii.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use remus_math::curves::Circle3D;
use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::Vec2;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const R: f64 = 10.0;
const TOL: f64 = 1e-7;

fn sphere() -> FaceSurface {
    FaceSurface::Sphere(SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), R).unwrap())
}

fn dummy_pcurve() -> Curve2D {
    Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

/// The unit direction at polar angle `polar` from +z and azimuth `azimuth`.
fn direction(polar: f64, azimuth: f64) -> Vec3 {
    Vec3::new(
        polar.sin() * azimuth.cos(),
        polar.sin() * azimuth.sin(),
        polar.cos(),
    )
}

/// The circle of radius `rho` on the sphere about `axis`, cut into `pieces`
/// arcs that chain end to end.
fn rim(axis: Vec3, rho: f64, pieces: u32) -> Vec<SectionEdge> {
    let centre = Point3::new(0.0, 0.0, 0.0) + axis * (R * R - rho * rho).sqrt();
    let circle = Circle3D::new(centre, axis, rho).unwrap();
    (0..pieces)
        .map(|k| {
            let t0 = TAU * f64::from(k) / f64::from(pieces);
            let t1 = TAU * f64::from(k + 1) / f64::from(pieces);
            SectionEdge {
                curve_3d: EdgeCurve::Circle(circle.clone()),
                trim: Some((t0, t1)),
                pcurve_a: dummy_pcurve(),
                pcurve_b: dummy_pcurve(),
                start: circle.evaluate(t0),
                // The last arc ends on the first one's start, bit for bit.
                end: circle.evaluate(if k + 1 == pieces { 0.0 } else { t1 }),
                start_uv_a: None,
                end_uv_a: None,
                start_uv_b: None,
                end_uv_b: None,
                target_face: None,
                pave_block_id: None,
            }
        })
        .collect()
}

fn verdict(sections: &[SectionEdge]) -> bool {
    let loops = closed_section_chains(sections, TOL).expect("every rim closes");
    sphere_loops_separate(&sphere(), sections, &loops)
}

/// The two rims of a tube of radii 1 and 2 whose axis leans 50 degrees from
/// the vertical through the centre: each rim cut into four arcs, the small
/// one inside the large one. Both chains close and stay clear of the
/// equator; the gate must still refuse them.
#[test]
fn nested_rims_of_a_tilted_tube_are_refused() {
    let axis = direction(50_f64.to_radians(), 0.3);
    let mut sections = rim(axis, 1.0, 4);
    sections.extend(rim(axis, 2.0, 4));
    assert_eq!(closed_section_chains(&sections, TOL).unwrap().len(), 2);
    assert!(!verdict(&sections));
}

/// Two caps of angular radius asin(0.2) ≈ 11.5 degrees whose axes are 20
/// degrees apart overlap.
#[test]
fn overlapping_rims_are_refused() {
    let mut sections = rim(direction(0.6, 0.0), 2.0, 3);
    sections.extend(rim(
        direction(0.6, 20_f64.to_radians() / 0.6_f64.sin()),
        2.0,
        3,
    ));
    let (a, b) = (
        direction(0.6, 0.0),
        direction(0.6, 20_f64.to_radians() / 0.6_f64.sin()),
    );
    assert!(
        a.dot(b).acos() < 2.0 * 0.2_f64.asin(),
        "the caps overlap by hand"
    );
    assert!(!verdict(&sections));
}

/// Four small rims at 45 degrees from the pole, one per quadrant like the
/// corner slivers of remus#2305, each cut into three arcs; and two rims on
/// opposite sides of the pole.
#[test]
fn separate_rims_pass() {
    let mut corners = Vec::new();
    for k in 0..4 {
        let azimuth = FRAC_PI_2 * (f64::from(k) + 0.5);
        corners.extend(rim(direction(0.785, azimuth), 0.2, 3));
    }
    assert_eq!(closed_section_chains(&corners, TOL).unwrap().len(), 4);
    assert!(verdict(&corners));

    let mut apart = rim(direction(0.7, 0.0), 2.0, 4);
    apart.extend(rim(direction(0.7, PI), 2.0, 4));
    assert!(verdict(&apart));
}

/// The circle of radius `rho` about `axis` on a sphere of radius `big` at the
/// origin, cut at the parameters `cuts` (ascending, within one turn from the
/// first), into arcs that chain end to end and close.
fn rim_cut(big: f64, axis: Vec3, rho: f64, cuts: &[f64]) -> Vec<SectionEdge> {
    let centre = Point3::new(0.0, 0.0, 0.0) + axis * (big * big - rho * rho).sqrt();
    let circle = Circle3D::new(centre, axis, rho).unwrap();
    let first = circle.evaluate(cuts[0]);
    (0..cuts.len())
        .map(|k| {
            let t0 = cuts[k];
            let t1 = if k + 1 == cuts.len() {
                cuts[0] + TAU
            } else {
                cuts[k + 1]
            };
            SectionEdge {
                curve_3d: EdgeCurve::Circle(circle.clone()),
                trim: Some((t0, t1)),
                pcurve_a: dummy_pcurve(),
                pcurve_b: dummy_pcurve(),
                start: circle.evaluate(t0),
                end: if k + 1 == cuts.len() {
                    first
                } else {
                    circle.evaluate(t1)
                },
                start_uv_a: None,
                end_uv_a: None,
                start_uv_b: None,
                end_uv_b: None,
                target_face: None,
                pave_block_id: None,
            }
        })
        .collect()
}

/// Re-check of remus#2322: two coaxial rims 0.003 and 0.005 across, each in
/// four equal arcs, on a sphere of radius 1e6, the axis at polar angle 0.101
/// and azimuth 2.1. Read with `acos`, both caps had no reach and their axes
/// stood 1.49e-8 apart, past a fixed 1e-9 margin, so the gate passed two
/// nested discs.
#[test]
fn tiny_nested_rims_on_a_huge_sphere_are_refused() {
    let big = 1e6;
    let surface =
        FaceSurface::Sphere(SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), big).unwrap());
    let axis = direction(0.101, 2.1);
    let quarters = [0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2];
    let mut sections = rim_cut(big, axis, 0.003, &quarters);
    sections.extend(rim_cut(big, axis, 0.005, &quarters));
    let loops = closed_section_chains(&sections, TOL).unwrap();
    assert_eq!(loops.len(), 2);
    assert!(!sphere_loops_separate(&surface, &sections, &loops));
}

/// A rim cut at `s` and `s + 0.1`: the short arc on the circle about `axis`,
/// the long one on the same circle carried about `-axis`, so the loop is not
/// one circle object and only its arcs bound its cap.
fn rim_cut_short(axis: Vec3, rho: f64, s: f64) -> Vec<SectionEdge> {
    let centre = Point3::new(0.0, 0.0, 0.0) + axis * (R * R - rho * rho).sqrt();
    let forward = Circle3D::new(centre, axis, rho).unwrap();
    let backward = Circle3D::new(centre, -axis, rho).unwrap();
    let (a, b) = (forward.evaluate(s), forward.evaluate(s + 0.1));
    let arc = |circle: &Circle3D, t0: f64, t1: f64, start: Point3, end: Point3| SectionEdge {
        curve_3d: EdgeCurve::Circle(circle.clone()),
        trim: Some((t0, t1)),
        pcurve_a: dummy_pcurve(),
        pcurve_b: dummy_pcurve(),
        start,
        end,
        start_uv_a: None,
        end_uv_a: None,
        start_uv_b: None,
        end_uv_b: None,
        target_face: None,
        pave_block_id: None,
    };
    // The long way from `b` back to `a` turns about `-axis` from `a`.
    let tb = backward.project(a);
    vec![
        arc(&forward, s, s + 0.1, a, b),
        arc(&backward, tb, tb + TAU - 0.1, a, b),
    ]
}

/// Re-check of remus#2322: nested coaxial rims each cut at 0 and 0.1 rad,
/// the second with its seam turned half way round. Each rim's long arc holds
/// the point that bounds its cap; read from the arc ends alone the caps
/// would be the short arcs' few hundredths of a radian, on opposite sides of
/// the axis, and apart.
#[test]
fn nested_rims_cut_short_near_opposite_seams_are_refused() {
    let axis = direction(0.6, 0.4);
    let mut sections = rim_cut_short(axis, 1.0, 0.0);
    sections.extend(rim_cut_short(axis, 2.0, PI));
    assert_eq!(closed_section_chains(&sections, TOL).unwrap().len(), 2);
    assert!(!verdict(&sections));
}

/// Re-check of remus#2322: two separate rims, one with an arc whose ends
/// stand 5e-6 apart at a tolerance of 1e-7. The certification at the
/// tolerance tells those ends apart and passes the rims, but the emitter
/// chains ends within 1e-5 and would close that arc as a wire of its own:
/// the gate refuses what it cannot hand over unchanged.
#[test]
fn rims_the_emitter_would_chain_differently_are_refused() {
    let mut sections = rim_cut(R, direction(0.7, 0.0), 2.0, &[0.0, 2.5e-6, PI]);
    sections.extend(rim_cut(R, direction(0.7, PI), 2.0, &[0.0, PI]));
    let loops = closed_section_chains(&sections, TOL).unwrap();
    assert_eq!(loops.len(), 2);
    assert!(sphere_loops_separate(&sphere(), &sections, &loops));
    assert!(!emitter_chains_agree(&sections, TOL));
    // Ends well apart chain the same in both.
    let mut apart = rim_cut(R, direction(0.7, 0.0), 2.0, &[0.0, 0.5, PI]);
    apart.extend(rim_cut(R, direction(0.7, PI), 2.0, &[0.0, PI]));
    assert!(emitter_chains_agree(&apart, TOL));
}

/// A rim a quarter turn across or more has no cap the gate can bound.
#[test]
fn a_rim_reaching_a_quarter_turn_is_refused() {
    // A great circle leaning 30 degrees, cut into four arcs, beside a small
    // rim far from it.
    let mut sections = rim(direction(0.5, 0.0), R - 1e-9, 4);
    sections.extend(rim(direction(0.5, PI), 0.5, 3));
    assert!(!verdict(&sections));
}

/// Re-check of remus#2322: on a sphere of radius 10 centred at (1e12, 0, 0)
/// the ends (1e12 ± 2, 5, √71) stand 4 apart, but at a tolerance of 1e-7
/// their quantized x saturates to `i64::MAX` and they share a key. The chains
/// refuse ends beyond exact quantization.
#[test]
fn ends_beyond_exact_quantization_are_refused() {
    let c = 1e12_f64;
    let (a, b) = (
        Point3::new(c - 2.0, 5.0, 71.0_f64.sqrt()),
        Point3::new(c + 2.0, 5.0, 71.0_f64.sqrt()),
    );
    let centre = Point3::new(c, 0.0, 0.0);
    for p in [a, b] {
        assert!(
            ((p - centre).length() - R).abs() < 1e-3,
            "{p:?} lies on the sphere"
        );
    }
    // A circle through both ends (only its ends are read here).
    let axis = Vec3::new(0.0, 5.0, 71.0_f64.sqrt()).normalize().unwrap();
    let mid = Point3::new(c, 0.0, 0.0) + axis * (R * R - 4.0).sqrt();
    let circle = Circle3D::new(mid, Vec3::new(1.0, 0.0, 0.0).cross(axis), 2.0).unwrap();
    let edge = |start: Point3, end: Point3| SectionEdge {
        curve_3d: EdgeCurve::Circle(circle.clone()),
        trim: None,
        pcurve_a: dummy_pcurve(),
        pcurve_b: dummy_pcurve(),
        start,
        end,
        start_uv_a: None,
        end_uv_a: None,
        start_uv_b: None,
        end_uv_b: None,
        target_face: None,
        pave_block_id: None,
    };
    // One open arc from `a` to `b` reads as closed by key: both ends land on
    // the saturated key.
    let open = vec![edge(a, b)];
    assert!(sections_form_closed_chains(&open, TOL), "the keys merge");
    assert!(closed_section_chains(&open, TOL).is_none());
    // A real closed pair out there is refused too: its keys cannot be read.
    assert!(closed_section_chains(&[edge(a, b), edge(b, a)], TOL).is_none());
}
