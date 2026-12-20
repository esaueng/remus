#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use crate::blend_ops::fillet_cascade;
use crate::primitives::make_box;
use remus_topology::explorer::{face_vertices, solid_edges};
use std::f64::consts::FRAC_1_SQRT_2;

/// A 10 mm box with one vertical edge rounded R2 by the cylinder about
/// `x = y = 8`. Returns the arena, the solid, the band face, the round's
/// axis point and direction, and the band's contacts at its bottom and top
/// levels, the one on `x = 10` first.
struct RoundedBox {
    topo: Topology,
    solid: SolidId,
    band: FaceId,
    origin: Point3,
    axis: Vec3,
    bottom: [Point3; 2],
    top: [Point3; 2],
}

impl RoundedBox {
    fn new() -> Self {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let edge = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| {
                let data = topo.edge(edge).unwrap();
                [data.start(), data.end()].into_iter().all(|v| {
                    let p = topo.vertex(v).unwrap().point();
                    (p.x() - 10.0).abs() < 1e-9 && (p.y() - 10.0).abs() < 1e-9
                })
            })
            .unwrap();
        let result = fillet_cascade(&mut topo, solid, &[edge], 2.0).unwrap();
        let solid = result.solid;
        let (band, origin, axis) = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find_map(|face| match topo.face(face).unwrap().surface() {
                FaceSurface::Cylinder(c) => Some((face, c.origin(), c.axis())),
                _ => None,
            })
            .unwrap();
        let corners: Vec<Point3> = face_vertices(&topo, band)
            .unwrap()
            .into_iter()
            .map(|v| topo.vertex(v).unwrap().point())
            .collect();
        let level = |p: Point3| (p - origin).dot(axis);
        let low = corners
            .iter()
            .map(|&p| level(p))
            .fold(f64::INFINITY, f64::min);
        let row = |at_low: bool| -> [Point3; 2] {
            let mut row: Vec<Point3> = corners
                .iter()
                .copied()
                .filter(|&p| ((level(p) - low).abs() < 1e-9) == at_low)
                .collect();
            // Contact on x = 10 first.
            row.compact_sort_by(|a, b| b.x().total_cmp(&a.x()));
            [row[0], row[1]]
        };
        let (bottom, top) = (row(true), row(false));
        Self {
            topo,
            solid,
            band,
            origin,
            axis,
            bottom,
            top,
        }
    }

    /// The axis point at the level of `p`.
    fn centre_at(&self, p: Point3) -> Point3 {
        self.origin + self.axis * (p - self.origin).dot(self.axis)
    }

    /// Replace the band's cylinder by `surface`.
    fn set_band(&mut self, surface: NurbsSurface) {
        self.topo
            .face_mut(self.band)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(surface));
    }
}

/// The quarter arc from contact `[0]` to contact `[1]` of `row` as a
/// rational quadratic, its middle pole pushed out by `bulge`.
fn quarter_section(rounded: &RoundedBox, row: [Point3; 2], bulge: f64) -> Vec<Point3> {
    let centre = rounded.centre_at(row[0]);
    let corner = row[0] + (row[1] - centre);
    let outward = (corner - centre).normalize().unwrap();
    vec![row[0], corner + outward * bulge, row[1]]
}

/// A 10 mm box with one vertical edge rounded R2, the round's cylinder then
/// replaced by the same quarter arc as a rational B-spline, its middle pole
/// pushed out by `bulge` and given the weight `weight` (the exact arc's is
/// `1/√2`). Returns the arena, the solid, the band face and the round's axis
/// point and direction.
fn nurbs_round(bulge: f64, weight: f64) -> (Topology, SolidId, FaceId, Point3, Vec3) {
    let mut rounded = RoundedBox::new();
    let bottom = quarter_section(&rounded, rounded.bottom, bulge);
    let top = quarter_section(&rounded, rounded.top, bulge);
    let points: Vec<Vec<Point3>> = (0..3).map(|i| vec![bottom[i], top[i]]).collect();
    let weights = vec![vec![1.0, 1.0], vec![weight, weight], vec![1.0, 1.0]];
    let surface = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        points,
        weights,
    )
    .unwrap();
    rounded.set_band(surface);
    let RoundedBox {
        topo,
        solid,
        band,
        origin,
        axis,
        ..
    } = rounded;
    (topo, solid, band, origin, axis)
}

/// The largest sampled distance from the band to the cylinder of radius 2
/// about the round's axis.
fn sampled_deviation(topo: &Topology, face: FaceId, origin: Point3, axis: Vec3) -> f64 {
    let FaceSurface::Nurbs(surface) = topo.face(face).unwrap().surface() else {
        panic!("band is NURBS");
    };
    let mut worst = 0.0_f64;
    for i in 0..=40 {
        for j in 0..=10 {
            let p = surface.evaluate(f64::from(i) / 40.0, f64::from(j) / 10.0);
            let w = p - origin;
            let radial = (w - axis * w.dot(axis)).length();
            worst = worst.max((radial - 2.0).abs());
        }
    }
    worst
}

#[test]
fn an_exact_round_carried_as_a_bspline_is_recognized() {
    let (topo, solid, band, _, _) = nurbs_round(0.0, FRAC_1_SQRT_2);
    let reading = recognize_blend_face(&topo, solid, band).unwrap().unwrap();
    assert!((reading.radius - 2.0).abs() < 1e-9, "{reading:?}");
    assert!(reading.convex);
    assert_eq!(reading.tier, BlendFaceTier::Recognized);
    assert!(reading.deviation_bound < 1e-9, "{reading:?}");
    assert_eq!(reading.limits, BlendFaceLimits::for_radius(reading.radius));
    assert!((reading.limits.recognized - 0.01).abs() < 1e-12);
    assert!((reading.limits.approximate - 0.02).abs() < 1e-12);
    // Every NURBS face of the solid is reported; this is the only one.
    let all = recognize_blend_faces(&topo, solid).unwrap();
    assert_eq!(all.len(), 1);
    assert_eq!(all[0].as_ref().unwrap().face, band);
}

/// Read the round perturbed by `bulge` and `weight`: a reading's bound must
/// be at or above the sampled distance from the true rolling ball of its
/// radius, and a refusal must be on the bound or the supports. Pushes the
/// outcome, named `label`.
fn read_perturbed(bulge: f64, weight: f64, outcomes: &mut Vec<(String, String)>) {
    let label = format!("bulge {bulge} weight {weight}");
    let (topo, solid, band, origin, axis) = nurbs_round(bulge, weight);
    let sampled = sampled_deviation(&topo, band, origin, axis);
    match recognize_blend_face(&topo, solid, band).unwrap() {
        Ok(reading) => {
            // The bound is about the measured radius `R`: the ball of
            // radius `R` on the planes `x = 10` and `y = 10` rolls along
            // the line `x = y = 10 − R`, parallel to the box's z axis.
            let FaceSurface::Nurbs(surface) = topo.face(band).unwrap().surface() else {
                panic!("band is NURBS");
            };
            assert!(axis.x().abs() < 1e-12 && axis.y().abs() < 1e-12);
            let line = 10.0 - reading.radius;
            let mut worst = 0.0_f64;
            for i in 0..=200 {
                for j in 0..=4 {
                    let p = surface.evaluate(f64::from(i) / 200.0, f64::from(j) / 4.0);
                    let radial = (p.x() - line).hypot(p.y() - line);
                    worst = worst.max((radial - reading.radius).abs());
                }
            }
            outcomes.push((
                label.clone(),
                format!("bound {:.3e}", reading.deviation_bound),
            ));
            assert!(
                reading.deviation_bound >= worst,
                "{label}: bound {} below sampled {worst}",
                reading.deviation_bound
            );
        }
        Err(refusal) => {
            // Past the tier, or bulged so far its sides leave the
            // planes' tangency: either way not a blend.
            assert!(
                matches!(
                    refusal.reason,
                    BlendFaceRefusalReason::NotWithinBound { .. }
                        | BlendFaceRefusalReason::NoSupports { .. }
                ),
                "{label}: {refusal}"
            );
            assert!(sampled > 0.0);
            outcomes.push((label, refusal.to_string()));
        }
    }
}

#[test]
fn a_bulged_round_is_bounded_soundly_or_refused() {
    let mut outcomes = Vec::new();
    for bulge in [0.004, 0.012, 0.03, 0.06, 0.1, 0.3] {
        read_perturbed(bulge, FRAC_1_SQRT_2, &mut outcomes);
    }
    // A bulge that turns the band's sides off the planes is never read.
    let (_, why) = outcomes.last().unwrap();
    assert!(!why.starts_with("bound "), "the 0.3 bulge was read: {why}");
}

/// A middle weight off `1/√2` keeps the band tangent to both planes along
/// its sides but turns its sections into conics. Each is bounded at or
/// above its sampled distance from the rolling ball of the radius measured
/// for it (a conic may lie close to a circle of another radius), and the
/// flattest, weight 0.6, is refused on its bound.
#[test]
fn a_reweighted_round_is_bounded_soundly_or_refused() {
    let mut outcomes = Vec::new();
    for weight in [0.6, 0.66, 0.72, 0.75, 0.8, 0.9] {
        read_perturbed(0.0, weight, &mut outcomes);
    }
    let (label, why) = &outcomes[0];
    assert!(why.contains("past the approximate limit"), "{label}: {why}");
}

#[test]
fn analytic_faces_and_unsupported_faces_are_refused_by_name() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let face = solid_faces(&topo, solid).unwrap()[0];
    let refusal = recognize_blend_face(&topo, solid, face)
        .unwrap()
        .unwrap_err();
    assert_eq!(refusal.reason, BlendFaceRefusalReason::NotFreeform);
    assert!(recognize_blend_faces(&topo, solid).unwrap().is_empty());
}

#[test]
fn tier_limits_follow_the_policy() {
    let small = BlendFaceLimits::for_radius(0.5);
    assert!((small.recognized - 0.01).abs() < 1e-15);
    assert!((small.approximate - 0.01).abs() < 1e-15);
    let large = BlendFaceLimits::for_radius(40.0);
    assert!((large.recognized - 0.04).abs() < 1e-15);
    assert!((large.approximate - 0.4).abs() < 1e-15);
}

fn stationary_round(start: f64, end: f64) -> RoundedBox {
    let mut rounded = RoundedBox::new();
    let bottom = quarter_section(&rounded, rounded.bottom, 0.0);
    let top = quarter_section(&rounded, rounded.top, 0.0);
    let middle: Vec<Point3> = (0..3)
        .map(|i| {
            Point3::new(
                bottom[i].x(),
                bottom[i].y(),
                0.5 * (bottom[i].z() + top[i].z()),
            )
        })
        .collect();
    let points: Vec<Vec<Point3>> = (0..3)
        .map(|i| vec![bottom[i], middle[i], middle[i], top[i]])
        .collect();
    let weights: Vec<Vec<f64>> = [1.0, FRAC_1_SQRT_2, 1.0]
        .into_iter()
        .map(|w| vec![w; 4])
        .collect();
    let surface = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, start, end, 1.0, 1.0],
        points,
        weights,
    )
    .unwrap();
    assert!(surface.point_and_normal(0.5, 0.5).1.is_err());
    rounded.set_band(surface);
    rounded
}

#[test]
fn refuses_when_no_station_has_a_normal() {
    let rounded = stationary_round(0.12, 0.88);
    let refusal = recognize_blend_face(&rounded.topo, rounded.solid, rounded.band)
        .unwrap()
        .unwrap_err();
    assert!(
        matches!(refusal.reason, BlendFaceRefusalReason::Undecided { reason, .. }
        if reason.contains("side")),
        "{refusal:?}"
    );
}

/// The exact R2 round carried as a B-spline whose spine stands still over
/// its middle (`v ∈ [0.4, 0.6]`, two equal pole rows at mid-height): every
/// point still lies on the cylinder, but the face has no normal at the
/// middle of the band, where the ball's side was read. It is read at the
/// next station instead (it was read as concave: a round is convex).
#[test]
fn a_round_with_no_normal_at_its_middle_reads_its_side_elsewhere() {
    let rounded = stationary_round(0.4, 0.6);
    let reading = recognize_blend_face(&rounded.topo, rounded.solid, rounded.band)
        .unwrap()
        .unwrap();
    assert!((reading.radius - 2.0).abs() < 1e-9, "{reading:?}");
    assert_eq!(reading.tier, BlendFaceTier::Recognized);
    assert!(reading.convex, "{reading:?}");
}

/// The side is decided only by a centre well off the tangent plane: an
/// offset that is not finite, zero or under half the radius decides nothing
/// (the caller then tries another station, and refuses when none decides).
#[test]
fn the_balls_side_is_decided_only_well_off_the_tangent_plane() {
    assert_eq!(decided_side(-2.0, 2.0), Some(true));
    assert_eq!(decided_side(2.0, 2.0), Some(false));
    assert_eq!(decided_side(-1.01, 2.0), Some(true));
    for side in [
        0.0,
        -0.0,
        1e-300,
        -0.9,
        1.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert_eq!(decided_side(side, 2.0), None, "{side}");
    }
    assert_eq!(decided_side(-1.0, f64::NAN), None);
}

/// The bound is one-way, to the full characteristic circles: the
/// three-quarter arc from the contact on `x = 10` the long way round the
/// round's axis to the contact on `y = 10` lies on the same cylinder, ends
/// on both planes tangent to them, and reads within rounding of it, yet it
/// is not the blend between the contacts: its middle lies `4 sin 67.5° ≈
/// 3.7` from the quarter arc a ball rolling on both planes would leave.
#[test]
fn the_bound_does_not_tell_the_far_arc_from_the_blend() {
    let mut rounded = RoundedBox::new();
    // Three quarter turns from contact `[0]` (angle 0) down through
    // angles −90° and −180° to contact `[1]` (angle −270°, that is 90°).
    let section = |row: [Point3; 2]| -> Vec<Point3> {
        let centre = rounded.centre_at(row[0]);
        let (e1, e2) = (row[0] - centre, row[1] - centre);
        let at = |degrees: f64, scale: f64| {
            let (sin, cos) = degrees.to_radians().sin_cos();
            centre + (e1 * cos + e2 * sin) * scale
        };
        let corner = std::f64::consts::SQRT_2;
        vec![
            at(0.0, 1.0),
            at(-45.0, corner),
            at(-90.0, 1.0),
            at(-135.0, corner),
            at(-180.0, 1.0),
            at(-225.0, corner),
            row[1],
        ]
    };
    let (bottom, top) = (section(rounded.bottom), section(rounded.top));
    let points: Vec<Vec<Point3>> = (0..7).map(|i| vec![bottom[i], top[i]]).collect();
    let weights: Vec<Vec<f64>> = (0..7)
        .map(|i| vec![if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 }; 2])
        .collect();
    let third = 1.0 / 3.0;
    let surface = NurbsSurface::new(
        2,
        1,
        vec![
            0.0,
            0.0,
            0.0,
            third,
            third,
            2.0 * third,
            2.0 * third,
            1.0,
            1.0,
            1.0,
        ],
        vec![0.0, 0.0, 1.0, 1.0],
        points,
        weights,
    )
    .unwrap();
    let middle = surface.evaluate(0.5, 0.5);
    rounded.set_band(surface);
    let reading = recognize_blend_face(&rounded.topo, rounded.solid, rounded.band)
        .unwrap()
        .unwrap();
    assert!((reading.radius - 2.0).abs() < 1e-9, "{reading:?}");
    assert_eq!(reading.tier, BlendFaceTier::Recognized);
    assert!(reading.deviation_bound < 1e-9, "{reading:?}");
    // The blend's arc: the quarter between the contacts nearest the box's
    // corner edge `x = y = 10`, sampled densely.
    let centre = rounded.centre_at(middle);
    let blend_arc_distance = (0..=900)
        .map(|k| {
            let angle = (f64::from(k) / 10.0).to_radians();
            let on_arc = centre + Vec3::new(2.0 * angle.cos(), 2.0 * angle.sin(), 0.0);
            (middle - on_arc).length()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(
        blend_arc_distance > 3.69 && blend_arc_distance > reading.limits.approximate,
        "the far arc's middle is {blend_arc_distance} from the blend's arc"
    );
}

/// A face of another solid is invalid input, not a reading or a refusal.
#[test]
fn a_face_of_another_solid_is_invalid_input() {
    let mut rounded = RoundedBox::new();
    let other = make_box(&mut rounded.topo, 1.0, 1.0, 1.0).unwrap();
    let foreign = solid_faces(&rounded.topo, other).unwrap()[0];
    let error = recognize_blend_face(&rounded.topo, rounded.solid, foreign).unwrap_err();
    assert!(
        matches!(error, OperationsError::InvalidInput { .. }),
        "{error:?}"
    );
    // The band itself is read against its own solid, and is a face of no
    // other.
    assert!(recognize_blend_face(&rounded.topo, rounded.solid, rounded.band).is_ok());
    let error = recognize_blend_face(&rounded.topo, other, rounded.band).unwrap_err();
    assert!(
        matches!(error, OperationsError::InvalidInput { .. }),
        "{error:?}"
    );
}
