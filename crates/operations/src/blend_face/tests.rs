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
            // Past the tier, bulged so far its sides leave the planes'
            // tangency, or (a conic read at a smaller radius) running past
            // the smaller ball's contacts: either way not a blend.
            assert!(
                matches!(
                    refusal.reason,
                    BlendFaceRefusalReason::NotWithinBound { .. }
                        | BlendFaceRefusalReason::NoSupports { .. }
                        | BlendFaceRefusalReason::OffArc { .. }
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

/// The exact R2 round carried as a B-spline whose spine stands still over
/// its middle (two equal pole rows at mid-height over `[start, end]`): every
/// point still lies on the cylinder, but the face has no normal over that
/// stretch. Those patches are one section each, left out of the rail and
/// side certificates; the rest of the band decides both, and the round reads
/// convex (it was once read concave there, and then refused when no
/// sampled station had a normal).
#[test]
fn a_round_whose_spine_stands_still_is_certified_on_the_rest() {
    for (start, end) in [(0.4, 0.6), (0.12, 0.88)] {
        let rounded = stationary_round(start, end);
        let reading = recognize_blend_face(&rounded.topo, rounded.solid, rounded.band)
            .unwrap()
            .unwrap();
        assert!((reading.radius - 2.0).abs() < 1e-9, "{reading:?}");
        assert_eq!(reading.tier, BlendFaceTier::Recognized);
        assert!(reading.convex, "{reading:?}");
        for rail in reading.rails {
            assert!(
                rail.offset < 1e-9 && rail.angle < 1e-9 && rail.reach < 1e-9,
                "{rail:?}"
            );
        }
    }
}

/// The poles, weights and knots of a rational quadratic B-spline running
/// round the round's axis at the level of `row` through the circular arcs
/// `arcs` (degrees from contact `[0]` toward contact `[1]`, the band's
/// quarter arc being `(0, 90)`), radius 2, joined end to end.
fn arc_chain(rounded: &RoundedBox, row: [Point3; 2], arcs: &[(f64, f64)]) -> Section {
    let centre = rounded.centre_at(row[0]);
    let (e1, e2) = (row[0] - centre, row[1] - centre);
    let at = |degrees: f64, scale: f64| {
        let (sin, cos) = degrees.to_radians().sin_cos();
        centre + (e1 * cos + e2 * sin) * scale
    };
    let mut points = vec![at(arcs[0].0, 1.0)];
    let mut weights = vec![1.0];
    let mut knots = vec![0.0; 3];
    for (k, &(from, to)) in arcs.iter().enumerate() {
        let half = (0.5 * (to - from)).to_radians().cos();
        points.push(at(0.5 * (from + to), 1.0 / half));
        weights.push(half);
        points.push(at(to, 1.0));
        weights.push(1.0);
        #[allow(clippy::cast_precision_loss)]
        let knot = (k + 1) as f64 / arcs.len() as f64;
        let repeat = if k + 1 == arcs.len() { 3 } else { 2 };
        knots.extend(std::iter::repeat_n(knot, repeat));
    }
    Section {
        points,
        weights,
        knots,
    }
}

struct Section {
    points: Vec<Point3>,
    weights: Vec<f64>,
    knots: Vec<f64>,
}

/// Replace the round's band by the sections `columns`, joined linearly
/// along the spine at the knots `spine` (degree one).
fn set_sections(rounded: &mut RoundedBox, columns: &[Section], spine: Vec<f64>) {
    let rows = columns[0].points.len();
    let points = (0..rows)
        .map(|i| columns.iter().map(|c| c.points[i]).collect())
        .collect();
    let weights = (0..rows)
        .map(|i| columns.iter().map(|c| c.weights[i]).collect())
        .collect();
    let surface =
        NurbsSurface::new(2, 1, columns[0].knots.clone(), spine, points, weights).unwrap();
    rounded.set_band(surface);
}

/// The round with every section the arc chain `arcs`.
fn round_of_arcs(arcs: &[(f64, f64)]) -> RoundedBox {
    let mut rounded = RoundedBox::new();
    let columns = [
        arc_chain(&rounded, rounded.bottom, arcs),
        arc_chain(&rounded, rounded.top, arcs),
    ];
    set_sections(&mut rounded, &columns, vec![0.0, 0.0, 1.0, 1.0]);
    rounded
}

/// The round with the section `notch` at the level 0.305 of the spine,
/// blended linearly into the quarter arc (split at 1°) at 0.299 and 0.311:
/// a stretch between every sample the search for supports and the witness
/// of a turn read (`k / 64` and `(k + 0.437) / 17`).
fn round_with_notch(notch: impl FnOnce(&RoundedBox, [Point3; 2]) -> Section) -> RoundedBox {
    let mut rounded = RoundedBox::new();
    let arcs = [(0.0, 1.0), (1.0, 90.0)];
    let row = |level: f64| {
        [0, 1].map(|k| {
            let (b, t) = (rounded.bottom[k], rounded.top[k]);
            b + (t - b) * level
        })
    };
    let columns = [
        arc_chain(&rounded, rounded.bottom, &arcs),
        arc_chain(&rounded, row(0.299), &arcs),
        notch(&rounded, row(0.305)),
        arc_chain(&rounded, row(0.311), &arcs),
        arc_chain(&rounded, rounded.top, &arcs),
    ];
    set_sections(
        &mut rounded,
        &columns,
        vec![0.0, 0.0, 0.299, 0.305, 0.311, 1.0, 1.0],
    );
    rounded
}

fn read(rounded: &RoundedBox) -> BlendFaceResult {
    recognize_blend_face(&rounded.topo, rounded.solid, rounded.band).unwrap()
}

/// The three-quarter arc from the contact on `x = 10` the long way round
/// the round's axis to the contact on `y = 10` lies on the same cylinder and
/// ends on both planes tangent to them, but it is not the blend between the
/// contacts: its middle lies `4 sin 67.5° ≈ 3.7` from the quarter arc a ball
/// rolling on both planes leaves. Its bound to the full circles is within
/// rounding (it was recognized on that bound alone); its bound to the
/// blend's arc is at or above that distance, and it is refused on it.
#[test]
fn the_far_arc_is_refused_on_its_distance_from_the_blend() {
    let rounded = round_of_arcs(&[(0.0, -90.0), (-90.0, -180.0), (-180.0, -270.0)]);
    let FaceSurface::Nurbs(surface) = rounded.topo.face(rounded.band).unwrap().surface() else {
        panic!("band is NURBS");
    };
    let middle = surface.evaluate(0.5, 0.5);
    let centre = rounded.centre_at(middle);
    let blend_arc_distance = (0..=900)
        .map(|k| {
            let angle = (f64::from(k) / 10.0).to_radians();
            let on_arc = centre + Vec3::new(2.0 * angle.cos(), 2.0 * angle.sin(), 0.0);
            (middle - on_arc).length()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(blend_arc_distance > 3.69, "{blend_arc_distance}");
    let refusal = read(&rounded).unwrap_err();
    match refusal.reason {
        BlendFaceRefusalReason::OffArc { radius, bound, .. } => {
            assert!((radius - 2.0).abs() < 1e-9);
            assert!(bound >= blend_arc_distance, "{refusal}");
        }
        _ => panic!("{refusal}"),
    }
}

/// Sections running 0.02 rad past the contact on `y = 10` (their sides
/// 4e-4 inside the plane, their normals 0.02 off its) lie on the ball's
/// circle but leave the blend's arc by up to `4 sin 0.01 ≈ 0.04`: within
/// the tangency allowance `t₂ + 2 sin 0.03 ≈ 0.08`, so read, the overshoot
/// in `arc_bound` and the angle on that rail.
#[test]
fn sections_overshooting_a_contact_report_it_on_the_arc_bound() {
    let over = 0.02_f64.to_degrees();
    let reading = read(&round_of_arcs(&[(0.0, 90.0 + over)])).unwrap();
    let past = 4.0 * 0.01_f64.sin();
    assert!(reading.deviation_bound < 1e-6, "{reading:?}");
    assert!(
        reading.arc_bound >= past && reading.arc_bound < 1.5 * past,
        "{reading:?}"
    );
    let angle = reading.rails[0].angle.max(reading.rails[1].angle);
    assert!((0.0199..0.025).contains(&angle), "{reading:?}");
}

/// Over a stretch of the band between every sample, its sections run up to
/// 0.06 rad past the contact on `y = 10`: up to
/// `4 sin 0.03 ≈ 0.12` off the blend's arc, past the allowance. Refused.
#[test]
fn sections_running_on_past_a_contact_between_samples_are_refused() {
    let over = 0.06_f64.to_degrees();
    let rounded =
        round_with_notch(|rounded, row| arc_chain(rounded, row, &[(0.0, 1.0), (1.0, 90.0 + over)]));
    let refusal = read(&rounded).unwrap_err();
    match refusal.reason {
        // The bound reported is of the first piece splitting could not
        // bring within the limit.
        BlendFaceRefusalReason::OffArc { bound, limit, .. } => {
            assert!(bound > limit, "{refusal}");
        }
        _ => panic!("{refusal}"),
    }
}

/// Sections stopping 0.02 rad short of the contact on `y = 10` lie on the
/// blend's arc: recognized, with the stop measured on that side's rail
/// (`reach` at or above the `4 sin 0.01` chord to the contact, the offset
/// at or above `2 (1 − cos 0.02)` from the plane) and none on the other.
#[test]
fn sections_stopping_short_report_it_on_the_rail() {
    let short = 0.02_f64.to_degrees();
    let rounded = round_of_arcs(&[(0.0, 90.0 - short)]);
    let reading = read(&rounded).unwrap();
    assert_eq!(reading.tier, BlendFaceTier::Recognized, "{reading:?}");
    assert!(reading.convex);
    assert!(reading.deviation_bound < 1e-6, "{reading:?}");
    let (stopped, full) = if reading.rails[0].reach > reading.rails[1].reach {
        (reading.rails[0], reading.rails[1])
    } else {
        (reading.rails[1], reading.rails[0])
    };
    let chord = 4.0 * 0.01_f64.sin();
    assert!(
        stopped.reach >= chord && stopped.reach < 1.1 * chord,
        "{stopped:?}"
    );
    let gap = 2.0 * (1.0 - 0.02_f64.cos());
    assert!(
        stopped.offset >= gap && stopped.offset < 2.0 * gap,
        "{stopped:?}"
    );
    assert!(
        stopped.angle >= 0.0199 && stopped.angle < 0.025,
        "{stopped:?}"
    );
    assert!(full.reach < 1e-9 && full.offset < 1e-9, "{full:?}");
}

/// Over a stretch of the band between every sample (the search for
/// supports and the witness of a turn), it meets the plane `x = 10` at up
/// to 0.1 rad: the first arc's middle pole is turned 0.1 rad about the
/// contact, moving the face under 2e-3 off the cylinder. The certified rail
/// sees the angle along the whole side and refuses it.
#[test]
fn a_rail_that_is_not_tangent_between_samples_is_refused() {
    let rounded = round_with_notch(|rounded, row| {
        let mut section = arc_chain(rounded, row, &[(0.0, 1.0), (1.0, 90.0)]);
        let contact = section.points[0];
        let centre = rounded.centre_at(contact);
        let (e1, e2) = (
            (contact - centre).normalize().unwrap(),
            (row[1] - centre).normalize().unwrap(),
        );
        let arm = section.points[1] - contact;
        let (a, b) = (arm.dot(e1), arm.dot(e2));
        let (sin, cos) = 0.1_f64.sin_cos();
        section.points[1] = contact + e1 * (a * cos - b * sin) + e2 * (a * sin + b * cos);
        section
    });
    let refusal = read(&rounded).unwrap_err();
    match refusal.reason {
        BlendFaceRefusalReason::NotTangent { support, angle, .. } => {
            assert_eq!(support, 0, "{refusal}");
            assert!(angle >= 0.09, "{refusal}");
        }
        _ => panic!("{refusal}"),
    }
}

/// Over a stretch of the band between every sample, its sections start up
/// to 10° short of the contact on `x = 10`: that side is
/// `2 (1 − cos 10°) ≈ 0.03` off the plane there, past `t₂`, though no
/// sample sees it.
#[test]
fn a_rail_leaving_its_support_between_samples_is_refused() {
    let rounded =
        round_with_notch(|rounded, row| arc_chain(rounded, row, &[(10.0, 11.0), (11.0, 90.0)]));
    let refusal = read(&rounded).unwrap_err();
    match refusal.reason {
        BlendFaceRefusalReason::OffSupport {
            support, offset, ..
        } => {
            assert_eq!(support, 0, "{refusal}");
            assert!(
                offset >= 2.0 * (1.0 - 10.0_f64.to_radians().cos()),
                "{refusal}"
            );
        }
        _ => panic!("{refusal}"),
    }
}

/// Sections that run the quarter arc, back over its second half and forward
/// again lie on the blend's arc everywhere and meet both planes tangent to
/// them, but over the middle stretch the face is turned over: the ball's
/// centre lies on its outer side there. Refused as no blend.
#[test]
fn a_face_folded_over_its_arc_is_refused() {
    let rounded = round_of_arcs(&[(0.0, 90.0), (90.0, 45.0), (45.0, 90.0)]);
    let refusal = read(&rounded).unwrap_err();
    assert!(
        matches!(
            refusal.reason,
            BlendFaceRefusalReason::NotABlend { reason, .. } if reason.contains("folds")
        ),
        "{refusal}"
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

/// A round whose sections are conics (its middle weight off `1/√2`) is
/// neither an exact nor a measured blend, but is read within a bound: the
/// group of either plane it rolls on takes it as a bounded member, reports
/// its bound, and every removal of the group refuses it, typed, leaving the
/// arena unchanged.
#[test]
fn a_bounded_round_joins_its_group_and_removal_refuses_it() {
    use crate::blend_cluster::{
        BlendMemberForm, Convexity, recognize_blend_cluster, remove_blend_cluster,
    };
    let (mut topo, solid, band, _, _) = nurbs_round(0.0, 0.75);
    let reading = recognize_blend_face(&topo, solid, band).unwrap().unwrap();
    for seed in std::iter::once(band).chain(reading.supports.iter().flatten().copied()) {
        let cluster = recognize_blend_cluster(&topo, solid, seed).unwrap();
        assert_eq!(cluster.members.len(), 1, "seed {}", seed.index());
        let member = &cluster.members[0];
        assert_eq!(member.faces, vec![band]);
        assert_eq!(member.convexity, Convexity::Convex);
        assert!((member.radius - reading.radius).abs() < 1e-12);
        assert_eq!(
            member.form,
            BlendMemberForm::BoundedRollingBall {
                deviation_bound: reading.bound(),
                tier: reading.tier,
            }
        );
        assert!(!cluster.is_exact());
        let before = topo.allocated_slot_count();
        let error = remove_blend_cluster(&mut topo, solid, &cluster).unwrap_err();
        assert!(
            matches!(
                error,
                OperationsError::BlendCluster(
                    crate::blend_cluster::BlendClusterError::NoSharpForm {
                        kind: crate::RefusalKind::Unsupported,
                        ..
                    }
                )
            ),
            "{error}"
        );
        assert_eq!(topo.allocated_slot_count(), before);
    }
    // Subset removal, band resize, support move, prepared edit and draft
    // all fail closed on a bounded member with the arena unchanged.
    let cluster = recognize_blend_cluster(&topo, solid, band).unwrap();
    let support = reading.supports[0][0];
    let before = topo.allocated_slot_count();
    let err =
        crate::blend_cluster::remove_blend_members(&mut topo, solid, &cluster, &[0]).unwrap_err();
    assert!(matches!(
        err,
        OperationsError::BlendCluster(crate::blend_cluster::BlendClusterError::NoSharpForm {
            kind: crate::RefusalKind::Unsupported,
            ..
        })
    ));
    assert_eq!(topo.allocated_slot_count(), before);

    assert!(
        crate::blend_cluster::resize_band_through_group(
            &mut topo,
            solid,
            band,
            reading.radius,
            reading.radius * 0.8,
        )
        .unwrap()
        .is_none()
    );
    assert_eq!(topo.allocated_slot_count(), before);

    assert!(
        crate::blend_cluster::move_faces_through_group(&mut topo, solid, &[support], 0.5)
            .unwrap()
            .is_none()
    );
    assert_eq!(topo.allocated_slot_count(), before);

    let err =
        crate::blend_cluster::PreparedGroupEdit::prepare_band(&topo, solid, band, reading.radius)
            .unwrap_err();
    assert!(
        matches!(
            err,
            OperationsError::BlendCluster(crate::blend_cluster::BlendClusterError::NotPrepared {
                kind: crate::RefusalKind::Unsupported,
                ..
            })
        ),
        "{err}"
    );
    assert_eq!(topo.allocated_slot_count(), before);

    let err = crate::draft::draft(
        &mut topo,
        solid,
        &[support],
        remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
        remus_math::vec::Point3::new(0.0, 0.0, 0.0),
        5.0_f64.to_radians(),
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            OperationsError::Unsupported { .. }
                | OperationsError::UnsupportedEdit { .. }
                | OperationsError::BlendCluster(_)
        ),
        "{err}"
    );
    assert_eq!(topo.allocated_slot_count(), before);
}

#[test]
fn cylinder_proof_checks_the_net_and_uses_current_handles() {
    let (topo, solid, face, origin, axis) = nurbs_round(0.0, FRAC_1_SQRT_2);
    let reading = recognize_blend_face(&topo, solid, face).unwrap().unwrap();
    let FaceSurface::Nurbs(surface) = topo.face(face).unwrap().surface() else {
        unreachable!()
    };
    let cylinder = |radius| Support {
        carrier: Carrier::Cylinder {
            origin,
            axis,
            radius,
        },
        sign: 1.0,
    };
    let mut band = Band {
        surface,
        layout: Layout {
            section_is_u: true,
            faces: reading.supports.clone(),
            supports: [cylinder(15.0), cylinder(12.0)],
        },
    };
    let key = |band: &Band<'_>| cylinder_proof::key(band, false, 2.0).unwrap();
    let original = key(&band);
    cylinder_proof::remember(original.clone(), &reading);
    let next = reading.supports[0][0];
    let supports = [vec![face], vec![reading.supports[1][0]]];
    let hit = cylinder_proof::find(&original, next, &supports).unwrap();
    assert_eq!(hit.face, next);
    assert_eq!(hit.supports, supports);
    assert_eq!(hit.bound().to_bits(), reading.bound().to_bits());
    assert_ne!(original, cylinder_proof::key(&band, true, 2.0).unwrap());
    assert_ne!(original, cylinder_proof::key(&band, false, 2.1).unwrap());
    band.layout.supports[0] = cylinder(15.0_f64.next_up());
    assert_ne!(original, key(&band));
    band.layout.supports[0] = cylinder(15.0);
    band.layout.supports[1].sign = -1.0;
    assert_ne!(original, key(&band));
    band.layout.supports[1].sign = 1.0;
    band.layout.section_is_u = false;
    assert_ne!(original, key(&band));
    band.layout.section_is_u = true;
    let mut points = surface.control_points().to_vec();
    let p = points[1][0];
    points[1][0] = Point3::new(p.x().next_up(), p.y(), p.z());
    let changed = surface.with_control_points(points).unwrap();
    band.surface = &changed;
    assert_ne!(original, key(&band));
}
