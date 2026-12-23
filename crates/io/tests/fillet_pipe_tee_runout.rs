//! Fillets along the seams of an equal-diameter pipe tee, which run out where
//! the two pipes are tangent.
//!
//! The tee (`data/pipe-tee.step`, exported by remus) is a Ø30/Ø24 run along x
//! with a Ø30/Ø24 branch along z standing on it. Equal radii make each seam
//! two half-ellipses that cross at `(0, ±R, 0)`, where the walls are tangent:
//! a rolling ball's contacts close onto those vertices and the band narrows to
//! nothing there. Each half-ellipse is two quarter edges between the faces it
//! joins (the run's wall is two faces, one either side of the branch), and the
//! branch wall's seam ruling stands on one of them at `(±R, 0, R)`. Every
//! fillet of these seams used to be refused: the whole seam as "2 stripes
//! meet" at a tangent vertex, one half as a trimming failure.
//!
//! The result is held to the solid-verification bar (both validators, a
//! closed shell, watertight meshes at two deflections, the API volume against
//! the summed mesh volume) and to an independent oracle: a fillet of radius
//! `r` on the outer seam fills exactly the air no ball of radius `r` lying in
//! the air reaches, and one on the bore's seam removes exactly the wall no
//! ball of radius `r` lying in the wall reaches. For two cylinders whose axes
//! cross square, the centres of such balls are the points at least `r` from
//! both, whose boundary has a closed form; points along each seam's bisector
//! are classified against it.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use remus_check::classify::PointClassification as PointClass;
use remus_io::step::reader::read_step;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::measure;
use remus_operations::query::filter_filletable_edges;
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// The pipes' outer radius.
const OUTER: f64 = 15.0;
/// The bores' radius.
const BORE: f64 = 12.0;

fn load() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = read_step(include_str!("data/pipe-tee.step"), &mut topo).unwrap()[0];
    (topo, solid)
}

/// The seam edges between the pipes of radius `radius`: the quarter
/// ellipses whose minor semi-axis is that radius.
fn seam(topo: &Topology, solid: SolidId, radius: f64) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(),
                EdgeCurve::Ellipse(ellipse) if (ellipse.semi_minor() - radius).abs() < 1e-9)
        })
        .collect()
}

fn fillet(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], radius: f64) -> SolidId {
    let edges = filter_filletable_edges(topo, solid, edges).unwrap();
    assert!(!edges.is_empty(), "no filletable edges for R{radius}");
    let result = fillet_cascade(topo, solid, &edges, radius)
        .unwrap_or_else(|e| panic!("R{radius} fillet: {e}"));
    assert!(result.failed.is_empty(), "R{radius}: partial blend");
    result.solid
}

fn classify(topo: &Topology, solid: SolidId, at: Point3) -> PointClass {
    remus_check::classify::classify_point(
        topo,
        solid,
        at,
        &remus_check::classify::ClassifyOptions::default(),
    )
    .unwrap()
}

/// The solid-verification bar; returns the API volume at the finer
/// deflection.
fn verify(topo: &Topology, solid: SolidId, label: &str) -> f64 {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    assert!(
        remus_topology::validation::validate_shell_closed(shell, topo).is_ok(),
        "{label}: open shell"
    );
    let adjacency = AdjacencyIndex::build(topo, solid).unwrap();
    assert!(adjacency.boundary_edges().is_empty(), "{label}: free edges");
    assert!(
        adjacency.non_manifold_edges().is_empty(),
        "{label}: non-manifold edges"
    );

    let bbox = measure::solid_bounding_box(topo, solid).unwrap();
    let diagonal = (bbox.max - bbox.min).length();
    let mut volumes = Vec::new();
    for deflection in [diagonal * 1e-4, diagonal * 2e-5] {
        let api = measure::solid_volume(topo, solid, deflection).unwrap();
        let mesh = remus_operations::tessellate::tessellate_solid_with_tolerance(
            topo, solid, deflection, 0.15,
        )
        .unwrap();
        let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
        assert_eq!(quality.boundary_edges, 0, "{label}: mesh boundary edges");
        assert_eq!(
            quality.non_manifold_edges, 0,
            "{label}: mesh non-manifold edges"
        );
        let origin = bbox.min;
        let summed: f64 = mesh
            .indices
            .chunks_exact(3)
            .map(|ix| {
                let a = mesh.positions[ix[0] as usize] - origin;
                let b = mesh.positions[ix[1] as usize] - origin;
                let c = mesh.positions[ix[2] as usize] - origin;
                a.dot(b.cross(c)) / 6.0
            })
            .sum();
        assert!(
            (api - summed).abs() <= 1e-3 * api,
            "{label}: API volume {api} against mesh volume {summed} at {deflection}"
        );
        volumes.push(api);
    }
    assert!(
        (volumes[0] - volumes[1]).abs() <= 1e-4 * volumes[1],
        "{label}: volume moves with deflection: {volumes:?}"
    );
    volumes[1]
}

/// Distance from `p` to the solid cylinder of radius `radius` along x.
fn from_run(p: Point3, radius: f64) -> f64 {
    (p.y().hypot(p.z()) - radius).max(0.0)
}

/// Distance from `p` to the solid cylinder of radius `radius` along z,
/// standing on `z = 0`.
fn from_branch(p: Point3, radius: f64) -> f64 {
    (p.x().hypot(p.y()) - radius)
        .max(0.0)
        .hypot((-p.z()).max(0.0))
}

/// The nearest point of the solid cylinder along x to `p`.
fn nearest_on_run(p: Point3, radius: f64) -> Point3 {
    let rho = p.y().hypot(p.z());
    if rho <= radius {
        return p;
    }
    Point3::new(p.x(), p.y() * radius / rho, p.z() * radius / rho)
}

/// The nearest point of the solid cylinder along z, standing on `z = 0`, to
/// `p`.
fn nearest_on_branch(p: Point3, radius: f64) -> Point3 {
    let rho = p.x().hypot(p.y());
    let scale = if rho > radius { radius / rho } else { 1.0 };
    Point3::new(p.x() * scale, p.y() * scale, p.z().max(0.0))
}

/// Distance from `p` (outside both cylinders of radius `radius`) to the
/// centres of the balls of radius `r` that clear both: the points at least
/// `r` from each. Both cylinders are convex, so the nearest such centre lies
/// on one offset surface (the cylinder's nearest point moved `r` towards
/// `p`), where the other's clearance holds, or on the curve where the two
/// offsets meet, `(±ρ cos φ, ρ sin φ, ρ cos φ)` with `ρ = radius + r`.
fn to_clear_centres(p: Point3, radius: f64, r: f64) -> f64 {
    let clear = |c: Point3| from_run(c, radius) >= r - 1e-12 && from_branch(c, radius) >= r - 1e-12;
    if clear(p) {
        return 0.0;
    }
    let mut best = f64::INFINITY;
    for nearest in [nearest_on_run(p, radius), nearest_on_branch(p, radius)] {
        let away = p - nearest;
        let length = away.length();
        if length > 0.0 {
            let centre = nearest + away * (r / length);
            if clear(centre) {
                best = best.min((p - centre).length());
            }
        }
    }
    let rho = radius + r;
    let on_curve = |sign: f64, phi: f64| {
        let c = Point3::new(sign * rho * phi.cos(), rho * phi.sin(), rho * phi.cos());
        (p - c).length()
    };
    let half_pi = std::f64::consts::FRAC_PI_2;
    for sign in [-1.0, 1.0] {
        // A dense scan, then golden-section refinement around its best.
        let samples = 4000;
        let mut at = 0;
        let mut low = f64::INFINITY;
        for i in 0..=samples {
            let phi = -half_pi + std::f64::consts::PI * f64::from(i) / f64::from(samples);
            let d = on_curve(sign, phi);
            if d < low {
                low = d;
                at = i;
            }
        }
        let step = std::f64::consts::PI / f64::from(samples);
        let centre = -half_pi + step * f64::from(at);
        let (mut a, mut b) = ((centre - step).max(-half_pi), (centre + step).min(half_pi));
        let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
        for _ in 0..100 {
            let x1 = b - ratio * (b - a);
            let x2 = a + ratio * (b - a);
            if on_curve(sign, x1) < on_curve(sign, x2) {
                b = x2;
            } else {
                a = x1;
            }
        }
        best = best.min(low.min(on_curve(sign, f64::midpoint(a, b))));
    }
    best
}

/// Probes along the bisector of the seam between the cylinders of radius
/// `radius`, on the side away from both axes, at seam stations `ψ`
/// (`(σ R cos ψ, R sin ψ, R cos ψ)`), with `sides` choosing `σ`. Each comes
/// with whether no ball of radius `r` clearing both cylinders reaches it, or
/// is left out when it lies within `margin` of that boundary.
fn seam_probes(radius: f64, r: f64, sides: &[f64], margin: f64) -> Vec<(Point3, bool)> {
    let mut probes = Vec::new();
    for &sign in sides {
        for degrees in [-80.0_f64, -60.0, -40.0, -20.0, 0.0, 20.0, 40.0, 60.0, 80.0] {
            let psi = degrees.to_radians();
            let on_seam = Point3::new(
                sign * radius * psi.cos(),
                radius * psi.sin(),
                radius * psi.cos(),
            );
            let run_normal = Vec3::new(0.0, psi.sin(), psi.cos());
            let branch_normal = Vec3::new(sign * psi.cos(), psi.sin(), 0.0);
            let bisector = (run_normal + branch_normal).normalize().unwrap();
            for fraction in [0.02, 0.1, 0.25, 0.4, 0.6, 0.9, 1.3] {
                let p = on_seam + bisector * (fraction * r);
                if from_run(p, radius) <= 0.0 || from_branch(p, radius) <= 0.0 {
                    continue;
                }
                let reach = to_clear_centres(p, radius, r);
                if (reach - r).abs() < margin {
                    continue;
                }
                probes.push((p, reach > r));
            }
        }
    }
    probes
}

/// Each outer-seam probe is material exactly when the fillet fills it; each
/// bore-seam probe is material exactly when the fillet leaves it.
fn check_probes(
    topo: &Topology,
    solid: SolidId,
    probes: &[(Point3, bool)],
    outer: bool,
    label: &str,
) {
    assert!(probes.len() > 40, "{label}: only {} probes", probes.len());
    let filled = probes.iter().filter(|(_, unreached)| *unreached).count();
    assert!(
        filled > 10 && filled + 10 < probes.len(),
        "{label}: {filled} of {} probes inside the band",
        probes.len()
    );
    for &(at, unreached) in probes {
        let expected = if unreached == outer {
            PointClass::Inside
        } else {
            PointClass::Outside
        };
        assert_eq!(classify(topo, solid, at), expected, "{label}: probe {at:?}");
    }
}

/// The new faces: two walked bands per filleted seam, every other face as
/// it was.
fn assert_band_census(topo: &Topology, before: SolidId, after: SolidId, bands: usize) {
    let count = |solid: SolidId| {
        let mut nurbs = 0;
        let mut others = 0;
        for face in solid_faces(topo, solid).unwrap() {
            match topo.face(face).unwrap().surface() {
                FaceSurface::Nurbs(_) => nurbs += 1,
                _ => others += 1,
            }
        }
        (nurbs, others)
    };
    let (nurbs_before, others_before) = count(before);
    let (nurbs_after, others_after) = count(after);
    assert_eq!(nurbs_after - nurbs_before, bands, "walked bands");
    assert_eq!(others_after, others_before, "supports keep their carriers");
}

#[test]
fn outer_seam_fillets_run_out_at_the_tangent_points() {
    let (topo, solid) = load();
    let sharp = verify(&topo, solid, "sharp");
    for r in [0.5, 2.0, 4.0] {
        let label = format!("outer R{r}");
        let mut topo = topo.clone();
        let edges = seam(&topo, solid, OUTER);
        assert_eq!(edges.len(), 4, "the outer seam's quarter ellipses");
        let filleted = fillet(&mut topo, solid, &edges, r);
        assert_band_census(&topo, solid, filleted, 2);
        let volume = verify(&topo, filleted, &label);
        // A concave fillet adds material, no more than the 90° corner's
        // section `(1 − π/4) r²` along the whole seam (about 114.6 long)
        // would, since the walls open wider than square away from
        // `(±R, 0, R)`.
        let added = volume - sharp;
        let bound = (1.0 - std::f64::consts::FRAC_PI_4) * r * r * 114.6;
        assert!(
            added > 0.0 && added < bound,
            "{label}: added {added}, square-corner bound {bound}"
        );
        let probes = seam_probes(OUTER, r, &[-1.0, 1.0], 0.02 * r);
        check_probes(&topo, filleted, &probes, true, &label);
        // The input is untouched.
        assert_eq!(
            classify(
                &topo,
                solid,
                Point3::new(-15.0, 0.0, 15.0) + Vec3::new(-0.1, 0.0, 0.1) * r
            ),
            PointClass::Outside,
            "{label}: input corner"
        );
    }
}

#[test]
fn one_half_of_the_seam_fillets_alone() {
    let (topo, solid) = load();
    let r = 2.0;
    for edge in seam(&topo, solid, OUTER) {
        let mut topo = topo.clone();
        // One quarter names its whole half-ellipse, whose other quarter it
        // meets tangentially.
        let filleted = fillet(&mut topo, solid, &[edge], r);
        assert_band_census(&topo, solid, filleted, 1);
        let label = format!("half of the seam from {edge:?}");
        verify(&topo, filleted, &label);
        let (start, end) = {
            let data = topo.edge(edge).unwrap();
            (
                topo.vertex(data.start()).unwrap().point(),
                topo.vertex(data.end()).unwrap().point(),
            )
        };
        let side = if start.x() + end.x() > 0.0 { 1.0 } else { -1.0 };
        let filled = seam_probes(OUTER, r, &[side], 0.02 * r);
        check_probes(&topo, filleted, &filled, true, &label);
        // The other half stays sharp: its corner stays air.
        for (at, _) in seam_probes(OUTER, r, &[-side], 0.02 * r) {
            assert_eq!(
                classify(&topo, filleted, at),
                PointClass::Outside,
                "{label}: {at:?}"
            );
        }
    }
}

#[test]
fn bore_seam_fillets_run_out_at_the_tangent_points() {
    let (topo, solid) = load();
    let sharp = verify(&topo, solid, "sharp");
    // The wall is 3 thick: a ball of radius up to 1.5 fits in it, so the
    // outer wall never limits the balls the oracle counts.
    for r in [0.5, 1.0] {
        let label = format!("bore R{r}");
        let mut topo = topo.clone();
        let edges = seam(&topo, solid, BORE);
        assert_eq!(edges.len(), 4, "the bore seam's quarter ellipses");
        let filleted = fillet(&mut topo, solid, &edges, r);
        assert_band_census(&topo, solid, filleted, 2);
        let volume = verify(&topo, filleted, &label);
        let removed = sharp - volume;
        let bound = (1.0 - std::f64::consts::FRAC_PI_4) * r * r * 91.7;
        assert!(
            removed > 0.0 && removed < bound,
            "{label}: removed {removed}, square-corner bound {bound}"
        );
        let probes = seam_probes(BORE, r, &[-1.0, 1.0], 0.02 * r);
        check_probes(&topo, filleted, &probes, false, &label);
    }
}

#[test]
fn both_seams_fillet_one_after_the_other() {
    let (mut topo, solid) = load();
    let outer = seam(&topo, solid, OUTER);
    let filleted = fillet(&mut topo, solid, &outer, 2.0);
    let bore = seam(&topo, filleted, BORE);
    let both = fillet(&mut topo, filleted, &bore, 1.0);
    assert_band_census(&topo, solid, both, 4);
    verify(&topo, both, "outer R2 then bore R1");
    check_probes(
        &topo,
        both,
        &seam_probes(OUTER, 2.0, &[-1.0, 1.0], 0.04),
        true,
        "outer R2 then bore R1, outer seam",
    );
    check_probes(
        &topo,
        both,
        &seam_probes(BORE, 1.0, &[-1.0, 1.0], 0.02),
        false,
        "outer R2 then bore R1, bore seam",
    );
}

/// A radius too large for the part is refused and the part left as it was:
/// a bore fillet of 11 on a wall 3 thick would break out through the outer
/// wall, and an outer fillet of 40 would run its contact past the end of the
/// run, 50 from the branch's axis. Neither has a stripe end or vertex blend
/// to stop it; the band itself is read against the part.
#[test]
fn radii_too_large_for_the_part_are_refused() {
    for (radius, r, reason) in [
        (BORE, 11.0, "band runs through a face of the part"),
        (OUTER, 40.0, "band leaves its support"),
    ] {
        let (mut topo, solid) = load();
        let label = format!("R{r} on the radius {radius} seam");
        let before = measure::solid_volume(&topo, solid, 0.01).unwrap();
        let edges = filter_filletable_edges(&topo, solid, &seam(&topo, solid, radius)).unwrap();
        assert_eq!(edges.len(), 4, "{label}: seam edges");
        let refusal = match fillet_cascade(&mut topo, solid, &edges, r) {
            Ok(built) => panic!("{label} built {:?}", built.solid),
            Err(error) => error.to_string(),
        };
        assert!(refusal.contains(reason), "{label}: {refusal}");
        verify(&topo, solid, &label);
        let after = measure::solid_volume(&topo, solid, 0.01).unwrap();
        assert!(
            (after - before).abs() <= 1e-9 * before,
            "{label}: the input changed"
        );
    }
}

/// A cavity in the wall stays in its own shell when both seam halves are
/// built one after the other: the second chain rebuilds the outer shell from
/// the first one's outer faces alone.
#[test]
fn a_cavity_in_the_wall_stays_in_its_own_shell() {
    use remus_operations::boolean::{BooleanOp, boolean};
    let (mut topo, tee) = load();
    let cavity = remus_operations::primitives::make_box(&mut topo, 1.0, 0.5, 0.5).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        cavity,
        &remus_math::mat::Mat4::translation(25.0, 13.0, 0.0),
    )
    .unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, tee, cavity).unwrap();
    assert_eq!(topo.solid(solid).unwrap().inner_shells().len(), 1);
    let cavity_faces: Vec<_> = {
        let inner = topo.solid(solid).unwrap().inner_shells()[0];
        topo.shell(inner).unwrap().faces().to_vec()
    };
    let edges = seam(&topo, solid, OUTER);
    assert_eq!(edges.len(), 4);

    let mut builder = remus_blend::fillet_builder::FilletBuilder::new(&mut topo, solid);
    builder.with_runout_bands();
    builder.add_edges(&edges, 2.0);
    let result = builder.build().unwrap();
    verify(&topo, result.solid, "R2 with a cavity");
    let data = topo.solid(result.solid).unwrap();
    let outer = topo.shell(data.outer_shell()).unwrap().faces().to_vec();
    assert!(
        cavity_faces.iter().all(|face| !outer.contains(face)),
        "a cavity face is in the outer shell"
    );
    assert_eq!(data.inner_shells().len(), 1);
    let inner = topo.shell(data.inner_shells()[0]).unwrap().faces().to_vec();
    assert_eq!(inner, cavity_faces);
}

/// `fillet_cascade` refused with `reason`, the input untouched.
fn assert_refused(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    r: f64,
    reason: &str,
    label: &str,
) {
    let before = measure::solid_volume(topo, solid, 0.01).unwrap();
    let edges = filter_filletable_edges(topo, solid, edges).unwrap();
    assert!(!edges.is_empty(), "{label}: no filletable edges");
    let refusal = match fillet_cascade(topo, solid, &edges, r) {
        Ok(built) => panic!("{label} built {:?}", built.solid),
        Err(error) => error.to_string(),
    };
    assert!(refusal.contains(reason), "{label}: {refusal}");
    verify(topo, solid, label);
    let after = measure::solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (after - before).abs() <= 1e-9 * before,
        "{label}: the input changed"
    );
}

/// The builder in `remus-blend` checks no band's clearance, so it builds
/// bands that run out at both ends only when asked to: by default it keeps
/// the refusal it gave before, so a radius too large for the part cannot be
/// built through it either.
#[test]
fn the_blend_builder_builds_runout_bands_only_when_asked() {
    for (radius, r) in [(OUTER, 2.0), (OUTER, 40.0), (BORE, 11.0)] {
        let (mut topo, solid) = load();
        let edges = seam(&topo, solid, radius);
        let mut builder = remus_blend::fillet_builder::FilletBuilder::new(&mut topo, solid);
        builder.add_edges(&edges, r);
        match builder.build() {
            Err(_) => {}
            Ok(result) => assert!(
                !result.failed.is_empty() || result.solid == solid,
                "R{r} on the radius {radius} seam built through the default builder"
            ),
        }
    }
    let (mut topo, solid) = load();
    let edges = seam(&topo, solid, OUTER);
    let mut builder = remus_blend::fillet_builder::FilletBuilder::new(&mut topo, solid);
    builder.with_runout_bands();
    builder.add_edges(&edges, 2.0);
    let result = builder.build().unwrap();
    verify(&topo, result.solid, "R2 with run-out bands");
}

/// A slot 0.12 wide cut through the wall just above the bore's seam: a bore
/// fillet of 4 would run its band through the slot's faces. Only a narrow
/// strip of the band crosses it, between any grid of samples.
#[test]
fn a_band_through_a_narrow_slot_is_refused() {
    use remus_operations::boolean::{BooleanOp, boolean};
    let (mut topo, tee) = load();
    let slot = remus_operations::primitives::make_box(&mut topo, 38.0, 0.12, 0.30).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        slot,
        &remus_math::mat::Mat4::translation(13.05, 0.15, 13.02),
    )
    .unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, tee, slot).unwrap();
    let edges = seam(&topo, solid, BORE);
    assert_refused(
        &mut topo,
        solid,
        &edges,
        4.0,
        "band runs through a face of the part",
        "bore R4 under a slot",
    );
}

/// The branch cut off at `z = 18.99`: an outer fillet of 4 runs its contact
/// on the branch up to `z ≈ 19.0`, past the new cap, on the half whose band
/// crosses the branch's own seam.
#[test]
fn a_contact_past_a_cap_is_refused() {
    use remus_operations::boolean::{BooleanOp, boolean};
    let (mut topo, tee) = load();
    let cap = remus_operations::primitives::make_box(&mut topo, 100.0, 100.0, 50.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        cap,
        &remus_math::mat::Mat4::translation(-50.0, -50.0, 18.99),
    )
    .unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, tee, cap).unwrap();
    let positive: Vec<EdgeId> = seam(&topo, solid, OUTER)
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let start = topo.vertex(data.start()).unwrap().point();
            let end = topo.vertex(data.end()).unwrap().point();
            start.x() + end.x() > 0.0
        })
        .collect();
    assert_eq!(positive.len(), 2, "the +x half of the outer seam");
    assert_refused(
        &mut topo,
        solid,
        &positive,
        4.0,
        "band leaves its support",
        "outer R4 under a cap at 18.99",
    );
    // A radius whose contact stays below the cap builds.
    let filleted = fillet(&mut topo, solid, &positive, 2.0);
    verify(&topo, filleted, "outer R2 under a cap at 18.99");
}

/// A bore fillet of 10.25 breaks out through the outer seam's ridge by about
/// 0.002, less than a thousandth of its radius.
#[test]
fn a_band_just_through_the_outer_ridge_is_refused() {
    let (mut topo, solid) = load();
    let edges = seam(&topo, solid, BORE);
    assert_refused(
        &mut topo,
        solid,
        &edges,
        10.25,
        "band runs through a face of the part",
        "bore R10.25",
    );
}

/// Both seams in one call: each band is read against the faces of the part
/// it does not roll on, the other seam's bands' supports included.
#[test]
fn both_seams_fillet_in_one_call() {
    let (mut topo, solid) = load();
    let mut edges = seam(&topo, solid, OUTER);
    edges.extend(seam(&topo, solid, BORE));
    assert_eq!(edges.len(), 8);
    let both = fillet(&mut topo, solid, &edges, 0.5);
    assert_band_census(&topo, solid, both, 4);
    verify(&topo, both, "both seams at R0.5");
    check_probes(
        &topo,
        both,
        &seam_probes(OUTER, 0.5, &[-1.0, 1.0], 0.01),
        true,
        "both seams at R0.5, outer seam",
    );
    check_probes(
        &topo,
        both,
        &seam_probes(BORE, 0.5, &[-1.0, 1.0], 0.01),
        false,
        "both seams at R0.5, bore seam",
    );
}

/// The tee placed `2^28` out along x: the outer seam still fillets at R2.
/// Every box there carries a rounding allowance of about `4.6e-4` across, so
/// the ball left unproven about each run-out vertex grows with its distance
/// from the origin, or no contact piece reaching the vertex would ever fit.
#[test]
fn a_tee_placed_far_out_still_fillets() {
    let (mut topo, solid) = load();
    remus_operations::transform::transform_solid(
        &mut topo,
        solid,
        &remus_math::mat::Mat4::translation(268_435_456.0, 0.0, 0.0),
    )
    .unwrap();
    let edges = seam(&topo, solid, OUTER);
    assert_eq!(edges.len(), 4);
    let filleted = fillet(&mut topo, solid, &edges, 2.0);
    let report = remus_operations::validate::validate_solid(&topo, filleted).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    assert_band_census(&topo, solid, filleted, 2);
}

/// An equal tee built from primitives, as the blend qualifier builds its
/// `pipe-tee` parts: a run of `radius` along x over `±half_length`, a branch
/// of the same radius along z up to `branch_height`, both bored `wall` thick.
/// The branch wall's seam ruling lies in `y = 0`, the tee's plane of symmetry.
fn native_tee(radius: f64, wall: f64, half_length: f64, branch_height: f64) -> (Topology, SolidId) {
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::primitives::make_cylinder;
    use remus_operations::transform::transform_solid;
    let run_cylinder = |topo: &mut Topology, r: f64, x0: f64, length: f64| {
        let solid = make_cylinder(topo, r, length).unwrap();
        transform_solid(topo, solid, &Mat4::rotation_y(std::f64::consts::FRAC_PI_2)).unwrap();
        transform_solid(topo, solid, &Mat4::translation(x0, 0.0, 0.0)).unwrap();
        solid
    };
    let mut topo = Topology::new();
    let run = run_cylinder(&mut topo, radius, -half_length, 2.0 * half_length);
    let branch = make_cylinder(&mut topo, radius, branch_height).unwrap();
    let mut solid = remus_operations::compound_ops::fuse_solids(&mut topo, &[run, branch]).unwrap();
    let bore = radius - wall;
    let run_bore = run_cylinder(
        &mut topo,
        bore,
        -half_length - radius,
        2.0f64.mul_add(half_length, 2.0 * radius),
    );
    solid = boolean(&mut topo, BooleanOp::Cut, solid, run_bore).unwrap();
    let branch_bore = make_cylinder(&mut topo, bore, branch_height + radius).unwrap();
    solid = boolean(&mut topo, BooleanOp::Cut, solid, branch_bore).unwrap();
    (topo, solid)
}

/// The middle section of a symmetric tee's walk lies on the branch wall's
/// seam ruling, so it is the seam crossing itself. A second, bisected copy
/// of it once went in beside it: a zero-length span in both contacts and a
/// zero-width strip of the band, which put one vertex twice on the band's
/// boundary and left a folded triangle in its mesh (the blend qualifier's
/// native `pipe-tee` seeds 18, 39 and 201 read `result_mesh_open`). Each
/// walked contact must advance at every station, and the mesh at the
/// qualifier's deflection (a ten-thousandth of the part's diagonal) must be
/// closed and manifold with no collapsed triangle.
#[test]
fn a_seam_crossing_on_a_walked_section_adds_no_zero_length_span() {
    let (topo, solid) = native_tee(11.5, 3.5, 29.0, 33.0);
    for (label, seam_radius, r) in [("outer", 11.5, 3.4375), ("bore", 8.0, 1.25)] {
        let label = format!("{label} R{r}");
        let mut topo = topo.clone();
        let edges = seam(&topo, solid, seam_radius);
        assert_eq!(edges.len(), 4, "{label}: the seam's quarter ellipses");
        let filleted = fillet(&mut topo, solid, &edges, r);
        let mut walked = 0;
        for edge in solid_edges(&topo, filleted).unwrap() {
            let data = topo.edge(edge).unwrap();
            let EdgeCurve::NurbsCurve(curve) = data.curve() else {
                continue;
            };
            if curve.degree() != 1 {
                continue;
            }
            walked += 1;
            let (start, end) = data.trim().unwrap_or((0.0, 1.0));
            let knots = curve.knots();
            for (i, pair) in curve.control_points().windows(2).enumerate() {
                // The span between poles `i` and `i + 1` runs over
                // `[knots[i + 1], knots[i + 2]]`; only spans the trim uses
                // are part of the edge.
                if knots[i + 2] <= start || knots[i + 1] >= end {
                    continue;
                }
                let gap = (pair[1] - pair[0]).length();
                assert!(
                    gap > 1e-9,
                    "{label}: edge {edge:?} stalls between poles {i} and {} at {:?}",
                    i + 1,
                    pair[0]
                );
            }
        }
        assert!(walked >= 4, "{label}: {walked} walked contacts");
        let bbox = measure::solid_bounding_box(&topo, solid).unwrap();
        let deflection = (bbox.max - bbox.min).length() * 1e-4;
        let mesh =
            remus_operations::tessellate::tessellate_solid(&topo, filleted, deflection).unwrap();
        let census = remus_operations::tessellate::edge_census(&mesh);
        assert_eq!(census.boundary_edges, 0, "{label}: mesh boundary edges");
        assert_eq!(
            census.non_manifold_edges, 0,
            "{label}: mesh non-manifold edges"
        );
        for triangle in mesh.indices.chunks_exact(3) {
            assert!(
                triangle[0] != triangle[1]
                    && triangle[1] != triangle[2]
                    && triangle[0] != triangle[2],
                "{label}: collapsed triangle {triangle:?}"
            );
        }
        verify(&topo, filleted, &label);
    }
}
