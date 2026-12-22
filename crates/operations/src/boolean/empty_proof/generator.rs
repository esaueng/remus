//! A supporting plane along a pointed cone's generator, before sectioning.
//! On this contact the splitter can select spurious faces. No evidence
//! from that selection (or its failure) enters the proof.
use remus_algo::classifier::AnalyticClassifier;
use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::validation::{validate_face_loops, validate_wire_closed};
use remus_topology::{SolidId, Topology};

use super::super::{qualified_convex_container, separation};

#[derive(PartialEq, Eq)]
pub(in crate::boolean) enum Support {
    Other,
    Unresolved,
    Empty,
}

pub(in crate::boolean) fn assess(
    topo: &Topology,
    [a, b]: [SolidId; 2],
    [ca, cb]: [Option<&AnalyticClassifier>; 2],
    tol: Tolerance,
) -> Support {
    use AnalyticClassifier::{Box, ConvexAnalytic, ConvexPolyhedron};
    let (poly, cone, cp, cc) = match (ca, cb) {
        (
            Some(p @ (Box { .. } | ConvexPolyhedron { .. })),
            c @ (Some(ConvexAnalytic { .. }) | None),
        ) => (a, b, p, c),
        (
            c @ (Some(ConvexAnalytic { .. }) | None),
            Some(p @ (Box { .. } | ConvexPolyhedron { .. })),
        ) => (b, a, p, c),
        _ => return Support::Other,
    };
    // Withhold the box contact margin independently of qualification.
    // The classifier can decline a cone placed far along a coordinate
    // axis. That must not turn a possible thin wedge into an empty result.
    let Some(near) = near_box_axes(topo, cone, tol.linear) else {
        return Support::Other;
    };
    // Only a qualified cone can prove emptiness. Require the actual full
    // turn, doubled generator, apex and cap on the carrier, and a closed
    // all-line planar operand. Neither classifier is itself a bound.
    if cc.is_some_and(|c| qualified_convex_container(topo, cone, c))
        && qualified_convex_container(topo, poly, cp)
        && generator_plane(topo, poly, cone, tol, near) == Some(true)
    {
        Support::Empty
    } else if near.contains(&true) {
        Support::Unresolved
    } else {
        Support::Other
    }
}

/// For withholding a shortcut only. These two faces alone cannot qualify
/// the trim, shell or any positive proof of separation.
fn apex_and_rim(topo: &Topology, solid: SolidId) -> Option<(Point3, &Circle3D)> {
    let shell = topo.shell(topo.solid(solid).ok()?.outer_shell()).ok()?;
    let &[a, b] = shell.faces() else {
        return None;
    };
    let (mut apex, mut cap) = (None, None);
    for id in [a, b] {
        let face = topo.face(id).ok()?;
        match face.surface() {
            FaceSurface::Cone(wall) => apex = Some(wall.apex()),
            FaceSurface::Plane { .. } => cap = Some(face.outer_wire()),
            FaceSurface::Cylinder(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }
    let [edge] = topo.wire(cap?).ok()?.edges() else {
        return None;
    };
    let EdgeCurve::Circle(rim) = topo.edge(edge.edge()).ok()?.curve() else {
        return None;
    };
    Some((apex?, rim))
}

/// If the apex and a disk extreme both fit in the box contact band,
/// their projections differ by at most twice its width. Read the actual
/// rim, including the rounding of its placement.
fn near_box_axes(topo: &Topology, solid: SolidId, linear: f64) -> Option<[bool; 3]> {
    let (apex, rim) = apex_and_rim(topo, solid)?;
    let offset = rim.center() - apex;
    let world = (apex - Point3::new(0., 0., 0.)).length();
    let margin = 2. * linear + 32. * f64::EPSILON * (world + offset.length() + rim.radius());
    Some(std::array::from_fn(|i| {
        let radial = rim.u_axis().0[i].hypot(rim.v_axis().0[i]);
        let rise = offset.0[i].abs() - rim.radius() * radial;
        !rise.is_finite() || rise.abs() <= margin
    }))
}

/// Even after an empty face selection, a sideways translation must not
/// let the general certificate's world-coordinate rounding hide a locally
/// resolved penetration. Only veto a reading near a coordinate face where
/// both ends of the generator are in the contact band.
pub(super) fn crosses_coordinate_face(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    tol: Tolerance,
) -> bool {
    [(a, b), (b, a)]
        .into_iter()
        .any(|(cone, poly)| coordinate_intrusion(topo, cone, poly, tol) == Some(true))
}

fn coordinate_intrusion(
    topo: &Topology,
    cone: SolidId,
    poly: SolidId,
    tol: Tolerance,
) -> Option<bool> {
    use remus_algo::classifier::try_build_analytic_classifier_with_tolerance;
    let (apex, rim) = apex_and_rim(topo, cone)?;
    if !matches!(
        try_build_analytic_classifier_with_tolerance(topo, poly, tol)?,
        AnalyticClassifier::Box { .. } | AnalyticClassifier::ConvexPolyhedron { .. }
    ) {
        return None;
    }
    let offset = rim.center() - apex;
    let slant = offset.length().hypot(rim.radius());
    for id in solid_faces(topo, poly).ok()? {
        let FaceSurface::Plane { normal: n, d } = topo.face(id).ok()?.surface() else {
            return None;
        };
        if let Some(i) = coordinate_axis(*n) {
            let (local, placed) = coordinate_rounding(slant, rim, i);
            let tip = n.dot(apex - Point3::new(0., 0., 0.)) - d;
            let disk = tip + rim_rise(*n, offset, rim);
            if tip.abs() <= tol.linear
                && disk.abs() <= tol.linear
                && (tip < -local || disk < -placed)
            {
                return Some(true);
            }
        }
    }
    Some(false)
}

fn rim_rise(n: Vec3, offset: Vec3, rim: &Circle3D) -> f64 {
    n.dot(offset) - rim.radius() * n.dot(rim.u_axis()).hypot(n.dot(rim.v_axis()))
}

/// The apex and the plane are compared directly. The disk extremum also
/// uses a centre stored one radial reach away from the contact. Its last
/// placement can round that coordinate by half a spacing (take the larger
/// spacing at a binade boundary). Charge this only on the disk side, and
/// only along the separating axis. Tangential coordinates do not contribute.
fn coordinate_rounding(slant: f64, rim: &Circle3D, axis: usize) -> (f64, f64) {
    let local = 8. * f64::EPSILON * slant;
    let c = rim.center().0[axis].abs();
    (local, local + 0.5 * (c.next_up() - c))
}

/// Validate domains and report whether an edge has a loose stated tolerance.
fn check_edges(topo: &Topology, solid: SolidId, tol: Tolerance) -> Option<bool> {
    let mut loose = false;
    for id in solid_edges(topo, solid).ok()? {
        let e = topo.edge(id).ok()?;
        e.strict_domain().ok()?;
        // Stated edge uncertainty does not move an endpoint. As in
        // the material certificate, charge actual displacement, never
        // add the stated value to the contact band. Decline edges at
        // visualization-grade tolerance or worse.
        if !(0.0..Tolerance::loose().linear).contains(&e.tolerance().unwrap_or(0.)) {
            return None;
        }
        loose |= e.tolerance().unwrap_or(0.) > tol.linear;
        for v in [e.start(), e.end()] {
            if !(0.0..=tol.linear).contains(&topo.vertex(v).ok()?.tolerance()) {
                return None;
            }
        }
    }
    Some(loose)
}

// No coupled solve, marching, or vertex-pair search: the work budgets
// do not count these support evaluations. The enclosing transaction
// polls cancellation before and after, as for other analytic shortcuts.
fn generator_plane(
    topo: &Topology,
    poly: SolidId,
    cone: SolidId,
    tol: Tolerance,
    near: [bool; 3],
) -> Option<bool> {
    let mut loose = false;
    let mut wall = None;
    let mut rim = None;
    for solid in [cone, poly] {
        loose |= check_edges(topo, solid, tol)?;
        for id in solid_faces(topo, solid).ok()? {
            let face = topo.face(id).ok()?;
            validate_face_loops(topo, id).ok()?;
            validate_wire_closed(topo.wire(face.outer_wire()).ok()?, topo).ok()?;
            if let FaceSurface::Cone(c) = face.surface() {
                wall = Some(c);
            }
        }
    }
    for id in solid_edges(topo, cone).ok()? {
        let edge = topo.edge(id).ok()?;
        if let EdgeCurve::Circle(c) = edge.curve() {
            let (start, end) = edge.strict_domain().ok()?;
            rim = Some((c, start, end, topo.vertex(edge.start()).ok()?.point()));
        }
    }
    let wall = wall?;
    let (rim, start, end, anchor) = rim?;
    let apex = wall.apex();
    let k = wall.axis();
    let (sin, cos) = wall.half_angle().sin_cos();
    let offset = rim.center() - apex;
    let slant = offset.length().hypot(rim.radius());
    let origin = Point3::new(0., 0., 0.);
    let world = (apex - origin).length();
    let round = f64::EPSILON * (8. * slant + 2. * world);
    if !(round.is_finite()
        && round <= super::ENVELOPE * tol.linear
        && (rim.evaluate(start) - anchor).length() <= round
        && (rim.evaluate(end) - anchor).length() <= round)
    {
        return None;
    }

    let vertices = solid_vertices(topo, poly).ok()?;
    let mut trials = 0;
    for id in solid_faces(topo, poly).ok()? {
        let FaceSurface::Plane { normal: n, d } = topo.face(id).ok()?.surface() else {
            return None;
        };
        // A unit generator has minimum projection sin(a) n.k - cos(a)
        // |n x k|. Check the stored rim too, using its own two axes.
        let slope = sin * n.dot(k) - cos * n.cross(k).length();
        let rise = rim_rise(*n, offset, rim);
        let tip = n.dot(apex - origin) - d;
        let axis = coordinate_axis(*n);
        // A generator parallel to one box face says nothing about a
        // different axis. Test that face for support at either endpoint
        // before withholding the box margin, with the same qualifications.
        let endpoint = near.contains(&true)
            && axis.is_some_and(|i| !near[i])
            && (tip + rise.min(0.)).abs() <= round;
        let parallel = slope.abs() <= 16. * f64::EPSILON && rise.abs() <= round;
        if !((n.length_squared() - 1.).abs() <= 16. * f64::EPSILON
            && (parallel || endpoint)
            && tip >= -round)
        {
            continue;
        }
        // Several planes can be parallel to generators. Only one needs
        // to support the operands. Bound the number of whole hull scans.
        trials += 1;
        if trials > 32 || vertices.is_empty() {
            return None;
        }
        let mut high = f64::NEG_INFINITY;
        for &v in &vertices {
            let h = n.dot(topo.vertex(v).ok()?.point() - apex);
            if !h.is_finite() {
                return None;
            }
            high = high.max(h);
        }
        if high > rise.min(0.).min(slope * slant) + round {
            continue;
        }
        // On a coordinate axis, translation perpendicular to the normal
        // contributes nothing to the projection error. Use only that
        // coordinate, including the displacement of planar junctions.
        // The wall is ruled from the apex to the cap. Bound its slant
        // by the entire rim's maximum axial distance divided by sin(a).
        if let Some(i) = axis {
            let (local, placed) = coordinate_rounding(slant, rim, i);
            let max_slant = (offset.length() + rim.radius()) / sin;
            let upper = high + separation::planar_deviation(topo, poly)?;
            if max_slant.is_finite()
                && max_slant > 0.
                && placed <= super::ENVELOPE * tol.linear
                && tip >= -local
                && upper <= local
                && upper <= rise + placed
                && (endpoint || upper <= slope * max_slant + local)
                && solid_vertices(topo, cone).ok()?.iter().all(|&v| {
                    topo.vertex(v)
                        .is_ok_and(|p| n.dot(p.point() - apex) + local >= upper)
                })
            {
                if !endpoint {
                    return Some(true);
                }
                // At a lone rim or apex contact the wall slope need
                // not vanish. Require the full carrier certificate too.
                if separation::interiors_meet_within_rounding(
                    topo,
                    poly,
                    cone,
                    super::ENVELOPE * tol.linear,
                ) {
                    return Some(true);
                }
            }
            continue;
        }
        if loose {
            continue;
        }
        return Some(separation::interiors_meet_within_rounding(
            topo,
            poly,
            cone,
            super::ENVELOPE * tol.linear,
        ));
    }
    Some(false)
}

fn coordinate_axis(n: Vec3) -> Option<usize> {
    if n.0.iter().filter(|&&x| x == 0.).count() != 2 {
        return None;
    }
    n.0.iter()
        .position(|x| x.abs().to_bits() == 1.0_f64.to_bits())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::primitives::{make_box, make_cone};
    use crate::transform::transform_solid;
    use remus_algo::classifier::try_build_analytic_classifier;
    use remus_math::mat::Mat4;

    #[test]
    fn requires_a_complete_rim_and_resolved_placement() {
        // The 45 degree cone's bottom generator lies on the block's top.
        let mut t = Topology::new();
        let p = make_box(&mut t, 6., 6., 1.).unwrap();
        let c = make_cone(&mut t, 1., 0., 1.).unwrap();
        let place = Mat4::translation(3., 3., 1. + std::f64::consts::FRAC_1_SQRT_2)
            * Mat4::rotation_y(3. * std::f64::consts::FRAC_PI_4);
        transform_solid(&mut t, c, &place).unwrap();
        let certified = |t: &Topology| {
            let cp = try_build_analytic_classifier(t, p);
            let cc = try_build_analytic_classifier(t, c);
            assess(t, [p, c], [cp.as_ref(), cc.as_ref()], Tolerance::new()) == Support::Empty
        };
        assert!(certified(&t));
        let rim = solid_edges(&t, c)
            .unwrap()
            .into_iter()
            .find(|&e| t.edge(e).unwrap().is_closed())
            .unwrap();
        let trim = t.edge(rim).unwrap().trim();
        for bad in [None, Some((0., 1.)), Some((0., std::f64::consts::TAU))] {
            t.edge_mut(rim).unwrap().set_trim(bad);
            assert!(!certified(&t));
        }
        t.edge_mut(rim).unwrap().set_trim(trim);
        assert!(certified(&t));
        t.edge_mut(rim).unwrap().set_tolerance(Some(1e-4)).unwrap();
        assert!(!certified(&t));
        t.edge_mut(rim).unwrap().set_tolerance(None).unwrap();
        for s in [p, c] {
            transform_solid(&mut t, s, &Mat4::translation(0., 0., 1e9)).unwrap();
        }
        assert!(!certified(&t));
    }
}
