//! A supporting plane along a pointed cone's generator, before sectioning.
//! On this contact the splitter can select spurious faces. No evidence
//! from that selection (or its failure) enters the proof.
use remus_algo::classifier::AnalyticClassifier;
use remus_math::curves::Circle3D;
use remus_math::surfaces::ConicalSurface;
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
    for (poly, cone, cp, cc) in [(a, b, ca, cb), (b, a, cb, ca)] {
        if !matches!(cc, Some(ConvexAnalytic { .. }) | None) {
            continue;
        }
        let Some(near) = near_box_axes(topo, cone, tol.linear) else {
            continue;
        };
        let classified = matches!(cp, Some(Box { .. } | ConvexPolyhedron { .. }));
        if !classified && (!near.contains(&true) || !all_planar(topo, poly)) {
            continue;
        }
        // A convex classifier may decline either a stepped block or a
        // very shallow ridge. Withhold the box margin in both cases.
        // Such a shell needs an independent polygonal support bound.
        if cc.is_some_and(|c| qualified_convex_container(topo, cone, c))
            && (!classified || cp.is_some_and(|p| qualified_convex_container(topo, poly, p)))
            && generator_plane(topo, poly, cone, tol, near, classified) == Some(true)
        {
            return Support::Empty;
        }
        if near.contains(&true) {
            return Support::Unresolved;
        }
    }
    Support::Other
}

fn all_planar(topo: &Topology, solid: SolidId) -> bool {
    solid_faces(topo, solid).is_ok_and(|faces| {
        faces.into_iter().all(|id| {
            topo.face(id)
                .is_ok_and(|f| matches!(f.surface(), FaceSurface::Plane { .. }))
        })
    })
}

/// For withholding a shortcut only. These two faces alone cannot qualify
/// the trim, shell or any positive proof of separation.
fn wall_and_rim(topo: &Topology, solid: SolidId) -> Option<(&ConicalSurface, &Circle3D)> {
    let shell = topo.shell(topo.solid(solid).ok()?.outer_shell()).ok()?;
    let &[a, b] = shell.faces() else {
        return None;
    };
    let (mut cone, mut cap) = (None, None);
    for id in [a, b] {
        let face = topo.face(id).ok()?;
        match face.surface() {
            FaceSurface::Cone(wall) => cone = Some(wall),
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
    Some((cone?, rim))
}

/// If the apex and a disk extreme both fit in the box contact band,
/// their projections differ by at most twice its width. Read the actual
/// rim, including the rounding of its placement.
fn near_box_axes(topo: &Topology, solid: SolidId, linear: f64) -> Option<[bool; 3]> {
    let (wall, rim) = wall_and_rim(topo, solid)?;
    let apex = wall.apex();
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
    let (wall, rim) = wall_and_rim(topo, cone)?;
    let apex = wall.apex();
    if !all_planar(topo, poly) {
        return None;
    }
    let offset = rim.center() - apex;
    let slant = offset.length().hypot(rim.radius());
    let origin = Point3::new(0., 0., 0.);
    let crosses = |n: Vec3, i: usize, d: f64| {
        let tip = n.dot(apex - origin) - d;
        let rise = rim_rise(n, offset, rim);
        let disk = tip + rise;
        let budget = coordinate_rounding(
            slant,
            rim.center().0[i],
            d,
            tip,
            rise,
            generator_slope(n, wall),
        );
        tip.abs() <= tol.linear
            && disk.abs() <= tol.linear
            && (tip < -budget.tip || disk < -budget.disk)
    };
    for id in solid_faces(topo, poly).ok()? {
        let FaceSurface::Plane { normal: n, d } = topo.face(id).ok()?.surface() else {
            return None;
        };
        if coordinate_axis(*n).is_some_and(|i| crosses(*n, i, *d)) {
            return Some(true);
        }
    }
    // A ridge need have no face perpendicular to the tested axis.
    // Check the extreme stored coordinate too, only as a veto.
    for (i, near) in near_box_axes(topo, cone, tol.linear)?
        .into_iter()
        .enumerate()
    {
        if near {
            let mut n = Vec3::new(0., 0., 0.);
            n.0[i] = offset.0[i].signum();
            let mut high = f64::NEG_INFINITY;
            for v in solid_vertices(topo, poly).ok()? {
                high = high.max(n.dot(topo.vertex(v).ok()?.point() - origin));
            }
            if crosses(n, i, high) {
                return Some(true);
            }
        }
    }
    Some(false)
}

fn rim_rise(n: Vec3, offset: Vec3, rim: &Circle3D) -> f64 {
    n.dot(offset) - rim.radius() * n.dot(rim.u_axis()).hypot(n.dot(rim.v_axis()))
}

fn generator_slope(n: Vec3, wall: &ConicalSurface) -> f64 {
    let (sin, cos) = wall.half_angle().sin_cos();
    sin * n.dot(wall.axis()) - cos * n.cross(wall.axis()).length()
}

struct CoordinateRounding {
    tip: f64,
    disk: f64,
    composed: bool,
}

/// The disk support uses a stored centre. Its last placement can round
/// the tested coordinate by half a spacing (use the larger spacing at
/// a binade boundary). Tangential coordinates contribute nothing.
///
/// For a composed placement the centre translation is rounded *before*
/// adding the rotated height to get the apex. The face coordinate d is
/// rounded independently. A common support can therefore put the apex
/// at d.next_down(): their rounding cells meet half a step below d.
/// Admit only this adjacent pair and only for a parallel wall whose disk
/// independently corroborates the rounding direction. The disk must lie
/// above the stored tip within its half-step rounding cell (plus local
/// arithmetic), and within the centre and face half-steps of the plane.
/// Never add a face allowance to a tilt about an on-plane apex.
fn coordinate_rounding(
    slant: f64,
    centre: f64,
    d: f64,
    tip: f64,
    rise: f64,
    slope: f64,
) -> CoordinateRounding {
    let local = 8. * f64::EPSILON * slant;
    let c = centre.abs();
    let disk = local + 0.5 * (c.next_up() - c);
    let step = d - d.next_down();
    let composed = tip < -local
        && tip >= -step
        && slope.abs() <= 16. * f64::EPSILON
        && rise > 0.
        && rise <= local + 0.5 * step;
    let half = if composed { 0.5 * step } else { 0. };
    CoordinateRounding {
        tip: local + 2. * half,
        disk: disk + half,
        composed,
    }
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
    classified: bool,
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
    let sin = wall.half_angle().sin();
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
        let slope = generator_slope(*n, wall);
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
            let budget = coordinate_rounding(slant, rim.center().0[i], *d, tip, rise, slope);
            let max_slant = (offset.length() + rim.radius()) / sin;
            let envelope = super::ENVELOPE * tol.linear;
            let upper = if classified {
                separation::planar_upper(topo, poly, apex, *n, envelope)
            } else {
                None
            };
            let Some(upper) = upper.or_else(|| {
                if parallel && !endpoint && !budget.composed {
                    separation::cap_upper(topo, poly, apex, *n, envelope)
                } else {
                    None
                }
            }) else {
                continue;
            };
            if max_slant.is_finite()
                && max_slant > 0.
                && budget.disk.max(budget.tip) <= super::ENVELOPE * tol.linear
                && tip >= -budget.tip
                && upper <= budget.tip
                && upper <= rise + budget.disk
                && (endpoint || upper <= slope * max_slant + budget.tip)
                && solid_vertices(topo, cone).ok()?.iter().all(|&v| {
                    topo.vertex(v)
                        .is_ok_and(|p| n.dot(p.point() - apex) + budget.tip >= upper)
                })
            {
                if !endpoint && !budget.composed {
                    return Some(true);
                }
                // Also require the full carrier certificate at a lone
                // rim or apex contact, or if using the adjacent rounding
                // cells. This preserves its limit on far placements.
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
        let envelope = super::ENVELOPE * tol.linear;
        if !classified {
            // A step can prevent convex classification even when a face
            // supports the entire solid. Require the actual polygonal
            // boundary and its displaced junctions to clear the apex,
            // disk and ruled wall. Keep the local arithmetic limit here:
            // a large tangential translation buys no extra penetration.
            let local = 8. * f64::EPSILON * slant;
            let max_slant = (offset.length() + rim.radius()) / sin;
            let Some(upper) = separation::oblique_upper(topo, poly, apex, *n, envelope) else {
                continue;
            };
            if !(max_slant.is_finite()
                && max_slant > 0.
                && tip >= -local
                && upper <= local
                && upper <= rise + local
                && upper <= slope * max_slant + local)
            {
                continue;
            }
        }
        // The general certificate bounds both complete carriers and
        // charges the measured trim displacement even at nominal contact.
        if separation::interiors_meet_within_rounding(topo, poly, cone, envelope) {
            return Some(true);
        }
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
    fn planar_projection_keeps_the_normal_component_of_trim_error() {
        let mut t = Topology::new();
        let p = make_box(&mut t, 4., 3., 2.).unwrap();
        let n = Vec3::new(0., 0., 1.);
        let origin = Point3::new(0., 0., 2.);
        let top = solid_faces(&t, p).unwrap().into_iter().find(|&id| {
            matches!(t.face(id).unwrap().surface(), FaceSurface::Plane {normal, ..} if *normal == n)
        }).unwrap();
        // The corners have not moved. A displaced horizontal carrier
        // must still count against support, even below the trim tolerance.
        let shift = 1e-10;
        t.face_mut(top).unwrap().set_surface(FaceSurface::Plane {
            normal: n,
            d: 2. + shift,
        });
        assert!(separation::planar_upper(&t, p, origin, n, 1e-9).unwrap() >= shift);
        assert!(separation::planar_upper(&t, p, origin, n, 1e-11).is_none());
    }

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
