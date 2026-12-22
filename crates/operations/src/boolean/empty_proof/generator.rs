//! A supporting plane along a pointed cone's generator, before sectioning.
//! On this contact the splitter can select spurious faces. No evidence
//! from that selection (or its failure) enters the proof.
use remus_algo::classifier::AnalyticClassifier;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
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
    probe: bool,
) -> Support {
    use AnalyticClassifier::{Box, ConvexAnalytic, ConvexPolyhedron};
    let (poly, cone, cp, cc) = match (ca, cb) {
        (Some(p @ (Box { .. } | ConvexPolyhedron { .. })), Some(c @ ConvexAnalytic { .. })) => {
            (a, b, p, c)
        }
        (Some(c @ ConvexAnalytic { .. }), Some(p @ (Box { .. } | ConvexPolyhedron { .. }))) => {
            (b, a, p, c)
        }
        _ => return Support::Other,
    };
    // The pointed cone's classifier has a single cap. Require the actual
    // full turn, doubled generator, apex and cap on the carrier, and a
    // closed all-line planar operand. Neither classifier is itself a bound.
    let ConvexAnalytic {
        planes,
        cylinders,
        cones,
    } = cc
    else {
        return Support::Other;
    };
    if planes.len() != 1 || !cylinders.is_empty() || cones.len() != 1 {
        return Support::Other;
    }
    // Custom budgets and cancellation retain the pipeline's resource
    // checks, including on a shallow overlap inside the box margin.
    if !probe
        || !qualified_convex_container(topo, cone, cc)
        || !qualified_convex_container(topo, poly, cp)
    {
        return Support::Unresolved;
    }
    match generator_plane(topo, poly, cone, tol) {
        Some(Support::Other) => Support::Other,
        Some(Support::Empty)
            if separation::interiors_meet_within_rounding(
                topo,
                poly,
                cone,
                super::ENVELOPE * tol.linear,
            ) =>
        {
            Support::Empty
        }
        _ => Support::Unresolved,
    }
}

fn generator_plane(
    topo: &Topology,
    poly: SolidId,
    cone: SolidId,
    tol: Tolerance,
) -> Option<Support> {
    let mut wall = None;
    let mut rim = None;
    for solid in [cone, poly] {
        for id in solid_edges(topo, solid).ok()? {
            let e = topo.edge(id).ok()?;
            let (start, end) = e.strict_domain().ok()?;
            if !(0.0..=tol.linear).contains(&e.tolerance().unwrap_or(0.)) {
                return None;
            }
            for v in [e.start(), e.end()] {
                if !(0.0..=tol.linear).contains(&topo.vertex(v).ok()?.tolerance()) {
                    return None;
                }
            }
            if let EdgeCurve::Circle(c) = e.curve() {
                rim = Some((c, start, end, topo.vertex(e.start()).ok()?.point()));
            }
        }
        for id in solid_faces(topo, solid).ok()? {
            let face = topo.face(id).ok()?;
            validate_face_loops(topo, id).ok()?;
            validate_wire_closed(topo.wire(face.outer_wire()).ok()?, topo).ok()?;
            if let FaceSurface::Cone(c) = face.surface() {
                wall = Some(c);
            }
        }
    }

    let wall = wall?;
    let (rim, start, end, anchor) = rim?;
    let apex = wall.apex();
    let k = wall.axis();
    let (sin, cos) = wall.half_angle().sin_cos();
    let offset = rim.center() - apex;
    let slant = offset.length().hypot(rim.radius());
    // Narrow the general support certificate to the rounding of placing
    // these endpoints: two translated points and the local projections
    // across a slant. This is only a filter. The support certificate in
    // assess charges measured deviations and caps total rounding.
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
    for id in solid_faces(topo, poly).ok()? {
        let FaceSurface::Plane { normal: n, d } = topo.face(id).ok()?.surface() else {
            return None;
        };
        // A unit generator has minimum projection sin(a) n.k - cos(a)
        // |n x k|. Check the stored rim too, using its own two axes.
        let slope = sin * n.dot(k) - cos * n.cross(k).length();
        let rise = n.dot(offset) - rim.radius() * n.dot(rim.u_axis()).hypot(n.dot(rim.v_axis()));
        if slope.abs() > 16. * f64::EPSILON {
            continue;
        }
        if !((n.length_squared() - 1.).abs() <= 16. * f64::EPSILON
            && slope.is_finite()
            && rise.abs() <= round
            && n.dot(apex - origin) - d >= -round)
        {
            return None;
        }
        // The entire cone is the hull of the apex and disk. Every point
        // of the other operand lies in the hull of its line endpoints.
        // Try one candidate only, keeping this scan linear in the boundary.
        let limit = rise.min(0.).min(slope * slant) + round;
        return Some(
            if !vertices.is_empty()
                && vertices.iter().all(|&v| {
                    topo.vertex(v)
                        .is_ok_and(|p| n.dot(p.point() - apex) <= limit)
                })
            {
                Support::Empty
            } else {
                Support::Unresolved
            },
        );
    }
    Some(Support::Other)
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
            assess(
                t,
                [p, c],
                [cp.as_ref(), cc.as_ref()],
                Tolerance::new(),
                true,
            ) == Support::Empty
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
