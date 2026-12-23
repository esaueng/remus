//! Qualification for an absolute-accuracy radial screw. No sampled
//! boundary or general-plane clearance fallback can authorize this path.

use super::{
    CHECK_RELATIVE_MARGIN, EdgeCurve, FaceId, FaceSurface, Loop, MAX_SWEEP_CONTROLS,
    OperationsError, Piece, Point3, Screw, TAU, Tolerance, Topology, Vec3, WireId,
    check_construction, clearance, invalid, read_loop, rise_deviation_bound, segments_for,
};

const FRAME_EPS: f64 = 64. * f64::EPSILON;

fn direction(v: Vec3) -> Result<Vec3, OperationsError> {
    // A direction has no model-space length. Scale before squaring, and
    // divide components directly so even a subnormal scale is usable.
    let scale = v.x().abs().max(v.y().abs()).max(v.z().abs());
    if scale == 0. || !v.0.iter().all(|x| x.is_finite()) {
        return Err(invalid("radial screw needs finite nonzero directions"));
    }
    Ok(Vec3::new(v.x() / scale, v.y() / scale, v.z() / scale).normalize()?)
}

// The shared reader can reconstruct legacy domains and join consecutive
// pieces at their traversal vertices. Here those must already agree.
fn read_boundary(topo: &Topology, id: WireId, outer: bool) -> Result<Loop, OperationsError> {
    let wire = topo.wire(id)?;
    let edges = wire.edges();
    if !wire.is_closed() || edges.is_empty() {
        return Err(invalid("radial screw needs closed boundaries"));
    }
    for (i, &oe) in edges.iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        let next = edges[(i + 1) % edges.len()];
        if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
            return Err(invalid("disconnected radial screw boundary"));
        }
        if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)) {
            return Err(invalid("radial screw needs line or circular edges"));
        }
        let (a, b) = edge
            .strict_domain()
            .map_err(|_| invalid("invalid radial screw trim"))?;
        if a.abs().max(b.abs()) > 4. * TAU || (a - b).abs() > TAU {
            return Err(invalid(
                "radial screw trim exceeds the qualified angle range",
            ));
        }
    }
    read_loop(topo, id, outer)
}

/// Compare the converted, snapped arc against its exact rational form.
/// A middle control is at the half angle with its radius divided by the
/// cosine weight. This check also covers ill-conditioned intersections
/// of endpoint tangents. The maximum move bounds all positive blends.
fn arc_error(piece: &Piece, normal: Vec3, scale: &mut f64) -> Result<f64, OperationsError> {
    let (EdgeCurve::Circle(c), Some((a, b))) = (&piece.cap, piece.trim) else {
        return Ok(0.);
    };
    let (u, v) = (c.u_axis(), c.v_axis());
    let center = (c.center() - Point3::new(0., 0., 0.)).length();
    if !center.is_finite()
        || !c.radius().is_finite()
        || c.radius() <= Tolerance::new().linear
        || ![
            u.length() - 1.,
            v.length() - 1.,
            u.dot(v),
            (u.cross(v) - c.normal()).length(),
            normal.cross(c.normal()).length(),
        ]
        .iter()
        .all(|x| x.abs() <= FRAME_EPS)
    {
        return Err(invalid("unqualified radial screw circle"));
    }
    *scale = scale.max(center + c.radius());
    let points = piece.nurbs.control_points();
    let count = u32::try_from(points.len() - 1).map_err(|_| invalid("too many arc controls"))?;
    let step = (b - a) / f64::from(count);
    let mut error = 0_f64;
    for ((&p, &w), i) in points.iter().zip(piece.nurbs.weights()).zip(0..=count) {
        let angle = step.mul_add(f64::from(i), a);
        let weight = if i % 2 == 0 { 1. } else { step.cos() };
        let (sin, cos) = angle.sin_cos();
        let expected = c.center() + (u * cos + v * sin) * (c.radius() / weight);
        let miss = (p - expected).length();
        if !miss.is_finite() || !(0.7..=1.).contains(&w) || (weight - w).abs() > FRAME_EPS {
            return Err(invalid("unqualified radial screw arc conversion"));
        }
        error = error.max(miss);
    }
    Ok(error)
}

/// For a cardinal axis and line edges the axial coordinates are stored
/// directly. TwoSum recovers the low part of top - bottom so even a
/// rounded tie with pitch is decided without relaxing the pitch test.
fn fits_height(top: f64, bottom: f64, pitch: f64) -> bool {
    let height = top - bottom;
    let high = height - top;
    let residual = (top - (height - high)) + (-bottom - high);
    height < pitch || (height.to_bits() == pitch.to_bits() && residual <= 0.)
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn plan(
    topo: &Topology,
    profile: FaceId,
    origin: Point3,
    axis_dir: Vec3,
    radial_dir: Vec3,
    pitch: f64,
    turns: f64,
    accuracy: f64,
) -> Result<(Vec<Loop>, Screw, Vec3), OperationsError> {
    let placement = (origin - Point3::new(0., 0., 0.)).length();
    let height = (pitch * turns).abs();
    if !placement.is_finite()
        || !height.is_normal()
        || !turns.is_finite()
        || turns <= 0.
        || !accuracy.is_finite()
        || accuracy <= 0.
    {
        return Err(invalid(
            "invalid radial screw placement, rise, turns or accuracy",
        ));
    }
    let axis = direction(axis_dir)?;
    let radial = direction(radial_dir)?;
    let normal = axis.cross(radial).normalize()?;
    let face = topo.face(profile)?;
    let FaceSurface::Plane { normal: n, d } = *face.surface() else {
        return Err(invalid("radial screw needs a planar profile"));
    };
    let plane_error = (crate::dot_normal_point(n, origin) - d).abs();
    if axis.dot(radial).abs() > FRAME_EPS
        || !plane_error.is_finite()
        || (n.length() - 1.).abs() > FRAME_EPS
        || n.cross(normal).length() > FRAME_EPS
        || plane_error > FRAME_EPS * placement.max(1.)
    {
        return Err(invalid(
            "profile plane must contain the perpendicular screw directions and origin",
        ));
    }

    let mut loops = vec![read_boundary(topo, face.outer_wire(), true)?];
    for &wire in face.inner_wires() {
        loops.push(read_boundary(topo, wire, false)?);
    }
    let pieces = || loops.iter().flat_map(|lp| &lp.pieces);
    let cardinal = axis_dir.0.iter().position(|&x| x != 0.).filter(|_| {
        axis_dir.0.iter().filter(|&&x| x != 0.).count() == 1
            && pieces().all(|p| matches!(p.cap, EdgeCurve::Line))
    });
    // An isolated point on the axis traces a shared axial rail. Prove
    // exact incidence for a single polygon in a coordinate plane. Then
    // every open edge has positive radius. Two axis vertices could trace
    // overlapping rails and need a separate construction.
    let axis_tip = cardinal.is_some()
        && loops.len() == 1
        && radial_dir.0.iter().filter(|&&x| x != 0.).count() == 1
        && loops[0]
            .points
            .iter()
            .all(|&(p, _)| (p - origin).dot(normal) == 0.)
        && loops[0]
            .points
            .iter()
            .filter(|&&(p, _)| (p - origin).dot(radial) == 0.)
            .count()
            == 1;
    let mut bottom = f64::INFINITY;
    let mut top = f64::NEG_INFINITY;
    let mut radius = f64::INFINITY;
    let mut reach = 0_f64;
    let mut scale = placement.max(1.);
    let mut conversion = 0_f64;
    for piece in pieces() {
        conversion = conversion.max(arc_error(piece, normal, &mut scale)?);
        for &p in piece.nurbs.control_points() {
            let delta = p - origin;
            let size = delta.length();
            if !size.is_finite() || delta.dot(normal).abs() > FRAME_EPS * (placement + size).max(1.)
            {
                return Err(invalid("profile leaves the radial screw plane"));
            }
            scale = scale.max(size);
            let r = delta.dot(radial);
            if !axis_tip || r != 0. {
                radius = radius.min(r);
            }
            reach = reach.max(r);
            let z = if let Some(index) = cardinal {
                // Take the coordinate itself, without origin subtraction
                // or multiplication by a rounded normalized direction.
                p.0[index]
            } else {
                delta.dot(axis)
            };
            bottom = bottom.min(z);
            top = top.max(z);
        }
    }

    let linear = Tolerance::new().linear;
    let margin = linear.max(CHECK_RELATIVE_MARGIN * pitch.abs().max(reach));
    let pad = conversion + 256. * f64::EPSILON * scale;
    if radius <= margin + pad || TAU * turns * (radius - pad) <= linear {
        return Err(invalid(
            "radial screw needs resolved positive radii and angular travel",
        ));
    }
    if !fits_height(top, bottom, pitch.abs())
        || (cardinal.is_none() && top - bottom + 2. * pad > pitch.abs())
    {
        return Err(invalid(
            "radial screw profile height exceeds the pitch or is unresolved",
        ));
    }

    // Each row is computed independently. Charge placement, frame
    // projection, arc conversion (angles <= 4 turns), weights and local
    // quadratic evaluation at world scale. The phase error of 2π turns
    // times a row fraction grows with the total angle and the radius.
    // Keep the arithmetic error below the kernel linear tolerance too.
    let arithmetic =
        conversion + f64::EPSILON * (1024. * scale + 256. * height + 32. * TAU * turns * reach);
    let remaining = (accuracy - arithmetic).next_down();
    if !arithmetic.is_finite() || arithmetic > linear || remaining <= 0. {
        // The input can be valid even when no subdivision can meet the
        // target. No refinement iterations have been attempted.
        return Err(remus_math::MathError::ConvergenceFailure { iterations: 0 }.into());
    }
    let segments = segments_for(pitch, turns, remaining)?;
    check_construction(
        pieces().map(|p| p.nurbs.control_points().len()),
        segments,
        MAX_SWEEP_CONTROLS,
    )?;
    let screw = Screw::new(origin, axis, pitch, turns, segments);
    #[allow(clippy::cast_precision_loss)]
    let step = turns / segments as f64;
    let drift = 2. * (rise_deviation_bound(TAU * step, pitch * step) + arithmetic);
    if axis_tip {
        // Away from the axis a repeated point requires a full turn.
        // Along the one axial rail the nonzero rise is monotone.
        if pitch.abs() - (top - bottom) <= margin + drift || height <= margin + drift {
            return Err(invalid("unresolved axial rail or coil separation"));
        }
        // The common builder determines orientation at the first vertex.
        // Start off the axis where the transverse velocity is nonzero.
        if (loops[0].points[0].0 - origin).dot(radial) == 0. {
            loops[0].points.rotate_left(1);
            loops[0].pieces.rotate_left(1);
        }
    } else {
        let chart = clearance::radial_chart(&loops[0], &screw, normal, radial, margin)
            .ok_or_else(|| invalid("unresolved radial screw clearance plane"))?;
        clearance::check(&loops[0], chart, pitch, turns, margin, drift)?;
    }
    Ok((loops, screw, normal))
}
