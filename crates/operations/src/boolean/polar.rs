//! A complete turn of two rational quadratic meridians, clipped by
//! one transverse plane of a convex polyhedron. An iso-parametric cut
//! needs no fitted intersection or projected trim at either pole.
use super::{BooleanOp, qualified_convex_container, validate_boolean_result_with_tolerance};
use crate::{OperationsError, dot_normal_point};
use remus_algo::classifier::AnalyticClassifier;
use remus_math::nurbs::{NurbsCurve, NurbsSurface, curve_split};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::FRAC_1_SQRT_2;

struct Turn {
    patches: Vec<FaceId>,
    low: Point3,
    high: Point3,
    axis: Vec3,
    center: Point3,
    radius: f64,
    roundoff: f64,
}

fn surface(t: &Topology, f: FaceId) -> Option<&NurbsSurface> {
    let FaceSurface::Nurbs(s) = t.face(f).ok()?.surface() else {
        return None;
    };
    Some(s)
}

// A closed shell can still have two adjacent sectors traversing
// their shared meridian in the same direction. Neither copying the
// turn nor rebuilding its caps may silently preserve or repair that.
fn check_orientation(t: &Topology, id: SolidId) -> Result<(), OperationsError> {
    let shell = t.solid(id)?.outer_shell();
    if !remus_check::validate::shell::check_shell_orientation(t, shell)?.is_empty() {
        return Err(OperationsError::InvalidInput {
            reason: "inconsistent polar shell orientation".into(),
        });
    }
    Ok(())
}

// Check every row against the construction of revolve::polar. Merely
// checking the poles or the silhouette would admit bowed interiors,
// trimmed sectors and repeated quadrants. The middle weights can vary.
fn turn(t: &Topology, id: SolidId, linear: f64) -> Option<Turn> {
    let solid = t.solid(id).ok()?;
    let shell = t.shell(solid.outer_shell()).ok()?;
    let patches = shell.faces();
    if !solid.inner_shells().is_empty() || patches.len() != 4 {
        return None;
    }
    let first = surface(t, patches[0])?;
    let &[low, _, join, _, high] = first.control_points()[0].as_slice() else {
        return None;
    };
    let axis = (high - low).normalize().ok()?;
    let center = low + axis * (join - low).dot(axis);
    let x = join - center;
    let y = axis.cross(x);
    let scale = (high - low).length().max(x.length());
    let roundoff = (256. * f64::EPSILON * scale).min(linear / 16.);
    if !(x.length() > linear
        && (center - low).dot(axis) > linear
        && (high - center).dot(axis) > linear
        && roundoff.is_finite())
    {
        return None;
    }
    let w = &first.weights()[0];
    if w[0].to_bits() != 1_f64.to_bits()
        || w[2].to_bits() != 1_f64.to_bits()
        || w[4].to_bits() != 1_f64.to_bits()
        || !(0.5..=2.).contains(&w[1])
        || !(0.5..=2.).contains(&w[3])
    {
        return None;
    }
    let dirs = [x, x + y, y, y - x, -x, -x - y, -y, x - y, x];
    for (i, &fid) in patches.iter().enumerate() {
        let f = t.face(fid).ok()?;
        let s = surface(t, fid)?;
        if f.is_reversed()
            || !crate::measure::helpers::polar_patch(t, f)
            || s.knots_u() != [0., 0., 0., 1., 1., 1.]
            || s.knots_v() != [0., 0., 0., 0.5, 0.5, 1., 1., 1.]
            || s.control_points()[2] != surface(t, patches[(i + 1) % 4])?.control_points()[0]
        {
            return None;
        }
        for k in 0..3 {
            let d = dirs[2 * i + k];
            let factor = if k == 1 { FRAC_1_SQRT_2 } else { 1. };
            for (j, p) in [low, low + d, center + d, high + d, high]
                .into_iter()
                .enumerate()
            {
                if !((s.control_points()[k][j] - p).length() <= roundoff
                    && s.weights()[k][j].to_bits() == (w[j] * factor).to_bits())
                {
                    return None;
                }
            }
        }
    }
    remus_topology::validation::validate_shell_closed(shell, t).ok()?;
    Some(Turn {
        patches: patches.to_vec(),
        low,
        high,
        axis,
        center,
        radius: x.length(),
        roundoff,
    })
}

struct Clip {
    plane: FaceId,
    // True if the high pole is inside the polyhedron.
    upper: bool,
    v: f64,
}

// All other half-spaces must contain the entire hull strictly. The
// section then lies inside this one face, clear of its edges.
fn clip(t: &Topology, body: &Turn, poly: SolidId, linear: f64) -> Option<Clip> {
    let mut clip = None;
    for &fid in t.shell(t.solid(poly).ok()?.outer_shell()).ok()?.faces() {
        let &FaceSurface::Plane { normal, d } = t.face(fid).ok()?.surface() else {
            return None;
        };
        let side = |p| dot_normal_point(normal, p) - d;
        let mut clear = true;
        for &patch in &body.patches {
            for &p in surface(t, patch)?.control_points().iter().flatten() {
                let allowance =
                    32. * f64::EPSILON * (p.0.into_iter().map(f64::abs).sum::<f64>() + d.abs());
                if !allowance.is_finite() || allowance >= linear / 8. {
                    return None;
                }
                clear &= side(p) < -linear - allowance;
            }
        }
        if clear {
            continue;
        }
        let (a, b) = (side(body.low), side(body.high));
        if clip.is_some()
            || !(a.abs() > 2. * linear
                && b.abs() > 2. * linear
                && a.signum() != b.signum()
                && normal.cross(body.axis).length() <= 256. * f64::EPSILON)
        {
            return None;
        }
        // Positive weights and the ordered axial controls make the
        // meridian strictly monotone. Bisect to parameter resolution.
        let s = surface(t, body.patches[0])?;
        let (mut lo, mut hi) = (0., 1.);
        for _ in 0..64 {
            let v = f64::midpoint(lo, hi);
            if (side(s.evaluate(0., v)) > 0.) == (a > 0.) {
                lo = v;
            } else {
                hi = v;
            }
        }
        clip = Some(Clip {
            plane: fid,
            upper: b < 0.,
            v: f64::midpoint(lo, hi),
        });
    }
    clip
}

// Knot insertion operates on the original rational rows, preserving
// their parameterization. Require every control of the section itself
// on the clipping plane, including any snap to a pre-existing knot.
fn split(t: &Topology, body: &Turn, cut: &Clip, upper: bool) -> Option<Vec<NurbsSurface>> {
    let &FaceSurface::Plane { normal, d } = t.face(cut.plane).ok()?.surface() else {
        return None;
    };
    let mut pieces = Vec::new();
    for &fid in &body.patches {
        let s = surface(t, fid)?;
        let mut points = Vec::new();
        let mut weights = Vec::new();
        let mut knots = Vec::new();
        for i in 0..3 {
            let row = NurbsCurve::new(
                2,
                s.knots_v().to_vec(),
                s.control_points()[i].clone(),
                s.weights()[i].clone(),
            )
            .ok()?;
            let (left, right) = curve_split(&row, cut.v).ok()?;
            let piece = if upper { right } else { left };
            let rim = if upper {
                piece.control_points().first()?
            } else {
                piece.control_points().last()?
            };
            if (dot_normal_point(normal, *rim) - d).abs() > body.roundoff {
                return None;
            }
            knots = piece.knots().to_vec();
            // The untouched pole is common to all rows. Retain it
            // verbatim: the homogeneous round trip (p*w)/w can move
            // just the middle row by an ulp, opening the collapsed side.
            let mut row = piece.control_points().to_vec();
            if upper {
                *row.last_mut()? = body.high;
            } else {
                row[0] = body.low;
            }
            points.push(row);
            weights.push(piece.weights().to_vec());
        }
        pieces.push(NurbsSurface::new(2, 2, s.knots_u().to_vec(), knots, points, weights).ok()?);
    }
    Some(pieces)
}

struct Cap {
    patches: Vec<NurbsSurface>,
    upper: bool,
    reverse: bool,
    // Either a disk or an opening in a copied face.
    opening: Option<(SolidId, FaceId)>,
    disk: FaceSurface,
}

impl Cap {
    fn build(self, t: &mut Topology, tol: Tolerance) -> Result<SolidId, OperationsError> {
        let mut rim = Vec::new();
        let mut rails = Vec::new();
        let n = self.patches[0].control_points()[0].len() - 1;
        let (base, tip) = if self.upper { (0, n) } else { (n, 0) };
        let pole = t.add_vertex(Vertex::new(
            self.patches[0].control_points()[0][tip],
            tol.linear,
        ));
        for s in &self.patches {
            let v = t.add_vertex(Vertex::new(s.control_points()[0][base], tol.linear));
            rim.push(v);
            let (a, b) = if self.upper { (v, pole) } else { (pole, v) };
            let c = NurbsCurve::new(
                2,
                s.knots_v().to_vec(),
                s.control_points()[0].clone(),
                s.weights()[0].clone(),
            )?;
            let mut e = Edge::new(a, b, EdgeCurve::NurbsCurve(c));
            e.set_trim(Some(s.domain_v()));
            rails.push(t.add_edge(e));
        }
        let mut faces = Vec::new();
        // The upper sector traverses each arc with increasing u,
        // the lower one against it. The disk or hole must oppose
        // that use after applying the recess face reversal.
        let mut ring = Vec::new();
        for (i, s) in self.patches.into_iter().enumerate() {
            let j = (i + 1) % rim.len();
            let c = NurbsCurve::new(
                2,
                s.knots_u().to_vec(),
                s.control_points().iter().map(|r| r[base]).collect(),
                s.weights().iter().map(|r| r[base]).collect(),
            )?;
            let mut e = Edge::new(rim[i], rim[j], EdgeCurve::NurbsCurve(c));
            e.set_trim(Some(s.domain_u()));
            let arc = t.add_edge(e);
            let mut edges = vec![
                OrientedEdge::new(rails[j], true),
                OrientedEdge::new(rails[i], false),
            ];
            edges.insert(
                if self.upper { 0 } else { 1 },
                OrientedEdge::new(arc, self.upper),
            );
            let wire = t.add_wire(Wire::new(edges, true)?);
            let mut f = Face::new(wire, vec![], FaceSurface::Nurbs(s));
            f.set_reversed(self.reverse);
            faces.push(t.add_face(f));
            ring.push(OrientedEdge::new(arc, self.upper == self.reverse));
        }
        if self.upper != self.reverse {
            ring.reverse();
        }
        let wire = t.add_wire(Wire::new(ring, true)?);
        if let Some((poly, plane)) = self.opening {
            let copy = crate::copy::copy_solid_with_entity_map(t, poly)?;
            let face = copy.face_map[&plane.index()];
            t.set_face_boundary_wires(face, t.face(face)?.outer_wire(), vec![wire])?;
            let shell = t.solid(copy.solid)?.outer_shell();
            faces.extend_from_slice(t.shell(shell)?.faces());
            *t.shell_mut(shell)? = Shell::new(faces)?;
            Ok(copy.solid)
        } else {
            faces.push(t.add_face(Face::new(wire, vec![], self.disk)));
            let shell = t.add_shell(Shell::new(faces)?);
            Ok(t.add_solid(Solid::new(shell, vec![])))
        }
    }
}

// A full turn is independent of the starting longitude. Equal profiles
// therefore need no seam intersection. For two separate turns, require
// separation of the entire hulls to rounding, even at point contact.
fn pair(
    t: &mut Topology,
    op: BooleanOp,
    [a, b]: [SolidId; 2],
    linear: f64,
) -> Option<Result<SolidId, OperationsError>> {
    let left = turn(t, a, linear)?;
    let right = turn(t, b, linear)?;
    for id in [a, b] {
        if let Err(e) = check_orientation(t, id) {
            return Some(Err(e));
        }
    }
    let eps = left.roundoff.min(right.roundoff);
    if (left.low - right.low).length() <= eps
        && (left.high - right.high).length() <= eps
        && (left.center - right.center).length() <= eps
        && (left.radius - right.radius).abs() <= eps
        && (left.axis - right.axis).length() * left.radius <= eps
        && surface(t, left.patches[0])?.weights() == surface(t, right.patches[0])?.weights()
    {
        return Some(match op {
            BooleanOp::Cut => Err(OperationsError::EmptyResult {
                reason: "Cut of identical solids".into(),
            }),
            BooleanOp::Fuse | BooleanOp::Intersect => crate::copy::copy_solid(t, a),
        });
    }
    if crate::validate::polar_hull_overlap(t, &left.patches, &right.patches)? > eps {
        return None;
    }
    Some(match op {
        BooleanOp::Intersect => Ok(t.add_empty_solid()),
        BooleanOp::Cut => crate::copy::copy_solid(t, a),
        BooleanOp::Fuse => crate::copy::copy_solid(t, a).and_then(|x| {
            let y = crate::copy::copy_solid(t, b)?;
            crate::compound_ops::merge_disjoint_solids(t, &[x, y])
        }),
    })
}

pub(super) fn try_boolean(
    t: &mut Topology,
    op: BooleanOp,
    operands: [SolidId; 2],
    classifiers: [Option<&AnalyticClassifier>; 2],
    tol: Tolerance,
) -> Option<Result<SolidId, OperationsError>> {
    let i = match classifiers {
        [None, None] => return pair(t, op, operands, tol.linear),
        [None, Some(_)] => 0,
        [Some(_), None] => 1,
        _ => return None,
    };
    let poly = operands[1 - i];
    let c = classifiers[1 - i]?;
    if !matches!(
        c,
        AnalyticClassifier::Box { .. } | AnalyticClassifier::ConvexPolyhedron { .. }
    ) {
        return None;
    }
    let body = turn(t, operands[i], tol.linear)?;
    if let Err(e) = check_orientation(t, operands[i]) {
        return Some(Err(e));
    }
    if !qualified_convex_container(t, poly, c) {
        return None;
    }
    let cut = clip(t, &body, poly, tol.linear)?;
    // Intersection and a recess in the polyhedron use the inside
    // sector. Union and removal from the turn use the outside sector.
    let outside = op == BooleanOp::Fuse || (op == BooleanOp::Cut && i == 0);
    let upper = cut.upper ^ outside;
    let &FaceSurface::Plane { normal, d } = t.face(cut.plane).ok()?.surface() else {
        return None;
    };
    let reverse = op == BooleanOp::Cut && i == 1;
    let cap = Cap {
        patches: split(t, &body, &cut, upper)?,
        upper,
        reverse,
        opening: (reverse || op == BooleanOp::Fuse).then_some((poly, cut.plane)),
        disk: if outside {
            FaceSurface::Plane {
                normal: -normal,
                d: -d,
            }
        } else {
            FaceSurface::Plane { normal, d }
        },
    };
    Some(cap.build(t, tol).and_then(|solid| {
        validate_boolean_result_with_tolerance(t, solid, tol)?;
        Ok(solid)
    }))
}
