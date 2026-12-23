//! Read a complete boundary, never infer a rectangle from four vertices.

use super::{
    EdgeCurve, FaceId, FaceSurface, NurbsCurve, NurbsSurface, OperationsError, Point3, Tolerance,
    Topology, Vec3, unresolved, unsupported,
};
use remus_math::nurbs::curve_split;
use remus_topology::EdgeId;
use remus_topology::validation::{validate_face_loops, validate_wire_closed};

fn single(degree: usize, knots: &[f64]) -> bool {
    (1..=16).contains(&degree)
        && knots.len() == 2 * (degree + 1)
        && knots[..=degree].iter().all(|&k| k == 0.)
        && knots[degree + 1..]
            .iter()
            .all(|k| k.to_bits() == 1f64.to_bits())
}

fn bounded(w: f64) -> bool {
    (1e-6..=1e6).contains(&w)
}

pub(super) fn scale(points: impl Iterator<Item = Point3>) -> Result<f64, OperationsError> {
    let size = points
        .flat_map(|p| p.0)
        .try_fold(1_f64, |m, x| x.is_finite().then_some(m.max(x.abs())))
        .ok_or_else(unresolved)?;
    let error = 64. * f64::EPSILON * size;
    if !size.is_finite() || error > Tolerance::new().linear {
        return Err(unresolved());
    }
    Ok(error)
}

fn wire(topo: &Topology, id: FaceId) -> Result<Vec<EdgeId>, OperationsError> {
    let f = topo.face(id)?;
    let w = topo.wire(f.outer_wire())?;
    if !f.inner_wires().is_empty() || w.edges().len() < 3 {
        return Err(unsupported());
    }
    validate_face_loops(topo, id)?;
    validate_wire_closed(w, topo)?;
    let mut edges = Vec::new();
    for (oe, next) in w.edges().iter().zip(w.edges().iter().cycle().skip(1)) {
        let e = topo.edge(oe.edge())?;
        if edges.contains(&oe.edge())
            || oe.oriented_end(e) != next.oriented_start(topo.edge(next.edge())?)
        {
            return Err(unsupported());
        }
        if let EdgeCurve::NurbsCurve(c) = e.curve()
            && (!single(c.degree(), c.knots())
                || c.validate().is_err()
                || !c.weights().iter().copied().all(bounded))
        {
            return Err(unsupported());
        }
        let (a, b) = e.strict_domain().map_err(|_| unsupported())?;
        let start = topo.vertex(e.start())?.point();
        let end = topo.vertex(e.end())?.point();
        let error = scale([start, end].into_iter())?;
        let length = (start - end).length();
        if !length.is_finite() || length <= Tolerance::new().linear {
            return Err(unsupported());
        }
        for (t, p) in [(a, start), (b, end)] {
            let gap = (e.curve().evaluate_with_endpoints(t, start, end) - p).length();
            if !gap.is_finite() || gap > error {
                return Err(unsupported());
            }
        }
        edges.push(oe.edge());
    }
    Ok(edges)
}

fn section(s: &NurbsSurface, axis: usize, far: bool) -> Result<NurbsCurve, OperationsError> {
    let degrees = [s.degree_u(), s.degree_v()];
    let k = if far { degrees[1 - axis] } else { 0 };
    let (points, weights) = (0..=degrees[axis])
        .map(|t| {
            let (i, j) = if axis == 0 { (t, k) } else { (k, t) };
            (s.control_points()[i][j], s.weights()[i][j])
        })
        .unzip();
    let knots = if axis == 0 { s.knots_u() } else { s.knots_v() };
    Ok(NurbsCurve::new(
        degrees[axis],
        knots.to_vec(),
        points,
        weights,
    )?)
}

fn binomial(n: usize, k: usize) -> f64 {
    (1..=k).fold(1., |v, i| v * (n + 1 - i) as f64 / i as f64)
}

// Bound the difference by the largest ratio of Bernstein coefficients
// of X1 w2 - X2 w1 to w1 w2. A positive projective change of parameter
// multiplies weight i by lambda^i; it preserves the full oriented arc.
fn same(a: &NurbsCurve, b: &NurbsCurve, error: f64) -> bool {
    if a == b {
        return true;
    }
    let speed = |c: &NurbsCurve| {
        (c.control_points()[1] - c.control_points()[0]).length()
            * c.degree() as f64
            * c.weights()[1]
            / c.weights()[0]
    };
    let lambda = speed(a) / speed(b);
    let (m, n) = (a.degree(), b.degree());
    [1., lambda].into_iter().any(|factor| {
        (0.125..=8.).contains(&factor)
            && (0..=m + n).all(|k| {
                let mut numerator = Vec3::new(0., 0., 0.);
                let mut denominator = 0.;
                for i in k.saturating_sub(n)..=m.min(k) {
                    let j = k - i;
                    let w = binomial(m, i)
                        * binomial(n, j)
                        * a.weights()[i]
                        * b.weights()[j]
                        * (0..j).fold(1., |power, _| power * factor);
                    numerator += (a.control_points()[i] - b.control_points()[j]) * w;
                    denominator += w;
                }
                numerator.length() <= error * denominator
            })
    })
}

fn portion(c: &NurbsCurve, a: f64, b: f64) -> Result<NurbsCurve, OperationsError> {
    let (lo, hi) = (a.min(b), a.max(b));
    let mut part = c.clone();
    if hi < 1. {
        part = curve_split(&part, hi)?.0;
    }
    if lo > 0. {
        part = curve_split(&part, lo)?.1;
    }
    Ok(if b > a { part } else { part.reversed() })
}

fn matches_side(
    topo: &Topology,
    id: EdgeId,
    side: &NurbsCurve,
    error: f64,
) -> Result<bool, OperationsError> {
    let e = topo.edge(id)?;
    let (a, b) = e.strict_domain().map_err(|_| unsupported())?;
    let p = topo.vertex(e.start())?.point();
    let q = topo.vertex(e.end())?.point();
    let points = side.control_points();
    let ends = |x: Point3, y: Point3| {
        (x - points[0]).length() <= error && (y - points[side.degree()]).length() <= error
    };
    let reverse = ends(q, p);
    if !reverse && !ends(p, q) {
        return Ok(false);
    }
    let dir = (q - p).normalize()?;
    let monotone = || {
        points.windows(2).all(|pair| {
            let advance = dir.dot(pair[1] - pair[0]);
            if reverse {
                advance <= 0.
            } else {
                advance >= 0.
            }
        })
    };
    Ok(match e.curve() {
        EdgeCurve::Line => {
            monotone() && points.iter().all(|&v| (v - p).cross(dir).length() <= error)
        }
        EdgeCurve::NurbsCurve(c) => {
            if !matches!((a, b), (0. | 0.5, 1.) | (1. | 0.5, 0.) | (0. | 1., 0.5)) {
                return Ok(false);
            }
            let (start, end) = if reverse { (b, a) } else { (a, b) };
            same(side, &portion(c, start, end)?, error)
        }
        EdgeCurve::Circle(c) => {
            // On the minor semicircle the chord coordinate is one-to-one.
            // Check the plane, half-space and every coefficient of
            // |X-centre*w|² - radius²*w², including the mixed terms.
            let r = c.radius();
            let n = side.degree();
            let v = |i: usize| points[i] - c.center();
            let mid = c.evaluate(a.midpoint(b)) - c.center();
            (a - b).abs() < std::f64::consts::PI
                && monotone()
                && (0..=n).all(|i| v(i).dot(c.normal()).abs() <= error && v(i).dot(mid) > 0.)
                && (0..=2 * n).all(|k| {
                    let (mut num, mut den) = (0., 0.);
                    for i in k.saturating_sub(n)..=k.min(n) {
                        let j = k - i;
                        let w =
                            binomial(n, i) * binomial(n, j) * side.weights()[i] * side.weights()[j];
                        num += (v(i).dot(v(j)) - r * r) * w;
                        den += w;
                    }
                    num.abs() <= error * r * den
                })
        }
        EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
    })
}

pub(super) fn surface(
    topo: &Topology,
    id: FaceId,
    s: &NurbsSurface,
) -> Result<(Vec<EdgeId>, f64), OperationsError> {
    if !single(s.degree_u(), s.knots_u())
        || !single(s.degree_v(), s.knots_v())
        || s.validate().is_err()
        || !s.weights().iter().flatten().copied().all(bounded)
    {
        return Err(unsupported());
    }
    let error = scale(s.control_points().iter().flatten().copied())?;
    let edges = wire(topo, id)?;
    if !(3..=8).contains(&edges.len()) {
        return Err(unsupported());
    }
    let mut unused = edges.clone();
    for axis in 0..2 {
        for far in [false, true] {
            let side = section(s, axis, far)?;
            if edges.len() == 3
                && axis == 0
                && far
                && side
                    .control_points()
                    .iter()
                    .all(|p| *p == side.control_points()[0])
            {
                continue;
            }
            let mut paired = false;
            for i in 0..unused.len() {
                if matches_side(topo, unused[i], &side, error)? {
                    unused.swap_remove(i);
                    paired = true;
                    break;
                }
            }
            // A stripe may publish two adjacent trims of one section.
            if !paired {
                let (l, r) = curve_split(&side, 0.5)?;
                for half in [l, r] {
                    let mut found = None;
                    for (i, &edge) in unused.iter().enumerate() {
                        if matches_side(topo, edge, &half, error)? {
                            found = Some(i);
                            break;
                        }
                    }
                    unused.swap_remove(found.ok_or_else(unsupported)?);
                }
            }
        }
    }
    if !unused.is_empty() {
        return Err(unsupported());
    }
    Ok((edges, error))
}

pub(super) fn plane(topo: &Topology, id: FaceId, sides: &[EdgeId]) -> Result<(), OperationsError> {
    let FaceSurface::Plane { normal, d } = topo.face(id)?.surface() else {
        return Err(unsupported());
    };
    if !d.is_finite()
        || !normal.length().is_finite()
        || (normal.length() - 1.).abs() > Tolerance::new().angular
    {
        return Err(unsupported());
    }
    for edge in wire(topo, id)? {
        let e = topo.edge(edge)?;
        let on = |p: Point3| {
            scale([p].into_iter())
                .is_ok_and(|error| (crate::dot_normal_point(*normal, p) - d).abs() <= error)
        };
        match e.curve() {
            EdgeCurve::Line
                if on(topo.vertex(e.start())?.point()) && on(topo.vertex(e.end())?.point()) => {}
            EdgeCurve::NurbsCurve(c)
                if sides.contains(&edge)
                    && c.control_points().iter().copied().all(on)
                    && matches!(e.trim(), Some((0., 1.) | (1., 0.))) => {}
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => return Err(unsupported()),
        }
    }
    Ok(())
}

pub(super) fn stripe(topo: &Topology, id: FaceId, sides: &[EdgeId]) -> Result<(), OperationsError> {
    let FaceSurface::Cylinder(c) = topo.face(id)?.surface() else {
        return Err(unsupported());
    };
    let mut rims = Vec::new();
    for edge in wire(topo, id)? {
        let e = topo.edge(edge)?;
        let a = topo.vertex(e.start())?.point();
        let b = topo.vertex(e.end())?.point();
        let error = scale([a, b, c.origin()].into_iter())?;
        match e.curve() {
            EdgeCurve::Line if (a - b).cross(c.axis()).length() <= error => {}
            EdgeCurve::Circle(arc)
                if (arc.radius() - c.radius()).abs() <= error
                    && (arc.center() - c.origin()).cross(c.axis()).length() <= error =>
            {
                rims.push((edge, arc.center()));
            }
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => return Err(unsupported()),
        }
    }
    for &(edge, centre) in &rims {
        if !sides.contains(&edge)
            && rims.iter().any(|&(other, p)| {
                other != edge && (p - centre).length() <= Tolerance::new().linear
            })
        {
            return Err(unsupported());
        }
    }
    Ok(())
}
