//! Area only, for a single loop of polynomial Bézier spans swept along
//! a common vector. Read the complete boundary made by the preserving
//! extrusion, or what a boolean leaves of it (rims trimmed to part of
//! their span, possibly split into several edges, on iso-rows of their
//! walls), without relying on face order or construction history.

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::quadrature::{MAX_ORDER, gauss_legendre_points};
use remus_topology::validation::{validate_face_loops, validate_shell_closed};

use super::{
    BTreeMap, BodyClass, Cut, EdgeCurve, FaceSurface, Point3, Result, SolidId, TAU, Tolerance,
    Topology, Vec3, dot_normal_point, unsupported,
};

fn refuse() -> crate::OperationsError {
    unsupported("unqualified polynomial prism section")
}

impl Cut {
    pub(super) fn spline_prism_area(&self, topo: &Topology, solid: SolidId) -> Result<Option<f64>> {
        let body = topo.solid(solid)?;
        let shell = topo.shell(body.outer_shell())?;
        if !body.inner_shells().is_empty() || shell.body_class() != BodyClass::Solid {
            return Ok(None);
        }
        let mut caps = Vec::new();
        let mut walls = Vec::new();
        for &id in shell.faces() {
            let face = topo.face(id)?;
            match face.surface() {
                FaceSurface::Plane { normal, d } if caps.len() < 2 => {
                    caps.push((face, *normal, *d));
                }
                FaceSurface::Nurbs(s) if s.degree_u() == 1 => walls.push((face, s)),
                FaceSurface::Plane { .. }
                | FaceSurface::Nurbs(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => return Ok(None),
            }
        }
        let [a, b] = caps.as_slice() else {
            return Ok(None);
        };
        if walls.is_empty() {
            return Ok(None);
        }
        let first = topo
            .wire(a.0.outer_wire())?
            .edges()
            .first()
            .ok_or_else(refuse)?;
        if !matches!(topo.edge(first.edge())?.curve(), EdgeCurve::NurbsCurve(_)) {
            return Ok(None);
        }
        // Keep the ordinary sectioner's certified miss for other ruled
        // solids, including rational rims and incomplete spline trims.
        let d = dot_normal_point(self.normal, self.origin);
        let (low, high) =
            crate::measure::cavity_plane_range(topo, body.outer_shell(), self.normal, d)?;
        if low > 0. || high < 0. {
            return Ok(Some(0.));
        }
        // The preserving builder stores both rims along the profile.
        // The base cap traverses them backwards and the far cap forwards.
        let ascending = traversal(first.is_forward(), topo.edge(first.edge())?.trim())
            .is_some_and(|(start, end)| end > start);
        let [base, top] = if ascending { [b, a] } else { [a, b] };
        let axis = top.1;
        // Caps a boolean takes from two operands carry normals fitted to
        // two different profiles: opposite only to rounding. Read such a
        // pair as parallel up to `tilt`, a bound on the angle between the
        // base normal and the reversed axis, whose effect on the area is
        // charged below. Anything more is a cap the prism does not have.
        let gap = (base.1 + axis).length();
        if !axis.length().is_finite()
            || (axis.length() - 1.).abs() > 32. * f64::EPSILON
            || (base.1.length() - 1.).abs() > 32. * f64::EPSILON
            || !within(gap, 64. * f64::EPSILON)
            || !base.2.is_finite()
            || !top.2.is_finite()
        {
            return Err(refuse());
        }
        // Exactly opposite caps are charged nothing, as before.
        let tilt = if base.1 == -axis {
            0.
        } else {
            gap + 4. * f64::EPSILON
        };
        crate::preflight_face_edge_domains(topo, shell.faces(), "solid section")?;
        validate_shell_closed(shell, topo)?;
        for &id in shell.faces() {
            validate_face_loops(topo, id)?;
            let face = topo.face(id)?;
            let wire = topo.wire(face.outer_wire())?;
            if !wire.is_closed() || !face.inner_wires().is_empty() {
                return Err(refuse());
            }
            let edges = wire.edges();
            for (i, oe) in edges.iter().enumerate() {
                let next = edges[(i + 1) % edges.len()];
                if oe.oriented_end(topo.edge(oe.edge())?)
                    != next.oriented_start(topo.edge(next.edge())?)
                {
                    return Err(refuse());
                }
            }
        }

        // A rim is one polynomial Bézier span used over a subinterval of
        // its domain: the whole span from the preserving builder, or the
        // part a boolean kept. Its direction is the order in which the
        // wire passes its trim, whichever of the edge's use and its trim
        // encodes it.
        let mut rims = BTreeMap::new();
        let mut scale = 0_f64;
        for (cap, top) in [(base, false), (top, true)] {
            let edges = topo.wire(cap.0.outer_wire())?.edges();
            if cap.0.is_reversed() || edges.len() < walls.len() {
                return Err(refuse());
            }
            for oe in edges {
                let edge = topo.edge(oe.edge())?;
                let EdgeCurve::NurbsCurve(c) = edge.curve() else {
                    return Err(refuse());
                };
                let n = c.degree() + 1;
                let (u, v) = c.domain();
                let Some((start, end)) = traversal(oe.is_forward(), edge.trim()) else {
                    return Err(refuse());
                };
                let (lo, hi) = (start.min(end), start.max(end));
                if (end > start) != top
                    || edge.is_closed()
                    || !(1..=MAX_ORDER).contains(&c.degree())
                    || c.control_points().len() != n
                    || c.is_rational()
                    || !(u <= lo && lo < hi && hi <= v)
                    || c.knots()[..n].iter().any(|t| t.to_bits() != u.to_bits())
                    || c.knots()[n..].iter().any(|t| t.to_bits() != v.to_bits())
                    || rims.insert(oe.edge(), (top, c, (lo, hi))).is_some()
                {
                    return Err(refuse());
                }
                for p in c.control_points() {
                    if !p.0.into_iter().all(f64::is_finite) {
                        return Err(refuse());
                    }
                    scale = p.0.into_iter().map(f64::abs).fold(scale, f64::max);
                }
            }
        }
        let error = 64. * f64::EPSILON * scale;
        if error > Tolerance::new().linear {
            return Err(refuse());
        }
        // What a trimmed end may lie off its vertex: the tolerance the
        // vertex states, never more than the linear tolerance nor less
        // than rounding. Ends of a whole span keep the builder's test.
        let allowance = |id| -> Result<f64> {
            let t = topo.vertex(id)?.tolerance().min(Tolerance::new().linear);
            Ok(if t.is_finite() { t.max(error) } else { error })
        };
        // Every disagreement measured beyond rounding, summed rather than
        // the largest kept: trimmed ends off their vertices, gaps and
        // overlaps between the edges of one rim, and trimmed pieces off
        // the common sweep.
        let mut charged = 0_f64;
        // The stored corners of each cap, where a parallel cut touches it.
        let mut corners = [Vec::new(), Vec::new()];
        for (points, cap) in corners.iter_mut().zip([base, top]) {
            for oe in topo.wire(cap.0.outer_wire())?.edges() {
                // Follow the wire. Adjacent rims can share a stored start.
                let edge = topo.edge(oe.edge())?;
                let vertex = if oe.is_forward() {
                    edge.start()
                } else {
                    edge.end()
                };
                points.push(topo.vertex(vertex)?.point());
            }
        }
        let mut sweep = None;
        let mut spans = Vec::new();
        for (wall, s) in walls {
            let edges = topo.wire(wall.outer_wire())?.edges();
            let [u0, u1, u2, u3] = s.knots_u() else {
                return Err(refuse());
            };
            let rows = s.control_points();
            if !wall.is_reversed()
                || edges.len() < 4
                || rows.len() != 2
                || s.is_rational()
                || u0.to_bits() != u1.to_bits()
                || u2.to_bits() != u3.to_bits()
                || u1 >= u2
            {
                return Err(refuse());
            }
            // The wall translates its first row along one generator.
            let step = |k: usize| rows[1][k] - rows[0][k];
            if (0..rows[0].len()).any(|k| (step(k) - step(0)).length() > error)
                || step(0).length() <= error
            {
                return Err(refuse());
            }
            // Walk the wall from the start of its base rim in the native
            // surface orientation: decreasing v, increasing u, increasing
            // v, decreasing u. Either rim may be split into several edges
            // of its span. The two rulings are shared with its neighbours.
            let role = |k: usize| rims.get(&edges[k % edges.len()].edge()).map(|r| r.0);
            let first = (0..edges.len())
                .find(|&k| role(k) == Some(false) && role(k + edges.len() - 1) != Some(false))
                .ok_or_else(refuse)?;
            let mut chains = [Vec::new(), Vec::new()];
            let mut k = first;
            for (j, chain) in chains.iter_mut().enumerate() {
                while role(k) == Some(j == 1) {
                    chain.push(edges[k % edges.len()]);
                    k += 1;
                }
                let ruling = topo.edge(edges[k % edges.len()].edge())?;
                if chain.is_empty() || !matches!(ruling.curve(), EdgeCurve::Line) {
                    return Err(refuse());
                }
                k += 1;
            }
            if k != first + edges.len() {
                return Err(refuse());
            }
            let mut limit = f64::INFINITY;
            for oe in chains.iter().flatten() {
                let edge = topo.edge(oe.edge())?;
                limit = limit
                    .min(allowance(edge.start())?)
                    .min(allowance(edge.end())?);
            }
            let mut heads = Vec::with_capacity(2);
            let mut sides = Vec::with_capacity(2);
            let mut stored = true;
            for (j, (cap, chain)) in [base, top].into_iter().zip(chains).enumerate() {
                let mut head: Option<(&NurbsCurve, f64)> = None;
                let mut reach: Option<(f64, f64)> = None;
                for oe in chain {
                    let (top_rim, c, (lo, hi)) = rims.remove(&oe.edge()).ok_or_else(refuse)?;
                    let edge = topo.edge(oe.edge())?;
                    let pts = c.control_points();
                    let (u, v) = c.domain();
                    let (start, end) =
                        traversal(oe.is_forward(), edge.trim()).ok_or_else(refuse)?;
                    // The rim is an iso-row of the wall: every pole lies at
                    // one fraction of its generator from the first row.
                    // A rim on a stored row is that row exactly, as the
                    // preserving builder makes it; any other lies on a
                    // row resolvably between them, as a boolean's cap.
                    let along = pts[0] - rows[0][0];
                    let level = along.dot(step(0)) / step(0).dot(step(0));
                    let height = step(0).length();
                    let on_row = rows.iter().any(|r| r.as_slice() == pts);
                    let (base_curve, _) = *head.get_or_insert((c, level));
                    if top_rim != (j == 1)
                        || (end > start) != top_rim
                        || s.degree_v() != c.degree()
                        || s.knots_v() != c.knots()
                        || !level.is_finite()
                        || !(on_row || (level * height > error && (1. - level) * height > error))
                        || pts
                            .iter()
                            .enumerate()
                            .any(|(k, &p)| !coincident(rows[0][k] + step(k) * level, p, error))
                        || pts
                            .iter()
                            .zip(base_curve.control_points())
                            .any(|(&p, &q)| !coincident(p, q, error))
                        || pts
                            .iter()
                            .any(|&p| (dot_normal_point(cap.1, p) - cap.2).abs() > error)
                    {
                        return Err(refuse());
                    }
                    // Each end is an end of the span, whose stored pole is
                    // its vertex as the builder makes it, or a trimmed end.
                    // A trimmed end lies on its vertex within the vertex's
                    // tolerance, and resolvably off both ends of the span:
                    // nearer than that it cannot be told from a whole span
                    // with a corrupt trim, so it is refused.
                    let (t0, t1) = edge.trim().ok_or_else(refuse)?;
                    let ends = [pts[0], pts[c.degree()]];
                    let mut piece = None;
                    for (id, t) in [(edge.start(), t0), (edge.end(), t1)] {
                        let at = topo.vertex(id)?.point();
                        if same(t, u) || same(t, v) {
                            if !coincident(at, ends[usize::from(same(t, v))], error) {
                                return Err(refuse());
                            }
                            continue;
                        }
                        let poles = piece.get_or_insert_with(|| sub_span(pts, (u, v), (lo, hi)));
                        let q = if same(t, lo) {
                            poles[0]
                        } else {
                            poles[poles.len() - 1]
                        };
                        let room = allowance(id)?;
                        let gap = (at - q).length();
                        if !within(gap, room) || ends.iter().any(|&e| (q - e).length() <= room) {
                            return Err(refuse());
                        }
                        charged += gap;
                    }
                    // Consecutive edges of one rim leave out, or cover
                    // twice, at most the span between their trims, which
                    // is no longer than its control polygon. Each edge
                    // ends strictly further along the rim than the one
                    // before it, whichever way the cap passes the rim.
                    let onward = |a: f64, b: f64| if top_rim { b > a } else { b < a };
                    reach = Some(match reach {
                        None => (start, end),
                        Some((from, to)) => {
                            let skipped = sub_span(
                                base_curve.control_points(),
                                base_curve.domain(),
                                (to.min(start), to.max(start)),
                            );
                            let gap: f64 = skipped.windows(2).map(|w| (w[1] - w[0]).length()).sum();
                            if !within(gap, limit) || !onward(to, end) {
                                return Err(refuse());
                            }
                            charged += gap;
                            (from, end)
                        }
                    });
                }
                let (Some((c, level)), Some((from, to))) = (head, reach) else {
                    return Err(refuse());
                };
                if !(if j == 1 { to > from } else { to < from }) {
                    return Err(refuse());
                }
                let (lo, hi) = (from.min(to), from.max(to));
                let (u, v) = c.domain();
                stored &= lo.to_bits() == u.to_bits() && hi.to_bits() == v.to_bits();
                sides.push(sub_span(c.control_points(), (u, v), (lo, hi)));
                heads.push((c, level));
            }
            let [(low, low_level), (high, high_level)] =
                <[_; 2]>::try_from(heads).map_err(|_| refuse())?;
            let [bottom, top_piece] = <[_; 2]>::try_from(sides).map_err(|_| refuse())?;
            // The stored rims are one translate of the other, pole by
            // pole, by the sweep every wall shares, at the builder's
            // rounding whether or not the rims are trimmed.
            if low_level >= high_level {
                return Err(refuse());
            }
            for (&p, &q) in low.control_points().iter().zip(high.control_points()) {
                if !coincident(p + *sweep.get_or_insert(q - p), q, error) {
                    return Err(refuse());
                }
            }
            // Pieces cut from the stored spans span the same rulings when
            // the top piece is the base piece moved by that sweep. Trims
            // read independently may differ; what they differ by is held
            // to the vertices' tolerance and charged.
            if !stored {
                let mut worst = 0_f64;
                for (&p, &q) in bottom.iter().zip(&top_piece) {
                    let gap = (p + sweep.ok_or_else(refuse)? - q).length();
                    if !within(gap, limit) {
                        return Err(refuse());
                    }
                    worst = worst.max(gap);
                }
                charged += worst;
            }
            spans.push((bottom, top_piece, stored));
        }
        if !rims.is_empty() {
            return Err(refuse());
        }
        let sweep = sweep.ok_or_else(refuse)?;
        let rise = axis.dot(sweep);
        let error = error + charged;
        if error > Tolerance::new().linear {
            return Err(refuse());
        }
        if rise <= Tolerance::new().linear || rise <= 1e6 * error {
            return Err(refuse());
        }
        let origin = spans[0].0[0];
        let center = origin
            + spans.iter().fold(Vec3::new(0., 0., 0.), |sum, (p, _, _)| {
                sum + (p[0] - origin)
            }) * (1. / spans.len() as f64);
        let mut turn = 0.;
        let mut pieces = Vec::new();
        // Compute the two cap predicates independently in the original
        // plane equation. Subtracting a rounded sweep from one predicate
        // could move a cut through the other rim.
        let sign = self.normal.dot(sweep).signum();
        // A base cap tilted off the axis need not lie on the side of the
        // plane its poles do. It lies within `error` of their hull and
        // leans across the profile by at most R · tilt. When every base
        // pole and stored base corner lies further than twice that from
        // the plane, all on one side, the whole cap does too: that side,
        // `true` where the heights, read along the sweep, are positive.
        // Heights come from the exact residual scaled by the supplied
        // normal's largest component, so no length of a tiny or huge
        // normal is formed and none underflows to a zero margin.
        let base_side = || -> Result<Option<bool>> {
            let base = || {
                spans
                    .iter()
                    .flat_map(|(bottom, _, _)| bottom)
                    .chain(&corners[0])
            };
            let radius = base().map(|&p| (p - center).length()).fold(0., f64::max);
            let margin = 2. * (error + radius * tilt) * (1. + 8. * f64::EPSILON);
            let n = self.supplied_normal;
            let scale = n.0.into_iter().map(f64::abs).fold(0., f64::max);
            let unit = Vec3::new(n.x() / scale, n.y() / scale, n.z() / scale).length();
            let mut side = None;
            for &p in base() {
                let h = sign * self.plane_residual(p)? / scale / unit;
                let above = h > 0.;
                if h.is_nan() || within(h.abs(), margin) || side.is_some_and(|s| s != above) {
                    return Ok(None);
                }
                side = Some(above);
            }
            Ok(side)
        };
        // A parallel section through a stored rim vertex owns the
        // closed cap. Test incidence against the supplied equation,
        // without widening it to a band. Between vertices, classify
        // the cap at its own center so rounded poles cannot create
        // partial cuts or hide a distinct plane beyond the rim.
        let parallel = if self.exactly_parallel(axis) {
            let mut near = sign * self.plane_residual(center)?;
            let anchor = spans[0].1[0];
            let far_center = anchor
                + spans.iter().fold(Vec3::new(0., 0., 0.), |sum, (_, q, _)| {
                    sum + (q[0] - anchor)
                }) * (1. / spans.len() as f64);
            let mut far = sign * self.plane_residual(far_center)?;
            // Only stored points: the poles of whole spans and every
            // vertex of each cap. A trimmed piece's poles are computed and
            // may round off the plane through its stored vertex.
            for (bottom, top, stored) in &spans {
                if !stored {
                    continue;
                }
                if near > 0. && self.plane_residual(bottom[0])? == 0. {
                    near = 0.;
                }
                if far < 0. && self.plane_residual(top[0])? == 0. {
                    far = 0.;
                }
            }
            for &p in &corners[0] {
                if near > 0. && self.plane_residual(p)? == 0. {
                    near = 0.;
                }
            }
            for &q in &corners[1] {
                if far < 0. && self.plane_residual(q)? == 0. {
                    far = 0.;
                }
            }
            // A base cap tilted off this plane has no single side. Keep
            // the cut only when the whole cap is clear of it on the side
            // of its center. Otherwise the cut may run through it, and
            // how much it keeps is the tilt's to say.
            if tilt > 0. && (near == 0. || base_side()? != Some(near > 0.)) {
                return Err(refuse());
            }
            Some((near, far))
        } else {
            // Base poles all on one side are read below as the whole
            // base cap on that side: the cut misses the prism or keeps
            // the cap's outline whole, with no closing line to charge.
            // A plane nearly along a tilted cap can pass between its
            // poles and the cap itself, so the cap must then be clear.
            // Poles on both sides leave a partial cut, whose closing
            // lines are charged and whose strip is held wide enough.
            if tilt > 0. {
                let mut lows = Vec::new();
                for &p in spans.iter().flat_map(|(bottom, _, _)| bottom) {
                    lows.push(sign * self.plane_residual(p)?);
                }
                let one_side = lows.iter().all(|&l| l > 0.) || lows.iter().all(|&l| l <= 0.);
                if one_side && base_side()?.is_none() {
                    return Err(refuse());
                }
            }
            None
        };
        for (bottom, top, _) in spans {
            let mut piece = Vec::new();
            for (&p, &q) in bottom.iter().zip(&top) {
                let (low, high) = if let Some(bounds) = parallel {
                    bounds
                } else {
                    (
                        sign * self.plane_residual(p)?,
                        sign * self.plane_residual(q)?,
                    )
                };
                piece.push(Pole {
                    r: p - center,
                    low,
                    high,
                });
            }
            turn += angular_sweep(&piece, axis, error, 0)?;
            pieces.push(piece);
        }
        if (turn - TAU).abs() > 1e-6 {
            return Err(refuse());
        }
        self.projected_area(&pieces, axis, sweep, error, tilt)
            .map(Some)
    }

    fn projected_area(
        &self,
        pieces: &[Vec<Pole>],
        axis: Vec3,
        sweep: Vec3,
        error: f64,
        tilt: f64,
    ) -> Result<f64> {
        let all = |test: fn(&Pole) -> bool| pieces.iter().flatten().all(test);
        if all(|p| p.low > 0. && p.high > 0.) || all(|p| p.low < 0. && p.high < 0.) {
            return Ok(0.);
        }
        // With a tilted base, both early outs and `full` stand only once
        // the caller has proven the whole base cap clear of the plane.
        let full = all(|p| p.low <= 0. && p.high >= 0.);
        let y = axis.cross(self.normal);
        // The base rim, read square to `axis`, lies in a cap tilted by
        // at most `tilt`. Charge what that moves the section's outline in
        // these coordinates, R being the farthest pole from the center.
        // Projecting along `axis` instead of `sweep` shears each point by
        // at most R · tilt · |sweep| / rise (conservatively bounded by
        // R · tilt · (1 + |sweep| / rise)). Each closing line where the
        // cut meets the tilted base cap runs along its trace: within the
        // angle whose sine is tilt / (|y| - tilt) of the strip direction y.
        // Across the profile, at most 2R long, it then leans at most 2R
        // times that sine off a line of constant x. Twice the tilt covers
        // rounding.
        let error = if tilt > 0. {
            let radius = pieces
                .iter()
                .flatten()
                .map(|p| p.r.length())
                .fold(0., f64::max);
            let rise = axis.dot(sweep);
            let mut moved = radius * tilt * (1. + sweep.length() / rise);
            if !full {
                let room = y.length() - 2. * tilt;
                if room.is_nan() || room <= 2. * tilt {
                    return Err(refuse());
                }
                moved += 2. * (2. * radius * 2. * tilt / room);
            }
            let error = error + moved;
            if !error.is_finite() || error > Tolerance::new().linear {
                return Err(refuse());
            }
            error
        } else {
            error
        };
        let advance = self.normal.dot(sweep).abs();
        // A cut along the generators needs a different parameterization.
        // Also refuse if the projection magnifies storage error too far.
        if advance <= 1e-6 * sweep.length()
            || error * sweep.length() > Tolerance::new().linear * advance
        {
            return Err(refuse());
        }
        let factor = axis.dot(sweep) / advance;
        let frame = if full {
            None
        } else {
            if y.length() <= 1e-6 || error > Tolerance::new().linear * y.length() {
                return Err(refuse());
            }
            let y = y.normalize()?;
            Some((y.cross(axis), y))
        };
        let mut area = 0.;
        for piece in pieces {
            area += clipped(piece, axis, frame, 0)?;
        }
        let area = area * factor;
        if !area.is_finite() || area < 0. {
            return Err(refuse());
        }
        Ok(area)
    }
}

fn coincident(a: Point3, b: Point3, error: f64) -> bool {
    (a - b).length() <= error
}

/// Whether a measured gap is a number no larger than its bound.
fn within(gap: f64, bound: f64) -> bool {
    gap <= bound
}

/// Whether two parameters are the same value, either zero matching the
/// other as the stored trims are compared by value.
fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits() || (a == 0. && b == 0.)
}

/// The curve parameters at which a use of an edge starts and ends.
fn traversal(forward: bool, trim: Option<(f64, f64)>) -> Option<(f64, f64)> {
    let (s, e) = trim?;
    (s.is_finite() && e.is_finite()).then_some(if forward { (s, e) } else { (e, s) })
}

/// Poles of a polynomial Bézier span over `[lo, hi]` within its domain
/// `[u, v]`, read from the blossom. A whole span keeps its stored poles.
fn sub_span(poles: &[Point3], (u, v): (f64, f64), (lo, hi): (f64, f64)) -> Vec<Point3> {
    if lo.to_bits() == u.to_bits() && hi.to_bits() == v.to_bits() {
        return poles.to_vec();
    }
    let degree = poles.len() - 1;
    let (s, t) = ((lo - u) / (v - u), (hi - u) / (v - u));
    let mut work = [[0.; 3]; MAX_ORDER + 1];
    (0..=degree)
        .map(|k| {
            for (w, p) in work.iter_mut().zip(poles) {
                *w = p.0;
            }
            // Blossom at k copies of `t` and degree - k copies of `s`.
            for level in 0..degree {
                let x = if level < degree - k { s } else { t };
                for j in 0..degree - level {
                    let next = work[j + 1];
                    for (a, b) in work[j].iter_mut().zip(next) {
                        *a = *a * (1. - x) + b * x;
                    }
                }
            }
            Point3::new(work[0][0], work[0][1], work[0][2])
        })
        .collect()
}

#[derive(Clone, Copy)]
struct Pole {
    r: Vec3,
    low: f64,
    high: f64,
}

fn split(piece: &[Pole]) -> (Vec<Pole>, Vec<Pole>) {
    let mut left = piece.to_vec();
    let mut right = left.clone();
    for i in (1..piece.len()).rev() {
        for j in 0..i {
            let (a, b) = (right[j], right[j + 1]);
            right[j] = Pole {
                r: (a.r + b.r) * 0.5,
                low: a.low.midpoint(b.low),
                high: a.high.midpoint(b.high),
            };
        }
        left[piece.len() - i] = right[0];
    }
    (left, right)
}

// Certify a simple loop. Both the position and tangent live in their
// Bernstein hulls. Positive cross products throughout imply strictly
// increasing polar angle in a single open half-plane per piece. Require
// exactly one revolution over the closed wire to exclude multiple covers.
fn angular_sweep(piece: &[Pole], axis: Vec3, error: f64, depth: u8) -> Result<f64> {
    if piece.windows(2).all(|ab| {
        let d = ab[1].r - ab[0].r;
        piece
            .iter()
            .all(|p| p.r.cross(d).dot(axis) > error * (p.r.length() + d.length()))
    }) {
        let a = piece[0].r;
        let b = piece[piece.len() - 1].r;
        return Ok(a
            .cross(b)
            .dot(axis)
            .atan2(a.dot(b) - a.dot(axis) * b.dot(axis)));
    }
    if depth == 8 {
        return Err(refuse());
    }
    let (l, r) = split(piece);
    Ok(angular_sweep(&l, axis, error, depth + 1)? + angular_sweep(&r, axis, error, depth + 1)?)
}

// For a cut transverse to the sweep, its projection along the sweep is
// the cap region clipped to a strip. In strip coordinates the two closing
// lines have dx = 0. Thus Green's -y dx integral only needs the surviving
// curved spans. With no clipping use the symmetric vector area instead.
fn clipped(piece: &[Pole], axis: Vec3, frame: Option<(Vec3, Vec3)>, depth: u8) -> Result<f64> {
    if piece.iter().all(|p| p.low <= 0. && p.high >= 0.) {
        let degree = piece.len() - 1;
        // Degree 2d-1 at most: d-point Gauss is exact. The last pair
        // in de Casteljau gives both the point and the tangent.
        let mut work = [Vec3::new(0., 0., 0.); MAX_ORDER + 1];
        let mut sum = 0.;
        for g in gauss_legendre_points(degree) {
            let t = (1. + g.x) * 0.5;
            for (v, p) in work.iter_mut().zip(piece) {
                *v = p.r;
            }
            for i in (2..=degree).rev() {
                for j in 0..i {
                    work[j] = work[j] * (1. - t) + work[j + 1] * t;
                }
            }
            let d = work[1] - work[0];
            let r = work[0] + d * t;
            sum += g.w
                * match frame {
                    Some((x, y)) => -r.dot(y) * d.dot(x),
                    None => 0.5 * r.cross(d).dot(axis),
                };
        }
        return Ok(sum * 0.5 * degree as f64);
    }
    if piece.iter().all(|p| p.low >= 0.) || piece.iter().all(|p| p.high <= 0.) {
        return Ok(0.);
    }
    // Only cells bracketing a boundary remain. Their parameter width
    // halves on each descent; at f64 resolution bound the omitted work.
    if depth == 52 {
        let radius = piece.iter().map(|p| p.r.length()).fold(0., f64::max);
        let length: f64 = piece.windows(2).map(|w| (w[0].r - w[1].r).length()).sum();
        // |integral y dx| <= radius * control polygon length.
        if length > 64. * f64::EPSILON * radius {
            return Err(refuse());
        }
        return Ok(0.);
    }
    let (l, r) = split(piece);
    Ok(clipped(&l, axis, frame, depth + 1)? + clipped(&r, axis, frame, depth + 1)?)
}

#[cfg(test)]
mod trimmed_tests;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::super::{solid_section_area, solid_section_curves};
    use super::*;
    use crate::{
        boolean::{BooleanOp, boolean},
        extrude::extrude_preserving_curves,
        primitives::make_box,
    };
    use remus_math::nurbs::NurbsCurve;
    use remus_topology::{
        edge::Edge,
        face::Face,
        vertex::Vertex,
        wire::{OrientedEdge, Wire},
    };

    pub(super) const X: Vec3 = Vec3::new(1., 0., 0.);
    pub(super) const Z: Vec3 = Vec3::new(0., 0., 1.);
    pub(super) const O: Point3 = Point3::new(0., 0., 0.);

    fn prism(curves: Vec<NurbsCurve>, z: Vec3) -> (Topology, SolidId) {
        let mut t = Topology::new();
        let vertices: Vec<_> = curves
            .iter()
            .map(|c| t.add_vertex(Vertex::new(c.control_points()[0], 1e-9)))
            .collect();
        let mut edges = Vec::new();
        for (i, c) in curves.into_iter().enumerate() {
            let domain = c.domain();
            let mut edge = Edge::new(
                vertices[i],
                vertices[(i + 1) % vertices.len()],
                EdgeCurve::NurbsCurve(c),
            );
            edge.set_trim(Some(domain));
            edges.push(OrientedEdge::new(t.add_edge(edge), true));
        }
        let d = dot_normal_point(z, t.vertex(vertices[0]).unwrap().point());
        let wire = t.add_wire(Wire::new(edges, true).unwrap());
        let face = t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal: z, d }));
        let id = extrude_preserving_curves(&mut t, face, z, 2.).unwrap();
        (t, id)
    }

    // Between y = ±(1-x²) for -1 <= x <= 1. The two halves have
    // independent, non-unit parameter domains.
    pub(super) fn lens(o: Point3, x: Vec3, z: Vec3, weight: f64) -> (Topology, SolidId) {
        let y = z.cross(x);
        let curves = [(-5., -2., 1.), (3., 8., -1.)].map(|(u, v, s)| {
            NurbsCurve::new(
                2,
                vec![u, u, u, v, v, v],
                vec![o + x * (-s), o + y * (-2. * s), o + x * s],
                vec![1., weight, 1.],
            )
            .unwrap()
        });
        prism(curves.to_vec(), z)
    }

    pub(super) fn check(t: &Topology, id: SolidId, o: Point3, n: Vec3, expected: f64) {
        for normal in [n, n * (-7.)] {
            let area = solid_section_area(t, id, o, normal).unwrap();
            assert!((area - expected).abs() < 1e-11, "{area} vs {expected}");
        }
    }

    /// This reader refuses the cut. The general trace that is asked next may
    /// read what is stored within its tolerances: it refuses too, or has the
    /// area of the body it was made from to `within`.
    pub(super) fn declined(
        t: &Topology,
        id: SolidId,
        o: Point3,
        n: Vec3,
        (expected, within): (f64, f64),
    ) {
        let own = Cut::new(o, n).unwrap().recognised_area(t, id);
        let refused = |e| matches!(e, crate::OperationsError::Unsupported { .. });
        assert!(own.is_err_and(refused));
        match solid_section_area(t, id, o, n) {
            Ok(area) => assert!((area - expected).abs() < within, "{area} vs {expected}"),
            Err(e) => assert!(refused(e)),
        }
    }

    #[test]
    fn rotated_lens_clips_one_or_both_caps() {
        for (o, x, z) in [
            (O, X, Z),
            (
                Point3::new(3., -1., 7.),
                Vec3::new(0.6, 0.8, 0.),
                Vec3::new(0.48, -0.36, 0.8),
            ),
        ] {
            let (t, id) = lens(o, x, z, 1.);
            let y = z.cross(x);
            check(&t, id, o + z, z, 8. / 3.);
            check(&t, id, o + z, z - x * 0.5, 8. / 3. * 1.25_f64.sqrt());
            // z=1+2x keeps -1/2 <= x <= 1/2.
            check(&t, id, o + z, z - x * 2., 11. / 6. * 5_f64.sqrt());
            // z=y-3/4 cuts the upper parabola twice on a single span.
            check(&t, id, o + z * (-0.75), z - y, 2_f64.sqrt() / 6.);
            check(&t, id, o + z * 3., z, 0.);
            assert!(solid_section_area(&t, id, o, x).is_err());
            // Area only; the general trace has the outline.
            let own = Cut::new(o + z, z).unwrap();
            assert!(own.recognised_curves(&t, id, 0.01).is_err());
            let outline = solid_section_curves(&t, id, o + z, z, 1e-5).unwrap();
            let chords = outline.iter().flat_map(|c| c.windows(2));
            let twice: f64 = chords.map(|w| (w[0] - o).cross(w[1] - o).dot(z)).sum();
            assert!((twice.abs() / 2. - 8. / 3.).abs() < 1e-4, "{twice}");
        }
    }

    #[test]
    fn placed_lens_caps_follow_the_plane_and_not_individual_poles() {
        let o = Point3::new(3., -1., 7.);
        let x = Vec3::new(0.6, 0.8, 0.);
        let z = Vec3::new(0.48, -0.36, 0.8);
        let (t, id) = lens(o, x, z, 1.);
        for n in [z, z * (-8.)] {
            for h in [0., 2.] {
                let area = solid_section_area(&t, id, o + z * h, n).unwrap();
                assert!((area - 8. / 3.).abs() < 1e-11, "{area} at {h}");
            }
            // The cap is constructed through its stored rim. Test
            // both endpoints even when their dot products round apart.
            for endpoint in [o - x, o + x] {
                for anchor in [endpoint, endpoint + z * 2.] {
                    let area = solid_section_area(&t, id, anchor, n).unwrap();
                    assert!((area - 8. / 3.).abs() < 1e-11, "{area} at {anchor:?}");
                }
            }
            let outside = Point3::new(3.960_000_000_000_001, -1.72, 8.6);
            assert_eq!(
                solid_section_area(&t, id, outside, n).unwrap().to_bits(),
                0_f64.to_bits()
            );
            for h in [-1e-10, 2. + 1e-10] {
                assert_eq!(
                    solid_section_area(&t, id, o + z * h, n).unwrap().to_bits(),
                    0_f64.to_bits()
                );
            }
        }
    }

    #[test]
    fn cap_sides_and_tangency() {
        let (t, id) = lens(O, X, Z, 1.);
        for h in [0., 2.] {
            check(&t, id, O + Z * h, Z, 8. / 3.);
        }
        check(&t, id, O + Z * 2_f64.next_up(), Z, 0.);
        check(&t, id, O + Z * (-1.), Z - Z.cross(X), 0.);
        check(&t, id, O, Z - X * 1e-4, 4. / 3. * 1.000_000_01_f64.sqrt());
    }

    #[test]
    fn periodic_quadratic_after_containment() {
        // Periodic quadratic with square control polygon. Its four
        // corners each remove integral_0^1 (1-t)^2 * 2t dt = 1/6.
        let o = Point3::new(4., 4., 4.);
        let y = Z.cross(X);
        let poles = [
            (-1., -1.),
            (1., -1.),
            (1., 1.),
            (-1., 1.),
            (-1., -1.),
            (1., -1.),
        ]
        .map(|(x, b)| o + X * x + y * b);
        let c = NurbsCurve::new(
            2,
            (0..9).map(|i| i as f64 * 3. - 17.).collect(),
            poles.to_vec(),
            vec![1.; 6],
        )
        .unwrap();
        let pieces = remus_math::nurbs::decompose::curve_to_bezier_segments(&c).unwrap();
        let (mut t, id) = prism(pieces, Z);
        let block = make_box(&mut t, 8., 8., 8.).unwrap();
        let result = boolean(&mut t, BooleanOp::Intersect, id, block).unwrap();
        check(&t, result, o + Z, Z, 10. / 3.);
        check(&t, result, o, Z - X, 5. / 3. * 2_f64.sqrt());
    }

    #[test]
    fn rejects_rational_trim_and_altered_wall_or_rim() {
        let (t, id) = lens(O, X, Z, 1. + 1e-9);
        declined(&t, id, O + Z, Z, (8. / 3., 1e-8));
        check(&t, id, O + Z * 4., Z, 0.);
        for mutation in 0..3 {
            let (mut t, id) = lens(O, X, Z, 1.);
            let faces = t.shell(t.solid(id).unwrap().outer_shell()).unwrap().faces();
            let wall = *faces
                .iter()
                .find(|&&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
                .unwrap();
            let face = t.face(wall).unwrap();
            if mutation == 0 {
                if let FaceSurface::Nurbs(s) = face.surface() {
                    let mut net = s.control_points().to_vec();
                    net[1][1] = net[1][1] + X * 1e-9;
                    let altered = s.with_control_points(net).unwrap();
                    t.face_mut(wall)
                        .unwrap()
                        .set_surface(FaceSurface::Nurbs(altered));
                }
            } else {
                let rim = t
                    .wire(face.outer_wire())
                    .unwrap()
                    .edges()
                    .iter()
                    .find(|e| matches!(t.edge(e.edge()).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
                    .unwrap()
                    .edge();
                let edge = t.edge_mut(rim).unwrap();
                let (u, v) = edge.trim().unwrap();
                if mutation == 1 {
                    edge.set_trim(Some((u, v.next_down())));
                } else if let EdgeCurve::NurbsCurve(c) = edge.curve() {
                    let mut poles = c.control_points().to_vec();
                    poles[1] = poles[1] + X * 1e-9;
                    edge.set_curve(EdgeCurve::NurbsCurve(
                        NurbsCurve::new(2, c.knots().to_vec(), poles, vec![1.; 3]).unwrap(),
                    ));
                    edge.set_trim(Some((u, v)));
                }
            }
            declined(&t, id, O + Z, Z, (8. / 3., 1e-8));
        }
    }
}
