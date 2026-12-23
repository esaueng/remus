//! Differential oracle for the refined section-exclusion outline: the
//! midpoint test that skips chords their certificate would reject, and the
//! memo, against `exclusion_loop` before either, kept verbatim below (its
//! one addition counts the chords it examines).
//!
//! The fixtures are holes on cylinders bounded by NURBS: exact rational arcs
//! as rims, cubic rulings bowed off the wall with uneven weights, one with
//! interior knots, at scales 1e-3 to 1e3, at the origin and 1e6 out, read at
//! error targets from a tenth of the hole to a hundred-thousandth of it and a hair
//! below the deviation of individual chords, where the skip's decision is
//! closest to the certificate's.

#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::panic)]

use remus_math::context::CacheScope;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::Vec3;
use remus_topology::edge::Edge;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::*;

/// `exclusion_loop` before the midpoint test and the memo, verbatim but for
/// the chord count.
#[allow(clippy::too_many_lines)]
fn legacy_exclusion_loop(
    topo: &Topology,
    surface: &FaceSurface,
    wire_id: WireId,
    error: f64,
    nodes: &mut u64,
) -> Option<ChartLoop> {
    let wire = topo.wire(wire_id).ok()?;
    let mut pts: Vec<Point3> = Vec::new();
    // The previous edge's evaluated end and its effective tolerance there;
    // the first edge's start, its vertex and tolerance, for the closing join.
    let mut previous_end: Option<(Point3, f64)> = None;
    let mut first_start: Option<(Point3, VertexId, f64)> = None;
    let mut sagitta = 0.0_f64;
    let mut work = 0;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let (start_v, end_v) = if oe.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        let tolerance_at =
            |v: VertexId| Some(edge.tolerance().unwrap_or(topo.vertex(v).ok()?.tolerance()));
        let (start_tol, end_tol) = (tolerance_at(start_v)?, tolerance_at(end_v)?);
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (t0, t1) = edge.strict_domain().ok()?;
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let mut breaks = vec![lo];
        if let EdgeCurve::NurbsCurve(n) = edge.curve() {
            for &knot in n.knots() {
                if knot > *breaks.last()? && knot < hi {
                    breaks.push(knot);
                }
            }
        }
        breaks.push(hi);
        let at = |t| edge.curve().evaluate_with_endpoints(t, sp, ep);
        let mut pending: Vec<_> = breaks.windows(2).rev().map(|w| (w[0], w[1])).collect();
        let mut samples = Vec::new();
        while let Some((a, b)) = pending.pop() {
            work += 1;
            *nodes += 1; // test-only: count the chords examined
            if work > EXCLUSION_WORK_LIMIT {
                return None;
            }
            let (pa, pb) = (at(a), at(b));
            let bound = polyline_error(edge.curve(), &[a, b], &[pa, pb])?;
            if bound <= error {
                samples.push(pa);
                sagitta = sagitta.max(bound);
            } else {
                let m = f64::midpoint(a, b);
                if m <= a || m >= b {
                    return None;
                }
                pending.extend([(m, b), (a, m)]);
            }
        }
        samples.push(at(hi));
        if (t0 > t1) == oe.is_forward() {
            samples.reverse();
        }
        match previous_end {
            Some((end, end_tol_before)) => {
                let gap = admitted_join(
                    topo,
                    start_v,
                    (end, end_tol_before),
                    (samples[0], start_tol),
                    error,
                )?;
                if gap > 0.0 {
                    pts.push(end);
                }
                sagitta = sagitta.max(gap);
            }
            None => first_start = Some((samples[0], start_v, start_tol)),
        }
        previous_end = Some((*samples.last()?, end_tol));
        pts.extend_from_slice(&samples[..samples.len() - 1]);
    }
    let (start, start_v, start_tol) = first_start?;
    let (end, end_tol) = previous_end?;
    let gap = admitted_join(topo, start_v, (end, end_tol), (start, start_tol), error)?;
    if gap > 0.0 {
        pts.push(end);
    }
    sagitta = sagitta.max(gap).next_up();
    if pts.len() < 3 {
        return None;
    }
    loop_from_points(surface, pts, sagitta)
}

/// A hole `u ∈ [0.5, 1.5] × v ∈ [s, 3s]` on the cylinder of radius `2s`
/// about `axis` through `origin`: rational quadratic rims (exact arcs) and
/// cubic rulings bowed off the wall by a third of `s`, their inner weights
/// `skew` and `1 / skew`; the left ruling carries two interior knots.
fn curved_hole(s: f64, origin: Point3, skew: f64) -> (Topology, FaceSurface, WireId) {
    let axis = Vec3::new(0.3, -0.2, 1.0);
    let cyl = CylindricalSurface::new(origin, axis, 2.0 * s).unwrap();
    let mut topo = Topology::new();
    let (u0, u1, v0, v1) = (0.5, 1.5, s, 3.0 * s);
    let at = |u: f64, v: f64| cyl.evaluate(u, v);
    let corner = |topo: &mut Topology, u, v| topo.add_vertex(Vertex::new(at(u, v), 1e-7 * s));
    let (a, b) = (corner(&mut topo, u0, v0), corner(&mut topo, u1, v0));
    let (c, d) = (corner(&mut topo, u1, v1), corner(&mut topo, u0, v1));
    let mut nurbs = |from, to, n: NurbsCurve| {
        let domain = n.domain();
        let mut edge = Edge::new(from, to, EdgeCurve::NurbsCurve(n));
        edge.set_trim(Some(domain));
        topo.add_edge(edge)
    };
    // An exact arc of the wall's circle at height `v`, from `u0` to `u1`.
    let rim = |v: f64| {
        let half = 0.5 * (u1 - u0);
        let middle = 0.5 * (u0 + u1);
        let centre = at(middle, v);
        let axis_point =
            cyl.origin() + cyl.axis() * (v / cyl.axis().length()) * cyl.axis().length();
        let apex = axis_point + (centre - axis_point) * (1.0 / half.cos());
        NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![at(u0, v), apex, at(u1, v)],
            vec![1.0, half.cos(), 1.0],
        )
        .unwrap()
    };
    // A ruling at `u` bowed off the wall along the outward normal.
    let ruling = |u: f64, knots: Vec<f64>| {
        let count = knots.len() - 4;
        #[allow(clippy::cast_precision_loss)]
        let points: Vec<Point3> = (0..count)
            .map(|k| {
                let f = k as f64 / (count - 1) as f64;
                let bow = if k == 0 || k == count - 1 {
                    0.0
                } else {
                    s / 3.0 * (1.0 + f)
                };
                at(u, v0 + f * (v1 - v0)) + cyl.normal(u, 0.0) * bow
            })
            .collect();
        let weights = (0..count)
            .map(|k| match k {
                0 => 1.0,
                k if k == count - 1 => 1.0,
                k if k % 2 == 1 => skew,
                _ => 1.0 / skew,
            })
            .collect();
        NurbsCurve::new(3, knots, points, weights).unwrap()
    };
    let bottom = nurbs(a, b, rim(v0));
    let right = nurbs(
        b,
        c,
        ruling(u1, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
    );
    let top = nurbs(d, c, rim(v1));
    let left = nurbs(
        a,
        d,
        ruling(u0, vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0]),
    );
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(bottom, true),
                OrientedEdge::new(right, true),
                OrientedEdge::new(top, false),
                OrientedEdge::new(left, false),
            ],
            true,
        )
        .unwrap(),
    );
    (topo, FaceSurface::Cylinder(cyl), wire)
}

/// Both outlines, or both declined, bit for bit.
fn assert_same(new: Option<&ChartLoop>, old: Option<&ChartLoop>, case: &str) {
    match (new, old) {
        (None, None) => {}
        (Some(new), Some(old)) => {
            let bits2 = |q: &[Point2]| {
                q.iter()
                    .flat_map(|p| [p.x(), p.y()])
                    .map(f64::to_bits)
                    .collect::<Vec<_>>()
            };
            let bits3 = |q: &[Point3]| {
                q.iter()
                    .flat_map(|p| [p.x(), p.y(), p.z()])
                    .map(f64::to_bits)
                    .collect::<Vec<_>>()
            };
            assert_eq!(bits2(&new.uv), bits2(&old.uv), "{case}: uv");
            assert_eq!(bits3(&new.pts), bits3(&old.pts), "{case}: pts");
            assert_eq!(
                bits2(&[new.lo, new.hi]),
                bits2(&[old.lo, old.hi]),
                "{case}: box"
            );
            assert_eq!(
                new.sagitta.to_bits(),
                old.sagitta.to_bits(),
                "{case}: sagitta"
            );
        }
        _ => panic!(
            "{case}: one outline declined: new {}, old {}",
            new.is_some(),
            old.is_some()
        ),
    }
}

/// Every fixture: scale, placement and weight skew.
fn fixtures() -> Vec<(String, (Topology, FaceSurface, WireId), f64)> {
    let mut out = Vec::new();
    for s in [1e-3, 1.0, 1e3] {
        for origin in [Point3::new(0.0, 0.0, 0.0), Point3::new(1e6, -2e6, 5e5)] {
            for skew in [1.0, 3.0, 1e3] {
                out.push((
                    format!("s={s} origin={origin:?} skew={skew}"),
                    curved_hole(s, origin, skew),
                    s,
                ));
            }
        }
    }
    out
}

/// The refined outline matches the verbatim one at every error target, and
/// examines the same chords (certified plus skipped), skipping some.
#[test]
fn refined_outlines_match_the_verbatim_refinement() {
    let mut skipped = 0;
    for (case, (topo, surface, wire), s) in fixtures() {
        for fraction in [1e-1, 3e-2, 1e-2, 1e-3, 1e-4, 1e-5] {
            let error = fraction * s;
            let mut nodes = 0;
            let old = legacy_exclusion_loop(&topo, &surface, wire, error, &mut nodes);
            let _ = crate::perf::take_exclusion_chords();
            let new = refined_loop(&topo, &surface, wire, error);
            let [certified, skips] = crate::perf::take_exclusion_chords();
            let case = format!("{case} error={error:e}");
            assert_same(new.as_ref(), old.as_ref(), &case);
            assert_eq!(certified + skips, nodes, "{case}: chords examined");
            skipped += skips;
        }
    }
    assert!(
        skipped > 1000,
        "the midpoint test skipped only {skipped} certificates"
    );
}

/// Error targets a hair below and at a chord's midpoint deviation: the
/// test's decision is nearest the certificate's there.
#[test]
fn error_targets_at_a_chord_midpoint_deviation_match() {
    for (case, (topo, surface, wire), _) in fixtures() {
        for oe in topo.wire(wire).unwrap().edges() {
            let edge = topo.edge(oe.edge()).unwrap();
            let (sp, ep) = (
                topo.vertex(edge.start()).unwrap().point(),
                topo.vertex(edge.end()).unwrap().point(),
            );
            let at = |t| edge.curve().evaluate_with_endpoints(t, sp, ep);
            let (t0, t1) = edge.strict_domain().unwrap();
            // The first chord of the edge and a few of its halves.
            let mut chords = vec![(t0, t1)];
            for _ in 0..4 {
                let (a, b) = *chords.last().unwrap();
                chords.push((a, f64::midpoint(a, b)));
            }
            for (a, b) in chords {
                let m = f64::midpoint(a, b);
                let (pa, pb) = (at(a), at(b));
                let deviation = (at(m) - (pa + (pb - pa) * ((m - a) / (b - a)))).length();
                for factor in [1.0 - 1e-12, 1.0 - 1e-15, 1.0, 1.0 + 1e-12] {
                    let error = deviation * factor;
                    let mut nodes = 0;
                    let old = legacy_exclusion_loop(&topo, &surface, wire, error, &mut nodes);
                    let new = refined_loop(&topo, &surface, wire, error);
                    assert_same(
                        new.as_ref(),
                        old.as_ref(),
                        &format!("{case} error={error:e}"),
                    );
                }
            }
        }
    }
}

/// A control net or weight past `2^100` is never tested.
#[test]
fn nets_past_the_limit_take_the_certificate() {
    assert_eq!(MIDPOINT_TEST_LIMIT, 2.0_f64.powi(100));
    let curve = |x: f64, w: f64| {
        EdgeCurve::NurbsCurve(
            NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(x, 1.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                ],
                vec![1.0, w, 1.0],
            )
            .unwrap(),
        )
    };
    assert!(MidpointTest::new(&curve(0.5, 1.0)).is_some());
    assert!(MidpointTest::new(&curve(2.0_f64.powi(100), 1.0)).is_some());
    assert!(MidpointTest::new(&curve(2.0_f64.powi(101), 1.0)).is_none());
    assert!(MidpointTest::new(&curve(0.5, 2.0_f64.powi(-100))).is_some());
    assert!(MidpointTest::new(&curve(0.5, 2.0_f64.powi(-101))).is_none());
    assert!(MidpointTest::new(&curve(0.5, 2.0_f64.powi(101))).is_none());
    assert!(MidpointTest::new(&EdgeCurve::Line).is_none());
}

/// With the scope's memo on, a second read is a hit and returns the
/// outline bit for bit; another error target or a vertex tolerance is a
/// miss. Off, or outside any scope, no entry is made.
#[test]
fn the_memo_returns_what_recomputing_does() {
    let (mut topo, surface, wire) = curved_hole(1.0, Point3::new(3.0, 1.0, -2.0), 3.0);
    let scope = CacheScope::new();
    let stats = || crate::exclusion_memo::exclusion_memo_stats(&scope).unwrap();
    // Outside any scope, and in a scope whose memo was never enabled.
    let fresh = refined_loop(&topo, &surface, wire, 1e-3);
    assert_same(
        exclusion_loop(&topo, &surface, wire, 1e-3).as_ref(),
        fresh.as_ref(),
        "no scope",
    );
    scope.enter(|| {
        assert_same(
            exclusion_loop(&topo, &surface, wire, 1e-3).as_ref(),
            fresh.as_ref(),
            "never enabled",
        );
    });
    assert!(crate::exclusion_memo::exclusion_memo_stats(&scope).is_none());
    crate::exclusion_memo::enable_exclusion_memo(&scope);
    scope.enter(|| {
        for _ in 0..2 {
            assert_same(
                exclusion_loop(&topo, &surface, wire, 1e-3).as_ref(),
                fresh.as_ref(),
                "memo",
            );
        }
    });
    assert_eq!((stats().hits, stats().misses, stats().len), (1, 1, 1));
    assert!(stats().bytes > 0);
    // Another error target misses.
    scope.enter(|| {
        let other = exclusion_loop(&topo, &surface, wire, 2e-3);
        assert_same(
            other.as_ref(),
            refined_loop(&topo, &surface, wire, 2e-3).as_ref(),
            "error",
        );
    });
    assert_eq!((stats().hits, stats().misses), (1, 2));
    // An edge tolerance the joins read misses.
    let first = topo.wire(wire).unwrap().edges()[0].edge();
    topo.edge_mut(first)
        .unwrap()
        .set_tolerance(Some(2e-7))
        .unwrap();
    scope.enter(|| {
        let moved = exclusion_loop(&topo, &surface, wire, 1e-3);
        assert_same(
            moved.as_ref(),
            refined_loop(&topo, &surface, wire, 1e-3).as_ref(),
            "tolerance",
        );
    });
    assert_eq!((stats().hits, stats().misses), (1, 3));
    // Limits: a zero capacity turns it off; disabling drops it.
    crate::exclusion_memo::set_exclusion_memo_limits(&scope, 0, 1 << 20);
    scope.enter(|| drop(exclusion_loop(&topo, &surface, wire, 1e-3)));
    assert_eq!((stats().len, stats().capacity), (0, 0));
    crate::exclusion_memo::disable_exclusion_memo(&scope);
    assert!(crate::exclusion_memo::exclusion_memo_stats(&scope).is_none());
}

/// A quarter of a ruled patch on the fixture cylinder: the NURBS ruling `n`
/// over `trim` at `x = 1, y = 0`, closed by arcs a quarter radian round and a
/// straight back edge, so every join is exact.
fn ruled_patch(n: NurbsCurve, trim: (f64, f64)) -> (Topology, FaceSurface, WireId) {
    let cyl = super::fixtures::cylinder();
    let (z0, z1) = (n.evaluate(trim.0).z(), n.evaluate(trim.1).z());
    let mut topo = Topology::new();
    let angle: f64 = 0.25;
    let vertex = |topo: &mut Topology, p: Point3| topo.add_vertex(Vertex::new(p, 1e-7));
    let a = vertex(&mut topo, n.evaluate(trim.0));
    let b = vertex(&mut topo, n.evaluate(trim.1));
    // The arcs start at the ruling, `(1, 0, z)`, and turn `angle` about z.
    let on_arc = |z: f64| Point3::new(angle.cos(), angle.sin(), z);
    let c = vertex(&mut topo, on_arc(z1));
    let d = vertex(&mut topo, on_arc(z0));
    let mut ruling = Edge::new(a, b, EdgeCurve::NurbsCurve(n));
    ruling.set_trim(Some(trim));
    let ruling = topo.add_edge(ruling);
    let arc = |topo: &mut Topology, z: f64, from, to| {
        let circle = remus_math::curves::Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, angle)));
        topo.add_edge(edge)
    };
    let top = arc(&mut topo, z1, b, c);
    let bottom = arc(&mut topo, z0, a, d);
    let back = topo.add_edge(Edge::new(c, d, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(ruling, true),
                OrientedEdge::new(top, true),
                OrientedEdge::new(back, true),
                OrientedEdge::new(bottom, false),
            ],
            true,
        )
        .unwrap(),
    );
    (topo, FaceSurface::Cylinder(cyl), wire)
}

/// Review reproducer: knots at `2^1023` leave a subnormal quotient in the
/// basis recurrence that is multiplied back up, so the evaluated midpoint of
/// a chord the certificate accepts lies far off the curve. Such an edge is
/// never tested: the outline is the verbatim one.
#[test]
fn knots_past_the_limit_take_the_certificate() {
    let big = 2.0_f64.powi(1023);
    let n = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, big, big, big],
        vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 1.0),
            Point3::new(1.0, 0.0, 0.0),
        ],
        vec![1.0, 2.0_f64.powi(46), 1.0],
    )
    .unwrap();
    assert!(MidpointTest::new(&EdgeCurve::NurbsCurve(n.clone())).is_none());
    let trim = (16.0 * 2.0_f64.powi(972), 17.0 * 2.0_f64.powi(972));
    let (topo, surface, wire) = ruled_patch(n, trim);
    for error in [1e-2, 1e-3, 1e-4] {
        let mut nodes = 0;
        let old = legacy_exclusion_loop(&topo, &surface, wire, error, &mut nodes);
        let new = refined_loop(&topo, &surface, wire, error);
        assert_same(new.as_ref(), old.as_ref(), &format!("error={error:e}"));
        if error == 1e-3 {
            assert!(
                old.is_some(),
                "the verbatim refinement reads the reproducer"
            );
        }
    }
}

/// Review reproducer: `NurbsCurve::new` accepts knots that decrease, where
/// the basis functions go negative and the weighted denominator vanishes at
/// the midpoint of `(0, x)`. The certificate refuses the edge, and so the
/// outline is declined, as the verbatim refinement declines it.
#[test]
fn decreasing_knots_take_the_certificate() {
    let x = f64::EPSILON;
    let n = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, x, -x / 2.0, 1.0, 1.0, 1.0],
        (0..5)
            .map(|z| Point3::new(1.0, 0.0, f64::from(z)))
            .collect(),
        vec![1.0, 1.0, 3.0, 1.0, 1.0],
    )
    .unwrap();
    assert!(MidpointTest::new(&EdgeCurve::NurbsCurve(n.clone())).is_none());
    let (topo, surface, wire) = ruled_patch(n, (0.0, x));
    for error in [1e-2, 1e-3, 1e-4] {
        let mut nodes = 0;
        let old = legacy_exclusion_loop(&topo, &surface, wire, error, &mut nodes);
        let new = refined_loop(&topo, &surface, wire, error);
        assert_same(new.as_ref(), old.as_ref(), &format!("error={error:e}"));
    }
}
