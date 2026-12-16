// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Point containment tests for UV-space hole detection.

use remus_math::curves2d::Curve2D;
use remus_math::vec::Point2;

use super::super::classify_2d::{PlanarLoopEdge, point_in_planar_loop};
use super::super::split_types::OrientedPCurveEdge;
use super::sampling::sample_wire_loop_uv;

/// Build a UV polygon for a hole wire from its edges' endpoint UVs (chords),
/// not from `sample_wire_loop_uv`. The pcurve of a projected arc edge can be a
/// `Nurbs2D` whose parameter domain traces a path inconsistent with its stored
/// `start_uv`/`end_uv` (the pcurve was fitted in a different frame), so sampling
/// it yields a self-crossing garbage polygon. The stored endpoint UVs ARE
/// correct and chain edge-to-edge, so the chord polygon faithfully approximates
/// the hole for a point-in-polygon containment test (a rounded-rect's corner
/// arcs are clipped to chords, well away from any interior test point).
fn hole_chord_polygon(hole: &[OrientedPCurveEdge]) -> Vec<Point2> {
    let mut pts: Vec<Point2> = Vec::with_capacity(hole.len() + 1);
    for e in hole {
        pts.push(e.start_uv);
        // Densify a curved edge with its chord midpoint so a large corner arc
        // keeps a closer-to-true hull than a single chord. The chord midpoint
        // lies on the concave side of the arc, so it stays inside the true arc,
        // never outside — the conservative direction for a hole-containment
        // polygon (a point judged inside this under-approximation is genuinely
        // inside the hole).
        if !matches!(e.pcurve, Curve2D::Line(_)) {
            pts.push(Point2::new(
                0.5 * (e.start_uv.x() + e.end_uv.x()),
                0.5 * (e.start_uv.y() + e.end_uv.y()),
            ));
        }
    }
    pts
}

/// Check if a UV point is inside any of the inner wire (hole) polygons.
pub(super) fn is_inside_any_hole(pt: &Point2, inner_wires: &[Vec<OrientedPCurveEdge>]) -> bool {
    for hole in inner_wires {
        // Prefer the chord polygon (endpoint-derived). Fall back to the sampled
        // polygon only when the hole degenerates to < 3 endpoints.
        let chord = hole_chord_polygon(hole);
        if chord.len() >= 3 {
            if super::super::classify_2d::point_in_polygon_2d(*pt, &chord) {
                return true;
            }
            continue;
        }
        // A point outside the box of every sample cannot be inside the
        // sampled polygon: skip the sampling. A drilled plate's top tests each
        // query against every round hole, nearly all of them far away.
        if sampled_loop_box_excludes(hole, *pt) {
            continue;
        }
        crate::perf::bump_hole_containment_sampling();
        let hole_pts = sample_wire_loop_uv(hole);
        if hole_pts.len() >= 3 && super::super::classify_2d::point_in_polygon_2d(*pt, &hole_pts) {
            return true;
        }
    }
    false
}

/// Whether `pt` lies outside a box holding every point
/// [`sample_wire_loop_uv`] takes from `hole`, by more than a rounding slack.
///
/// The sampler takes `start_uv` of a line pcurve, eight evaluations of a
/// NURBS pcurve (each a positive-weight average of control points, or the
/// first control point), and chord points between `start_uv` and `end_uv` of
/// a circle or ellipse pcurve. A NURBS with a non-positive weight gets no
/// box (`false`). Outside the polygon's box, the even-odd crossing test of
/// `point_in_polygon_2d` crosses an even number of edges, or none, so it
/// returns `false` there: skipping the sampling changes no answer.
fn sampled_loop_box_excludes(hole: &[OrientedPCurveEdge], pt: Point2) -> bool {
    let (mut lo, mut hi) = (
        [f64::INFINITY, f64::INFINITY],
        [f64::NEG_INFINITY, f64::NEG_INFINITY],
    );
    let mut include = |p: Point2| {
        lo = [lo[0].min(p.x()), lo[1].min(p.y())];
        hi = [hi[0].max(p.x()), hi[1].max(p.y())];
    };
    for edge in hole {
        match &edge.pcurve {
            Curve2D::Line(_) => include(edge.start_uv),
            Curve2D::Nurbs(nurbs) => {
                if !nurbs.weights().iter().all(|&w| w > 0.0) {
                    return false;
                }
                include(edge.start_uv);
                for &p in nurbs.control_points() {
                    include(p);
                }
            }
            Curve2D::Circle(_) | Curve2D::Ellipse(_) => {
                include(edge.start_uv);
                include(edge.end_uv);
            }
        }
    }
    let scale = 1.0
        + lo[0]
            .abs()
            .max(lo[1].abs())
            .max(hi[0].abs())
            .max(hi[1].abs());
    let slack = 1e-9 * scale;
    pt.x() < lo[0] - slack
        || pt.x() > hi[0] + slack
        || pt.y() < lo[1] - slack
        || pt.y() > hi[1] + slack
}

/// Find a UV point inside the outer wire but outside all holes.
///
/// Steps inward from each outer-wire edge midpoint toward the outer polygon's
/// centroid in small increments, returning the first candidate inside the
/// outer wire and outside every hole. Falls back to an outer-wire vertex
/// midpoint, then the raw centroid.
pub(super) fn find_point_outside_holes(
    outer_pts: &[Point2],
    inner_wires: &[Vec<OrientedPCurveEdge>],
    frame: Option<&super::super::plane_frame::PlaneFrame>,
) -> Point2 {
    // Hole polygons for SEED REJECTION must not UNDER-cover the true hole —
    // the opposite bias from `is_inside_any_hole`'s chord approximation. A
    // seed accepted in the sagitta gap between a corner arc's chord and the
    // arc itself lies inside the real hole and misclassifies the whole region
    // (the halfSockets clip cut: a 1.2 mm base ring whose inset corner arcs
    // have a ~0.75 mm sagitta — the ring floor classified Inside the tool and
    // the whole cut fell back to the mesh boolean). With the plane frame
    // available, densify curved edges by sampling their 3D curve (exact for
    // arcs; the stored pcurve can be a garbage-domain Nurbs2D, so it is never
    // sampled — see `hole_chord_polygon`) and projecting into UV.
    let hole_polys: Vec<Vec<Point2>> = inner_wires
        .iter()
        .map(|hole| {
            let mut pts: Vec<Point2> = Vec::with_capacity(hole.len() * 4);
            for e in hole {
                // With a frame available, derive EVERY vertex from 3D: the
                // stored start_uv can have been fitted in a DIFFERENT plane
                // frame (the same trap the curved-edge sampling below avoids
                // for pcurves), and one foreign-frame vertex corrupts the
                // whole rejection polygon — the even-odd test then accepts
                // seeds inside the hole (the seam-edge flush pocket dropped
                // the entire slab top this way).
                pts.push(match frame {
                    Some(f) => f.project(e.start_3d),
                    None => e.start_uv,
                });
                if matches!(e.curve_3d, remus_topology::edge::EdgeCurve::Line) {
                    continue;
                }
                if let Some(f) = frame {
                    // Sample in the edge's NATIVE orientation: a wire that
                    // traverses the edge reversed carries swapped
                    // start_3d/end_3d, and `domain_with_endpoints` always
                    // takes the positive parametric span — swapped endpoints
                    // would select the COMPLEMENTARY arc. Restore wire order
                    // afterwards so the polygon winding stays consistent.
                    let (s3, e3) = if e.forward {
                        (e.start_3d, e.end_3d)
                    } else {
                        (e.end_3d, e.start_3d)
                    };
                    let (t0, t1) = e.native_domain();
                    // Dense enough for a SINGLE-edge closed hole (a full bore
                    // circle): 3 interior samples inscribe a square whose
                    // 0.29r sagitta gap accepts seeds well inside the hole.
                    let mut samples: Vec<Point2> = (1..16)
                        .map(|k| {
                            let t = (t1 - t0).mul_add(f64::from(k) / 16.0, t0);
                            f.project(e.curve_3d.evaluate_with_endpoints(t, s3, e3))
                        })
                        .collect();
                    if !e.forward {
                        samples.reverse();
                    }
                    pts.extend(samples);
                } else {
                    // No frame (non-planar surface): keep the chord-midpoint
                    // densification (the historical behavior).
                    pts.push(Point2::new(
                        0.5 * (e.start_uv.x() + e.end_uv.x()),
                        0.5 * (e.start_uv.y() + e.end_uv.y()),
                    ));
                }
            }
            pts
        })
        .collect();
    // Even the densified polygon is inscribed: a 16-gon still under-covers a
    // full bore circle by 1.9% of its radius, more than a ring left by a
    // small coaxial resize is wide. Line and circle holes are therefore
    // decided on the curves themselves, and the polygon decides only what
    // they cannot (other curves, or a seed within tolerance of the hole).
    let tol = remus_math::tolerance::Tolerance::new();
    let exact_holes: Vec<Option<Vec<PlanarLoopEdge>>> = inner_wires
        .iter()
        .map(|hole| {
            let f = frame?;
            hole.iter()
                .map(|e| {
                    let (s3, e3) = if e.forward {
                        (e.start_3d, e.end_3d)
                    } else {
                        (e.end_3d, e.start_3d)
                    };
                    let (t0, t1) = e.native_domain();
                    let at = |t: f64| {
                        let t = if e.forward { t } else { 1.0 - t };
                        e.curve_3d
                            .evaluate_with_endpoints((t1 - t0).mul_add(t, t0), s3, e3)
                    };
                    let closed = (e.start_3d - e.end_3d).length() <= tol.linear;
                    PlanarLoopEdge::project(&e.curve_3d, at, closed, f, tol.angular)
                })
                .collect()
        })
        .collect();
    let in_any_hole = |pt: Point2| -> bool {
        hole_polys.iter().zip(&exact_holes).any(|(poly, exact)| {
            exact
                .as_deref()
                .and_then(|edges| point_in_planar_loop(pt, edges, tol.linear * 10.0))
                .unwrap_or_else(|| {
                    poly.len() >= 3 && super::super::classify_2d::point_in_polygon_2d(pt, poly)
                })
        })
    };

    // Strategy: take midpoints between outer wire edge midpoints and the outer
    // boundary -- these are likely in the ring region between outer and inner.
    let centroid_x = outer_pts.iter().map(|p| p.x()).sum::<f64>() / outer_pts.len() as f64;
    let centroid_y = outer_pts.iter().map(|p| p.y()).sum::<f64>() / outer_pts.len() as f64;
    for i in 0..outer_pts.len() {
        let j = (i + 1) % outer_pts.len();
        let edge_mid = Point2::new(
            (outer_pts[i].x() + outer_pts[j].x()) * 0.5,
            (outer_pts[i].y() + outer_pts[j].y()) * 0.5,
        );
        // Step inward from the edge midpoint toward the centroid in small
        // increments; the first point inside the outer wire and outside every
        // hole wins. Small steps handle THIN rings (e.g. the ~1.2mm gridfinity
        // lip annulus on an 83mm cap), where a single large nudge overshoots
        // straight into the hole and no ring point is ever found.
        for k in 1..=99 {
            let t = f64::from(k) * 0.005;
            let candidate = Point2::new(
                edge_mid.x() * (1.0 - t) + centroid_x * t,
                edge_mid.y() * (1.0 - t) + centroid_y * t,
            );
            if super::super::classify_2d::point_in_polygon_2d(candidate, outer_pts)
                && !in_any_hole(candidate)
            {
                return candidate;
            }
        }
    }

    // Vertex seeds. An outer polygon sampled from a curved boundary is
    // inscribed: its edge midpoints sit a sagitta inside the true boundary,
    // and when the ring is thinner than that sagitta every midpoint seed is
    // already in the hole (a groove cap r 12..12.5 whose outer circle is an
    // 8-gon: midpoints at r 11.55, all inside the r 12 hole). The vertices lie
    // on the boundary itself, so a short step inward from one stays in a ring
    // of any width the step resolves.
    for vertex in outer_pts {
        for k in 1..=99 {
            let t = f64::from(k) * 0.005;
            let candidate = Point2::new(
                vertex.x() * (1.0 - t) + centroid_x * t,
                vertex.y() * (1.0 - t) + centroid_y * t,
            );
            if super::super::classify_2d::point_in_polygon_2d(candidate, outer_pts)
                && !in_any_hole(candidate)
            {
                return candidate;
            }
        }
    }

    // A ring thinner than the first vertex step (0.5% of the way to the
    // centroid) is still resolved by halving that step: a coaxial resize by
    // 0.05 on an r 12.25 cap leaves a ring narrower than 0.005 x 12.25.
    for vertex in outer_pts {
        for halving in 1..=24 {
            let t = 0.005 * 0.5_f64.powi(halving);
            let candidate = Point2::new(
                vertex.x() * (1.0 - t) + centroid_x * t,
                vertex.y() * (1.0 - t) + centroid_y * t,
            );
            if super::super::classify_2d::point_in_polygon_2d(candidate, outer_pts)
                && !in_any_hole(candidate)
            {
                return candidate;
            }
        }
    }

    // Fallback: try vertex midpoints between consecutive outer wire vertices.
    if outer_pts.len() >= 2 {
        let mid = Point2::new(
            (outer_pts[0].x() + outer_pts[1].x()) * 0.5,
            (outer_pts[0].y() + outer_pts[1].y()) * 0.5,
        );
        return mid;
    }

    // Ultimate fallback: centroid (even though it may be in a hole).
    let n = outer_pts.len() as f64;
    Point2::new(
        outer_pts.iter().map(|p| p.x()).sum::<f64>() / n,
        outer_pts.iter().map(|p| p.y()).sum::<f64>() / n,
    )
}

#[cfg(test)]
mod gate_oracle_tests;
