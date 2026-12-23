//! Foot corners: two concave stripes meeting under a sharp convex edge.
//!
//! A post standing on a base plate is the cell: at its foot vertex `V` two
//! selected concave edges run along the base `T`, each between `T` and one
//! of the post's walls `W1`, `W2`, and the post's own vertical edge
//! `E = W1 ∩ W2` rises from `V`, straight, convex and unselected. Both walls
//! stand square to `T`, so `E` runs along `T`'s outward normal.
//!
//! The ball rolling along either stripe keeps touching `T` while it wraps
//! round `E`: its centre runs on the circle of radius `r` about `E` at height
//! `r`. The corner is therefore the horn torus with axis `E`, centre
//! `P = V + r·n_T`, and major and minor radius `r`: its inner-lower quadrant,
//! from the base contact circle of radius `r` about `V` up to the apex `P`,
//! swept round the post's exterior wedge from `W1`'s outward normal to
//! `W2`'s, `β = π − α` for an interior post angle `α`.
//!
//! The stripes run all the way to `V` (no setback). Each stripe's end section
//! lies in the plane through `E` square to its edge and is a meridian quarter
//! of the torus, from the wall contact (exactly `P`) down to the base contact
//! `V + r·m_i` (`m_i` the wall's outward normal). After the fillet:
//!
//! * `E` starts at `P`, where both walls' contact lines end;
//! * `T`'s boundary round the post takes the arc of radius `r` about `V`
//!   between the two base contacts in place of the corner;
//! * the corner is one torus face bounded by the two meridian quarters,
//!   which meet at the apex `P`, and the base arc.
//!
//! The material added at such a corner is `β·r³·(5/6 − π/4)`, each stripe's
//! `(1 − π/4)·r²` per unit length over its whole edge.

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::det_hash::DetHashMap as HashMap;
use remus_math::surfaces::ToroidalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::geometry::sample_edge_point;

/// A qualified foot corner (see the module documentation).
#[derive(Debug, Clone)]
pub(super) struct FootCorner {
    /// The two stripes' edges.
    pub(super) edges: [EdgeId; 2],
    /// The base `T` both stripes roll on.
    pub(super) cap: FaceId,
    /// Each stripe's wall, in `edges` order.
    pub(super) walls: [FaceId; 2],
    /// The corner's exact geometry; its base contacts in `edges` order.
    pub(super) geometry: CornerGeometry,
}

/// The exact geometry of a foot corner.
#[derive(Debug, Clone)]
pub(super) struct CornerGeometry {
    /// The apex `P`, one radius up the sharp edge from the vertex: the wall
    /// contacts of both stripes' end sections, and the sharp edge's new end.
    pub(super) apex: Point3,
    /// Each stripe's base contact at the vertex.
    pub(super) base: [Point3; 2],
    /// The horn torus carrying the corner. Its frame starts the wedge at
    /// `u = 0` on the radial of `base[first]` and sweeps it to `u = sweep`.
    pub(super) torus: ToroidalSurface,
    /// Which base contact lies at `u = 0`.
    first: usize,
    /// The wedge angle `β`.
    sweep: f64,
    /// The vertex `V`.
    vertex: Point3,
    /// `T`'s outward unit normal.
    cap_normal: Vec3,
}

impl FootCorner {
    /// The exact contacts each stripe ends on at the vertex, keyed as the
    /// rolling-ball contact map is: `(edge index, face index) → point`.
    pub(super) fn contacts(&self) -> [((usize, usize), Point3); 4] {
        let g = &self.geometry;
        [
            ((self.edges[0].index(), self.cap.index()), g.base[0]),
            ((self.edges[0].index(), self.walls[0].index()), g.apex),
            ((self.edges[1].index(), self.cap.index()), g.base[1]),
            ((self.edges[1].index(), self.walls[1].index()), g.apex),
        ]
    }
}

impl CornerGeometry {
    /// The corner face's loop and its three exact boundary arcs.
    ///
    /// The loop runs counter-clockwise about the torus's own normal, which
    /// points into the added material, so the face is emitted reversed. In
    /// the torus's `(u, v)` chart the patch is `[0, β] × [π, 3π/2]`, whose
    /// `v = π` side collapses to the apex: counter-clockwise it runs
    /// `P → A(u = β) → A(u = 0) → P`.
    ///
    /// Each arc is `(circle, trim, start, end)`; `None` when a circle cannot
    /// be built or does not carry its ends (the caller refuses).
    #[allow(clippy::type_complexity)]
    pub(super) fn boundary(
        &self,
        tol: Tolerance,
    ) -> Option<(Vec<Point3>, Vec<(Circle3D, (f64, f64), Point3, Point3)>)> {
        let a_start = self.base[self.first];
        let a_end = self.base[1 - self.first];
        let loop_points = vec![self.apex, a_end, a_start];
        let radius = self.torus.minor_radius();
        let meridian = |foot: Point3| -> Option<Circle3D> {
            let radial = (foot - self.vertex).normalize().ok()?;
            Circle3D::new(
                self.apex + radial * radius,
                radial.cross(self.cap_normal),
                radius,
            )
            .ok()
        };
        let base = Circle3D::new(self.vertex, self.cap_normal, radius).ok()?;
        let mut arcs = Vec::with_capacity(3);
        for (circle, start, end) in [
            (meridian(a_end)?, self.apex, a_end),
            (base, a_end, a_start),
            (meridian(a_start)?, a_start, self.apex),
        ] {
            for p in [start, end] {
                let rel = p - circle.center();
                let axial = rel.dot(circle.normal());
                let radial = (rel - circle.normal() * axial).length();
                if axial.abs() > tol.linear || (radial - radius).abs() > tol.linear {
                    return None;
                }
            }
            let (circle, trim) = super::notch_torus::oriented_seam(&circle, start, end)?;
            arcs.push((circle, trim, start, end));
        }
        // The patch's middle lies on the material side of the base: a
        // sanity check of the chart, never of the inputs.
        let middle = self
            .torus
            .evaluate(self.sweep * 0.5, 1.25 * std::f64::consts::PI);
        if (middle - self.vertex).dot(self.cap_normal) <= 0.0 {
            return None;
        }
        Some((loop_points, arcs))
    }
}

/// Unit outward normal of a planar face.
fn plane_normal(topo: &Topology, face: FaceId) -> Result<Option<Vec3>, crate::OperationsError> {
    let data = topo.face(face)?;
    if !matches!(data.surface(), FaceSurface::Plane { .. }) {
        return Ok(None);
    }
    Ok(data
        .effective_plane_normal()
        .and_then(|n| n.normalize().ok()))
}

/// Shortest distance between segments `a0–a1` and `b0–b1`.
fn segment_distance(a0: Point3, a1: Point3, b0: Point3, b1: Point3) -> f64 {
    let point_segment = |p: Point3, s0: Point3, s1: Point3| -> f64 {
        let d = s1 - s0;
        let len_sq = d.dot(d);
        let t = if len_sq > 0.0 {
            ((p - s0).dot(d) / len_sq).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (p - (s0 + d * t)).length()
    };
    let d1 = a1 - a0;
    let d2 = b1 - b0;
    let r = a0 - b0;
    let a = d1.dot(d1);
    let e = d2.dot(d2);
    let f = d2.dot(r);
    let mut best = point_segment(a0, b0, b1)
        .min(point_segment(a1, b0, b1))
        .min(point_segment(b0, a0, a1))
        .min(point_segment(b1, a0, a1));
    // Interior closest pair of non-parallel segments.
    let c = d1.dot(r);
    let b = d1.dot(d2);
    let denom = a * e - b * b;
    if denom > 1e-24 * a * e {
        let s = (b * f - c * e) / denom;
        let t = (a * f - b * c) / denom;
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            best = best.min(((a0 + d1 * s) - (b0 + d2 * t)).length());
        }
    }
    best
}

/// Qualify the vertex `vertex_index`, where exactly the two stripes
/// `incident_edges` meet, as a foot corner and solve it.
///
/// `Ok(None)` outside the cell: the caller keeps its other corner kinds and,
/// failing them, its typed refusal. A corner inside the cell whose stripes'
/// band on `T` would reach another boundary of `T` is refused as a cliff.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn foot_corner(
    topo: &Topology,
    solid: SolidId,
    vertex_index: usize,
    incident_edges: &[EdgeId],
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    vertex_faces: &HashMap<usize, Vec<FaceId>>,
    planar_edge_sides: &HashMap<usize, f64>,
    radius: f64,
    tol: Tolerance,
    mitered: bool,
) -> Result<Option<FootCorner>, crate::OperationsError> {
    let [first, second] = incident_edges else {
        return Ok(None);
    };
    if first == second {
        return Ok(None);
    }
    // Both stripes concave, straight and between two planes.
    for edge in [first, second] {
        if planar_edge_sides
            .get(&edge.index())
            .is_none_or(|side| *side <= 0.0)
            || !matches!(topo.edge(*edge)?.curve(), EdgeCurve::Line)
        {
            return Ok(None);
        }
    }
    let (Some(faces_a), Some(faces_b)) = (
        edge_to_faces.get(&first.index()),
        edge_to_faces.get(&second.index()),
    ) else {
        return Ok(None);
    };
    let ([a0, a1], [b0, b1]) = (faces_a.as_slice(), faces_b.as_slice()) else {
        return Ok(None);
    };
    let (cap, wall_a, wall_b) = if a0 == b0 {
        (*a0, *a1, *b1)
    } else if a0 == b1 {
        (*a0, *a1, *b0)
    } else if a1 == b0 {
        (*a1, *a0, *b1)
    } else if a1 == b1 {
        (*a1, *a0, *b0)
    } else {
        return Ok(None);
    };
    if wall_a == wall_b || wall_a == cap || wall_b == cap {
        return Ok(None);
    }
    // The vertex is bounded by exactly the base and the two walls.
    let mut at_vertex: Vec<usize> = vertex_faces
        .get(&vertex_index)
        .map_or(&[][..], Vec::as_slice)
        .iter()
        .map(|face| face.index())
        .collect();
    at_vertex.compact_sort_by_key(|face| *face);
    at_vertex.dedup();
    let mut expected = vec![cap.index(), wall_a.index(), wall_b.index()];
    expected.compact_sort_by_key(|face| *face);
    if at_vertex != expected {
        return Ok(None);
    }

    // The third edge: the only other edge at the vertex, between the walls.
    let mut third: Option<EdgeId> = None;
    for face in [cap, wall_a, wall_b] {
        let face_data = topo.face(face)?;
        for wire in
            std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
        {
            for oe in topo.wire(wire)?.edges() {
                let edge_id = oe.edge();
                if edge_id == *first || edge_id == *second || third == Some(edge_id) {
                    continue;
                }
                let edge = topo.edge(edge_id)?;
                if edge.start().index() != vertex_index && edge.end().index() != vertex_index {
                    continue;
                }
                if third.replace(edge_id).is_some() {
                    return Ok(None);
                }
            }
        }
    }
    let Some(third) = third else {
        return Ok(None);
    };
    let third_edge = topo.edge(third)?;
    let between_walls = matches!(
        edge_to_faces.get(&third.index()).map(Vec::as_slice),
        Some([x, y]) if (*x == wall_a && *y == wall_b) || (*x == wall_b && *y == wall_a)
    );
    if !matches!(third_edge.curve(), EdgeCurve::Line)
        || third_edge.start() == third_edge.end()
        || !between_walls
        || planar_edge_sides.contains_key(&third.index())
    {
        return Ok(None);
    }

    let (Some(cap_n), Some(wall_a_n), Some(wall_b_n)) = (
        plane_normal(topo, cap)?,
        plane_normal(topo, wall_a)?,
        plane_normal(topo, wall_b)?,
    ) else {
        return Ok(None);
    };
    // Vertex position, unit direction away from it, and length of an edge.
    let away = |edge: EdgeId| -> Result<Option<(Point3, Vec3, f64)>, crate::OperationsError> {
        let data = topo.edge(edge)?;
        let (start, end) = (
            topo.vertex(data.start())?.point(),
            topo.vertex(data.end())?.point(),
        );
        let (from, to) = if data.start().index() == vertex_index {
            (start, end)
        } else if data.end().index() == vertex_index {
            (end, start)
        } else {
            return Ok(None);
        };
        Ok((to - from)
            .normalize()
            .ok()
            .map(|dir| (from, dir, (to - from).length())))
    };
    let (Some((vertex, dir_a, len_a)), Some((_, dir_b, len_b)), Some((_, dir_sharp, sharp_len))) =
        (away(*first)?, away(*second)?, away(third)?)
    else {
        return Ok(None);
    };

    // Square walls: the sharp edge runs along the base's outward normal, so
    // both walls stand square to the base. Tight in angle, and tight enough
    // in length that the apex and base contacts the corner shares with the
    // stripes stay well within the linear tolerance at this radius.
    let square = |dot: f64, slack: f64| {
        dot.abs() <= tol.angular + slack && dot.abs() * radius <= tol.linear / 16.0
    };
    // The sharp edge's direction is read from its two vertices, so its angle
    // carries the rounding of their coordinates over its length: a short post
    // far from the origin reads a lean of `ε · |x| / length` however square it
    // was built. The planes' stored normals carry no such rounding.
    let magnitude = vertex.x().abs().max(vertex.y().abs()).max(vertex.z().abs()) + sharp_len;
    let rounding = 8.0 * f64::EPSILON * magnitude / sharp_len;
    let along = dir_sharp.cross(cap_n).length();
    if dir_sharp.dot(cap_n) <= 0.0
        || !square(along, rounding)
        || !square(wall_a_n.dot(cap_n), 0.0)
        || !square(wall_b_n.dot(cap_n), 0.0)
    {
        return Ok(None);
    }
    // Each stripe lies along the base and its own wall.
    for (dir, wall_n) in [(dir_a, wall_a_n), (dir_b, wall_b_n)] {
        if dir.dot(cap_n).abs() > 1e-9 || dir.dot(wall_n).abs() > 1e-9 {
            return Ok(None);
        }
    }
    // A convex post corner: each stripe runs behind the other's wall, into
    // the post, and the walls' outward normals open a wedge strictly between
    // zero and a half turn.
    if dir_a.dot(wall_b_n) >= -1e-9 || dir_b.dot(wall_a_n) >= -1e-9 {
        return Ok(None);
    }
    // The walls' normals, flattened exactly into the base.
    let flatten = |n: Vec3| (n - cap_n * n.dot(cap_n)).normalize().ok();
    let (Some(m_a), Some(m_b)) = (flatten(wall_a_n), flatten(wall_b_n)) else {
        return Ok(None);
    };
    let sweep = m_a.cross(m_b).length().atan2(m_a.dot(m_b));
    if sweep <= 1e-6 || sweep >= std::f64::consts::PI - 1e-6 {
        return Ok(None);
    }
    // The apex must sit strictly inside the sharp edge.
    if sharp_len <= radius + tol.linear {
        return Ok(None);
    }
    let probe = radius.min(sharp_len * 0.1).max(tol.linear * 10.0);
    if crate::query::ConcavityProbe::new(topo, solid).concavity(third, wall_a, wall_b, probe)?
        != crate::query::EdgeConcavity::Convex
    {
        return Ok(None);
    }

    // The band each stripe lays on the base, one radius out along its whole
    // edge, must stay clear of every other boundary of the base. Boundaries
    // meeting a stripe's far end belong to that end's own corner or runout.
    let cap_data = topo.face(cap)?;
    let stripe_ends = [
        (*first, vertex + dir_a * len_a),
        (*second, vertex + dir_b * len_b),
    ];
    let far_vertices: Vec<usize> = [first, second]
        .iter()
        .map(|edge| -> Result<usize, crate::OperationsError> {
            let data = topo.edge(**edge)?;
            Ok(if data.start().index() == vertex_index {
                data.end().index()
            } else {
                data.start().index()
            })
        })
        .collect::<Result<_, _>>()?;
    for wire in std::iter::once(cap_data.outer_wire()).chain(cap_data.inner_wires().iter().copied())
    {
        for oe in topo.wire(wire)?.edges() {
            let edge_id = oe.edge();
            if edge_id == *first || edge_id == *second {
                continue;
            }
            let edge = topo.edge(edge_id)?;
            let at_end = [edge.start().index(), edge.end().index()]
                .iter()
                .any(|v| *v == vertex_index || far_vertices.contains(v));
            if at_end && !mitered {
                continue;
            }
            let (start, end) = (
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            );
            let straight = matches!(edge.curve(), EdgeCurve::Line);
            // The miter sweeps a square instead of a disk. Require its
            // circumscribed circle to clear the other base boundaries.
            if mitered
                && (!straight
                    || segment_distance(vertex, vertex, start, end)
                        <= std::f64::consts::SQRT_2 * radius + tol.linear)
            {
                return Err(crate::OperationsError::Unsupported {
                    operation: "fillet",
                    reason: "insufficient clearance for the mitered post corner".into(),
                });
            }
            if at_end {
                continue;
            }
            // A curved boundary is read through samples; a point of it lies
            // within one chord of the nearest sample.
            let samples: Vec<Point3> = if straight {
                vec![start, end]
            } else {
                (0..=64)
                    .map(|k| sample_edge_point(edge.curve(), start, end, f64::from(k) / 64.0))
                    .collect()
            };
            let chord = samples
                .windows(2)
                .map(|w| (w[1] - w[0]).length())
                .fold(0.0, f64::max);
            for (stripe, far) in stripe_ends {
                let gap = if straight {
                    segment_distance(vertex, far, start, end)
                } else {
                    samples
                        .iter()
                        .map(|&p| segment_distance(vertex, far, p, p))
                        .fold(f64::INFINITY, f64::min)
                        - chord
                };
                if gap <= radius + tol.linear {
                    return Err(crate::OperationsError::Blend(
                        remus_blend::BlendError::CliffEncountered {
                            edge: stripe,
                            face: cap,
                            requested_radius: radius,
                            available_radius: gap.max(0.0),
                            margin_only: false,
                        },
                    ));
                }
            }
        }
    }

    // The exact corner: the apex on the sharp edge, the base contacts in the
    // base, and the torus with its wedge starting on one of them.
    let apex = vertex + dir_sharp * radius;
    let base = [vertex + m_a * radius, vertex + m_b * radius];
    let first_in_wedge = if cap_n.cross(m_a).dot(m_b) > 0.0 {
        0
    } else {
        1
    };
    let start_radial = if first_in_wedge == 0 { m_a } else { m_b };
    let Ok(torus) =
        ToroidalSurface::with_axis_and_ref_dir(apex, radius, radius, cap_n, start_radial)
    else {
        return Ok(None);
    };
    Ok(Some(FootCorner {
        edges: [*first, *second],
        cap,
        walls: [wall_a, wall_b],
        geometry: CornerGeometry {
            apex,
            base,
            torus,
            first: first_in_wedge,
            sweep,
            vertex,
            cap_normal: cap_n,
        },
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;

    #[test]
    fn segment_distance_matches_closed_forms() {
        let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        // Crossing skew segments one apart.
        let d = segment_distance(
            p(-1.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(0.0, -1.0, 1.0),
            p(0.0, 1.0, 1.0),
        );
        assert!((d - 1.0).abs() < 1e-15);
        // Parallel segments offset by three, overlapping.
        let d = segment_distance(
            p(0.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
            p(1.0, 3.0, 0.0),
            p(5.0, 3.0, 0.0),
        );
        assert!((d - 3.0).abs() < 1e-15);
        // Collinear, apart by end gap two.
        let d = segment_distance(
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(3.0, 0.0, 0.0),
            p(4.0, 0.0, 0.0),
        );
        assert!((d - 2.0).abs() < 1e-15);
        // A point against a segment, past its end.
        let d = segment_distance(
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(4.0, 4.0, 0.0),
            p(4.0, 4.0, 0.0),
        );
        assert!((d - 5.0).abs() < 1e-15);
    }

    #[test]
    fn horn_torus_patch_runs_from_the_base_circle_to_the_apex() {
        // The corner of a square post at the origin, radius 2.
        let r = 2.0;
        let cap_n = Vec3::new(0.0, 0.0, 1.0);
        let (m_a, m_b) = (Vec3::new(0.0, -1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0));
        let vertex = Point3::new(0.0, 0.0, 0.0);
        let apex = vertex + cap_n * r;
        let first = usize::from(cap_n.cross(m_a).dot(m_b) <= 0.0);
        let torus = ToroidalSurface::with_axis_and_ref_dir(
            apex,
            r,
            r,
            cap_n,
            if first == 0 { m_a } else { m_b },
        )
        .unwrap();
        let sweep = std::f64::consts::FRAC_PI_2;
        let half_pi = std::f64::consts::FRAC_PI_2;
        let pi = std::f64::consts::PI;
        // `v = π` is the apex for every `u`; `v = 3π/2` the base circle.
        for k in 0..=8 {
            let u = sweep * f64::from(k) / 8.0;
            assert!((torus.evaluate(u, pi) - apex).length() < 1e-14);
            let foot = torus.evaluate(u, pi + half_pi);
            assert!(foot.z().abs() < 1e-14);
            assert!(((foot - vertex).length() - r).abs() < 1e-14);
            // Every point of the patch is a radius from the ball's centre
            // circle, one radius about the axis at height one radius.
            for j in 0..=8 {
                let v = pi + half_pi * f64::from(j) / 8.0;
                let q = torus.evaluate(u, v);
                let radial = Vec3::new(q.x(), q.y(), 0.0);
                let centre = if radial.length() > 1e-12 {
                    Point3::new(0.0, 0.0, r) + radial.normalize().unwrap() * r
                } else {
                    let (su, cu) = u.sin_cos();
                    Point3::new(0.0, 0.0, r) + (torus.x_axis() * cu + torus.y_axis() * su) * r
                };
                assert!(((q - centre).length() - r).abs() < 1e-12);
            }
        }
        let corner = CornerGeometry {
            apex,
            base: [vertex + m_a * r, vertex + m_b * r],
            torus,
            first,
            sweep,
            vertex,
            cap_normal: cap_n,
        };
        let (loop_points, arcs) = corner.boundary(Tolerance::new()).unwrap();
        assert_eq!(loop_points.len(), 3);
        assert_eq!(arcs.len(), 3);
        for (circle, trim, start, end) in &arcs {
            assert!((trim.1 - trim.0 - half_pi).abs() < 1e-12);
            let at = |t: f64| circle.evaluate(t);
            let ends = [at(trim.0), at(trim.1)];
            assert!(ends.iter().any(|p| (*p - *start).length() < 1e-12));
            assert!(ends.iter().any(|p| (*p - *end).length() < 1e-12));
        }
        // Counter-clockwise about the torus's own normal at the middle.
        let (a, b, c) = (loop_points[0], loop_points[1], loop_points[2]);
        let loop_normal = (b - a).cross(c - a);
        let normal = corner.torus.normal(sweep * 0.5, 1.25 * pi);
        assert!(loop_normal.dot(normal) > 0.0);
    }
}
