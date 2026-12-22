//! Clearance of a face move by separating planes, in whatever frame the part
//! stands.
//!
//! The swept-region refusal ([`super::SweptRegionCheck`]) compares boxes
//! along the world's axes. On a part turned off those axes the box of a
//! narrow swept region covers far more than the region, so a leg made
//! thicker, or a step raised part of the way, was refused for reaching a
//! face it stays clear of, though the same move of the same part along the
//! axes builds.
//!
//! Two convex sets with a plane between them do not meet. Here one set is
//! the hull of the region the moved face sweeps and the other a hull that
//! holds another face ([`FaceHull`]), and the plane is looked for along a
//! few directions: the gap found is a lower bound on the distance between
//! the two sets, so a positive one proves them apart and a missing one
//! proves nothing.

use remus_math::aabb::Aabb3;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Two sides of the moved face meet at a corner only when the line they
/// share rises at least this much out of the moved plane.
const LEAST_RISE: f64 = 1e-3;

/// The most of a circle or ellipse one corner of its hull stands for: the
/// corner is `1 / cos(π / 16)`, two per cent, farther out than the arc.
const ARC_STEP: f64 = std::f64::consts::FRAC_PI_8;
/// An arc of more steps is not read.
const MOST_ARC_STEPS: u32 = 64;

/// Points whose convex hull holds a face.
pub(super) struct FaceHull {
    points: Vec<Point3>,
    /// The outward unit normal of the carrier of a planar face.
    normal: Option<Vec3>,
    /// The loosest tolerance the face's edges and vertices state.
    pub(super) stated: f64,
}

impl FaceHull {
    /// A bounded piece of a plane lies in the hull of its boundary, and so
    /// does one of a cylinder or cone: the straight line of the carrier
    /// through any point of it runs into the boundary at both ends, or into
    /// the cone's apex, which is added where the boundary may not hold it.
    /// Any other face lies in its certified box. `None` when the bound
    /// cannot be read.
    pub(super) fn read(topo: &Topology, face: FaceId) -> Option<Self> {
        let data = topo.face(face).ok()?;
        let mut stated = 0.0_f64;
        // The hull of the boundary, unless one of its edges has none here.
        let mut boundary = Some(Vec::new());
        for id in face_edges(topo, face).ok()? {
            let edge = topo.edge(id).ok()?;
            stated = stated.max(edge.tolerance().unwrap_or(0.0));
            for vertex in [edge.start(), edge.end()] {
                stated = stated.max(topo.vertex(vertex).ok()?.tolerance());
            }
            boundary = boundary.and_then(|mut points: Vec<Point3>| {
                points.extend(edge_hull(topo, edge)?);
                Some(points)
            });
        }
        let boxed = || {
            let bound = remus_check::distance::face_bounds::face_bound(topo, face).ok()?;
            bound.prunable.then(|| corners_of(&bound.aabb))
        };
        let (points, normal) = match data.surface() {
            FaceSurface::Plane { .. } => (
                boundary.or_else(boxed)?,
                Some(data.effective_plane_normal()?.normalize().ok()?),
            ),
            FaceSurface::Cylinder(_) => (boundary?, None),
            FaceSurface::Cone(cone) => {
                let mut points = boundary?;
                if remus_check::util::cone_face_may_hold_apex(topo, face).ok()? {
                    points.push(cone.apex());
                }
                (points, None)
            }
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => {
                (boxed()?, None)
            }
        };
        let finite = points.iter().all(|p| p.0.iter().all(|x| x.is_finite()));
        (finite && !points.is_empty()).then_some(Self {
            points,
            normal,
            stated,
        })
    }

    /// The outward unit normal of a planar face.
    pub(super) const fn normal(&self) -> Option<Vec3> {
        self.normal
    }

    /// The widest gap between the face and the hull of `others` along the
    /// unit `directions` or the face's own normal: at most the distance
    /// between them when positive, and how far they overlap along the best
    /// direction tried when negative. `others` is not empty.
    pub(super) fn gap(&self, others: &[Point3], directions: &[Vec3]) -> f64 {
        // Read from a point of the other hull, so rounding follows the
        // parts' size and not where they stand.
        let Some(&origin) = others.first() else {
            return f64::NEG_INFINITY;
        };
        let range = |points: &[Point3], along: Vec3| {
            points
                .iter()
                .map(|&point| (point - origin).dot(along))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), at| {
                    (low.min(at), high.max(at))
                })
        };
        directions
            .iter()
            .chain(&self.normal)
            .map(|&along| {
                let (low, high) = range(&self.points, along);
                let (other_low, other_high) = range(others, along);
                (low - other_high).max(other_low - high)
            })
            .fold(f64::NEG_INFINITY, f64::max)
    }
}

/// Points whose hull holds `edge`: a segment's ends; for a circle or an
/// ellipse its ends and, for each step of at most [`ARC_STEP`], the point
/// where the tangents at the step's ends meet; the control points of a
/// spline of positive weights. `None` for any other curve, or an edge
/// without a trim of its own.
fn edge_hull(topo: &Topology, edge: &Edge) -> Option<Vec<Point3>> {
    let mut points = vec![
        topo.vertex(edge.start()).ok()?.point(),
        topo.vertex(edge.end()).ok()?.point(),
    ];
    let mut arc = |centre: Point3, a: Vec3, b: Vec3| {
        let (start, end) = edge.strict_domain().ok()?;
        // A whole turn has sixteen steps; nothing real has many more.
        let steps = (1..=MOST_ARC_STEPS)
            .find(|&steps| (end - start).abs() <= f64::from(steps) * ARC_STEP)?;
        let step = (end - start) / f64::from(steps);
        let out = 1.0 / (0.5 * step).cos();
        for index in 0..steps {
            let at = (f64::from(index) + 0.5).mul_add(step, start);
            points.push(centre + a * (out * at.cos()) + b * (out * at.sin()));
        }
        let on = |t: f64| centre + a * t.cos() + b * t.sin();
        points.extend([on(start), on(end)]);
        Some(())
    };
    match edge.curve() {
        EdgeCurve::Line => {}
        EdgeCurve::Circle(circle) => arc(
            circle.center(),
            circle.u_axis() * circle.radius(),
            circle.v_axis() * circle.radius(),
        )?,
        EdgeCurve::Ellipse(ellipse) => arc(
            ellipse.center(),
            ellipse.u_axis() * ellipse.semi_major(),
            ellipse.v_axis() * ellipse.semi_minor(),
        )?,
        EdgeCurve::NurbsCurve(curve) => {
            if !curve.weights().iter().all(|&weight| weight > 0.0) {
                return None;
            }
            points.extend_from_slice(curve.control_points());
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
    }
    Some(points)
}

/// The corners of a box.
fn corners_of(bounds: &Aabb3) -> Vec<Point3> {
    let (min, max) = (bounds.min, bounds.max);
    (0..8)
        .map(|corner| {
            let pick = |bit: usize, a: f64, b: f64| if corner & bit == 0 { a } else { b };
            Point3::new(
                pick(1, min.x(), max.x()),
                pick(2, min.y(), max.y()),
                pick(4, min.z(), max.z()),
            )
        })
        .collect()
}

/// Whether moving the planar `moved` face of `solid` by `delta` along its
/// normal provably stays clear of every face that does not share an edge
/// with it.
///
/// The face must be bounded by straight edges, each against another plane.
/// Its boundary at any instant of the move is then the polygon whose corners
/// slide along the lines those planes meet in, so the face at every instant,
/// and everything it sweeps, lies in the hull of its corners where they
/// start and where they end. A corner the face's neighbours do not fix (an
/// edge split along one neighbour) lies between two that they do.
pub(super) fn sweep_is_clear(topo: &Topology, solid: SolidId, moved: FaceId, delta: Vec3) -> bool {
    clear(topo, solid, moved, delta).unwrap_or(false)
}

fn clear(topo: &Topology, solid: SolidId, moved: FaceId, delta: Vec3) -> Option<bool> {
    let tolerance = Tolerance::new();
    let data = topo.face(moved).ok()?;
    let FaceSurface::Plane { .. } = data.surface() else {
        return Some(false);
    };
    let normal = data.effective_plane_normal()?.normalize().ok()?;
    let adjacency = AdjacencyIndex::build(topo, solid).ok()?;
    let mut adjacent = vec![moved];
    // The outer boundary's edges in order: where each starts, its direction
    // and the plane across it.
    let mut sides: Vec<(Point3, Vec3, Vec3)> = Vec::new();
    for oriented in topo.wire(data.outer_wire()).ok()?.edges() {
        let edge = topo.edge(oriented.edge()).ok()?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Some(false);
        }
        let &[one, two] = adjacency.faces_for_edge(oriented.edge()) else {
            return Some(false);
        };
        let across = if one == moved { two } else { one };
        let FaceSurface::Plane { normal, .. } = topo.face(across).ok()?.surface() else {
            return Some(false);
        };
        if across == moved {
            return Some(false);
        }
        adjacent.push(across);
        let (from, to) = if oriented.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        let from = topo.vertex(from).ok()?.point();
        let to = topo.vertex(to).ok()?.point();
        sides.push((
            from,
            (to - from).normalize().ok()?,
            normal.normalize().ok()?,
        ));
    }
    for &wire in data.inner_wires() {
        for oriented in topo.wire(wire).ok()?.edges() {
            adjacent.extend(adjacency.faces_for_edge(oriented.edge()).iter().copied());
        }
    }

    let travel = delta.dot(normal);
    let mut corners = Vec::with_capacity(2 * sides.len());
    let mut directions = vec![normal];
    for (index, &(corner, along, plane)) in sides.iter().enumerate() {
        let (_, before, last) = sides[(index + sides.len() - 1) % sides.len()];
        directions.push(along.cross(normal).normalize().ok()?);
        corners.push(corner);
        let line = last.cross(plane);
        let rise = line.dot(normal);
        if rise.abs() >= LEAST_RISE {
            corners.push(corner + line * (travel / rise));
        } else if before.cross(along).length() > tolerance.angular {
            // A corner of the face whose path its neighbours do not say.
            return Some(false);
        }
    }

    let scale = corners.iter().fold(travel.abs(), |most, &corner| {
        most.max((corner - corners[0]).length())
    });
    let reach = corners[0].0.iter().fold(scale, |a, b| a.max(b.abs()));
    let margin = reach.mul_add(1e-12, tolerance.linear);
    for face in solid_faces(topo, solid).ok()? {
        if adjacent.contains(&face) {
            continue;
        }
        let hull = FaceHull::read(topo, face)?;
        if hull.gap(&corners, &directions) <= margin + hull.stated {
            return Some(false);
        }
    }
    Some(true)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere};
    use crate::transform::{rotation_degrees, transform_solid};
    use remus_math::mat::Mat4;

    /// The hull's reach along `along`, from the origin.
    fn reach(hull: &FaceHull, along: Vec3) -> f64 {
        hull.points
            .iter()
            .map(|&point| (point - Point3::new(0.0, 0.0, 0.0)).dot(along))
            .fold(f64::NEG_INFINITY, f64::max)
    }

    /// Every face's hull holds a dense mesh of the face, and is at most a
    /// few per cent larger where the carrier is a plane, cylinder or cone.
    #[test]
    fn a_hull_holds_its_face_and_little_more() {
        let turn =
            rotation_degrees(Vec3::new(0.3, -0.7, 0.5), 37.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
        let mut topo = Topology::new();
        let drilled = {
            let body = make_box(&mut topo, 8.0, 6.0, 5.0).unwrap();
            let tool = make_cylinder(&mut topo, 1.0, 9.0).unwrap();
            let lean = Mat4::translation(4.0, 3.0, -2.0) * Mat4::rotation_x(0.2);
            transform_solid(&mut topo, tool, &lean).unwrap();
            boolean(&mut topo, BooleanOp::Cut, body, tool).unwrap()
        };
        let cone = make_cone(&mut topo, 3.0, 0.0, 4.0).unwrap();
        let ball = make_sphere(&mut topo, 2.0, 16).unwrap();
        for solid in [drilled, cone, ball] {
            transform_solid(&mut topo, solid, &turn).unwrap();
            let (mesh, offsets) =
                crate::tessellate::tessellate_solid_grouped_with_tolerance(&topo, solid, 1e-3, 0.0)
                    .unwrap();
            for (index, face) in solid_faces(&topo, solid).unwrap().into_iter().enumerate() {
                let hull = FaceHull::read(&topo, face).expect("a hull");
                let corners = offsets[index] as usize..offsets[index + 1] as usize;
                let tight = !matches!(topo.face(face).unwrap().surface(), FaceSurface::Sphere(_));
                for step in 0..24 {
                    let (a, b) = (f64::from(step) * 0.7, f64::from(step) * 1.9);
                    let along = Vec3::new(a.cos() * b.sin(), a.sin() * b.sin(), b.cos());
                    let face_reach = mesh.indices[corners.clone()]
                        .iter()
                        .map(|&at| mesh.positions[at as usize] - Point3::new(0.0, 0.0, 0.0))
                        .map(|point| point.dot(along))
                        .fold(f64::NEG_INFINITY, f64::max);
                    let hull_reach = reach(&hull, along);
                    assert!(
                        hull_reach >= face_reach - 1e-9,
                        "face {face:?}: {hull_reach} short of {face_reach}"
                    );
                    if tight {
                        assert!(
                            hull_reach <= face_reach + 0.08,
                            "face {face:?}: {hull_reach} well past {face_reach}"
                        );
                    }
                }
            }
        }
    }

    /// A step raised part of the way is clear of the upper top it stops
    /// below, and not of it when it goes past, whatever the frame.
    #[test]
    fn a_sweep_is_clear_until_it_reaches_a_face() {
        let turn =
            rotation_degrees(Vec3::new(0.3, -0.7, 0.5), 37.0, Point3::new(0.0, 0.0, 0.0)).unwrap();
        for place in [Mat4::identity(), turn] {
            let mut topo = Topology::new();
            let low = make_box(&mut topo, 8.0, 5.0, 2.0).unwrap();
            let high = make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
            let body = boolean(&mut topo, BooleanOp::Fuse, low, high).unwrap();
            crate::heal::unify_faces_checked(&mut topo, body).unwrap();
            transform_solid(&mut topo, body, &place).unwrap();
            let up = place.mul_point(Point3::new(0.0, 0.0, 1.0)) - Point3::new(0.0, 0.0, 0.0);
            let on = place.mul_point(Point3::new(6.0, 2.5, 2.0));
            let lower = solid_faces(&topo, body)
                .unwrap()
                .into_iter()
                .find(|&face| {
                    matches!(
                        remus_check::distance::point_to_face(&topo, on, face),
                        Ok(Some((distance, _))) if distance < 1e-9
                    )
                })
                .expect("the lower top");
            assert!(sweep_is_clear(&topo, body, lower, up * 3.0));
            assert!(!sweep_is_clear(&topo, body, lower, up * 4.0));
            assert!(!sweep_is_clear(&topo, body, lower, up * 5.0));
        }
    }
}
