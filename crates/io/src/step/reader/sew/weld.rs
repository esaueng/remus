// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Match endpoint copies, qualify a single shell and append shared topology.

use std::collections::HashMap;

use remus_math::aabb::Aabb3;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::transaction::run_append_only;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::{IoError, Polygon, invalid};

pub(super) fn assemble(
    polygons: &[Polygon],
    tolerance: f64,
    topo: &mut Topology,
) -> Result<SolidId, IoError> {
    let (points, mut rings) = weld(polygons, tolerance)?;
    orient(&mut rings, &points)?;
    // Disjoint coplanar walls (for example either side of a notch)
    // cannot be separated by their supporting planes.
    let mut bounds = Vec::with_capacity(rings.len());
    for ring in &rings {
        let bbox = Aabb3::try_from_points(ring.iter().map(|&v| points[v]))
            .ok_or_else(|| invalid("empty boundary"))?;
        bounds.push(bbox.expanded(Tolerance::new().linear));
    }
    for (i, a) in polygons.iter().enumerate() {
        for (j, b) in polygons.iter().enumerate().take(i) {
            if bounds[i].intersects(bounds[j])
                && !separated(a, &rings[i], &rings[j], &points)
                && !separated(b, &rings[j], &rings[i], &points)
            {
                return Err(invalid("cannot exclude overlapping faces"));
            }
        }
    }
    run_append_only(topo, |topo| build(topo, polygons, &points, &rings)).map(|(id, _)| id)
}

fn within(a: Point3, b: Point3, tolerance: f64) -> bool {
    let v = a - b;
    v.x().hypot(v.y()).hypot(v.z()) <= tolerance
}

// Each copy must see exactly the same triple, including itself. In
// particular A~B and B~C do not authorize A~C. The three distinct faces
// and the two-use edge check below force a single cycle at every vertex.
fn weld(polygons: &[Polygon], tolerance: f64) -> Result<(Vec<Point3>, Vec<Vec<usize>>), IoError> {
    let corners: Vec<_> = polygons
        .iter()
        .enumerate()
        .flat_map(|(i, polygon)| polygon.points.iter().map(move |&p| (i, p)))
        .collect();
    let mut points = Vec::new();
    let mut rings = vec![Vec::new(); polygons.len()];
    let mut owners = vec![None; corners.len()];
    for (i, &(face, p)) in corners.iter().enumerate() {
        let mut matches = corners
            .iter()
            .enumerate()
            .filter_map(|(j, &(_, q))| within(p, q, tolerance).then_some(j));
        let (Some(a), Some(b), Some(c), None) = (
            matches.next(),
            matches.next(),
            matches.next(),
            matches.next(),
        ) else {
            return Err(invalid("open or ambiguous corner"));
        };
        let group = [a, b, c];
        let id = if let Some(id) = owners[i] {
            if group.iter().any(|&j| owners[j] != Some(id)) {
                return Err(invalid("inconsistent corner matches"));
            }
            id
        } else {
            if group.iter().any(|&j| owners[j].is_some()) {
                return Err(invalid("overlapping corner matches"));
            }
            let [x, y, z] = group.map(|j| corners[j].0);
            if x == y || x == z || y == z {
                return Err(invalid("collapsed face boundary"));
            }
            let planes = [x, y, z].map(|j| &polygons[j]);
            let point = intersect(planes, p)?;
            let id = points.len();
            for j in group {
                if !within(point, corners[j].1, tolerance) {
                    return Err(invalid("corner displacement exceeds sewing tolerance"));
                }
                owners[j] = Some(id);
            }
            points.push(point);
            id
        };
        rings[face].push(id);
    }
    Ok((points, rings))
}

// Solve for a displacement from one trim endpoint, retaining the authored
// planes. A representative point picked from a cell can warp a quadrilateral.
fn intersect(planes: [&Polygon; 3], p: Point3) -> Result<Point3, IoError> {
    let [a, b, c] = planes.map(|plane| plane.normal);
    let det = a.dot(b.cross(c));
    if !det.is_finite() || det.abs() <= Tolerance::new().angular {
        return Err(invalid("dependent corner planes"));
    }
    let [u, v, w] = planes.map(|plane| plane.offset(p));
    let point = p - (b.cross(c) * u + c.cross(a) * v + a.cross(b) * w) * det.recip();
    if planes.iter().any(|plane| {
        let miss = plane.offset(point);
        !miss.is_finite() || miss.abs() > Tolerance::new().linear
    }) {
        return Err(invalid("unresolved plane intersection"));
    }
    Ok(point)
}

// A supporting plane separating the other face except at the common
// boundary rules out a crossing. Decline undecided pairs conservatively.
fn separated(plane: &Polygon, own: &[usize], other: &[usize], points: &[Point3]) -> bool {
    let mut sign = None;
    let mut shared = 0;
    for &v in other {
        if own.contains(&v) {
            shared += 1;
            continue;
        }
        let offset = plane.offset(points[v]);
        if !offset.is_finite()
            || offset.abs() <= Tolerance::new().linear
            || sign.is_some_and(|s| s != offset.is_sign_positive())
        {
            return false;
        }
        sign = Some(offset.is_sign_positive());
    }
    shared <= 2 && sign.is_some()
}

fn segments(ring: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    ring.iter()
        .copied()
        .zip(ring.iter().copied().cycle().skip(1))
}

fn area_vector(ring: &[usize], points: &[Point3]) -> Vec3 {
    let origin = points[ring[0]];
    segments(ring).fold(Vec3::new(0., 0., 0.), |sum, (a, b)| {
        sum + (points[a] - origin).cross(points[b] - origin)
    })
}

fn orient(rings: &mut [Vec<usize>], points: &[Point3]) -> Result<(), IoError> {
    let mut uses = HashMap::new();
    for (face, ring) in rings.iter().enumerate() {
        for (a, b) in segments(ring) {
            uses.entry((a.min(b), a.max(b)))
                .or_insert_with(Vec::new)
                .push((face, a < b));
        }
    }
    let mut neighbors = vec![Vec::new(); rings.len()];
    for pair in uses.values() {
        let &[(i, a), (j, b)] = pair.as_slice() else {
            return Err(invalid("open or non-manifold edge"));
        };
        neighbors[i].push((j, a == b));
        neighbors[j].push((i, a == b));
    }
    let mut flips = vec![None; rings.len()];
    let mut stack = vec![(0, false)];
    while let Some((i, flip)) = stack.pop() {
        if let Some(previous) = flips[i] {
            if previous != flip {
                return Err(invalid("non-orientable shell"));
            }
            continue;
        }
        flips[i] = Some(flip);
        for &(j, same) in &neighbors[i] {
            stack.push((j, flip ^ same));
        }
    }

    // Six times the signed volume about a local origin. The area sum is
    // signed too, so this works for concave caps.
    let mut volume = 0.;
    for (ring, flip) in rings.iter_mut().zip(flips) {
        if flip.ok_or_else(|| invalid("disconnected shells"))? {
            ring.reverse();
        }
        volume += area_vector(ring, points).dot(points[ring[0]] - points[0]);
    }
    if !volume.is_finite() || volume.abs() <= Tolerance::new().linear.powi(3) {
        return Err(invalid("degenerate shell"));
    }
    if volume < 0. {
        for ring in rings {
            ring.reverse();
        }
    }
    Ok(())
}

fn build(
    topo: &mut Topology,
    polygons: &[Polygon],
    points: &[Point3],
    rings: &[Vec<usize>],
) -> Result<SolidId, IoError> {
    let vertices: Vec<_> = points
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, Tolerance::new().linear)))
        .collect();
    let mut edges = HashMap::new();
    let mut faces = Vec::new();
    for (polygon, ring) in polygons.iter().zip(rings) {
        let mut boundary = Vec::new();
        for (a, b) in segments(ring) {
            let key = (a.min(b), a.max(b));
            let edge = *edges.entry(key).or_insert_with(|| {
                topo.add_edge(Edge::new(vertices[key.0], vertices[key.1], EdgeCurve::Line))
            });
            boundary.push(OrientedEdge::new(edge, a < b));
        }
        let wire = topo.add_wire(Wire::new(boundary, true)?);
        let alignment = area_vector(ring, points).dot(polygon.normal);
        if !alignment.is_finite() || alignment.abs() <= Tolerance::new().linear.powi(2) {
            return Err(invalid("degenerate planar face"));
        }
        let sense = alignment.signum();
        let surface = FaceSurface::Plane {
            normal: polygon.normal * sense,
            d: polygon.d * sense,
        };
        faces.push(topo.add_face(Face::new(wire, vec![], surface)));
    }
    let solid = remus_operations::sew::make_solid_from_shared_faces(topo, &faces)?;
    if !remus_operations::validate::validate_solid(topo, solid)?.is_valid() {
        return Err(invalid("sewn solid failed validation"));
    }
    Ok(solid)
}
