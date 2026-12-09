//! The cavity skin of a closed hollow must not pass through itself (B369).
//!
//! Each inner face is the offset of one source face, placed from the miter
//! positions of its own vertices; nothing in that construction knows about
//! the other inner faces. Two pockets that face each other across a web
//! thinner than twice the thickness (a pocket from the top whose floor sits
//! 0.5 above the roof of a pocket from the bottom, shelled at 0.4) give two
//! widened pocket skins that pass through each other: the top pocket's floor
//! cuts the bottom pocket's wall, and the bottom pocket's roof the top
//! pocket's wall. Every face is well formed, every edge pairs up and the
//! cavity component is closed, so strict validation (per face and per
//! component) accepts the body, which then counts the overlap of the two
//! widened pockets twice.
//!
//! The check meshes the inner faces that could meet and looks for a mesh
//! edge of one that pierces a triangle of the other. Only pairs that share
//! no vertex are compared (neighbours meet along their common edges by
//! construction, and a fold between neighbours is the strict validator's to
//! report). A pair is meshed only when its conservative face boxes touch
//! and its carriers do not already keep it apart (parallel distinct planes,
//! cylinders on parallel axes with disjoint or nested sections, a plane
//! clear of a cylinder it runs along, or a planar face across a cylinder's
//! axis lying wholly inside it), so an ordinary hollow (a box, a pocketed
//! block or cylinder) meshes nothing here.
//!
//! A piercing counts only when it is a crossing, not a contact: both ends of
//! the piercing edge lie off the triangle's plane by more than `eps`, and the
//! piercing point lies more than `eps` inside the pierced face's own mesh
//! boundary. Two skins that touch (pocket floor and roof coplanar at exactly
//! half the web, or a floor resting on the rim of a wall) therefore pass.
//! The meshes are chordal, so a crossing shallower than the chord error can
//! go unseen, and two curved skins closer than twice the deflection could be
//! read as crossing; the deflection is a small fraction of both the body and
//! the thickness to keep that band narrow.

use remus_math::aabb::Aabb3;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

/// One inner face's mesh: triangles and the face's own boundary segments.
struct FaceMesh {
    tris: Vec<[Point3; 3]>,
    boundary: Vec<(Point3, Point3)>,
}

/// Refuse a cavity skin two of whose faces cross each other.
///
/// `cavity` is the generated inner skin; `thickness` sets the meshing
/// deflection together with the skin's extent.
pub(super) fn refuse_crossing_cavity_faces(
    topo: &Topology,
    cavity: &[FaceId],
    thickness: f64,
) -> Result<(), crate::OperationsError> {
    if cavity.len() < 2 {
        return Ok(());
    }
    // The skin arrives in hash order; walk it by index so the first crossing
    // found, and the point the refusal names, are the same on every run.
    let mut cavity = cavity.to_vec();
    cavity.compact_sort_unstable_by_key(|f| f.index());
    let cavity = cavity.as_slice();

    let mut boxes: Vec<Aabb3> = Vec::with_capacity(cavity.len());
    let mut vertices: Vec<DetHashSet<usize>> = Vec::with_capacity(cavity.len());
    for &fid in cavity {
        boxes.push(crate::measure::face_bounding_box(topo, fid)?);
        let face = topo.face(fid)?;
        let mut set = DetHashSet::default();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                let edge = topo.edge(oe.edge())?;
                set.insert(edge.start().index());
                set.insert(edge.end().index());
            }
        }
        vertices.push(set);
    }

    let mut skin_box = boxes[0];
    for b in &boxes[1..] {
        skin_box = skin_box.union(*b);
    }
    let diag = (skin_box.max - skin_box.min).length();
    let tol = Tolerance::new();
    // The inner vertices carry the miter grid's rounding (B367) and the
    // arithmetic of the placement; a contact is a contact within many times
    // that, at every scale.
    let eps = 16.0 * tol.linear.max(tol.relative * diag);
    let deflection = (diag * 1e-4).min(thickness * 0.05).max(4.0 * eps);

    let mut meshes: DetHashMap<usize, FaceMesh> = DetHashMap::default();
    for i in 0..cavity.len() {
        for j in (i + 1)..cavity.len() {
            if !boxes_touch(&boxes[i], &boxes[j], eps)
                || !vertices[i].is_disjoint(&vertices[j])
                || carriers_apart(topo, cavity[i], cavity[j], eps)?
            {
                continue;
            }
            for k in [i, j] {
                if let std::collections::hash_map::Entry::Vacant(slot) = meshes.entry(k) {
                    slot.insert(face_mesh(topo, cavity[k], deflection)?);
                }
            }
            let (Some(a), Some(b)) = (meshes.get(&i), meshes.get(&j)) else {
                continue;
            };
            if let Some(p) = meshes_cross(a, &boxes[j], b, &boxes[i], eps) {
                return Err(super::unsupported(format!(
                    "the shelled body's cavity skin crosses itself: two inner faces that share \
                     no edge pass through each other near ({:.6}, {:.6}, {:.6}), so the cavity \
                     would count the region between them twice; two walls of the source closer \
                     than twice the thickness meet inside the cavity",
                    p.x(),
                    p.y(),
                    p.z()
                )));
            }
        }
    }
    Ok(())
}

/// Directions closer than this are parallel for the carrier certificates.
const PARALLEL: f64 = 1e-12;

/// Whether the two faces' carriers alone keep them more than `eps` apart,
/// so the pair needs no meshing: parallel distinct planes, cylinders on
/// parallel axes whose sections are disjoint or nested, a plane parallel to
/// a cylinder's axis and clear of it, or a planar face across a cylinder's
/// axis lying wholly inside it (a pocket's floor inside the hollow's wall).
fn carriers_apart(
    topo: &Topology,
    a: FaceId,
    b: FaceId,
    eps: f64,
) -> Result<bool, crate::OperationsError> {
    let (sa, sb) = (topo.face(a)?.surface(), topo.face(b)?.surface());
    if let (Some((n1, d1)), Some((n2, d2))) = (plane(sa), plane(sb)) {
        return Ok(n1.cross(n2).length() <= PARALLEL
            && (if n1.dot(n2) > 0.0 { d1 - d2 } else { d1 + d2 }).abs() > eps);
    }
    if let (Some(c1), Some(c2)) = (cylinder(sa), cylinder(sb)) {
        let d = axis_distance(c1, c2.origin());
        let (small, large) = (c1.radius().min(c2.radius()), c1.radius().max(c2.radius()));
        return Ok(c1.axis().cross(c2.axis()).length() <= PARALLEL
            && (d > c1.radius() + c2.radius() + eps || d + small < large - eps));
    }
    if let (Some((normal, d)), Some(c)) = (plane(sa), cylinder(sb)) {
        return plane_face_clear_of_cylinder(topo, a, normal, d, c, eps);
    }
    if let (Some(c), Some((normal, d))) = (cylinder(sa), plane(sb)) {
        return plane_face_clear_of_cylinder(topo, b, normal, d, c, eps);
    }
    Ok(false)
}

/// The plane `normal · p = d` a planar carrier lies in.
fn plane(surface: &FaceSurface) -> Option<(Vec3, f64)> {
    match surface {
        FaceSurface::Plane { normal, d } => Some((*normal, *d)),
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

fn cylinder(surface: &FaceSurface) -> Option<&CylindricalSurface> {
    match surface {
        FaceSurface::Cylinder(c) => Some(c),
        FaceSurface::Plane { .. }
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

/// Distance from `p` to the axis of `c`.
fn axis_distance(c: &CylindricalSurface, p: Point3) -> f64 {
    let w = p - c.origin();
    (w - c.axis() * w.dot(c.axis())).length()
}

fn plane_face_clear_of_cylinder(
    topo: &Topology,
    face: FaceId,
    normal: Vec3,
    d: f64,
    c: &CylindricalSurface,
    eps: f64,
) -> Result<bool, crate::OperationsError> {
    if normal.dot(c.axis()).abs() <= PARALLEL {
        let o = c.origin();
        let w = Vec3::new(o.x(), o.y(), o.z());
        return Ok((normal.dot(w) - d).abs() > c.radius() + eps);
    }
    if normal.cross(c.axis()).length() > PARALLEL {
        return Ok(false);
    }
    // Across the axis: the face is inside the cylinder when its outer
    // boundary is, the farthest point of a planar region from a line
    // perpendicular to it lying on that boundary. Bound each edge from
    // above: a line by its ends, an arc by its whole circle.
    let mut reach: f64 = 0.0;
    for oe in topo.wire(topo.face(face)?.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        let far = match edge.curve() {
            EdgeCurve::Line => axis_distance(c, topo.vertex(edge.start())?.point())
                .max(axis_distance(c, topo.vertex(edge.end())?.point())),
            EdgeCurve::Circle(circle) if circle.normal().cross(c.axis()).length() <= PARALLEL => {
                axis_distance(c, circle.center()) + circle.radius()
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        };
        reach = reach.max(far);
    }
    Ok(reach < c.radius() - eps)
}

fn boxes_touch(a: &Aabb3, b: &Aabb3, eps: f64) -> bool {
    a.min.x() <= b.max.x() + eps
        && b.min.x() <= a.max.x() + eps
        && a.min.y() <= b.max.y() + eps
        && b.min.y() <= a.max.y() + eps
        && a.min.z() <= b.max.z() + eps
        && b.min.z() <= a.max.z() + eps
}

fn tri_box(t: &[Point3; 3]) -> Aabb3 {
    Aabb3::from_points(t.iter().copied())
}

fn face_mesh(
    topo: &Topology,
    face: FaceId,
    deflection: f64,
) -> Result<FaceMesh, crate::OperationsError> {
    // A face the check cannot mesh is a skin whose separation is unproven:
    // refused in the shell's own terms rather than as a meshing error.
    let mesh = crate::tessellate::tessellate_face_for_measurement(topo, face, deflection)
        .map_err(|error| {
            super::unsupported(format!(
                "inner face {} could not be meshed to check that the cavity skin does not                  cross itself: {error}",
                face.index()
            ))
        })?;
    let mut tris = Vec::with_capacity(mesh.indices.len() / 3);
    let mut uses: DetHashMap<(u32, u32), usize> = DetHashMap::default();
    for tri in mesh.indices.chunks_exact(3) {
        tris.push([
            mesh.positions[tri[0] as usize],
            mesh.positions[tri[1] as usize],
            mesh.positions[tri[2] as usize],
        ]);
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let boundary: Vec<(Point3, Point3)> = uses
        .into_iter()
        .filter(|&(_, n)| n == 1)
        .map(|((a, b), _)| (mesh.positions[a as usize], mesh.positions[b as usize]))
        .collect();
    Ok(FaceMesh { tris, boundary })
}

/// A point where an edge of one mesh pierces a triangle of the other away
/// from that face's boundary, if any.
fn meshes_cross(
    a: &FaceMesh,
    b_box: &Aabb3,
    b: &FaceMesh,
    a_box: &Aabb3,
    eps: f64,
) -> Option<Point3> {
    let near = |mesh: &FaceMesh, other: &Aabb3| -> Vec<([Point3; 3], Aabb3)> {
        mesh.tris
            .iter()
            .map(|t| (*t, tri_box(t)))
            .filter(|(_, bx)| boxes_touch(bx, other, eps))
            .collect()
    };
    let a_near = near(a, b_box);
    if a_near.is_empty() {
        return None;
    }
    let b_near = near(b, a_box);
    for (ta, ba) in &a_near {
        for (tb, bb) in &b_near {
            if !boxes_touch(ba, bb, eps) {
                continue;
            }
            for (edges, host, host_mesh) in [(ta, tb, b), (tb, ta, a)] {
                for k in 0..3 {
                    if let Some(p) = pierce(edges[k], edges[(k + 1) % 3], host, eps)
                        && clear_of_boundary(p, &host_mesh.boundary, eps)
                    {
                        return Some(p);
                    }
                }
            }
        }
    }
    None
}

/// Where the segment `p q` crosses the triangle `t`, both ends more than
/// `eps` off its plane on opposite sides and the crossing inside it or
/// within `eps` of it.
fn pierce(p: Point3, q: Point3, t: &[Point3; 3], eps: f64) -> Option<Point3> {
    let n = (t[1] - t[0]).cross(t[2] - t[0]).normalize().ok()?;
    let dp = n.dot(p - t[0]);
    let dq = n.dot(q - t[0]);
    if !((dp > eps && dq < -eps) || (dp < -eps && dq > eps)) {
        return None;
    }
    let x = p + (q - p) * (dp / (dp - dq));
    let inside = (0..3).all(|k| (t[(k + 1) % 3] - t[k]).cross(x - t[k]).dot(n) >= 0.0);
    // Outside the triangle, `x` must lie within `eps` of one of its sides: a
    // per-side slack would admit points far past a sliver's sharp corner.
    if inside || (0..3).any(|k| segment_distance(x, t[k], t[(k + 1) % 3]) <= eps) {
        Some(x)
    } else {
        None
    }
}

fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let s = if len2 > 0.0 {
        ((p - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + ab * s)).length()
}

/// Whether `p` lies farther than `eps` from every boundary segment.
fn clear_of_boundary(p: Point3, boundary: &[(Point3, Point3)], eps: f64) -> bool {
    boundary
        .iter()
        .all(|&(a, b)| segment_distance(p, a, b) > eps)
}
