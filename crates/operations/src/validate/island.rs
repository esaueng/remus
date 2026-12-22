//! Whether a closed component of a solid's outer shell is a separate lump
//! standing in air: the triangle meshes, separation proof and ray parity the
//! multi-region boolean gate and strict validation share.

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;

use super::COMPONENT_OVERLAP_MARGIN_MM;

/// Triangles one component may be meshed into for the disjoint-component
/// narrow phase.
pub const MAX_COMPONENT_TRIANGLES: usize = 100_000;
/// Triangle pairs the disjoint-component narrow phase may test.
pub const MAX_COMPONENT_TRIANGLE_TESTS: usize = 200_000;

/// Trim-honouring triangles of one closed face component (B53): the
/// shared-edge-pool face-set mesher, so a trimmed cone wall meshes its trimmed
/// region rather than its parametric rectangle. `None` when the component
/// cannot be tessellated or exceeds the narrow-phase triangle budget.
pub fn component_triangles(
    topo: &Topology,
    faces: &[FaceId],
    deflection: f64,
) -> Option<Vec<[Point3; 3]>> {
    let mesh = crate::tessellate::tessellate_closed_face_set(topo, faces, deflection).ok()?;
    if mesh.indices.len() / 3 > MAX_COMPONENT_TRIANGLES || mesh.indices.is_empty() {
        return None;
    }
    mesh.indices
        .chunks_exact(3)
        .map(|tri| {
            Some([
                *mesh.positions.get(tri[0] as usize)?,
                *mesh.positions.get(tri[1] as usize)?,
                *mesh.positions.get(tri[2] as usize)?,
            ])
        })
        .collect()
}

/// Per-point ray parity against a closed triangle soup (the generic-direction
/// ray of the boolean gate's `component_encloses_any_point`): entry `k` is true when
/// `points[k]` is enclosed.
pub fn triangles_enclose_points(triangles: &[[Point3; 3]], points: &[Point3]) -> Option<Vec<bool>> {
    let dir = Vec3::new(2.0_f64.sqrt(), 3.0_f64.sqrt(), 5.0_f64.sqrt())
        .normalize()
        .ok()?;
    Some(
        points
            .iter()
            .map(|&point| {
                triangles
                    .iter()
                    .filter(|[a, b, c]| {
                        remus_math::ray_triangle::watertight_ray_triangle_intersect(
                            point, dir, *a, *b, *c,
                        )
                        .is_some_and(|hit| hit.t > 1e-9)
                    })
                    .count()
                    % 2
                    == 1
            })
            .collect(),
    )
}

/// Whether `inner`, one closed component of a solid's outer shell, is a
/// separate lump standing in air: apart from every other closed surface of
/// the solid (`others`: the outer shell's other components and every cavity
/// shell), and enclosed by an even number of them ([`enclosures`]).
///
/// An even count is air (the block and its cavity; or also a hollow piece and
/// its own cavity), an odd one material (a piece buried in a block, or in
/// another piece floating in a cavity).
pub fn stands_in_air(topo: &Topology, inner: &[FaceId], others: &[&[FaceId]]) -> bool {
    enclosures(topo, inner, others).is_some_and(|count| count.is_multiple_of(2))
}

/// Whether every cavity shell of `solid` is proven to lie in the material its
/// outer shell bounds, clear of that shell and of the other cavities: each is
/// apart from all of them and enclosed by exactly one ([`enclosures`]). That
/// one is the outer shell. Were it another cavity, following the chain of
/// enclosing cavities would end at one the outer shell encloses, and the
/// cavities inside that one would be enclosed twice.
///
/// `true` for a solid with no cavity, `false` where nothing is proven.
pub fn cavities_lie_inside(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
) -> Result<bool, crate::OperationsError> {
    let data = topo.solid(solid)?;
    if data.inner_shells().is_empty() {
        return Ok(true);
    }
    let shells = std::iter::once(data.outer_shell())
        .chain(data.inner_shells().iter().copied())
        .map(|shell| Ok(topo.shell(shell)?.faces()))
        .collect::<Result<Vec<_>, crate::OperationsError>>()?;
    Ok((1..shells.len()).all(|cavity| {
        let others: Vec<&[FaceId]> = shells
            .iter()
            .enumerate()
            .filter(|&(k, _)| k != cavity)
            .map(|(_, &faces)| faces)
            .collect();
        enclosures(topo, shells[cavity], &others) == Some(1)
    }))
}

/// How many of the closed surfaces `others` enclose the closed surface
/// `inner`, or `None` unless `inner` is shown apart from every one of them.
///
/// Every surface of `others` whose box meets `inner`'s is meshed, as `inner`
/// is, at a chord error of a two-hundredth of its own box's diagonal (no
/// absolute floor, so the reading is the same at every scale), and the two
/// meshes must lie farther apart than their chord errors together: the
/// surfaces they stand for are then apart, so `inner` lies wholly on one side
/// of each, touching none. A first reading that cannot show this is read once
/// more at a quarter of the chord errors. A vertex of `inner` clear of every
/// mesh by more than its chord error is then read by ray parity against all
/// of them, which counts the surfaces around it. A surface whose box misses
/// `inner`'s cannot enclose it. A mesh that cannot be built, a pair not shown
/// apart, or no clear probe answers `None`.
fn enclosures(topo: &Topology, inner: &[FaceId], others: &[&[FaceId]]) -> Option<usize> {
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    let bounds = |faces: &[FaceId]| {
        crate::measure::conservative_face_set_bounding_box(topo, faces)
            .ok()
            .map(|aabb| (aabb.min, aabb.max))
    };
    let deflection_for = |(min, max): (Point3, Point3)| {
        let diagonal = ((max.x() - min.x()).powi(2)
            + (max.y() - min.y()).powi(2)
            + (max.z() - min.z()).powi(2))
        .sqrt();
        diagonal / 200.0
    };
    let meets = |a: (Point3, Point3), b: (Point3, Point3)| {
        a.0.x() <= b.1.x() + eps
            && a.1.x() + eps >= b.0.x()
            && a.0.y() <= b.1.y() + eps
            && a.1.y() + eps >= b.0.y()
            && a.0.z() <= b.1.z() + eps
            && a.1.z() + eps >= b.0.z()
    };
    let inner_box = bounds(inner)?;
    let mut near: Vec<(&[FaceId], (Point3, Point3))> = Vec::new();
    for &other in others {
        let other_box = bounds(other)?;
        if meets(other_box, inner_box) {
            near.push((other, other_box));
        }
    }
    let usable = |d: f64| d.is_finite() && d > 0.0;
    let inner_base = deflection_for(inner_box);
    if !usable(inner_base) || near.iter().any(|&(_, b)| !usable(deflection_for(b))) {
        return None;
    }
    'levels: for refinement in [1.0, 4.0] {
        let inner_deflection = inner_base / refinement;
        let inner_triangles = component_triangles(topo, inner, inner_deflection)?;
        let mut surfaces: Vec<(Vec<[Point3; 3]>, f64)> = Vec::with_capacity(near.len());
        for &(faces, faces_box) in &near {
            let deflection = deflection_for(faces_box) / refinement;
            let triangles = component_triangles(topo, faces, deflection)?;
            if !meshes_apart(
                &inner_triangles,
                &triangles,
                inner_deflection + deflection + eps,
            ) {
                continue 'levels;
            }
            surfaces.push((triangles, deflection));
        }
        let clear_of = |p: Point3, triangles: &[[Point3; 3]], reach: f64| {
            triangles.iter().all(|&[a, b, c]| {
                (crate::triangle_intersection::closest_point_on_triangle(p, a, b, c) - p).length()
                    > reach + eps
            })
        };
        // Any vertex of `inner` will do once it is clear: `inner` lies apart
        // from every surface read here, so all of it is in one region.
        let probe = component_vertices(topo, inner).into_iter().find(|&p| {
            surfaces
                .iter()
                .all(|(mesh, deflection)| clear_of(p, mesh, *deflection))
        })?;
        let mut enclosures = 0usize;
        for (mesh, _) in &surfaces {
            match triangles_enclose_points(mesh, &[probe]).as_deref() {
                Some([true]) => enclosures += 1,
                Some([false]) => {}
                _ => return None,
            }
        }
        return Some(enclosures);
    }
    None
}

/// The vertices of the outer wires of `faces`, in wire order.
fn component_vertices(topo: &Topology, faces: &[FaceId]) -> Vec<Point3> {
    let mut points = Vec::new();
    for &fid in faces {
        let Ok(face) = topo.face(fid) else { continue };
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            continue;
        };
        for oe in wire.edges() {
            if let Ok(v) = topo.edge(oe.edge()).and_then(|e| topo.vertex(e.start())) {
                points.push(v.point());
            }
        }
    }
    points
}

/// Whether two triangle meshes lie farther apart than `clearance`: every
/// pair of triangles whose boxes, grown by it, meet is checked by the least
/// distance between them (vertex to triangle both ways, edge to edge), and a
/// crossing pair is never apart. Past the triangle-test budget, `false`.
fn meshes_apart(a: &[[Point3; 3]], b: &[[Point3; 3]], clearance: f64) -> bool {
    use remus_math::aabb::Aabb3;
    let boxed: Vec<(usize, Aabb3)> = b
        .iter()
        .enumerate()
        .map(|(i, t)| (i, Aabb3::from_points(*t)))
        .collect();
    let tree = remus_math::bvh::Bvh::build(&boxed);
    let mut hits = Vec::new();
    let mut tests = 0usize;
    // A gap that is NaN is never past the clearance.
    let not_beyond =
        |gap: f64, clearance: f64| gap.partial_cmp(&clearance) != Some(std::cmp::Ordering::Greater);
    for &ta in a {
        tree.query_overlap_into(&Aabb3::from_points(ta).expanded(clearance), &mut hits);
        for &i in &hits {
            tests += 1;
            if tests > MAX_COMPONENT_TRIANGLE_TESTS {
                return false;
            }
            let tb = b[i];
            if crate::triangle_intersection::triangles_cross(ta, tb, 0.0, 0.0) {
                return false;
            }
            let vertex_gap = |p: Point3, [x, y, z]: [Point3; 3]| {
                (crate::triangle_intersection::closest_point_on_triangle(p, x, y, z) - p).length()
            };
            let near_vertex = ta.iter().any(|&p| not_beyond(vertex_gap(p, tb), clearance))
                || tb.iter().any(|&p| not_beyond(vertex_gap(p, ta), clearance));
            let near_edges = (0..3).any(|j| {
                (0..3).any(|k| {
                    let (d, _, _) = remus_geometry::extrema::segment_segment_distance(
                        ta[j],
                        ta[(j + 1) % 3],
                        tb[k],
                        tb[(k + 1) % 3],
                    );
                    not_beyond(d, clearance)
                })
            });
            if near_vertex || near_edges {
                return false;
            }
        }
    }
    true
}
