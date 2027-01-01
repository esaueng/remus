//! Solids from faces that bound everything they touch.

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};

use super::CloseRefusal;
use super::soup::{LINEAR, Soup};
use super::work::Work;
use crate::measure::{conservative_face_set_bounding_box, faces_signed_volume};
use crate::tessellate::tessellate_solid_grouped_with_tolerance;
use crate::triangle_intersection::triangles_cross;
use crate::validate::island::{component_triangles, triangles_enclose_points};
use crate::validate::{Severity, validate_solid};

/// Gauss order the sign of a volume is read with.
const SIGN_ORDER: usize = 5;

/// The diagonal of a shell over the deflection it is meshed with to tell
/// what lies in it.
const DEFLECTIONS: f64 = 500.0;

/// Corners of a shell asked whether they lie in another.
const PROBES: usize = 7;

/// Turn the faces of each component the same way out, as the first of them
/// lies. Returns, for each component, whether every edge of it then runs
/// both ways, once each.
pub(super) fn orient(soup: &mut Soup, components: &[Vec<usize>]) -> Vec<bool> {
    let mut uses: Vec<Vec<(usize, bool)>> = vec![Vec::new(); soup.strands.len()];
    for (index, patch) in soup.patches.iter().enumerate() {
        for used in patch.loops.iter().flatten() {
            uses[used.strand].push((index, used.forward));
        }
    }
    let mut seen = vec![false; soup.patches.len()];
    components
        .iter()
        .map(|members| {
            let mut closed = true;
            let mut reached = vec![members[0]];
            seen[members[0]] = true;
            let mut next = 0;
            while let Some(&patch) = reached.get(next) {
                next += 1;
                let reversed = soup.patches[patch].reversed;
                let strands: Vec<(usize, bool)> = soup.patches[patch]
                    .loops
                    .iter()
                    .flatten()
                    .map(|used| (used.strand, used.forward))
                    .collect();
                for (strand, forward) in strands {
                    let [(a, a_forward), (b, b_forward)] = uses[strand][..] else {
                        closed = false;
                        continue;
                    };
                    let (other, other_forward) = if (a, a_forward) == (patch, forward) {
                        (b, b_forward)
                    } else {
                        (a, a_forward)
                    };
                    let runs = forward != reversed;
                    if !seen[other] {
                        seen[other] = true;
                        soup.patches[other].reversed = other_forward == runs;
                        reached.push(other);
                    } else if (other_forward != soup.patches[other].reversed) == runs {
                        closed = false;
                    }
                }
            }
            closed
        })
        .collect()
}

/// A closed shell, and what it holds apart from the rest.
struct Skin {
    faces: Vec<FaceId>,
    /// Those that were made to cover an opening.
    covers: Vec<FaceId>,
    /// What it encloses when its faces look outward.
    volume: f64,
}

/// One solid for each closed component that no other holds, less those it
/// holds directly. Their faces go to `sources`, each with the one it was read
/// from.
pub(super) fn solids(
    topo: &mut Topology,
    soup: &Soup,
    closed: &[&Vec<usize>],
    work: &mut Work,
    sources: &mut Vec<(FaceId, FaceId)>,
) -> Result<Vec<SolidId>, CloseRefusal> {
    let mut skins = Vec::with_capacity(closed.len());
    for members in closed {
        let faces = soup.build(topo, members)?;
        let diagonal = diagonal(topo, &faces)?;
        let volume =
            signed_volume(topo, &faces, diagonal).ok_or_else(|| CloseRefusal::Unsound {
                reason: "what the joined faces enclose cannot be measured".into(),
            })?;
        if volume.abs() <= (diagonal.powi(3) * 1e-12).max(1e-12) {
            return Err(CloseRefusal::NoVolume);
        }
        if volume < 0.0 {
            turn(topo, &faces)?;
        }
        let mut covers = Vec::new();
        for (&patch, &face) in members.iter().zip(&faces) {
            match soup.patches[patch].source {
                Some(source) => sources.push((face, source)),
                None => covers.push(face),
            }
        }
        skins.push(Skin {
            faces,
            covers,
            volume: volume.abs(),
        });
    }
    let around = nesting(topo, &skins, work)?;
    // What each holds with nothing between them.
    let mut held: Vec<Vec<usize>> = vec![Vec::new(); skins.len()];
    for (inner, holders) in around.iter().enumerate() {
        for &holder in holders {
            if holders.len() == around[holder].len() + 1 {
                held[holder].push(inner);
            }
        }
    }
    let mut solids = Vec::new();
    for (index, skin) in skins.iter().enumerate() {
        if around[index].len() % 2 == 1 {
            continue;
        }
        let mut voids = Vec::new();
        for &inner in &held[index] {
            turn(topo, &skins[inner].faces)?;
            voids.push(shell(topo, &skins[inner].faces)?);
        }
        let outer = shell(topo, &skin.faces)?;
        let solid = topo.add_solid(Solid::new(outer, voids));
        let report = validate_solid(topo, solid)?;
        if let Some(issue) = report
            .issues
            .iter()
            .find(|issue| issue.severity == Severity::Error)
        {
            return Err(CloseRefusal::Unsound {
                reason: issue.description.clone(),
            });
        }
        solids.push(solid);
    }
    let covers: Vec<FaceId> = skins.iter().flat_map(|skin| skin.covers.clone()).collect();
    if !covers.is_empty() && !covers_are_clear(topo, &solids, &covers, work)? {
        return Err(CloseRefusal::OpeningNotCovered {
            reason: "its cover would run through another face".into(),
        });
    }
    Ok(solids)
}

/// Whether the faces made to cover openings meet the others only along
/// their edges. Something may stand in an opening.
fn covers_are_clear(
    topo: &Topology,
    solids: &[SolidId],
    covers: &[FaceId],
    work: &mut Work,
) -> Result<bool, CloseRefusal> {
    struct Facet {
        corners: [Point3; 3],
        is_cover: bool,
        /// How far it may stand off its face.
        off: f64,
        face: FaceId,
    }
    let mut facets: Vec<Facet> = Vec::new();
    for &solid in solids {
        let faces = solid_faces(topo, solid).map_err(crate::OperationsError::Topology)?;
        let deflection = diagonal(topo, &faces)? / DEFLECTIONS;
        let (mesh, offsets) =
            tessellate_solid_grouped_with_tolerance(topo, solid, deflection, DEFAULT_ANGULAR_TOL)?;
        for (&face, range) in faces.iter().zip(offsets.windows(2)) {
            let is_planar = topo
                .face(face)
                .map_err(crate::OperationsError::Topology)?
                .surface()
                .is_planar();
            let off = if is_planar { 10.0 * LINEAR } else { deflection };
            for corners in mesh.indices[range[0] as usize..range[1] as usize].chunks_exact(3) {
                facets.push(Facet {
                    corners: [corners[0], corners[1], corners[2]]
                        .map(|index| mesh.positions[index as usize]),
                    is_cover: covers.contains(&face),
                    off,
                    face,
                });
            }
        }
    }
    let boxes: Vec<(usize, Aabb3)> = facets
        .iter()
        .enumerate()
        .map(|(index, facet)| (index, Aabb3::from_points(facet.corners).expanded(facet.off)))
        .collect();
    work.allow(facets.len());
    let tree = Bvh::build(&boxes);
    let mut near = Vec::new();
    for facet in facets.iter().filter(|facet| facet.is_cover) {
        near.clear();
        tree.query_overlap_into(
            &Aabb3::from_points(facet.corners).expanded(facet.off),
            &mut near,
        );
        work.take(near.len())?;
        for other in near.iter().map(|&index| &facets[index]) {
            if other.face == facet.face {
                continue;
            }
            let off = facet.off + other.off;
            if triangles_cross(facet.corners, other.corners, off, off)
                || lies_in(other.corners, facet.corners, off)
                || lies_in(facet.corners, other.corners, off)
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether the middle of `a` lies in `b`, and `a` along it.
fn lies_in(a: [Point3; 3], b: [Point3; 3], off: f64) -> bool {
    let normal = (b[1] - b[0]).cross(b[2] - b[0]);
    let doubled = normal.length();
    if doubled <= 0.0 {
        return false;
    }
    let normal = normal * doubled.recip();
    if a.iter()
        .any(|&corner| (corner - b[0]).dot(normal).abs() > off)
    {
        return false;
    }
    let middle = a[0] + ((a[1] - a[0]) + (a[2] - a[0])) * (1.0 / 3.0);
    (0..3).all(|index| {
        let along = b[(index + 1) % 3] - b[index];
        normal.cross(along).dot(middle - b[index]) > off * along.length()
    })
}

fn shell(topo: &mut Topology, faces: &[FaceId]) -> Result<ShellId, CloseRefusal> {
    let shell = Shell::new(faces.to_vec()).map_err(crate::OperationsError::Topology)?;
    Ok(topo.add_shell(shell))
}

fn turn(topo: &mut Topology, faces: &[FaceId]) -> Result<(), CloseRefusal> {
    for &face in faces {
        topo.face_mut(face)
            .map_err(crate::OperationsError::Topology)?
            .compose_orientation(true);
    }
    Ok(())
}

fn diagonal(topo: &Topology, faces: &[FaceId]) -> Result<f64, CloseRefusal> {
    let bounds = conservative_face_set_bounding_box(topo, faces)?;
    Ok((bounds.max - bounds.min).length())
}

/// What `faces` enclose, negative where they look inward.
fn signed_volume(topo: &Topology, faces: &[FaceId], diagonal: f64) -> Option<f64> {
    faces_signed_volume(topo, faces, SIGN_ORDER)
        .filter(|volume| volume.is_finite())
        .or_else(|| {
            let triangles = component_triangles(topo, faces, diagonal / DEFLECTIONS)?;
            let about = triangles.first()?[0];
            let six: f64 = triangles
                .iter()
                .map(|&[a, b, c]| (a - about).dot((b - about).cross(c - about)))
                .sum();
            Some(six / 6.0)
        })
}

/// For each shell, those it lies in.
///
/// Only shells whose boxes say so are held against each other.
fn nesting(
    topo: &Topology,
    skins: &[Skin],
    work: &mut Work,
) -> Result<Vec<Vec<usize>>, CloseRefusal> {
    let mut around = vec![Vec::new(); skins.len()];
    if skins.len() < 2 {
        return Ok(around);
    }
    let boxes = skins
        .iter()
        .map(|skin| conservative_face_set_bounding_box(topo, &skin.faces))
        .collect::<Result<Vec<_>, _>>()?;
    let mut order: Vec<usize> = (0..skins.len()).collect();
    order.compact_sort_by(|&a, &b| skins[b].volume.total_cmp(&skins[a].volume));
    let mut meshes: Vec<Option<Vec<[Point3; 3]>>> = vec![None; skins.len()];
    // By their places in the order.
    let placed: Vec<(usize, Aabb3)> = order.iter().map(|&skin| boxes[skin]).enumerate().collect();
    let tree = Bvh::build(&placed);
    let mut near = Vec::new();
    for (place, &outer) in order.iter().enumerate() {
        near.clear();
        tree.query_overlap_into(&boxes[outer], &mut near);
        work.take(near.len())?;
        near.retain(|&other| other > place);
        near.compact_sort_unstable();
        for inner in near.iter().map(|&place| order[place]) {
            let (a, b) = (boxes[outer], boxes[inner]);
            if !(a.contains_point(b.min) && a.contains_point(b.max)) {
                continue;
            }
            for index in [outer, inner] {
                if meshes[index].is_none() {
                    let size = (boxes[index].max - boxes[index].min).length();
                    let mesh = component_triangles(topo, &skins[index].faces, size / DEFLECTIONS);
                    let mesh = mesh.ok_or_else(|| CloseRefusal::Unsound {
                        reason: "it cannot be told which of its shells lies in which".into(),
                    })?;
                    work.allow(mesh.len());
                    meshes[index] = Some(mesh);
                }
            }
            let (Some(outside), Some(inside)) = (&meshes[outer], &meshes[inner]) else {
                continue;
            };
            // Most of a few points: one may lie on the outer shell.
            let step = (inside.len() / PROBES).max(1);
            work.take(outside.len().saturating_mul(PROBES))?;
            let probes: Vec<Point3> = inside.iter().step_by(step).map(|t| t[0]).collect();
            let held = triangles_enclose_points(outside, &probes).unwrap_or_default();
            if held.iter().filter(|&&held| held).count() * 2 > probes.len() {
                around[inner].push(outer);
            }
        }
    }
    Ok(around)
}
