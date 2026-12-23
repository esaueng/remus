//! The witness's region `B`: boxes round the deleted faces and the
//! estimated corners of their closure, split until each meets only deleted
//! faces and neighbours.

use remus_check::classify::BodyShells;
use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};

use remus_math::aabb::Aabb3;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{Mode, Neighbours, Stop, decline};
use crate::delete_faces::carrier::{self, Carrier};
use crate::delete_faces::checks::sure_box;
use crate::query::EdgeConcavity;

/// Most cells `B` may hold.
pub(in crate::delete_faces) const MAX_CELLS: usize = 48;

/// Most times one cell may be split.
pub(in crate::delete_faces) const MAX_DEPTH: usize = 12;

/// Most NURBS spans one deleted face may have.
const MAX_SPANS: usize = 4096;

/// A curved deleted face is meshed at this fraction of its certain box's
/// diagonal for its cover.
const MESH_CHORD: f64 = 2e-3;

/// NURBS pieces are cut down to this fraction of the deleted faces'
/// diagonal.
const PIECE: f64 = 1.0 / 32.0;

/// A cell grows by this fraction of its own diagonal.
const GROWTH: f64 = 0.06;

/// And by at least this fraction of the cover's diagonal.
const GROWTH_FLOOR: f64 = 2e-3;

/// A cell is split at this fraction of its longest side: off the middle,
/// so split planes do not fall on a symmetric part's own planes.
const SPLIT: f64 = 0.5213;

/// Rays from the wound edges reach this multiple of the deleted faces'
/// diagonal.
const RAY_REACH: f64 = 1.5;

#[cfg(test)]
thread_local! {
    /// Test seam: a smaller cell budget.
    pub(in crate::delete_faces) static BUDGET: std::cell::Cell<Option<usize>> =
        const { std::cell::Cell::new(None) };
}

fn budget() -> usize {
    #[cfg(test)]
    if let Some(budget) = BUDGET.with(std::cell::Cell::get) {
        return budget;
    }
    MAX_CELLS
}

/// The region `B` as cells.
#[derive(Debug, Clone)]
pub(in crate::delete_faces) struct Cover {
    /// Closed boxes whose union is `B`.
    pub(in crate::delete_faces) cells: Vec<Aabb3>,
    /// The smallest growth any cell was given.
    pub(in crate::delete_faces) margin: f64,
}

fn diagonal(b: Aabb3) -> f64 {
    (b.max - b.min).length()
}

fn clip(a: Aabb3, b: Aabb3) -> Option<Aabb3> {
    a.intersects(b).then(|| Aabb3 {
        min: Point3::new(
            a.min.x().max(b.min.x()),
            a.min.y().max(b.min.y()),
            a.min.z().max(b.min.z()),
        ),
        max: Point3::new(
            a.max.x().min(b.max.x()),
            a.max.y().min(b.max.y()),
            a.max.z().min(b.max.z()),
        ),
    })
}

fn corners(b: Aabb3) -> [Point3; 8] {
    std::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { b.min.x() } else { b.max.x() },
            if i & 2 == 0 { b.min.y() } else { b.max.y() },
            if i & 4 == 0 { b.min.z() } else { b.max.z() },
        )
    })
}

/// A box certainly holding a piece of a deleted face, with the face's
/// carrier when it is analytic: a region the carrier misses holds none of
/// the face, whatever the box.
#[derive(Debug, Clone)]
struct Atom {
    aabb: Aabb3,
    carrier: Option<Carrier>,
}

impl Atom {
    const fn point(point: Point3) -> Self {
        Self {
            aabb: Aabb3 {
                min: point,
                max: point,
            },
            carrier: None,
        }
    }

    /// The part of the atom in `region`, unless it certainly holds none.
    fn within(&self, region: Aabb3) -> Option<Aabb3> {
        let clipped = clip(self.aabb, region)?;
        let meets = match &self.carrier {
            None => true,
            Some(Carrier::Plane(plane)) => {
                let (mut below, mut above) = (false, false);
                for corner in corners(clipped) {
                    let offset = plane.offset(corner);
                    below |= offset <= 0.0;
                    above |= offset >= 0.0;
                }
                below && above
            }
            Some(Carrier::Curved { surface, .. }) => {
                matches!(surface, carrier::Curved::Cone(_))
                    || surface.distance(clipped.center()) <= 0.5 * diagonal(clipped)
            }
        };
        meets.then_some(clipped)
    }
}

/// Most Bézier pieces one NURBS face is cut into.
const MAX_PIECES: usize = 1024;

/// A NURBS face cut into Bézier pieces by knot insertion until each
/// piece's control box is within `target`, or [`MAX_PIECES`] are made;
/// every control box holds its piece (positive weights).
fn nurbs_atoms(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    face: FaceId,
    target: f64,
) -> Result<Vec<Atom>, Stop> {
    use remus_math::nurbs::decompose::surface_to_bezier_patches;
    use remus_math::nurbs::knot_ops::{surface_knot_insert_u, surface_knot_insert_v};

    if !surface
        .weights()
        .iter()
        .flatten()
        .all(|w| w.is_finite() && *w > 0.0)
    {
        return decline(format!(
            "deleted face {} has a weight that is not positive",
            face.index()
        ));
    }
    let cut = |error: remus_math::MathError| {
        Stop::Decline(format!(
            "deleted face {} could not be cut into Bézier pieces: {error}",
            face.index()
        ))
    };
    let mut pending: Vec<remus_math::nurbs::surface::NurbsSurface> =
        surface_to_bezier_patches(surface)
            .map_err(cut)?
            .into_iter()
            .map(|patch| patch.surface)
            .collect();
    if pending.len() > MAX_SPANS {
        return decline(format!(
            "deleted face {} has more knot spans than the witness reads",
            face.index()
        ));
    }
    let mut atoms = Vec::new();
    while let Some(piece) = pending.pop() {
        let aabb = piece.aabb();
        if diagonal(aabb) <= target || atoms.len() + pending.len() + 2 > MAX_PIECES {
            atoms.push(Atom {
                aabb,
                carrier: None,
            });
            continue;
        }
        let net = piece.control_points();
        let (Some(first), Some(last)) = (net.first(), net.last()) else {
            return decline(format!("deleted face {} has an empty piece", face.index()));
        };
        let (Some(&a), Some(&b), Some(&c), Some(&d)) =
            (first.first(), first.last(), last.first(), last.last())
        else {
            return decline(format!("deleted face {} has an empty piece", face.index()));
        };
        let along_u = (c - a).length() + (d - b).length();
        let along_v = (b - a).length() + (d - c).length();
        let refined = if along_u >= along_v {
            let (lo, hi) = piece.domain_u();
            surface_knot_insert_u(&piece, 0.5 * (lo + hi), piece.degree_u())
        } else {
            let (lo, hi) = piece.domain_v();
            surface_knot_insert_v(&piece, 0.5 * (lo + hi), piece.degree_v())
        }
        .map_err(cut)?;
        pending.extend(
            surface_to_bezier_patches(&refined)
                .map_err(cut)?
                .into_iter()
                .map(|patch| patch.surface),
        );
    }
    Ok(atoms)
}

/// Boxes certainly holding a deleted face of `body`: its certain box with its
/// carrier, or for a NURBS face its Bézier pieces' control boxes.
fn face_atoms(
    topo: &Topology,
    body: &BodyShells,
    face: FaceId,
    target: f64,
) -> Result<Vec<Atom>, Stop> {
    let data = topo.face(face)?;
    if let FaceSurface::Nurbs(surface) = data.surface() {
        return nurbs_atoms(surface, face, target);
    }
    let Some(aabb) = sure_box(topo, face)? else {
        return decline(format!("deleted face {} has no certain box", face.index()));
    };
    let anchor = topo
        .vertex(topo.edge(first_edge(topo, face)?)?.start())?
        .point();
    let carrier = Carrier::of_face(data, anchor);
    if matches!(carrier, Some(Carrier::Curved { .. })) {
        // A curved face's certain box is its whole carrier's: cover it by
        // its mesh's triangles instead, each grown past the mesh's chord
        // error. The cover need not be certain: a piece it misses stays in
        // `S ∖ B`, which the cut's history reads exactly, and the witness
        // declines.
        let deflection = MESH_CHORD * diagonal(aabb);
        if let Ok(mesh) = crate::tessellate::tessellate_face_of(topo, body, face, deflection) {
            let atoms: Vec<Atom> = mesh
                .indices
                .chunks_exact(3)
                .filter_map(|t| {
                    let corner = |i: u32| mesh.positions.get(usize::try_from(i).ok()?).copied();
                    Some(Atom {
                        aabb: Aabb3::from_points([corner(t[0])?, corner(t[1])?, corner(t[2])?])
                            .expanded(4.0 * deflection),
                        carrier: None,
                    })
                })
                .collect();
            if !atoms.is_empty() {
                return Ok(atoms);
            }
        }
    }
    Ok(vec![Atom { aabb, carrier }])
}

/// Estimated corners of the closure: where a ray from each wound edge,
/// along its kept face and away from it, first meets another group's
/// carrier.
fn corner_points(
    topo: &Topology,
    reading: &Neighbours,
    reach: f64,
    eps: f64,
) -> Result<Vec<Point3>, Stop> {
    let mut points = Vec::new();
    for &(edge, face, forward) in &reading.wounds {
        let own = reading.class_of[&face];
        let carrier = &reading.classes[own];
        let reversed = match carrier {
            Carrier::Plane(_) => topo.face(face)?.is_reversed(),
            Carrier::Curved { reversed, .. } => *reversed,
        };
        let samples = super::edge_samples(topo, edge, 9)?;
        for pair in samples.windows(2) {
            let point = pair[0] + (pair[1] - pair[0]) * 0.5;
            let Ok(along) = (pair[1] - pair[0]).normalize() else {
                continue;
            };
            let along = if forward { along } else { -along };
            let Some(out) = super::outward(carrier, point, 1e-4 * reach) else {
                continue;
            };
            // The surface's own normal: the face's material lies left of
            // the wires it runs about it.
            let normal = if reversed { -out } else { out };
            let Ok(into) = along.cross(normal).normalize() else {
                continue;
            };
            let mut nearest: Option<f64> = None;
            for (index, other) in reading.classes.iter().enumerate() {
                if index == own {
                    continue;
                }
                for t in carrier::line_roots(other, point, into, eps) {
                    if t > eps && t <= reach && nearest.is_none_or(|n| t < n) {
                        nearest = Some(t);
                    }
                }
            }
            if let Some(t) = nearest {
                points.push(point + into * t);
            }
        }
    }
    Ok(points)
}

/// Whether `face` certainly misses `cell`: by its certain box, or by the
/// exact distance from the cell's centre to its carrier.
fn misses(topo: &Topology, face: FaceId, bound: Option<Aabb3>, cell: Aabb3) -> Result<bool, Stop> {
    if bound.is_some_and(|b| !b.intersects(cell)) {
        return Ok(true);
    }
    let data = topo.face(face)?;
    let half = 0.5 * diagonal(cell);
    let centre = cell.center();
    Ok(match data.surface() {
        FaceSurface::Plane { normal, .. } => {
            let Ok(normal) = normal.normalize() else {
                return Ok(false);
            };
            // The plane misses the cell when every corner lies on one side.
            let (mut below, mut above) = (false, false);
            let first = topo
                .vertex(topo.edge(first_edge(topo, face)?)?.start())?
                .point();
            for corner in corners(cell) {
                let offset = normal.dot(corner - first);
                below |= offset <= 0.0;
                above |= offset >= 0.0;
            }
            !(below && above)
        }
        FaceSurface::Cylinder(cylinder) => {
            let (low, high) = axis_reach(cylinder.origin(), cylinder.axis(), cell);
            let margin = 1e-9 * (cylinder.radius() + diagonal(cell) + magnitude(cell));
            high < cylinder.radius() - margin || low > cylinder.radius() + margin
        }
        FaceSurface::Sphere(sphere) => {
            let low = (clamp(sphere.center(), cell) - sphere.center()).length();
            let high = corners(cell)
                .iter()
                .map(|&corner| (corner - sphere.center()).length())
                .fold(0.0, f64::max);
            let margin = 1e-9 * (sphere.radius() + diagonal(cell) + magnitude(cell));
            high < sphere.radius() - margin || low > sphere.radius() + margin
        }
        FaceSurface::Torus(_) => {
            let anchor = Point3::new(0.0, 0.0, 0.0);
            match Carrier::of_face(data, anchor) {
                Some(Carrier::Curved { surface, .. }) => surface.distance(centre) > half,
                _ => false,
            }
        }
        FaceSurface::Nurbs(surface) => {
            let bound = remus_geometry::bounds::surface::nurbs_surface_bounds(surface, None, None);
            bound.is_prunable() && !bound.aabb().intersects(cell)
        }
        // A cone's carrier distance reads one nappe; only its box decides.
        FaceSurface::Cone(_) => false,
    })
}

/// The largest coordinate of `cell` in magnitude: the scale of its
/// rounding.
fn magnitude(cell: Aabb3) -> f64 {
    [cell.min, cell.max]
        .iter()
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(0.0, f64::max)
}

/// The point of `cell` nearest `point`.
fn clamp(point: Point3, cell: Aabb3) -> Point3 {
    Point3::new(
        point.x().clamp(cell.min.x(), cell.max.x()),
        point.y().clamp(cell.min.y(), cell.max.y()),
        point.z().clamp(cell.min.z(), cell.max.z()),
    )
}

/// Bounds on the distance from the line through `origin` along `axis` to
/// the points of `cell`: the largest exactly (a convex function peaks at a
/// corner), the least exactly when the line runs along a coordinate axis
/// (the distance from its trace to the cell's projection square to it,
/// less what a direction within `1e-12` of the axis moves it over the
/// cell), else from the cell's centre less its half diagonal.
fn axis_reach(origin: Point3, axis: Vec3, cell: Aabb3) -> (f64, f64) {
    let Ok(axis) = axis.normalize() else {
        return (0.0, f64::INFINITY);
    };
    let off = |p: Point3| {
        let d = p - origin;
        (d - axis * d.dot(axis)).length()
    };
    let high = corners(cell).iter().map(|&c| off(c)).fold(0.0, f64::max);
    let a = [axis.x(), axis.y(), axis.z()];
    let low = (0..3).find(|&k| a[k].abs() >= 1.0 - 1e-12).map_or_else(
        || off(cell.center()) - 0.5 * diagonal(cell),
        |k| {
            let o = [origin.x(), origin.y(), origin.z()];
            let lo = [cell.min.x(), cell.min.y(), cell.min.z()];
            let hi = [cell.max.x(), cell.max.y(), cell.max.z()];
            let mut square = 0.0;
            for i in (0..3).filter(|&i| i != k) {
                let gap = (lo[i] - o[i]).max(o[i] - hi[i]).max(0.0);
                square += gap * gap;
            }
            // |(p − o) × a − (p − o) × e| ≤ |p − o| |a − e|.
            let lean = (2.0 * (1.0 - a[k].abs())).max(0.0).sqrt();
            let along = corners(cell)
                .iter()
                .map(|&c| (c - origin).length())
                .fold(0.0, f64::max);
            square.sqrt() - lean * along
        },
    );
    (low, high)
}

fn first_edge(topo: &Topology, face: FaceId) -> Result<remus_topology::edge::EdgeId, Stop> {
    let wire = topo.face(face)?.outer_wire();
    topo.wire(wire)?
        .edges()
        .first()
        .map(remus_topology::OrientedEdge::edge)
        .ok_or_else(|| Stop::Decline(format!("face {} has an empty wire", face.index())))
}

/// What a cell is checked against.
struct Context<'a> {
    topo: &'a Topology,
    /// Faces that are neither deleted nor neighbours, with their certain
    /// boxes.
    others: Vec<(FaceId, Option<Aabb3>)>,
    /// Edges between two neighbour groups that turn against the mode,
    /// with their certain boxes (`None`: unbounded).
    against: Vec<(usize, Option<Aabb3>)>,
}

impl Context<'_> {
    /// `Ok(None)` when the cell is clean, else what it meets.
    fn dirt(&self, cell: Aabb3) -> Result<Option<String>, Stop> {
        for &(face, bound) in &self.others {
            if !misses(self.topo, face, bound, cell)? {
                return Ok(Some(format!(
                    "face {} ({})",
                    face.index(),
                    self.topo.face(face)?.surface().type_tag()
                )));
            }
        }
        for &(edge, bound) in &self.against {
            if bound.is_none_or(|b| b.intersects(cell)) {
                return Ok(Some(format!("edge {} turning against the mode", edge)));
            }
        }
        Ok(None)
    }
}

/// Cover the deleted faces with clean cells; see the module docs (step 2).
pub(in crate::delete_faces) fn cover(
    topo: &Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
    reading: &Neighbours,
    mode: Mode,
    part_diagonal: f64,
) -> Result<Cover, Stop> {
    let eps = remus_math::tolerance::Tolerance::new()
        .linear
        .max(1e-9 * part_diagonal);
    let mut hull: Option<Aabb3> = None;
    for &face in selected {
        let Some(bound) = sure_box(topo, face)? else {
            return decline(format!("deleted face {} has no certain box", face.index()));
        };
        hull = Some(hull.map_or(bound, |h| h.union(bound)));
    }
    let Some(hull) = hull else {
        return decline("nothing is deleted");
    };
    let mut atoms: Vec<Atom> = Vec::new();
    let body = BodyShells::of_solid(solid);
    for &face in selected {
        atoms.extend(face_atoms(topo, &body, face, PIECE * diagonal(hull))?);
    }
    for point in corner_points(topo, reading, RAY_REACH * diagonal(hull), eps)? {
        atoms.push(Atom::point(point));
    }
    let Some(root) = atoms.iter().map(|atom| atom.aabb).reduce(Aabb3::union) else {
        return decline("nothing is deleted");
    };
    let floor = GROWTH_FLOOR * diagonal(root);

    // Faces on a neighbour group's carrier, on its side, belong to the
    // group (another piece of a seam-split wall); every other face must
    // miss the cells.
    let mut member = reading.class_of.clone();
    let mut others = Vec::new();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        if selected.contains(&face) || member.contains_key(&face) {
            continue;
        }
        let anchor = topo
            .vertex(topo.edge(first_edge(topo, face)?)?.start())?
            .point();
        let kin = Carrier::of_face(topo.face(face)?, anchor).and_then(|carrier| {
            reading
                .classes
                .iter()
                .position(|c| c.same_class(&carrier, eps))
        });
        match kin {
            Some(class) => {
                member.insert(face, class);
            }
            None => others.push((face, sure_box(topo, face)?)),
        }
    }
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let relations: BTreeMap<usize, EdgeConcavity> =
        crate::query::solid_edge_relations(topo, solid, None)?
            .into_iter()
            .map(|r| (r.edge.index(), r.concavity))
            .collect();
    let mut against = Vec::new();
    for edge in remus_topology::explorer::solid_edges(topo, solid)? {
        let Some(faces) = edge_faces.get(&edge.index()) else {
            continue;
        };
        let groups: BTreeSet<Option<usize>> = faces
            .iter()
            .map(|f| member.get(f).copied())
            .collect_btree_set();
        if groups.len() < 2 || groups.contains(&None) {
            continue;
        }
        let wanted = match mode {
            Mode::Intersection => EdgeConcavity::Convex,
            Mode::Union => EdgeConcavity::Concave,
        };
        if relations.get(&edge.index()) == Some(&wanted) {
            continue;
        }
        let bound = remus_check::distance::face_bounds::edge_span_bound(topo, edge)?;
        against.push((edge.index(), bound.is_prunable().then(|| bound.aabb())));
    }
    let context = Context {
        topo,
        others,
        against,
    };

    let limit = budget();
    let mut cells: Vec<Aabb3> = Vec::new();
    let mut margin = f64::INFINITY;
    let mut pending: Vec<(Aabb3, usize)> = vec![(root, 0)];
    while let Some((region, depth)) = pending.pop() {
        let Some(tight) = atoms
            .iter()
            .filter_map(|atom| atom.within(region))
            .reduce(Aabb3::union)
        else {
            continue;
        };
        // Each cell grows by its own uneven amount, so no two cells' walls
        // fall on one plane.
        #[allow(clippy::cast_precision_loss)]
        let jitter = 1.0 + 0.25 * ((cells.len() + pending.len()) as f64 * 0.618_034).fract();
        let growth = (GROWTH * diagonal(tight)).max(floor) * jitter;
        let cell = tight.expanded(growth);
        let Some(dirt) = context.dirt(cell)? else {
            if cells.len() >= limit {
                return decline(format!(
                    "the deleted faces need more than {limit} cells to cover"
                ));
            }
            cells.push(cell);
            margin = margin.min(growth);
            continue;
        };
        if depth >= MAX_DEPTH {
            return decline(format!("a cell split {MAX_DEPTH} times still meets {dirt}"));
        }
        if cells.len() + pending.len() + 2 > limit {
            return decline(format!(
                "the deleted faces need more than {limit} cells to cover (a cell meets {dirt})"
            ));
        }
        let extent = tight.max - tight.min;
        let axis = if extent.x() >= extent.y() && extent.x() >= extent.z() {
            0
        } else if extent.y() >= extent.z() {
            1
        } else {
            2
        };
        let lo = [tight.min.x(), tight.min.y(), tight.min.z()][axis];
        let hi = [tight.max.x(), tight.max.y(), tight.max.z()][axis];
        let cut = SPLIT.mul_add(hi - lo, lo);
        let with = |b: Aabb3, min: bool, value: f64| {
            let mut corner = if min { b.min } else { b.max };
            let mut c = [corner.x(), corner.y(), corner.z()];
            c[axis] = value;
            corner = Point3::new(c[0], c[1], c[2]);
            if min {
                Aabb3 { min: corner, ..b }
            } else {
                Aabb3 { max: corner, ..b }
            }
        };
        pending.push((with(tight, false, cut), depth + 1));
        pending.push((with(tight, true, cut), depth + 1));
    }
    if cells.is_empty() {
        return decline("the deleted faces have no cell");
    }
    // Join two cells into their hull wherever the hull is clean.
    let mut merged = true;
    while merged && cells.len() > 1 {
        merged = false;
        'pairs: for i in 0..cells.len() {
            for j in i + 1..cells.len() {
                let hull = cells[i].union(cells[j]);
                if context.dirt(hull)?.is_none() {
                    cells[i] = hull;
                    cells.remove(j);
                    merged = true;
                    break 'pairs;
                }
            }
        }
    }
    // A cell inside another adds nothing.
    let mut kept: Vec<Aabb3> = Vec::new();
    for (i, &cell) in cells.iter().enumerate() {
        let inside = cells.iter().enumerate().any(|(j, &other)| {
            j != i
                && other.contains_point(cell.min)
                && other.contains_point(cell.max)
                && (j < i || cell != other)
        });
        if !inside {
            kept.push(cell);
        }
    }
    Ok(Cover {
        cells: kept,
        margin,
    })
}
