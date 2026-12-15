//! Operand meshes for the boolean mesh fallback, refined with a ruling of
//! samples wherever a cylinder wall breaks shallowly through a plane of the
//! other operand.
//!
//! A cylinder wall is meshed as a prism inscribed in it: its rulings of
//! samples start at the wall's seam and step round it, so between rulings
//! the mesh lies inside the wall by up to the deflection. Where a plane of
//! the other operand runs along the axis and the wall breaks through it by
//! less than that sagitta (a cross drill 1e-3 through a puck's floor,
//! #2375), whether the mesh breaks through depends on where the seam lies:
//! with a ruling at the wall's deepest line the slot opens, as in the solid;
//! turned a little, the mesh stays short of the plane and the fallback's
//! result has a closed tunnel for an open slot.
//!
//! [`tessellate_operand`] meshes an operand as
//! [`crate::tessellate::tessellate_solid_for_boolean`] does, then, for every
//! such breakthrough, splits the mesh's edges where they cross the wall's
//! deepest ruling and lifts each new vertex onto the wall. Every
//! breakthrough a wall makes (a floor and a ceiling, say) gets its own
//! ruling. A breakthrough is read on the mesh's own vertices on the wall,
//! carried round the axis onto that ruling, so it is measured where the
//! wall physically is (not at its parameter origin, wherever that lies) and
//! counted only where it lands on the plane face's box. A wall that stands
//! off a plane needs no ruling (the inscribed mesh stands off it further),
//! nor does one within the tangency band, whose zero-thickness contact
//! `tangent_contact` reads from the operands. An edge is not split where an
//! end of it already lies within a tenth of the breakthrough's depth of the
//! deepest line (and within sixteen on-wall tolerances), so a seam a hair
//! off that line adds no sliver. Only the wall face's own triangles (the
//! mesh records which face made each) are read and have edges split: an
//! end cap's chord between rim samples either side of the ruling, or a flat
//! face trimming the wall along a chord, is left whole, so only the part of
//! the line the trimmed wall really holds is refined; a rim edge the wall
//! shares with another face is split in both, so the mesh stays
//! conforming. Where the ruling crosses a strip quad's diagonal, the quad
//! is re-cut along the ruling, so the ruling is one chain of edges with no
//! vertex in the middle of the strip.
//!
//! Nothing is written to the topology: the operands are untouched, and an
//! operand with no such breakthrough is meshed as before, bit for bit. The
//! wall/plane pairs and the triangles each ruling touches are found through
//! box trees, so the work grows with the pairs that meet, not with the
//! product of the operands' face counts; plane faces whose deepest lines on
//! a wall coincide (one plane cut into many coplanar faces) share one
//! ruling, so the line is read once, not once per face.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use super::tangent_contact::{PARALLEL, TANGENT_BAND};
use crate::tessellate::TriangleMesh;

/// The fraction of a breakthrough's depth within which an existing vertex,
/// measured across the deepest ruling, counts as on it already: the mesh
/// then reaches past the plane within a few hundredths of the depth of the
/// deepest line, beside it by no more than a tenth of the depth.
const ON_RULING_FRACTION: f64 = 0.1;

/// Work counts for the scaling guards.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(super) struct RulingWork {
    /// Wall/plane pairs whose boxes meet.
    pub pairs: usize,
    /// Rulings kept after the coarse reading.
    pub rulings: usize,
    /// Triangles read for the rulings (a triangle once per ruling).
    pub triangles: usize,
    /// Edges split.
    pub splits: usize,
}

/// A cylinder face of the operand being meshed.
#[derive(Debug, Clone, Copy)]
pub(super) struct Wall {
    /// The face's index in the operand's face list: the triangles it was
    /// meshed as carry it.
    pub face: u32,
    /// Unit axis.
    pub axis: Vec3,
    /// A point on the axis near the wall (the foot of its box's centre).
    pub origin: Point3,
    pub radius: f64,
    pub bounds: Aabb3,
}

/// A planar face of the other operand.
#[derive(Debug, Clone, Copy)]
pub(super) struct Plane {
    /// Unit normal.
    pub normal: Vec3,
    /// `normal · x = offset` on the plane.
    pub offset: f64,
    pub bounds: Aabb3,
}

/// The deepest ruling of a wall breaking through one or more plane faces
/// whose deepest lines on the wall coincide (coplanar faces, or parallel
/// ones on the same side): the line is split once, however many faces it
/// breaks through.
#[derive(Debug, Clone)]
pub(super) struct Ruling {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    /// Unit radial direction of the ruling (toward and past the planes).
    toward: Vec3,
    /// `axis × toward`.
    across: Vec3,
    /// The wall's face index: only its own triangles are read and split.
    face: u32,
    /// The plane faces the ruling breaks through, each read on its own
    /// finite box, in plane order.
    targets: Vec<Target>,
    /// The ruling over the wall's box, widened by the deflection: every
    /// mesh edge crossing the ruling crosses it here.
    strip: Aabb3,
    /// The tangency band: breakthroughs this shallow are zero thickness.
    band: f64,
    /// Distance from the wall within which a mesh vertex is on it.
    on_wall: f64,
}

/// A plane face a ruling may break through.
#[derive(Debug, Clone, Copy)]
struct Target {
    normal: Vec3,
    offset: f64,
    /// Sign of the axis's side of the plane.
    side: f64,
    /// Where the wall and the plane face's box meet, widened by the
    /// deflection: the breakthrough is read where the ruling crosses it.
    region: Aabb3,
}

/// Mesh `solid` for the mesh fallback against `other` at `deflection`, with
/// a ruling of samples on every cylinder wall of `solid` where it breaks
/// through a plane face of `other` along its axis by less than the
/// deflection.
pub(super) fn tessellate_operand(
    topo: &Topology,
    solid: SolidId,
    other: SolidId,
    deflection: f64,
    tol: Tolerance,
) -> Result<TriangleMesh, crate::OperationsError> {
    let (mut mesh, mut faces) =
        crate::tessellate::tessellate_solid_for_boolean_with_faces(topo, solid, deflection, 0.0)?;
    let walls = walls_of(topo, solid)?;
    if walls.is_empty() || faces.len() * 3 != mesh.indices.len() {
        return Ok(mesh);
    }
    let planes = planes_of(topo, other)?;
    let mut work = RulingWork::default();
    let rulings = rulings(&walls, &planes, deflection, tol, &mut work);
    if !rulings.is_empty() {
        refine(&mut mesh, &mut faces, &rulings, &mut work);
        log::debug!(
            "mesh fallback: {} breakthrough ruling(s), {} edge(s) split ({} wall/plane pairs, {} \
             triangles read)",
            work.rulings,
            work.splits,
            work.pairs,
            work.triangles
        );
    }
    Ok(mesh)
}

fn walls_of(topo: &Topology, solid: SolidId) -> Result<Vec<Wall>, crate::OperationsError> {
    let mut walls = Vec::new();
    for (index, face) in remus_topology::explorer::solid_faces(topo, solid)?
        .into_iter()
        .enumerate()
    {
        let Ok(index) = u32::try_from(index) else {
            break;
        };
        let FaceSurface::Cylinder(cylinder) = topo.face(face)?.surface() else {
            continue;
        };
        let Ok(axis) = cylinder.axis().normalize() else {
            continue;
        };
        let radius = cylinder.radius();
        if !(radius.is_finite() && radius > 0.0) {
            continue;
        }
        let bounds = crate::measure::face_bounding_box(topo, face)?;
        let centre = bounds.center();
        let origin = cylinder.origin() + axis * (centre - cylinder.origin()).dot(axis);
        if !(origin.x().is_finite() && origin.y().is_finite() && origin.z().is_finite()) {
            continue;
        }
        walls.push(Wall {
            face: index,
            axis,
            origin,
            radius,
            bounds,
        });
    }
    Ok(walls)
}

fn planes_of(topo: &Topology, solid: SolidId) -> Result<Vec<Plane>, crate::OperationsError> {
    let mut planes = Vec::new();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        let FaceSurface::Plane { normal, d } = topo.face(face)?.surface() else {
            continue;
        };
        let length = normal.length();
        if !(length.is_finite() && length > 0.0 && d.is_finite()) {
            continue;
        }
        planes.push(Plane {
            normal: *normal * (1.0 / length),
            offset: d / length,
            bounds: crate::measure::face_bounding_box(topo, face)?,
        });
    }
    Ok(planes)
}

/// Every wall/plane pair where the wall's deepest ruling toward the plane
/// may break through it by more than the tangency band and less than the
/// deflection somewhere along the wall's box. Pairs are found through a box
/// tree over the planes. A wall's pairs whose deepest lines coincide (within
/// the on-wall tolerance round the wall) make one ruling with a target per
/// plane face, so a plane cut into many coplanar faces along a wall is
/// split along it once (#2392 review: each face's ruling read the whole
/// line again).
pub(super) fn rulings(
    walls: &[Wall],
    planes: &[Plane],
    deflection: f64,
    tol: Tolerance,
    work: &mut RulingWork,
) -> Vec<Ruling> {
    let mut out = Vec::new();
    if walls.is_empty() || planes.is_empty() {
        return out;
    }
    let boxes: Vec<(usize, Aabb3)> = planes
        .iter()
        .enumerate()
        .map(|(index, plane)| (index, plane.bounds.expanded(deflection)))
        .collect();
    let tree = Bvh::build(&boxes);
    let mut hits = Vec::new();
    let mut found: Vec<(f64, Vec3, Target)> = Vec::new();
    for wall in walls {
        tree.query_overlap_into(&wall.bounds.expanded(deflection), &mut hits);
        work.pairs += hits.len();
        hits.compact_sort_unstable();
        found.clear();
        for &index in &hits {
            if let Some((toward, target)) = target(wall, &planes[index], deflection, tol) {
                found.push((0.0, toward, target));
            }
        }
        lines(wall, deflection, tol, &mut found, &mut out);
    }
    work.rulings = out.len();
    out
}

/// Group a wall's targets (in plane order) by the line they rule, and add a
/// ruling per line to `out`, in the order of each line's first plane.
fn lines(
    wall: &Wall,
    deflection: f64,
    tol: Tolerance,
    found: &mut [(f64, Vec3, Target)],
    out: &mut Vec<Ruling>,
) {
    let Some(&(_, first, _)) = found.first() else {
        return;
    };
    let (axis, radius) = (wall.axis, wall.radius);
    let on_wall = tol.linear.max(1e-9 * radius);
    // Each line's angle round the axis from the first; sorted (stably, so
    // plane order holds within a line), lines within the on-wall tolerance
    // of a group's first are one.
    let second = axis.cross(first);
    for (angle, toward, _) in found.iter_mut() {
        *angle = toward.dot(second).atan2(toward.dot(first));
    }
    let mut order: Vec<usize> = (0..found.len()).collect();
    order.compact_sort_by(|&a, &b| found[a].0.total_cmp(&found[b].0));
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut start = f64::NEG_INFINITY;
    for &k in &order {
        match groups.last_mut() {
            Some(group) if (found[k].0 - start) * radius <= on_wall => group.push(k),
            _ => {
                start = found[k].0;
                groups.push(vec![k]);
            }
        }
    }
    for group in &mut groups {
        group.compact_sort_unstable();
    }
    groups.compact_sort_by_key(|group| group[0]);
    let (low, high) = axial_range(wall);
    for group in groups {
        let toward = found[group[0]].1;
        let line = |v: f64| wall.origin + axis * v + toward * radius;
        out.push(Ruling {
            origin: wall.origin,
            axis,
            radius,
            toward,
            across: axis.cross(toward),
            face: wall.face,
            targets: group.iter().map(|&k| found[k].2).collect(),
            strip: Aabb3::from_points([line(low), line(high)]).expanded(deflection + on_wall),
            band: tol.linear.max(TANGENT_BAND * radius),
            on_wall,
        });
    }
}

/// The plane face `plane` as a target of `wall`'s deepest ruling toward it,
/// with that ruling's direction, when the ruling may break through it
/// shallowly and crosses the face's box.
fn target(wall: &Wall, plane: &Plane, deflection: f64, tol: Tolerance) -> Option<(Vec3, Target)> {
    let (axis, normal, radius) = (wall.axis, plane.normal, wall.radius);
    let lean = axis.dot(normal);
    if lean.abs() > PARALLEL {
        return None;
    }
    // The axis's signed distance from the plane at the wall, and the
    // breakthrough of the deepest ruling at each end of the wall's box.
    let at = |v: f64| {
        normal.dot(Vec3::new(wall.origin.x(), wall.origin.y(), wall.origin.z())) - plane.offset
            + lean * v
    };
    let (low, high) = axial_range(wall);
    let (start, end) = (at(low), at(high));
    if !(start.is_finite() && end.is_finite()) || start == 0.0 || start.signum() != end.signum() {
        return None;
    }
    let side = start.signum();
    let flat = (normal - axis * lean).normalize().ok()?;
    let reach = radius * flat.dot(normal).abs();
    let deepest = (reach - side * start).max(reach - side * end);
    let shallowest = (reach - side * start).min(reach - side * end);
    let band = tol.linear.max(TANGENT_BAND * radius);
    if deepest <= band || shallowest > deflection {
        return None;
    }
    let toward = flat * -side;
    let region = intersection(
        wall.bounds.expanded(deflection),
        plane.bounds.expanded(deflection),
    )?;
    let target = Target {
        normal,
        offset: plane.offset,
        side,
        region,
    };
    // A ruling that misses the face's box anywhere along it is read
    // nowhere: it is dropped before any triangle is read.
    target.clip(
        wall.origin + toward * radius,
        axis,
        f64::NEG_INFINITY,
        f64::INFINITY,
    )?;
    Some((toward, target))
}

/// The wall box's extent along the axis, from the wall's origin.
fn axial_range(wall: &Wall) -> (f64, f64) {
    let (min, max) = (wall.bounds.min, wall.bounds.max);
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for corner in 0..8 {
        let point = Point3::new(
            if corner & 1 == 0 { min.x() } else { max.x() },
            if corner & 2 == 0 { min.y() } else { max.y() },
            if corner & 4 == 0 { min.z() } else { max.z() },
        );
        let v = (point - wall.origin).dot(wall.axis);
        low = low.min(v);
        high = high.max(v);
    }
    (low, high)
}

fn intersection(a: Aabb3, b: Aabb3) -> Option<Aabb3> {
    let min = Point3::new(
        a.min.x().max(b.min.x()),
        a.min.y().max(b.min.y()),
        a.min.z().max(b.min.z()),
    );
    let max = Point3::new(
        a.max.x().min(b.max.x()),
        a.max.y().min(b.max.y()),
        a.max.z().min(b.max.z()),
    );
    (min.x() <= max.x() && min.y() <= max.y() && min.z() <= max.z()).then_some(Aabb3 { min, max })
}

fn contains(region: &Aabb3, point: Point3) -> bool {
    (region.min.x()..=region.max.x()).contains(&point.x())
        && (region.min.y()..=region.max.y()).contains(&point.y())
        && (region.min.z()..=region.max.z()).contains(&point.z())
}

/// A mesh vertex read about a ruling: its offsets along the ruling's
/// direction and across it, when it lies on the wall's front half.
#[derive(Clone, Copy)]
struct Reading {
    along: f64,
    across: f64,
}

impl Ruling {
    fn read(&self, point: Point3) -> Option<Reading> {
        let offset = point - self.origin;
        let along = offset.dot(self.toward);
        let across = offset.dot(self.across);
        let radial = along.hypot(across);
        ((radial - self.radius).abs() <= self.on_wall && along > 0.0)
            .then_some(Reading { along, across })
    }

    /// `point` carried round the axis onto the ruling, at the wall.
    fn onto(&self, point: Point3, reading: Reading) -> Point3 {
        point + self.toward * (self.radius - reading.along) - self.across * reading.across
    }
}

impl Target {
    /// How far a point lies past the plane (positive: through it).
    fn past(&self, point: Point3) -> f64 {
        -self.side * (self.normal.dot(Vec3::new(point.x(), point.y(), point.z())) - self.offset)
    }

    /// `[low, high]` along `axis` from `start`, cut to where that line lies
    /// in the region, or `None` where it misses it.
    fn clip(&self, start: Point3, axis: Vec3, mut low: f64, mut high: f64) -> Option<(f64, f64)> {
        if low.is_nan() || high.is_nan() || low > high {
            return None;
        }
        for i in 0..3 {
            let (c, a) = (start.0[i], axis.0[i]);
            let (min, max) = (self.region.min.0[i], self.region.max.0[i]);
            if a == 0.0 {
                if c < min || c > max {
                    return None;
                }
                continue;
            }
            let (one, two) = ((min - c) / a, (max - c) / a);
            low = low.max(one.min(two));
            high = high.min(one.max(two));
        }
        (low <= high).then_some((low, high))
    }
}

/// Which source triangles' boxes each current triangle may reach, so a box
/// query on the source triangles finds every triangle the rulings made.
struct Lineage {
    /// Current triangles that are not just their own source slot.
    origins: BTreeMap<usize, Vec<usize>>,
    /// Source triangle -> current triangles whose sources include it.
    members: BTreeMap<usize, Vec<usize>>,
}

impl Lineage {
    fn origins(&self, t: usize) -> Vec<usize> {
        self.origins.get(&t).cloned().unwrap_or_else(|| vec![t])
    }

    /// The current triangles the source triangles `hits` may have become.
    fn expand(&self, hits: &[usize]) -> Vec<usize> {
        let mut out = Vec::with_capacity(hits.len());
        for &hit in hits {
            out.push(hit);
            if let Some(more) = self.members.get(&hit) {
                out.extend(more.iter().copied());
            }
        }
        out.compact_sort_unstable();
        out.dedup();
        out
    }

    /// Record that `made` came from the sources of `from`.
    fn record(&mut self, from: &[usize], made: &[usize]) {
        let mut sources: Vec<usize> = from.iter().flat_map(|&t| self.origins(t)).collect();
        sources.compact_sort_unstable();
        sources.dedup();
        for &source in &sources {
            self.members
                .entry(source)
                .or_default()
                .extend(made.iter().copied());
        }
        for &t in made {
            if sources.as_slice() != [t] {
                self.origins.insert(t, sources.clone());
            }
        }
    }
}

/// Split the mesh along each ruling and lift the new vertices onto the wall.
/// `faces` is each triangle's face, kept parallel to the triangles.
fn refine(
    mesh: &mut TriangleMesh,
    faces: &mut Vec<u32>,
    rulings: &[Ruling],
    work: &mut RulingWork,
) {
    let count = mesh.indices.len() / 3;
    let boxes: Vec<(usize, Aabb3)> = (0..count)
        .map(|t| {
            let corners = (0..3).map(|k| mesh.positions[mesh.indices[3 * t + k] as usize]);
            (t, Aabb3::from_points(corners))
        })
        .collect();
    let tree = Bvh::build(&boxes);
    let mut lineage = Lineage {
        origins: BTreeMap::new(),
        members: BTreeMap::new(),
    };
    let mut hits = Vec::new();
    for ruling in rulings {
        tree.query_overlap_into(&ruling.strip, &mut hits);
        let triangles = lineage.expand(&hits);
        work.triangles += triangles.len();
        split_along(mesh, faces, ruling, &triangles, &mut lineage, work);
    }
}

fn corners(mesh: &TriangleMesh, t: usize) -> [u32; 3] {
    [0, 1, 2].map(|k| mesh.indices[3 * t + k])
}

const fn key(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

fn split_along(
    mesh: &mut TriangleMesh,
    faces: &mut Vec<u32>,
    ruling: &Ruling,
    triangles: &[usize],
    lineage: &mut Lineage,
    work: &mut RulingWork,
) {
    // The breakthrough, read along the ruling over the wall's own extent
    // (its own triangles' vertices' reach along the axis), where the ruling
    // crosses the plane face's box. It is linear along the ruling, so its
    // ends tell.
    let own = |t: usize| faces.get(t) == Some(&ruling.face);
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for &t in triangles {
        if !own(t) {
            continue;
        }
        for vertex in corners(mesh, t) {
            let point = mesh.positions[vertex as usize];
            if ruling.read(point).is_some() {
                let v = (point - ruling.origin).dot(ruling.axis);
                low = low.min(v);
                high = high.max(v);
            }
        }
    }
    // Each target read on its own box; the ruling is split where any breaks
    // through past the tangency band, as close to the line as the
    // shallowest of those asks (as one ruling per target would split it).
    let mut near = f64::INFINITY;
    for target in &ruling.targets {
        let Some((low, high)) = target.clip(ruling.at(0.0), ruling.axis, low, high) else {
            continue;
        };
        let deepest = target
            .past(ruling.at(low))
            .max(target.past(ruling.at(high)));
        if deepest > ruling.band {
            near = near.min((ON_RULING_FRACTION * deepest).max(16.0 * ruling.on_wall));
        }
    }
    if !near.is_finite() {
        return;
    }

    // The edges the ruling crosses: edges of the wall face's own triangles
    // with both ends on the wall, strictly either side of the ruling and
    // neither on it already, crossing in the strip (so every triangle
    // holding the edge is one of `triangles`). Another face's triangles are
    // never the source of a split: an end cap's chord between rim samples
    // either side of the ruling, or a flat face trimming the wall along a
    // chord (a drill shaved short of the floor), runs inside the wall where
    // the face is not, and lifting it onto the wall would fold the mesh or
    // put back material the trim removed. A rim edge the wall shares with
    // another face is split in both, so the mesh stays conforming.
    let mut crossed: BTreeMap<(u32, u32), Point3> = BTreeMap::new();
    let mut holders: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for &t in triangles {
        let [a, b, c] = corners(mesh, t);
        let wall = own(t);
        for (u, w) in [(a, b), (b, c), (c, a)] {
            let edge = key(u, w);
            holders.entry(edge).or_default().push(t);
            if !wall || crossed.contains_key(&edge) {
                continue;
            }
            let (pa, pb) = (
                mesh.positions[edge.0 as usize],
                mesh.positions[edge.1 as usize],
            );
            let (Some(ra), Some(rb)) = (ruling.read(pa), ruling.read(pb)) else {
                continue;
            };
            if ra.across * rb.across >= 0.0 || ra.across.abs() <= near || rb.across.abs() <= near {
                continue;
            }
            let chord = pa + (pb - pa) * (ra.across / (ra.across - rb.across));
            if contains(&ruling.strip, chord) {
                crossed.insert(edge, chord);
            }
        }
    }
    if crossed.is_empty() {
        return;
    }
    let crossings = |t: usize| {
        let [a, b, c] = corners(mesh, t);
        [(a, b), (b, c), (c, a)]
            .into_iter()
            .filter(|&(u, w)| crossed.contains_key(&key(u, w)))
            .count()
    };
    // A crossed edge between two triangles that each cross the ruling on
    // one other edge (the diagonal of a strip quad) is not split: the quad
    // is cut along the ruling instead, so the ruling is one chain of edges
    // with no vertex in the middle of the strip. Both triangles are the
    // wall's own, so each half of the quad is one face's.
    let mut diagonals: BTreeMap<(u32, u32), [usize; 2]> = BTreeMap::new();
    for &edge in crossed.keys() {
        if let Some(&[first, second]) = holders.get(&edge).map(Vec::as_slice)
            && own(first)
            && own(second)
            && crossings(first) == 2
            && crossings(second) == 2
        {
            diagonals.insert(edge, [first, second]);
        }
    }
    // A triangle holding two diagonals is split edge by edge instead.
    let mut uses: BTreeMap<usize, usize> = BTreeMap::new();
    for pair in diagonals.values() {
        for &t in pair {
            *uses.entry(t).or_default() += 1;
        }
    }
    diagonals.retain(|_, pair| pair.iter().all(|t| uses.get(t) == Some(&1)));

    let mut cuts: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    for (&edge, &chord) in &crossed {
        if diagonals.contains_key(&edge) {
            continue;
        }
        let Some(reading) = ruling.read_any(chord) else {
            continue;
        };
        let (na, nb) = (mesh.normals[edge.0 as usize], mesh.normals[edge.1 as usize]);
        let Ok(index) = u32::try_from(mesh.positions.len()) else {
            return;
        };
        mesh.positions.push(ruling.onto(chord, reading));
        mesh.normals
            .push((na + nb).normalize().unwrap_or(ruling.toward));
        cuts.insert(edge, index);
        work.splits += 1;
    }
    let cut = |u: u32, w: u32| cuts.get(&key(u, w)).copied();

    // Each quad: its boundary walked from the diagonal's first triangle,
    // with the ruling's points on it, cut in two along the ruling.
    let mut done: BTreeSet<usize> = BTreeSet::new();
    for (&edge, &[first, second]) in &diagonals {
        let [a, b, c] = corners(mesh, first);
        // `first` as (u, w, x1) with the diagonal u -> w.
        let (u, w, x1) = if key(a, b) == edge {
            (a, b, c)
        } else if key(b, c) == edge {
            (b, c, a)
        } else {
            (c, a, b)
        };
        let x2 = corners(mesh, second)
            .into_iter()
            .find(|&v| v != u && v != w)
            .unwrap_or(u);
        let mut ring: Vec<u32> = Vec::with_capacity(6);
        let mut marks = Vec::with_capacity(2);
        for (from, to) in [(u, x2), (x2, w), (w, x1), (x1, u)] {
            ring.push(from);
            if let Some(m) = cut(from, to) {
                marks.push(ring.len());
                ring.push(m);
            }
        }
        let [one, two] = marks.as_slice() else {
            continue;
        };
        let (one, two) = (*one, *two);
        let halves = [
            ring[one..=two].to_vec(),
            ring[two..]
                .iter()
                .chain(&ring[..=one])
                .copied()
                .collect::<Vec<_>>(),
        ];
        let mut made: Vec<[u32; 3]> = Vec::with_capacity(4);
        for half in &halves {
            for k in 1..half.len() - 1 {
                made.push([half[0], half[k], half[k + 1]]);
            }
        }
        let slots = place(mesh, faces, &[first, second], &made, ruling.face);
        lineage.record(&[first, second], &slots);
        done.extend([first, second]);
    }

    for &t in triangles {
        if done.contains(&t) {
            continue;
        }
        let [a, b, c] = corners(mesh, t);
        let made = match (cut(a, b), cut(b, c), cut(c, a)) {
            (None, None, None) => continue,
            (Some(m), None, None) => vec![[a, m, c], [m, b, c]],
            (None, Some(m), None) => vec![[b, m, a], [m, c, a]],
            (None, None, Some(m)) => vec![[c, m, b], [m, a, b]],
            (Some(m1), Some(m2), None) => vec![[m1, b, m2], [a, m1, m2], [a, m2, c]],
            (None, Some(m1), Some(m2)) => vec![[m1, c, m2], [b, m1, m2], [b, m2, a]],
            (Some(m2), None, Some(m1)) => vec![[m1, a, m2], [c, m1, m2], [c, m2, b]],
            (Some(ab), Some(bc), Some(ca)) => {
                vec![[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
            }
        };
        let face = faces[t];
        let slots = place(mesh, faces, &[t], &made, face);
        lineage.record(&[t], &slots);
    }
}

/// Write `made` over the triangles `slots`, appending what does not fit, all
/// of face `face`, and return every triangle written.
fn place(
    mesh: &mut TriangleMesh,
    faces: &mut Vec<u32>,
    slots: &[usize],
    made: &[[u32; 3]],
    face: u32,
) -> Vec<usize> {
    let mut written = Vec::with_capacity(made.len());
    for (n, triangle) in made.iter().enumerate() {
        let t = slots.get(n).copied().unwrap_or(mesh.indices.len() / 3);
        if t * 3 == mesh.indices.len() {
            mesh.indices.extend_from_slice(triangle);
            faces.push(face);
        } else {
            mesh.indices[3 * t..3 * t + 3].copy_from_slice(triangle);
            faces[t] = face;
        }
        written.push(t);
    }
    written
}

impl Ruling {
    /// The point of the ruling `v` along the axis from its origin.
    fn at(&self, v: f64) -> Point3 {
        self.origin + self.axis * v + self.toward * self.radius
    }

    /// [`Self::read`] without the on-wall test (a chord point lies inside
    /// the wall by up to the sagitta).
    fn read_any(&self, point: Point3) -> Option<Reading> {
        let offset = point - self.origin;
        let along = offset.dot(self.toward);
        (along > 0.0).then(|| Reading {
            along,
            across: offset.dot(self.across),
        })
    }
}

#[cfg(test)]
#[path = "fallback_rulings_tests.rs"]
mod tests;
