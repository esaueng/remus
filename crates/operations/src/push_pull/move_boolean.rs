//! The verify-after rung of an outward planar face move: the boolean
//! construction of the moved face, for moves whose result does not have the
//! source's topology, accepted only when it matches the edit's reading point
//! by point.
//!
//! The topology-preserving rebuild (`remus_offset`'s planar move) keeps every
//! face, edge and vertex, so it cannot build a move that takes the face past
//! a boss wall it used to cut: the plane no longer meets the cylinder, the
//! edge between them has no replacement, and the rebuild refuses `unproven`
//! ("support-surface intersection produced 1 records and 0 replacement
//! edges"). A part built fresh with the face at its new place has a result
//! (the block grows round the boss), so the refusal is a capability gap.
//!
//! **The reading.** Let the selected faces `F` lie on the plane `n·x = h₀`
//! (`n` their common outward normal) and move by `d > 0`. Every face across
//! an edge of `F` is either a *side*, a plane along `n` whose inner
//! half-space holds all of `F`, or a *boss wall*, an outward cylinder whose
//! axis is across `n` and which is not a blend. The sides' inner half-spaces
//! bound a prism `Q` along `n`; its section on the plane holds `F`, and the
//! rest of the section lies between two rulings of a boss wall, inside it.
//! Moving `F` outward keeps every side on its plane and every boss wall on
//! its cylinder, so the slab `P = Q ∩ {h₀ ≤ n·x ≤ h₀ + d}` fills with
//! material and nothing else changes:
//!
//! `E = S ∪ P`.
//!
//! Where the topology-preserving rebuild builds, its result is this set
//! too. A face across `F` that is anything else (a draft or chamfer leaning
//! on the face, a bore, a round along the move, a side whose half-space
//! cuts `F`, as an L-shaped face's has) has another reading, and the rung
//! declines it.
//!
//! **What the construction understands.** Before the boolean runs, every
//! source face that meets the slab (decided from conservative face boxes) is
//! one the union reads as material it keeps: a side, a boss wall, a plane
//! along `n`, or an outward cylinder across `n`, with no inner loop, no
//! concave edge unless it is a wall neighbour of `F`, and no blend (a blend
//! there would be re-solved by a fresh part, which the union keeps as it
//! is). A plane across `n` meeting the slab (a coplanar face left out of the
//! selection, a face the move would land on) declines too, and so does a
//! blend beside a face the move extends (the selection, a side or a boss
//! wall): a round or chamfer along a block edge the move carries past the
//! boss is re-solved along the longer edge by a fresh part.
//!
//! **Acceptance.** The candidate is the source fused with the prism `P` on a
//! private arena, then unified as a fresh part would be (a boss wall the
//! fuse split along two rulings merges back with one of them kept as its
//! seam); if that is declined, with only its planar faces unified, and last
//! as fused. Each candidate is accepted only when it matches `E` at
//! every sampled point, read without the boolean engine: membership in `S`
//! by the source's exact classifier and point-to-solid distance, membership
//! in `P` in closed form (the largest of its half-space distances, exact
//! inside and at most the distance outside). The checks are the boolean
//! rung's of a partial-wall resize ([`super::wall_boolean`]):
//!
//! - **Soundness.** The candidate is strictly valid, meshes closed and
//!   manifold, and has as many shells as the source, each connected.
//! - **Its surface lies on `E`'s.** Every surface point of the candidate lies
//!   within the band of the boundary of `S` or `P`, and is not decidedly
//!   inside or outside `E`.
//! - **`E`'s surface lies on it.** Every source surface point decidedly
//!   outside `P`, and every sample of `P`'s faces decidedly outside `S`, lies
//!   within the band of the candidate's boundary.
//! - **Material.** Points offset to either side of both bodies' meshes and
//!   of `P`'s faces are in the candidate exactly when they are in `E`,
//!   wherever both readings are decided.
//!
//! The rung runs only on the plain move ([`super::move_faces`]): the
//! journaled move reports a one-to-one face map, which a topology change
//! does not have.

use remus_check::classify::{ClassifyOptions, PreparedSolid};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::wall_boolean::{Side, SourceReader, connected_like_source, side};
use super::wall_witness::clip;
use crate::boolean::{BooleanOp, boolean};
use crate::tessellate::{TriangleMesh, tessellate_solid};
use crate::verify_after::{
    BoundaryGauge, DEFLECTION_REL, Disagreement, SURFACE_ABS, SURFACE_REL, diagonal, disagree,
    sound, surface_points,
};

/// A point is decidedly inside or outside a region only when it stands this
/// many bands from its boundary.
const DECIDE_BANDS: f64 = 16.0;
/// Probes stand this many mesh deflections off a surface.
const PROBE_DEFLECTIONS: f64 = 10.0;
/// At most this many mesh vertices of each body are probed.
const PROBES_PER_BODY: usize = 300;
/// Samples of each face of the slab: along its two directions.
const FACE_STEPS: usize = 16;
/// Every this many samples of the slab's faces is probed.
const PROBE_FACE_STRIDE: usize = 3;

/// The slab the move fills, in a frame on the moved plane: a point `p` has
/// coordinates `s = (p − origin)·u`, `t = (p − origin)·v` and level
/// `w = (p − origin)·n`, and lies in the slab when `a·s + b·t ≤ c` for every
/// `[a, b, c]` of `sides` and `0 ≤ w ≤ distance`.
#[derive(Debug, Clone)]
struct Slab {
    origin: Point3,
    n: Vec3,
    u: Vec3,
    v: Vec3,
    /// The sides' inner half-planes on the section, unit normals.
    sides: Vec<[f64; 3]>,
    /// The section: the sides' half-planes intersected, counter-clockwise.
    section: Vec<[f64; 2]>,
    distance: f64,
}

impl Slab {
    fn local(&self, point: Point3) -> [f64; 3] {
        let d = point - self.origin;
        [d.dot(self.u), d.dot(self.v), d.dot(self.n)]
    }

    fn world(&self, [s, t, w]: [f64; 3]) -> Point3 {
        self.origin + self.u * s + self.v * t + self.n * w
    }

    /// Signed distance bound to the slab: exact inside, at most the
    /// distance outside (the largest of its half-space distances).
    fn signed(&self, [s, t, w]: [f64; 3]) -> f64 {
        self.sides
            .iter()
            .map(|&[a, b, c]| a.mul_add(s, b * t) - c)
            .fold((-w).max(w - self.distance), f64::max)
    }
}

/// A unification of a candidate in place.
type Unify =
    fn(&mut Topology, SolidId) -> Result<crate::heal::UnifyFacesReport, crate::OperationsError>;

/// Build the outward move of the coplanar planar `faces` of `solid` by
/// `distance` with the boolean engine, on a private arena, and accept it
/// only when it matches the edit's reading. See the module docs.
pub(super) fn boolean_rung(
    source: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    seed: u64,
) -> Result<(Topology, SolidId), Disagreement> {
    let slab = read_slab(source, solid, faces, distance)?;
    construction_understands(source, solid, faces, &slab)?;
    let (fused_topo, fused) = construct(source, solid, &slab)?;
    let accept = |topo: &Topology, result: SolidId| -> Result<(), Disagreement> {
        connected_like_source(source, solid, topo, result)?;
        matches_reading(source, solid, topo, result, &slab, seed)
    };
    // The fused body unified, as a fresh part would be: a wall the fuse
    // split along two rulings merges back with one of them kept as its
    // seam. In case a merge is still declined, the candidates are, in
    // order, the fused body with every co-surface group merged, with only
    // its planar groups merged, and as fused; each is checked on its own
    // and the first accepted is kept.
    let mut declines = Vec::new();
    let unifies: [(&str, Unify); 2] = [
        ("unified", crate::heal::unify_faces_checked_keeping_seams),
        ("planes unified", crate::heal::unify_planar_faces_checked),
    ];
    for (name, unify) in unifies {
        let mut topo = Topology::new();
        let candidate = crate::copy::copy_solid_between(&fused_topo, &mut topo, fused)?;
        let reason = match unify(&mut topo, candidate) {
            // A reverted merge leaves the fused body, which is a later
            // candidate in its own right.
            Ok(report) if report.reverted => "the merge failed strict validation".to_string(),
            Ok(_) => match accept(&topo, candidate) {
                Ok(()) => return Ok((topo, candidate)),
                Err(Disagreement(reason)) => reason,
            },
            Err(error) => format!("move boolean unify: {error}"),
        };
        declines.push(format!("{name}: {reason}"));
    }
    accept(&fused_topo, fused).map_err(|Disagreement(reason)| {
        declines.push(format!("fused: {reason}"));
        Disagreement(declines.join("; "))
    })?;
    Ok((fused_topo, fused))
}

/// The selection's plane, its sides and the slab they bound, after checking
/// every face across the selection is a side or a boss wall.
#[allow(clippy::too_many_lines)]
fn read_slab(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<Slab, Disagreement> {
    let tolerance = Tolerance::new();
    if !distance.is_finite() || distance <= tolerance.linear {
        return disagree("the move is not outward");
    }
    let Some(&first) = faces.first() else {
        return disagree("the move selects no face");
    };
    let normal = |face: FaceId| -> Result<Vec3, Disagreement> {
        let data = topo.face(face)?;
        let (FaceSurface::Plane { .. }, Some(normal)) =
            (data.surface(), data.effective_plane_normal())
        else {
            return disagree("a selected face is not planar");
        };
        Ok(super::unit(normal)?)
    };
    let n = normal(first)?;
    let selected: std::collections::BTreeSet<usize> =
        faces.iter().map(|face| face.index()).collect();
    let mut points: Vec<Point3> = Vec::new();
    for &face in faces {
        if normal(face)?.dot(n) < 1.0 - tolerance.angular {
            return disagree("the selected faces do not share an outward normal");
        }
        let data = topo.face(face)?;
        if !data.inner_wires().is_empty() {
            return disagree("a selected face has an inner loop");
        }
        for edge in face_edges(topo, face)? {
            let data = topo.edge(edge)?;
            if !matches!(data.curve(), EdgeCurve::Line) {
                return disagree("a selected face has an edge that is not a line");
            }
            points.push(topo.vertex(data.start())?.point());
            points.push(topo.vertex(data.end())?.point());
        }
    }
    let origin = points[0];
    let scale = points
        .iter()
        .map(|point| (*point - origin).length())
        .fold(distance, f64::max);
    let origin_scale = origin.0.iter().fold(scale, |a, b| a.max(b.abs()));
    let on = origin_scale.mul_add(1e-12, tolerance.linear);
    if points
        .iter()
        .any(|point| (*point - origin).dot(n).abs() > on)
    {
        return disagree("the selected faces are not coplanar");
    }
    let u = {
        let seed = if n.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        super::unit(seed - n * seed.dot(n))?
    };
    let v = n.cross(u);

    let adjacency = AdjacencyIndex::build(topo, solid)?;
    // A plane along `n` as a half-plane `a s + b t ≤ c` on the section.
    let half_plane = |face: FaceId| -> Result<Option<[f64; 3]>, Disagreement> {
        let data = topo.face(face)?;
        let (FaceSurface::Plane { normal, d }, Some(m)) =
            (data.surface(), data.effective_plane_normal())
        else {
            return Ok(None);
        };
        let m = super::unit(m)?;
        if m.dot(n).abs() > tolerance.angular {
            return Ok(None);
        }
        // `m · x = offset` on the plane, with `m` the outward normal.
        let signed = if m.dot(*normal) >= 0.0 { *d } else { -*d };
        let offset = signed / normal.length();
        let (a, b) = (m.dot(u), m.dot(v));
        let length = a.hypot(b);
        Ok(Some([
            a / length,
            b / length,
            (offset - m.dot(origin - Point3::new(0.0, 0.0, 0.0))) / length,
        ]))
    };
    let holds_selection = |[a, b, c]: [f64; 3]| {
        points.iter().all(|point| {
            let d = *point - origin;
            a.mul_add(d.dot(u), b * d.dot(v)) - c <= on
        })
    };

    // Across each edge of the selection: a side, a plane along `n` that
    // notches the selection (a boss cap below the face's top), or a boss
    // wall. The selection's edges across a notch or a wall bound the part
    // of the section the selection leaves out.
    let mut sides: std::collections::BTreeMap<usize, [f64; 3]> = std::collections::BTreeMap::new();
    let mut walls: Vec<FaceId> = Vec::new();
    let mut boss: Option<remus_math::surfaces::CylindricalSurface> = None;
    let mut notch_points: Vec<Point3> = Vec::new();
    for &face in faces {
        for edge in face_edges(topo, face)? {
            for &neighbour in adjacency.faces_for_edge(edge) {
                if selected.contains(&neighbour.index()) {
                    continue;
                }
                let data = topo.face(neighbour)?;
                let notch = match data.surface() {
                    FaceSurface::Plane { .. } => {
                        let Some(plane) = half_plane(neighbour)? else {
                            return disagree("a face across the selection leans on it");
                        };
                        if holds_selection(plane) {
                            sides.insert(neighbour.index(), plane);
                            false
                        } else {
                            true
                        }
                    }
                    FaceSurface::Cylinder(cylinder) => {
                        if data.is_reversed() {
                            return disagree("a face across the selection is a bore");
                        }
                        let axis = super::unit(cylinder.axis())?;
                        if axis.dot(n).abs() > tolerance.angular {
                            return disagree("a cylinder across the selection is not across it");
                        }
                        if let Some(known) = &boss {
                            let offset = cylinder.origin() - known.origin();
                            let off_axis = offset - known.axis() * offset.dot(known.axis());
                            if axis.cross(known.axis()).length() > tolerance.angular
                                || (cylinder.radius() - known.radius()).abs() > on
                                || off_axis.length() > on
                            {
                                return disagree("the selection meets more than one boss wall");
                            }
                        } else {
                            boss = Some(cylinder.clone());
                        }
                        if !walls.contains(&neighbour) {
                            if super::blend_support::is_blend_support(
                                topo, solid, &adjacency, neighbour,
                            ) {
                                return disagree("a cylinder across the selection is a blend");
                            }
                            walls.push(neighbour);
                        }
                        true
                    }
                    FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_) => {
                        return disagree("a face across the selection is not a plane or cylinder");
                    }
                };
                if notch {
                    let data = topo.edge(edge)?;
                    notch_points.push(topo.vertex(data.start())?.point());
                    notch_points.push(topo.vertex(data.end())?.point());
                }
            }
        }
    }
    // Past a boss wall the selection runs into, the block's sides are the
    // planes along `n` beside the wall that hold the selection.
    let mut wall_levels = [f64::INFINITY, f64::NEG_INFINITY];
    for &wall in &walls {
        let Some(cylinder) = &boss else {
            return disagree("a boss wall has no cylinder");
        };
        let axis = super::unit(cylinder.axis())?;
        for edge in face_edges(topo, wall)? {
            let data = topo.edge(edge)?;
            match data.curve() {
                EdgeCurve::Line => {}
                EdgeCurve::Circle(circle)
                    if circle.normal().cross(axis).length() <= tolerance.angular => {}
                EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => {
                    return disagree("a boss wall has an edge off its rulings and rims");
                }
            }
            for vertex in [data.start(), data.end()] {
                let level = (topo.vertex(vertex)?.point() - cylinder.origin()).dot(axis);
                wall_levels = [wall_levels[0].min(level), wall_levels[1].max(level)];
            }
            for &beside in adjacency.faces_for_edge(edge) {
                if beside == wall || selected.contains(&beside.index()) {
                    continue;
                }
                if let Some(plane) = half_plane(beside)?
                    && holds_selection(plane)
                {
                    sides.insert(beside.index(), plane);
                }
            }
        }
    }
    if sides.len() < 3 {
        return disagree("the selection's sides bound no prism");
    }
    // A chamfer or round on a face the move extends, or across one, would
    // be re-solved by a fresh part along the extended edges (a rounded top
    // edge carried on past the boss), which the union does not do.
    let mut extended: std::collections::BTreeSet<usize> = sides.keys().copied().collect();
    extended.extend(walls.iter().map(|wall| wall.index()));
    extended.extend(faces.iter().map(|face| face.index()));
    let mut near = extended.clone();
    for &index in &extended {
        let Some(face) = topo.face_id_from_index(index) else {
            return disagree("a face the move extends is not in the arena");
        };
        for edge in face_edges(topo, face)? {
            near.extend(
                adjacency
                    .faces_for_edge(edge)
                    .iter()
                    .map(|face| face.index()),
            );
        }
    }
    for index in near {
        if selected.contains(&index) || walls.iter().any(|wall| wall.index() == index) {
            // The walls were read above; the selection is a plane the move
            // replaces.
            continue;
        }
        let Some(face) = topo.face_id_from_index(index) else {
            return disagree("a face beside the move is not in the arena");
        };
        if super::blend_support::is_blend_support(topo, solid, &adjacency, face) {
            return disagree("a face the move extends meets a blend");
        }
    }
    // The sides' half-planes clipped from a square far round the selection;
    // a section that reaches the square's edge is unbounded.
    let half = 4.0 * scale;
    let mut section = vec![[-half, -half], [half, -half], [half, half], [-half, half]];
    for &[a, b, c] in sides.values() {
        section = clip(&section, [a, b], c);
        if section.len() < 3 {
            return disagree("the selection's sides bound no section");
        }
    }
    if section
        .iter()
        .any(|&[s, t]| s.abs().max(t.abs()) >= half * (1.0 - 1e-9))
    {
        return disagree("the selection's sides bound an open section");
    }
    // A side through a corner of the section leaves that corner twice.
    let mut corners: Vec<[f64; 2]> = Vec::with_capacity(section.len());
    for corner in section {
        if corners
            .last()
            .is_none_or(|last| (corner[0] - last[0]).hypot(corner[1] - last[1]) > on)
        {
            corners.push(corner);
        }
    }
    while corners.len() > 1 && {
        let (a, b) = (corners[0], corners[corners.len() - 1]);
        (a[0] - b[0]).hypot(a[1] - b[1]) <= on
    } {
        corners.pop();
    }
    if corners.len() < 3 {
        return disagree("the selection's sides bound no section");
    }
    let section = corners;

    // The part of the section the selection leaves out lies inside the boss.
    // Its corners are corners of the section that are not the selection's,
    // and ends of the selection's edges across a notch or a wall; a polygon
    // lies in the convex hull of its corners, and the boss wall's cylinder
    // between its levels is convex, so the corners decide.
    let to_world = |[s, t]: [f64; 2]| origin + u * s + v * t;
    let mut left_out: Vec<Point3> = notch_points;
    for &corner in &section {
        let point = to_world(corner);
        if !points
            .iter()
            .any(|vertex| (*vertex - point).length() <= 10.0 * on)
        {
            left_out.push(point);
        }
    }
    if !left_out.is_empty() {
        let Some(cylinder) = &boss else {
            return disagree("the selection leaves out part of its section with no boss there");
        };
        let axis = super::unit(cylinder.axis())?;
        for point in left_out {
            let offset = point - cylinder.origin();
            let level = offset.dot(axis);
            let radial = (offset - axis * level).length();
            if radial > cylinder.radius() + on
                || level < wall_levels[0] - on
                || level > wall_levels[1] + on
            {
                return disagree("the selection leaves out part of its section outside the boss");
            }
        }
    }
    Ok(Slab {
        origin,
        n,
        u,
        v,
        sides: sides.into_values().collect(),
        section,
        distance,
    })
}

/// Every source face whose box meets the slab is one the union reads as
/// material it keeps. See the module docs.
fn construction_understands(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    slab: &Slab,
) -> Result<(), Disagreement> {
    let angular = Tolerance::new().angular;
    let selected: std::collections::BTreeSet<usize> =
        faces.iter().map(|face| face.index()).collect();
    let mut neighbours = std::collections::BTreeSet::new();
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    for &face in faces {
        for edge in face_edges(topo, face)? {
            for &other in adjacency.faces_for_edge(edge) {
                neighbours.insert(other.index());
            }
        }
    }
    let extent = slab
        .section
        .iter()
        .fold(slab.distance, |a, &[s, t]| a.max(s.abs()).max(t.abs()));
    let margin = extent.mul_add(1e-4, 1e-6);
    let probe = 1e-4 * extent;
    for face in solid_faces(topo, solid)? {
        if selected.contains(&face.index()) || neighbours.contains(&face.index()) {
            continue;
        }
        let bounds = crate::measure::face_bounding_box(topo, face)?;
        let corners: Vec<[f64; 3]> = (0..8)
            .map(|corner| {
                let pick = |bit: usize, low: f64, high: f64| {
                    if corner & bit == 0 { low } else { high }
                };
                slab.local(Point3::new(
                    pick(1, bounds.min.x(), bounds.max.x()),
                    pick(2, bounds.min.y(), bounds.max.y()),
                    pick(4, bounds.min.z(), bounds.max.z()),
                ))
            })
            .collect();
        let below = corners.iter().all(|&[_, _, w]| w < -margin);
        let above = corners.iter().all(|&[_, _, w]| w > slab.distance + margin);
        let beside = slab.sides.iter().any(|&[a, b, c]| {
            corners
                .iter()
                .all(|&[s, t, _]| a.mul_add(s, b * t) - c > margin)
        });
        if below || above || beside {
            continue;
        }
        let data = topo.face(face)?;
        let read = match data.surface() {
            FaceSurface::Plane { .. } => data
                .effective_plane_normal()
                .is_some_and(|m| m.normalize().is_ok_and(|m| m.dot(slab.n).abs() <= angular)),
            FaceSurface::Cylinder(cylinder) => {
                !data.is_reversed()
                    && cylinder
                        .axis()
                        .normalize()
                        .is_ok_and(|axis| axis.dot(slab.n).abs() <= angular)
            }
            FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => false,
        };
        if !read || !data.inner_wires().is_empty() {
            return disagree("a face the slab reaches is not one the union reads");
        }
        if super::blend_support::is_blend_support(topo, solid, &adjacency, face) {
            return disagree("a face the slab reaches is a blend");
        }
        for edge in face_edges(topo, face)? {
            if adjacency
                .faces_for_edge(edge)
                .iter()
                .all(|&other| other == face)
            {
                // The face's own seam.
                continue;
            }
            let relation = crate::query::edge_concavity(topo, solid, edge, probe)?;
            if !matches!(
                relation,
                crate::query::EdgeConcavity::Convex | crate::query::EdgeConcavity::Tangent
            ) {
                return disagree("a face the slab reaches has an edge that is not convex");
            }
        }
    }
    Ok(())
}

/// The source fused with the slab, on a private arena.
fn construct(
    source: &Topology,
    solid: SolidId,
    slab: &Slab,
) -> Result<(Topology, SolidId), Disagreement> {
    let step = |name: &'static str| {
        move |error: crate::OperationsError| Disagreement(format!("move boolean {name}: {error}"))
    };
    let mut scratch = Topology::new();
    let copied =
        crate::copy::copy_solid_between_with_entity_map(source, &mut scratch, solid)?.solid;
    let floor: Vec<Point3> = slab
        .section
        .iter()
        .map(|&[s, t]| slab.world([s, t, 0.0]))
        .collect();
    let profile =
        remus_topology::builder::make_planar_face(&mut scratch, &floor, Tolerance::new().linear)?;
    let prism = crate::extrude::extrude(&mut scratch, profile, slab.n, slab.distance)
        .map_err(step("prism"))?;
    let result = boolean(&mut scratch, BooleanOp::Fuse, copied, prism).map_err(step("fuse"))?;
    Ok((scratch, result))
}

fn prepare(topo: &Topology, solid: SolidId) -> Result<PreparedSolid<'_>, Disagreement> {
    PreparedSolid::prepare(topo, solid)
        .map_err(|error| Disagreement(format!("classifier preparation failed: {error}")))
}

/// The side of `E = S ∪ P` from the sides of `S` and `P`.
const fn reading_side(s: Side, p: Side) -> Side {
    match (s, p) {
        (Side::In, _) | (_, Side::In) => Side::In,
        (Side::Out, Side::Out) => Side::Out,
        _ => Side::Near,
    }
}

/// The candidate's surface is the boundary of `E`, and its material is
/// `E`'s, at every sampled point. See the module docs.
#[allow(clippy::too_many_lines)]
fn matches_reading(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    result: SolidId,
    slab: &Slab,
    seed: u64,
) -> Result<(), Disagreement> {
    let part = diagonal(topo, result)?.max(diagonal(source, solid)?);
    let deflection = part * DEFLECTION_REL;
    let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
    let decide = DECIDE_BANDS * band;
    let result_mesh = sound(topo, result, deflection, "the result")?;
    let source_mesh = tessellate_solid(source, solid, deflection)?;
    let options = ClassifyOptions {
        tolerance: band,
        ..ClassifyOptions::default()
    };
    let mut source_reader = SourceReader::new(
        BoundaryGauge::new(source, solid, band)?,
        prepare(source, solid)?,
        options.clone(),
        band,
        decide,
    );
    let mut result_reader = SourceReader::new(
        BoundaryGauge::new(topo, result, band)?,
        prepare(topo, result)?,
        options,
        band,
        decide,
    );

    // The candidate's surface lies on E's.
    for point in surface_points(topo, result, &result_mesh, seed)? {
        let p = slab.signed(slab.local(point));
        let to_source = source_reader.gauge_distance(point)?;
        if to_source > band && p.abs() > band {
            return disagree(format!(
                "a result surface point lies off the edit's boundary ({:e})",
                to_source.min(p.abs())
            ));
        }
        let s = source_reader.side_at(point, to_source)?;
        match reading_side(s, side(p, decide)) {
            Side::In => return disagree("a result surface point lies inside the edit's body"),
            Side::Out => return disagree("a result surface point lies outside the edit's body"),
            Side::Near => {}
        }
    }

    // E's surface lies on the candidate's.
    let mut covered = |point: Point3, what: &str| -> Result<(), Disagreement> {
        let distance = result_reader.gauge_distance(point)?;
        if distance > band {
            return disagree(format!(
                "a point of the edit's boundary on {what} lies off the result ({distance:e})"
            ));
        }
        Ok(())
    };
    for point in surface_points(source, solid, &source_mesh, seed ^ 0x5EED)? {
        if slab.signed(slab.local(point)) > decide {
            covered(point, "the source")?;
        }
    }
    let boundary = slab_boundary(slab, seed);
    for &local in &boundary {
        let point = slab.world(local);
        if source_reader.side(point)? == Side::Out {
            covered(point, "the slab")?;
        }
    }

    // Material agrees on both sides of both surfaces.
    let step = PROBE_DEFLECTIONS * deflection;
    let mut probes: Vec<Point3> = Vec::new();
    let mut offsets = |mesh: &TriangleMesh, seed: u64| {
        let stride = mesh.positions.len().div_ceil(PROBES_PER_BODY).max(1);
        #[allow(clippy::cast_possible_truncation)]
        let first = (seed % stride as u64) as usize;
        for (point, normal) in mesh
            .positions
            .iter()
            .zip(&mesh.normals)
            .skip(first)
            .step_by(stride)
        {
            if let Ok(normal) = normal.normalize() {
                probes.push(*point + normal * step);
                probes.push(*point - normal * step);
            }
        }
    };
    offsets(&result_mesh, seed);
    offsets(&source_mesh, seed.rotate_left(17));
    for (local, normal) in slab_boundary_normals(slab, &boundary)
        .into_iter()
        .step_by(PROBE_FACE_STRIDE)
    {
        let point = slab.world(local);
        probes.push(point + normal * step);
        probes.push(point - normal * step);
    }
    for point in probes {
        let p = side(slab.signed(slab.local(point)), decide);
        // The source is read only where the slab leaves the side open.
        let expected = if p == Side::In {
            Side::In
        } else {
            reading_side(source_reader.side(point)?, p)
        };
        if expected == Side::Near {
            continue;
        }
        let actual = result_reader.side(point)?;
        if actual != Side::Near && actual != expected {
            return disagree(format!(
                "the result has {} material at a probe where the edit's reading has {}",
                if actual == Side::In { "" } else { "no" },
                if expected == Side::In { "some" } else { "none" },
            ));
        }
    }
    Ok(())
}

/// Samples of the slab's faces in its frame: a grid over each side's
/// rectangle and over the far cap (the near cap lies on the selection and
/// the material behind it). Sample points stand off the faces' edges.
fn slab_boundary(slab: &Slab, seed: u64) -> Vec<[f64; 3]> {
    #[allow(clippy::cast_precision_loss)]
    let phase = (seed % 997) as f64 / 997.0;
    #[allow(clippy::cast_precision_loss)]
    let fraction = |index: usize| (index as f64 + 0.25 + 0.5 * phase) / FACE_STEPS as f64;
    let mut points = Vec::new();
    let count = slab.section.len();
    for index in 0..count {
        let [s0, t0] = slab.section[index];
        let [s1, t1] = slab.section[(index + 1) % count];
        for i in 0..FACE_STEPS {
            let a = fraction(i);
            for j in 0..FACE_STEPS {
                let w = slab.distance * fraction(j);
                points.push([(s1 - s0).mul_add(a, s0), (t1 - t0).mul_add(a, t0), w]);
            }
        }
    }
    // The far cap: a fan of rings about the section's vertex centroid.
    #[allow(clippy::cast_precision_loss)]
    let centre = slab.section.iter().fold([0.0, 0.0], |[a, b], &[s, t]| {
        [a + s / count as f64, b + t / count as f64]
    });
    for index in 0..count {
        let [s0, t0] = slab.section[index];
        let [s1, t1] = slab.section[(index + 1) % count];
        for i in 0..FACE_STEPS {
            let along = fraction(i);
            let edge = [(s1 - s0).mul_add(along, s0), (t1 - t0).mul_add(along, t0)];
            for j in 0..FACE_STEPS {
                let out = fraction(j);
                points.push([
                    (edge[0] - centre[0]).mul_add(out, centre[0]),
                    (edge[1] - centre[1]).mul_add(out, centre[1]),
                    slab.distance,
                ]);
            }
        }
    }
    points
}

/// Each slab boundary sample with its face's outward normal in world
/// coordinates (the order of [`slab_boundary`]).
fn slab_boundary_normals(slab: &Slab, boundary: &[[f64; 3]]) -> Vec<([f64; 3], Vec3)> {
    let count = slab.section.len();
    let per_face = FACE_STEPS * FACE_STEPS;
    boundary
        .iter()
        .enumerate()
        .map(|(index, &local)| {
            let face = index / per_face;
            let normal = if face < count {
                let [s0, t0] = slab.section[face];
                let [s1, t1] = slab.section[(face + 1) % count];
                // The section runs counter-clockwise: its outward normal is
                // the edge direction turned clockwise.
                let (ds, dt) = (s1 - s0, t1 - t0);
                let length = ds.hypot(dt).max(f64::MIN_POSITIVE);
                slab.u * (dt / length) - slab.v * (ds / length)
            } else {
                slab.n
            };
            (local, normal)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use crate::primitives::{make_box, make_cylinder};
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;

    /// Seed 89, rung 4 of the edit-qualify generator: a block whose `x_max`
    /// face at 46 cuts a boss (r8.25 at (42, 57.75), as tall as the block).
    fn seed_89() -> (Topology, SolidId, Vec<FaceId>) {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 53.0, 69.0, 26.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(-7.0, -3.0, 0.0)).unwrap();
        let boss = make_cylinder(&mut topo, 8.25, 26.0).unwrap();
        transform_solid(&mut topo, boss, &Mat4::translation(42.0, 57.75, 0.0)).unwrap();
        let body = crate::compound_ops::fuse_solids(&mut topo, &[block, boss]).unwrap();
        crate::heal::unify_faces_checked(&mut topo, body).unwrap();
        let faces = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { normal, d }
                        if normal.x().abs() > 0.5 && (d / normal.x() - 46.0).abs() < 1e-9)
            })
            .collect();
        (topo, body, faces)
    }

    /// The reading's own construction is accepted; one built a little too
    /// far, or not far enough, is not.
    #[test]
    fn acceptance_tells_the_slab_from_a_slightly_different_one() {
        let (topo, solid, faces) = seed_89();
        let slab = read_slab(&topo, solid, &faces, 5.25).unwrap();
        construction_understands(&topo, solid, &faces, &slab).unwrap();
        let (built, result) = construct(&topo, solid, &slab).unwrap();
        matches_reading(&topo, solid, &built, result, &slab, 7).unwrap();
        for distance in [5.25 - 0.05, 5.25 + 0.05] {
            let mut off = slab.clone();
            off.distance = distance;
            let (built, result) = construct(&topo, solid, &off).unwrap();
            assert!(
                matches_reading(&topo, solid, &built, result, &slab, 7).is_err(),
                "a slab {distance} deep is accepted for one 5.25 deep"
            );
        }
    }

    /// An inward move is not the rung's: it removes material.
    #[test]
    fn an_inward_move_is_declined() {
        let (topo, solid, faces) = seed_89();
        assert!(read_slab(&topo, solid, &faces, -5.25).is_err());
    }
}
