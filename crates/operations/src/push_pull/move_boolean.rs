//! The verify-after rung of a planar face move: the boolean construction of
//! the moved face, for moves whose result does not have the source's
//! topology, accepted only when it matches the edit's reading point by
//! point. This module reads an outward move; a move into the body past a
//! boss it uncovers is read by [`inward`].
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
//! an edge of `F` is a *side*, a plane along `n` whose inner half-space holds
//! all of `F`; a *boss wall*, an outward cylinder whose axis is across `n`
//! and which is not a blend; or another plane along `n` (a boss cap). The
//! sides' inner half-spaces bound a prism `Q` along `n`, square to the
//! plane: a side may lean off square only so far that, over the slab's
//! depth and the selection's extent, it stays within a tenth of the linear
//! tolerance of the prism's side. On the plane, `Q`'s section is `F` and a
//! part `L` that `F` leaves out (the boss's chord, a cap's segment), and
//! `L` is proven material of the source *on the plane*: the section and
//! `F`'s edges cut the plane into trapezoids, each wholly in `F` or in `L`;
//! over each trapezoid of `L` no source face meets the plane (a plane's or
//! a cross-axis cylinder's trace on it misses the trapezoid; any other face
//! lies on the plane's outer side), so the trapezoid is wholly inside or
//! wholly outside the source, and its midpoint, classified exactly, must be
//! inside. A notch or a gap between two bosses that the selection leaves
//! out is not material, and the rung declines. The face moved outward then
//! sweeps the whole section, and the slab
//! `P = Q ∩ {h₀ ≤ n·x ≤ h₀ + d}` fills with material:
//!
//! `E = S ∪ P`.
//!
//! Where the topology-preserving rebuild builds, its result is this set
//! too. A face across `F` that is anything else (a draft or chamfer leaning
//! on the face, a bore, a round along the move, a side whose half-space
//! cuts `F`, as an L-shaped face's has) has another reading, and the rung
//! declines it. So does an edge between two selected faces: the faces are a
//! partition of the moved plane the edit keeps, and `P` has one cap that
//! would erase it. Selected faces that share no edge (a face the boss
//! splits) leave no edge between them on the plane.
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
//! **The candidate.** The source fused with the prism `P` on a private
//! arena, then finished in turn: unified as a fresh part would be (a boss
//! wall the fuse split along two rulings merges back with one of them kept
//! as its seam), with only its planar faces unified, and as fused. A merge
//! never joins faces that come from two source faces: each fused face is
//! traced to the one source face a point well inside it lies on, or to none
//! (a face of the slab), and a group holding two source faces, or a face
//! that cannot be traced, stays unmerged, so faces distinct in the source
//! (an imprint) stay distinct. Straight edges the fuse split at a vertex
//! that carries nothing else are joined, but never at a source vertex the
//! move leaves in place (a split the caller placed on an untouched edge).
//!
//! **Acceptance.** A candidate is accepted only when it matches `E` at
//! every sampled point, read without the boolean engine, and agrees with an
//! independently built witness:
//!
//! - **Soundness.** The candidate is strictly valid, meshes closed and
//!   manifold, and has as many shells as the source, each connected. Every
//!   edge lies on each planar or cylindrical face it bounds, by a
//!   closed-form bound over its whole curve (the strict validator reads
//!   vertices only, and the boolean engine can leave a chord where a section
//!   met a cylinder wall along a line); an edge the source carries unchanged
//!   is its own, and a new edge with no closed-form bound declines.
//! - **Its surface lies on `E`'s.** Every vertex, edge point, sampled mesh
//!   vertex and point inside every face of the candidate lies within the
//!   band of the boundary of `S` or `P`, and is not decidedly inside or
//!   outside `E` (membership in `S` by the source's exact classifier and
//!   point-to-solid distance, in `P` in closed form: the largest of its
//!   half-space distances, exact inside and at most the distance outside).
//! - **`E`'s surface lies on it.** Every source surface point decidedly
//!   outside `P`, and every sample of `P`'s faces decidedly outside `S`, lies
//!   within the band of the candidate's boundary.
//! - **Material.** Points offset to either side of both bodies' meshes and
//!   of `P`'s faces are in the candidate exactly when they are in `E`,
//!   wherever both readings are decided.
//! - **A witness agrees.** The edit is built again from the source another
//!   way: with the slab's prism started behind the moved plane, inside the
//!   source, so the operands overlap where the candidate's touch, or failing
//!   that with the slab fused in two halves; finished as the candidate was,
//!   it passes [`crate::verify_after::bodies_agree`] with the candidate
//!   (census, volume, exact distances from each body's vertices, edge
//!   points and mesh vertices to the other's boundary, and the same vertex
//!   and edge layout, within the bodies' own tolerances).
//!
//! The rung runs only on the plain move ([`super::move_faces`]): the
//! journaled move reports a one-to-one face map, which a topology change
//! does not have.

use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::wall_boolean::{Side, SourceReader, connected_like_source, side};

mod inward;
use super::wall_witness::clip;
use crate::boolean::{BooleanOp, boolean};
use crate::tessellate::{TriangleMesh, tessellate_solid};
use crate::verify_after::{
    BoundaryGauge, DEFLECTION_REL, Disagreement, SURFACE_ABS, SURFACE_REL, bodies_agree, diagonal,
    disagree, sound, surface_points,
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
/// A side's plane may stand off the prism's square side by at most this
/// fraction of the linear tolerance anywhere over the slab.
const LEAN_TOLERANCE: f64 = 0.1;
/// A face is told by a point at least this many mesh deflections inside it.
const DESCENT_DEFLECTIONS: f64 = 10.0;
/// At most this many interior points of each result face are read.
const FACE_POINTS: usize = 8;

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
    /// The source faces the sides lie on.
    side_faces: Vec<usize>,
    /// Points this close to the moved plane lie on it.
    on: f64,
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

/// Build the outward move of the coplanar planar `faces` of `solid` by
/// `distance` with the boolean engine, on a private arena, and accept it
/// only when it matches the edit's reading and an independently built
/// witness. See the module docs.
pub(super) fn boolean_rung(
    source: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    seed: u64,
) -> Result<(Topology, SolidId), Disagreement> {
    if distance < 0.0 {
        return inward::rung(source, solid, faces, -distance, seed);
    }
    let slab = read_slab(source, solid, faces, distance)?;
    construction_understands(source, solid, faces, &slab)?;
    let depth = witness_depth(source, solid, faces, &slab)?;
    let (fused_topo, fused) = construct(source, solid, &slab, &[(0.0, slab.distance)])?;
    let part = diagonal(source, solid)?.max(diagonal(&fused_topo, fused)?);
    let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
    let deflection = part * DEFLECTION_REL;
    let fused_descents = descent(source, solid, &fused_topo, fused, band, deflection)?;
    let fixed = fixed_vertices(source, solid, faces)?;
    // The witnesses are built only as far as one is needed, and once.
    let mut witnesses: Vec<Option<Result<Built, Disagreement>>> =
        WITNESSES.iter().map(|_| None).collect();
    let mut declines = Vec::new();
    // In order, the fused body unified as a fresh part would be (a wall the
    // fuse split along two rulings merges back with one of them kept as its
    // seam), with only its planar faces unified, and as fused. Each is
    // accepted only when it matches the edit's reading and a witness
    // finished the same way; the first accepted is kept.
    for finish in [Finish::Unified, Finish::PlanesUnified, Finish::Fused] {
        let mut attempt = || -> Result<(Topology, SolidId), Disagreement> {
            let (topo, candidate) = finish.finished(&fused_topo, fused, &fused_descents, &fixed)?;
            let finished = WITNESSES
                .iter()
                .zip(witnesses.iter_mut())
                .map(|(&witness, cached)| {
                    let built = cached.get_or_insert_with(|| {
                        let (topo, body) = witness.build(source, solid, &slab, depth)?;
                        let descents = descent(source, solid, &topo, body, band, deflection)?;
                        Ok((topo, body, descents))
                    });
                    let finished = match built {
                        Ok((witness_topo, body, descents)) => {
                            finish.finished(witness_topo, *body, descents, &fixed)
                        }
                        Err(Disagreement(reason)) => Err(Disagreement(reason.clone())),
                    };
                    (witness, finished)
                });
            accepted(source, solid, &slab, seed, &topo, candidate, finished)?;
            Ok((topo, candidate))
        };
        match attempt() {
            Ok(accepted) => return Ok(accepted),
            Err(Disagreement(reason)) => declines.push(format!("{}: {reason}", finish.name())),
        }
    }
    disagree(declines.join("; "))
}

/// A witness's fused body with the [`Descent`] of its faces.
type Built = (
    Topology,
    SolidId,
    std::collections::BTreeMap<usize, Descent>,
);

/// A finished witness, or why it could not be built.
type Finished = (Witness, Result<(Topology, SolidId), Disagreement>);

/// The candidate is accepted: it is sound and connected like the source,
/// matches the edit's reading at every sampled point, and agrees with one
/// of the `witnesses` (census, volume, and exact distances from each body's
/// vertices, edge points and mesh vertices to the other's boundary).
fn accepted(
    source: &Topology,
    solid: SolidId,
    slab: &Slab,
    seed: u64,
    topo: &Topology,
    candidate: SolidId,
    witnesses: impl IntoIterator<Item = Finished>,
) -> Result<(), Disagreement> {
    connected_like_source(source, solid, topo, candidate)?;
    matches_reading(source, solid, topo, candidate, slab, seed)?;
    let mut disagreements = Vec::new();
    for (witness, built) in witnesses {
        let agreed = built.and_then(|(witness_topo, body)| {
            bodies_agree(topo, candidate, &witness_topo, body, seed)
        });
        match agreed {
            Ok(()) => return Ok(()),
            Err(Disagreement(reason)) => {
                disagreements.push(format!("witness {witness:?}: {reason}"));
            }
        }
    }
    disagree(disagreements.join("; "))
}

/// The selection's plane, its sides and the slab they bound, after checking
/// every face across the selection is a side or a boss wall.
fn read_slab(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<Slab, Disagreement> {
    let section = read_section(topo, solid, faces, distance, Way::Outward)?;
    left_out_is_material(topo, solid, faces, &section.slab, &section.edges)?;
    Ok(section.slab)
}

/// Which way the selection moves.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Way {
    /// Along its outward normal: the slab fills.
    Outward,
    /// Into the body: the slab empties but for the bosses it keeps
    /// ([`inward`]).
    Inward,
}

/// The selection's section, read on its plane by [`read_section`].
struct Section {
    /// The slab over the section, from the selection's plane outward by the
    /// move's magnitude.
    slab: Slab,
    /// The selection's edges in the section's frame, each face's own.
    edges: Vec<[[f64; 2]; 2]>,
    /// Planes along `n` across a selection edge that do not hold the
    /// selection (a boss cap below the face's top), by face index.
    notches: Vec<usize>,
}

/// The selection's plane, its sides and the slab they bound over `distance`
/// (the move's magnitude), after checking every face across the selection
/// is a side, a boss wall or a plane along the move.
#[allow(clippy::too_many_lines)]
fn read_section(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    way: Way,
) -> Result<Section, Disagreement> {
    let tolerance = Tolerance::new();
    if !distance.is_finite() || distance <= tolerance.linear {
        return disagree(match way {
            Way::Outward => "the move is not outward",
            Way::Inward => "the move is not inward",
        });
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
        let lean = m.dot(n).abs();
        if lean > tolerance.angular {
            return Ok(None);
        }
        // The prism's side stands square to the moved plane; the face's own
        // plane leans off it by `lean`, which over the slab's depth and the
        // selection's extent moves it at most `lean × (distance + scale)`.
        if lean * (distance + scale) > LEAN_TOLERANCE * tolerance.linear {
            return disagree("a side leans off square to the move by more than the tolerance");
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
    let mut notches: Vec<usize> = Vec::new();
    let mut walls: Vec<FaceId> = Vec::new();
    let mut boss: Option<remus_math::surfaces::CylindricalSurface> = None;
    // The selection's edges in the section's frame, each face's own: an edge
    // two selected faces share counts once for each.
    let to_section = |point: Point3| {
        let d = point - origin;
        [d.dot(u), d.dot(v)]
    };
    let mut selection_edges: Vec<[[f64; 2]; 2]> = Vec::new();
    for &face in faces {
        for edge in face_edges(topo, face)? {
            let data = topo.edge(edge)?;
            selection_edges.push([
                to_section(topo.vertex(data.start())?.point()),
                to_section(topo.vertex(data.end())?.point()),
            ]);
            for &neighbour in adjacency.faces_for_edge(edge) {
                if neighbour == face {
                    continue;
                }
                // The slab's prism has one cap, so an edge between two
                // selected faces (a partition of the moved plane) would not
                // survive the fuse.
                if selected.contains(&neighbour.index()) {
                    return disagree("two selected faces share an edge the slab's cap would erase");
                }
                let data = topo.face(neighbour)?;
                match data.surface() {
                    // A plane along `n` that does not hold the selection (a
                    // boss cap, a notch) bounds the part of the section the
                    // selection leaves out, which is proven material below.
                    FaceSurface::Plane { .. } => {
                        let Some(plane) = half_plane(neighbour)? else {
                            return disagree("a face across the selection leans on it");
                        };
                        if holds_selection(plane) {
                            sides.insert(neighbour.index(), plane);
                        } else if !notches.contains(&neighbour.index()) {
                            notches.push(neighbour.index());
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
                    }
                    FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_) => {
                        return disagree("a face across the selection is not a plane or cylinder");
                    }
                }
            }
        }
    }
    // Past a boss wall the selection runs into, the block's sides are the
    // planes along `n` beside the wall that hold the selection.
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
    let mut blends = Vec::new();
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
            blends.push(face);
        }
    }
    let side_planes: Vec<[f64; 3]> = sides.values().copied().collect();
    let corners = section_corners(&side_planes, 4.0 * scale, on)?;
    let slab = Slab {
        origin,
        n,
        u,
        v,
        sides: sides.values().copied().collect(),
        section: corners,
        distance,
        side_faces: sides.keys().copied().collect(),
        on,
    };
    // An outward move leaves a blend far from the slab as it stands. A fresh
    // part leaves it too, unless the edge it rounds runs on into the slab:
    // there the fresh part has a longer edge, or a new piece of it (a top
    // edge carried on past the boss, a foot ring the block now reaches
    // under), and re-solves the blend along it. So a blend is read as kept
    // only when its group is recognized, every sharp edge the group
    // restores, continued along its whole closed-form carrier, stays clear
    // of the closed slab, and every member face's box, grown by its own
    // narrowest extent (the box is the measuring one, which samples edge
    // bulges), does too. An inward move declines every blend beside it.
    for face in blends {
        if way != Way::Outward || !blend_clear_of_slab(topo, solid, face, &slab) {
            return disagree("a face the move extends meets a blend");
        }
    }
    Ok(Section {
        slab,
        edges: selection_edges,
        notches,
    })
}

/// The section the half-planes `sides` bound: a square of half-width
/// `half` about the frame's origin clipped by each, its doubled corners
/// merged (a side through a corner leaves it twice), and each corner where
/// exactly two sides meet taken as their lines' intersection rather than
/// the clip's interpolation along the far square, so a corner of two sides
/// along the frame's axes is exact. Declines a section that reaches the
/// square's edge (open) or has fewer than three corners.
fn section_corners(sides: &[[f64; 3]], half: f64, on: f64) -> Result<Vec<[f64; 2]>, Disagreement> {
    let tolerance = Tolerance::new();
    // The sides' half-planes clipped from a square far round the selection;
    // a section that reaches the square's edge is unbounded.
    let mut section = vec![[-half, -half], [half, -half], [half, half], [-half, half]];
    for &[a, b, c] in sides {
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
    // Each corner where exactly two sides meet, as their lines' intersection
    // rather than the clip's interpolation along the far square: a corner of
    // two sides along the frame's axes is then exact, so the prism's faces
    // lie on the source's planes and not a rounding off them.
    for corner in &mut corners {
        let through: Vec<[f64; 3]> = sides
            .iter()
            .copied()
            .filter(|&[a, b, c]| (a.mul_add(corner[0], b * corner[1]) - c).abs() <= on)
            .collect();
        if let [[a0, b0, c0], [a1, b1, c1]] = through[..] {
            let det = a0.mul_add(b1, -(a1 * b0));
            if det.abs() > tolerance.angular {
                let exact = [
                    c0.mul_add(b1, -(c1 * b0)) / det,
                    a0.mul_add(c1, -(a1 * c0)) / det,
                ];
                if (exact[0] - corner[0]).hypot(exact[1] - corner[1]) <= on {
                    *corner = exact;
                }
            }
        }
    }
    Ok(corners)
}

/// A face's box in the slab's frame: `[s, t, w]` lows and highs, from the
/// eight corners of its world box (exact for a frame along the world axes,
/// larger otherwise).
fn local_box(topo: &Topology, face: FaceId, slab: &Slab) -> Result<[[f64; 3]; 2], Disagreement> {
    let bounds = crate::measure::face_bounding_box(topo, face)?;
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for corner in 0..8 {
        let pick = |bit: usize, a: f64, b: f64| if corner & bit == 0 { a } else { b };
        let local = slab.local(Point3::new(
            pick(1, bounds.min.x(), bounds.max.x()),
            pick(2, bounds.min.y(), bounds.max.y()),
            pick(4, bounds.min.z(), bounds.max.z()),
        ));
        for axis in 0..3 {
            low[axis] = low[axis].min(local[axis]);
            high[axis] = high[axis].max(local[axis]);
        }
    }
    Ok([low, high])
}

/// Where a face's carrier meets the moved plane, in the section's frame.
enum Trace {
    /// The lines `a·s + b·t = c` (unit `(a, b)`), none if it misses.
    Lines(Vec<[f64; 3]>),
    /// The carrier is the moved plane.
    Coplanar,
    /// A carrier the rung does not trace: only its box is read.
    Unread,
}

/// The [`Trace`] of `face`'s carrier: a plane meets the moved plane in one
/// line unless parallel to it, a cylinder whose axis lies along the plane
/// in the rulings at its height.
fn trace(topo: &Topology, face: FaceId, slab: &Slab) -> Result<Trace, Disagreement> {
    let angular = Tolerance::new().angular;
    let from_origin = |point: Point3| point - slab.origin;
    Ok(match topo.face(face)?.surface() {
        FaceSurface::Plane { normal, d } => {
            // `normal · x = d`.
            let at_origin = d - normal.dot(slab.origin - Point3::new(0.0, 0.0, 0.0));
            let (a, b) = (normal.dot(slab.u), normal.dot(slab.v));
            let length = a.hypot(b);
            if length <= angular * normal.length() {
                let level = at_origin / normal.dot(slab.n);
                if level.abs() <= slab.on {
                    Trace::Coplanar
                } else {
                    Trace::Lines(Vec::new())
                }
            } else {
                Trace::Lines(vec![[a / length, b / length, at_origin / length]])
            }
        }
        FaceSurface::Cylinder(cylinder) => {
            let axis = super::unit(cylinder.axis())?;
            if axis.dot(slab.n).abs() > angular {
                return Ok(Trace::Unread);
            }
            let offset = from_origin(cylinder.origin());
            let height = offset.dot(slab.n);
            let radius = cylinder.radius();
            if height.abs() > radius + slab.on {
                return Ok(Trace::Lines(Vec::new()));
            }
            let half = radius.mul_add(radius, -height * height).max(0.0).sqrt();
            let (a, b) = (axis.dot(slab.u), axis.dot(slab.v));
            let length = a.hypot(b);
            let across = [-b / length, a / length];
            let centre = across[0].mul_add(offset.dot(slab.u), across[1] * offset.dot(slab.v));
            Trace::Lines(vec![
                [across[0], across[1], centre + half],
                [across[0], across[1], centre - half],
            ])
        }
        FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => Trace::Unread,
    })
}

/// The part `L` of the section the selection leaves out (the boss's chord,
/// a cap's segment) is material of the source on the moved plane, proven
/// exactly; otherwise the slab is not what the move adds.
///
/// The section and the selection's edges cut the plane into trapezoids
/// between consecutive vertex abscissae `s`, each wholly in the selection or
/// wholly in `L` (the edges cross only at vertices); a trapezoid is in the
/// selection when an odd number of its edges lie below it. Over each
/// trapezoid of `L`, every source face whose box meets it at the plane must
/// lie on the plane's outer side (a boss wall or cap beyond the face it
/// used to cut): a face reaching behind the plane there (a notch's walls, a
/// gap between two bosses) declines. No face then crosses the trapezoid's
/// interior, so it is wholly inside or wholly outside the source, and its
/// midpoint, classified exactly, decides; it must be inside.
fn left_out_is_material(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    slab: &Slab,
    selection_edges: &[[[f64; 2]; 2]],
) -> Result<(), Disagreement> {
    let on = slab.on;
    let trapezoids = left_out_trapezoids(slab, selection_edges)?;
    // The faces that may reach `L`: everything but the selection and the
    // sides, whose planes bound the section.
    let mut skip: std::collections::BTreeSet<usize> =
        faces.iter().map(|face| face.index()).collect();
    skip.extend(slab.side_faces.iter().copied());
    let mut boxes = Vec::new();
    for face in solid_faces(topo, solid)? {
        if !skip.contains(&face.index()) {
            boxes.push((local_box(topo, face, slab)?, trace(topo, face, slab)?));
        }
    }
    let classifier = prepare(topo, solid)?;
    let options = ClassifyOptions::default();
    for trapezoid in &trapezoids {
        // A trapezoid of `L`: no source face may meet its interior on the
        // plane. A traced carrier meets the plane only on its lines, which
        // must miss the trapezoid; any other face must lie on the plane's
        // outer side.
        let corners = trapezoid.corners;
        let (s0, s1) = (corners[0][0], corners[1][0]);
        let t_low = corners[0][1].min(corners[1][1]);
        let t_high = corners[2][1].max(corners[3][1]);
        let misses = |&[a, b, c]: &[f64; 3]| {
            let sides = corners.map(|[s, t]| a.mul_add(s, b * t) - c);
            sides.iter().all(|&side| side >= -on) || sides.iter().all(|&side| side <= on)
        };
        for ([box_low, box_high], trace) in &boxes {
            let meets = box_low[0] <= s1 + on
                && box_high[0] >= s0 - on
                && box_low[1] <= t_high + on
                && box_high[1] >= t_low - on
                && box_low[2] <= on
                && box_high[2] >= -on;
            let crosses = meets
                && match trace {
                    Trace::Lines(lines) => !lines.iter().all(misses),
                    Trace::Coplanar => true,
                    Trace::Unread => box_low[2] < -on,
                };
            if crosses {
                return disagree(
                    "a face meets the moved plane where the selection leaves the section out",
                );
            }
        }
        let point = slab.world([trapezoid.middle[0], trapezoid.middle[1], 0.0]);
        match classifier
            .classify_point(point, &options)
            .map_err(|error| Disagreement(format!("classification failed: {error}")))?
        {
            PointClassification::Inside => {}
            PointClassification::Outside | PointClassification::OnBoundary => {
                return disagree(
                    "the part of the section the selection leaves out is not material",
                );
            }
        }
    }
    Ok(())
}

/// A trapezoid of the part `L` of the section the selection leaves out, in
/// the section's frame.
struct Trapezoid {
    /// `[s0, low(s0)], [s1, low(s1)], [s1, high(s1)], [s0, high(s0)]`.
    corners: [[f64; 2]; 4],
    /// A point inside it, halfway between its sides and its two edges.
    middle: [f64; 2],
}

/// The part `L` of the section the selection leaves out, as trapezoids.
///
/// The section and the selection's edges cut the plane into trapezoids
/// between consecutive vertex abscissae `s`, each wholly in the selection
/// or wholly in `L` (the edges cross only at vertices); a trapezoid is in
/// the selection when an odd number of its edges lie below it.
fn left_out_trapezoids(
    slab: &Slab,
    selection_edges: &[[[f64; 2]; 2]],
) -> Result<Vec<Trapezoid>, Disagreement> {
    use remus_math::compact_sort::CompactSort;
    let on = slab.on;
    let count = slab.section.len();
    let mut segments: Vec<([[f64; 2]; 2], bool)> = selection_edges
        .iter()
        .map(|&segment| (segment, true))
        .collect();
    segments.extend((0..count).map(|index| {
        (
            [slab.section[index], slab.section[(index + 1) % count]],
            false,
        )
    }));
    let mut abscissae: Vec<f64> = segments
        .iter()
        .flat_map(|([a, b], _)| [a[0], b[0]])
        .collect();
    abscissae.compact_sort_by(f64::total_cmp);
    let mut cuts: Vec<f64> = Vec::with_capacity(abscissae.len());
    for value in abscissae {
        if cuts.last().is_none_or(|&last| value - last > on) {
            cuts.push(value);
        }
    }
    // The ordinate of a segment spanning `[s0, s1]` at `s`.
    let at = |[a, b]: [[f64; 2]; 2], s: f64| {
        let fraction = ((s - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0);
        (b[1] - a[1]).mul_add(fraction, a[1])
    };
    let mut trapezoids = Vec::new();
    for window in cuts.windows(2) {
        let (s0, s1) = (window[0], window[1]);
        let middle = 0.5 * (s0 + s1);
        let mut spanning: Vec<(f64, f64, f64, bool)> = segments
            .iter()
            .filter(|([a, b], _)| a[0].min(b[0]) <= s0 + on && a[0].max(b[0]) >= s1 - on)
            .filter(|([a, b], _)| (b[0] - a[0]).abs() > on)
            .map(|&(segment, selection)| {
                (
                    at(segment, middle),
                    at(segment, s0),
                    at(segment, s1),
                    selection,
                )
            })
            .collect();
        spanning.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        // The edges do not cross inside the slab: their order at its ends is
        // their order at its middle.
        for pair in spanning.windows(2) {
            if pair[1].1 < pair[0].1 - on || pair[1].2 < pair[0].2 - on {
                return disagree("the selection's edges cross inside the section");
            }
        }
        let mut below = 0_usize;
        for pair in spanning.windows(2) {
            if pair[0].3 {
                below += 1;
            }
            let (low, high) = (pair[0], pair[1]);
            if high.0 - low.0 <= on {
                continue;
            }
            let t = 0.5 * (low.0 + high.0);
            let inside_section = slab
                .sides
                .iter()
                .all(|&[a, b, c]| a.mul_add(middle, b * t) - c < -on);
            if !inside_section || below % 2 == 1 {
                continue;
            }
            trapezoids.push(Trapezoid {
                corners: [[s0, low.1], [s1, low.2], [s1, high.2], [s0, high.1]],
                middle: [middle, t],
            });
        }
    }
    Ok(trapezoids)
}

/// How deep behind the moved plane the witness's prism starts: half the
/// clearance to the nearest source face wholly behind the plane over the
/// section, and at most half the move. The witness is a second construction
/// of the edit, not part of its reading: where its prism reaches past the
/// source's material the two bodies disagree and the rung declines.
fn witness_depth(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    slab: &Slab,
) -> Result<f64, Disagreement> {
    let on = slab.on;
    let mut skip: std::collections::BTreeSet<usize> =
        faces.iter().map(|face| face.index()).collect();
    skip.extend(slab.side_faces.iter().copied());
    let mut clearance = slab.distance;
    for face in solid_faces(topo, solid)? {
        if skip.contains(&face.index()) {
            continue;
        }
        let [low, high] = local_box(topo, face, slab)?;
        let beside = slab.sides.iter().any(|&[a, b, c]| {
            [low[0], high[0]].iter().all(|&s| {
                [low[1], high[1]]
                    .iter()
                    .all(|&t| a.mul_add(s, b * t) - c > on)
            })
        });
        if !beside && high[2] < -on {
            clearance = clearance.min(-high[2]);
        }
    }
    let depth = 0.5 * clearance;
    if depth <= 1e3 * on {
        return disagree("the witness's prism has no room behind the moved plane");
    }
    Ok(depth)
}

/// Where a face of a fused body comes from: one source face it lies on, the
/// slab (no source face), or unknown (it lies on several, or is too small
/// to tell).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Descent {
    Source(usize),
    Slab,
    Unknown,
}

/// A mesh triangle's corners.
type Triangle = [Point3; 3];

/// Each face of `solid` with its triangles in the solid's closed mesh (the
/// mesh [`sound`] checks; a face meshed on its own can differ from it).
fn face_triangles(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<Vec<(FaceId, Vec<Triangle>)>, Disagreement> {
    let faces = solid_faces(topo, solid)?;
    let (mesh, offsets) = crate::tessellate::tessellate_solid_grouped_with_tolerance(
        topo,
        solid,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )?;
    if offsets.len() != faces.len() + 1 {
        return disagree("the solid's mesh does not group its faces");
    }
    Ok(faces
        .into_iter()
        .zip(offsets.windows(2))
        .map(|(face, range)| {
            let triangles = mesh.indices[range[0] as usize..range[1] as usize]
                .chunks_exact(3)
                .map(|triangle| {
                    [triangle[0], triangle[1], triangle[2]]
                        .map(|index| mesh.positions[index as usize])
                })
                .collect();
            (face, triangles)
        })
        .collect())
}

/// The inscribed circle of the triangle with the largest one: its radius
/// and centre.
fn widest_triangle(triangles: &[[Point3; 3]]) -> Option<(f64, Point3)> {
    let mut best: Option<(f64, Point3)> = None;
    for &[a, b, c] in triangles {
        let (ab, bc, ca) = ((b - a).length(), (c - b).length(), (a - c).length());
        let perimeter = ab + bc + ca;
        if perimeter <= 0.0 {
            continue;
        }
        let inradius = (b - a).cross(c - a).length() / perimeter;
        if best.is_none_or(|(radius, _)| inradius > radius) {
            let centre = Point3::new(
                (bc * a.x() + ca * b.x() + ab * c.x()) / perimeter,
                (bc * a.y() + ca * b.y() + ab * c.y()) / perimeter,
                (bc * a.z() + ca * b.z() + ab * c.z()) / perimeter,
            );
            best = Some((inradius, centre));
        }
    }
    best
}

/// Points inside every face of `solid`, on the face: the centre of each of
/// its mesh triangles projected onto its carrier (at most [`FACE_POINTS`] a
/// face, spread over its triangles), so a face whose edges and mesh vertices
/// all lie on another surface still has interior points read.
fn face_interior_points(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<Vec<Point3>, Disagreement> {
    let mut points = Vec::new();
    for (face, triangles) in face_triangles(topo, solid, deflection)? {
        let surface = topo.face(face)?.surface();
        if triangles.is_empty() {
            return disagree("a face of the result has no triangles");
        }
        let stride = triangles.len().div_ceil(FACE_POINTS).max(1);
        for &[a, b, c] in triangles.iter().step_by(stride) {
            let centre = Point3::new(
                (a.x() + b.x() + c.x()) / 3.0,
                (a.y() + b.y() + c.y()) / 3.0,
                (a.z() + b.z() + c.z()) / 3.0,
            );
            match on_carrier(surface, centre) {
                Some(foot) => points.push(foot),
                None => return disagree("a face sample has no foot on its carrier"),
            }
        }
    }
    Ok(points)
}

/// The [`Descent`] of every face of `fused`, keyed by face index: a point
/// well inside the face (the centre of its mesh triangle with the largest
/// inscribed circle, projected onto it) lies within the band of exactly one
/// source face, or of none.
fn descent(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    fused: SolidId,
    band: f64,
    deflection: f64,
) -> Result<std::collections::BTreeMap<usize, Descent>, Disagreement> {
    let mut source_faces = Vec::new();
    for face in solid_faces(source, solid)? {
        source_faces.push((face, crate::measure::face_bounding_box(source, face)?));
    }
    let mut descents = std::collections::BTreeMap::new();
    for (face, triangles) in face_triangles(topo, fused, deflection)? {
        let surface = topo.face(face)?.surface();
        // A plane's mesh lies on it; a curved face's within the deflection.
        let inside = if surface.is_planar() {
            DECIDE_BANDS * band
        } else {
            DESCENT_DEFLECTIONS * deflection
        };
        let foot = widest_triangle(&triangles)
            .filter(|&(radius, _)| radius > inside)
            .and_then(|(_, centre)| on_carrier(surface, centre));
        let read = match foot {
            Some(foot) => {
                let mut on: Vec<usize> = Vec::new();
                let mut unread = false;
                for (source_face, bounds) in &source_faces {
                    let near = (0..3).all(|axis| {
                        let [p, low, high] =
                            [foot, bounds.min, bounds.max].map(|point| point.0[axis]);
                        p >= low - band && p <= high + band
                    });
                    if !near {
                        continue;
                    }
                    match remus_check::distance::point_to_face(source, foot, *source_face) {
                        Ok(Some((distance, _))) if distance <= band => {
                            on.push(source_face.index());
                        }
                        Ok(_) => {}
                        Err(_) => unread = true,
                    }
                }
                match (on.as_slice(), unread) {
                    ([], false) => Descent::Slab,
                    ([one], false) => Descent::Source(*one),
                    _ => Descent::Unknown,
                }
            }
            None => Descent::Unknown,
        };
        descents.insert(face.index(), read);
    }
    Ok(descents)
}

/// The foot of `point` on `surface`'s carrier (no trim).
fn on_carrier(surface: &FaceSurface, point: Point3) -> Option<Point3> {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let length = normal.length_squared();
            (length > 0.0).then(|| {
                let origin = Point3::new(0.0, 0.0, 0.0);
                point - *normal * ((normal.dot(point - origin) - d) / length)
            })
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => surface
            .project_point(point)
            .and_then(|(u, v)| surface.evaluate(u, v)),
    }
}

/// Every edge of `result` lies on each planar or cylindrical face it
/// bounds, by a closed-form upper bound on its distance from the face's
/// carrier over its whole curve ([`edge_off_carrier`]), within `band`. The
/// boolean engine can leave a chord where an arc belongs on a face it split
/// (a boss's foot circle where the cut's floor lay a rounding off the
/// source's), with a tight tolerance the validator does not read against
/// the face; such a body is not the edit.
///
/// An edge the result carries over from the source unchanged (the same
/// curve and end points, bit for bit, between faces on carriers that bound
/// it in the source) is the source's own and is not read again. Any other
/// edge whose distance has no closed-form bound (a hyperbola or parabola,
/// a curve on a cylinder other than a line, circle or ellipse, a rational
/// curve with a weight that is not positive) declines the result. Faces on
/// other carriers are left to the reading's samples.
fn edges_on_faces(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    result: SolidId,
    band: f64,
) -> Result<(), Disagreement> {
    let carried = carried_edges(source, solid)?;
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, result)?;
    for edge in remus_topology::explorer::solid_edges(topo, result)? {
        let data = topo.edge(edge)?;
        let start = topo.vertex(data.start())?.point();
        let end = topo.vertex(data.end())?.point();
        let faces = edge_faces.get(&edge.index()).cloned().unwrap_or_default();
        let carriers = carried.get(&edge_key(data, start, end));
        for face in faces {
            let surface = topo.face(face)?.surface();
            match surface {
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) => {}
                FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_) => continue,
            }
            if carriers.is_some_and(|carriers| carriers.contains(&format!("{surface:?}"))) {
                continue;
            }
            match edge_off_carrier(data.curve(), start, end, surface) {
                Some(off) if off <= band => {}
                Some(_) => return disagree("an edge of the result leaves a face it bounds"),
                None => {
                    return disagree(
                        "an edge of the result has no closed-form bound on a face it bounds",
                    );
                }
            }
        }
    }
    Ok(())
}

/// An edge's identity, bit for bit: its curve, its trim (the part of the
/// curve it uses) and its end points. Two edges on one curve with different
/// trims are different edges, however alike their ends.
fn edge_key(edge: &Edge, start: Point3, end: Point3) -> String {
    format!(
        "{:?}|{:?}|{:?}|{:?}",
        edge.curve(),
        edge.trim().map(|(t0, t1)| (t0.to_bits(), t1.to_bits())),
        start.0.map(f64::to_bits),
        end.0.map(f64::to_bits)
    )
}

/// The source's edges by [`edge_key`], each with the carriers of the faces
/// it bounds.
fn carried_edges(
    source: &Topology,
    solid: SolidId,
) -> Result<std::collections::BTreeMap<String, std::collections::BTreeSet<String>>, Disagreement> {
    let edge_faces = remus_topology::explorer::edge_to_face_map(source, solid)?;
    let mut carried = std::collections::BTreeMap::new();
    for edge in remus_topology::explorer::solid_edges(source, solid)? {
        let data = source.edge(edge)?;
        let key = edge_key(
            data,
            source.vertex(data.start())?.point(),
            source.vertex(data.end())?.point(),
        );
        let carriers: &mut std::collections::BTreeSet<String> = carried.entry(key).or_default();
        for &face in edge_faces
            .get(&edge.index())
            .map_or(&[][..], |faces| faces.as_slice())
        {
            carriers.insert(format!("{:?}", source.face(face)?.surface()));
        }
    }
    Ok(carried)
}

/// Roundings a closed-form edge bound adds for its own arithmetic, per unit
/// of the magnitudes it reads.
const BOUND_ULPS: f64 = 64.0;
/// The absolute pad an outward bound adds where a relative one underflows.
const BOUND_UNDERFLOW: f64 = 1e-150;

/// `value` plus [`BOUND_ULPS`] roundings of `scale`, rounded up: an upper
/// bound on a quantity computed as `value` from terms no larger than
/// `scale`.
fn outward_bound(value: f64, scale: f64) -> f64 {
    let padded = (BOUND_ULPS * f64::EPSILON).mul_add(scale.abs(), value.abs());
    (4.0 * f64::EPSILON).mul_add(padded, padded) + BOUND_UNDERFLOW
}

/// An upper bound on `|normal · p − d|`, the plane's offset at `p` before
/// dividing by `|normal|`. The products and sums are carried error-free
/// (two-product by a fused multiply-add, two-sum), so the computed offset is
/// within a rounding of itself plus a second-order term in the magnitudes it
/// reads: the bound does not grow with the distance of the part from the
/// origin, and a point on the plane far from it reads a few roundings of its
/// own offset, not of its coordinates.
fn plane_offset(normal: Vec3, d: f64, p: Point3) -> f64 {
    let two_sum = |a: f64, b: f64| {
        let sum = a + b;
        let z = sum - a;
        (sum, (a - (sum - z)) + (b - z))
    };
    let mut sum = -d;
    let mut tail = 0.0_f64;
    let mut size = d.abs();
    for axis in 0..3 {
        let (a, b) = (normal.0[axis], p.0[axis]);
        let product = a * b;
        let error = remus_math::fma::fma(a, b, -product);
        let (next, carry) = two_sum(sum, product);
        sum = next;
        tail += carry + error;
        size += product.abs();
    }
    let offset = (sum + tail).abs();
    // Dot2 (Ogita, Rump and Oishi): within `u|s| + γ₄² Σ|aᵢbᵢ|` of the exact
    // offset `s`, taken here as `2ε|offset| + 64ε² Σ` with the underflow pad.
    let padded = (2.0 * f64::EPSILON).mul_add(offset, offset)
        + (64.0 * f64::EPSILON * f64::EPSILON).mul_add(size, BOUND_UNDERFLOW);
    (4.0 * f64::EPSILON).mul_add(padded, padded)
}

/// An upper bound on the distance from every point of the edge (its whole
/// curve, past its trim) to the carrier of `surface`, a plane or a
/// cylinder; `None` where no closed form bounds it. Each bound's rounding
/// is read from magnitudes local to the carrier (the plane's offsets carried
/// error-free by [`plane_offset`], offsets from the cylinder's origin), so
/// an edge on its carrier reads a few roundings of zero wherever the part
/// is placed.
///
/// - On a plane, distance is affine along a line, so a line is bounded by
///   its ends; a circle or ellipse `c + A cos t + B sin t` by
///   `|s(c)| + √((n·A)² + (n·B)²)`; a rational curve with positive weights by
///   its control points (it lies in their convex hull).
/// - On a cylinder of radius `R`, the distance of a line from the axis is
///   convex along it: largest at an end, smallest at the closest point of
///   its projection across the axis, both in closed form. For a circle or
///   ellipse, with `C`, `U`, `V` the projections of `c − o`, `A`, `B` across
///   the axis, `|C + U cos t + V sin t| − R` is at most `|C|` plus
///   `(max(||U|² − R²|, ||V|² − R²|) + |U·V|) / R`.
fn edge_off_carrier(
    curve: &EdgeCurve,
    start: Point3,
    end: Point3,
    surface: &FaceSurface,
) -> Option<f64> {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let length = normal.length();
            if !(length.is_finite() && length > 0.0 && d.is_finite()) {
                return None;
            }
            let n = *normal * (1.0 / length);
            // The offset of a point, in units of `|normal|`, rounded up.
            let offset = |p: Point3| plane_offset(*normal, *d, p);
            // The spread of a conic about its centre across the plane, in
            // lengths, with its own roundings.
            let spread =
                |a: Vec3, b: Vec3, size: f64| outward_bound(n.dot(a).hypot(n.dot(b)), size);
            let (offsets, lengths) = match curve {
                EdgeCurve::Line => (offset(start).max(offset(end)), 0.0),
                EdgeCurve::Circle(circle) => (
                    offset(circle.center()),
                    spread(
                        circle.u_axis() * circle.radius(),
                        circle.v_axis() * circle.radius(),
                        circle.radius(),
                    ),
                ),
                EdgeCurve::Ellipse(ellipse) => (
                    offset(ellipse.center()),
                    spread(
                        ellipse.u_axis() * ellipse.semi_major(),
                        ellipse.v_axis() * ellipse.semi_minor(),
                        ellipse.semi_major(),
                    ),
                ),
                EdgeCurve::NurbsCurve(nurbs) => {
                    if !nurbs.weights().iter().all(|&w| w.is_finite() && w > 0.0) {
                        return None;
                    }
                    (
                        nurbs
                            .control_points()
                            .iter()
                            .fold(0.0_f64, |m, &p| m.max(offset(p))),
                        0.0,
                    )
                }
                EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
            };
            // `|normal|` is within two roundings of its value: the quotient
            // by it is rounded up with room for both.
            let scaled = offsets / length;
            let bound = (8.0 * f64::EPSILON).mul_add(scaled, scaled) + lengths;
            let bound = (2.0 * f64::EPSILON).mul_add(bound, bound);
            bound.is_finite().then_some(bound)
        }
        FaceSurface::Cylinder(cylinder) => {
            let axis = cylinder.axis();
            let length = axis.length();
            if !(length.is_finite() && length > 0.0) {
                return None;
            }
            let axis = axis * (1.0 / length);
            let origin = cylinder.origin();
            let radius = cylinder.radius();
            let across = |v: Vec3| v - axis * v.dot(axis);
            let (value, scale) = match curve {
                EdgeCurve::Line => {
                    let (p, q) = (across(start - origin), across(end - origin));
                    let delta = q - p;
                    let span = delta.length_squared();
                    let t = if span > 0.0 {
                        (-p.dot(delta) / span).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let nearest = (p + delta * t).length();
                    (
                        (p.length() - radius)
                            .abs()
                            .max((q.length() - radius).abs())
                            .max(radius - nearest),
                        p.length().max(q.length())
                            + (start - origin).length().max((end - origin).length())
                            + radius,
                    )
                }
                EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                    let (centre, a, b) = match curve {
                        EdgeCurve::Circle(circle) => (
                            circle.center(),
                            circle.u_axis() * circle.radius(),
                            circle.v_axis() * circle.radius(),
                        ),
                        EdgeCurve::Ellipse(ellipse) => (
                            ellipse.center(),
                            ellipse.u_axis() * ellipse.semi_major(),
                            ellipse.v_axis() * ellipse.semi_minor(),
                        ),
                        EdgeCurve::Line
                        | EdgeCurve::Hyperbola(_)
                        | EdgeCurve::Parabola(_)
                        | EdgeCurve::NurbsCurve(_) => return None,
                    };
                    if !(radius.is_finite() && radius > 0.0) {
                        return None;
                    }
                    let (c, u, v) = (across(centre - origin), across(a), across(b));
                    let r2 = radius * radius;
                    let spread = (u.length_squared() - r2)
                        .abs()
                        .max((v.length_squared() - r2).abs())
                        + u.dot(v).abs();
                    let size = a.length().max(b.length());
                    (
                        c.length() + spread / radius,
                        ((centre - origin).length() + size + radius)
                            * (1.0 + (size + radius) / radius),
                    )
                }
                EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) | EdgeCurve::NurbsCurve(_) => {
                    return None;
                }
            };
            let bound = outward_bound(value, scale);
            bound.is_finite().then_some(bound)
        }
        FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

/// One way of finishing a fused body: unified (keeping a full-turn band's
/// seam), with only its planar faces unified, or as fused. A merge never
/// joins faces that come from two source faces, or from an unknown one, so
/// faces that were distinct in the source stay distinct.
#[derive(Debug, Clone, Copy)]
enum Finish {
    Unified,
    PlanesUnified,
    Fused,
}

impl Finish {
    const fn name(self) -> &'static str {
        match self {
            Self::Unified => "unified",
            Self::PlanesUnified => "planes unified",
            Self::Fused => "fused",
        }
    }

    /// [`Self::apply`], then with split straight edges joined
    /// ([`join_split_lines`]) but at the `fixed` source vertices: the body
    /// the rung accepts or compares. Layers of a witness are only
    /// [`Self::apply`]d between fuses.
    fn finished(
        self,
        fused_topo: &Topology,
        fused: SolidId,
        descents: &std::collections::BTreeMap<usize, Descent>,
        fixed: &[Point3],
    ) -> Result<(Topology, SolidId), Disagreement> {
        let (mut topo, solid) = self.apply(fused_topo, fused, descents)?;
        if !matches!(self, Self::Fused) {
            join_split_lines(&mut topo, solid, fixed)?;
        }
        Ok((topo, solid))
    }

    /// `fused` finished this way, on a private arena.
    fn apply(
        self,
        fused_topo: &Topology,
        fused: SolidId,
        descents: &std::collections::BTreeMap<usize, Descent>,
    ) -> Result<(Topology, SolidId), Disagreement> {
        let mut topo = Topology::new();
        let copied = crate::copy::copy_solid_between_with_entity_map(fused_topo, &mut topo, fused)?;
        let (keep_band_seam, planar_only) = match self {
            Self::Unified => (true, false),
            Self::PlanesUnified => (false, true),
            Self::Fused => return Ok((topo, copied.solid)),
        };
        // The copy's faces, keyed by index, to the fused body's descents.
        let copied_descent: std::collections::BTreeMap<usize, Descent> = copied
            .face_map
            .iter()
            .map(|(&from, to)| {
                (
                    to.index(),
                    descents.get(&from).copied().unwrap_or(Descent::Unknown),
                )
            })
            .collect();
        let allow = |group: &[FaceId]| {
            let mut origin = None;
            for face in group {
                match copied_descent.get(&face.index()) {
                    Some(Descent::Slab) => {}
                    Some(Descent::Source(from)) => {
                        if origin.is_some_and(|known| known != *from) {
                            return false;
                        }
                        origin = Some(*from);
                    }
                    Some(Descent::Unknown) | None => return false,
                }
            }
            true
        };
        let scope = crate::heal::UnifyScope {
            keep_band_seam,
            planar_only,
            allow: &allow,
        };
        let report = crate::heal::unify_faces_checked_scoped(&mut topo, copied.solid, &scope)
            .map_err(|error| Disagreement(format!("move boolean unify: {error}")))?;
        if report.reverted {
            // A reverted merge leaves the fused body, which is a later
            // finish in its own right.
            return disagree("the merge failed strict validation");
        }
        Ok((topo, copied.solid))
    }
}

/// A planar face on the slab's far level, within its `on` band, facing back
/// at the moved face, whose box is not beside the section: the moved face
/// would land on it and the union would close the gap between them (two
/// pieces of material joined across a face-to-face contact), a topology
/// change the plain move refuses as such. Read from the face's box, so a
/// face that only might overlap the section counts too.
fn closes_onto(face: &Face, corners: &[[f64; 3]], slab: &Slab) -> bool {
    let angular = Tolerance::new().angular;
    corners
        .iter()
        .all(|&[_, _, w]| (w - slab.distance).abs() <= slab.on)
        && matches!(face.surface(), FaceSurface::Plane { .. })
        && face
            .effective_plane_normal()
            .and_then(|normal| normal.normalize().ok())
            .is_some_and(|normal| normal.dot(slab.n) <= angular - 1.0)
}

/// The box with these `corners` (in the slab's frame) meets the closed slab
/// at most on its boundary: it lies on the outer side of the moved plane,
/// of the slab's far level, or of a side, to within the slab's `on` band.
/// A face inside such a box (a boss wall tangent to the moved plane, a cap
/// whose edge stands on a side) touches the slab and never enters it, so
/// the union keeps it as it stands, as a fresh part does.
fn touches_only(corners: &[[f64; 3]], slab: &Slab) -> bool {
    let on = slab.on;
    corners.iter().all(|&[_, _, w]| w <= on)
        || corners.iter().all(|&[_, _, w]| w >= slab.distance - on)
        || slab.sides.iter().any(|&[a, b, c]| {
            corners
                .iter()
                .all(|&[s, t, _]| a.mul_add(s, b * t) - c >= -on)
        })
}

/// Join every pair of straight edges split by a vertex that carries nothing
/// else: two pieces of one segment between the same two faces
/// ([`super::arc_merge::merge_lines_at`]). The fuse leaves such vertices
/// where the slab's corners met the source (a block corner cut at a boss
/// cap's level); a fresh part has one edge there, and a later move of
/// either face cannot place a vertex that no third face fixes. Every point
/// of the body stays where it was, within the joined edges' tolerances.
/// Arcs of one circle are left as they are: the partial-wall certificates
/// read a boss's rim arcs as the fuse cut them.
///
/// A vertex at one of the `fixed` positions ([`fixed_vertices`]) is the
/// source's own and stays, split or not: the move does not touch it, so a
/// split the caller placed on an untouched edge survives. The vertices
/// joined are the boolean's alone, which no source entity names, so the
/// plain move (which reports no history) has none to record for them.
fn join_split_lines(
    topo: &mut Topology,
    solid: SolidId,
    fixed: &[Point3],
) -> Result<(), Disagreement> {
    let linear = Tolerance::new().linear;
    for vertex in remus_topology::explorer::solid_vertices(topo, solid)? {
        let point = topo.vertex(vertex)?.point();
        if fixed.iter().any(|&kept| (kept - point).length() <= linear) {
            continue;
        }
        super::arc_merge::merge_lines_at(topo, solid, vertex)?;
    }
    Ok(())
}

/// The positions of the source vertices the move leaves in place: every
/// vertex of `solid` but those of the moved `faces`. A finished body keeps
/// a vertex at each of them ([`join_split_lines`]).
fn fixed_vertices(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
) -> Result<Vec<Point3>, Disagreement> {
    let mut moved = std::collections::BTreeSet::new();
    for &face in faces {
        for edge in face_edges(topo, face)? {
            let data = topo.edge(edge)?;
            moved.insert(data.start().index());
            moved.insert(data.end().index());
        }
    }
    let mut fixed = Vec::new();
    for vertex in remus_topology::explorer::solid_vertices(topo, solid)? {
        if !moved.contains(&vertex.index()) {
            fixed.push(topo.vertex(vertex)?.point());
        }
    }
    Ok(fixed)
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
    let margin = slab_margin(slab);
    let probe = 1e-4 * slab_extent(slab);
    for face in solid_faces(topo, solid)? {
        if selected.contains(&face.index()) || neighbours.contains(&face.index()) {
            continue;
        }
        let bounds = crate::measure::face_bounding_box(topo, face)?;
        if box_clear_of_slab(&bounds, slab, margin) {
            continue;
        }
        let corners = box_corners(&bounds, slab);
        let data = topo.face(face)?;
        if closes_onto(data, &corners, slab) {
            return disagree("the moved face would close onto a face across it");
        }
        if touches_only(&corners, slab) {
            continue;
        }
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

/// The blend group of `blend` is clear of the outward `slab`: recognized,
/// every sharp edge's whole carrier clear of the closed slab grown by its
/// margin (a line by a clip with outward error bounds, a circle by a box
/// that contains it), so the faces the move extends keep clear of the
/// group's continuation, and every member face's certified enclosure
/// ([`remus_offset::conservative_face_box`]) clear too, so the group as it
/// stands does. Both must hold; a carrier or face no sound bound reads
/// keeps the group in the slab's way.
fn blend_clear_of_slab(topo: &Topology, solid: SolidId, blend: FaceId, slab: &Slab) -> bool {
    let Ok(cluster) = crate::blend_cluster::recognize_blend_cluster(topo, solid, blend) else {
        return false;
    };
    if !cluster.seed_is_member {
        return false;
    }
    let margin = slab_margin(slab);
    for sharp in &cluster.sharp_edges {
        let clear = match sharp.carrier {
            crate::blend_cluster::SharpCarrier::Line { point, direction } => {
                !line_meets_slab(point, direction, slab, margin)
            }
            crate::blend_cluster::SharpCarrier::Circle {
                center,
                axis,
                radius,
            } => circle_clear_of_slab(center, axis, radius, slab, margin),
        };
        if !clear {
            return false;
        }
    }
    let linear = remus_math::tolerance::Tolerance::default().linear;
    for member in &cluster.members {
        for &face in &member.faces {
            let Some(bounds) = remus_offset::conservative_face_box(topo, face, linear)
                .ok()
                .flatten()
            else {
                return false;
            };
            if !box_clear_of_slab(&bounds, slab, margin) {
                return false;
            }
        }
    }
    true
}

/// The whole circle about `center` in the plane normal to `axis` with
/// `radius` stands clear of the closed slab grown by `margin`. Along each
/// coordinate the circle reaches `radius · |axis × eᵢ| / |axis|` from its
/// centre, read from the other two components (`√(1 − aᵢ²)` cancels when
/// `aᵢ` is near one) and widened by its rounding; the box of those reaches
/// contains the circle.
fn circle_clear_of_slab(center: Point3, axis: Vec3, radius: f64, slab: &Slab, margin: f64) -> bool {
    // The axis scaled to a largest component of one, so its length neither
    // underflows nor overflows; one with no normal, finite largest
    // component, or a centre or radius that is not finite, is not read.
    let components = [axis.x(), axis.y(), axis.z()];
    let big = largest(&components);
    if !(components.iter().all(|c| c.is_finite())
        && big >= f64::MIN_POSITIVE
        && radius.is_finite()
        && [center.x(), center.y(), center.z()]
            .iter()
            .all(|c| c.is_finite()))
    {
        return false;
    }
    let axis = axis * (1.0 / big);
    let length = axis.length();
    let [x, y, z] = [axis.x(), axis.y(), axis.z()];
    let rounding = 16.0
        * f64::EPSILON
        * (radius.abs() + center.x().abs().max(center.y().abs()).max(center.z().abs()));
    let reach = |a: f64, b: f64| radius.abs() * a.hypot(b) / length + rounding;
    let half = Vec3::new(reach(y, z), reach(x, z), reach(x, y));
    let bounds = remus_math::aabb::Aabb3 {
        min: center - half,
        max: center + half,
    };
    box_clear_of_slab(&bounds, slab, margin)
}

/// The largest absolute coordinate of `values`.
fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |most, value| most.max(value.abs()))
}

/// The whole line through `point` along `direction` may meet the closed
/// slab grown by `margin`: `false` only when no point of the line lies in it,
/// with every rounding read outward.
///
/// The line is rebased at `q`, its point nearest the centre `c` of a box
/// holding the grown slab; any point of the line in that box lies within the
/// box's half-diagonal `R` of `c`, so within `R` of `q`. Along that stretch
/// the line is clipped by each of the slab's half-spaces with its error
/// bounds as slack: a half-space the line runs nearly parallel to bounds its
/// parameter far outside the stretch instead of being read as parallel. A
/// slab whose section is too acute to bound, or a degenerate direction,
/// meets.
fn line_meets_slab(point: Point3, direction: Vec3, slab: &Slab, margin: f64) -> bool {
    let Some((center, half_diagonal)) = grown_slab_ball(slab, margin) else {
        return true;
    };
    // The direction scaled to a largest component of one, so its squared
    // norm neither underflows nor overflows; one with no normal, finite
    // largest component is not read.
    let components = [direction.x(), direction.y(), direction.z()];
    let big = largest(&components);
    if !(components.iter().all(|c| c.is_finite()) && big >= f64::MIN_POSITIVE) {
        return true;
    }
    let direction = direction * (1.0 / big);
    let p = slab.local(point);
    let d = [
        direction.dot(slab.u),
        direction.dot(slab.v),
        direction.dot(slab.n),
    ];
    let d2 = d[0].mul_add(d[0], d[1].mul_add(d[1], d[2] * d[2]));
    if !(d2 > 0.0 && d2.is_finite() && p.iter().all(|c| c.is_finite())) {
        return true;
    }
    let length = d2.sqrt();
    let offset = [p[0] - center[0], p[1] - center[1], p[2] - center[2]];
    let along = -offset[0].mul_add(d[0], offset[1].mul_add(d[1], offset[2] * d[2])) / d2;
    let q = [
        along.mul_add(d[0], p[0]),
        along.mul_add(d[1], p[1]),
        along.mul_add(d[2], p[2]),
    ];
    let eps = f64::EPSILON;
    // How far the rebased point may stand from the true line, and how far
    // its parameter may slide along it: the frame's rounding at the point's
    // and the origin's magnitudes, and the rebasing's at `p`, `c` and `q`.
    let world = largest(&[point.x(), point.y(), point.z()])
        + largest(&[slab.origin.x(), slab.origin.y(), slab.origin.z()]);
    let local = largest(&p) + largest(&center) + largest(&q) + along.abs() * length;
    let shift = 64.0 * eps * (world + local);
    let stretch = (half_diagonal + shift) / length * (1.0 + 64.0 * eps);
    // Within the stretch, the rebased line stands within `slack` of the true
    // line in every coordinate (the direction's rounding over the stretch).
    let slack = shift + 64.0 * eps * stretch * length;
    if ![along, shift, stretch, slack, length]
        .iter()
        .chain(&q)
        .chain(&center)
        .all(|v| v.is_finite())
    {
        return true;
    }
    let mut halves: Vec<([f64; 3], f64)> = slab
        .sides
        .iter()
        .map(|&[a, b, c]| ([a, b, 0.0], c + margin))
        .collect();
    halves.push(([0.0, 0.0, -1.0], margin));
    halves.push(([0.0, 0.0, 1.0], slab.distance + margin));
    let mut low = -stretch;
    let mut high = stretch;
    for (g, bound) in halves {
        let norm = g[0].abs() + g[1].abs() + g[2].abs();
        let at = g[0].mul_add(q[0], g[1].mul_add(q[1], g[2] * q[2])) - bound;
        let rate = g[0].mul_add(d[0], g[1].mul_add(d[1], g[2] * d[2]));
        let room = norm.mul_add(slack, 8.0 * eps * norm.mul_add(largest(&q), bound.abs()))
            + 8.0 * eps * stretch * norm * length;
        // `at + μ · rate ≤ room` for the parameters `μ` that may lie in the
        // half-space. A value that is not finite is not read: the line meets.
        if ![at, rate, room].iter().all(|v| v.is_finite()) {
            return true;
        }
        if rate == 0.0 {
            if at > room {
                return false;
            }
            continue;
        }
        let root = (room - at) / rate;
        if !root.is_finite() {
            return true;
        }
        let widen = 8.0 * eps * root.abs() + f64::MIN_POSITIVE;
        if rate > 0.0 {
            high = high.min(root + widen);
        } else {
            low = low.max(root - widen);
        }
        if low > high {
            return false;
        }
    }
    true
}

/// The centre and half-diagonal, in the slab's frame, of a box holding the
/// slab grown by `margin`. Growing two sides that meet at a section corner
/// with interior angle `φ` moves the corner by `margin / sin(φ / 2)`, so
/// every corner is widened by that, read from the section's edges.
///
/// That holds only while the stored section is the sides' polygon itself.
/// `section_corners` merges corners within the slab's `on`, which far from
/// the origin is far more than rounding, and can drop a corner (a narrow
/// tip) the sides still hold. So the section is first checked against the
/// sides to rounding: every corner inside every side, and every edge on
/// one side's line at both its ends. A section that is not, like one with
/// an interior angle too acute or too flat to bound, is not read: `None`.
/// Nor is one where any value read here is not finite (an overflowing edge
/// product reads a NaN sine, which `min` and `max` would skip).
fn grown_slab_ball(slab: &Slab, margin: f64) -> Option<([f64; 3], f64)> {
    let section = &slab.section;
    let count = section.len();
    if count < 3
        || !margin.is_finite()
        || !slab.distance.is_finite()
        || !section.iter().flatten().all(|c| c.is_finite())
        || !slab.sides.iter().flatten().all(|c| c.is_finite())
    {
        return None;
    }
    let eps = f64::EPSILON;
    // How far a corner stands outside a side, and the rounding of reading
    // it there (the sides have unit normals).
    let residual = |[a, b, c]: [f64; 3], [s, t]: [f64; 2]| {
        let rounding = 64.0 * eps * (s.abs() + t.abs() + c.abs());
        (a.mul_add(s, b * t) - c, rounding)
    };
    let mut slack = 0.0_f64;
    for (k, &corner) in section.iter().enumerate() {
        let next = section[(k + 1) % count];
        let mut on_a_side = false;
        for &side in &slab.sides {
            let (here, here_rounding) = residual(side, corner);
            let (there, there_rounding) = residual(side, next);
            if ![here, here_rounding, there, there_rounding]
                .iter()
                .all(|v| v.is_finite())
                || here > here_rounding
            {
                return None;
            }
            if here.abs() <= here_rounding && there.abs() <= there_rounding {
                on_a_side = true;
            }
            slack = slack.max(here_rounding).max(there_rounding);
        }
        if !on_a_side {
            return None;
        }
    }
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for k in 0..count {
        let [s, t] = section[k];
        let [ps, pt] = section[(k + count - 1) % count];
        let [ns, nt] = section[(k + 1) % count];
        let (into, out) = ([ps - s, pt - t], [ns - s, nt - t]);
        let (a, b) = (into[0].hypot(into[1]), out[0].hypot(out[1]));
        if !(a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite()) {
            return None;
        }
        // The interior angle's half-angle sine from the edges' cosine, and
        // its sine, which bounds how far the sides' lines, each within
        // `slack` of the corner, may meet from it.
        let cos = into[0].mul_add(out[0], into[1] * out[1]) / (a * b);
        let sin = into[0].mul_add(out[1], -(into[1] * out[0])).abs() / (a * b);
        let sin_half = ((1.0 - cos.clamp(-1.0, 1.0)) / 2.0).sqrt();
        // `!(x >= bound)` declines a NaN as well as a small value.
        if !(sin_half >= 1e-3 && sin >= 1e-3 && cos.is_finite()) {
            return None;
        }
        let reach = (margin + slack) * (1.0 / sin_half + 2.0 / sin) * (1.0 + 1e-6)
            + 64.0 * eps * (s.abs() + t.abs());
        if !reach.is_finite() {
            return None;
        }
        lo = [lo[0].min(s - reach), lo[1].min(t - reach)];
        hi = [hi[0].max(s + reach), hi[1].max(t + reach)];
    }
    let (w_lo, w_hi) = (-margin, slab.distance + margin);
    let center = [
        0.5 * (lo[0] + hi[0]),
        0.5 * (lo[1] + hi[1]),
        0.5 * (w_lo + w_hi),
    ];
    let half = [
        0.5 * (hi[0] - lo[0]),
        0.5 * (hi[1] - lo[1]),
        0.5 * (w_hi - w_lo),
    ];
    let radius = half[0].hypot(half[1]).hypot(half[2]) * (1.0 + 1e-9);
    (radius.is_finite()
        && center.iter().all(|c| c.is_finite())
        && lo.iter().chain(&hi).all(|c| c.is_finite()))
    .then_some((center, radius))
}

/// The slab's largest extent: its depth or a section coordinate.
fn slab_extent(slab: &Slab) -> f64 {
    slab.section
        .iter()
        .fold(slab.distance, |a, &[s, t]| a.max(s.abs()).max(t.abs()))
}

/// How far a face box must stand off the slab to be read clear of it.
fn slab_margin(slab: &Slab) -> f64 {
    slab_extent(slab).mul_add(1e-4, 1e-6)
}

/// The corners of `bounds` in the slab's frame.
fn box_corners(bounds: &remus_math::aabb::Aabb3, slab: &Slab) -> Vec<[f64; 3]> {
    (0..8)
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
        .collect()
}

/// The box `bounds` stands more than `margin` off the closed slab: below
/// the moved plane, past the slab's far level, or outside one of its sides.
/// The corners' frame coordinates and the side readings are widened by
/// their rounding at the box's, the origin's and the slab's magnitudes.
fn box_clear_of_slab(bounds: &remus_math::aabb::Aabb3, slab: &Slab, margin: f64) -> bool {
    // A value that is not finite is not read: `largest` would skip a NaN.
    if ![
        bounds.min.x(),
        bounds.min.y(),
        bounds.min.z(),
        bounds.max.x(),
        bounds.max.y(),
        bounds.max.z(),
        margin,
        slab.distance,
    ]
    .iter()
    .chain(slab.sides.iter().flatten())
    .all(|v| v.is_finite())
    {
        return false;
    }
    let corners = box_corners(bounds, slab);
    if !corners.iter().flatten().all(|v| v.is_finite()) {
        return false;
    }
    let world = largest(&[
        bounds.min.x(),
        bounds.min.y(),
        bounds.min.z(),
        bounds.max.x(),
        bounds.max.y(),
        bounds.max.z(),
    ]) + largest(&[slab.origin.x(), slab.origin.y(), slab.origin.z()]);
    let local = corners.iter().fold(slab.distance.abs(), |most, corner| {
        most.max(largest(corner))
    });
    let cut = slab
        .sides
        .iter()
        .fold(0.0_f64, |most, &[_, _, c]| most.max(c.abs()));
    if !(world.is_finite() && local.is_finite()) {
        return false;
    }
    let margin = margin + 64.0 * f64::EPSILON * (world + local + cut);
    corners.iter().all(|&[_, _, w]| w < -margin)
        || corners.iter().all(|&[_, _, w]| w > slab.distance + margin)
        || slab.sides.iter().any(|&[a, b, c]| {
            corners
                .iter()
                .all(|&[s, t, _]| a.mul_add(s, b * t) - c > margin)
        })
}

/// The source fused, in turn, with the prisms of the slab's section between
/// the levels of each of `layers`, on a private arena. The candidate fuses
/// the slab itself, `[(0, d)]`; the witnesses build the same body another
/// way (see [`WITNESSES`]).
fn construct(
    source: &Topology,
    solid: SolidId,
    slab: &Slab,
    layers: &[(f64, f64)],
) -> Result<(Topology, SolidId), Disagreement> {
    let mut scratch = Topology::new();
    let mut result =
        crate::copy::copy_solid_between_with_entity_map(source, &mut scratch, solid)?.solid;
    for (index, &layer) in layers.iter().enumerate() {
        if index > 0 {
            // A layer is fused onto the last one unified, so the next fuse
            // meets whole faces rather than the pieces the last one left.
            let part = diagonal(source, solid)?.max(diagonal(&scratch, result)?);
            let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
            let descents = descent(source, solid, &scratch, result, band, part * DEFLECTION_REL)?;
            (scratch, result) = Finish::Unified.apply(&scratch, result, &descents)?;
        }
        let prism = prism(&mut scratch, slab, layer)?;
        result = boolean(&mut scratch, BooleanOp::Fuse, result, prism)
            .map_err(|error| Disagreement(format!("move boolean fuse: {error}")))?;
    }
    Ok((scratch, result))
}

/// The witnesses' constructions of the edit, tried in order, each from the
/// source alone and another way than the candidate's: the slab's prism
/// started behind the moved plane inside the source (the operands overlap
/// where the candidate's touch), the slab fused in two layers one after the
/// other (split at half its depth, or off centre in case the half lands on
/// the boss's edge), and the slab fused with the operands swapped.
const WITNESSES: [Witness; 4] = [
    Witness::Overlapping,
    Witness::Layers(0.5),
    Witness::Layers(0.381_966_011_250_105_1),
    Witness::Swapped,
];

#[derive(Debug, Clone, Copy)]
enum Witness {
    Overlapping,
    /// Two layers, split at this fraction of the slab's depth.
    Layers(f64),
    Swapped,
}

impl Witness {
    /// The witness's body, on a private arena; `depth` is the
    /// [`witness_depth`].
    fn build(
        self,
        source: &Topology,
        solid: SolidId,
        slab: &Slab,
        depth: f64,
    ) -> Result<(Topology, SolidId), Disagreement> {
        let d = slab.distance;
        match self {
            Self::Overlapping => construct(source, solid, slab, &[(-depth, d)]),
            Self::Layers(fraction) => construct(
                source,
                solid,
                slab,
                &[(0.0, fraction * d), (fraction * d, d)],
            ),
            Self::Swapped => construct_swapped(source, solid, slab),
        }
    }
}

/// The source fused with the slab as the second operand of the fuse: the
/// slab's prism first, then the source.
fn construct_swapped(
    source: &Topology,
    solid: SolidId,
    slab: &Slab,
) -> Result<(Topology, SolidId), Disagreement> {
    let mut scratch = Topology::new();
    let prism = prism(&mut scratch, slab, (0.0, slab.distance))?;
    let copied =
        crate::copy::copy_solid_between_with_entity_map(source, &mut scratch, solid)?.solid;
    let result = boolean(&mut scratch, BooleanOp::Fuse, prism, copied)
        .map_err(|error| Disagreement(format!("move boolean fuse: {error}")))?;
    Ok((scratch, result))
}

/// The prism of the slab's section between the levels `from` and `to`.
fn prism(
    topo: &mut Topology,
    slab: &Slab,
    (from, to): (f64, f64),
) -> Result<SolidId, Disagreement> {
    let floor: Vec<Point3> = slab
        .section
        .iter()
        .map(|&[s, t]| slab.world([s, t, from]))
        .collect();
    let profile = remus_topology::builder::make_planar_face(topo, &floor, Tolerance::new().linear)?;
    crate::extrude::extrude(topo, profile, slab.n, to - from)
        .map_err(|error| Disagreement(format!("move boolean prism: {error}")))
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
    edges_on_faces(source, solid, topo, result, band)?;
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

    // The candidate's surface lies on E's: its vertices, edge points, mesh
    // vertices and points inside every face.
    let mut result_points = surface_points(topo, result, &result_mesh, seed)?;
    result_points.extend(face_interior_points(topo, result, deflection)?);
    for point in result_points {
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
            Side::In => {
                return disagree(format!(
                    "a result surface point {point:?} lies inside the edit's body"
                ));
            }
            Side::Out => {
                return disagree(format!(
                    "a result surface point {point:?} lies outside the edit's body"
                ));
            }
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
    points.extend(cap_samples(slab, seed, slab.distance));
    points
}

/// Samples of the slab's section at level `level` in its frame: a fan of
/// rings about the section's vertex centroid, standing off its edges.
fn cap_samples(slab: &Slab, seed: u64, level: f64) -> Vec<[f64; 3]> {
    #[allow(clippy::cast_precision_loss)]
    let phase = (seed % 997) as f64 / 997.0;
    #[allow(clippy::cast_precision_loss)]
    let fraction = |index: usize| (index as f64 + 0.25 + 0.5 * phase) / FACE_STEPS as f64;
    let count = slab.section.len();
    let mut points = Vec::with_capacity(count * FACE_STEPS * FACE_STEPS);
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
                    level,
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

    /// A slab at `origin` along `n`, with the square section `[-h, h]²` on
    /// the axes `u` and `v` and the given depth.
    fn square_slab(origin: Point3, [n, u, v]: [Vec3; 3], h: f64, distance: f64) -> Slab {
        Slab {
            origin,
            n,
            u,
            v,
            sides: vec![[1.0, 0.0, h], [-1.0, 0.0, h], [0.0, 1.0, h], [0.0, -1.0, h]],
            section: vec![[-h, -h], [h, -h], [h, h], [-h, h]],
            distance,
            side_faces: Vec::new(),
            on: 0.0,
        }
    }

    /// Review of #2173 round 2, finding 2a: a five-sided section whose tip
    /// `(3, 1)` the corner merge drops at `on = 1.5` (the slab 1.5e12 from
    /// the origin) is not bounded by the four corners kept. A line through
    /// the tip at `(2.95, 1, 0.01)` crosses the slab and is read as meeting
    /// it; with the tip kept (`on` at rounding) the section is exact and a
    /// line clear of the tip is still read clear.
    #[test]
    fn a_section_whose_merge_dropped_a_corner_is_not_read_clear() {
        let root = std::f64::consts::FRAC_1_SQRT_2;
        let sides = vec![
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [root, -root, 2.0 * root],
            [root, root, 4.0 * root],
            [0.0, 1.0, 2.0],
        ];
        let slab = |on: f64| {
            let section = section_corners(&sides, 16.0, on).unwrap();
            Slab {
                origin: Point3::new(0.0, 0.0, 1.5e12),
                n: Vec3::new(0.0, 0.0, 1.0),
                u: Vec3::new(1.0, 0.0, 0.0),
                v: Vec3::new(0.0, 1.0, 0.0),
                sides: sides.clone(),
                section,
                distance: 0.1,
                side_faces: Vec::new(),
                on,
            }
        };
        let merged = slab(1.5);
        assert_eq!(merged.section.len(), 4, "the merge drops the tip");
        let margin = slab_margin(&merged);
        let tip = merged.world([2.95, 1.0, 0.01]);
        let direction = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
        assert!(line_meets_slab(tip, direction, &merged, margin));
        let exact = slab(1e-9);
        assert_eq!(exact.section.len(), 5);
        assert!(line_meets_slab(tip, direction, &exact, margin));
        let clear = exact.world([3.5, 1.0, 0.01]);
        assert!(!line_meets_slab(
            clear,
            Vec3::new(0.0, 1.0, 0.0),
            &exact,
            margin
        ));
    }

    /// Review of #2173 round 3, finding 1: a five-sided section scaled by
    /// 1e153 whose right tip's edge products overflow, so its sine reads NaN,
    /// which passed the angle guard and was skipped by `min` and `max`: the
    /// ball missed the tip and a line starting inside the slab beside it read
    /// clear. A non-finite value now declines the ball, so the line meets.
    #[test]
    fn an_overflowing_section_corner_is_not_read_clear() {
        let scale = 1e153;
        let section: Vec<[f64; 2]> = [
            [-7.95, -2.25],
            [-6.95, -3.25],
            [6.95, 3.25],
            [-6.95, 9.75],
            [-7.95, 8.75],
        ]
        .iter()
        .map(|&[s, t]| [s * scale, t * scale])
        .collect();
        // Each edge's outward line, the section counter-clockwise.
        let sides: Vec<[f64; 3]> = (0..section.len())
            .map(|k| {
                let ([ps, pt], [qs, qt]) = (section[k], section[(k + 1) % section.len()]);
                let (ds, dt) = (qs - ps, qt - pt);
                let length = ds.hypot(dt);
                let (a, b) = (dt / length, -ds / length);
                [a, b, a.mul_add(ps, b * pt)]
            })
            .collect();
        let slab = Slab {
            origin: Point3::new(0.0, 0.0, 0.0),
            n: Vec3::new(0.0, 0.0, 1.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            v: Vec3::new(0.0, 1.0, 0.0),
            sides,
            section,
            distance: 1e151,
            side_faces: Vec::new(),
            on: 0.0,
        };
        let margin = slab_margin(&slab);
        let start = Point3::new(6.45e153, 3.25e153, 5e150);
        assert!(
            slab.signed(slab.local(start)) < 0.0,
            "the line starts inside"
        );
        assert!(line_meets_slab(
            start,
            Vec3::new(1.0, 0.0, 0.01),
            &slab,
            margin
        ));
    }

    /// Review of #2173 round 2, finding 2b: a direction of length 1.6e-162,
    /// whose squared norm rounds to the smallest subnormal, is read as the
    /// unit line it spans: a line through the slab meets it, and the same
    /// line beside the slab does not.
    #[test]
    fn a_tiny_direction_is_read_as_its_line() {
        let axes = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        let slab = square_slab(Point3::new(0.0, 0.0, 0.0), axes, 1.0, 1.0);
        let margin = slab_margin(&slab);
        let tiny = Vec3::new(1.6e-162, 0.0, 0.0);
        assert!(line_meets_slab(
            slab.world([-50.0, 0.0, 0.5]),
            tiny,
            &slab,
            margin
        ));
        assert!(!line_meets_slab(
            slab.world([-50.0, 3.0, 0.5]),
            tiny,
            &slab,
            margin
        ));
        assert!(line_meets_slab(
            slab.world([-50.0, 0.0, 0.5]),
            Vec3::new(f64::NAN, 1.0, 0.0),
            &slab,
            margin
        ));
    }

    /// Review of #2173, finding 2a: a circle of radius 1024 about the axis
    /// `(1, 2⁻²⁷, 0)` reaches `1024 · 2⁻²⁷ ≈ 7.63e-6` along x, where
    /// `√(1 − aₓ²)` reads zero. A 0.001 slab from `x = 4e-6` along x, over
    /// the circle's lowest point in y, holds part of it and is not read
    /// clear; moved to `x = 1e-5`, past the reach and the 1.1e-6 margin, it
    /// is.
    #[test]
    fn a_circle_nearly_normal_to_a_coordinate_still_reaches_along_it() {
        let axes = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let axis = Vec3::new(1.0, 2f64.powi(-27), 0.0);
        let center = Point3::new(0.0, 0.0, 0.0);
        let near = square_slab(Point3::new(4e-6, -1024.0, 0.0), axes, 0.0005, 0.001);
        let margin = slab_margin(&near);
        assert!((margin - 1.1e-6).abs() < 1e-12);
        // The circle's point farthest along x lies in the slab.
        let lowest = Point3::new(1024.0 * 2f64.powi(-27), -1024.0, 0.0);
        assert!(near.signed(near.local(lowest)) < 0.0);
        assert!(!circle_clear_of_slab(center, axis, 1024.0, &near, margin));
        let far = square_slab(Point3::new(1e-5, -1024.0, 0.0), axes, 0.0005, 0.001);
        assert!(circle_clear_of_slab(center, axis, 1024.0, &far, margin));
    }

    /// Review of #2173, finding 2b: in the slab's frame, the line through
    /// `(-2³⁶, 0.0005, -2⁻¹⁷)` along `(1, 0, 2⁻⁵³)` reaches the closed slab
    /// at `(0, 0.0005, 0)`, though its rate across the levels is under one
    /// ulp of one; it meets. Lines through `(0, 0.0005, -1e-5)`: level with
    /// the slab's floor it misses, rising 1e-3 per unit it reaches the floor
    /// at `s = 0.01`, outside the section, and rising 0.05 per unit it
    /// reaches it at `s = 2e-4`, inside.
    #[test]
    fn a_line_nearly_parallel_to_the_slab_is_clipped_not_read_parallel() {
        let axes = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        let slab = square_slab(Point3::new(0.0, 0.0, 0.0), axes, 0.0005, 0.001);
        let margin = slab_margin(&slab);
        let at = |[s, t, w]: [f64; 3]| slab.world([s, t, w]);
        let along = |[s, t, w]: [f64; 3]| slab.u * s + slab.v * t + slab.n * w;
        assert!(line_meets_slab(
            at([-(2f64.powi(36)), 0.0005, -(2f64.powi(-17))]),
            along([1.0, 0.0, 2f64.powi(-53)]),
            &slab,
            margin,
        ));
        let start = at([0.0, 0.0005, -1e-5]);
        assert!(!line_meets_slab(
            start,
            along([1.0, 0.0, 0.0]),
            &slab,
            margin
        ));
        assert!(!line_meets_slab(
            start,
            along([1.0, 0.0, 1e-3]),
            &slab,
            margin
        ));
        assert!(line_meets_slab(
            start,
            along([1.0, 0.0, 0.05]),
            &slab,
            margin
        ));
    }

    /// The largest distance from `points` to the plane or cylinder: the
    /// dense-sampling reference the closed-form bound must not fall below.
    fn sampled_off(points: &[Point3], surface: &FaceSurface) -> f64 {
        points
            .iter()
            .map(|&p| match surface {
                FaceSurface::Plane { normal, d } => {
                    (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs() / normal.length()
                }
                FaceSurface::Cylinder(c) => {
                    let a = c.axis() * (1.0 / c.axis().length());
                    let v = p - c.origin();
                    ((v - a * v.dot(a)).length() - c.radius()).abs()
                }
                FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_) => panic!("plane or cylinder"),
            })
            .fold(0.0, f64::max)
    }

    /// A curve with its ends and domain, the carrier it is read against, and
    /// whether it lies on it.
    type BoundCase<'a> = (EdgeCurve, Point3, Point3, (f64, f64), &'a FaceSurface, bool);

    fn samples(curve: &EdgeCurve, start: Point3, end: Point3, (t0, t1): (f64, f64)) -> Vec<Point3> {
        (0..=4096)
            .map(|i| {
                let t = (t1 - t0).mul_add(f64::from(i) / 4096.0, t0);
                curve.evaluate_with_endpoints(t, start, end)
            })
            .collect()
    }

    /// Review of #2157, finding 3: a degree-1 rational edge on `z = 0` that
    /// rises 0.001 at `t = 0.4375`, between the eight samples the earlier
    /// check read, is bounded by its control points and declined; the
    /// same edge flat is accepted.
    #[test]
    fn a_bump_between_samples_is_bounded_by_the_control_hull() {
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let edge = |rise: f64| {
            let nurbs = remus_math::nurbs::curve::NurbsCurve::new(
                1,
                vec![0.0, 0.0, 0.4, 0.4375, 0.47, 1.0, 1.0],
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(4.0, 0.0, 0.0),
                    Point3::new(4.375, 0.0, rise),
                    Point3::new(4.7, 0.0, 0.0),
                    Point3::new(10.0, 0.0, 0.0),
                ],
                vec![1.0; 5],
            )
            .unwrap();
            EdgeCurve::NurbsCurve(nurbs)
        };
        let (start, end) = (Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 0.0, 0.0));
        let bumped = edge(0.001);
        // The eight interior samples the earlier check read all lie flat.
        for step in 1..8 {
            let t = f64::from(step) / 8.0;
            let point = bumped.evaluate_with_endpoints(t, start, end);
            assert!(point.z().abs() <= 1e-15, "sample {t}: {point:?}");
        }
        let off = edge_off_carrier(&bumped, start, end, &plane).unwrap();
        assert!(off >= 0.001, "bound {off}");
        let flat = edge_off_carrier(&edge(0.0), start, end, &plane).unwrap();
        assert!(flat <= 1e-12, "flat bound {flat}");
    }

    /// Lines, circles and ellipses on planes and cylinders, tilted, off
    /// their carriers and exactly on them, near the origin and 1e6 and 1e9
    /// from it: the bound is never below the dense-sampled distance, and
    /// within a few roundings of zero for curves on their carrier.
    #[test]
    fn edge_bounds_cover_the_sampled_distance() {
        use remus_math::curves::{Circle3D, Ellipse3D};
        use remus_math::surfaces::CylindricalSurface;
        let tau = std::f64::consts::TAU;
        for far in [0.0, 1e6, 1e9] {
            let o = Point3::new(far, -0.5 * far, 0.25 * far);
            let at = |x: f64, y: f64, z: f64| Point3::new(o.x() + x, o.y() + y, o.z() + z);
            let rounding = 1e-12 * (far + 100.0);
            // A plane through `o` square to z, and one tilted.
            let n = Vec3::new(0.0, 0.0, 1.0);
            let plane = FaceSurface::Plane {
                normal: n,
                d: n.dot(o - Point3::new(0.0, 0.0, 0.0)),
            };
            let cylinder = FaceSurface::Cylinder(
                CylindricalSurface::new(o, Vec3::new(0.0, 0.0, 1.0), 10.0).unwrap(),
            );
            let cases: Vec<BoundCase<'_>> = vec![
                // In the plane.
                (
                    EdgeCurve::Line,
                    at(1.0, 2.0, 0.0),
                    at(7.0, -3.0, 0.0),
                    (0.0, 1.0),
                    &plane,
                    true,
                ),
                (
                    EdgeCurve::Circle(Circle3D::new(at(3.0, 1.0, 0.0), n, 4.0).unwrap()),
                    at(7.0, 1.0, 0.0),
                    at(7.0, 1.0, 0.0),
                    (0.0, tau),
                    &plane,
                    true,
                ),
                // Lifted and tilted.
                (
                    EdgeCurve::Line,
                    at(1.0, 2.0, 0.0),
                    at(7.0, -3.0, 0.3),
                    (0.0, 1.0),
                    &plane,
                    false,
                ),
                (
                    EdgeCurve::Circle(
                        Circle3D::new(at(3.0, 1.0, 0.01), Vec3::new(0.1, 0.0, 1.0), 4.0).unwrap(),
                    ),
                    at(0.0, 0.0, 0.0),
                    at(0.0, 0.0, 0.0),
                    (0.0, tau),
                    &plane,
                    false,
                ),
                // A ruling and a coaxial circle on the cylinder.
                (
                    EdgeCurve::Line,
                    at(10.0, 0.0, 1.0),
                    at(10.0, 0.0, 9.0),
                    (0.0, 1.0),
                    &cylinder,
                    true,
                ),
                (
                    EdgeCurve::Circle(Circle3D::new(at(0.0, 0.0, 4.0), n, 10.0).unwrap()),
                    at(10.0, 0.0, 4.0),
                    at(10.0, 0.0, 4.0),
                    (0.0, tau),
                    &cylinder,
                    true,
                ),
                // The oblique section of the cylinder by a plane tilted 30°
                // about x: an ellipse with its minor axis along x.
                (
                    EdgeCurve::Ellipse(
                        Ellipse3D::new_with_ref(
                            at(0.0, 0.0, 2.0),
                            Vec3::new(0.0, -0.5, 0.75_f64.sqrt()),
                            10.0 / 0.75_f64.sqrt(),
                            10.0,
                            Vec3::new(0.0, 0.75_f64.sqrt(), 0.5),
                        )
                        .unwrap(),
                    ),
                    at(0.0, 0.0, 0.0),
                    at(0.0, 0.0, 0.0),
                    (0.0, tau),
                    &cylinder,
                    true,
                ),
                // A chord, an off-centre circle and a tilted circle.
                (
                    EdgeCurve::Line,
                    at(10.0, 0.0, 1.0),
                    at(0.0, 10.0, 1.0),
                    (0.0, 1.0),
                    &cylinder,
                    false,
                ),
                (
                    EdgeCurve::Circle(Circle3D::new(at(0.01, 0.0, 4.0), n, 10.0).unwrap()),
                    at(0.0, 0.0, 0.0),
                    at(0.0, 0.0, 0.0),
                    (0.0, tau),
                    &cylinder,
                    false,
                ),
                (
                    EdgeCurve::Circle(
                        Circle3D::new(at(0.0, 0.0, 4.0), Vec3::new(0.0, 0.05, 1.0), 10.0).unwrap(),
                    ),
                    at(0.0, 0.0, 0.0),
                    at(0.0, 0.0, 0.0),
                    (0.0, tau),
                    &cylinder,
                    false,
                ),
            ];
            for (index, (curve, start, end, domain, surface, on)) in cases.iter().enumerate() {
                let bound = edge_off_carrier(curve, *start, *end, surface).unwrap();
                let sampled = sampled_off(&samples(curve, *start, *end, *domain), surface);
                // The samples and their naive distances round at the size of
                // their coordinates; the bound does not.
                let reference = 16.0 * f64::EPSILON * (far + 100.0);
                assert!(
                    bound >= sampled - reference,
                    "case {index} at {far}: bound {bound} below sampled {sampled}"
                );
                if *on {
                    assert!(
                        bound <= rounding,
                        "case {index} at {far}: bound {bound} for a curve on its carrier"
                    );
                } else {
                    assert!(
                        bound <= 2.0 * sampled + rounding,
                        "case {index} at {far}: bound {bound}, sampled {sampled}"
                    );
                }
            }
        }
    }

    /// Re-check of #2157, finding 1: a box's top front edge as a degree-1
    /// rational curve flat on `z = 10` over `[0, 1]` and with a 0.001 rise
    /// over `[2, 3]`, between the same ends. The source uses `[0, 1]`; a
    /// result that only changes the trim to `[2, 3]` is not the source's
    /// edge, is read again and declined; the unchanged trim is carried.
    #[test]
    fn a_carried_curve_with_another_trim_is_read_again() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 10.0, 10.0, 10.0).unwrap();
        let edge = remus_topology::explorer::solid_edges(&source, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| {
                let data = source.edge(edge).unwrap();
                let a = source.vertex(data.start()).unwrap().point();
                let b = source.vertex(data.end()).unwrap().point();
                [a.y(), b.y()].iter().all(|y| y.abs() < 1e-12)
                    && [a.z(), b.z()].iter().all(|z| (z - 10.0).abs() < 1e-12)
            })
            .unwrap();
        let data = source.edge(edge).unwrap();
        let a = source.vertex(data.start()).unwrap().point();
        let b = source.vertex(data.end()).unwrap().point();
        let mid = Point3::new(0.5 * (a.x() + b.x()), 0.0, 10.001);
        let nurbs = remus_math::nurbs::curve::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 2.0, 2.5, 3.0, 3.0],
            vec![a, b, a, mid, b],
            vec![1.0; 5],
        )
        .unwrap();
        let shaped = source.edge_mut(edge).unwrap();
        shaped.set_curve(EdgeCurve::NurbsCurve(nurbs));
        shaped.set_trim(Some((0.0, 1.0)));
        let band = 1e-5;
        let same = source.clone();
        edges_on_faces(&source, solid, &same, solid, band).unwrap();
        let mut retrimmed = source.clone();
        retrimmed.edge_mut(edge).unwrap().set_trim(Some((2.0, 3.0)));
        let peak = retrimmed
            .edge(edge)
            .unwrap()
            .curve()
            .evaluate_with_endpoints(2.5, a, b);
        assert!((peak.z() - 10.001).abs() < 1e-12, "peak {peak:?}");
        assert!(edges_on_faces(&source, solid, &retrimmed, solid, band).is_err());
    }

    /// Re-check of #2157, finding 4: edges on axis-aligned planes and on a
    /// cylinder 5e8 from the origin (and 1e9) bound within a few roundings
    /// of the part's size (1e-11, a millionth of the band), not of the
    /// coordinates': the bound reads the plane's offset error-free and the
    /// cylinder's from its origin, not the coordinates' size.
    #[test]
    fn edges_on_their_carriers_far_out_bound_near_zero() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        for far in [5e8, 5e8 + 51.25, 1e9] {
            let x = far + 46.0;
            let side = FaceSurface::Plane {
                normal: Vec3::new(1.0, 0.0, 0.0),
                d: x,
            };
            let flipped = FaceSurface::Plane {
                normal: Vec3::new(-1.0, 0.0, 0.0),
                d: -x,
            };
            let top = FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 26.0,
            };
            let line = (Point3::new(x, -3.0, 26.0), Point3::new(x, 66.0, 26.0));
            for plane in [&side, &flipped] {
                let off = edge_off_carrier(&EdgeCurve::Line, line.0, line.1, plane).unwrap();
                assert!(off <= 1e-11, "line at {far}: {off}");
            }
            let off = edge_off_carrier(&EdgeCurve::Line, line.0, line.1, &top).unwrap();
            assert!(off <= 1e-11, "line on the top at {far}: {off}");
            let centre = Point3::new(far + 42.0, 57.75, 26.0);
            let circle =
                EdgeCurve::Circle(Circle3D::new(centre, Vec3::new(0.0, 0.0, 1.0), 8.25).unwrap());
            let rim = Point3::new(far + 50.25, 57.75, 26.0);
            let off = edge_off_carrier(&circle, rim, rim, &top).unwrap();
            assert!(off <= 1e-11, "rim on the top at {far}: {off}");
            let wall = FaceSurface::Cylinder(
                CylindricalSurface::new(
                    Point3::new(far + 42.0, 57.75, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    8.25,
                )
                .unwrap(),
            );
            let off = edge_off_carrier(&circle, rim, rim, &wall).unwrap();
            assert!(off <= 1e-11, "rim on the wall at {far}: {off}");
            let ruling = (rim, Point3::new(far + 50.25, 57.75, 0.0));
            let off = edge_off_carrier(&EdgeCurve::Line, ruling.0, ruling.1, &wall).unwrap();
            assert!(off <= 1e-11, "ruling on the wall at {far}: {off}");
            // A hair off still reads.
            let lifted = Point3::new(x, 66.0, 26.0 + 1e-6);
            let off = edge_off_carrier(&EdgeCurve::Line, line.0, lifted, &top).unwrap();
            assert!(off >= 1e-6, "lifted line at {far}: {off}");
        }
    }

    /// Curves with no closed-form bound decline: a rational curve on a
    /// cylinder and a hyperbola on a plane.
    #[test]
    fn unbounded_edges_decline() {
        use remus_math::curves::Hyperbola3D;
        use remus_math::surfaces::CylindricalSurface;
        let cylinder = FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 10.0)
                .unwrap(),
        );
        let nurbs = remus_math::nurbs::curve::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(10.0, 0.0, 0.0), Point3::new(10.0, 0.0, 5.0)],
            vec![1.0, 1.0],
        )
        .unwrap();
        let (a, b) = (Point3::new(10.0, 0.0, 0.0), Point3::new(10.0, 0.0, 5.0));
        assert!(edge_off_carrier(&EdgeCurve::NurbsCurve(nurbs), a, b, &cylinder).is_none());
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let hyperbola = Hyperbola3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            1.0,
        )
        .unwrap();
        assert!(edge_off_carrier(&EdgeCurve::Hyperbola(hyperbola), a, b, &plane).is_none());
    }

    /// A rectangle of sides along the frame's axes, with edges at
    /// coordinates the far square's interpolation cannot reach exactly:
    /// every corner comes back as the sides' exact intersection, and a
    /// section open on one side, or bounded by fewer than three sides, is
    /// declined.
    #[test]
    fn section_corners_are_the_sides_exact_intersections() {
        let (x0, x1, y0, y1) = (-7.3, 46.1, -3.7, 65.9);
        let sides = [
            [-1.0, 0.0, -x0],
            [1.0, 0.0, x1],
            [0.0, -1.0, -y0],
            [0.0, 1.0, y1],
        ];
        let half = 4.0 * 100.0;
        let corners = section_corners(&sides, half, 1e-7).unwrap();
        assert_eq!(corners.len(), 4);
        for want in [[x0, y0], [x1, y0], [x1, y1], [x0, y1]] {
            assert!(
                corners.contains(&want),
                "corner {want:?} exactly among {corners:?}"
            );
        }
        assert!(section_corners(&sides[..3], half, 1e-7).is_err());
        assert!(section_corners(&sides[..2], half, 1e-7).is_err());
    }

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
        let (built, result) = construct(&topo, solid, &slab, &[(0.0, slab.distance)]).unwrap();
        matches_reading(&topo, solid, &built, result, &slab, 7).unwrap();
        for distance in [5.25 - 0.05, 5.25 + 0.05] {
            let mut off = slab.clone();
            off.distance = distance;
            let (built, result) = construct(&topo, solid, &off, &[(0.0, off.distance)]).unwrap();
            assert!(
                matches_reading(&topo, solid, &built, result, &slab, 7).is_err(),
                "a slab {distance} deep is accepted for one 5.25 deep"
            );
        }
    }

    /// The rung's own result for seed 89, finished as unified, and its
    /// witnesses finished the same way.
    fn seed_89_built() -> (Topology, SolidId, Slab, (Topology, SolidId), Vec<Finished>) {
        let (topo, solid, faces) = seed_89();
        let slab = read_slab(&topo, solid, &faces, 5.25).unwrap();
        let depth = witness_depth(&topo, solid, &faces, &slab).unwrap();
        let part = diagonal(&topo, solid).unwrap();
        let (band, deflection) = (
            SURFACE_REL.mul_add(part, SURFACE_ABS),
            part * DEFLECTION_REL,
        );
        let finished = |layers: &[(f64, f64)]| {
            let (built, body) = construct(&topo, solid, &slab, layers).unwrap();
            let descents = descent(&topo, solid, &built, body, band, deflection).unwrap();
            Finish::Unified.apply(&built, body, &descents)
        };
        let candidate = finished(&[(0.0, slab.distance)]).unwrap();
        let witnesses = WITNESSES
            .iter()
            .map(|&witness| {
                let (built, body) = witness.build(&topo, solid, &slab, depth).unwrap();
                let descents = descent(&topo, solid, &built, body, band, deflection).unwrap();
                (witness, Finish::Unified.apply(&built, body, &descents))
            })
            .collect();
        (topo, solid, slab, candidate, witnesses)
    }

    /// Review of #2133: a candidate for seed 89's 5.25 move with a corner
    /// cut 0.2 along each edge from (51.25, −3, 0) is not accepted. The cut
    /// face's edges lie on the edit's boundary and the slab's sample grid
    /// misses it; its interior points, the witness's census and the two-way
    /// distances do not.
    #[test]
    fn a_candidate_with_a_corner_cut_is_declined() {
        let (topo, solid, slab, (built, candidate), witnesses) = seed_89_built();
        let again = |witnesses: &[Finished]| {
            witnesses
                .iter()
                .map(|(witness, built)| {
                    let (topo, body) = built.as_ref().unwrap();
                    (*witness, Ok((topo.clone(), *body)))
                })
                .collect::<Vec<Finished>>()
        };
        accepted(&topo, solid, &slab, 7, &built, candidate, again(&witnesses)).unwrap();

        let mut cut_topo = built.clone();
        let halves = crate::split::split(
            &mut cut_topo,
            candidate,
            Point3::new(51.05, -3.0, 0.0),
            Vec3::new(-1.0, 1.0, 1.0),
        )
        .unwrap();
        let cut = halves.positive;
        let removed = crate::measure::solid_volume(&built, candidate, 1e-4).unwrap()
            - crate::measure::solid_volume(&cut_topo, cut, 1e-4).unwrap();
        assert!(
            (removed - 0.2_f64.powi(3) / 6.0).abs() < 1e-6,
            "the cut removes the corner tetrahedron ({removed})"
        );
        assert!(
            matches_reading(&topo, solid, &cut_topo, cut, &slab, 7).is_err(),
            "the reading reads the cut face's interior"
        );
        for (witness, built) in &witnesses {
            let (witness_topo, body) = built.as_ref().unwrap();
            assert!(
                bodies_agree(&cut_topo, cut, witness_topo, *body, 7).is_err(),
                "witness {witness:?} tells the cut candidate apart"
            );
        }
        assert!(accepted(&topo, solid, &slab, 7, &cut_topo, cut, again(&witnesses)).is_err());
    }

    /// Review of #2133: seed 89's `y_min` side on the carrier
    /// `y = −3 + 9e-13·(x + 7)`. Its lean moves it 2.7e-7 over a 300 000
    /// move, past the tolerance the prism's square side may stand off it,
    /// so the slab is declined; over the generator's 5.25 it stays inside.
    #[test]
    fn a_side_leaning_off_square_is_declined() {
        let (mut topo, solid, faces) = seed_89();
        let y_min = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { normal, d }
                        if normal.y().abs() > 0.5 && (d / normal.y() + 3.0).abs() < 1e-9)
            })
            .unwrap();
        let FaceSurface::Plane { normal, .. } = topo.face(y_min).unwrap().surface().clone() else {
            unreachable!()
        };
        let ny = normal.y();
        topo.face_mut(y_min)
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal: Vec3::new(-ny * 9e-13, ny, 0.0),
                d: ny * (-3.0 + 9e-13 * 7.0),
            });
        let Disagreement(reason) = read_slab(&topo, solid, &faces, 300_000.0).unwrap_err();
        assert!(reason.contains("leans off square"), "{reason}");
        read_slab(&topo, solid, &faces, 5.25).unwrap();
    }

    /// The outward reading never reads an inward move (it removes material;
    /// [`inward`] reads it).
    #[test]
    fn an_inward_move_is_declined() {
        let (topo, solid, faces) = seed_89();
        assert!(read_slab(&topo, solid, &faces, -5.25).is_err());
    }
}
