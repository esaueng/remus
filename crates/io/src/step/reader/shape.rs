//! Every face a STEP file states, with the body it belongs to.
//!
//! The other readers answer "which bodies does this file hold" and leave out
//! what they do not build, with a diagnostic. That is no ground for saying
//! what a file is. This one builds solids, surface models, faceted bodies
//! and faces no body owns, each where the product structure places it, or
//! fails and says whether the file is damaged, contradicts itself, or holds
//! something this kernel does not read.
//!
//! A solid counts as one only where its shells close. The faces of one that
//! does not are there all the same, as those of a surface model are.

use std::collections::{BTreeMap, HashMap, HashSet};

use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_operations::copy::copy_and_transform_solid_detailed;
use remus_operations::face_sense::{
    InwardFaces, LoopSense, face_loop_sense, inward_by_few_faces, inward_faces,
};
use remus_operations::transform::TransformPolicy;
use remus_topology::BodyClass;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::{Solid, SolidId};

use super::loose_surfaces::{self, LooseSurface, loose_surfaces};
use super::solid_audit::{Closure, OffFaces, SolidFinding, fits_a_solid};
use super::structure::{ProductGraph, UNREAD_BODY_KINDS, unread_bodies};
use super::structure_damage::{missing_entity, places_bodies};
use super::unread_faces::{Unread, leave_out};
use super::wording::{Wording, kind_among};
use super::{
    BodyRoots, ImportLimits, IoError, StepBuilder, StepEntity, StepImportDiagnostic,
    ensure_input_size, ensure_limit, facets, is_sheet_model, is_solid_brep,
    legacy_cone_pcurve_header, merge_split_rim_arcs, parse_plain_entities,
    parse_refs_outside_strings, resolve_unit_scale, restate, tessellated_bodies_only,
};

/// Why a file has no shape to speak of.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(in crate::step) enum ShapeRefusal {
    /// The text is not a whole STEP file.
    Damaged(String),
    /// The text is whole, but what it states about a shape cannot all hold.
    Contradictory(String),
    /// The file states something this reader does not build.
    Unsupported(String),
    /// Reading it takes more than the caller allows.
    LimitExceeded(String),
    /// The file states no face.
    NoFaces,
}

/// Where the normals of a solid's faces point.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(in crate::step) struct Sides {
    /// Every face was turned round: some pointed into the material, and none
    /// out of it.
    pub(in crate::step) turned: bool,
    /// Some faces point into the material and some out of it, or may be other
    /// regions of their surfaces than were meant. Nothing was turned.
    pub(in crate::step) contradict: bool,
    /// Faces, by their places among those of the solid, of which nothing is
    /// known. All others point out of the material, unless they
    /// [`contradict`](Self::contradict).
    pub(in crate::step) undecided: Vec<usize>,
}

impl Sides {
    /// What is to be done about `found` of the faces of a closed solid.
    ///
    /// A solid is only ever turned as a whole. Where its faces disagree,
    /// either the file is wrong in some of them or what was found is, and
    /// turning those that seem to look inward gives a wrong solid that
    /// nothing tells from a right one.
    /// Nor is it where the file would be as right with a few other faces
    /// turned instead, which is another solid.
    fn of(
        topo: &Topology,
        solid: SolidId,
        faces: &[FaceId],
        found: &InwardFaces,
    ) -> Result<Self, IoError> {
        let outward = faces.len() - found.inward.len() - found.undecided.len();
        let undecided: HashSet<FaceId> = found.undecided.iter().copied().collect();
        let turned = !found.inward.is_empty() && outward == 0 && !inward_by_few_faces(topo, solid)?;
        Ok(Self {
            turned,
            contradict: !found.inward.is_empty() && !turned,
            undecided: (0..faces.len())
                .filter(|&place| undecided.contains(&faces[place]))
                .collect(),
        })
    }
}

/// One body a file states, placed.
///
/// Whatever the file calls it, it is held as a [`Solid`] so that it can be
/// copied and meshed; [`Self::is_solid`] says whether it is one.
#[derive(Debug, Clone)]
pub(in crate::step) struct ShapeBody {
    /// The entity that states it.
    pub(in crate::step) entity: u64,
    pub(in crate::step) solid: SolidId,
    /// Stated as a solid, and closed.
    pub(in crate::step) is_solid: bool,
    /// Stated as a solid, so that the normals of its faces say where the
    /// material is.
    pub(in crate::step) is_stated_solid: bool,
    /// The face entity each face was built from, in the order of
    /// [`solid_faces`].
    pub(in crate::step) face_entities: Vec<u64>,
    /// Edges that bound one face, once.
    pub(in crate::step) open_edges: usize,
    /// Where its faces point, if it is a solid.
    pub(in crate::step) sides: Sides,
    /// Edges that leave the surface of a face they bound, if it is stated as
    /// a solid.
    pub(in crate::step) off_faces: OffFaces,
    /// What its own representation declares it is known to, in millimetres,
    /// and no less than the kernel tolerance.
    pub(in crate::step) uncertainty: f64,
}

/// A whole file.
#[derive(Debug)]
pub(in crate::step) struct Shape {
    pub(in crate::step) bodies: Vec<ShapeBody>,
    pub(in crate::step) diagnostics: Vec<StepImportDiagnostic>,
    /// The coarsest uncertainty the file declares for a body it holds, in
    /// millimetres, and no less than the kernel tolerance.
    pub(in crate::step) uncertainty: f64,
    /// Bodies that stand where they are defined as the file, which places
    /// others, does not say where they belong.
    pub(in crate::step) unplaced: usize,
    /// Faces that are not there because the file lacks a part of them.
    pub(in crate::step) unread: Unread,
    /// Surfaces that are not there because they are no faces.
    pub(in crate::step) surfaces: Vec<LooseSurface>,
}

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// Surfaces that stand for a face where a file without bodies states them,
/// listed or not.
const LOOSE_SURFACES: [&str; 3] = [
    "RECTANGULAR_TRIMMED_SURFACE",
    "CURVE_BOUNDED_SURFACE",
    "RECTANGULAR_COMPOSITE_SURFACE",
];

/// Build every body of `input` in `topo`, which must be empty.
///
/// The text is taken in one wording ([`super::wording`]), so it does not
/// matter which of several ways the file writes something in.
///
/// Where the file names entities it does not state, the faces that rest on
/// them are left out and named in [`Shape::unread`]. A file of which nothing
/// can be read that way is damaged.
///
/// An edge that leaves a face it bounds by more than `most_gap` millimetres is
/// counted ([`ShapeBody::off_faces`]) whatever uncertainty the file declares.
///
/// `topo` keeps what a failed attempt allocated.
pub(in crate::step) fn read_shape(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
    most_gap: f64,
) -> Result<Shape, ShapeRefusal> {
    ensure_input_size(input.len(), limits).map_err(whole)?;
    let mut entities = parse_plain_entities(input, limits).map_err(damaged)?;
    facets::check_sections(input, limits, entities.len()).map_err(damaged)?;
    match build(input, &mut entities, topo, limits, most_gap) {
        Ok(shape) if shape.bodies.is_empty() => Err(ShapeRefusal::NoFaces),
        Ok(shape) => Ok(shape),
        Err(refusal @ ShapeRefusal::Contradictory(_)) => {
            // What is missing is told from what the file states alone, not
            // from what was added to it or rewritten since.
            drop(entities);
            let stated = parse_plain_entities(input, limits).map_err(damaged)?;
            let Some(damage) = dangling_reference(&stated) else {
                return Err(refusal);
            };
            *topo = Topology::new();
            read_the_rest(input, stated, topo, limits, most_gap).unwrap_or(Err(damage))
        }
        Err(refusal) => Err(refusal),
    }
}

/// The bodies of a file, of which `entities` is all it states, less the faces
/// it lacks a part of. `None` where that is not what keeps it from being
/// read.
fn read_the_rest(
    input: &str,
    mut entities: Entities<'_>,
    topo: &mut Topology,
    limits: ImportLimits,
    most_gap: f64,
) -> Option<Result<Shape, ShapeRefusal>> {
    restate::restate_kinds(&mut entities).ok()?;
    let unread = leave_out(&mut entities);
    if unread.faces.is_empty() {
        return None;
    }
    match build(input, &mut entities, topo, limits, most_gap) {
        Ok(shape) if shape.bodies.is_empty() => None,
        Ok(shape) => Some(Ok(Shape { unread, ..shape })),
        Err(ShapeRefusal::Contradictory(_) | ShapeRefusal::NoFaces) => None,
        Err(refusal) => Some(Err(refusal)),
    }
}

/// What an error says of a file whose text is whole.
fn whole(error: IoError) -> ShapeRefusal {
    let text = error.to_string();
    match error {
        IoError::UnsupportedEntity { .. } => ShapeRefusal::Unsupported(text),
        IoError::LimitExceeded { .. } => ShapeRefusal::LimitExceeded(text),
        _ => ShapeRefusal::Contradictory(text),
    }
}

/// What an error says of a file whose text is still being read.
fn damaged(error: IoError) -> ShapeRefusal {
    match whole(error) {
        ShapeRefusal::Contradictory(text) => ShapeRefusal::Damaged(text),
        refusal => refusal,
    }
}

/// The first reference to an entity the file does not state.
fn dangling_reference(entities: &Entities<'_>) -> Option<ShapeRefusal> {
    entities
        .iter()
        .filter_map(|(&id, entity)| {
            parse_refs_outside_strings(entity.attrs_str())
                .into_iter()
                .find(|reference| !entities.contains_key(reference))
                .map(|reference| (id, reference))
        })
        .min()
        .map(not_stated)
}

fn not_stated((id, reference): (u64, u64)) -> ShapeRefusal {
    ShapeRefusal::Damaged(format!(
        "#{id} refers to #{reference}, which the file does not state"
    ))
}

fn build(
    input: &str,
    entities: &mut Entities<'_>,
    topo: &mut Topology,
    limits: ImportLimits,
    most_gap: f64,
) -> Result<Shape, ShapeRefusal> {
    restate::restate_kinds(entities).map_err(whole)?;
    // Before anything is added that the file does not state.
    let places_bodies = places_bodies(entities);
    if let Some(missing) = missing_entity(entities, places_bodies) {
        return Err(not_stated(missing));
    }
    let surfaces = loose_surfaces(entities);
    let unlisted = restate::restate_bodies(entities, limits).map_err(whole)?;
    let entities = &*entities;
    if let Some(StepImportDiagnostic::BodiesNotRead {
        body_type,
        body_entity,
        ..
    }) = unread_bodies(entities, true).first()
    {
        return Err(ShapeRefusal::Unsupported(format!(
            "{body_type} #{body_entity}"
        )));
    }
    if let Some((entity, kind)) = loose_surfaces::unread_form(entities) {
        return Err(ShapeRefusal::Unsupported(format!("{kind} #{entity}")));
    }
    let mut roots: Vec<u64> = entities
        .iter()
        .filter(|(_, entity)| is_solid_brep(entity) || is_sheet_model(entity))
        .map(|(&id, _)| id)
        .collect();
    roots.sort_unstable();
    if roots.is_empty() {
        return build_without_roots(entities, topo, limits, surfaces);
    }

    let units = resolve_unit_scale(entities, true)
        .map_err(whole)?
        .ok_or_else(|| ShapeRefusal::Contradictory("no length unit".to_string()))?;
    let mut builder =
        StepBuilder::new_with_roots(topo, entities, units, limits, BodyRoots::Everything)
            .map_err(whole)?;
    builder.legacy_cone_pcurves =
        legacy_cone_pcurve_header(input, limits, Wording::Plain).map_err(whole)?;
    builder.judges_bodies = true;
    builder.most_gap = most_gap;
    let placed = ProductGraph::read_bodies(entities, true).and_then(|graph| {
        let placements = graph.placements(&builder, limits)?;
        Ok((graph, placements))
    });
    let uncertainty = roots
        .iter()
        .filter_map(|root| builder.brep_tolerance_caps.get(root))
        .fold(Tolerance::new().linear, |most, &cap| most.max(cap));

    let mut definitions: BTreeMap<u64, Vec<ShapeBody>> = BTreeMap::new();
    for root in roots {
        let bodies = if entities.get(&root).is_some_and(is_solid_brep) {
            vec![build_solid(&mut builder, root).map_err(whole)?]
        } else {
            build_sheets(&mut builder, root).map_err(whole)?
        };
        definitions.insert(root, bodies);
    }
    let mut diagnostics = std::mem::take(&mut builder.diagnostics);
    drop(builder);
    diagnostics.extend(unlisted);
    diagnostics.extend(loose_surfaces::report(&surfaces));
    for body in definitions.values().flatten() {
        if body.sides.turned {
            turn_round(topo, body.solid).map_err(whole)?;
        }
    }

    let instances = placed.and_then(|(graph, placements)| {
        Ok(graph
            .expand(&definitions, &placements, limits)?
            .instances
            .into_iter()
            .map(|instance| (instance.brep, instance.world, instance.node.is_some()))
            .collect::<Vec<_>>())
    });
    let instances = match instances {
        Ok(instances) => instances,
        Err(IoError::LimitExceeded {
            resource,
            limit,
            actual,
        }) => {
            return Err(whole(IoError::LimitExceeded {
                resource,
                limit,
                actual,
            }));
        }
        Err(error) => {
            diagnostics.push(StepImportDiagnostic::ProductStructureNotRead {
                reason: error.to_string(),
            });
            definitions
                .keys()
                .map(|&root| (root, Mat4::identity(), false))
                .collect()
        }
    };
    let unplaced = if places_bodies {
        let bodies_of = |root| definitions.get(root).map_or(0, Vec::len);
        instances
            .iter()
            .filter(|(.., is_placed)| !is_placed)
            .map(|(root, ..)| bodies_of(root))
            .sum()
    } else {
        0
    };
    let bodies = place(topo, &definitions, &instances, limits).map_err(whole)?;
    for body in definitions.values().flatten() {
        if !body.is_solid && entities.get(&body.entity).is_some_and(is_solid_brep) {
            // An open one is reported by the audit already.
            let reported = diagnostics.iter().any(|diagnostic| {
                matches!(diagnostic, StepImportDiagnostic::ShellNotClosed { solid_entity, .. }
                    if *solid_entity == body.entity)
            });
            if !reported {
                diagnostics.push(StepImportDiagnostic::SolidClosureUndecided {
                    solid_entity: body.entity,
                });
            }
        }
    }
    Ok(Shape {
        bodies,
        diagnostics,
        uncertainty,
        unplaced,
        unread: Unread::default(),
        surfaces,
    })
}

/// A file with no exact body: a tessellated one, one that states surfaces
/// this reader does not trim, or none.
fn build_without_roots(
    entities: &Entities<'_>,
    topo: &mut Topology,
    limits: ImportLimits,
    surfaces: Vec<LooseSurface>,
) -> Result<Shape, ShapeRefusal> {
    if let Some(StepImportDiagnostic::TessellatedBodiesOnly {
        tessellated_entity, ..
    }) = tessellated_bodies_only(entities)
    {
        // Whatever the facet reader turns down here it does not build; only
        // a defect of the indices is the file's own.
        let (solid, origins) = facets::read_open(entities, topo, limits).map_err(whole)?;
        let face_entities: Vec<u64> = origins.iter().map(|face| face.source_face).collect();
        let (open_edges, closed, sides) = close_facets(topo, solid).map_err(whole)?;
        let mut diagnostics = loose_surfaces::report(&surfaces);
        if closed.is_none() {
            diagnostics.push(StepImportDiagnostic::SolidClosureUndecided {
                solid_entity: tessellated_entity,
            });
        }
        return Ok(Shape {
            bodies: vec![ShapeBody {
                entity: tessellated_entity,
                solid,
                is_solid: closed == Some(true),
                is_stated_solid: entities
                    .get(&tessellated_entity)
                    .is_some_and(|entity| kind_among(entity, &["TESSELLATED_SOLID"]).is_some()),
                face_entities,
                open_edges,
                sides,
                off_faces: OffFaces::default(),
                uncertainty: Tolerance::new().linear,
            }],
            diagnostics,
            uncertainty: Tolerance::new().linear,
            unplaced: 0,
            unread: Unread::default(),
            surfaces,
        });
    }
    let listed = surfaces
        .first()
        .map(|surface| (surface.entity, surface.kind.to_string()));
    let unread = entities
        .iter()
        .filter_map(|(&id, entity)| {
            kind_among(entity, &LOOSE_SURFACES)
                .or_else(|| kind_among(entity, &UNREAD_BODY_KINDS))
                .map(|kind| (id, kind.to_string()))
        })
        .chain(listed)
        .min();
    match unread {
        Some((id, kind)) => Err(ShapeRefusal::Unsupported(format!("{kind} #{id}"))),
        None => Err(ShapeRefusal::NoFaces),
    }
}

/// The edges of a tessellated body that bound one triangle, whether it is
/// closed, if that can be told, and where its triangles look.
fn close_facets(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<(usize, Option<bool>, Sides), IoError> {
    let faces = solid_faces(topo, solid)?;
    let uses = open_edges(topo, &faces)?;
    if !uses.even {
        return Ok((uses.single, Some(false), Sides::default()));
    }
    let found = inward_faces(topo, solid)?;
    if !fits_a_solid(topo, &faces, &[], &found)? {
        return Ok((uses.single, None, Sides::default()));
    }
    let sides = Sides::of(topo, solid, &faces, &found)?;
    if sides.turned {
        turn_round(topo, solid)?;
    }
    Ok((uses.single, Some(true), sides))
}

/// Edges by how often a set of faces uses them.
struct EdgeUses {
    /// Used once.
    single: usize,
    /// None is used an odd number of times.
    even: bool,
}

fn open_edges(topo: &Topology, faces: &[FaceId]) -> Result<EdgeUses, IoError> {
    let mut uses: HashMap<EdgeId, usize> = HashMap::new();
    for &face in faces {
        for oriented in topo.face_oriented_edges(face)? {
            *uses.entry(oriented.edge()).or_default() += 1;
        }
    }
    Ok(EdgeUses {
        single: uses.values().filter(|&&count| count == 1).count(),
        even: uses.values().all(|count| count % 2 == 0),
    })
}

/// The face entities of a body's faces, in the order of [`solid_faces`].
fn face_entities(built: &[(u64, FaceId)], faces: &[FaceId]) -> Vec<u64> {
    let entity: HashMap<FaceId, u64> = built.iter().map(|&(entity, face)| (face, entity)).collect();
    faces
        .iter()
        .map(|face| entity.get(face).copied().unwrap_or(0))
        .collect()
}

/// A solid as the file states it. One whose [`Sides::turned`] is set has yet
/// to be turned round.
fn build_solid(builder: &mut StepBuilder<'_>, root: u64) -> Result<ShapeBody, IoError> {
    let solid = builder.build_solid_root(root)?;
    merge_split_rim_arcs(builder.topo, solid, Tolerance::new())?;
    let finding = builder.findings.remove(&root);
    let off_faces = finding
        .as_ref()
        .map(|finding| finding.off_faces)
        .unwrap_or_default();
    let faces = solid_faces(builder.topo, solid)?;
    let closed = finding.filter(|finding| finding.closure == Closure::Closed);
    let is_solid = closed.is_some();
    let sides = match closed {
        Some(SolidFinding {
            inward,
            undecided,
            folds_back,
            ..
        }) => {
            let found = InwardFaces { inward, undecided };
            let sides = Sides::of(builder.topo, solid, &faces, &found)?;
            Sides {
                turned: sides.turned && !folds_back,
                contradict: sides.contradict || folds_back,
                ..sides
            }
        }
        None => Sides::default(),
    };
    Ok(ShapeBody {
        entity: root,
        solid,
        is_solid,
        is_stated_solid: true,
        face_entities: face_entities(&builder.built_faces, &faces),
        open_edges: open_edges(builder.topo, &faces)?.single,
        sides,
        off_faces,
        uncertainty: builder.stated_uncertainty(root),
    })
}

/// The shells of a surface model, a body each.
fn build_sheets(builder: &mut StepBuilder<'_>, root: u64) -> Result<Vec<ShapeBody>, IoError> {
    builder.built_faces.clear();
    let sheets = builder.build_sheet_root(root)?;
    let mut bodies = Vec::with_capacity(sheets.len());
    for sheet in sheets {
        builder.topo.set_shell_body_class(sheet, BodyClass::Solid)?;
        let solid = builder.topo.add_solid(Solid::new(sheet, Vec::new()));
        let faces = solid_faces(builder.topo, solid)?;
        bodies.push(ShapeBody {
            entity: root,
            solid,
            is_solid: false,
            is_stated_solid: false,
            face_entities: face_entities(&builder.built_faces, &faces),
            open_edges: open_edges(builder.topo, &faces)?.single,
            sides: Sides::default(),
            off_faces: OffFaces::default(),
            uncertainty: builder.stated_uncertainty(root),
        });
    }
    Ok(bodies)
}

/// Turn every face of a solid round, so that normals that point into the
/// material leave it.
///
/// Where the loops of a face contradict its normal the loops are right: they
/// already run against those of its neighbours, and must go on doing so.
pub(in crate::step) fn turn_round(topo: &mut Topology, solid: SolidId) -> Result<(), IoError> {
    let faces = solid_faces(topo, solid)?;
    let mut contradicted = Vec::new();
    let mut unsure = Vec::new();
    for &face in &faces {
        match face_loop_sense(topo, face)? {
            LoopSense::Contradicts => contradicted.push(face),
            // The loops of a sphere choose its region, and always fit.
            LoopSense::Undecided
                if !matches!(topo.face(face)?.surface(), FaceSurface::Sphere(_)) =>
            {
                unsure.push(face);
            }
            LoopSense::Agrees | LoopSense::Undecided => {}
        }
        topo.face_mut(face)?.compose_orientation(true);
    }
    topo.reverse_face_boundaries(&contradicted)?;
    let along = runs_along_neighbours(topo, &faces, &unsure)?;
    topo.reverse_face_boundaries(&along)?;
    Ok(())
}

/// Those of `unsure` that use every edge they share with one other face, which
/// is none of them, the way that one does, and not against it.
fn runs_along_neighbours(
    topo: &Topology,
    faces: &[FaceId],
    unsure: &[FaceId],
) -> Result<Vec<FaceId>, IoError> {
    if unsure.is_empty() {
        return Ok(Vec::new());
    }
    let is_unsure: HashSet<FaceId> = unsure.iter().copied().collect();
    let mut uses: HashMap<EdgeId, Vec<(FaceId, bool)>> = HashMap::new();
    for &face in faces {
        let reversed = topo.face(face)?.is_reversed();
        for used in topo.face_oriented_edges(face)? {
            let forward = used.is_forward() != reversed;
            uses.entry(used.edge()).or_default().push((face, forward));
        }
    }
    // For each how many neighbours run with it, and how many against it.
    let mut found: HashMap<FaceId, [usize; 2]> = HashMap::new();
    for shared in uses.values() {
        if let &[(a, a_forward), (b, b_forward)] = shared.as_slice()
            && is_unsure.contains(&a) != is_unsure.contains(&b)
        {
            let face = if is_unsure.contains(&a) { a } else { b };
            found.entry(face).or_default()[usize::from(a_forward != b_forward)] += 1;
        }
    }
    Ok(unsure
        .iter()
        .copied()
        .filter(|face| {
            found
                .get(face)
                .is_some_and(|&[along, against]| along > 0 && against == 0)
        })
        .collect())
}

/// Every occurrence of every body. The first unmoved one of each is the body
/// as defined; the others are copies, so none shares topology with another.
fn place(
    topo: &mut Topology,
    definitions: &BTreeMap<u64, Vec<ShapeBody>>,
    instances: &[(u64, Mat4, bool)],
    limits: ImportLimits,
) -> Result<Vec<ShapeBody>, IoError> {
    let mut used = HashSet::new();
    let mut copied = 0usize;
    let mut placed = Vec::new();
    for &(root, world, _) in instances {
        let as_defined = world == Mat4::identity() && used.insert(root);
        for body in definitions.get(&root).into_iter().flatten() {
            if as_defined {
                placed.push(body.clone());
                continue;
            }
            // Repeated large parts refuse with a limit instead of
            // exhausting memory.
            copied = copied
                .saturating_add(solid_faces(topo, body.solid)?.len())
                .saturating_add(solid_edges(topo, body.solid)?.len())
                .saturating_add(solid_vertices(topo, body.solid)?.len());
            ensure_limit(
                "STEP occurrence copy entities",
                copied,
                limits.max_model_entities,
            )?;
            let (solid, _) = copy_and_transform_solid_detailed(
                topo,
                body.solid,
                &world,
                TransformPolicy::ExactOnly,
            )?;
            placed.push(ShapeBody {
                solid,
                ..body.clone()
            });
        }
    }
    Ok(placed)
}
