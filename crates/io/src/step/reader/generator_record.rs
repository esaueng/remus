//! Reading the Remus surface-generator property
//! ([`crate::step::generator_record`]) back to the surfaces it names.
//!
//! The index is built once per import from the parsed entities and never
//! fails: a chain that is incomplete, ambiguous or malformed anywhere (a
//! foreign file reusing the names, an edited payload, two declarations
//! naming one surface, however well formed either payload is) contributes
//! nothing, and the surface it would have named imports unrecorded, as
//! before. A record found here is still untrusted: the
//! builder attaches it only once it regenerates the imported net
//! ([`crate::step::generator_record::attach_verified`]).
//!
//! Both questions asked here, which surfaces carry one record and which
//! dangling shape links are record links, are answered from maps built in a
//! fixed number of linear passes over the entities: each entity's
//! attributes are parsed once per pass, each representation's item list
//! once, and references are taken only from parsed attribute text outside
//! string literals. No answer walks the file per link or per path, so a
//! hostile file with many links, declarations or shared paths costs time
//! linear in its size.

use std::collections::{HashMap, HashSet};

use remus_math::nurbs::generator::SurfaceGenerator;

use super::{
    AttrSlot, AttrSlotSpans, EntityKind, StepEntity, attr_text_value, exact_reference_list,
    find_exact_composite_component, is_step_identifier_byte, is_step_ignored_byte,
    parse_refs_outside_strings, split_attr_slots, step_string_inner, uri_token_end,
};
use crate::step::generator_record::{ASSIGNMENT, PROPERTY_NAME, decode};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

#[cfg(test)]
thread_local! {
    static WORK: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Counts units of work (an entity visited, a reference or list item read)
/// in tests, so they can check that the work grows linearly with the file.
#[cfg(test)]
fn tick(units: usize) {
    WORK.with(|work| work.set(work.get() + units));
}

#[cfg(not(test))]
const fn tick(_units: usize) {}

/// The one value seen for each key, `None` for a key seen more than once.
type Unique = HashMap<u64, Option<u64>>;

fn note(unique: &mut Unique, key: u64, value: u64) {
    unique
        .entry(key)
        .and_modify(|seen| *seen = None)
        .or_insert(Some(value));
}

/// Who reaches an entity: exactly one entity, or more than one. Absent from
/// a map means nobody. Capped at two so merging costs O(1) and a value
/// shared by many paths is never expanded per path.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reach {
    One(u64),
    Many,
}

fn reach(map: &mut HashMap<u64, Reach>, key: u64, by: Reach) {
    map.entry(key)
        .and_modify(|seen| {
            if *seen != by {
                *seen = Reach::Many;
            }
        })
        .or_insert(by);
}

/// The only member of `entity`'s reference list at `slot`, if it has
/// exactly one.
fn only_item(entity: &StepEntity<'_>, slot: usize) -> Option<u64> {
    let slots = split_attr_slots(&entity.attrs);
    let Some(AttrSlot::List(list)) = slots.get(slot) else {
        return None;
    };
    let items = exact_reference_list(list).ok()?;
    tick(items.len());
    match items.as_slice() {
        [item] => Some(*item),
        _ => None,
    }
}

/// Every reference a representation lists as an item, read permissively
/// for counting: its `items` attribute (slot 1), or for a complex instance
/// that of its `REPRESENTATION` partial; a complex instance without one
/// counts every reference it makes. Whatever its type: a representation of
/// any kind may carry a surface.
fn listed_items(entity: &StepEntity<'_>) -> Vec<u64> {
    let attrs = if entity.is_complex() {
        match find_exact_composite_component(&entity.attrs, "REPRESENTATION") {
            Some(partial) => partial,
            None => return parse_refs_outside_strings(&entity.attrs),
        }
    } else {
        entity.attrs.as_ref()
    };
    match split_attr_slots(attrs).get(1) {
        Some(AttrSlot::List(items)) => parse_refs_outside_strings(items),
        Some(AttrSlot::Ref(item)) => vec![*item],
        _ => Vec::new(),
    }
}

/// The partial entities a complex B-spline surface may be built from: the
/// writer's own rational form uses exactly these.
const SURFACE_PARTIALS: [&str; 7] = [
    "B_SPLINE_SURFACE",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "RATIONAL_B_SPLINE_SURFACE",
    "BOUNDED_SURFACE",
    "SURFACE",
    "GEOMETRIC_REPRESENTATION_ITEM",
    "REPRESENTATION_ITEM",
];

/// Whether the complex instance `text` (its attribute text, closed by the
/// instance's own `)`) is a B-spline surface and nothing else: it has a
/// `B_SPLINE_SURFACE` partial, every partial is one of
/// [`SURFACE_PARTIALS`], none repeats, and nothing but partials stands at
/// its top level. A partial of any other type (a `MANIFOLD_SOLID_BREP`
/// beside the surface, a user keyword, a URI token) means it is not one.
fn is_surface_only_complex(text: &str) -> bool {
    let bytes = text.as_bytes();
    let mut seen = [false; SURFACE_PARTIALS.len()];
    let mut name = String::new();
    // Whether a space came after the last byte of `name`.
    let mut spaced = false;
    let mut in_string = false;
    let mut depth = 0usize;
    let mut i = 0usize;
    while i < bytes.len() {
        let byte = bytes[i];
        if in_string {
            if byte == b'\'' {
                if bytes.get(i + 1) == Some(&b'\'') {
                    i += 2;
                    continue;
                }
                in_string = false;
            }
            i += 1;
            continue;
        }
        if is_step_ignored_byte(byte) {
            i += 1;
            continue;
        }
        if let Some(after) = uri_token_end(bytes, i) {
            if depth == 0 {
                return false;
            }
            i = after;
            continue;
        }
        match byte {
            b'\'' if depth > 0 => in_string = true,
            b'(' => {
                if depth == 0 {
                    let Some(at) = SURFACE_PARTIALS
                        .iter()
                        .position(|partial| partial.eq_ignore_ascii_case(&name))
                    else {
                        return false;
                    };
                    if std::mem::replace(&mut seen[at], true) {
                        return false;
                    }
                    name.clear();
                    spaced = false;
                }
                depth += 1;
            }
            b')' => {
                if depth == 0 {
                    // The instance's own `)`: only blanks may follow.
                    return name.is_empty()
                        && seen[0]
                        && bytes[i + 1..]
                            .iter()
                            .all(|&rest| rest == b' ' || is_step_ignored_byte(rest));
                }
                depth -= 1;
            }
            b' ' if depth == 0 => spaced = !name.is_empty(),
            _ if depth == 0 && is_step_identifier_byte(byte) => {
                if spaced {
                    return false;
                }
                name.push(char::from(byte));
            }
            _ if depth == 0 => return false,
            _ => {}
        }
        i += 1;
    }
    false
}

/// Whether `entity` is a B-spline surface and nothing else, simple or
/// complex: the only geometry a record is written for.
fn is_record_surface(entity: &StepEntity<'_>) -> bool {
    match entity.kind {
        EntityKind::BSplineSurfaceWithKnots | EntityKind::BSplineSurface => true,
        EntityKind::Complex => is_surface_only_complex(&entity.attrs),
        _ => false,
    }
}

/// Every `SHAPE_DEFINITION_REPRESENTATION` that can only be a generator
/// record's assignment and whose definition is gone (metadata cleanup that
/// removed a record's assignment), so that a reader may skip it without
/// losing product geometry. Its representation must be a simple
/// `SHAPE_REPRESENTATION` whose one item is a B-spline surface and nothing
/// else ([`is_record_surface`]), and no entity but the link may reference
/// that representation: no representation relationship of any kind, map,
/// other definition link or context-dependent shape representation could
/// then carry geometry through it. References are read outside string
/// literals, so a label that spells `#n` refers to nothing. Fail closed:
/// any other dangling link refuses as before.
///
/// Linear in the file: one pass finds the candidates (each representation
/// checked once however many links name it), and only when there are any,
/// one more pass builds the reverse references to the candidates'
/// representations.
pub(super) fn record_geometry_links(entities: &Entities<'_>) -> HashSet<u64> {
    let mut candidates = Vec::new();
    // Whether each representation a dangling link names is a lone record
    // surface, decided once per representation.
    let mut surface_only: HashMap<u64, bool> = HashMap::new();
    for (&link, entity) in entities {
        tick(1);
        if entity.kind != EntityKind::ShapeDefinitionRepresentation {
            continue;
        }
        let slots = split_attr_slots(&entity.attrs);
        let (Some(definition), Some(representation)) = (
            slots.first().and_then(AttrSlot::as_ref_id),
            slots.get(1).and_then(AttrSlot::as_ref_id),
        ) else {
            continue;
        };
        if entities.contains_key(&definition) {
            continue;
        }
        let lone_surface = *surface_only.entry(representation).or_insert_with(|| {
            entities
                .get(&representation)
                .filter(|geometry| geometry.kind == EntityKind::ShapeRepresentation)
                .and_then(|geometry| only_item(geometry, 1))
                .and_then(|item| entities.get(&item))
                .is_some_and(is_record_surface)
        });
        if lone_surface {
            candidates.push((link, representation));
        }
    }
    if candidates.is_empty() {
        return HashSet::new();
    }

    let wanted: HashSet<u64> = candidates
        .iter()
        .map(|&(_, representation)| representation)
        .collect();
    let mut referrers: HashMap<u64, Reach> = HashMap::new();
    for (&id, entity) in entities {
        let references = parse_refs_outside_strings(&entity.attrs);
        tick(1 + references.len());
        for target in references {
            if wanted.contains(&target) {
                reach(&mut referrers, target, Reach::One(id));
            }
        }
    }
    candidates
        .into_iter()
        .filter(|&(link, representation)| referrers.get(&representation) == Some(&Reach::One(link)))
        .map(|(link, _)| link)
        .collect()
}

/// The text of `entity`'s attribute `slot` when that attribute is exactly
/// one string literal, with nothing before or after it (`'a' 0` is not).
fn exact_text(entity: &StepEntity<'_>, slot: usize) -> Option<String> {
    let raw = AttrSlotSpans::new(&entity.attrs).nth(slot)?.trim();
    let inner = step_string_inner(raw);
    (raw.len() >= 2 && raw.starts_with('\'') && raw.len() == inner.len() + 2)
        .then(|| attr_text_value(inner))
}

/// Every surface entity the file assigns exactly one generator declaration
/// whose payload is a well-formed record, with that record. A surface that
/// any second declaration reaches, through any assignment, link and
/// representation item (simple or complex), valid or not, is left out
/// whatever either payload holds: declarations are counted before any chain
/// or payload is checked, so no malformed or broken copy can make another
/// one look unique.
///
/// Linear in the file: one pass collects declarations, assignments and
/// links; who reaches what is then carried forward along them (aspect,
/// assignment, representation, item), each step merging capped
/// [`Reach`] values, and each reached representation's items are read
/// once however many paths lead to it.
pub(super) fn surface_generator_records(entities: &Entities<'_>) -> HashMap<u64, SurfaceGenerator> {
    // Each declaration: the record property and its aspect.
    let mut declarations = Vec::new();
    // Every assignment property and its aspect, unfiltered, for counting;
    // and each aspect's one assignment, for the strict chain.
    let mut all_assignments = Vec::new();
    let mut assignments = Unique::new();
    // Every definition link, unfiltered, for counting; each definition's one
    // representation, `None` when a definition is linked more than once or
    // by a link whose representation does not parse; and how many links
    // name each representation.
    let mut all_links = Vec::new();
    let mut shapes = Unique::new();
    let mut uses: HashMap<u64, usize> = HashMap::new();
    for (&id, entity) in entities {
        tick(1);
        match entity.kind {
            EntityKind::PropertyDefinition => {
                let slots = split_attr_slots(&entity.attrs);
                let Some(aspect) = slots.get(2).and_then(AttrSlot::as_ref_id) else {
                    continue;
                };
                if slots
                    .first()
                    .is_some_and(|name| name.text_equals(PROPERTY_NAME))
                {
                    declarations.push((id, aspect));
                } else if slots
                    .get(1)
                    .is_some_and(|text| text.text_equals(ASSIGNMENT))
                {
                    note(&mut assignments, aspect, id);
                    all_assignments.push((id, aspect));
                }
            }
            EntityKind::ShapeDefinitionRepresentation => {
                let slots = split_attr_slots(&entity.attrs);
                let shape = slots.get(1).and_then(AttrSlot::as_ref_id);
                if let Some(shape) = shape {
                    *uses.entry(shape).or_default() += 1;
                }
                if let Some(definition) = slots.first().and_then(AttrSlot::as_ref_id) {
                    match shape {
                        Some(shape) => {
                            note(&mut shapes, definition, shape);
                            all_links.push((definition, shape));
                        }
                        None => {
                            shapes.insert(definition, None);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    if declarations.is_empty() {
        return HashMap::new();
    }

    // Who reaches each aspect, assignment, representation and surface, by
    // any path, whatever the types along it.
    let mut aspects = HashMap::new();
    for &(property, aspect) in &declarations {
        tick(1);
        reach(&mut aspects, aspect, Reach::One(property));
    }
    let mut definitions = HashMap::new();
    for &(assignment, aspect) in &all_assignments {
        tick(1);
        if let Some(&by) = aspects.get(&aspect) {
            reach(&mut definitions, assignment, by);
        }
    }
    let mut representations = HashMap::new();
    for &(definition, representation) in &all_links {
        tick(1);
        if let Some(&by) = definitions.get(&definition) {
            reach(&mut representations, representation, by);
        }
    }
    let mut surfaces = HashMap::new();
    for (representation, &by) in &representations {
        tick(1);
        let Some(entity) = entities.get(representation) else {
            continue;
        };
        let items = listed_items(entity);
        tick(items.len());
        for item in items {
            reach(&mut surfaces, item, by);
        }
    }

    let kind = |id: u64, kind: EntityKind| entities.get(&id).filter(|entity| entity.kind == kind);
    declarations
        .into_iter()
        .filter_map(|(property, aspect)| {
            tick(1);
            // A shared aspect is ambiguous whatever it leads to; leaving
            // early also keeps each strict chain below walked by at most
            // one declaration.
            if aspects.get(&aspect) != Some(&Reach::One(property)) {
                return None;
            }
            kind(aspect, EntityKind::ShapeAspect)?;
            let surface = assignments
                .get(&aspect)
                .copied()
                .flatten()
                .and_then(|assignment| shapes.get(&assignment).copied().flatten())
                .filter(|geometry| uses.get(geometry) == Some(&1))
                .and_then(|geometry| kind(geometry, EntityKind::ShapeRepresentation))
                .and_then(|geometry| only_item(geometry, 1))?;
            if surfaces.get(&surface) != Some(&Reach::One(property)) {
                return None;
            }
            let payload = exact_text(entities.get(&property)?, 1)?;
            Some((surface, decode(&payload)?))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::print_stderr
    )]

    use std::fmt::Write as _;

    use super::super::parse_step_entities;
    use super::*;
    use crate::ImportLimits;

    fn entities(data: &str) -> Entities<'_> {
        parse_step_entities(data, ImportLimits::default()).unwrap()
    }

    fn file(data: &str) -> String {
        format!("ISO-10303-21;HEADER;ENDSEC;DATA;\n{data}ENDSEC;END-ISO-10303-21;")
    }

    /// The work `run` counts, and its result.
    fn counted<T>(run: impl FnOnce() -> T) -> (T, usize) {
        WORK.with(|work| work.set(0));
        let result = run();
        (result, WORK.with(std::cell::Cell::get))
    }

    const SURFACE: &str = "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4)),\
         .UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)";

    /// `count` record links whose definitions are all gone, each with its
    /// own representation and surface.
    fn orphan_links(count: u64) -> String {
        let mut data = String::from(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,1.,0.));\
             #3=CARTESIAN_POINT('',(1.,0.,0.));#4=CARTESIAN_POINT('',(1.,1.,0.));\
             #5=GEOMETRIC_REPRESENTATION_CONTEXT(3);\n",
        );
        for at in 0..count {
            let id = 10 + 3 * at;
            writeln!(
                data,
                "#{id}=SHAPE_DEFINITION_REPRESENTATION(#999999999,#{});\
                 #{}=SHAPE_REPRESENTATION('',(#{}),#5);#{}={SURFACE};",
                id + 1,
                id + 1,
                id + 2,
                id + 2,
            )
            .unwrap();
        }
        file(&data)
    }

    /// Answering every dangling link costs work linear in the file: the
    /// representations are not searched for once per link. 20 000 orphan
    /// links used to mean 20 000 scans of 60 000 entities.
    #[test]
    fn orphan_links_are_found_in_linear_time() {
        let mut per_entity = Vec::new();
        for count in [2_000, 20_000] {
            let text = orphan_links(count);
            let entities = entities(&text);
            let started = std::time::Instant::now();
            let (links, work) = counted(|| record_geometry_links(&entities));
            let elapsed = started.elapsed();
            assert_eq!(links.len(), usize::try_from(count).unwrap());
            #[allow(clippy::cast_precision_loss)]
            let ratio = work as f64 / entities.len() as f64;
            eprintln!(
                "{count} orphan links, {} entities: work {work} ({ratio:.2} per entity), {elapsed:?}",
                entities.len()
            );
            per_entity.push(ratio);
        }
        // Linear: the same work per entity at ten times the size, and a
        // small constant of it.
        assert!(per_entity[1] <= per_entity[0] * 1.05, "{per_entity:?}");
        assert!(per_entity[1] < 8.0, "{per_entity:?}");
    }

    const PART: &str =
        include_str!("../../../tests/data/step_structure/part_solid_and_face_colours.step");

    /// A Remus assembly of one box placed twice, and its geometric context.
    fn written_assembly() -> (String, u64) {
        let mut topo = remus_topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1., 2., 3.).unwrap();
        let mut assembly = remus_operations::assembly::Assembly::new("pair");
        assembly.add_root_component("left", solid, remus_math::mat::Mat4::identity());
        assembly.add_root_component(
            "right",
            solid,
            remus_math::mat::Mat4::translation(5., 0., 0.),
        );
        let text = crate::step::write_step_assembly(&topo, &assembly).unwrap();
        let context = text
            .lines()
            .find(|line| line.contains("GEOMETRIC_REPRESENTATION_CONTEXT"))
            .and_then(|line| line.trim_start_matches('#').split(' ').next())
            .unwrap()
            .parse()
            .unwrap();
        (text, context)
    }

    /// `base` with `count` orphan record links added, their geometry in
    /// the file's context `#context`.
    fn with_orphan_links(base: &str, context: u64, count: u64) -> String {
        let first = 10_000_000;
        let mut lines = format!(
            "#{}=CARTESIAN_POINT('',(0.,0.,50.));#{}=CARTESIAN_POINT('',(0.,1.,50.));\n\
             #{}=CARTESIAN_POINT('',(1.,0.,50.));#{}=CARTESIAN_POINT('',(1.,1.,50.));\n",
            first + 1,
            first + 2,
            first + 3,
            first + 4,
        );
        for at in 0..count {
            let id = first + 10 + 3 * at;
            writeln!(
                lines,
                "#{id}=SHAPE_DEFINITION_REPRESENTATION(#{first},#{});\n\
                 #{}=SHAPE_REPRESENTATION('',(#{}),#{context});\n\
                 #{}=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{},#{}),(#{},#{})),\
                 .UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);",
                id + 1,
                id + 1,
                id + 2,
                id + 2,
                first + 1,
                first + 2,
                first + 3,
                first + 4,
            )
            .unwrap();
        }
        let at = base.rfind("ENDSEC;").unwrap();
        format!("{}{lines}{}", &base[..at], &base[at..])
    }

    /// Both product readers find the orphan record links once per file, not
    /// once per dangling link: the record work per entity stays the same
    /// at ten times the links.
    #[test]
    fn the_readers_find_orphan_links_once_per_file() {
        type Read = fn(&str) -> bool;
        let (assembly, context) = written_assembly();
        let readers: [(&str, &str, u64, Read); 2] = [
            ("structure", PART, 357, |text| {
                let mut topo = remus_topology::Topology::new();
                crate::step::read_step_structure(text, &mut topo)
                    .map(|read| read.solids.len() == 2)
                    .unwrap()
            }),
            ("assembly", &assembly, context, |text| {
                let mut topo = remus_topology::Topology::new();
                crate::step::read_step_assembly(text, &mut topo)
                    .map(|read| read.solids.len() == 1 && read.assembly.component_count() == 2)
                    .unwrap()
            }),
        ];
        for (label, base, context, read) in readers {
            let mut per_entity = Vec::new();
            for count in [2_000, 20_000] {
                let text = with_orphan_links(base, context, count);
                let size = entities(&text).len();
                let started = std::time::Instant::now();
                let (read, work) = counted(|| read(&text));
                let elapsed = started.elapsed();
                assert!(
                    read,
                    "{label}: {count} orphan links keep the product geometry"
                );
                #[allow(clippy::cast_precision_loss)]
                let ratio = work as f64 / size as f64;
                eprintln!(
                    "{label} reader, {count} orphan links, {size} entities: \
                     record work {work} ({ratio:.2} per entity), read in {elapsed:?}"
                );
                per_entity.push(ratio);
            }
            assert!(
                per_entity[1] <= per_entity[0] * 1.05,
                "{label}: {per_entity:?}"
            );
            assert!(per_entity[1] < 8.0, "{label}: {per_entity:?}");
        }
    }

    /// `count` declarations on one aspect, `count` assignments of it all
    /// linked to one representation listing `count` surfaces.
    fn shared_paths(count: u64) -> String {
        let mut data = String::from(
            "#1=SHAPE_ASPECT('remus surface generator','',#2,.F.);\
             #2=PRODUCT_DEFINITION_SHAPE('','',$);\
             #3=GEOMETRIC_REPRESENTATION_CONTEXT(3);\n",
        );
        let items: Vec<String> = (0..count).map(|at| format!("#{}", 100_000 + at)).collect();
        writeln!(
            data,
            "#4=SHAPE_REPRESENTATION('',({}),#3);",
            items.join(",")
        )
        .unwrap();
        for at in 0..count {
            let id = 10 + 3 * at;
            writeln!(
                data,
                "#{id}=PROPERTY_DEFINITION('{PROPERTY_NAME}','v1 3ff0000000000000',#1);\
                 #{}=PROPERTY_DEFINITION('','{ASSIGNMENT}',#1);\
                 #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#4);",
                id + 1,
                id + 2,
                id + 1,
            )
            .unwrap();
        }
        for at in 0..count {
            writeln!(data, "#{}={SURFACE};", 100_000 + at).unwrap();
        }
        file(&data)
    }

    /// Counting declarations over shared paths costs work linear in the
    /// file: one representation listing 1 000 items, reached through 1 000
    /// assignment links by 1 000 declarations, is read once, not once per
    /// declaration and link.
    #[test]
    fn shared_declaration_paths_are_counted_in_linear_time() {
        let mut per_entity = Vec::new();
        for count in [100, 1_000] {
            let text = shared_paths(count);
            let entities = entities(&text);
            let started = std::time::Instant::now();
            let (records, work) = counted(|| surface_generator_records(&entities));
            let elapsed = started.elapsed();
            assert!(records.is_empty(), "every surface is reached ambiguously");
            #[allow(clippy::cast_precision_loss)]
            let ratio = work as f64 / entities.len() as f64;
            eprintln!(
                "{count} declarations x {count} links x {count} items, {} entities: \
                 work {work} ({ratio:.2} per entity), {elapsed:?}",
                entities.len()
            );
            per_entity.push(ratio);
        }
        assert!(per_entity[1] <= per_entity[0] * 1.05, "{per_entity:?}");
        assert!(per_entity[1] < 8.0, "{per_entity:?}");
    }

    #[test]
    fn only_surface_partials_make_a_record_surface() {
        let writer = "BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.) \
             B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) \
             GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(1.,1.))) \
             REPRESENTATION_ITEM('') SURFACE() )";
        assert!(is_surface_only_complex(writer));
        assert!(is_surface_only_complex(
            "B_SPLINE_SURFACE (1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.)\r\n\
             REPRESENTATION_ITEM('a ) MANIFOLD_SOLID_BREP(') )"
        ));
        for refused in [
            // A solid beside the surface.
            "B_SPLINE_SURFACE(1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.) \
             MANIFOLD_SOLID_BREP(#9) REPRESENTATION_ITEM('') )",
            // No B_SPLINE_SURFACE partial.
            "BOUNDED_SURFACE() SURFACE() REPRESENTATION_ITEM('') )",
            // A user keyword spelling an allowed name.
            "!B_SPLINE_SURFACE(1) )",
            "! B_SPLINE_SURFACE(1) )",
            // A partial repeated.
            "B_SPLINE_SURFACE(1) B_SPLINE_SURFACE(1) )",
            // Two names before one group.
            "SURFACE B_SPLINE_SURFACE(1) )",
            // Something at top level that is no partial.
            "B_SPLINE_SURFACE(1) #9 )",
            "B_SPLINE_SURFACE(1) 'x' )",
            "B_SPLINE_SURFACE(1) <urn:x> )",
            // Unclosed, or text after the close.
            "B_SPLINE_SURFACE(1)",
            "B_SPLINE_SURFACE(1) ) MANIFOLD_SOLID_BREP(#9)",
        ] {
            assert!(!is_surface_only_complex(refused), "{refused}");
        }
    }
}
