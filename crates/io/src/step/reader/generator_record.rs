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
//! attributes are lexed once per pass (by [`Lexer`], with the statement
//! parser's rules), each representation's item list once, and each item
//! classified once. No answer walks the file per link or per path, so a
//! hostile file with many links, declarations or shared paths costs time
//! linear in its size.

use std::collections::{HashMap, HashSet};

use remus_math::nurbs::generator::SurfaceGenerator;

use super::{
    EntityKind, StepEntity, attr_text_value, is_step_identifier_byte, is_step_ignored_byte,
    step_text_equals, uri_token_end,
};
use crate::step::generator_record::{ASSIGNMENT, PROPERTY_NAME, decode};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

#[cfg(test)]
thread_local! {
    static WORK: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Counts units of work in tests (an entity visited, and every byte of
/// attribute text a classification or reference scan reads), so they can
/// check that the work grows linearly with the file.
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

/// Text the statement parser read but this module cannot read the same
/// way: an unterminated string literal, a reference number that overflows,
/// or anything unusual where only references and partials may stand.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Unreadable;

/// One token of attribute text, as the statement parser reads it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Token<'a> {
    Open,
    Close,
    Comma,
    /// An entity reference `#n`; ignored control characters may sit
    /// between its digits (`#1⏎2` is `#12`).
    Reference(u64),
    /// A string literal with its quotes; `''` inside is an escaped quote.
    Text(&'a str),
    /// A Part 21 edition 3 URI token (`<...>`, [`uri_token_end`]): opaque,
    /// so a quote, parenthesis or `#n` inside it is part of the URI.
    Uri,
    /// Any other run: a keyword or partial name, a number, an enumeration,
    /// `$`, `*`.
    Other(&'a str),
}

/// The tokens of attribute text, read with the statement parser's lexical
/// rules: spaces and the control characters Part 21 tells readers to
/// ignore separate tokens, string literals and URI tokens are opaque. Every
/// byte it reads is counted by [`tick`].
struct Lexer<'a> {
    text: &'a str,
    at: usize,
    /// Where the last token returned starts.
    start: usize,
}

impl<'a> Lexer<'a> {
    const fn new(text: &'a str) -> Self {
        Self {
            text,
            at: 0,
            start: 0,
        }
    }

    fn token(&mut self) -> Option<Result<Token<'a>, Unreadable>> {
        let bytes = self.text.as_bytes();
        while bytes
            .get(self.at)
            .is_some_and(|&byte| byte == b' ' || is_step_ignored_byte(byte))
        {
            self.at += 1;
        }
        self.start = self.at;
        let &byte = bytes.get(self.at)?;
        if let Some(after) = uri_token_end(bytes, self.at) {
            self.at = after;
            return Some(Ok(Token::Uri));
        }
        self.at += 1;
        Some(Ok(match byte {
            b'(' => Token::Open,
            b')' => Token::Close,
            b',' => Token::Comma,
            b'\'' => loop {
                match bytes.get(self.at) {
                    None => return Some(Err(Unreadable)),
                    Some(b'\'') if bytes.get(self.at + 1) == Some(&b'\'') => self.at += 2,
                    Some(b'\'') => {
                        self.at += 1;
                        break Token::Text(&self.text[self.start..self.at]);
                    }
                    Some(_) => self.at += 1,
                }
            },
            b'#' => {
                let mut number: Option<u64> = None;
                while let Some(&next) = bytes.get(self.at) {
                    if next.is_ascii_digit() {
                        let Some(value) = number
                            .unwrap_or(0)
                            .checked_mul(10)
                            .and_then(|value| value.checked_add(u64::from(next - b'0')))
                        else {
                            return Some(Err(Unreadable));
                        };
                        number = Some(value);
                    } else if !is_step_ignored_byte(next) {
                        break;
                    }
                    self.at += 1;
                }
                number.map_or(Token::Other("#"), Token::Reference)
            }
            _ => {
                while bytes.get(self.at).is_some_and(|&next| {
                    !matches!(next, b'(' | b')' | b',' | b'\'' | b'#' | b' ' | b'<')
                        && !is_step_ignored_byte(next)
                }) {
                    self.at += 1;
                }
                Token::Other(&self.text[self.start..self.at])
            }
        }))
    }
}

impl<'a> Iterator for Lexer<'a> {
    type Item = Result<Token<'a>, Unreadable>;

    fn next(&mut self) -> Option<Self::Item> {
        let before = self.at;
        let token = self.token();
        tick(self.at - before);
        token
    }
}

/// Every entity reference in `text`, in order, to `visit`.
fn references(text: &str, mut visit: impl FnMut(u64)) -> Result<(), Unreadable> {
    for token in Lexer::new(text) {
        if let Token::Reference(id) = token? {
            visit(id);
        }
    }
    Ok(())
}

/// The first `N` top-level attributes of `attrs` (an entity's attribute
/// text, closed by its own `)`, or a partial's parameters without one), as
/// spans; `None` for one it does not have. Only those attributes are read.
fn slots<const N: usize>(attrs: &str) -> Result<[Option<&str>; N], Unreadable> {
    let mut spans = [None; N];
    let mut lexer = Lexer::new(attrs);
    let mut begin = 0;
    let mut depth = 0usize;
    let mut slot = 0;
    while slot < N {
        match lexer.next().transpose()? {
            Some(Token::Open) => depth += 1,
            Some(Token::Close) if depth > 0 => depth -= 1,
            Some(Token::Comma) if depth == 0 => {
                spans[slot] = Some(&attrs[begin..lexer.start]);
                slot += 1;
                begin = lexer.at;
            }
            Some(Token::Close) => {
                spans[slot] = Some(&attrs[begin..lexer.start]);
                break;
            }
            None => {
                spans[slot] = Some(&attrs[begin..]);
                break;
            }
            Some(_) => {}
        }
    }
    Ok(spans)
}

/// The reference `slot` holds when it is exactly one reference.
fn slot_reference(slot: Option<&str>) -> Result<Option<u64>, Unreadable> {
    let Some(slot) = slot else {
        return Ok(None);
    };
    let mut lexer = Lexer::new(slot);
    Ok(
        match (lexer.next().transpose()?, lexer.next().transpose()?) {
            (Some(Token::Reference(id)), None) => Some(id),
            _ => None,
        },
    )
}

/// The string literal `slot` holds when it is exactly one, without its
/// quotes (`''` kept).
fn slot_text(slot: Option<&str>) -> Result<Option<&str>, Unreadable> {
    let Some(slot) = slot else {
        return Ok(None);
    };
    let mut lexer = Lexer::new(slot);
    Ok(
        match (lexer.next().transpose()?, lexer.next().transpose()?) {
            (Some(Token::Text(text)), None) => Some(&text[1..text.len() - 1]),
            _ => None,
        },
    )
}

/// Every member of the list `slot`, to `visit`. The slot must be a
/// parenthesised list of references and nothing else: a URI, string,
/// nested list or any other token in it is [`Unreadable`], so nothing in
/// an item list can hide a reference from the count.
fn item_list(slot: Option<&str>, mut visit: impl FnMut(u64)) -> Result<(), Unreadable> {
    let mut lexer = Lexer::new(slot.ok_or(Unreadable)?);
    if lexer.next().transpose()? != Some(Token::Open) {
        return Err(Unreadable);
    }
    let mut first = true;
    loop {
        match lexer.next().transpose()? {
            Some(Token::Close) if first => break,
            Some(Token::Reference(id)) => visit(id),
            _ => return Err(Unreadable),
        }
        first = false;
        match lexer.next().transpose()? {
            Some(Token::Comma) => {}
            Some(Token::Close) => break,
            _ => return Err(Unreadable),
        }
    }
    match lexer.next().transpose()? {
        None => Ok(()),
        Some(_) => Err(Unreadable),
    }
}

/// The only member of the list attribute `slot` of the simple instance
/// `entity`, if the list reads ([`item_list`]) and has exactly one.
fn only_item(entity: &StepEntity<'_>, slot: usize) -> Option<u64> {
    if entity.is_complex() || slot >= 2 {
        return None;
    }
    let spans = slots::<2>(&entity.attrs).ok()?;
    let mut items = (None, 0usize);
    item_list(spans[slot], |item| {
        items = (Some(item), items.1 + 1);
    })
    .ok()?;
    match items {
        (Some(item), 1) => Some(item),
        _ => None,
    }
}

/// The most partial entities a complex instance this module reads may
/// have: the writer's B-spline surface has seven, a complex representation
/// two or three. Past it a walk stops, so no instance of millions of
/// partials is ever walked.
const MAX_PARTIALS: usize = 8;

/// How a walk over a complex instance's partials ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Walk {
    /// Every partial was visited and accepted.
    Read,
    /// The visitor stopped it.
    Stopped,
    /// The instance is not a run of at most [`MAX_PARTIALS`] partials
    /// (`NAME(...)`, with nothing else at its top level) closed by its own
    /// `)` with nothing after it.
    Unreadable,
}

/// Each partial of the complex instance `text` (its attribute text, closed
/// by the instance's own `)`), in order, as its name and its parameters
/// (without their parentheses), to `visit`, which returns whether to go on.
/// Nothing is collected and the walk stops at the first partial `visit`
/// refuses, so the work is bounded by what is visited. A user keyword keeps
/// its `!` (`!NAME`), so it never matches a standard name.
fn walk_partials<'a>(text: &'a str, mut visit: impl FnMut(&'a str, &'a str) -> bool) -> Walk {
    let mut lexer = Lexer::new(text);
    let mut count = 0;
    loop {
        match lexer.next() {
            Some(Ok(Token::Close)) => {
                return if lexer.next().is_none() {
                    Walk::Read
                } else {
                    Walk::Unreadable
                };
            }
            Some(Ok(Token::Other(name)))
                if name.bytes().all(is_step_identifier_byte)
                    && lexer.next() == Some(Ok(Token::Open)) =>
            {
                count += 1;
                if count > MAX_PARTIALS {
                    return Walk::Unreadable;
                }
                let begin = lexer.at;
                let mut depth = 1usize;
                while depth > 0 {
                    match lexer.next() {
                        Some(Ok(Token::Open)) => depth += 1,
                        Some(Ok(Token::Close)) => depth -= 1,
                        Some(Ok(_)) => {}
                        Some(Err(Unreadable)) | None => return Walk::Unreadable,
                    }
                }
                if !visit(name, &text[begin..lexer.start]) {
                    return Walk::Stopped;
                }
            }
            _ => return Walk::Unreadable,
        }
    }
}

/// Every reference a representation lists as an item, to `visit`, read for
/// counting: its `items` attribute (slot 1), or for a complex instance
/// that of its one `REPRESENTATION` partial. A complex instance with a
/// second `REPRESENTATION` partial, or with none, counts every reference
/// it makes, so no partial can hide another. Whatever its type: a
/// representation of any kind may carry a surface. [`Unreadable`] when the
/// item list, or the instance, does not read as the statement parser read
/// it.
fn listed_items(entity: &StepEntity<'_>, visit: impl FnMut(u64)) -> Result<(), Unreadable> {
    if !entity.is_complex() {
        return item_list(slots::<2>(&entity.attrs)?[1], visit);
    }
    let mut representation = None;
    let mut second = false;
    let walk = walk_partials(&entity.attrs, |name, parameters| {
        if !name.eq_ignore_ascii_case("REPRESENTATION") {
            return true;
        }
        second = representation.is_some();
        representation = Some(parameters);
        !second
    });
    match (walk, representation) {
        (Walk::Read, Some(parameters)) => item_list(slots::<2>(parameters)?[1], visit),
        (Walk::Read, None) | (Walk::Stopped, _) => references(&entity.attrs, visit),
        (Walk::Unreadable, _) => Err(Unreadable),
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

/// Whether the complex instance `text` is a B-spline surface and nothing
/// else: it has a `B_SPLINE_SURFACE` partial, every partial is one of
/// [`SURFACE_PARTIALS`], and none repeats. The walk stops at the first
/// partial that fails this (a `MANIFOLD_SOLID_BREP` beside the surface, a
/// user keyword), so an instance of many partials costs no more than its
/// first bad one.
fn is_surface_only_complex(text: &str) -> bool {
    let mut seen = [false; SURFACE_PARTIALS.len()];
    let walk = walk_partials(text, |name, _| {
        SURFACE_PARTIALS
            .iter()
            .position(|partial| partial.eq_ignore_ascii_case(name))
            .is_some_and(|at| !std::mem::replace(&mut seen[at], true))
    });
    walk == Walk::Read && seen[0]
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
/// then carry geometry through it. References are read with the statement
/// parser's lexical rules ([`Lexer`]), so a label or URI that
/// spells `#n` refers to nothing; an entity whose text cannot be read that
/// way could refer to anything, so then no link is skipped. Fail closed:
/// any other dangling link refuses as before.
///
/// Linear in the file: one pass finds the candidates (each representation
/// and each item classified once however many links or representations
/// name it), and only when there are any, one more pass builds the reverse
/// references to the candidates' representations.
pub(super) fn record_geometry_links(entities: &Entities<'_>) -> HashSet<u64> {
    let mut candidates = Vec::new();
    // Whether each representation a dangling link names is a lone record
    // surface, decided once per representation, and whether each of their
    // items is a record surface, decided once per item: many
    // representations may share one large item.
    let mut surface_only: HashMap<u64, bool> = HashMap::new();
    let mut record_surfaces: HashMap<u64, bool> = HashMap::new();
    for (&link, entity) in entities {
        tick(1);
        if entity.kind != EntityKind::ShapeDefinitionRepresentation {
            continue;
        }
        let Ok((Some(definition), Some(representation))) = link_attributes(entity) else {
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
                .is_some_and(|item| {
                    *record_surfaces
                        .entry(item)
                        .or_insert_with(|| entities.get(&item).is_some_and(is_record_surface))
                })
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
        tick(1);
        let read = references(&entity.attrs, |target| {
            if wanted.contains(&target) {
                reach(&mut referrers, target, Reach::One(id));
            }
        });
        if read.is_err() {
            // Text this module cannot read as the parser did could hide a
            // reference to any candidate.
            return HashSet::new();
        }
    }
    candidates
        .into_iter()
        .filter(|&(link, representation)| referrers.get(&representation) == Some(&Reach::One(link)))
        .map(|(link, _)| link)
        .collect()
}

/// A `SHAPE_DEFINITION_REPRESENTATION`'s definition and representation,
/// each when its attribute is exactly one reference.
fn link_attributes(entity: &StepEntity<'_>) -> Result<(Option<u64>, Option<u64>), Unreadable> {
    let [definition, representation] = slots::<2>(&entity.attrs)?;
    Ok((slot_reference(definition)?, slot_reference(representation)?))
}

/// A `PROPERTY_DEFINITION`'s name and description, each when its
/// attribute is exactly one string literal (quotes removed, `''` kept),
/// and its definition when that is exactly one reference.
type PropertyAttributes<'a> = (Option<&'a str>, Option<&'a str>, Option<u64>);

/// The [`PropertyAttributes`] of a `PROPERTY_DEFINITION`.
fn property_attributes<'a>(
    entity: &'a StepEntity<'_>,
) -> Result<PropertyAttributes<'a>, Unreadable> {
    let [name, description, definition] = slots::<3>(&entity.attrs)?;
    Ok((
        slot_text(name)?,
        slot_text(description)?,
        slot_reference(definition)?,
    ))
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
    // Whether a property or link could not be read as the parser read it:
    // it might be a declaration's path, so then no record is trusted.
    let mut unreadable = false;
    for (&id, entity) in entities {
        tick(1);
        match entity.kind {
            EntityKind::PropertyDefinition => {
                let Ok((name, description, aspect)) = property_attributes(entity) else {
                    unreadable = true;
                    continue;
                };
                let Some(aspect) = aspect else {
                    continue;
                };
                if name.is_some_and(|name| step_text_equals(name, PROPERTY_NAME)) {
                    declarations.push((id, aspect));
                } else if description.is_some_and(|text| step_text_equals(text, ASSIGNMENT)) {
                    note(&mut assignments, aspect, id);
                    all_assignments.push((id, aspect));
                }
            }
            EntityKind::ShapeDefinitionRepresentation => {
                let Ok((definition, shape)) = link_attributes(entity) else {
                    unreadable = true;
                    continue;
                };
                if let Some(shape) = shape {
                    *uses.entry(shape).or_default() += 1;
                }
                if let Some(definition) = definition {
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
    if declarations.is_empty() || unreadable {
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
        if listed_items(entity, |item| reach(&mut surfaces, item, by)).is_err() {
            // Records are optional: a representation on a declaration's
            // path that cannot be read as the parser read it (a URI or
            // other token among its items, a number that overflows, more
            // partials than any representation has) could hide a second
            // declaration, so no record in the file is trusted.
            return HashMap::new();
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
            let (_, payload, _) = property_attributes(entities.get(&property)?).ok()?;
            Some((surface, decode(&attr_text_value(payload?))?))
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

    /// The size of a file's data: every entity's attribute text, plus one
    /// for the entity itself.
    fn size(entities: &Entities<'_>) -> usize {
        entities.values().map(|entity| 1 + entity.attrs.len()).sum()
    }

    /// Linear: the work per byte of data at ten times the size is the same
    /// as at the small size (to 10 %, which allows for longer entity
    /// numbers), and a small constant.
    fn assert_linear(label: &str, per_byte: &[f64]) {
        assert!(per_byte[1] <= per_byte[0] * 1.1, "{label}: {per_byte:?}");
        assert!(per_byte[1] < 4.0, "{label}: {per_byte:?}");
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

    /// `count` record links whose definitions are all gone, each with its
    /// own representation, all listing one complex surface whose attribute
    /// text is about `count` bytes long.
    fn links_sharing_a_large_surface(count: u64) -> String {
        let mut data = format!(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(0.,1.,0.));\
             #3=CARTESIAN_POINT('',(1.,0.,0.));#4=CARTESIAN_POINT('',(1.,1.,0.));\
             #5=GEOMETRIC_REPRESENTATION_CONTEXT(3);\n\
             #6=( BOUNDED_SURFACE() \
             B_SPLINE_SURFACE(1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.) \
             B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) \
             GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(1.,1.))) \
             REPRESENTATION_ITEM('{}') SURFACE() );\n",
            "x".repeat(usize::try_from(count).unwrap())
        );
        for at in 0..count {
            let id = 10 + 2 * at;
            writeln!(
                data,
                "#{id}=SHAPE_DEFINITION_REPRESENTATION(#999999999,#{});\
                 #{}=SHAPE_REPRESENTATION('',(#6),#5);",
                id + 1,
                id + 1,
            )
            .unwrap();
        }
        file(&data)
    }

    /// Answering every dangling link costs work linear in the file: the
    /// representations are not searched for once per link (20 000 orphan
    /// links used to mean 20 000 scans of 60 000 entities), and an item
    /// that many representations list is classified once, not once per
    /// representation (20 000 links to one 20 000-byte surface used to mean
    /// 20 000 scans of it).
    #[test]
    fn orphan_links_are_found_in_linear_time() {
        type Make = fn(u64) -> String;
        let shapes: [(&str, Make); 2] = [
            ("distinct surfaces", orphan_links),
            ("one large surface", links_sharing_a_large_surface),
        ];
        for (label, make) in shapes {
            let mut per_byte = Vec::new();
            for count in [2_000, 20_000] {
                let text = make(count);
                let entities = entities(&text);
                let bytes = size(&entities);
                let started = std::time::Instant::now();
                let (links, work) = counted(|| record_geometry_links(&entities));
                let elapsed = started.elapsed();
                assert_eq!(links.len(), usize::try_from(count).unwrap(), "{label}");
                #[allow(clippy::cast_precision_loss)]
                let ratio = work as f64 / bytes as f64;
                eprintln!(
                    "{label}: {count} orphan links, {} entities, {bytes} bytes: \
                     work {work} ({ratio:.3} per byte), {elapsed:?}",
                    entities.len()
                );
                per_byte.push(ratio);
            }
            assert_linear(label, &per_byte);
        }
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
    /// once per dangling link: the record work per byte stays the same at
    /// ten times the links.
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
            let mut per_byte = Vec::new();
            for count in [2_000, 20_000] {
                let text = with_orphan_links(base, context, count);
                let bytes = size(&entities(&text));
                let started = std::time::Instant::now();
                let (read, work) = counted(|| read(&text));
                let elapsed = started.elapsed();
                assert!(
                    read,
                    "{label}: {count} orphan links keep the product geometry"
                );
                #[allow(clippy::cast_precision_loss)]
                let ratio = work as f64 / bytes as f64;
                eprintln!(
                    "{label} reader, {count} orphan links, {bytes} bytes: \
                     record work {work} ({ratio:.3} per byte), read in {elapsed:?}"
                );
                per_byte.push(ratio);
            }
            assert_linear(label, &per_byte);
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
        let mut per_byte = Vec::new();
        for count in [100, 1_000] {
            let text = shared_paths(count);
            let entities = entities(&text);
            let bytes = size(&entities);
            let started = std::time::Instant::now();
            let (records, work) = counted(|| surface_generator_records(&entities));
            let elapsed = started.elapsed();
            assert!(records.is_empty(), "every surface is reached ambiguously");
            #[allow(clippy::cast_precision_loss)]
            let ratio = work as f64 / bytes as f64;
            eprintln!(
                "{count} declarations x {count} links x {count} items, {} entities, \
                 {bytes} bytes: work {work} ({ratio:.3} per byte), {elapsed:?}",
                entities.len()
            );
            per_byte.push(ratio);
        }
        assert_linear("shared paths", &per_byte);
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

    #[test]
    fn references_are_read_as_the_statement_parser_reads_them() {
        for (attrs, expected) in [
            ("'',(#1,#22),#333)", Some(vec![1, 22, 333])),
            // Strings are opaque, `''` escapes a quote.
            ("'#9',#2)", Some(vec![2])),
            ("'it''s #9',#2)", Some(vec![2])),
            // URI tokens are opaque: a quote inside one opens no string,
            // and a fragment names no entity.
            ("<urn:x'>,#9300)", Some(vec![9300])),
            ("<urn:x#9300>,#2)", Some(vec![2])),
            // A `<` that no `>` closes before a space is no URI.
            ("< #7)", Some(vec![7])),
            // Ignored control characters may sit inside a reference.
            ("#1\r\n2,#3)", Some(vec![12, 3])),
            // An unterminated string, or an overflowing number, cannot be
            // read as the parser read it.
            ("'open,#2)", None),
            ("#99999999999999999999999)", None),
        ] {
            let mut found = Vec::new();
            let read = references(attrs, |id| found.push(id)).ok().map(|()| found);
            assert_eq!(read, expected, "{attrs}");
        }
    }

    /// The items each entity of `data` lists, sorted.
    fn listed(data: &str) -> Vec<Result<Vec<u64>, Unreadable>> {
        let entities = entities(data);
        let mut ids: Vec<u64> = entities.keys().copied().collect();
        ids.sort_unstable();
        ids.into_iter()
            .map(|id| {
                let mut items = Vec::new();
                listed_items(&entities[&id], |item| items.push(item))?;
                items.sort_unstable();
                Ok(items)
            })
            .collect()
    }

    #[test]
    fn a_complex_representation_lists_its_items_from_its_one_partial() {
        let lists = listed(&file(
            "#1=( REPRESENTATION('',(#70),#90) SHAPE_REPRESENTATION() );\n\
             #2=( REPRESENTATION('',(#80),#90) REPRESENTATION('',(#70),#90) \
             SHAPE_REPRESENTATION() );\n\
             #3=( SHAPE_REPRESENTATION() );\n",
        ));
        assert_eq!(lists[0], Ok(vec![70]));
        // Two partials hide nothing: every reference counts.
        assert_eq!(lists[1], Ok(vec![70, 80, 90, 90]));
        assert_eq!(lists[2], Ok(Vec::new()));
    }

    /// An item list on a declaration's path reads only as the statement
    /// parser reads it, or not at all: a URI or any other token among the
    /// items, or a number that overflows anywhere in a representation whose
    /// every reference counts, is `Unreadable`, never a shorter list.
    #[test]
    fn an_item_list_reads_whole_or_not_at_all() {
        let lists = listed(&file(
            "#1=SHAPE_REPRESENTATION('',(#5,#1\n2),#90);\n\
             #2=SHAPE_REPRESENTATION('',(<urn:x)>,#12),#90);\n\
             #3=SHAPE_REPRESENTATION('',(#5,'#12'),#90);\n\
             #4=SHAPE_REPRESENTATION('',(#5,(#12)),#90);\n\
             #5=SHAPE_REPRESENTATION('',#12,#90);\n\
             #6=( REPRESENTATION('',(#99999999999999999999999),#90) \
             REPRESENTATION('',(#1\n2),#90) SHAPE_REPRESENTATION() );\n\
             #7=SHAPE_REPRESENTATION('',(),#90);\n",
        ));
        assert_eq!(lists[0], Ok(vec![5, 12]));
        for (at, list) in lists.iter().enumerate().take(6).skip(1) {
            assert_eq!(*list, Err(Unreadable), "#{}", at + 1);
        }
        assert_eq!(lists[6], Ok(Vec::new()));
    }

    /// `count` partials `A()` before a B-spline surface partial.
    fn many_partials(count: usize, last: &str) -> String {
        format!("{}{last} )", "A() ".repeat(count))
    }

    /// Classifying a complex item stops at its first partial that is not a
    /// B-spline surface's, so an item of millions of partials costs what
    /// one costs, and nothing is collected per partial.
    #[test]
    fn surface_classification_stops_at_the_first_bad_partial() {
        let last = "B_SPLINE_SURFACE(1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.)";
        let mut work = Vec::new();
        for count in [1, 1_000, 1_000_000] {
            let text = many_partials(count, last);
            let (surface, read) = counted(|| is_surface_only_complex(&text));
            assert!(!surface, "{count}");
            eprintln!("{count} partials A(): classified in {read} bytes read");
            work.push(read);
        }
        assert!(work.iter().all(|&read| read == work[0]), "{work:?}");
        assert!(work[0] <= 4, "{work:?}");
    }

    /// Reading a complex representation's items stops past
    /// [`MAX_PARTIALS`] partials: an instance of millions of them is
    /// `Unreadable` after the same bounded work as one of nine.
    #[test]
    fn representation_partials_are_read_to_a_bound() {
        let last = "REPRESENTATION('',(#5),#6)";
        let mut work = Vec::new();
        for count in [MAX_PARTIALS + 1, 1_000, 1_000_000] {
            let data = file(&format!(
                "#1=( {} );\n",
                many_partials(count, last).trim_end_matches(" )")
            ));
            let entities = entities(&data);
            let (read, units) = counted(|| listed_items(&entities[&1], |_| {}));
            assert_eq!(read, Err(Unreadable), "{count}");
            eprintln!(
                "{count} partials A() before REPRESENTATION: unreadable after {units} bytes read"
            );
            work.push(units);
        }
        assert!(work.iter().all(|&units| units == work[0]), "{work:?}");
        assert!(work[0] <= 64, "{work:?}");
        // Within the bound the same instance reads.
        let data = file(&format!(
            "#1=( {} );\n",
            many_partials(MAX_PARTIALS - 1, last).trim_end_matches(" )")
        ));
        let entities = entities(&data);
        let mut items = Vec::new();
        assert_eq!(listed_items(&entities[&1], |item| items.push(item)), Ok(()));
        assert_eq!(items, vec![5]);
    }

    /// A dangling link whose one item has many partials that are not a
    /// B-spline surface's is no record link, and finding that out reads a
    /// bounded part of the item.
    #[test]
    fn a_link_to_an_item_of_many_partials_is_no_record_link() {
        let mut work = Vec::new();
        for count in [10, 1_000_000] {
            let data = file(&format!(
                "#1=SHAPE_DEFINITION_REPRESENTATION(#999,#2);\n\
                 #2=SHAPE_REPRESENTATION('',(#3),#4);\n\
                 #3=( {} );\n",
                many_partials(count, "B_SPLINE_SURFACE(1)").trim_end_matches(" )")
            ));
            let entities = entities(&data);
            let (links, units) = counted(|| record_geometry_links(&entities));
            assert!(links.is_empty(), "{count}");
            eprintln!("{count} partials A() in the item: record-link work {units}");
            work.push(units);
        }
        assert_eq!(work[0], work[1], "{work:?}");
    }
}
