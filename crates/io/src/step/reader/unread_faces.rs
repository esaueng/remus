//! Faces of a file that does not state everything they rest on.
//!
//! A file may be whole and yet name an entity it does not hold: a face
//! without its plane, an edge without its line. Such a file is damaged, but
//! what its other faces say is no less true. Here the faces that cannot be
//! built are taken out, and named, so that the rest can be read. Nothing is
//! put in their place: a body that lost a face is no longer stated as a
//! solid.

use std::borrow::Cow;
use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

use super::restate::{solid_shells, strike};
use super::structure::representation_items;
use super::{
    AttrSlot, EntityKind, StepEntity, exact_reference_list, is_sheet_model, is_solid_brep,
    parse_refs_outside_strings, split_attr_slots,
};

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// A face that cannot be built, and why.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::step) struct UnreadFace {
    pub(in crate::step) face: u64,
    /// What names the entity that is missing: the face, or something it
    /// rests on.
    pub(in crate::step) referring: u64,
    pub(in crate::step) missing: u64,
}

/// What [`leave_out`] took out of a file.
#[derive(Debug, Clone, Default)]
pub(in crate::step) struct Unread {
    /// In file order.
    pub(in crate::step) faces: Vec<UnreadFace>,
    /// How many of them no face is left beside, in the shell they are of.
    pub(in crate::step) with_nothing_left: usize,
}

/// Take the faces that rest on an entity the file does not state out of
/// `entities`, and out of whatever lists them.
///
/// The kinds of entities must have been restated. A solid one of whose
/// shells lost a face becomes a surface model of what is left.
pub(super) fn leave_out(entities: &mut Entities<'_>) -> Unread {
    let lacking = lacking(entities);
    let mut unread: BTreeMap<u64, UnreadFace> = entities
        .iter()
        .filter(|(_, entity)| entity.kind == EntityKind::AdvancedFace)
        .filter_map(|(&face, _)| {
            lacking.get(&face).map(|&(referring, missing)| {
                let unread = UnreadFace {
                    face,
                    referring,
                    missing,
                };
                (face, unread)
            })
        })
        .collect();

    let shells: BTreeMap<u64, Vec<u64>> = entities
        .iter()
        .filter(|(_, entity)| is_shell(entity))
        .map(|(&id, entity)| (id, listed(entity)))
        .collect();
    for (&shell, faces) in &shells {
        for &face in faces.iter().filter(|face| !entities.contains_key(face)) {
            unread.entry(face).or_insert(UnreadFace {
                face,
                referring: shell,
                missing: face,
            });
        }
    }
    if unread.is_empty() {
        return Unread::default();
    }

    let mut gone: HashSet<u64> = unread.keys().copied().collect();
    let mut kept_beside: HashSet<u64> = HashSet::new();
    let mut torn: HashSet<u64> = HashSet::new();
    let mut empty: Vec<u64> = Vec::new();
    for (&shell, faces) in &shells {
        let (lost, left): (Vec<u64>, Vec<u64>) = faces.iter().partition(|face| gone.contains(face));
        if lost.is_empty() {
            continue;
        }
        torn.insert(shell);
        if left.is_empty() {
            empty.push(shell);
        } else {
            kept_beside.extend(lost);
        }
    }
    gone.extend(empty);

    // Bodies, from their shells up.
    let bodies: BTreeSet<u64> = entities
        .iter()
        .filter(|(_, entity)| is_solid_brep(entity) || is_sheet_model(entity))
        .map(|(&id, _)| id)
        .collect();
    for id in bodies {
        let entity = &entities[&id];
        let (own, is_solid) = if is_solid_brep(entity) {
            (solid_shells(entities, entity), true)
        } else {
            (listed(entity), false)
        };
        if !own.iter().any(|shell| torn.contains(shell)) {
            continue;
        }
        let left: Vec<u64> = own
            .into_iter()
            .filter(|shell| !gone.contains(shell))
            .collect();
        if left.is_empty() {
            gone.insert(id);
        } else if is_solid && let Some(entity) = entities.get_mut(&id) {
            let left: Vec<String> = left.iter().map(|shell| format!("#{shell}")).collect();
            entity.kind = EntityKind::ShellBasedSurfaceModel;
            entity.type_raw = Cow::Borrowed(entity.kind.as_str());
            entity.attrs = Cow::Owned(format!("'',({}))", left.join(",")));
        }
    }

    entities.retain(|id, _| !gone.contains(id));
    for entity in entities.values_mut() {
        if is_shell(entity)
            || is_sheet_model(entity)
            || matches!(representation_items(entity), Some(Ok(_)))
        {
            strike(entity, &gone);
        }
    }
    let with_nothing_left = unread
        .keys()
        .filter(|face| !kept_beside.contains(face))
        .count();
    Unread {
        faces: unread.into_values().collect(),
        with_nothing_left,
    }
}

const fn is_shell(entity: &StepEntity<'_>) -> bool {
    matches!(entity.kind, EntityKind::OpenShell | EntityKind::ClosedShell)
}

/// The references of the list in attribute 1, if it is one.
fn listed(entity: &StepEntity<'_>) -> Vec<u64> {
    match split_attr_slots(&entity.attrs).get(1) {
        Some(AttrSlot::List(list)) => exact_reference_list(list).unwrap_or_default(),
        _ => Vec::new(),
    }
}

/// Every entity up to the faces that rests on one the file does not state,
/// with the reference to it that is nearest.
fn lacking(entities: &Entities<'_>) -> HashMap<u64, (u64, u64)> {
    let ordered: BTreeSet<u64> = entities.keys().copied().collect();
    let mut users: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut lacking: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut reached: VecDeque<u64> = VecDeque::new();
    for id in ordered {
        for reference in parse_refs_outside_strings(entities[&id].attrs_str()) {
            if entities.contains_key(&reference) {
                users.entry(reference).or_default().push(id);
            } else if let Entry::Vacant(entry) = lacking.entry(id) {
                entry.insert((id, reference));
                reached.push_back(id);
            }
        }
    }
    while let Some(id) = reached.pop_front() {
        // What lists a face does not rest on it.
        if entities[&id].kind == EntityKind::AdvancedFace {
            continue;
        }
        let cause = lacking[&id];
        for &user in users.get(&id).into_iter().flatten() {
            if let Entry::Vacant(entry) = lacking.entry(user) {
                entry.insert(cause);
                reached.push_back(user);
            }
        }
    }
    lacking
}
