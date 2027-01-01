//! One wording for what a file may write in several ways, and one answer to
//! what kind an entity is of.
//!
//! ISO 10303-21 tells readers to drop line breaks and the other control
//! characters wherever they stand outside a string, even in the middle of a
//! name or a number, and to take a comment or a print directive for a space.
//! Files also write names in lower case. An entity may be a simple instance,
//! `PLANE('',#1)`, or one of several kinds, `(ELEMENTARY_SURFACE(#1) PLANE()
//! SURFACE() ...)`. Code that compares the text of a record with a name sees
//! some of these ways and not the others.
//!
//! [`super::shape`], which says what a file is, can afford neither. It has
//! every statement put in one wording as it is read ([`Wording::Plain`]), so
//! all that is built on the entities compares like with like, the code it
//! shares with the other readers included. And where it or one of its parts
//! asks for the kind of an entity, [`kind_among`] answers. That function does
//! not rest on the wording: there is no way to write a name it does not know.
//!
//! A name behind a `!` is the writer's own, and never one of the standard's
//! that it may spell. In [`Wording::Plain`] all of them are [`OWN_NAME`], so
//! a search of the text does not find one either.
//!
//! The other readers take statements as they are written
//! ([`Wording::AsWritten`]), and read what they always read.

use std::borrow::Cow;

use super::{StepEntity, complex_leaf_where, is_step_ignored_byte, uri_token_end};

/// How the statements of a file are handed on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Wording {
    /// As the file has them, less comments.
    AsWritten,
    /// In upper case, and without the characters and directives a reader is
    /// to ignore, every name of the writer's own as [`OWN_NAME`]. Strings stay
    /// as they are.
    Plain,
}

/// What stands for every user-defined name, behind its `!`.
const OWN_NAME: &str = "USER_DEFINED";

/// A statement without comments in [`Wording::Plain`], the same one if it is
/// in it already.
pub(super) fn plain(statement: Cow<'_, str>) -> Cow<'_, str> {
    let bytes = statement.as_bytes();
    let mut stated = String::new();
    // What stands before is in `stated`, unless nothing has changed yet.
    let mut from = 0;
    let mut at = 0;
    let mut in_string = false;
    // Whether the name that comes next has a `!` before it.
    let mut is_own = false;
    while let Some(&byte) = bytes.get(at) {
        let mut next = at + 1;
        let after_mark = std::mem::replace(&mut is_own, byte == b'!' && !in_string);
        let instead = if byte == b'\'' {
            // A doubled quote closes a string and opens it again.
            in_string = !in_string;
            None
        } else if in_string {
            None
        } else if let Some(after) = uri_token_end(bytes, at) {
            next = after;
            None
        } else if is_step_ignored_byte(byte) {
            is_own = after_mark;
            Some("")
        } else if let Some(after) = print_directive_end(bytes, at) {
            is_own = after_mark;
            next = after;
            Some(" ")
        } else if byte == b' ' {
            is_own = after_mark;
            None
        } else if after_mark && is_name_byte(byte) {
            while bytes
                .get(next)
                .is_some_and(|&byte| is_name_byte(byte) || is_step_ignored_byte(byte))
            {
                next += 1;
            }
            (&statement[at..next] != OWN_NAME).then_some(OWN_NAME)
        } else if byte.is_ascii_lowercase() {
            while bytes.get(next).is_some_and(u8::is_ascii_lowercase) {
                next += 1;
            }
            stated.push_str(&statement[from..at]);
            stated.push_str(&statement[at..next].to_ascii_uppercase());
            from = next;
            None
        } else {
            None
        };
        if let Some(instead) = instead {
            stated.push_str(&statement[from..at]);
            stated.push_str(instead);
            from = next;
        }
        at = next;
    }
    if from == 0 {
        return statement;
    }
    stated.push_str(&statement[from..]);
    Cow::Owned(stated)
}

const fn is_name_byte(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || byte == b'_'
}

/// The index just past a print directive, `\N\` or `\F\`, that starts at
/// `at`.
fn print_directive_end(bytes: &[u8], at: usize) -> Option<usize> {
    if bytes[at] != b'\\' {
        return None;
    }
    let mut rest = (at + 1..bytes.len()).filter(|&next| !is_step_ignored_byte(bytes[next]));
    let (letter, close) = (rest.next()?, rest.next()?);
    (matches!(bytes[letter], b'N' | b'F' | b'n' | b'f') && bytes[close] == b'\\')
        .then_some(close + 1)
}

/// Whether the names in `record`, what a plain statement has behind its `=`,
/// are whole: one before the attributes of a simple instance, and one before
/// each group of an instance of several kinds. A comment may stand between
/// names, but inside one it leaves two words that name nothing.
pub(super) fn has_whole_names(record: &str) -> bool {
    let whole = |name: &str| {
        let name = name.trim();
        let name = name.strip_prefix('!').map_or(name, str::trim_start);
        !name.is_empty() && name.bytes().all(is_name_byte)
    };
    let Some((name, groups)) = record.split_once('(') else {
        return true;
    };
    if !name.trim().is_empty() {
        return whole(name);
    }
    let bytes = groups.as_bytes();
    let (mut at, mut from, mut depth) = (0, 0, 0_usize);
    let mut in_string = false;
    while let Some(&byte) = bytes.get(at) {
        if byte == b'\'' {
            in_string = !in_string;
        } else if in_string {
        } else if let Some(after) = uri_token_end(bytes, at) {
            at = after;
            continue;
        } else if byte == b'(' {
            if depth == 0 && !whole(&groups[from..at]) {
                return false;
            }
            depth += 1;
        } else if byte == b')' {
            if depth == 0 {
                return groups[from..at].trim().is_empty();
            }
            depth -= 1;
            from = at + 1;
        }
        at += 1;
    }
    true
}

/// The first of `kinds`, which are in upper case, that `entity` is an
/// instance of: the one a simple instance names, or one of those an instance
/// of several names.
///
/// One pass over the entity, however many kinds are asked for.
pub(super) fn kind_among(entity: &StepEntity<'_>, kinds: &[&'static str]) -> Option<&'static str> {
    let place = |name: &[u8]| kinds.iter().position(|kind| is_name(name, kind));
    let first = if entity.is_complex() {
        let mut first: Option<usize> = None;
        complex_leaf_where(entity.attrs_str(), &mut |name| {
            first = match (first, place(name)) {
                (Some(first), Some(other)) => Some(first.min(other)),
                (first, other) => first.or(other),
            };
            false
        });
        first
    } else {
        place(entity.type_str().as_bytes())
    };
    first.map(|first| kinds[first])
}

/// Whether `entity` is an instance of one of `kinds` ([`kind_among`]).
pub(super) fn is_any_of(entity: &StepEntity<'_>, kinds: &[&'static str]) -> bool {
    kind_among(entity, kinds).is_some()
}

/// Kinds an instance of several states beside what item of a representation it
/// is.
pub(super) const GENERAL: [&str; 3] = [
    "REPRESENTATION_ITEM",
    "GEOMETRIC_REPRESENTATION_ITEM",
    "TOPOLOGICAL_REPRESENTATION_ITEM",
];

/// Whether `entity` is an instance of one of `kinds`, and of nothing else: an
/// instance of several names beside them only `general` ones, which do not say
/// what it is.
pub(super) fn is_nothing_but(entity: &StepEntity<'_>, kinds: &[&str], general: &[&str]) -> bool {
    let among = |kinds: &[&str], name: &[u8]| kinds.iter().any(|kind| is_name(name, kind));
    if !entity.is_complex() {
        return among(kinds, entity.type_str().as_bytes());
    }
    let mut is_one = false;
    let other = complex_leaf_where(entity.attrs_str(), &mut |name| {
        let is_named = among(kinds, name);
        is_one |= is_named;
        !is_named && !among(general, name)
    });
    is_one && other.is_none()
}

/// What an instance of several kinds states as one of `kind`, without the
/// parentheses.
pub(super) fn stated_as<'a>(entity: &'a StepEntity<'_>, kind: &str) -> Option<&'a str> {
    if !entity.is_complex() {
        return None;
    }
    complex_leaf_where(entity.attrs_str(), &mut |name| is_name(name, kind))
}

/// Whether `written` is `name`, which is in upper case.
fn is_name(written: &[u8], name: &str) -> bool {
    written
        .iter()
        .filter(|&&byte| !is_step_ignored_byte(byte))
        .map(u8::to_ascii_uppercase)
        .eq(name.bytes())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::super::{EntityKind, ImportLimits, parse_plain_entities, parse_step_entities};
    use super::*;

    #[test]
    fn a_statement_is_put_in_one_wording() {
        for (written, stated) in [
            ("#1=PLANE('a b',#2)", "#1=PLANE('a b',#2)"),
            (
                "#1\n2=pla\r\nNe (\t'It''s\n a',#\n2)",
                "#12=PLANE ('It''s\n a',#2)",
            ),
            ("#1=POINT('',(1.\n5e-3,-\n2.))", "#1=POINT('',(1.5E-3,-2.))"),
            ("#1=\\N\\A(.t.,\\\nf\\\n$)", "#1= A(.T., $)"),
            ("#1=A('\\N\\ é\\X\\e9',ß)", "#1=A('\\N\\ é\\X\\e9',ß)"),
            ("#1=a(<Files/\n*x.jpg>)", "#1=A(<Files/\n*x.jpg>)"),
            (
                "#1=(! Pl\nane(!A_1('!b'),.T.)\\N\\!\n\\N\\ x\n(1)PLANE())",
                "#1=(! USER_DEFINED(!USER_DEFINED('!b'),.T.) !  USER_DEFINED(1)PLANE())",
            ),
            ("#1=!PLA NE(!,a)", "#1=!USER_DEFINED NE(!,A)"),
            ("", ""),
        ] {
            let found = plain(Cow::Borrowed(written));
            assert_eq!(found, stated);
            assert_eq!(matches!(found, Cow::Borrowed(_)), written == stated);
            assert_eq!(plain(Cow::Borrowed(stated)), stated);
        }
    }

    #[test]
    fn names_are_whole_or_not() {
        for record in [
            "PLANE('',#2)",
            "PLANE  ('SHAPE_ (',#2)",
            "! PLANE()",
            "(A() B (',) C(',(1,2)) )",
            "( A(('x y',(#1 ))) !B() )",
            "()",
            "no group",
        ] {
            assert!(has_whole_names(record), "{record}");
        }
        for record in [
            "PLA NE('',#2)",
            "(SHAPE_ REPRESENTATION())",
            "(A() SHAPE_ REPRESENTATION())",
            "(A(), B())",
            "(A() B)",
            "((#1))",
        ] {
            assert!(!has_whole_names(record), "{record}");
        }
    }

    /// Every way to write a kind is that kind, in whatever wording the
    /// statement is, and what only looks like it is not.
    #[test]
    fn a_kind_is_told_however_it_is_written() {
        const KINDS: [&str; 3] = ["PLANE", "SURFACE", "SHAPE_REPRESENTATION"];
        for (record, kind) in [
            ("PLANE('',#1)", Some("PLANE")),
            ("pla\nne\n('',#1)", Some("PLANE")),
            ("/* a */Plane/* b */('',#1)", Some("PLANE")),
            ("(SURFACE() PLANE())", Some("PLANE")),
            ("( surface/**/() pl\r\nane ( ) )", Some("PLANE")),
            ("(Shape_Repre\nSentation())", Some("SHAPE_REPRESENTATION")),
            ("(A('PLANE()') SURFACE(PLANE()))", Some("SURFACE")),
            ("(ELEMENTARY_SURFACE(#1) !PLANE() ! SURFACE())", None),
            ("A_PLANE('',#1)", None),
            ("!PLANE()", None),
        ] {
            let text = format!("DATA;\n#7={record};\nENDSEC;");
            let limits = ImportLimits::default();
            for entities in [
                parse_step_entities(&text, limits).unwrap(),
                parse_plain_entities(&text, limits).unwrap(),
            ] {
                assert_eq!(kind_among(&entities[&7], &KINDS), kind, "{record}");
            }
        }
        // Without the wording, a simple kind is not in the index at all.
        let text = "DATA;\n#7=PLA\nNE('',#1);\nENDSEC;";
        let kind = |entities: std::collections::HashMap<u64, StepEntity<'_>>| entities[&7].kind;
        let limits = ImportLimits::default();
        let plain = parse_plain_entities(text, limits).unwrap();
        assert_eq!(kind(plain), EntityKind::Plane);
        let written = parse_step_entities(text, limits).unwrap();
        assert_eq!(kind(written), EntityKind::Unknown);
    }
}
