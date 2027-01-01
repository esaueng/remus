//! ISO 10303-21 lets a file write one thing in many ways: with line breaks in
//! the middle of names and numbers, with comments and print directives
//! between them, a record of several kinds in any order; and files write in
//! lower case. What a file is does not depend on it.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod step_shape_support;

use std::fmt::Write as _;

use remus_io::step::{
    StepCheckOptions, StepRepairOptions, StepSolidCheck, StepSolidOutcome, StepUnreadable,
    check_step_solids, repair_step_solids, write_step,
};
use remus_math::vec::Vec3;
use remus_operations::primitives::make_cone;
use remus_topology::Topology;
use step_shape_support::{
    block, block_faces, edit, entities, list, listing, loose_polygons, poly_faces, refs, shift,
    statement, with_loop, with_more, wrapped,
};

/// `text` with every run outside its strings put through `write`.
fn outside_strings(text: &str, mut write: impl FnMut(&str) -> String) -> String {
    let parts = text.split('\'').enumerate();
    let parts: Vec<String> = parts
        .map(|(at, part)| {
            if at % 2 == 0 {
                write(part)
            } else {
                part.to_string()
            }
        })
        .collect();
    parts.join("'")
}

/// `between` before and after everything that stands between two tokens, but
/// for the quotes.
fn round_tokens(text: &str, between: &str) -> String {
    outside_strings(text, |part| {
        let mut stated = String::new();
        for c in part.chars() {
            if matches!(c, '(' | ')' | ',' | '=' | ';') {
                let _ = write!(stated, "{between}{c}{between}");
            } else {
                stated.push(c);
            }
        }
        stated
    })
}

/// `between` after every second character outside the strings, in names, numbers
/// and the signs between them.
fn in_tokens(text: &str, between: &str) -> String {
    outside_strings(text, |part| {
        let mut stated = String::new();
        for (at, c) in part.chars().enumerate() {
            stated.push(c);
            if at % 2 == 1 {
                stated.push_str(between);
            }
        }
        stated
    })
}

fn mixed_case(text: &str) -> String {
    outside_strings(text, |part| {
        let cased = part.char_indices().map(|(at, c)| match at % 3 {
            0 => c.to_ascii_lowercase(),
            _ => c,
        });
        cased.collect()
    })
}

/// Every way to write `text`.
fn ways(text: &str) -> Vec<(&'static str, String)> {
    const COMMENT: &str = " /* ');(,#1=PLANE() */ ";
    let lower = outside_strings(text, str::to_ascii_lowercase);
    vec![
        ("lower case", lower.clone()),
        ("mixed case", mixed_case(text)),
        ("line breaks", in_tokens(text, "\r\n")),
        ("control characters", in_tokens(text, "\t\u{1}\u{7f}")),
        ("line breaks between tokens", round_tokens(text, "\n")),
        ("comments", round_tokens(text, COMMENT)),
        ("print directives", round_tokens(text, "\\N\\")),
        (
            "all of them",
            round_tokens(&in_tokens(&mixed_case(&lower), "\n"), "/*\n'*/\\F\\"),
        ),
    ]
}

fn check(text: &str) -> StepSolidCheck {
    let options = StepCheckOptions::default().with_exact_volumes();
    check_step_solids(text.as_bytes(), &options)
}

/// All a check and a repair say, but for how the repair's file is written.
fn said(text: &str) -> String {
    let check = check(text);
    let triangles: Vec<usize> = check
        .triangles
        .iter()
        .map(|face| face.mesh.indices.len())
        .collect();
    let repair = match repair_step_solids(text.as_bytes(), &StepRepairOptions::default()) {
        Ok(repair) => format!("{:?} {:?}", repair.check.outcome, repair.report),
        Err(error) => format!("{:?}", error.refusal),
    };
    format!(
        "{:?} solids {:?} faces {} loose {} unread {:?} {:?} unplaced {} open {} turned {} \
         reordered {} off {} {:?} uncertainty {:?} volume {:?} area {triangles:?} {:?} {repair}",
        check.outcome,
        check.solids.len(),
        check.faces,
        check.loose_faces,
        check.unread_faces,
        check.unread_surfaces,
        check.unplaced_bodies,
        check.open_edges,
        check.inverted_faces,
        check.reordered_loops,
        check.edges_off_faces,
        check.widest_gap_mm,
        check.uncertainty_mm,
        check.volume_mm3,
        check.diagnostics,
    )
}

const PLANE: &str = "#901=CARTESIAN_POINT('',(40.,0.,0.));\n\
    #902=DIRECTION('',(0.,0.,1.));\n#903=DIRECTION('',(1.,0.,0.));\n\
    #904=AXIS2_PLACEMENT_3D('',#901,#902,#903);\n#905=PLANE('',#904);\n\
    #906=(ELEMENTARY_SURFACE(#904) GEOMETRIC_REPRESENTATION_ITEM() PLANE() \
    REPRESENTATION_ITEM('') SURFACE());\n";

/// The representation of the solid of `text`, and its context.
fn representation(text: &str) -> (u64, u64) {
    let shape = entities(text, "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .first()
        .copied()
        .unwrap_or_else(|| entities(text, "SHAPE_REPRESENTATION")[0]);
    (shape, *refs(text, shape).last().unwrap())
}

/// `text` with the representation of its solid as an instance of several
/// kinds.
fn of_several_kinds(text: &str) -> String {
    let (shape, _) = representation(text);
    let stated = statement(text, shape);
    let (kind, attributes) = stated.split_once('(').unwrap();
    let kind = if kind == "SHAPE_REPRESENTATION" {
        "ADVANCED_BREP_SHAPE_REPRESENTATION"
    } else {
        kind
    };
    let several = format!("({kind}() REPRESENTATION({attributes} SHAPE_REPRESENTATION())");
    edit(text, shape, stated, &several)
}

/// A block with one plane half a millimetre off its edges.
fn lifted() -> String {
    let text = block();
    let plane = *entities(&text, "PLANE").last().unwrap();
    let point = refs(&text, refs(&text, plane)[0])[0];
    let values = statement(&text, point).rsplit_once('(').unwrap().1;
    let first = values.split(',').next().unwrap();
    let value: f64 = first.parse().unwrap();
    edit(&text, point, first, &format!("{:?}", value + 0.5))
}

/// A block and, in a set, a plane that bounds nothing: the same in
/// each way to state a set, a plane and a representation.
fn loose_planes() -> Vec<String> {
    let text = block();
    let (_, context) = representation(&text);
    let mut all = Vec::new();
    for plane in [905, 906] {
        for set in [
            format!("GEOMETRIC_SET('',(#{plane}))"),
            format!(
                "(GEOMETRIC_REPRESENTATION_ITEM() GEOMETRIC_SET((#{plane})) \
                 REPRESENTATION_ITEM(''))"
            ),
        ] {
            let more = format!("{PLANE}#910={set};\n");
            let kind = "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION";
            all.extend([
                listing(&text, "#910", &more),
                of_several_kinds(&listing(&text, "#910", &more)),
                with_more(
                    &text,
                    &format!("{more}#920={kind}('',(#910),#{context});\n"),
                ),
                with_more(
                    &text,
                    &format!(
                        "{more}#920=({kind}() REPRESENTATION('',(#910),#{context}) \
                         SHAPE_REPRESENTATION());\n"
                    ),
                ),
            ]);
        }
    }
    all
}

/// A block and an open shell of another, listed in both forms.
fn loose_shells() -> Vec<String> {
    let mut corners = block_faces([1.0, 1.0, 1.0]);
    for face in &mut corners {
        shift(face, Vec3::new(30.0, 0.0, 0.0));
    }
    let (geometry, faces) = poly_faces(&corners[..5], 9500);
    let more = format!("{geometry}#9401=OPEN_SHELL('',({}));\n", list(&faces));
    let text = listing(&block(), "#9401", &more);
    vec![of_several_kinds(&text), text]
}

fn out_of_order() -> String {
    let text = block();
    let id = entities(&text, "EDGE_LOOP")[0];
    let mut edges = refs(&text, id);
    edges.swap(1, 2);
    with_loop(&text, id, &edges)
}

/// All ways to write a file are the same file: each fault is found in each,
/// with the same counts.
#[test]
fn a_file_is_what_it_is_however_it_is_written() {
    use StepSolidOutcome::{ClosedSolids, EdgesOffFaces, LooseFaces};
    let cone = {
        let mut topo = Topology::new();
        let cone = make_cone(&mut topo, 3.0, 1.0, 4.0).unwrap();
        write_step(&topo, &[cone]).unwrap()
    };
    let inches = {
        let more = "#9410=(CONVERSION_BASED_UNIT('INCH',#9411) LENGTH_UNIT() NAMED_UNIT(#9412));\n\
             #9411=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
             #9412=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
        let text = with_more(&block(), more);
        let (_, context) = representation(&text);
        edit(&text, context, "(#1,", "(#9410,")
    };
    let mut files = vec![
        ("block", ClosedSolids, block()),
        ("block", ClosedSolids, of_several_kinds(&block())),
        ("cone", ClosedSolids, cone),
        ("inches", ClosedSolids, inches),
        ("loop", ClosedSolids, out_of_order()),
        ("loop", ClosedSolids, of_several_kinds(&out_of_order())),
        ("off", EdgesOffFaces, lifted()),
        ("off", EdgesOffFaces, of_several_kinds(&lifted())),
        (
            "faces",
            LooseFaces,
            loose_polygons(&block_faces([1.0, 2.0, 3.0])),
        ),
    ];
    files.extend(loose_planes().into_iter().map(|t| ("plane", LooseFaces, t)));
    files.extend(loose_shells().into_iter().map(|t| ("shell", LooseFaces, t)));
    let mut of_fault = std::collections::HashMap::new();
    for (fault, outcome, text) in files {
        let found = check(&text);
        assert!(
            found.outcome == outcome || fault == "faces",
            "{fault}: {:?}",
            found.outcome
        );
        // The forms of one fault, of one kind and of several, count alike.
        let counts = [
            found.solids.len(),
            found.faces,
            found.loose_faces,
            found.unread_surfaces.len(),
            found.open_edges,
            found.reordered_loops,
            found.edges_off_faces,
        ];
        assert_eq!(*of_fault.entry(fault).or_insert(counts), counts, "{fault}");
        let expected = said(&text);
        for (way, text) in ways(&text) {
            assert_eq!(said(&text), expected, "{fault} in {way}");
        }
    }
    assert_eq!(of_fault["plane"][3], 1);
    assert_eq!(of_fault["shell"][2], 5);
    assert_eq!(of_fault["loop"][5], 1);
}

/// Only one record of the file is written another way, as a file put together
/// from several may be: a plane in lower case, and a representation with a
/// line break in its name.
#[test]
fn one_record_in_another_wording_is_not_passed_over() {
    let text = block();
    let (_, context) = representation(&text);
    let plane = "#907=(elementary_surface(#904) geometric_representation_item() plane() \
        representation_item('') surface());\n";
    let sets = "#910=GEOMETRIC_SET('',(#907));\n#911=GEOMETRIC_SET('',(#906));\n";
    let mut told = Vec::new();
    for text in [
        listing(&text, "#910", &format!("{PLANE}{plane}{sets}")),
        with_more(
            &text,
            &format!(
                "{PLANE}{sets}#920=(GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRE\nSENTATION() \
                 REPRESENTATION('',(#911),#{context}) SHAPE_REPRE\nSENTATION());\n"
            ),
        ),
    ] {
        let found = check(&text);
        let kinds: Vec<&str> = found.unread_surfaces.iter().map(|s| s.kind).collect();
        told.push((found.outcome, kinds));
    }
    let expected = (StepSolidOutcome::LooseFaces, vec!["PLANE"]);
    assert_eq!(told, [expected.clone(), expected]);
}

/// A name behind a `!` is the writer's own, whatever it spells: such a
/// representation lists nothing, and such a set, body or face is none.
#[test]
fn a_name_of_the_writers_own_is_none_of_the_standards() {
    let text = block();
    let (_, context) = representation(&text);
    let alone = said(&with_more(&text, PLANE));
    assert!(alone.starts_with("ClosedSolids"), "{alone}");
    for own in [
        format!("!SHAPE_REPRESENTATION('',(#905),#{context})"),
        format!("! /* own */ SHAPE_REPRESENTATION('',(#906),#{context})"),
        format!("!FACETED_BREP_SHAPE_REPRESENTATION('',(#905),#{context})"),
        format!(
            "(!SHAPE_REPRESENTATION() REPRESENTATION('',(#905),#{context}) \
             ! SHAPE_REPRESENTATION())"
        ),
        "!FACETED_BREP('',#905)".to_string(),
        "(!FACE() !ORIENTED_FACE('',*,#905,.T.))".to_string(),
    ] {
        let text = with_more(&text, &format!("{PLANE}#911={own};\n"));
        assert_eq!(said(&text), alone, "{own}");
        for (way, written) in ways(&text) {
            assert_eq!(said(&written), alone, "{own} in {way}");
        }
    }
}

/// What is missing, and what nothing here builds, is so in any wording.
#[test]
fn damage_and_unread_kinds_are_told_however_they_are_written() {
    let text = block();
    let with = |more: &str| with_more(&text, &format!("{PLANE}{more}"));
    for (text, expected) in [
        (
            with("#920=SHAPE_REPRESENTATION('',(#999),#4);\n"),
            "Damaged",
        ),
        (
            with("#920=(REPRESENTATION('',(#999),#4) SHAPE_REPRESENTATION());\n"),
            "Damaged",
        ),
        (
            with("#920=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#998,#999,$);\n"),
            "Damaged",
        ),
        (
            listing(&text, "#930", "#930=CSG_SOLID('',#4);\n"),
            "Unsupported",
        ),
        (
            listing(
                &text,
                "#930",
                "#930=(CSG_SOLID(#4) REPRESENTATION_ITEM('') SOLID_MODEL());\n",
            ),
            "Unsupported",
        ),
        (
            wrapped("SHAPE_REPRESENTATION", "#905", PLANE),
            "Unsupported",
        ),
        (
            wrapped("SHAPE_REPRESENTATION", "#906", PLANE),
            "Unsupported",
        ),
        (
            wrapped(
                "SHAPE_REPRESENTATION",
                "#4",
                &format!("{PLANE}#930=(BOUNDED_SURFACE() CURVE_BOUNDED_SURFACE(#905,(),.T.));\n"),
            ),
            "Unsupported",
        ),
    ] {
        let stated = format!("{:?}", check(&text).outcome);
        assert!(stated.contains(expected), "{stated}");
        for (way, text) in ways(&text) {
            assert_eq!(format!("{:?}", check(&text).outcome), stated, "{way}");
        }
    }
}

/// A comment inside a name leaves two words that name nothing. What they
/// were cannot be told, and the file is not called whole.
#[test]
fn a_broken_name_is_damage() {
    let text = block();
    let (_, context) = representation(&text);
    for record in [
        format!("SHAPE_REPRE/* */SENTATION('',(#905),#{context})"),
        format!("(REPRESENTATION('',(#905),#{context}) SHAPE_REPRE SENTATION())"),
    ] {
        let found = check(&with_more(&text, &format!("{PLANE}#920={record};\n")));
        assert!(
            matches!(
                found.outcome,
                StepSolidOutcome::Unreadable(StepUnreadable::Damaged { .. })
            ),
            "{:?}",
            found.outcome
        );
    }
}
