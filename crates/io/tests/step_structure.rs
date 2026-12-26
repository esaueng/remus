//! Product structure, placed occurrences, names and colours from STEP.
//!
//! The fixtures under `tests/data/step_structure/` were written by an
//! independent XCAF STEP writer (not by Remus), and every expected volume,
//! centroid and colour below was read back from them by that kernel's own
//! XCAF reader: placed volumes and bounds per occurrence, and surface colours
//! in sRGB. The assembly is a 40 × 30 × 5 plate and a "Pin pair"
//! sub-assembly (two R3 × 12 pins, no geometry of its own) placed twice, the
//! second time turned 90° about Z; the part is one product holding a
//! 20 × 10 × 5 block (coloured, one face overriding it) and an R4 ball.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_io::{ImportLimits, IoError, arena_io::serialize_solid, step};
use remus_math::mat::Mat4;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_operations::{assembly::Assembly, measure, primitives::make_box};
use remus_topology::{
    Topology, attributes::ColorRgb, explorer::solid_faces, face::FaceSurface, solid::SolidId,
};

const AP214: &str = include_str!("data/step_structure/nested_assembly_ap214.step");
const AP242: &str = include_str!("data/step_structure/nested_assembly_ap242.step");
const INCH: &str = include_str!("data/step_structure/nested_assembly_inch.step");
const PART: &str = include_str!("data/step_structure/part_solid_and_face_colours.step");
const PART_INCH: &str = include_str!("data/step_structure/part_solid_and_face_colours_inch.step");

/// The plate's and the pins' `COLOUR_RGB` values as the files state them.
const PLATE_RGB: (f64, f64, f64) = (0.484_529_207_832, 0.665_185_089_102, 0.906_331_759_313);
const PIN_RGB: (f64, f64, f64) = (0.954_687_160_741, 0.735_356_983_052, 0.349_190_215_138);

fn pin_volume() -> f64 {
    PI * 9.0 * 12.0
}

fn assert_near(actual: f64, expected: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= 1e-6 * expected.abs().max(1.0),
        "{what}: {actual} != {expected}"
    );
}

fn volume_and_centre(topo: &Topology, solid: SolidId) -> (f64, [f64; 3]) {
    let props = measure::mass_properties(topo, solid).unwrap();
    (
        props.mass,
        [props.center.x(), props.center.y(), props.center.z()],
    )
}

fn colour(topo: &Topology, solid: SolidId) -> Option<(f64, f64, f64)> {
    topo.attributes()
        .solid(solid)
        .and_then(|attributes| attributes.color)
        .map(|colour: ColorRgb| (colour.r(), colour.g(), colour.b()))
}

fn assert_colour(actual: Option<(f64, f64, f64)>, expected: (f64, f64, f64)) {
    let actual = actual.expect("solid has a colour");
    for (a, e) in [
        (actual.0, expected.0),
        (actual.1, expected.1),
        (actual.2, expected.2),
    ] {
        assert!((a - e).abs() < 1e-12, "{actual:?} != {expected:?}");
    }
}

fn node_names(result: &step::StepStructureReadResult) -> Vec<(&str, Option<usize>)> {
    result
        .nodes
        .iter()
        .map(|node| (node.name.as_str(), node.parent))
        .collect()
}

fn check_nested_assembly(text: &str) {
    let mut topo = Topology::new();
    let result = step::read_step_structure(text, &mut topo).unwrap();
    assert_eq!(
        node_names(&result),
        vec![
            ("Fixture", None),
            ("Base plate", Some(0)),
            ("Pin pair", Some(0)),
            ("Pin", Some(2)),
            ("Pin", Some(2)),
            ("Pin pair", Some(0)),
            ("Pin", Some(5)),
            ("Pin", Some(5)),
        ]
    );
    assert_eq!(
        result.solid_nodes,
        vec![Some(1), Some(3), Some(4), Some(6), Some(7)]
    );
    // Independent placed centroids: the bounds' centres per occurrence.
    let expected = [
        (6000.0, [20.0, 15.0, 2.5]),
        (pin_volume(), [5.0, 5.0, 11.0]),
        (pin_volume(), [15.0, 5.0, 11.0]),
        (pin_volume(), [-5.0, 25.0, 11.0]),
        (pin_volume(), [-5.0, 35.0, 11.0]),
    ];
    assert_eq!(result.solids.len(), expected.len());
    for (&solid, (volume, centre)) in result.solids.iter().zip(expected) {
        let (actual_volume, actual_centre) = volume_and_centre(&topo, solid);
        assert_near(actual_volume, volume, "volume");
        for axis in 0..3 {
            assert_near(actual_centre[axis], centre[axis], "centroid");
        }
    }
    assert_colour(colour(&topo, result.solids[0]), PLATE_RGB);
    for &pin in &result.solids[1..] {
        assert_colour(colour(&topo, pin), PIN_RGB);
    }
    // Repeated occurrences are distinct roots, not one shared solid.
    let unique: std::collections::BTreeSet<_> = result.solids.iter().collect();
    assert_eq!(unique.len(), result.solids.len());
    assert_eq!(result.presentation.solid_colours, 2);
    assert_eq!(result.presentation.unapplied_styles, 0);
    assert_eq!(result.presentation.conflicting_styles, 0);
}

#[test]
fn nested_assembly_places_every_occurrence_with_names_and_colours() {
    check_nested_assembly(AP214);
}

#[test]
fn ap242_assembly_reads_like_ap214() {
    check_nested_assembly(AP242);
}

#[test]
fn inch_assembly_scales_geometry_and_placements_once() {
    check_nested_assembly(INCH);
}

#[test]
fn flat_readers_still_return_the_unplaced_definitions() {
    // The structure reader is additive: the legacy readers keep their
    // historical result on the same file.
    let mut topo = Topology::new();
    assert_eq!(step::read_step(AP214, &mut topo).unwrap().len(), 2);
    let mut topo = Topology::new();
    let bodies = step::read_step_bodies(AP214, &mut topo).unwrap();
    assert_eq!(bodies.solids().len(), 2);
    assert!(
        topo.attributes()
            .solids_with_attributes()
            .iter()
            .all(|(_, attributes)| attributes.color.is_none())
    );
}

fn check_part(text: &str) {
    let mut topo = Topology::new();
    let result = step::read_step_structure(text, &mut topo).unwrap();
    assert_eq!(node_names(&result), vec![("Bracket", None)]);
    assert_eq!(result.solid_nodes, vec![Some(0), Some(0)]);
    let (block, ball) = (result.solids[0], result.solids[1]);
    assert_near(volume_and_centre(&topo, block).0, 1000.0, "block volume");
    assert_near(
        volume_and_centre(&topo, ball).0,
        4.0 / 3.0 * PI * 64.0,
        "ball volume",
    );
    assert!(colour(&topo, block).is_some());
    assert!(colour(&topo, ball).is_none());
    // One face of the block carries the overriding colour; the rest inherit.
    let coloured: Vec<_> = solid_faces(&topo, block)
        .unwrap()
        .into_iter()
        .filter_map(|face| topo.attributes().face(face).and_then(|a| a.color))
        .collect();
    assert_eq!(coloured.len(), 1);
    assert_ne!(
        Some(coloured[0]),
        topo.attributes().solid(block).unwrap().color
    );
    assert!(coloured[0].r() > 0.8 && coloured[0].g() < 0.4);
    assert_eq!(result.presentation.solid_colours, 1);
    assert_eq!(result.presentation.face_colours, 1);
}

#[test]
fn part_keeps_solid_colour_and_face_override() {
    check_part(PART);
}

#[test]
fn inch_part_reads_like_millimetre_part() {
    check_part(PART_INCH);
}

/// The text with one entity line (`#id = …;`, possibly wrapped) replaced.
fn replace_entity(text: &str, id: u64, replacement: &str) -> String {
    let start = text
        .find(&format!("\n#{id} = "))
        .unwrap_or_else(|| panic!("no entity #{id}"))
        + 1;
    let end = start + text[start..].find(";\n").unwrap() + 1;
    format!("{}{}{}", &text[..start], replacement, &text[end..])
}

fn entity_text(text: &str, id: u64) -> String {
    let start = text.find(&format!("\n#{id} = ")).unwrap() + 1;
    let end = start + text[start..].find(";\n").unwrap() + 1;
    text[start..end].to_string()
}

/// Inserts entities just before `ENDSEC;` of the DATA section.
fn append_entities(text: &str, lines: &str) -> String {
    let at = text.rfind("ENDSEC;").unwrap();
    format!("{}{}\n{}", &text[..at], lines, &text[at..])
}

fn refuses_atomically(text: &str) -> IoError {
    let mut topo = Topology::new();
    let existing = make_box(&mut topo, 3., 4., 5.).unwrap();
    let before = serialize_solid(&topo, existing).unwrap();
    let counts = |topo: &Topology| {
        (
            topo.num_solids(),
            topo.num_shells(),
            topo.num_faces(),
            topo.num_edges(),
            topo.num_vertices(),
            topo.attributes().len(),
        )
    };
    let counted = counts(&topo);
    let error = step::read_step_structure(text, &mut topo).unwrap_err();
    assert_eq!(counted, counts(&topo));
    assert_eq!(before, serialize_solid(&topo, existing).unwrap());
    error
}

/// `#376` places the plate occurrence `#380`; `#407` places the first
/// "Pin pair" in the root `#5`; `#384` is the "Pin pair" definition.
#[test]
fn an_occurrence_that_places_geometry_without_a_placement_is_refused() {
    let text = replace_entity(AP214, 376, "#376 = DRAUGHTING_MODEL('',(#11),#27);");
    let error = refuses_atomically(&text);
    assert!(
        error
            .to_string()
            .contains("#380 places geometry but has no placement"),
        "{error}"
    );
}

#[test]
fn a_cyclic_product_graph_is_refused() {
    // The pin pair now uses the root fixture as a component.
    let nauo = entity_text(AP214, 524).replacen("#384,#411", "#384,#5", 1);
    let text = replace_entity(AP214, 524, &nauo);
    let error = refuses_atomically(&text);
    assert!(
        matches!(
            error,
            IoError::ParseError { .. } | IoError::LimitExceeded { .. }
        ),
        "{error}"
    );
}

// ── Mapped items (#2141) ────────────────────────────────────────────

/// A real Shapr3D (HOOPS Exchange) export: one part under a `root` product,
/// placed by an ordinary transformed relationship, with a `MAPPED_ITEM` of
/// each product's shape in a `DRAUGHTING_MODEL` presentation. Its vendor
/// volume is 50 240.4828 mm³.
const HAMMER_HOLDER: &str = include_str!("../tests/data/shapr3d_hammer_holder.step");
const WALKING_STICK_FOOT: &str = include_str!("../tests/data/shapr3d_walking_stick_foot.step");

fn face_census(topo: &Topology, solid: SolidId) -> Vec<&'static str> {
    let mut census: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => "plane",
            FaceSurface::Cylinder(_) => "cylinder",
            FaceSurface::Cone(_) => "cone",
            FaceSurface::Sphere(_) => "sphere",
            FaceSurface::Torus(_) => "torus",
            FaceSurface::Nurbs(_) => "nurbs",
        })
        .collect();
    census.sort_unstable();
    census
}

fn bounds(topo: &Topology, solid: SolidId) -> [f64; 6] {
    let aabb = measure::solid_bounding_box(topo, solid).unwrap();
    [
        aabb.min.x(),
        aabb.min.y(),
        aabb.min.z(),
        aabb.max.x(),
        aabb.max.y(),
        aabb.max.z(),
    ]
}

#[test]
fn shapr3d_presentation_mapped_items_read_with_their_product_tree() {
    let mut flat = Topology::new();
    let reference = step::read_step(HAMMER_HOLDER, &mut flat).unwrap();
    assert_eq!(reference.len(), 1);

    let mut topo = Topology::new();
    let result = step::read_step_structure(HAMMER_HOLDER, &mut topo).unwrap();
    assert_eq!(
        node_names(&result),
        vec![("root", None), ("Hammer Holder 46mm v4.step", Some(0))]
    );
    assert_eq!(result.solid_nodes, vec![Some(1)]);
    let solid = result.solids[0];
    // The identity occurrence is the definition itself: the same faces and
    // carriers, the same bounds, the vendor's volume and the part colour.
    assert_eq!(face_census(&topo, solid), face_census(&flat, reference[0]));
    assert!(face_census(&topo, solid).contains(&"cylinder"));
    assert_eq!(
        bounds(&topo, solid).map(f64::to_bits),
        bounds(&flat, reference[0]).map(f64::to_bits)
    );
    let volume = measure::solid_volume(&topo, solid, 0.01).unwrap();
    assert!(
        (volume - 50_240.482_8).abs() <= 50_240.482_8 * 1e-3,
        "volume {volume}"
    );
    assert!(colour(&topo, solid).is_some());
    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
}

#[test]
fn shapr3d_occurrence_placement_still_moves_the_part() {
    // Move the root's placement item `#48` to (10, 20, 30): the part moves
    // by exactly that, and keeps its analytic carriers.
    let moved = HAMMER_HOLDER.replacen(
        "#45=CARTESIAN_POINT('',(0.,0.,0.));",
        "#45=CARTESIAN_POINT('',(10.,20.,30.));",
        1,
    );
    assert_ne!(moved, HAMMER_HOLDER);
    let mut flat = Topology::new();
    let reference = step::read_step(HAMMER_HOLDER, &mut flat).unwrap()[0];
    let mut topo = Topology::new();
    let result = step::read_step_structure(&moved, &mut topo).unwrap();
    assert_eq!(result.solids.len(), 1);
    let solid = result.solids[0];
    let expected = bounds(&flat, reference);
    let actual = bounds(&topo, solid);
    for axis in 0..6 {
        let shift = [10.0, 20.0, 30.0][axis % 3];
        assert_near(actual[axis], expected[axis] + shift, "moved bounds");
    }
    assert_eq!(face_census(&topo, solid), face_census(&flat, reference));
}

#[test]
fn shapr3d_single_part_reads_as_one_named_root() {
    let mut topo = Topology::new();
    let result = step::read_step_structure(WALKING_STICK_FOOT, &mut topo).unwrap();
    assert_eq!(node_names(&result), vec![("root", None)]);
    assert_eq!(result.solid_nodes, vec![Some(0)]);
    let solid = result.solids[0];
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let mesh = tessellate_solid(&topo, solid, 0.05).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
}

#[test]
fn presentation_mapped_items_place_nothing() {
    // A draughting model mapping the root's shape, and a map no
    // representation lists: the assembly reads exactly as before.
    let text = append_entities(
        AP214,
        "#9001 = REPRESENTATION_MAP(#11,#10);\n#9002 = MAPPED_ITEM('',#9001,#15);\n\
         #9003 = DRAUGHTING_MODEL('',(#9002),#27);\n\
         #9004 = REPRESENTATION_MAP(#11,#40);\n#9005 = MAPPED_ITEM('',#9004,#15);",
    );
    check_nested_assembly(&text);
}

/// The fixture's root-level occurrences re-expressed by the mapped-item
/// method: the root shape lists a `MAPPED_ITEM` per component instance, and
/// each occurrence's contextual relationship carries no transformation.
fn mapped_root(text: &str) -> String {
    let mut text = replace_entity(
        text,
        10,
        "#10 = SHAPE_REPRESENTATION('',(#11,#9101,#9102,#9103),#27);",
    );
    for (id, child) in [(377, 40), (404, 389), (532, 389)] {
        text = replace_entity(
            &text,
            id,
            &format!("#{id} = SHAPE_REPRESENTATION_RELATIONSHIP('','',#{child},#10);"),
        );
    }
    append_entities(
        &text,
        "#9001 = REPRESENTATION_MAP(#11,#40);\n#9002 = REPRESENTATION_MAP(#11,#389);\n\
         #9101 = MAPPED_ITEM('',#9001,#15);\n#9102 = MAPPED_ITEM('',#9002,#19);\n\
         #9103 = MAPPED_ITEM('',#9002,#23);",
    )
}

#[test]
fn mapped_item_assembly_places_like_transformed_relationships() {
    check_nested_assembly(&mapped_root(AP214));
}

#[test]
fn nested_mapped_item_assembly_without_contextual_relationships() {
    // The pin pair's pins are mapped too, and their occurrences have no
    // contextual shape representation at all.
    let mut text = replace_entity(
        &mapped_root(AP214),
        389,
        "#389 = SHAPE_REPRESENTATION('',(#11,#390,#394,#9104,#9105),#398);",
    );
    for id in [520, 526] {
        text = replace_entity(
            &text,
            id,
            &format!("#{id} = DRAUGHTING_MODEL('',(#11),#27);"),
        );
    }
    let text = append_entities(
        &text,
        "#9003 = REPRESENTATION_MAP(#11,#416);\n\
         #9104 = MAPPED_ITEM('',#9003,#390);\n#9105 = MAPPED_ITEM('',#9003,#394);",
    );
    check_nested_assembly(&text);
}

#[test]
fn a_component_both_mapped_and_transformed_is_refused() {
    // The plate keeps its transformed placement and is also mapped.
    let text = replace_entity(
        AP214,
        10,
        "#10 = SHAPE_REPRESENTATION('',(#11,#15,#19,#23,#9101),#27);",
    );
    let text = append_entities(
        &text,
        "#9001 = REPRESENTATION_MAP(#11,#40);\n#9101 = MAPPED_ITEM('',#9001,#15);",
    );
    let error = refuses_atomically(&text);
    assert!(
        error
            .to_string()
            .contains("1 mapped items place product definition #35 in #5, which has 0"),
        "{error}"
    );
}

#[test]
fn mapped_items_must_match_their_occurrences_one_to_one() {
    let text = replace_entity(
        &mapped_root(AP214),
        10,
        "#10 = SHAPE_REPRESENTATION('',(#11,#9101,#9102,#9103,#9104),#27);",
    );
    let text = append_entities(&text, "#9104 = MAPPED_ITEM('',#9001,#19);");
    let error = refuses_atomically(&text);
    assert!(
        error
            .to_string()
            .contains("2 mapped items place product definition #35 in #5, which has 1"),
        "{error}"
    );
}

/// The part with its ball moved out of the product shape into a
/// representation `#9200` that no product owns, mapped back in twice: at
/// (30, 0, 0), and turned 90° about Z at (0, 40, 0) through a second
/// representation `#9230` that maps `#9200` at (30, 0, 0) in turn.
fn part_with_mapped_ball() -> String {
    let text = replace_entity(
        PART,
        10,
        "#10 = SHAPE_REPRESENTATION('',(#11,#15,#9203,#9204),#357);",
    );
    append_entities(
        &text,
        "#9200 = SHAPE_REPRESENTATION('',(#11,#345),#357);\n\
         #9201 = REPRESENTATION_MAP(#11,#9200);\n\
         #9211 = CARTESIAN_POINT('',(30.,0.,0.));\n\
         #9210 = AXIS2_PLACEMENT_3D('',#9211,#13,#14);\n\
         #9221 = CARTESIAN_POINT('',(0.,40.,0.));\n\
         #9222 = DIRECTION('',(0.,1.,0.));\n\
         #9220 = AXIS2_PLACEMENT_3D('',#9221,#13,#9222);\n\
         #9203 = MAPPED_ITEM('',#9201,#9210);\n\
         #9230 = SHAPE_REPRESENTATION('',(#11,#9205),#357);\n\
         #9205 = MAPPED_ITEM('',#9201,#9210);\n\
         #9202 = REPRESENTATION_MAP(#11,#9230);\n\
         #9204 = MAPPED_ITEM('',#9202,#9220);",
    )
}

#[test]
fn mapped_body_geometry_is_placed_and_nested_maps_compose() {
    let mut topo = Topology::new();
    let reference = step::read_step_structure(PART, &mut topo).unwrap();
    let (_, ball) = volume_and_centre(&topo, reference.solids[1]);

    let mut topo = Topology::new();
    let result = step::read_step_structure(&part_with_mapped_ball(), &mut topo).unwrap();
    assert_eq!(node_names(&result), vec![("Bracket", None)]);
    assert_eq!(result.solid_nodes, vec![Some(0); 3]);
    assert_near(
        volume_and_centre(&topo, result.solids[0]).0,
        1000.0,
        "block volume",
    );
    // Turned 90° about Z: (x, y, z) -> (-y, x, z).
    let expected = [
        [ball[0] + 30.0, ball[1], ball[2]],
        [-ball[1], ball[0] + 30.0 + 40.0, ball[2]],
    ];
    for (&solid, centre) in result.solids[1..].iter().zip(expected) {
        let (volume, actual) = volume_and_centre(&topo, solid);
        assert_near(volume, 4.0 / 3.0 * PI * 64.0, "ball volume");
        for axis in 0..3 {
            assert_near(actual[axis], centre[axis], "ball centroid");
        }
        assert!(
            face_census(&topo, solid)
                .iter()
                .all(|kind| *kind == "sphere")
        );
    }
    assert_ne!(result.solids[1], result.solids[2]);
}

/// Solids come in the order their representation lists them, whatever their
/// entity numbers, and so do the bodies of its mapped items: a caller that
/// numbers the bodies of a file has nothing else to go by.
#[test]
fn solids_follow_the_order_their_representation_lists_them() {
    let ball = 4.0 / 3.0 * PI * 64.0;
    let volumes = |text: &str| -> Vec<f64> {
        let mut topo = Topology::new();
        let result = step::read_step_structure(text, &mut topo).unwrap();
        let solids = result.solids.iter();
        solids.map(|&s| volume_and_centre(&topo, s).0).collect()
    };
    let listing = |items: &str| {
        replace_entity(
            PART,
            10,
            &format!("#10 = SHAPE_REPRESENTATION('',({items}),#357);"),
        )
    };
    for (items, expected) in [
        ("#11,#15,#345", [1000.0, ball]),
        ("#11,#345,#15", [ball, 1000.0]),
        // Listed again, a solid is still one body, where it came first.
        ("#345,#15,#345", [ball, 1000.0]),
    ] {
        let read = volumes(&listing(items));
        assert_eq!(read.len(), 2, "{items}");
        for (actual, expected) in read.into_iter().zip(expected) {
            assert_near(actual, expected, items);
        }
    }

    // The fixture with mapped balls, its block between them.
    let text = part_with_mapped_ball();
    let swapped = replace_entity(
        &text,
        10,
        "#10 = SHAPE_REPRESENTATION('',(#11,#9204,#15,#9203),#357);",
    );
    let centres = |text: &str| -> Vec<[f64; 3]> {
        let mut topo = Topology::new();
        let result = step::read_step_structure(text, &mut topo).unwrap();
        let solids = result.solids.iter();
        solids.map(|&s| volume_and_centre(&topo, s).1).collect()
    };
    let (listed, turned) = (centres(&text), centres(&swapped));
    for (one, other) in [(0, 1), (1, 2), (2, 0)] {
        for axis in 0..3 {
            assert_near(turned[other][axis], listed[one][axis], "ball centroid");
        }
    }
}

#[test]
fn self_mapping_body_geometry_refuses_with_a_limit() {
    // `#9200` maps itself: expansion never ends without the depth limit.
    let text = replace_entity(
        &part_with_mapped_ball(),
        9200,
        "#9200 = SHAPE_REPRESENTATION('',(#11,#345,#9203),#357);",
    );
    match refuses_atomically(&text) {
        IoError::LimitExceeded { .. } => {}
        other => panic!("{other}"),
    }
}

/// A product's shape link whose `PRODUCT_DEFINITION_SHAPE` is gone refuses:
/// the link carries product geometry (here the block and the mapped balls),
/// so skipping it would read the representation's solids unowned and drop
/// the placed instances. Only a generator record's surface link may lose
/// its definition and be skipped (`step_boss_corner_record.rs`).
#[test]
fn a_product_shape_link_without_its_definition_refuses() {
    let shape = "#4 = PRODUCT_DEFINITION_SHAPE('','',#5);\n";
    let base = part_with_mapped_ball();
    assert!(base.contains(shape));
    let text = base.replacen(shape, "", 1);
    let error = refuses_atomically(&text);
    assert!(
        error
            .to_string()
            .contains("shape definition #3 has no shape"),
        "{error}"
    );
    let error = step::read_step_assembly(&text, &mut Topology::new()).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("expected PRODUCT_DEFINITION_SHAPE at #4"),
        "{error}"
    );
}

/// The part's shape link moved onto a representation of one bare B-spline
/// surface, related to the part's geometry `#10`, simple and complex.
fn part_linked_through_a_surface(surface: &str) -> String {
    let text = replace_entity(
        &part_with_mapped_ball(),
        3,
        "#3 = SHAPE_DEFINITION_REPRESENTATION(#4,#9300);",
    );
    append_entities(
        &text,
        &format!(
            "#9300 = SHAPE_REPRESENTATION('',(#9301),#357);\n\
             #9302 = SHAPE_REPRESENTATION_RELATIONSHIP('','',#9300,#10);\n\
             #9310 = CARTESIAN_POINT('',(0.,0.,50.));\n\
             #9311 = CARTESIAN_POINT('',(0.,1.,50.));\n\
             #9312 = CARTESIAN_POINT('',(1.,0.,50.));\n\
             #9313 = CARTESIAN_POINT('',(1.,1.,50.));\n\
             #9301 = {surface};"
        ),
    )
}

const SIMPLE_SURFACE: &str = "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#9310,#9311),(#9312,#9313)),\
     .UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)";
const COMPLEX_SURFACE: &str = "( BOUNDED_SURFACE() \
     B_SPLINE_SURFACE(1,1,((#9310,#9311),(#9312,#9313)),.UNSPECIFIED.,.F.,.F.,.F.) \
     B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) \
     GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(1.,1.))) \
     REPRESENTATION_ITEM('') SURFACE() )";

/// A product shape link whose representation holds one bare B-spline
/// surface still carries the product's geometry when a representation
/// relationship ties it to the solids, so losing its
/// `PRODUCT_DEFINITION_SHAPE` refuses: it is not a generator record's
/// surface link, which nothing else references.
#[test]
fn a_related_surface_link_without_its_definition_refuses() {
    for (label, surface) in [("simple", SIMPLE_SURFACE), ("complex", COMPLEX_SURFACE)] {
        let text = part_linked_through_a_surface(surface);
        let mut topo = Topology::new();
        let placed = step::read_step_structure(&text, &mut topo)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        assert_eq!(
            placed.solids.len(),
            3,
            "{label}: the relationship places all three"
        );
        assert_eq!(placed.solid_nodes, vec![Some(0); 3], "{label}");

        let shape = "#4 = PRODUCT_DEFINITION_SHAPE('','',#5);\n";
        assert!(text.contains(shape));
        let text = text.replacen(shape, "", 1);
        let error = refuses_atomically(&text);
        assert!(
            error
                .to_string()
                .contains("shape definition #3 has no shape"),
            "{label}: {error}"
        );
        let error = step::read_step_assembly(&text, &mut Topology::new()).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("expected PRODUCT_DEFINITION_SHAPE at #4"),
            "{label}: {error}"
        );
    }
}

/// The part's shape link with its `PRODUCT_DEFINITION_SHAPE` gone and its
/// representation reduced to one item, `#345 = {item}` (the block's solid
/// `#15` replaced by a point, so it is no body of its own).
fn part_with_one_unowned_item(item: &str) -> String {
    let text = replace_entity(PART, 10, "#10 = SHAPE_REPRESENTATION('',(#345),#357);");
    let text = replace_entity(&text, 15, "#15 = CARTESIAN_POINT('',(0.,0.,0.));");
    let text = replace_entity(&text, 345, &format!("#345 = {item};"));
    let shape = "#4 = PRODUCT_DEFINITION_SHAPE('','',#5);\n";
    assert!(text.contains(shape));
    append_entities(
        &text.replacen(shape, "", 1),
        "#9310 = CARTESIAN_POINT('',(0.,0.,50.));\n\
         #9311 = CARTESIAN_POINT('',(0.,1.,50.));\n\
         #9312 = CARTESIAN_POINT('',(1.,0.,50.));\n\
         #9313 = CARTESIAN_POINT('',(1.,1.,50.));",
    )
}

/// A dangling product shape link whose one item is a complex instance with
/// a B-spline surface partial is still product geometry when another
/// partial makes it a solid: only an item that is a B-spline surface and
/// nothing else marks a generator record's link, so this one refuses as
/// any product link without its definition does.
#[test]
fn a_dangling_link_to_a_surface_and_solid_item_refuses() {
    let mixed = "( BOUNDED_SURFACE() \
         B_SPLINE_SURFACE(1,1,((#9310,#9311),(#9312,#9313)),.UNSPECIFIED.,.F.,.F.,.F.) \
         B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) \
         GEOMETRIC_REPRESENTATION_ITEM() MANIFOLD_SOLID_BREP(#346) \
         REPRESENTATION_ITEM('') SOLID_MODEL() SURFACE() )";
    let text = part_with_one_unowned_item(mixed);
    let error = refuses_atomically(&text);
    assert!(
        error
            .to_string()
            .contains("shape definition #3 has no shape"),
        "{error}"
    );
    let error = step::read_step_assembly(&text, &mut Topology::new()).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("expected PRODUCT_DEFINITION_SHAPE at #4"),
        "{error}"
    );

    // The same link to a surface and nothing else is a record's link: the
    // structure reader skips it rather than refusing, and the assembly
    // reader gets past it to find no product left to place.
    let text = part_with_one_unowned_item(COMPLEX_SURFACE);
    step::read_step_structure(&text, &mut Topology::new()).unwrap();
    let error = step::read_step_assembly(&text, &mut Topology::new()).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("assembly requires exactly one root"),
        "{error}"
    );
}

/// An orphan record link (its definition `#10009298` gone) to a
/// representation `#10009300` of one B-spline surface in `#context`.
fn orphan_record_link(context: u64) -> String {
    format!(
        "#10009299 = SHAPE_DEFINITION_REPRESENTATION(#10009298,#10009300);\n\
         #10009300 = SHAPE_REPRESENTATION('',(#10009301),#{context});\n\
         #10009310 = CARTESIAN_POINT('',(0.,0.,50.));\n\
         #10009311 = CARTESIAN_POINT('',(0.,1.,50.));\n\
         #10009312 = CARTESIAN_POINT('',(1.,0.,50.));\n\
         #10009313 = CARTESIAN_POINT('',(1.,1.,50.));\n\
         #10009301 = B_SPLINE_SURFACE_WITH_KNOTS('',1,1,\
         ((#10009310,#10009311),(#10009312,#10009313)),.UNSPECIFIED.,.F.,.F.,.F.,\
         (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);"
    )
}

/// A Remus assembly of one box placed twice, which `read_step_assembly`
/// reads whole (the part fixture's two solids stop it at the part's own
/// link, before any orphan), and its geometric context.
fn box_pair() -> (String, u64) {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1., 2., 3.).unwrap();
    let mut assembly = Assembly::new("pair");
    assembly.add_root_component("left", solid, Mat4::identity());
    assembly.add_root_component("right", solid, Mat4::translation(5., 0., 0.));
    let text = step::write_step_assembly(&topo, &assembly).unwrap();
    let context = text
        .lines()
        .find(|line| line.contains("GEOMETRIC_REPRESENTATION_CONTEXT"))
        .and_then(|line| line.trim_start_matches('#').split(' ').next())
        .unwrap()
        .parse()
        .unwrap();
    (text, context)
}

/// What the structure reader places from `text`: its solids' product nodes.
fn structure_nodes(text: &str) -> Result<Vec<Option<usize>>, String> {
    step::read_step_structure(text, &mut Topology::new())
        .map(|read| read.solid_nodes)
        .map_err(|error| error.to_string())
}

/// What the assembly reader reads from `text`: solids and components.
fn assembly_counts(text: &str) -> Result<(usize, usize), String> {
    step::read_step_assembly(text, &mut Topology::new())
        .map(|read| (read.solids.len(), read.assembly.component_count()))
        .map_err(|error| error.to_string())
}

/// `base` (context `#context`) with an orphan record link and `extra`.
fn with_orphan(base: &str, context: u64, extra: &str) -> String {
    append_entities(base, &format!("{}\n{extra}", orphan_record_link(context)))
}

/// An orphan record link stays skippable when a label elsewhere spells its
/// representation's number: `#10009300` inside a string literal refers to
/// nothing, so it is no second use of the representation. Checked through
/// the structure reader on the part and the assembly reader on a box pair.
#[test]
fn a_label_spelling_an_orphan_representation_is_no_reference() {
    let label = "#10009314 = PRODUCT_CATEGORY('#10009300','');";
    let part = structure_nodes(PART).unwrap();
    for extra in ["", label] {
        assert_eq!(
            structure_nodes(&with_orphan(PART, 357, extra)),
            Ok(part.clone()),
            "{extra}"
        );
    }
    let (pair, context) = box_pair();
    assert_eq!(assembly_counts(&pair), Ok((1, 2)));
    for extra in ["", label] {
        assert_eq!(
            assembly_counts(&with_orphan(&pair, context, extra)),
            Ok((1, 2)),
            "{extra}"
        );
    }
}

/// The reverse-reference scan reads URI tokens (`<...>`) as the statement
/// parser does, as opaque: a quote inside one opens no string, so a real
/// reference after it still makes an orphan record link's representation
/// used, and the link refuses; and a fragment that spells the
/// representation's number names no entity, so the orphan link is still
/// skipped. Both product readers.
#[test]
fn a_uri_token_neither_hides_nor_invents_a_reference() {
    let hidden = "#10009314 = !VENDOR(<urn:x'>,#10009300);";
    let invented = "#10009314 = !VENDOR(<urn:x#10009300>);";
    let (pair, context) = box_pair();

    let error = refuses_atomically(&with_orphan(PART, 357, hidden));
    assert!(
        error
            .to_string()
            .contains("shape definition #10009299 has no shape"),
        "{error}"
    );
    let error = assembly_counts(&with_orphan(&pair, context, hidden)).unwrap_err();
    assert!(
        error.contains("expected PRODUCT_DEFINITION_SHAPE at #10009298"),
        "{error}"
    );

    assert_eq!(
        structure_nodes(&with_orphan(PART, 357, invented)),
        Ok(structure_nodes(PART).unwrap())
    );
    assert_eq!(
        assembly_counts(&with_orphan(&pair, context, invented)),
        Ok((1, 2))
    );
}

#[test]
fn a_mapped_representation_shares_its_linked_group() {
    // The ball map now names an empty representation linked to the ball's:
    // both share one frame, so the map places the ball exactly as before.
    let text = part_with_mapped_ball().replace(
        "#9201 = REPRESENTATION_MAP(#11,#9200);",
        "#9201 = REPRESENTATION_MAP(#11,#9250);\n\
         #9250 = SHAPE_REPRESENTATION('',(#11),#357);\n\
         #9251 = SHAPE_REPRESENTATION_RELATIONSHIP('','',#9250,#9200);",
    );
    let mut reference = Topology::new();
    let expected = step::read_step_structure(&part_with_mapped_ball(), &mut reference).unwrap();
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(result.solid_nodes, expected.solid_nodes);
    for (&solid, &reference_solid) in result.solids.iter().zip(&expected.solids) {
        let (volume, centre) = volume_and_centre(&topo, solid);
        let (expected_volume, expected_centre) = volume_and_centre(&reference, reference_solid);
        assert_near(volume, expected_volume, "volume");
        for axis in 0..3 {
            assert_near(centre[axis], expected_centre[axis], "centroid");
        }
    }
}

#[test]
fn wide_self_mapping_refuses_on_the_map_budget_before_the_depth_limit() {
    // `#9200` maps itself first, then 100 sibling maps: every level pushes
    // 101 maps. Charged as they are pushed, the map budget refuses long
    // before the depth limit would.
    let siblings: Vec<String> = (0..100).map(|i| format!("#{}", 9400 + i)).collect();
    let mut text = replace_entity(
        &part_with_mapped_ball(),
        9200,
        &format!(
            "#9200 = SHAPE_REPRESENTATION('',(#11,#345,#9203,{}),#357);",
            siblings.join(",")
        ),
    );
    let lines = siblings.iter().fold(String::new(), |mut lines, id| {
        lines.push_str(id);
        lines.push_str(" = MAPPED_ITEM('',#9201,#9210);\n");
        lines
    });
    text = append_entities(&text, &lines);
    let mut topo = Topology::new();
    let limits = ImportLimits {
        max_model_entities: 5_000,
        ..ImportLimits::default()
    };
    match step::read_step_structure_with_limits(&text, &mut topo, limits).unwrap_err() {
        IoError::LimitExceeded { resource, .. } => {
            assert_eq!(resource, "expanded STEP mapped items");
        }
        other => panic!("{other}"),
    }
    assert_eq!(topo.num_solids(), 0);
}

#[test]
fn a_contextual_representation_of_another_relationship_keeps_its_link() {
    // The part's solids move to a B-Rep representation joined to the
    // product's placement-only representation by the one relationship a
    // contextual representation of a (non-assembly) definition relationship
    // names. That relationship still links the frames: the solids stay on
    // the product.
    let text = replace_entity(PART, 10, "#10 = SHAPE_REPRESENTATION('',(#11),#357);");
    let text = append_entities(
        &text,
        "#9300 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15,#345),#357);\n\
         #9301 = SHAPE_REPRESENTATION_RELATIONSHIP('','',#10,#9300);\n\
         #9304 = PRODUCT_DEFINITION_RELATIONSHIP('','','',#5,#5);\n\
         #9303 = PRODUCT_DEFINITION_SHAPE('','',#9304);\n\
         #9302 = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9301,#9303);",
    );
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(node_names(&result), vec![("Bracket", None)]);
    assert_eq!(result.solid_nodes, vec![Some(0), Some(0)]);
}

#[test]
fn a_shape_listed_map_of_a_non_representation_is_refused() {
    // Silently reading it as empty would drop the geometry it was meant
    // to place.
    let text = replace_entity(
        PART,
        10,
        "#10 = SHAPE_REPRESENTATION('',(#11,#15,#345,#9203),#357);",
    );
    let text = append_entities(
        &text,
        "#9201 = REPRESENTATION_MAP(#11,#12);\n#9203 = MAPPED_ITEM('',#9201,#11);",
    );
    let error = refuses_atomically(&text);
    assert!(
        error
            .to_string()
            .contains("mapped item #9203 maps #12, which is not a shape representation"),
        "{error}"
    );
}

#[test]
fn a_shape_listed_map_of_an_unread_representation_type_is_refused() {
    // A complex instance has no item list this reader reads, so its solids
    // would never be placed: the map is refused.
    let text = part_with_mapped_ball().replace(
        "#9200 = SHAPE_REPRESENTATION('',(#11,#345),#357);",
        "#9200 = ( REPRESENTATION('',(#11,#345),#357) SHAPE_REPRESENTATION() );",
    );
    let error = refuses_atomically(&text);
    assert!(
        error
            .to_string()
            .contains("maps #9200, which is not a shape representation"),
        "{error}"
    );
    // A shape representation type the body reader does not read: its items
    // are listed, and the solid it alone holds is refused by the body reader
    // rather than dropped.
    let text = part_with_mapped_ball().replace(
        "#9200 = SHAPE_REPRESENTATION('',(#11,#345),#357);",
        "#9200 = UNKNOWN_SOLID_SHAPE_REPRESENTATION('',(#11,#345),#357);",
    );
    let error = refuses_atomically(&text);
    assert!(
        error.to_string().contains("#345 is not an item of"),
        "{error}"
    );
}

#[test]
fn a_map_of_an_elementary_brep_representation_places_its_solid() {
    // Review of #2224: an `ELEMENTARY_BREP_SHAPE_REPRESENTATION` is a shape
    // representation whose items this reader lists; mapping it places the
    // ball exactly as mapping a plain `SHAPE_REPRESENTATION` does. An
    // advanced B-Rep representation of the same ball gives the body reader
    // its tolerance context in both files.
    let advanced = "#9240 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#345),#357);";
    let plain = append_entities(&part_with_mapped_ball(), advanced);
    let text = plain.replace(
        "#9200 = SHAPE_REPRESENTATION('',(#11,#345),#357);",
        "#9200 = ELEMENTARY_BREP_SHAPE_REPRESENTATION('',(#11,#345),#357);",
    );
    assert_ne!(text, plain);
    let mut reference = Topology::new();
    let expected = step::read_step_structure(&plain, &mut reference).unwrap();
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(result.solid_nodes, expected.solid_nodes);
    assert_eq!(result.solids.len(), 3);
    for (&solid, &want) in result.solids.iter().zip(&expected.solids) {
        let (volume, centre) = volume_and_centre(&topo, solid);
        let (want_volume, want_centre) = volume_and_centre(&reference, want);
        assert_near(volume, want_volume, "volume");
        for axis in 0..3 {
            assert_near(centre[axis], want_centre[axis], "centre");
        }
    }
}

#[test]
fn many_maps_of_one_large_representation_are_read_in_linear_work() {
    // 20 000 maps listed in the product's shape all name one representation
    // of 20 000 items (and no solids). Its item list is read once per linked
    // group, never once per map. Measured locally: 0.1 s linear, 12.8 s
    // when every map re-parsed the list, so 3 s leaves wide margin.
    const COUNT: usize = 20_000;
    let maps: Vec<String> = (0..COUNT).map(|i| format!("#{}", 100_000 + i)).collect();
    let text = replace_entity(
        PART,
        10,
        &format!(
            "#10 = SHAPE_REPRESENTATION('',(#11,#15,#345,{}),#357);",
            maps.join(",")
        ),
    );
    let mut lines = format!(
        "#9500 = SHAPE_REPRESENTATION('',({}),#357);\n#9501 = REPRESENTATION_MAP(#11,#9500);\n",
        vec!["#11"; COUNT].join(",")
    );
    for id in &maps {
        lines.push_str(id);
        lines.push_str(" = MAPPED_ITEM('',#9501,#11);\n");
    }
    let text = append_entities(&text, &lines);
    let started = std::time::Instant::now();
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(result.solid_nodes, vec![Some(0), Some(0)]);
    assert!(
        started.elapsed() < std::time::Duration::from_secs(3),
        "{:?}",
        started.elapsed()
    );
}

#[test]
fn many_maps_of_one_long_type_token_are_checked_in_constant_work_each() {
    // Review of #2224: 20 000 maps name one representation whose type token
    // is a million bytes long. Each map checks the target's type by its
    // suffix alone; copying the token per map would touch 20 GB. Measured
    // locally: 0.1 s, and 12.9 s with the copy.
    const COUNT: usize = 20_000;
    let kind = format!("{}_SHAPE_REPRESENTATION", "X".repeat(1_000_000));
    let maps: Vec<String> = (0..COUNT).map(|i| format!("#{}", 100_000 + i)).collect();
    let text = replace_entity(
        PART,
        10,
        &format!(
            "#10 = SHAPE_REPRESENTATION('',(#11,#15,#345,{}),#357);",
            maps.join(",")
        ),
    );
    let mut lines =
        format!("#9500 = {kind}('',(#11),#357);\n#9501 = REPRESENTATION_MAP(#11,#9500);\n");
    for id in &maps {
        lines.push_str(id);
        lines.push_str(" = MAPPED_ITEM('',#9501,#11);\n");
    }
    let text = append_entities(&text, &lines);
    let started = std::time::Instant::now();
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(result.solid_nodes, vec![Some(0), Some(0)]);
    assert!(
        started.elapsed() < std::time::Duration::from_secs(3),
        "{:?}",
        started.elapsed()
    );
}

#[test]
fn reversed_transformation_items_and_relationship_order_place_identically() {
    let mut topo = Topology::new();
    let reference = step::read_step_structure(AP214, &mut topo).unwrap();
    let reference: Vec<_> = reference
        .solids
        .iter()
        .map(|&solid| volume_and_centre(&topo, solid))
        .collect();
    // Historical item order on the second pin pair's transformation, and
    // parent-then-child relationship order on the first pin's.
    let reversed = replace_entity(
        AP214,
        533,
        "#533 = ITEM_DEFINED_TRANSFORMATION('','',#23,#11);",
    );
    let swapped = entity_text(&reversed, 521).replacen("#416,#389", "#389,#416", 1);
    let text = replace_entity(&reversed, 521, &swapped);
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    for (&solid, (volume, centre)) in result.solids.iter().zip(reference) {
        let (actual_volume, actual_centre) = volume_and_centre(&topo, solid);
        assert_near(actual_volume, volume, "volume");
        for axis in 0..3 {
            assert_near(actual_centre[axis], centre[axis], "centroid");
        }
    }
}

#[test]
fn presentation_problems_never_refuse_the_geometry() {
    // A second, different plain style on the plate is a conflict: the
    // plate stays uncoloured. An out-of-range pin colour is refused and
    // counted. A style on the plate's shell is not applied.
    let mut text = append_entities(
        AP214,
        "#9010 = COLOUR_RGB('',0.1,0.2,0.3);\n\
         #9011 = FILL_AREA_STYLE_COLOUR('',#9010);\n\
         #9012 = FILL_AREA_STYLE('',(#9011));\n\
         #9013 = SURFACE_STYLE_FILL_AREA(#9012);\n\
         #9014 = SURFACE_SIDE_STYLE('',(#9013));\n\
         #9015 = SURFACE_STYLE_USAGE(.BOTH.,#9014);\n\
         #9016 = PRESENTATION_STYLE_ASSIGNMENT((#9015));\n\
         #9017 = STYLED_ITEM('',(#9016),#41);\n\
         #9018 = STYLED_ITEM('',(#9016),#42);",
    );
    text = replace_entity(
        &text,
        544,
        "#544 = COLOUR_RGB('',1.5,0.735356983052,0.349190215138);",
    );
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(result.solids.len(), 5);
    assert!(
        result
            .solids
            .iter()
            .all(|&solid| colour(&topo, solid).is_none())
    );
    assert_eq!(result.presentation.conflicting_styles, 1);
    assert_eq!(result.presentation.invalid_colours, 1);
    assert_eq!(result.presentation.unapplied_styles, 1);
    assert_eq!(result.presentation.solid_colours, 0);
}

#[test]
fn predefined_colours_resolve() {
    let text = replace_entity(PART, 371, "#371 = DRAUGHTING_PRE_DEFINED_COLOUR('blue');");
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_colour(colour(&topo, result.solids[0]), (0.0, 0.0, 1.0));
}

#[test]
fn solids_no_product_reaches_are_kept_outside_every_node() {
    // Without its shape definition the product holds nothing; its solids
    // still import, outside the tree.
    let text = replace_entity(PART, 3, "#3 = DRAUGHTING_MODEL('',(#11),#357);");
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(result.solid_nodes, vec![None, None]);
    assert_eq!(result.solids.len(), 2);
}

#[test]
fn native_assembly_writer_round_trips_through_the_structure_reader() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1., 2., 3.).unwrap();
    let mut assembly = Assembly::new("bench");
    let left = assembly.add_root_component("left", solid, Mat4::translation(10., 0., 0.));
    assembly
        .add_child_component(left, "nested", solid, Mat4::translation(0., 5., 0.))
        .unwrap();
    assembly.add_root_component("right", solid, Mat4::translation(-10., 0., 0.));
    let text = step::write_step_assembly(&topo, &assembly).unwrap();
    let mut restored = Topology::new();
    let result = step::read_step_structure(&text, &mut restored).unwrap();
    assert_eq!(result.solids.len(), 3);
    let centres: Vec<_> = result
        .solids
        .iter()
        .map(|&solid| volume_and_centre(&restored, solid).1)
        .collect();
    let mut expected = vec![[10.5, 1.0, 1.5], [10.5, 6.0, 1.5], [-9.5, 1.0, 1.5]];
    let mut actual = centres;
    let key = |c: &[f64; 3]| (c[0] * 1e6).round() as i64 * 1_000_000 + (c[1] * 1e3).round() as i64;
    actual.sort_by_key(key);
    expected.sort_by_key(key);
    for (a, e) in actual.iter().zip(&expected) {
        for axis in 0..3 {
            assert_near(a[axis], e[axis], "centroid");
        }
    }
    assert_eq!(result.nodes[0].name, "bench");
    assert!(result.nodes.iter().any(|node| node.name == "nested"));
}

#[test]
fn an_empty_budget_refuses_before_building() {
    let limits = ImportLimits {
        max_input_bytes: 100,
        ..ImportLimits::default()
    };
    let mut topo = Topology::new();
    assert!(matches!(
        step::read_step_structure_with_limits(AP214, &mut topo, limits),
        Err(IoError::LimitExceeded { .. })
    ));
    assert_eq!(topo.num_solids(), 0);
}

#[test]
fn an_untyped_length_conversion_factor_reads_in_every_reader() {
    // `LENGTH_MEASURE_WITH_UNIT(25.4,#31)` states its factor as a bare real.
    // The flat reader refused it before; both readers now read 1 in as 25.4 mm.
    assert!(PART_INCH.contains("LENGTH_MEASURE_WITH_UNIT(25.4,#"));
    let mut topo = Topology::new();
    let solids = step::read_step(PART_INCH, &mut topo).unwrap();
    assert_eq!(solids.len(), 2);
    assert_near(
        volume_and_centre(&topo, solids[0]).0,
        1000.0,
        "block volume",
    );
    // A plain MEASURE_WITH_UNIT still needs the typed parameter.
    let untyped = PART_INCH.replacen(
        "LENGTH_MEASURE_WITH_UNIT(25.4,#",
        "MEASURE_WITH_UNIT(25.4,#",
        1,
    );
    assert!(step::read_step(&untyped, &mut Topology::new()).is_err());
}

#[test]
fn shared_geometry_free_definitions_do_not_explode_the_reachability_check() {
    // Forty geometry-free products, each using the next twice without a
    // placement, beside a part with real geometry: 2^40 paths. The graph is
    // walked once, and expansion stops at the occurrence budget.
    let mut extra = String::new();
    let base = 9000;
    for level in 0..41u64 {
        let id = base + level * 10;
        let _ = std::fmt::Write::write_fmt(
            &mut extra,
            format_args!(
                "#{} = PRODUCT('L{level}','L{level}','',(#8));\n#{} = PRODUCT_DEFINITION_FORMATION('','',#{});\n#{} = PRODUCT_DEFINITION('design','',#{},#9);\n",
                id,
                id + 1,
                id,
                id + 2,
                id + 1
            ),
        );
        if level > 0 {
            let parent = base + (level - 1) * 10 + 2;
            for copy in 0..2 {
                let _ = std::fmt::Write::write_fmt(
                    &mut extra,
                    format_args!(
                        "#{} = NEXT_ASSEMBLY_USAGE_OCCURRENCE('{copy}','','',#{parent},#{},$);\n",
                        id + 3 + copy,
                        id + 2
                    ),
                );
            }
        }
    }
    let text = append_entities(PART, &extra);
    let limits = ImportLimits {
        max_model_entities: 20_000,
        ..ImportLimits::default()
    };
    let started = std::time::Instant::now();
    let error =
        step::read_step_structure_with_limits(&text, &mut Topology::new(), limits).unwrap_err();
    assert!(matches!(error, IoError::LimitExceeded { .. }), "{error}");
    assert!(started.elapsed() < std::time::Duration::from_secs(20));
}

#[test]
fn occurrence_copies_are_charged_against_the_model_budget() {
    // Two hundred more placements of the plate in the root: each costs four
    // entities to state but a whole plate (26 faces, edges and vertices) to
    // copy. A budget the file's entities fit refuses the copies by name.
    let mut extra = String::new();
    for copy in 0..200u64 {
        let id = 9000 + copy * 4;
        let _ = std::fmt::Write::write_fmt(
            &mut extra,
            format_args!(
                "#{a} = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{b},#{c});
                 #{b} = ( REPRESENTATION_RELATIONSHIP('','',#40,#10) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#378) SHAPE_REPRESENTATION_RELATIONSHIP() );
                 #{c} = PRODUCT_DEFINITION_SHAPE('','',#{d});
                 #{d} = NEXT_ASSEMBLY_USAGE_OCCURRENCE('x{copy}','','',#5,#35,$);
",
                a = id,
                b = id + 1,
                c = id + 2,
                d = id + 3
            ),
        );
    }
    let text = append_entities(AP214, &extra);
    let mut topo = Topology::new();
    assert_eq!(
        step::read_step_structure(&text, &mut topo)
            .unwrap()
            .solids
            .len(),
        205
    );
    let limits = ImportLimits {
        max_model_entities: 3_000,
        ..ImportLimits::default()
    };
    match step::read_step_structure_with_limits(&text, &mut Topology::new(), limits) {
        Err(IoError::LimitExceeded { resource, .. }) => {
            assert_eq!(resource, "STEP occurrence copy entities");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_style_chain_that_repeats_its_references_is_resolved_once() {
    // Each level lists the next one 300 times: 300^4 paths, one colour.
    let repeat = |id: u64| vec![format!("#{id}"); 300].join(",");
    let extra = format!(
        "#9100 = COLOUR_RGB('',0.1,0.2,0.3);\n\
         #9101 = FILL_AREA_STYLE_COLOUR('',#9100);\n\
         #9102 = FILL_AREA_STYLE('',({}));\n\
         #9103 = SURFACE_STYLE_FILL_AREA(#9102);\n\
         #9104 = SURFACE_SIDE_STYLE('',({}));\n\
         #9105 = SURFACE_STYLE_USAGE(.BOTH.,#9104);\n\
         #9106 = PRESENTATION_STYLE_ASSIGNMENT(({}));\n\
         #9107 = STYLED_ITEM('',({}),#345);",
        repeat(9101),
        repeat(9103),
        repeat(9105),
        repeat(9106)
    );
    let text = append_entities(PART, &extra);
    let started = std::time::Instant::now();
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert!(started.elapsed() < std::time::Duration::from_secs(20));
    assert_colour(colour(&topo, result.solids[1]), (0.1, 0.2, 0.3));
}

#[test]
fn shared_style_entities_are_parsed_once_however_many_chains_share_them() {
    // Two thousand distinct chains all share one FILL_AREA_STYLE_COLOUR whose
    // name is 200 KB: it is parsed once, not once per chain.
    let name = "x".repeat(200_000);
    let mut extra = format!(
        "#20000 = COLOUR_RGB('',0.1,0.2,0.3);\n#20001 = FILL_AREA_STYLE_COLOUR('{name}',#20000);\n"
    );
    let mut assignments = Vec::new();
    for chain in 0..2_000u64 {
        let id = 30_000 + chain * 5;
        let _ = std::fmt::Write::write_fmt(
            &mut extra,
            format_args!(
                "#{a} = FILL_AREA_STYLE('',(#20001));\n#{b} = SURFACE_STYLE_FILL_AREA(#{a});\n#{c} = SURFACE_SIDE_STYLE('',(#{b}));\n#{d} = SURFACE_STYLE_USAGE(.BOTH.,#{c});\n#{e} = PRESENTATION_STYLE_ASSIGNMENT((#{d}));\n",
                a = id,
                b = id + 1,
                c = id + 2,
                d = id + 3,
                e = id + 4
            ),
        );
        assignments.push(format!("#{}", id + 4));
    }
    let _ = std::fmt::Write::write_fmt(
        &mut extra,
        format_args!("#40000 = STYLED_ITEM('',({}),#345);", assignments.join(",")),
    );
    let text = append_entities(PART, &extra);
    let started = std::time::Instant::now();
    let mut topo = Topology::new();
    let result = step::read_step_structure(&text, &mut topo).unwrap();
    assert!(started.elapsed() < std::time::Duration::from_secs(20));
    assert_colour(colour(&topo, result.solids[1]), (0.1, 0.2, 0.3));
}
