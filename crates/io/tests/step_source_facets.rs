//! Native source-facet import, independent of the diagnostic-only readers.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::panic)]

use remus_io::{
    ImportLimits, IoError,
    step::{StepImportDiagnostic, read_step_source_facets, read_step_with_report, write_step},
};
use remus_operations::{
    measure::{solid_surface_area, solid_volume},
    primitives::make_box,
    validate::validate_solid,
};
use remus_topology::{SolidId, Topology};
use std::collections::HashMap;

const COORDS: &str = "(0.,0.,0.),(2.,0.,0.),(0.,3.,0.),(0.,0.,4.)";
const TRIS: &str = "(1,3,2),(1,2,4),(2,3,4),(1,4,3)";
fn file() -> String {
    format!("ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('tet','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('',''));
#3=COORDINATES_LIST('a, (b) '' #1',4,({COORDS}));
#4=TRIANGULATED_FACE('',#3,0,(),$,(),({TRIS}));
#5=TESSELLATED_SOLID('',(#4),$);
#6=TESSELLATED_SHAPE_REPRESENTATION('',(#5),#2);
ENDSEC;
END-ISO-10303-21;")
}

fn extra(data: &str) -> String {
    file().replace("ENDSEC;\nEND-", &format!("{data}\nENDSEC;\nEND-"))
}

fn verify(t: &Topology, s: SolidId, k: f64) {
    assert!(validate_solid(t, s).unwrap().is_valid());
    let area = solid_surface_area(t, s, 1e-7).unwrap();
    assert!((area - (13. + 61_f64.sqrt()) * k * k).abs() < 1e-10 * k * k);
    assert!((solid_volume(t, s, 1e-7).unwrap() - 4. * k.powi(3)).abs() < 1e-10 * k.powi(3));
}

#[test]
fn opt_in_only_and_step_round_trip() {
    let mut t = Topology::new();
    let input = file();
    let old = read_step_with_report(&input, &mut t).unwrap();
    assert!(old.solids().is_empty());
    assert!(matches!(
        old.diagnostics(),
        [StepImportDiagnostic::TessellatedBodiesOnly {
            tessellated_entity: 5,
            tessellated_body_count: 1
        }]
    ));
    for _ in 0..2 {
        let result = read_step_source_facets(&input, &mut t, ImportLimits::default()).unwrap();
        assert_eq!(
            (result.representation, result.body, result.faces.len()),
            (6, 5, 4)
        );
        assert!((result.area - 13. - 61_f64.sqrt()).abs() < 1e-12);
        assert!((result.volume - 4.).abs() < 1e-12);
        let mut uses = HashMap::new();
        for f in &result.faces {
            assert_eq!((f.source_face, f.surface), (4, None));
            let edges = t.face_oriented_edges(f.face).unwrap();
            assert_eq!(edges.len(), 3);
            for e in edges {
                let counts = uses.entry(e.edge()).or_insert([0, 0]);
                counts[usize::from(e.is_forward())] += 1;
            }
        }
        assert_eq!(uses.len(), 6);
        assert!(uses.values().all(|counts| *counts == [1, 1]));
        verify(&t, result.solid, 1.);
        let out = write_step(&t, &[result.solid]).unwrap();
        let mut fresh = Topology::new();
        let round = read_step_with_report(&out, &mut fresh).unwrap();
        assert_eq!(round.solids().len(), 1);
        verify(&fresh, round.solids()[0], 1.);
    }
}

#[test]
fn strips_spend_connector_parity_and_fans_use_local_indices() {
    let input = extra(
        "#7=PLANE('',#8);#8=AXIS2_PLACEMENT_3D('',#9,$,$);#9=CARTESIAN_POINT('',(0.,0.,0.));",
    )
    .replace("TESSELLATED_SOLID", "Tessellated_Shell")
    .replace(".MILLI.", "$")
    .replace(
        &format!("TRIANGULATED_FACE('',#3,0,(),$,(),({TRIS}))"),
        "COMPLEX_TRIANGULATED_FACE('',#3,4,((0.,0.,1.)),#7,(2,4,1,3),((1,1,2),(3,3,3,4,1,2)),((3,1,2,4)))",
    );
    let mut t = Topology::new();
    let result = read_step_source_facets(&input, &mut t, ImportLimits::default()).unwrap();
    assert!(result.faces.iter().all(|f| f.surface == Some(7)));
    assert_eq!(result.repeated_strip_entries, 3);
    verify(&t, result.solid, 1000.);
    for bad in ["(3,3,4,1,2)", "(3,4,1,0)", "(3,4,1)"] {
        refuse(&input.replace("(3,3,3,4,1,2)", bad));
    }
    refuse(&input.replace("(3,1,2,4)", "(3,1,1,2,4)"));
}

#[test]
fn exact_shared_rows_and_indirect_triangle_indices() {
    let input = extra(
        "#7=COORDINATES_LIST('',4,((0.,0.,4.),(0.,3.,0.),(2.,0.,0.),(0.,0.,0.)));
        #8=TRIANGULATED_FACE('',#7,4,(),$,(4,3,2,1),((2,3,4),(1,4,3)));",
    )
    .replace(TRIS, "(1,3,2),(1,2,4)")
    .replace("(#4)", "(#4,#8)")
    .replace(".MILLI.", ".CENTI.");
    let mut t = Topology::new();
    let result = read_step_source_facets(&input, &mut t, ImportLimits::default()).unwrap();
    assert_eq!(t.num_vertices(), 4);
    assert_eq!(result.faces[3].source_face, 8);
    verify(&t, result.solid, 10.);
    refuse(&input.replace("(4,3,2,1)", "(4,3,2,5)"));
    refuse(&input.replace("#7,4,()", "#7,3,()"));
}

fn refuse(input: &str) {
    let mut t = Topology::new();
    let old = make_box(&mut t, 1., 2., 3.).unwrap();
    let before = write_step(&t, &[old]).unwrap();
    assert!(
        read_step_source_facets(input, &mut t, ImportLimits::default()).is_err(),
        "{input}"
    );
    assert_eq!(
        (
            t.num_solids(),
            t.num_faces(),
            t.num_edges(),
            t.num_vertices()
        ),
        (1, 6, 12, 8)
    );
    assert_eq!(before, write_step(&t, &[old]).unwrap());
}

#[test]
fn reject_bad_members_and_open_inward_or_folded_boundaries() {
    for (from, to) in [
        ("(1,3,2)", "(1,2,3)"),
        ("(1,3,2)", "(1,3,3)"),
        ("(1,3,2)", "(1,3,0)"),
        ("(1,3,2)", "(1,3,5)"),
        ("(1,3,2)", "(1,3,2,4)"),
        ("(1,3,2),", ""),
        ("(1,3,2)", "(1,3,2),(1,3,2)"),
        (TRIS, "(1,2,3),(1,4,2),(2,4,3),(1,3,4)"),
        ("(0.,0.,4.)", "(0.,0.,NaN)"),
        ("2.,0.", "1.E400,0."),
        ("2.,0.", "0.,0."),
        ("(0.,3.,0.)", "(1.,0.,0.)"),
        ("0.,0.,4.", "0.,0.,1.E-8"),
        ("',4,((", "',5,(("),
        ("#3,0,(),$", "#3,0,(),#99"),
        ("0,(),$,()", "4,((0.,0.,inf)),$,()"),
    ] {
        refuse(&file().replace(from, to));
    }
}

#[test]
fn strict_shape_ownership_and_units() {
    for data in [
        "#7=FACETED_BREP('',#8);",
        "#7=MANIFOLD_SOLID_BREP('',#8);",
        "#7=ADVANCED_FACE('',(),#9,.T.);",
        "#7=TESSELLATED_SOLID('',(#4),$);",
        "#7=TESSELLATED_SHELL('',(#4),$);",
        "#7=TESSELLATED_SHAPE_REPRESENTATION('',(#5),#2);",
        "#7=SHAPE_REPRESENTATION('',(#5),#99);",
        "#7=MAPPED_ITEM('',#8,#9);",
        "#7=REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('','',#6,#6,#8);",
        "#7=(REPOSITIONED_TESSELLATED_ITEM(#9) TESSELLATED_SHELL((#4),$));",
        "#7=TRIANGULATED_SURFACE_SET('',#3,0,(),(),((1,2,3)));",
        "#7=TESSELLATED_ANNOTATION_OCCURRENCE('',(),#5);",
        "#7=TESSELLATED_SOLID;",
        "ENDSEC; DATA; #8=TESSELLATED_SOLID('',(#4),$);",
    ] {
        refuse(&extra(data));
    }
    for (from, to) in [
        (".MILLI.", ".BOGUS."),
        (".METRE.", ".RADIAN."),
        ("(#1)", "(#99)"),
        ("(#1)", "(#1,#1)"),
        ("CONTEXT(3)", "CONTEXT(2)"),
        ("(#5)", "(#5,#5)"),
        ("(#4)", "(#4,#4)"),
        ("(#4),$", "(#4),#5"),
    ] {
        refuse(&file().replace(from, to));
    }
}

#[test]
fn annotation_fills_are_excluded_only_through_real_links() {
    let input = extra(
        "#7=COMPLEX_TRIANGULATED_SURFACE_SET('',#3,0,(),$,(),((1,2,3)),());
        #8=TESSELLATED_GEOMETRIC_SET('',(#7));#9=TESSELLATED_ANNOTATION_OCCURRENCE('note',(),#8);",
    );
    let mut t = Topology::new();
    let result = read_step_source_facets(&input, &mut t, ImportLimits::default()).unwrap();
    verify(&t, result.solid, 1.);
    refuse(&input.replace("'note',(),#8", "'note #8',(),#7"));
    refuse(&input.replace("(#5)", "(#5,#8)"));
}

#[test]
fn byte_entity_and_generated_arena_limits() {
    let input = file();
    for (max_input_bytes, max_model_entities) in
        [(input.len() - 1, 100), (input.len(), 5), (input.len(), 41)]
    {
        let mut t = Topology::new();
        let limits = ImportLimits {
            max_input_bytes,
            max_model_entities,
            ..ImportLimits::default()
        };
        assert!(matches!(
            read_step_source_facets(&input, &mut t, limits),
            Err(IoError::LimitExceeded { .. })
        ));
        assert_eq!(t.num_vertices(), 0);
    }
}

#[test]
fn closed_edge_pairs_do_not_prove_an_embedded_manifold() {
    for (count, extra_points, triangles, reason) in [
        (
            7,
            "(-2.,0.,0.),(0.,-3.,0.),(0.,0.,-4.)",
            format!("{TRIS},(1,5,6),(1,7,5),(5,7,6),(1,6,7)"),
            "disconnected vertex fan",
        ),
        (
            8,
            "(10.,0.,0.),(12.,0.,0.),(10.,3.,0.),(10.,0.,4.)",
            format!("{TRIS},(5,7,6),(5,6,8),(6,7,8),(5,8,7)"),
            "disconnected shell",
        ),
        // A triangular bipyramid whose lower apex has passed through the
        // upper side. Edge uses still pair and signed volume stays positive.
        (
            5,
            "(2.,2.,1.)",
            "(1,5,2),(2,5,3),(3,5,1),(1,2,4),(2,3,4),(1,4,3)".into(),
            "intersecting triangles",
        ),
        (
            5,
            "(1.,0.,1.)",
            "(1,5,2),(2,5,3),(3,5,1),(1,2,4),(2,3,4),(1,4,3)".into(),
            "intersecting triangles",
        ),
    ] {
        let input = file()
            .replace("',4,((", &format!("',{count},(("))
            .replace(COORDS, &format!("{COORDS},{extra_points}"))
            .replace(TRIS, &triangles);
        let error = read_step_source_facets(&input, &mut Topology::new(), ImportLimits::default())
            .unwrap_err();
        assert!(error.to_string().contains(reason), "{error}");
    }
}

#[test]
fn supplemental_shell_requires_explicit_ownership() {
    let input = extra(
        "#7=PRODUCT_DEFINITION_SHAPE('','',#20);
        #8=SHAPE_DEFINITION_REPRESENTATION(#7,#6);
        #9=TRIANGULATED_FACE('',#3,0,(),$,(),((1,2,3)));
        #10=TESSELLATED_SHELL('',(#9),$);
        #11=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#10),#2);
        #12=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',#6,#11);
        #13=SHAPE_REPRESENTATION('',(#5),#2);
        #20=PRODUCT_DEFINITION('','',#21,#22);
        #21=PRODUCT_DEFINITION_FORMATION('','',#23);
        #22=PRODUCT_DEFINITION_CONTEXT('',#24,'');
        #23=PRODUCT('','','',(#25));#24=APPLICATION_CONTEXT('');
        #25=PRODUCT_CONTEXT('',#24,'');",
    );
    let mut t = Topology::new();
    let result = read_step_source_facets(&input, &mut t, ImportLimits::default()).unwrap();
    verify(&t, result.solid, 1.);
    refuse(&input.replace("#6,#11", "#13,#11"));
    refuse(&input.replace("(#9),$", "(#4),$"));
    refuse(&input.replace("#7,#6", "#7,#11"));
}

#[test]
fn translated_source_and_extreme_scales() {
    let mut topo = Topology::new();
    let shifted = file().replace(
        COORDS,
        "(1000000.,0.,0.),(1000002.,0.,0.),(1000000.,3.,0.),(1000000.,0.,4.)",
    );
    let source = read_step_source_facets(&shifted, &mut topo, ImportLimits::default()).unwrap();
    verify(&topo, source.solid, 1.);
    let large = file().replace(".MILLI.", ".KILO.");
    let source = read_step_source_facets(&large, &mut topo, ImportLimits::default()).unwrap();
    verify(&topo, source.solid, 1e6);
    refuse(&file().replace(".MILLI.", ".PICO."));
    refuse(&file().replace("2.,0.", "1.E-400,0."));
}

// Two rings in counterclockwise order as viewed from above.
fn prism(rings: &[[f64; 3]]) -> String {
    let n = rings.len() / 2;
    let coords = rings
        .iter()
        .map(|[x, y, z]| format!("({x:?},{y:?},{z:?})"))
        .collect::<Vec<_>>()
        .join(",");
    let mut facets = Vec::new();
    for i in 1..=n {
        let j = i % n + 1;
        facets.push([i, j, i + n]);
        facets.push([j, j + n, i + n]);
        if i > 1 && i < n {
            facets.push([1, j, i]);
            facets.push([n + 1, n + i, n + j]);
        }
    }
    let rows = facets
        .iter()
        .map(|[a, b, c]| format!("({a},{b},{c})"))
        .collect::<Vec<_>>()
        .join(",");
    file()
        .replace("',4,((", &format!("',{},((", rings.len()))
        .replace(COORDS, &coords)
        .replace(TRIS, &rows)
}

fn check_prism(rings: &[[f64; 3]], area: f64, volume: f64) {
    let mut topo = Topology::new();
    let report =
        read_step_source_facets(&prism(rings), &mut topo, ImportLimits::default()).unwrap();
    assert!(validate_solid(&topo, report.solid).unwrap().is_valid());
    assert!(
        (report.area - area).abs() <= 1e-11 * area,
        "{}",
        report.area
    );
    assert!(
        (report.volume - volume).abs() <= 1e-11 * volume,
        "{}",
        report.volume
    );
    assert_eq!(topo.num_vertices(), rings.len());
}

#[test]
fn cube_at_fractional_offsets() {
    for [x, y, z] in [
        [100.1, 200.3, -50.7],
        [1000.1, 2000.3, 777.7],
        [100_000.1, 30_000.3, 0.7],
    ] {
        let mut points = Vec::new();
        for h in [z, z + 1.] {
            points.extend([
                [x, y, h],
                [x + 1., y, h],
                [x + 1., y + 1., h],
                [x, y + 1., h],
            ]);
        }
        check_prism(&points, 6., 1.);
    }
}

#[test]
fn rotated_thin_plate() {
    let (s, c) = 1.1_f64.sin_cos();
    let mut points = Vec::new();
    for h in [0., 0.1] {
        for [x, y] in [[0., 0.], [2000., 0.], [2000., 1000.], [0., 1000.]] {
            let radial = x * s + y * c;
            points.push([x * c - y * s, radial * c - h * s, radial * s + h * c]);
        }
    }
    check_prism(&points, 4_000_600., 200_000.);
    // Reverse the cap diagonals by starting at the next corner.
    for ring in points.chunks_exact_mut(4) {
        ring.rotate_left(1);
    }
    check_prism(&points, 4_000_600., 200_000.);
}

#[test]
fn faceted_cylinder_away_from_the_origin() {
    for n in [8, 24, 64] {
        let mut points = Vec::new();
        let step = std::f64::consts::TAU / f64::from(n);
        for z in [777.7, 778.7] {
            for i in 0..n {
                let (s, c) = (f64::from(i) * step).sin_cos();
                points.push([1000.1 + 5. * c, 2000.3 + 5. * s, z]);
            }
        }
        let base = 12.5 * f64::from(n) * step.sin();
        let perimeter = 10. * f64::from(n) * (step / 2.).sin();
        check_prism(&points, 2. * base + perimeter, base);
    }
}

const PRODUCT: &str = "#20=PRODUCT_DEFINITION('','',#21,#22);
    #21=PRODUCT_DEFINITION_FORMATION('','',#23);
    #22=PRODUCT_DEFINITION_CONTEXT('',#24,'');
    #23=PRODUCT('','','',(#25));#24=APPLICATION_CONTEXT('');
    #25=PRODUCT_CONTEXT('',#24,'');";
const SHAPE: &str = "#7=PRODUCT_DEFINITION_SHAPE('','',#20);
    #8=SHAPE_DEFINITION_REPRESENTATION(#7,#6);";

#[test]
fn declared_product_requires_a_shape() {
    refuse(&extra(PRODUCT));
    refuse(&extra("#23=PRODUCT('','','',(#25));"));
    refuse(&extra("#21=PRODUCT_DEFINITION_FORMATION('','',#23);"));
}

#[test]
fn dangling_product_shape() {
    refuse(&extra(&SHAPE.replace("#20", "#999")));
}

#[test]
fn feature_is_not_the_owner_of_the_whole_shape() {
    refuse(&extra(&format!(
        "{PRODUCT}{}#30=SHAPE_ASPECT('','',#7,.T.);",
        SHAPE.replace("#20", "#30")
    )));
}

#[test]
fn definition_requires_formation_and_context() {
    refuse(&extra(&format!(
        "{SHAPE}#20=PRODUCT_DEFINITION('','',#998,#997);"
    )));
    let input = extra(&format!("{PRODUCT}{SHAPE}"));
    for (from, to) in [
        ("#21,#22", "#23,#22"),
        ("#21,#22", "#21,#24"),
        ("#21,#22", "#21,#999"),
        ("'',#23)", "'',#24)"),
        ("(#25)", "(#22)"),
        ("#24,''", "#999,''"),
    ] {
        refuse(&input.replace(from, to));
    }
    refuse(&extra(&format!(
        "{PRODUCT}{SHAPE}#30=PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('','',#23,.MADE.);"
    )));
}

#[test]
fn product_frame_and_feature_alias_share_the_same_owner() {
    let chain = PRODUCT.replace(
        "PRODUCT_DEFINITION_FORMATION('','',#23)",
        "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('','',#23,.MADE.)",
    );
    let input = extra(&format!(
        "{chain}{}#9=SHAPE_REPRESENTATION('',(#10),#2);
        #10=AXIS2_PLACEMENT_3D('',#11,$,$);#11=CARTESIAN_POINT('',(0.,0.,0.));
        #12=SHAPE_REPRESENTATION_RELATIONSHIP('','',#6,#9);
        #13=SHAPE_REPRESENTATION('',(#5),#2);
        #14=SHAPE_ASPECT('', '',#7,.T.);
        #15=PROPERTY_DEFINITION('','',#14);
        #16=SHAPE_DEFINITION_REPRESENTATION(#15,#13);
        #17=PRODUCT_RELATED_PRODUCT_CATEGORY('', $, (#23));",
        SHAPE.replace("#7,#6", "#7,#9")
    ));
    let mut topo = Topology::new();
    let source = read_step_source_facets(&input, &mut topo, ImportLimits::default()).unwrap();
    verify(&topo, source.solid, 1.);
    for (from, to) in [
        ("#7,.T.", "#20,.T."),
        ("#14);", "#20);"),
        ("#23,.MADE.", "#22,.MADE."),
        ("(#23)", "(#20)"),
        ("#6,#9", "#6,#13"),
    ] {
        refuse(&input.replace(from, to));
    }
    refuse(&extra("#7=SHAPE_REPRESENTATION('',(#5),#2);"));
}

/// Triangles that look inward, and a shell that lacks one and has every other
/// twice, are no solid to this reader.
#[test]
fn facets_used_the_wrong_way_or_twice_are_refused() {
    for triangles in [
        "(1,2,3),(1,4,2),(2,4,3),(1,3,4)",
        "(1,3,2),(1,2,4),(2,3,4),(1,3,2),(1,2,4),(2,3,4)",
        "(1,3,2),(1,2,4),(2,3,4),(1,4,3),(1,3,2),(1,2,4),(2,3,4),(1,4,3)",
        "(1,2,3),(1,2,4),(2,3,4),(1,4,3)",
    ] {
        let input = file().replace(TRIS, triangles);
        assert!(input.contains(triangles));
        let mut topo = Topology::new();
        let read = read_step_source_facets(&input, &mut topo, ImportLimits::default());
        assert!(read.is_err(), "{triangles}");
    }
}
