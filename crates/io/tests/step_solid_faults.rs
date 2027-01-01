//! What [`check_step_solids`] and [`repair_step_solids`] say of files that
//! count as closed edge by edge and are not what they state: loops out of
//! order, surfaces that are no faces, edges off their faces. The readers of
//! bodies read all of them as they always did.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod step_shape_support;

use std::f64::consts::PI;

use remus_io::step::{
    StepCheckOptions, StepRepairDoubt, StepRepairOptions, StepRepairRefusal, StepSolidCheck,
    StepSolidOutcome, StepUnreadable, check_step_solids, read_step_bodies, read_step_structure,
    read_step_with_report, repair_step_solids, write_step,
};
use remus_math::diagnostic::ToDiagnostic;
use remus_math::mat::Mat4;
use remus_math::vec::Vec3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere};
use remus_operations::tessellate::TriangleMesh;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;
use step_shape_support::{
    BOX, block, block_faces, edit, entities, list, listing, loose_polygons, poly_faces, refs,
    shift, statement, with_loop, with_more, without, wrapped,
};

fn check(text: &str) -> StepSolidCheck {
    let options = StepCheckOptions::default().with_exact_volumes();
    check_step_solids(text.as_bytes(), &options)
}

fn refusal(text: &str) -> StepRepairRefusal {
    repair_step_solids(text.as_bytes(), &StepRepairOptions::default())
        .expect_err("repaired")
        .refusal
}

fn doubts(text: &str) -> Vec<StepRepairDoubt> {
    let repair = repair_step_solids(text.as_bytes(), &StepRepairOptions::default()).unwrap();
    assert_eq!(repair.check.outcome, StepSolidOutcome::ClosedSolids);
    repair.report.doubts()
}

fn codes(check: &StepSolidCheck) -> Vec<String> {
    let code = |found: &remus_io::step::StepImportDiagnostic| found.diagnostic().code().to_string();
    check.diagnostics.iter().map(code).collect()
}

fn close(value: f64, expected: f64) -> bool {
    (value - expected).abs() <= expected.abs() * 1e-9
}

fn area(mesh: &TriangleMesh) -> f64 {
    let corners = |at: &[u32]| [0, 1, 2].map(|i| mesh.positions[at[i] as usize]);
    let triangles = mesh.indices.chunks_exact(3).map(corners);
    triangles
        .map(|[a, b, c]| (b - a).cross(c - a).length() / 2.0)
        .sum()
}

/// The area of every face, in file order.
fn areas(check: &StepSolidCheck) -> Vec<f64> {
    check
        .triangles
        .iter()
        .map(|face| area(&face.mesh))
        .collect()
}

fn why(check: &StepSolidCheck) -> &str {
    match &check.outcome {
        StepSolidOutcome::Unreadable(StepUnreadable::Contradictory { reason }) => reason,
        other => panic!("{other:?}"),
    }
}

/// The readers of bodies take `text` as they take `original`: nothing new is
/// refused or reported.
fn assert_read_alike(text: &str, original: &str) {
    let read = |text: &str| {
        let report = read_step_with_report(text, &mut Topology::new()).unwrap();
        let bodies = read_step_bodies(text, &mut Topology::new()).unwrap();
        let structure = read_step_structure(text, &mut Topology::new()).unwrap();
        let counts = [
            report.solids().len(),
            bodies.solids().len(),
            structure.solids.len(),
        ];
        (counts, format!("{:?}", report.diagnostics()))
    };
    let (read, original) = (read(text), read(original));
    assert_eq!(read, original);
    assert!(!read.1.contains("LoopReordered") && !read.1.contains("SurfacesNotRead"));
}

fn written(make: impl Fn(&mut Topology) -> SolidId) -> String {
    let mut topo = Topology::new();
    let solid = make(&mut topo);
    write_step(&topo, &[solid]).unwrap()
}

/// Every order of a list after its first member.
fn orders(edges: &[u64]) -> Vec<Vec<u64>> {
    fn rest(left: &[u64]) -> Vec<Vec<u64>> {
        if left.is_empty() {
            return vec![Vec::new()];
        }
        (0..left.len())
            .flat_map(|at| {
                let mut others = left.to_vec();
                let taken = others.remove(at);
                rest(&others).into_iter().map(move |mut order| {
                    order.insert(0, taken);
                    order
                })
            })
            .collect()
    }
    let mut orders = rest(&edges[1..]);
    for order in &mut orders {
        order.insert(0, edges[0]);
    }
    orders
}

/// Every loop of a block in every order its edges can be listed in: one is
/// the one stated, the other five say so, and all are the same block.
#[test]
fn edges_listed_out_of_order_are_read_in_order_and_reported() {
    let text = block();
    let whole = check(&text);
    assert_eq!([whole.reordered_loops, whole.diagnostics.len()], [0, 0]);
    for id in entities(&text, "EDGE_LOOP") {
        let edges = refs(&text, id);
        for order in orders(&edges) {
            let mixed = with_loop(&text, id, &order);
            let found = check(&mixed);
            assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{order:?}");
            assert!(close(found.volume_mm3, 960.0), "{}", found.volume_mm3);
            for (area, expected) in areas(&found).into_iter().zip(areas(&whole)) {
                assert!(close(area, expected), "{area} {expected}");
            }
            if order == edges {
                assert_eq!(found.reordered_loops, 0);
                continue;
            }
            assert_eq!(found.reordered_loops, 1);
            assert_eq!(codes(&found), ["step_loop_reordered"]);
            assert!(format!("{:?}", found.diagnostics).contains(&id.to_string()));
        }
    }
    // Every loop of the file the wrong way round.
    let mut backwards = text.clone();
    for id in entities(&text, "EDGE_LOOP") {
        let edges: Vec<u64> = refs(&text, id).into_iter().rev().collect();
        backwards = with_loop(&backwards, id, &edges);
    }
    let found = check(&backwards);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(found.reordered_loops, 6);
    assert!(close(found.volume_mm3, 960.0));
    assert_eq!(doubts(&backwards), [StepRepairDoubt::ReorderedLoops]);
    assert_eq!(doubts(&text), []);
}

/// The readers applications use say nothing new of such a file.
#[test]
fn the_readers_of_bodies_do_not_hold_loops_or_surfaces() {
    let text = block();
    let id = entities(&text, "EDGE_LOOP")[0];
    let mut edges = refs(&text, id);
    edges.swap(1, 2);
    assert_read_alike(&with_loop(&text, id, &edges), &text);
    let (surface, more) = (SURFACES[0].0, statements(SURFACES[0].1));
    assert_read_alike(&listing(&text, surface, &more), &text);
}

/// A hole of four edges, its loop out of order, within a face.
#[test]
fn an_inner_loop_is_held_too() {
    let text = written(|topo| {
        let block = make_box(topo, 20.0, 20.0, 10.0).unwrap();
        let tool = make_box(topo, 6.0, 8.0, 30.0).unwrap();
        transform_solid(topo, tool, &Mat4::translation(5.0, 5.0, -10.0)).unwrap();
        boolean(topo, BooleanOp::Cut, block, tool).unwrap()
    });
    let holed = entities(&text, "FACE_BOUND");
    assert!(!holed.is_empty());
    for bound in holed {
        let id = refs(&text, bound)[0];
        let mut edges = refs(&text, id);
        assert_eq!(edges.len(), 4);
        edges.swap(0, 3);
        let found = check(&with_loop(&text, id, &edges));
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!(found.reordered_loops, 1);
        assert!(close(found.volume_mm3, 4000.0 - 480.0));
        edges.remove(1);
        assert!(why(&check(&with_loop(&text, id, &edges))).contains(&format!("#{id}")));
    }
}

/// Closed edges, seams walked up and down, and walls that come to a tip or a
/// pole are loops like any other; out of order they have one order too.
#[test]
fn seams_closed_edges_tips_and_poles_are_in_order() {
    let bodies: [(String, f64); 4] = [
        (
            written(|topo| make_cylinder(topo, 3.0, 7.0).unwrap()),
            63.0 * PI,
        ),
        (
            written(|topo| make_cone(topo, 3.0, 0.0, 7.0).unwrap()),
            21.0 * PI,
        ),
        (
            written(|topo| make_cone(topo, 3.0, 1.0, 6.0).unwrap()),
            26.0 * PI,
        ),
        (
            written(|topo| make_sphere(topo, 3.0, 16).unwrap()),
            36.0 * PI,
        ),
    ];
    let mut with_seam = 0;
    for (text, volume) in bodies {
        let found = check(&text);
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!([found.reordered_loops, found.diagnostics.len()], [0, 0]);
        assert!(close(found.volume_mm3, volume), "{}", found.volume_mm3);
        for id in entities(&text, "EDGE_LOOP") {
            let edges = refs(&text, id);
            if edges.len() != 4 {
                continue;
            }
            with_seam += 1;
            for order in orders(&edges) {
                let found = check(&with_loop(&text, id, &order));
                assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{order:?}");
                assert_eq!(found.reordered_loops, usize::from(order != edges));
                assert!(close(found.volume_mm3, volume), "{}", found.volume_mm3);
            }
        }
    }
    assert!(with_seam >= 2, "{with_seam}");
    for text in [
        include_str!("data/pipe-tee.step"),
        include_str!("data/shapr3d_hammer_holder.step"),
        include_str!("data/Gentle-Gecko-W-Fillet.step"),
    ] {
        assert_eq!(check(text).reordered_loops, 0);
    }
}

/// An edge missing, twice, in the place of another or the wrong way round
/// leaves no order at all, and none is made up.
#[test]
fn edges_that_cannot_be_walked_contradict_each_other() {
    let text = block();
    let id = entities(&text, "EDGE_LOOP")[0];
    let edges = refs(&text, id);
    let missing = with_loop(&text, id, &edges[1..]);
    let twice = with_loop(&text, id, &[edges[0], edges[0], edges[2], edges[3]]);
    let again = with_loop(&text, id, &[&edges[..], &edges[..1]].concat());
    let (from, to) = if statement(&text, edges[1]).contains(".T.") {
        (".T.", ".F.")
    } else {
        (".F.", ".T.")
    };
    let turned = edit(&text, edges[1], from, to);
    for wrong in [missing, twice, again, turned] {
        let found = check(&wrong);
        let reason = why(&found);
        assert!(
            reason.contains(&format!("EDGE_LOOP #{id}")) && reason.contains("EDGE_CURVE #"),
            "{reason}"
        );
        assert!(matches!(
            refusal(&wrong),
            StepRepairRefusal::Unreadable(StepUnreadable::Contradictory { .. })
        ));
    }
}

/// Edges with vertices of their own follow each other where those lie in one
/// place, or as good as.
#[test]
fn edges_with_vertices_of_their_own_follow_each_other() {
    let text = block();
    let edge = entities(&text, "EDGE_CURVE")[0];
    let vertex = refs(&text, edge)[0];
    let point = refs(&text, vertex)[0];
    let values = numbers(&text, point);
    for (by, follows) in [(0.0, true), (1e-9, true), (0.1, false)] {
        let more = format!(
            "#9000=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#9001=VERTEX_POINT('',#9000);\n",
            values[0] + by,
            values[1],
            values[2]
        );
        let own = edit(
            &with_more(&text, &more),
            edge,
            &format!("#{vertex}"),
            "#9001",
        );
        let found = check(&own);
        if follows {
            assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{by}");
            assert_eq!(found.reordered_loops, 0);
            assert!((found.volume_mm3 - 960.0).abs() < 1e-5);
        } else {
            why(&found);
        }
    }
}

/// Out of order as well: which ends are one place is found with the order.
/// An edge no longer than what the file is known to has ends nobody can tell
/// apart, and then there is none.
#[test]
fn edges_with_vertices_of_their_own_are_put_in_order() {
    let text = block();
    let id = entities(&text, "EDGE_LOOP")[0];
    let edges = refs(&text, id);
    let edge = refs(&text, edges[0])[0];
    let vertex = refs(&text, edge)[0];
    let values = numbers(&text, refs(&text, vertex)[0]);
    for (by, orders_found) in [(1e-9, 5), (5e-8, 5), (0.1, 0)] {
        let more = format!(
            "#9000=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#9001=VERTEX_POINT('',#9000);\n",
            values[0] + by,
            values[1],
            values[2]
        );
        let text = with_more(&text, &more);
        let own = edit(&text, edge, &format!("#{vertex}"), "#9001");
        let mut read = 0;
        for order in orders(&edges).iter().filter(|order| **order != edges) {
            let found = check(&with_loop(&own, id, order));
            if found.outcome == StepSolidOutcome::ClosedSolids {
                read += 1;
                assert_eq!(found.reordered_loops, 1);
                assert!((found.volume_mm3 - 960.0).abs() < 1e-4);
            } else {
                assert!(why(&found).contains(&format!("#{id}")));
            }
        }
        assert_eq!(read, orders_found, "{by}");
    }
}

/// Corners 0.0015 mm apart are two, though ends 0.00035 mm apart are one: the
/// list is put in order, whichever of its edges change places.
#[test]
fn corners_near_each_other_are_not_taken_for_one() {
    let [length, width, height] = [12.0, 0.0015, 8.0];
    let text = written(|topo| make_box(topo, length, width, height).unwrap());
    let uncertainty = entities(&text, "UNCERTAINTY_MEASURE_WITH_UNIT")[0];
    let text = edit(&text, uncertainty, "1.E-07", "4.E-04");
    for id in entities(&text, "EDGE_LOOP") {
        let edges = refs(&text, id);
        let edge = refs(&text, edges[0])[0];
        let vertex = refs(&text, edge)[0];
        let at = numbers(&text, refs(&text, vertex)[0]);
        for axis in 0..3 {
            let mut at = at.clone();
            at[axis] += 0.00035;
            let [x, y, z] = at[..] else { unreachable!() };
            let more = format!(
                "#9000=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));\n#9001=VERTEX_POINT('',#9000);\n"
            );
            let own = edit(
                &with_more(&text, &more),
                edge,
                &format!("#{vertex}"),
                "#9001",
            );
            for order in orders(&edges) {
                let found = check(&with_loop(&own, id, &order));
                assert_eq!(
                    found.outcome,
                    StepSolidOutcome::ClosedSolids,
                    "#{id} {axis} {order:?}"
                );
                assert_eq!(found.reordered_loops, usize::from(order != edges));
            }
        }
    }
}

const PLANE: &str = "#901=CARTESIAN_POINT('',(40.,0.,0.));\n\
    #902=DIRECTION('',(0.,0.,1.));\n#903=DIRECTION('',(1.,0.,0.));\n\
    #904=AXIS2_PLACEMENT_3D('',#901,#902,#903);\n#905=PLANE('',#904);\n";

/// What a representation lists, and the statements behind it after
/// [`PLANE`]: a patch, an endless plane, splines stated both ways, a swept
/// wall, and each in sets, one within another and one holding itself.
const SURFACES: [(&str, &str); 8] = [
    (
        "#910",
        "#910=GEOMETRIC_SET('',(#911));\n\
         #911=RECTANGULAR_TRIMMED_SURFACE('',#905,0.,5.,0.,5.,.T.,.T.);\n",
    ),
    (
        "#911",
        "#911=RECTANGULAR_TRIMMED_SURFACE('',#905,0.,5.,0.,5.,.T.,.T.);\n",
    ),
    ("#905", ""),
    (
        "#911",
        "#911=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#912,#913),(#914,#915)),.UNSPECIFIED.,.F.,.F.,.F.,\
         (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n",
    ),
    (
        "#910",
        "#910=GEOMETRIC_SET('#910',(#901,#911));\n\
         #911=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#912,#913),(#914,#915)),.UNSPECIFIED.,.F.,.F.,.F.) \
         B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.) \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(1.,1.))) \
         REPRESENTATION_ITEM('') SURFACE());\n",
    ),
    (
        "#911",
        "#911=SURFACE_OF_LINEAR_EXTRUSION('',#916,#917);\n#916=LINE('',#901,#917);\n\
         #917=VECTOR('',#903,1.);\n",
    ),
    (
        "#909",
        "#909=GEOMETRIC_SET('',(#910,#909));\n#910=GEOMETRIC_SET('',(#911));\n\
         #911=RECTANGULAR_TRIMMED_SURFACE('',#905,0.,5.,0.,5.,.T.,.T.);\n",
    ),
    (
        "#910",
        "#910=(GEOMETRIC_REPRESENTATION_ITEM() GEOMETRIC_SET((#911)) REPRESENTATION_ITEM(''));\n\
         #911=CURVE_BOUNDED_SURFACE('',#905,(),.T.);\n",
    ),
];

const POLES: &str = "#912=CARTESIAN_POINT('',(40.,0.,0.));\n#913=CARTESIAN_POINT('',(40.,5.,0.));\n\
    #914=CARTESIAN_POINT('',(45.,0.,0.));\n#915=CARTESIAN_POINT('',(45.,5.,0.));\n";

fn statements(more: &str) -> String {
    format!("{PLANE}{POLES}{more}")
}

#[test]
fn surfaces_that_are_no_faces_are_named_beside_a_solid() {
    for (item, more) in SURFACES {
        let text = listing(&block(), item, &statements(more));
        let found = check(&text);
        assert_eq!(found.outcome, StepSolidOutcome::LooseFaces, "{more}");
        let entity = if more.is_empty() { 905 } else { 911 };
        let named: Vec<u64> = found.unread_surfaces.iter().map(|s| s.entity).collect();
        assert_eq!(named, [entity], "{more}");
        let kind = found.unread_surfaces[0].kind;
        assert!(statement(&text, entity).contains(kind), "{kind}");
        assert_eq!(codes(&found), ["step_surfaces_not_read"]);
        assert_eq!(
            [found.solids.len(), found.faces, found.loose_faces],
            [1, 6, 0]
        );
        assert!(close(found.volume_mm3, 960.0));
        assert_eq!(
            refusal(&text),
            StepRepairRefusal::SurfacesNotRead { surfaces: 1 }
        );
    }
}

/// The context of the representation of a file's solid.
fn context(text: &str) -> u64 {
    let shape = entities(text, "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .first()
        .copied()
        .unwrap_or_else(|| entities(text, "SHAPE_REPRESENTATION")[0]);
    *refs(text, shape).last().unwrap()
}

/// Representations of one kind written as instances of several.
fn complex_forms(item: &str, context: u64) -> [String; 3] {
    let kind = "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION";
    [
        format!("({kind}() REPRESENTATION('',({item}),#{context}) SHAPE_REPRESENTATION())"),
        format!("( REPRESENTATION ( 'a (b' , ( {item} ) , #{context} ) SHAPE_REPRESENTATION ( ) )"),
        format!("(representation('',({item}),#{context}) shape_representation())"),
    ]
}

/// A representation that is an instance of several kinds lists what it lists
/// like any other, and so does a set.
#[test]
fn surfaces_are_named_however_their_representation_is_written() {
    let text = block();
    for (item, more) in SURFACES {
        for form in complex_forms(item, context(&text)) {
            let text = with_more(&text, &format!("{}#920={form};\n", statements(more)));
            let found = check(&text);
            assert_eq!(found.outcome, StepSolidOutcome::LooseFaces, "{form} {more}");
            assert_eq!(found.unread_surfaces.len(), 1);
            assert_eq!(
                refusal(&text),
                StepRepairRefusal::SurfacesNotRead { surfaces: 1 }
            );
            assert_read_alike(&text, &block());
        }
    }
    // Attributes where the standard has none are no list to any reader.
    let more = statements("#920=(SHAPE_REPRESENTATION('',(#905),#4) REPRESENTATION());\n");
    let wrong = with_more(&text, &more);
    assert!(why(&check(&wrong)).contains("#920"));
    assert!(read_step_bodies(&wrong, &mut Topology::new()).is_err());
    for set in [
        "(GEOMETRIC_REPRESENTATION_ITEM() GEOMETRIC_SET((#905)) GEOMETRIC_SURFACE_SET() \
         REPRESENTATION_ITEM(''))",
        "(GEOMETRIC_SET() GEOMETRIC_SURFACE_SET('',(#905)))",
        "(geometric_set((#905)) representation_item(''))",
    ] {
        let more = statements(&format!("#910={set};\n"));
        let found = check(&listing(&text, "#910", &more));
        assert_eq!(found.outcome, StepSolidOutcome::LooseFaces, "{set}");
        assert_eq!(found.unread_surfaces[0].entity, 905);
    }
}

/// Faces and shells that such a representation lists are faces of the file,
/// known as well as it says; and what is missing from it is missing.
#[test]
fn faces_are_read_however_their_representation_is_written() {
    let mut corners = block_faces([1.0, 1.0, 1.0]);
    for face in &mut corners {
        shift(face, Vec3::new(30.0, 0.0, 0.0));
    }
    let (geometry, faces) = poly_faces(&corners[..5], 9500);
    let text = block();
    let sets = format!(
        "#9400=GEOMETRIC_SET('',({}));\n#9401=OPEN_SHELL('',({0}));\n",
        list(&faces)
    );
    for item in ["#9400", "#9401", &list(&faces)] {
        for form in complex_forms(item, context(&text)) {
            let text = with_more(&text, &format!("{geometry}{sets}#9402={form};\n"));
            let found = check(&text);
            assert_eq!(found.outcome, StepSolidOutcome::LooseFaces, "{form}");
            assert_eq!([found.faces, found.loose_faces], [11, 5], "{form}");
            assert_eq!(codes(&found), [""; 0]);
        }
    }
    let form = &complex_forms("#9400,#9999", context(&text))[0];
    let found = check(&with_more(
        &text,
        &format!("{geometry}{sets}#9402={form};\n"),
    ));
    assert!(
        matches!(
            &found.outcome,
            StepSolidOutcome::Unreadable(StepUnreadable::Damaged { reason })
                if reason.contains("#9999")
        ),
        "{:?}",
        found.outcome
    );
}

/// A solid in such a representation is known to what that one declares.
#[test]
fn the_uncertainty_of_a_representation_of_several_kinds_counts() {
    for (declared, outcome) in [
        ("1.E-07", StepSolidOutcome::EdgesOffFaces),
        ("5.E-03", StepSolidOutcome::ClosedSolids),
    ] {
        let text = lifted(0.002);
        let uncertainty = entities(&text, "UNCERTAINTY_MEASURE_WITH_UNIT")[0];
        let text = edit(&text, uncertainty, "1.E-07", declared);
        let shape = entities(&text, "ADVANCED_BREP_SHAPE_REPRESENTATION")
            .first()
            .copied()
            .unwrap_or_else(|| entities(&text, "SHAPE_REPRESENTATION")[0]);
        let stated = statement(&text, shape).to_string();
        let (_, attributes) = stated.split_once('(').unwrap();
        let several = format!(
            "(ADVANCED_BREP_SHAPE_REPRESENTATION() REPRESENTATION({attributes} \
             SHAPE_REPRESENTATION())"
        );
        let found = check(&edit(&text, shape, &stated, &several));
        assert_eq!(found.outcome, outcome, "{found:?}");
    }
}

/// A body nothing here builds is not passed over because it is in a set, nor
/// a face because it is an instance of several kinds.
#[test]
fn bodies_in_unread_forms_are_not_supported() {
    for (item, more, named) in [
        (
            "#910",
            "#910=GEOMETRIC_SET('',(#911));\n#911=CSG_SOLID('',#905);\n",
            "CSG_SOLID #911",
        ),
        (
            "#911",
            "#911=(ADVANCED_FACE() FACE((#912)) FACE_SURFACE(#905,.T.) \
             GEOMETRIC_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') \
             TOPOLOGICAL_REPRESENTATION_ITEM());\n",
            "ADVANCED_FACE #911",
        ),
    ] {
        let found = check(&listing(&block(), item, &statements(more)));
        let StepSolidOutcome::Unreadable(StepUnreadable::Unsupported { reason }) = &found.outcome
        else {
            panic!("{:?}", found.outcome);
        };
        assert!(reason.contains(named), "{reason}");
    }
}

/// Two kinds are two reports, and every surface is in the list.
#[test]
fn every_surface_is_counted() {
    let patch =
        |id: u64| format!("#{id}=RECTANGULAR_TRIMMED_SURFACE('',#905,0.,5.,0.,5.,.T.,.T.);\n");
    let more = format!(
        "{PLANE}{}{}#920=GEOMETRIC_SET('',(#913,#912,#905));\n",
        patch(912),
        patch(913)
    );
    let found = check(&listing(&block(), "#920,#912", &more));
    let named: Vec<_> = found
        .unread_surfaces
        .iter()
        .map(|surface| (surface.entity, surface.kind))
        .collect();
    assert_eq!(
        named,
        [
            (905, "PLANE"),
            (912, "RECTANGULAR_TRIMMED_SURFACE"),
            (913, "RECTANGULAR_TRIMMED_SURFACE")
        ]
    );
    assert_eq!(codes(&found), ["step_surfaces_not_read"; 2]);
}

/// Without a solid the outcome is the one it was, and the surface is named;
/// with nothing else in the file there is nothing to say of it.
#[test]
fn surfaces_without_a_solid_are_named_too() {
    let (item, more) = SURFACES[0];
    let sheets = loose_polygons(&block_faces(BOX)[..2]);
    let shape = entities(&sheets, "SHAPE_REPRESENTATION")[0];
    let text = edit(&sheets, shape, "(#", &format!("({item},#"));
    let found = check(&with_more(&text, &statements(more)));
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!([found.faces, found.unread_surfaces.len()], [2, 1]);

    for (item, more) in SURFACES {
        let alone = wrapped("SHAPE_REPRESENTATION", item, &statements(more));
        let found = check(&alone);
        let StepSolidOutcome::Unreadable(StepUnreadable::Unsupported { reason }) = &found.outcome
        else {
            panic!("{:?}", found.outcome);
        };
        assert!(
            reason.contains("#911") || reason.contains("#905"),
            "{reason}"
        );
    }
}

/// Points and curves in a set are no shape, nor is the surface of a face
/// that is listed as well.
#[test]
fn points_and_curves_and_surfaces_of_faces_are_not_reported() {
    let more = "#910=GEOMETRIC_CURVE_SET('',(#901,#916));\n#916=LINE('',#901,#917);\n\
                #917=VECTOR('',#903,1.);\n";
    let text = block();
    let found = check(&listing(&text, "#910,#904", &statements(more)));
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(codes(&found), [""; 0]);
    let plane = format!("#{}", entities(&text, "PLANE")[0]);
    assert_eq!(
        check(&listing(&text, &plane, "")).outcome,
        StepSolidOutcome::ClosedSolids
    );
}

/// Faces a set holds are faces.
#[test]
fn faces_in_a_geometric_set_are_loose_faces() {
    let (geometry, faces) = poly_faces(&block_faces([1.0, 1.0, 1.0])[..2], 9500);
    let more = format!("{geometry}#9400=GEOMETRIC_SET('',({}));\n", list(&faces));
    let found = check(&listing(&block(), "#9400", &more));
    assert_eq!(found.outcome, StepSolidOutcome::LooseFaces);
    assert_eq!([found.faces, found.loose_faces], [8, 2]);
    assert_eq!(codes(&found), [""; 0]);
}

/// A damaged face and a surface beside each other are both named.
#[test]
fn a_surface_is_named_where_a_face_cannot_be_read_as_well() {
    let text = block();
    let text = without(&text, entities(&text, "PLANE")[0]);
    let (item, more) = SURFACES[0];
    let found = check(&listing(&text, item, &statements(more)));
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!(
        [found.unread_faces.len(), found.unread_surfaces.len()],
        [1, 1]
    );
}

/// The coordinates of a `CARTESIAN_POINT` or `DIRECTION`.
fn numbers(text: &str, id: u64) -> Vec<f64> {
    let values = statement(text, id).rsplit_once('(').unwrap().1;
    let values = values.trim_end_matches(')').split(',');
    values.map(|value| value.trim().parse().unwrap()).collect()
}

/// The top of a block on a plane `off` above its edges.
fn lifted(off: f64) -> String {
    let text = block();
    let places = entities(&text, "PLANE");
    let mut places = places.into_iter().map(|plane| refs(&text, plane)[0]);
    let top = places.find(|&place| {
        let [at, normal, ..] = refs(&text, place)[..] else {
            panic!("{}", statement(&text, place));
        };
        numbers(&text, at)[2] > BOX[2] - 1e-9 && numbers(&text, normal)[2].abs() > 0.9
    });
    let top = top.unwrap();
    let at = format!("#{}", refs(&text, top)[0]);
    let more = format!("#9000=CARTESIAN_POINT('',(0.,0.,{:?}));\n", BOX[2] + off);
    with_more(&edit(&text, top, &at, "#9000"), &more)
}

/// Every edge is used once each way, and four of them are not on the plane
/// they bound.
#[test]
fn a_solid_whose_edges_leave_its_faces_is_not_called_closed() {
    for off in [0.5, -0.02, 0.0012] {
        let text = lifted(off);
        let found = check(&text);
        assert_eq!(found.outcome, StepSolidOutcome::EdgesOffFaces, "{off}");
        assert_eq!([found.solids.len(), found.edges_off_faces], [1, 4]);
        assert!((found.widest_gap_mm - off.abs()).abs() < 1e-9, "{found:?}");
        assert_eq!(codes(&found), ["step_edges_off_faces"]);
        let StepRepairRefusal::EdgesOffFaces { edges, gap_mm } = refusal(&text) else {
            panic!("{:?}", refusal(&text));
        };
        assert!(edges == 4 && (gap_mm - off.abs()).abs() < 1e-9);
    }
    // Less than files routinely carry is no fault.
    let found = check(&lifted(0.0008));
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(found.edges_off_faces, 0);
    assert!(found.widest_gap_mm == 0.0);
}

/// A wall on a cylinder of another radius than its rims.
#[test]
fn rims_off_their_wall_are_counted() {
    let text = written(|topo| make_cylinder(topo, 3.0, 7.0).unwrap());
    let wall = entities(&text, "CYLINDRICAL_SURFACE")[0];
    let radius = statement(&text, wall).rsplit(',').next().unwrap();
    let wide = edit(&text, wall, &format!(",{radius}"), ",3.1)");
    let found = check(&wide);
    assert_eq!(found.outcome, StepSolidOutcome::EdgesOffFaces, "{found:?}");
    assert!(found.edges_off_faces >= 2);
    assert!((found.widest_gap_mm - 0.1).abs() < 1e-9);
}

/// An open block whose top lies off its edges is closed where the gap is one
/// to be closed, and doubted, and else refused: the written file would
/// declare an uncertainty as wide as the gap, and read back without a word.
#[test]
fn a_repair_does_not_hide_edges_off_faces() {
    let open = |off: f64| {
        let text = lifted(off);
        let faces = entities(&text, "ADVANCED_FACE");
        let shell = entities(&text, "CLOSED_SHELL")[0];
        let last = format!(", #{})", faces[faces.len() - 1]);
        edit(&text, shell, &last, ")")
    };
    assert_eq!(check(&open(0.5)).outcome, StepSolidOutcome::NoSolid);
    let StepRepairRefusal::EdgesOffFaces { gap_mm, .. } = refusal(&open(0.5)) else {
        panic!("{:?}", refusal(&open(0.5)));
    };
    assert!((gap_mm - 0.5).abs() < 1e-9);
    assert_eq!(doubts(&open(0.01)), [StepRepairDoubt::EdgesOffFaces]);
    assert_eq!(doubts(&open(0.0)), []);
}

/// What a file declares not to know better is no fault, and a repair does not
/// claim to know it better.
#[test]
fn a_repaired_file_declares_the_uncertainty_of_its_source() {
    let declared = entities(&lifted(0.002), "UNCERTAINTY_MEASURE_WITH_UNIT")[0];
    let vague = edit(&lifted(0.002), declared, "1.E-07", "5.E-03");
    assert_eq!(check(&vague).outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(doubts(&vague), []);
    let repair = repair_step_solids(vague.as_bytes(), &StepRepairOptions::default()).unwrap();
    let again = check(&repair.step);
    assert_eq!(again.outcome, StepSolidOutcome::ClosedSolids);
    assert!(close(again.uncertainty_mm, 0.005));
}

/// Two solids, each in a representation with an uncertainty of its own: what
/// one may be off by is no excuse for the other.
#[test]
fn a_vague_body_does_not_excuse_another() {
    let fine = lifted(0.01);
    let (geometry, faces) = poly_faces(&block_faces([3.0, 3.0, 3.0]), 9500);
    let more = format!(
        "{geometry}#9400=CLOSED_SHELL('',({}));\n#9401=FACETED_BREP('',#9400);\n\
         #9402=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#1,'distance_accuracy_value','');\n\
         #9403=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#9402)) \
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('',''));\n\
         #9404=FACETED_BREP_SHAPE_REPRESENTATION('',(#9401),#9403);\n",
        list(&faces)
    );
    let text = with_more(&fine, &more);
    let found = check(&text);
    assert_eq!(found.outcome, StepSolidOutcome::EdgesOffFaces, "{found:?}");
    assert_eq!([found.solids.len(), found.edges_off_faces], [2, 4]);
    assert!(close(found.uncertainty_mm, 0.05));
    assert!(matches!(
        refusal(&text),
        StepRepairRefusal::EdgesOffFaces { edges: 4, .. }
    ));
}

/// The solid of `text` as a surface model, which a repair has to close.
fn as_surfaces(text: &str) -> String {
    let solid = entities(text, "MANIFOLD_SOLID_BREP")[0];
    let shell = refs(text, solid)[0];
    let model = format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))");
    edit(text, solid, statement(text, solid), &model)
}

/// A cube of 3 mm beside the block as a surface model, in a representation
/// of its own that is known to 0.1 of `unit`.
fn vague_cube(unit: u64) -> String {
    let mut corners = block_faces([3.0, 3.0, 3.0]);
    for face in &mut corners {
        shift(face, Vec3::new(40.0, 0.0, 0.0));
    }
    let (geometry, faces) = poly_faces(&corners, 9500);
    format!(
        "{geometry}#9400=CLOSED_SHELL('',({}));\n#9401=SHELL_BASED_SURFACE_MODEL('',(#9400));\n\
         {}#9404=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#9401),#9403);\n",
        list(&faces),
        vague_context(unit),
    )
}

fn vague_context(unit: u64) -> String {
    format!(
        "#9402=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#{unit},'distance_accuracy_value','');\n\
         #9403=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#9402)) \
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit},#2,#3)) REPRESENTATION_CONTEXT('',''));\n"
    )
}

/// Faces that are joined are held to what their own representation declares,
/// or to the tolerance of the joining, and never to what another body of the
/// file is known to.
#[test]
fn a_repair_does_not_excuse_a_face_with_another_body() {
    let sheets = as_surfaces(&lifted(0.08));
    let refused = |text: &str| {
        let StepRepairRefusal::EdgesOffFaces { edges, gap_mm } = refusal(text) else {
            panic!("{:?}", refusal(text));
        };
        assert!(
            edges == 4 && (gap_mm - 0.08).abs() < 1e-9,
            "{edges} {gap_mm}"
        );
    };
    refused(&sheets);
    let both = with_more(&sheets, &vague_cube(1));
    assert!(close(check(&both).uncertainty_mm, 0.1));
    refused(&both);
    // The cube is a solid already, and the same.
    let solid = edit(
        &both,
        9401,
        "SHELL_BASED_SURFACE_MODEL('',(#9400))",
        "FACETED_BREP('',#9400)",
    );
    refused(&solid);

    // The block whose representation says so itself may be off by as much.
    let shape = entities(&both, "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .first()
        .copied()
        .unwrap_or_else(|| entities(&both, "SHAPE_REPRESENTATION")[0]);
    let own = format!("#{}", context(&both));
    let vague = edit(&both, shape, &own, "#9403");
    let repair = repair_step_solids(vague.as_bytes(), &StepRepairOptions::default()).unwrap();
    assert_eq!(repair.check.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(repair.check.solids.len(), 2);
}

/// What an assembly is known to says nothing of a part in it: the part is
/// read as before, and held to what it declares itself.
#[test]
fn a_vague_assembly_does_not_excuse_its_part() {
    let joined = |text: &str| {
        let shape = entities(text, "ADVANCED_BREP_SHAPE_REPRESENTATION")
            .first()
            .copied()
            .unwrap_or_else(|| entities(text, "SHAPE_REPRESENTATION")[0]);
        let more = format!(
            "{PLANE}{}#9404=SHAPE_REPRESENTATION('',(#9405),#9403);\n\
             #9405=AXIS2_PLACEMENT_3D('',#901,#902,#903);\n\
             #9406=ITEM_DEFINED_TRANSFORMATION('','',#904,#9405);\n\
             #9407=(REPRESENTATION_RELATIONSHIP('','',#{shape},#9404) \
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9406) \
             SHAPE_REPRESENTATION_RELATIONSHIP());\n",
            vague_context(1)
        );
        listing(text, "#904", &more)
    };
    let found = check(&joined(&lifted(0.08)));
    assert_eq!(found.outcome, StepSolidOutcome::EdgesOffFaces, "{found:?}");
    assert_eq!(found.edges_off_faces, 4);
    assert!(matches!(
        refusal(&joined(&as_surfaces(&lifted(0.08)))),
        StepRepairRefusal::EdgesOffFaces { edges: 4, .. }
    ));
    assert_eq!(
        check(&joined(&lifted(0.0))).outcome,
        StepSolidOutcome::ClosedSolids
    );
}

/// Inches beside millimetres are refused, so 0.1 of one is never taken for
/// 0.1 of the other; a file in inches declares what it declares in them.
#[test]
fn uncertainties_are_read_in_the_unit_they_are_stated_in() {
    let inch = "#9410=(CONVERSION_BASED_UNIT('INCH',#9411) LENGTH_UNIT() NAMED_UNIT(#9412));\n\
        #9411=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
        #9412=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    let text = with_more(&lifted(0.08), &format!("{}{inch}", vague_cube(9410)));
    assert!(
        why(&check(&text)).contains("unit"),
        "{}",
        why(&check(&text))
    );

    // Both bodies in inches: the top is 0.08 inches off, and 0.1 is allowed
    // where it is the block's own.
    let context = context(&text);
    let units = statement(&text, context).to_string();
    let inches = edit(&text, context, &units, &units.replace("#1,", "#9410,"));
    let found = check(&inches);
    assert_eq!(found.outcome, StepSolidOutcome::EdgesOffFaces, "{found:?}");
    assert!((found.widest_gap_mm - 0.08 * 25.4).abs() < 1e-9);
    assert!(close(found.uncertainty_mm, 2.54));
}
