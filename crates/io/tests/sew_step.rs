// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! An independent prism construction and analytic mass oracles.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used)]

use remus_io::step::{read_step, sew_step, write_step, write_step_sheets};
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_topology::Topology;
use remus_topology::explorer::{solid_entity_counts, solid_faces};

const RECT: &[(f64, f64)] = &[(0., 0.), (7., 0.), (7., 4.), (0., 4.)];

fn prism(base: &[(f64, f64)], height: f64) -> Vec<Vec<Point3>> {
    // Both caps deliberately have the same winding.
    let bottom: Vec<_> = base.iter().map(|&(x, y)| Point3::new(x, y, 0.)).collect();
    let top: Vec<_> = base
        .iter()
        .map(|&(x, y)| Point3::new(x, y, height))
        .collect();
    let mut faces = vec![bottom.clone(), top.clone()];
    for i in 0..base.len() {
        let j = (i + 1) % base.len();
        faces.push(vec![bottom[i], bottom[j], top[j], top[i]]);
    }
    faces
}

fn shift(face: &mut [Point3], delta: Vec3) {
    for p in face {
        *p = *p + delta;
    }
}

fn sheets(polygons: &[Vec<Point3>]) -> String {
    let mut source = Topology::new();
    let mut sheets = Vec::new();
    for points in polygons {
        let face = remus_topology::builder::make_planar_face(&mut source, points, 1e-7).unwrap();
        sheets.push(remus_operations::sew::make_sheet_body(&mut source, &[face]).unwrap());
    }
    write_step_sheets(&source, &sheets).unwrap()
}

#[test]
fn shifted_planes_restore_outward_closed_box_and_preserve_existing_handles() {
    let mut faces = prism(RECT, 3.);
    faces[4].reverse();
    shift(&mut faces[1], Vec3::new(0., 0., 0.0006));
    shift(&mut faces[3], Vec3::new(0.0004, 0., 0.));
    shift(&mut faces[5], Vec3::new(0., -0.0002, 0.));
    let text = sheets(&faces);
    let mut topo = Topology::new();
    let old = remus_operations::primitives::make_box(&mut topo, 1., 2., 3.).unwrap();
    let before = write_step(&topo, &[old]).unwrap();
    assert!(read_step(&text, &mut topo).unwrap().is_empty());
    let slots = topo.allocated_slot_count();
    assert!(sew_step(&text, 0.0005, &mut topo).is_err());
    assert_eq!(slots, topo.allocated_slot_count());
    let solid = sew_step(&text, 0.001, &mut topo).unwrap();
    assert_eq!(topo.num_solids(), 2);
    assert_eq!(topo.num_faces(), 12);
    assert_eq!(solid_entity_counts(&topo, solid).unwrap(), (6, 12, 8));
    assert_eq!(write_step(&topo, &[old]).unwrap(), before);
    assert!(
        remus_operations::validate::validate_solid(&topo, solid)
            .unwrap()
            .is_valid()
    );
    let mass = mass_properties(&topo, solid).unwrap();
    assert!((mass.mass - 7.0004 * 4. * 3.0006).abs() < 1e-8);
    assert!((mass.center - Point3::new(3.5002, 2., 1.5003)).length() < 1e-9);
    for id in solid_faces(&topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        let oe = &topo.wire(face.outer_wire()).unwrap().edges()[0];
        let edge = topo.edge(oe.edge()).unwrap();
        let p = topo.vertex(edge.start()).unwrap().point();
        assert!(face.effective_plane_normal().unwrap().dot(p - mass.center) > 0.);
    }
    let slots = topo.allocated_slot_count();
    assert!(sew_step(&before, 0.001, &mut topo).is_err());
    assert_eq!(slots, topo.allocated_slot_count());
    assert_eq!(write_step(&topo, &[old]).unwrap(), before);
}

#[test]
fn euclidean_gap_is_inclusive_and_in_mm_even_for_metre_inputs() {
    let mut faces = prism(RECT, 3.);
    // A 3-4-5 tangential offset, exactly representable in binary.
    shift(&mut faces[1], Vec3::new(3. / 1024., 4. / 1024., 0.));
    let text = sheets(&faces);
    for (file, scale) in [
        (&text, 1.),
        (
            &text.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)"),
            1000.,
        ),
    ] {
        let mut topo = Topology::new();
        let gap: f64 = 5. / 1024. * scale;
        assert!(sew_step(file, gap.next_down(), &mut topo).is_err());
        let solid = sew_step(file, gap, &mut topo).unwrap();
        assert!((solid_volume(&topo, solid, 0.01).unwrap() / scale.powi(3) - 84.).abs() < 1e-7);
    }
}

#[test]
fn reversed_and_reordered_triangular_and_concave_prisms() {
    let triangle = [(1., 2.), (6., 2.), (3., 5.)];
    let elbow = [(0., 0.), (5., 0.), (5., 1.), (2., 1.), (2., 4.), (0., 4.)];
    let notch = [
        (0., 0.),
        (6., 0.),
        (6., 4.),
        (4., 4.),
        (4., 2.),
        (2., 2.),
        (2., 4.),
        (0., 4.),
    ];
    for (base, area) in [
        (triangle.as_slice(), 7.5),
        (elbow.as_slice(), 11.),
        (notch.as_slice(), 20.),
    ] {
        let mut faces = prism(base, 6.);
        for (i, face) in faces.iter_mut().enumerate() {
            if i % 2 == 0 {
                face.reverse();
            }
            if i >= 2 {
                shift(face, Vec3::new(0., 0., 0.0003));
            }
        }
        faces.rotate_left(2);
        let mut topo = Topology::new();
        let id = sew_step(&sheets(&faces), 0.0004, &mut topo).unwrap();
        let n = base.len();
        assert_eq!(
            solid_entity_counts(&topo, id).unwrap(),
            (n + 2, 3 * n, 2 * n)
        );
        assert!((mass_properties(&topo, id).unwrap().mass - area * 6.).abs() < 1e-8);
    }
}

#[test]
fn refuses_open_duplicate_disconnected_and_chained_corners() {
    let faces = prism(RECT, 3.);
    let mut duplicate = faces.clone();
    duplicate.push(faces[1].clone());
    let mut disconnected = faces.clone();
    for face in &mut disconnected {
        shift(face, Vec3::new(15., 0., 0.));
    }
    disconnected.extend(faces.clone());
    let mut chain = faces.clone();
    shift(&mut chain[2], Vec3::new(0.00075, 0., 0.));
    shift(&mut chain[3], Vec3::new(-0.00075, 0., 0.));
    for input in [&faces[1..], &duplicate, &disconnected, &chain] {
        let mut topo = Topology::new();
        assert!(sew_step(&sheets(input), 0.001, &mut topo).is_err());
        assert_eq!(topo.allocated_slot_count(), 0);
    }
}

#[test]
fn refuses_bad_tolerance_units_carriers_and_mixed_files() {
    let text = sheets(&prism(RECT, 3.));
    let mut topo = Topology::new();
    for tolerance in [0., -1., f64::NAN, f64::INFINITY, 8.] {
        assert!(sew_step(&text, tolerance, &mut topo).is_err());
    }
    for bad in [
        text.replace("LENGTH_UNIT()", "UNKNOWN_UNIT()"),
        text.replacen("LINE(", "CIRCLE(", 1),
        text.replacen("PLANE(", "CYLINDRICAL_SURFACE(", 1),
        text.replacen("DATA;", "DATA;\n#99999=FACETED_BREP('',#1);", 1),
    ] {
        assert_ne!(text, bad);
        assert!(sew_step(&bad, 0.001, &mut topo).is_err());
    }
}

// Independent of the Remus STEP writer. Loose faces have no shell roots.
// Lines have non-unit direction ratios and run against EDGE_CURVE sense.
fn loose_tetrahedron() -> String {
    use std::fmt::Write;

    let mut file = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
        FILE_NAME('test','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n\
        ENDSEC;\nDATA;\n#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
        #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) \
        REPRESENTATION_CONTEXT('',''));\n",
    );
    let a = Point3::new(0., 0., 0.);
    let b = Point3::new(3., 0., 0.);
    let c = Point3::new(0., 4., 0.);
    let d = Point3::new(0., 0., 5.);
    for (i, points) in [[a, b, c], [a, b, d], [a, c, d], [b, c, d]]
        .into_iter()
        .enumerate()
    {
        let f = i + 1;
        let n = (points[1] - points[0]).cross(points[2] - points[0]);
        for (j, p) in points.iter().enumerate() {
            let k = (j + 1) % 3;
            let v = *p - points[k];
            writeln!(
                file,
                "#{f}{j}0=CARTESIAN_POINT('',({},{},{}));
#{f}{j}1=VERTEX_POINT('',#{f}{j}0);
#{f}{j}2=DIRECTION('',({},{},{}));
#{f}{j}3=VECTOR('',#{f}{j}2,1.);
#{f}{j}4=LINE('',#{f}{j}0,#{f}{j}3);
#{f}{j}5=SURFACE_CURVE('',#{f}{j}4,(#{f}32),.CURVE_3D.);
#{f}{j}6=EDGE_CURVE('',#{f}{j}1,#{f}{k}1,#{f}{j}5,.F.);
#{f}{j}7=ORIENTED_EDGE('',*,*,#{f}{j}6,.T.);",
                p.x(),
                p.y(),
                p.z(),
                v.x(),
                v.y(),
                v.z()
            )
            .unwrap();
        }
        writeln!(
            file,
            "#{f}30=DIRECTION('',({},{},{}));
#{f}31=AXIS2_PLACEMENT_3D('',#{f}00,#{f}30,#{f}02);
#{f}32=PLANE('',#{f}31);
#{f}33=EDGE_LOOP('',(#{f}07,#{f}17,#{f}27));
#{f}34=FACE_BOUND('',#{f}33,.T.);
#{f}35=ADVANCED_FACE('façade #999',(#{f}34),#{f}32,.F.);",
            n.x(),
            n.y(),
            n.z()
        )
        .unwrap();
    }
    file.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    file
}

#[test]
fn bare_advanced_faces_use_wrapped_line_geometry_and_endpoint_authority() {
    let text = loose_tetrahedron();
    let mut topo = Topology::new();
    let id = sew_step(&text, 0.001, &mut topo).unwrap();
    assert_eq!(solid_entity_counts(&topo, id).unwrap(), (4, 6, 4));
    assert!((mass_properties(&topo, id).unwrap().mass - 10.).abs() < 1e-9);
    for bad in [
        text.replace("LINE('',#100,#103)", "LINE('',#120,#103)"),
        text.replace("#105,.F.", "#105,.T."),
        text.replace("#107,#117,#127", "#107,#127,#117"),
        text.replacen("EDGE_LOOP(", "POLY_LOOP(", 1),
        text.replacen("FACE_BOUND(", "UNKNOWN_BOUND(", 1),
    ] {
        assert_ne!(text, bad);
        assert!(sew_step(&bad, 0.001, &mut topo).is_err());
    }
    assert_eq!(topo.num_solids(), 1);
    assert_eq!(solid_entity_counts(&topo, id).unwrap(), (4, 6, 4));
}

#[test]
fn rejects_wrong_geometry_kinds_even_when_attributes_match() {
    let text = loose_tetrahedron();
    let mut topo = Topology::new();
    let old = sew_step(&text, 0.001, &mut topo).unwrap();
    let slots = topo.allocated_slot_count();
    let with_extra = text.replace(
        "DATA;",
        "DATA;\n#998=DIRECTION('',(0,0,0));\n#999=CARTESIAN_POINT('',(-3,0,0));",
    );
    // Isolate each reference. #100 itself serves all three point roles.
    for (from, to) in [
        ("#100=CARTESIAN_POINT", "#100=DIRECTION"),
        ("VERTEX_POINT('',#100)", "VERTEX_POINT('',#998)"),
        ("LINE('',#100,#103)", "LINE('',#998,#103)"),
        ("#103=VECTOR", "#103=OTHER_VECTOR"),
        ("VECTOR('',#102,", "VECTOR('',#999,"),
        ("#131=AXIS2_PLACEMENT_3D", "#131=AXIS1_PLACEMENT"),
        ("#100,#130,#102", "#998,#130,#102"),
        ("#130=DIRECTION", "#130=CARTESIAN_POINT"),
        ("#100,#130,#102", "#100,#130,#999"),
    ] {
        let bad = with_extra.replace(from, to);
        assert_ne!(bad, with_extra);
        assert!(sew_step(&bad, 0.001, &mut topo).is_err(), "{from} -> {to}");
        assert_eq!(topo.allocated_slot_count(), slots);
    }
    assert_eq!(solid_entity_counts(&topo, old).unwrap(), (4, 6, 4));
    let omitted = text.replace("#100,#130,#102", "#100,$,$");
    assert!(sew_step(&omitted, 0.001, &mut topo).is_ok());
    let complex = text.replace(
        "AXIS2_PLACEMENT_3D('',#100,#130,#102)",
        "(REPRESENTATION_ITEM('') PLACEMENT(#100) AXIS2_PLACEMENT_3D(#130,#102))",
    );
    assert_ne!(complex, text);
    assert!(sew_step(&complex, 0.001, &mut topo).is_ok());
    let wrong_leaf = complex.replace("AXIS2_PLACEMENT_3D(#130", "AXIS1_PLACEMENT(#130");
    assert!(sew_step(&wrong_leaf, 0.001, &mut topo).is_err());
}

#[test]
fn sews_box_with_one_already_shared_edge() {
    use remus_operations::sew::make_sheet_body;

    let mut source = Topology::new();
    let block = remus_operations::primitives::make_box(&mut source, 7., 4., 3.).unwrap();
    let adjacent: Vec<_> = solid_faces(&source, block)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let n = source.face(id).unwrap().effective_plane_normal().unwrap();
            n.y() < 0. || n.z() < 0.
        })
        .collect();
    assert_eq!(adjacent.len(), 2);
    let mut bodies = vec![make_sheet_body(&mut source, &adjacent).unwrap()];
    let faces = prism(RECT, 3.);
    for i in [1, 3, 4, 5] {
        let face = remus_topology::builder::make_planar_face(&mut source, &faces[i], 1e-7).unwrap();
        bodies.push(make_sheet_body(&mut source, &[face]).unwrap());
    }
    let text = write_step_sheets(&source, &bodies).unwrap();
    assert_eq!(text.matches("ORIENTED_EDGE(").count(), 24);
    assert_eq!(text.matches("EDGE_CURVE(").count(), 23);
    let mut topo = Topology::new();
    let id = sew_step(&text, 0.001, &mut topo).unwrap();
    assert_eq!(solid_entity_counts(&topo, id).unwrap(), (6, 12, 8));
    assert!((mass_properties(&topo, id).unwrap().mass - 84.).abs() < 1e-9);
}

#[test]
fn shared_curve_requires_opposite_face_uses_and_a_valid_carrier() {
    // Both loops traverse A -> B. Reverse the second bound to use it as B -> A.
    let text = loose_tetrahedron()
        .replace(
            "#207=ORIENTED_EDGE('',*,*,#206",
            "#207=ORIENTED_EDGE('',*,*,#106",
        )
        .replace("EDGE_CURVE('',#211,#221", "EDGE_CURVE('',#111,#221")
        .replace("EDGE_CURVE('',#221,#201", "EDGE_CURVE('',#221,#101")
        .replace("FACE_BOUND('',#233,.T.)", "FACE_BOUND('',#233,.F.)");
    let mut topo = Topology::new();
    let old = sew_step(&text, 0.001, &mut topo).unwrap();
    // Changing the face's surface sense alone does not change the STEP use.
    let flipped = text.replace("#232,.F.", "#232,.T.");
    assert_ne!(flipped, text);
    assert!(sew_step(&flipped, 0.001, &mut topo).is_ok());
    let slots = topo.allocated_slot_count();
    for bad in [
        text.replace("FACE_BOUND('',#233,.F.)", "FACE_BOUND('',#233,.T.)"),
        text.replace("LINE('',#100,#103)", "LINE('',#120,#103)"),
        text.replace("#105,.F.", "#105,.T."),
        text.replace("#107,#117,#127", "#107,#107,#117,#127"),
        text.replace("#307,#317,#327", "#307,#317,#327,#107"),
    ] {
        assert_ne!(text, bad);
        assert!(sew_step(&bad, 0.001, &mut topo).is_err());
        assert_eq!(topo.allocated_slot_count(), slots);
    }
    assert_eq!(solid_entity_counts(&topo, old).unwrap(), (4, 6, 4));
}
