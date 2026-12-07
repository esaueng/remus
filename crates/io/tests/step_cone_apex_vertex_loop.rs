//! #2027: a drill point written as one `ADVANCED_FACE` on a
//! `CONICAL_SURFACE` bounded by its rim circle and a `VERTEX_LOOP` at the
//! cone's apex (NIST CTC 05 face `#1340`, STC 06 face `#1975`) imports as
//! the kernel's own pointed cone face: the rim, a seam generator to the apex
//! and back, on the file's exact cone.
//!
//! The NIST files are not committed. The fixtures are the kernel's own
//! bodies (a block drilled with a pointed tip, and a solid cone), written by
//! the STEP writer and rewritten into that layout: the seam's two uses are
//! dropped from the cone face's loop and the apex vertex becomes a
//! `VERTEX_LOOP` bound beside it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use remus_io::IoError;
use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// The writer's entities, `#id -> body`, in file order of their ids.
fn entities(step: &str) -> BTreeMap<u64, String> {
    step.lines()
        .filter_map(|line| {
            let (id, body) = line.strip_prefix('#')?.split_once(" = ")?;
            Some((id.parse().ok()?, body.trim_end_matches(';').to_string()))
        })
        .collect()
}

fn refs(body: &str) -> Vec<u64> {
    body.split('#')
        .skip(1)
        .map(|rest| {
            rest.chars()
                .take_while(char::is_ascii_digit)
                .collect::<String>()
                .parse()
                .unwrap()
        })
        .collect()
}

fn replace_entity(step: &str, id: u64, body: &str) -> String {
    let prefix = format!("#{id} = ");
    let mut found = false;
    let lines: Vec<String> = step
        .lines()
        .map(|line| {
            if line.starts_with(&prefix) {
                found = true;
                format!("{prefix}{body};")
            } else {
                line.to_string()
            }
        })
        .collect();
    assert!(found, "no entity #{id}");
    lines.join("\n") + "\n"
}

fn drop_entities(step: &str, ids: &[u64]) -> String {
    step.lines()
        .filter(|line| !ids.iter().any(|id| line.starts_with(&format!("#{id} = "))))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

fn append_entities(step: &str, extra: &str) -> String {
    step.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1)
}

/// Where the cone face's bound list puts the apex bound.
#[derive(Clone, Copy)]
enum ApexBound {
    Last,
    First,
}

/// The writer's pointed cone face (`seam, seam reversed, rim` in one loop)
/// rewritten as the rim alone plus a `VERTEX_LOOP` at the apex. Returns the
/// text, the cone face's id and the apex vertex's id.
fn with_apex_vertex_loop(step: &str, order: ApexBound) -> (String, u64, u64) {
    let map = entities(step);
    let cone = *map
        .iter()
        .find(|(_, body)| body.starts_with("CONICAL_SURFACE("))
        .expect("one cone")
        .0;
    let (&face, face_body) = map
        .iter()
        .find(|(_, body)| body.starts_with("ADVANCED_FACE(") && refs(body).last() == Some(&cone))
        .expect("the cone's face");
    let [bound, _] = refs(face_body)[..] else {
        panic!("one bound on the written cone face: {face_body}")
    };
    let edge_loop = refs(&map[&bound])[0];
    let uses = refs(&map[&edge_loop]);
    assert_eq!(uses.len(), 3, "{}", map[&edge_loop]);
    let edge_of = |oriented: u64| refs(&map[&oriented])[0];
    let seam = uses
        .iter()
        .map(|&oriented| edge_of(oriented))
        .find(|&edge| uses.iter().filter(|&&o| edge_of(o) == edge).count() == 2)
        .expect("a seam used twice");
    let rim: Vec<u64> = uses
        .iter()
        .copied()
        .filter(|&oriented| edge_of(oriented) != seam)
        .collect();
    let [rim] = rim[..] else {
        panic!("one rim use")
    };
    let rim_vertex = refs(&map[&edge_of(rim)])[0];
    let seam_vertices = &refs(&map[&seam])[..2];
    let apex = *seam_vertices
        .iter()
        .find(|&&vertex| vertex != rim_vertex)
        .expect("the seam's apex end");
    let seam_uses: Vec<u64> = uses
        .iter()
        .copied()
        .filter(|&oriented| edge_of(oriented) == seam)
        .collect();

    let mut text = replace_entity(step, edge_loop, &format!("EDGE_LOOP('', (#{rim}))"));
    text = drop_entities(&text, &[seam, seam_uses[0], seam_uses[1]]);
    let bounds = match order {
        ApexBound::Last => format!("#{bound}, #9002"),
        ApexBound::First => format!("#9002, #{bound}"),
    };
    let face_body = face_body.replacen(&format!("(#{bound})"), &format!("({bounds})"), 1);
    text = replace_entity(&text, face, &face_body);
    text = append_entities(
        &text,
        &format!("#9001 = VERTEX_LOOP('', #{apex});\n#9002 = FACE_BOUND('', #9001, .T.);\n"),
    );
    assert!(!text.contains(&format!("#{seam},")) && !text.contains(&format!("#{seam})")));
    (text, face, apex)
}

/// A 20 x 20 x 10 block with a radius 2 hole from its top down to z = 6,
/// ending in a 90 degree point whose apex is at (10, 10, 4).
fn drilled_block(topo: &mut Topology) -> SolidId {
    let block = make_box(topo, 20.0, 20.0, 10.0).unwrap();
    let tip = make_cone(topo, 0.0, 2.0, 2.0).unwrap();
    transform_solid(topo, tip, &Mat4::translation(10.0, 10.0, 4.0)).unwrap();
    let bore = make_cylinder(topo, 2.0, 7.0).unwrap();
    transform_solid(topo, bore, &Mat4::translation(10.0, 10.0, 6.0)).unwrap();
    let drill = boolean(topo, BooleanOp::Fuse, tip, bore).unwrap();
    boolean(topo, BooleanOp::Cut, block, drill).unwrap()
}

const DRILLED_VOLUME: f64 = 4000.0 - PI * 4.0 * (4.0 + 2.0 / 3.0);
const APEX: [f64; 3] = [10.0, 10.0, 4.0];

fn census(topo: &Topology, solid: SolidId) -> [usize; 3] {
    let mut census = [0; 3];
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => census[0] += 1,
            FaceSurface::Cylinder(_) => census[1] += 1,
            FaceSurface::Cone(_) => census[2] += 1,
            other => panic!("unexpected carrier {other:?}"),
        }
    }
    census
}

fn import_one(step: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(step, &mut topo).unwrap();
    assert_eq!(solids.len(), 1);
    (topo, solids[0])
}

fn assert_sound(topo: &Topology, solid: SolidId, volume: f64) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    for deflection in [0.01, 0.001] {
        let measured = solid_volume(topo, solid, deflection).unwrap();
        assert!(
            (measured - volume).abs() <= 1e-9 * volume,
            "{measured} vs {volume} at deflection {deflection}"
        );
    }
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
    remus_io::arena_io::serialize_solid(topo, solid).unwrap();
}

fn has_vertex_at(topo: &Topology, solid: SolidId, at: [f64; 3]) -> bool {
    solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .any(|vertex| {
            let point = topo.vertex(vertex).unwrap().point();
            (point - Point3::new(at[0], at[1], at[2])).length() < 1e-12
        })
}

#[test]
fn a_drill_point_bounded_by_an_apex_vertex_loop_imports_as_the_native_pointed_cone() {
    let mut source = Topology::new();
    let part = drilled_block(&mut source);
    let written = write_step(&source, &[part]).unwrap();
    let (native, native_solid) = import_one(&written);
    assert_eq!(census(&native, native_solid), [6, 1, 1]);

    for order in [ApexBound::Last, ApexBound::First] {
        let (step, _, _) = with_apex_vertex_loop(&written, order);
        assert!(step.contains("VERTEX_LOOP"));
        let (topo, solid) = import_one(&step);
        assert_sound(&topo, solid, DRILLED_VOLUME);
        // Analytic carriers stay analytic; the cone is the file's cone.
        assert_eq!(census(&topo, solid), [6, 1, 1]);
        assert_eq!(
            (topo.num_faces(), topo.num_edges(), topo.num_vertices()),
            (
                native.num_faces(),
                native.num_edges(),
                native.num_vertices()
            ),
            "the same layout as the writer's own pointed cone"
        );
        assert!(has_vertex_at(&topo, solid, APEX), "the apex vertex is kept");
        for (point, expected) in [
            ([10.0, 10.0, 4.5], PointClassification::Outside),
            ([10.0, 10.0, 3.9], PointClassification::Inside),
            ([11.2, 10.0, 5.0], PointClassification::Inside),
            ([10.8, 10.0, 5.0], PointClassification::Outside),
        ] {
            assert_eq!(
                classify_point(
                    &topo,
                    solid,
                    Point3::new(point[0], point[1], point[2]),
                    0.01,
                    1e-7
                )
                .unwrap(),
                expected,
                "{point:?}"
            );
        }
    }
}

#[test]
fn a_solid_cone_written_with_its_radius_at_the_rim_closes_at_its_apex() {
    let mut source = Topology::new();
    let cone = make_cone(&mut source, 4.0, 0.0, 3.0).unwrap();
    let written = write_step(&source, &[cone]).unwrap();
    let (step, _, _) = with_apex_vertex_loop(&written, ApexBound::Last);
    // The writer places the cone at its apex with radius 0. NIST places it
    // on the rim with the rim's radius: here z = 0, radius 4, axis -z, so the
    // apex lies 3 along the axis behind the placement.
    let map = entities(&step);
    let (&surface, body) = map
        .iter()
        .find(|(_, body)| body.starts_with("CONICAL_SURFACE("))
        .unwrap();
    let placement = refs(body)[0];
    let origin = refs(&map[&placement])[0];
    let semi_angle = body.rsplit_once(", ").unwrap().1.trim_end_matches(')');
    let mut step = replace_entity(
        &step,
        surface,
        &format!("CONICAL_SURFACE('', #{placement}, 4., {semi_angle})"),
    );
    step = replace_entity(&step, origin, "CARTESIAN_POINT('', (0., 0., 0.))");
    let (topo, solid) = import_one(&step);
    assert_sound(&topo, solid, PI * 16.0);
    let census = census(&topo, solid);
    assert_eq!(census, [1, 0, 1]);
    assert!(has_vertex_at(&topo, solid, [0.0, 0.0, 3.0]));
}

/// Every other vertex-loop layout is refused, typed, naming the loop, with
/// every live entity and the journal as they were (rolled-back slots stay
/// allocated, as `Topology::allocated_slot_count` documents); the same
/// arena then still accepts the supported one.
#[test]
fn unqualified_apex_vertex_loops_refuse_atomically() {
    let mut source = Topology::new();
    let part = drilled_block(&mut source);
    let written = write_step(&source, &[part]).unwrap();
    let (supported, face, apex) = with_apex_vertex_loop(&written, ApexBound::Last);
    let map = entities(&supported);

    // The loop vertex 1e-3 off the apex along the axis.
    let apex_point = refs(&map[&apex])[0];
    let off_apex = replace_entity(
        &supported,
        apex_point,
        "CARTESIAN_POINT('', (10., 10., 4.001))",
    );
    // Two vertex loops on the cone face.
    let twice = replace_entity(
        &supported,
        face,
        &map[&face].replacen("#9002)", "#9002, #9002)", 1),
    );
    // A vertex loop beside the rim of a planar face.
    let (&plane_face, plane_body) = map
        .iter()
        .find(|(_, body)| {
            body.starts_with("ADVANCED_FACE(")
                && map[refs(body).last().unwrap()].starts_with("PLANE(")
        })
        .unwrap();
    let plane = replace_entity(
        &supported,
        plane_face,
        &plane_body.replacen(')', ", #9002)", 1),
    );
    // A vertex loop as the cone face's only bound.
    let only = replace_entity(
        &supported,
        face,
        &format!(
            "ADVANCED_FACE('', (#9002), #{}, .F.)",
            refs(&map[&face]).last().unwrap()
        ),
    );

    let mut topo = Topology::new();
    let anchor = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let counts = |topo: &Topology| {
        (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
            topo.journal().len(),
        )
    };
    let before = counts(&topo);
    for (label, step, detail) in [
        ("off the apex", &off_apex, "from the cone's apex"),
        ("two vertex loops", &twice, "more than one vertex loop"),
        ("planar face", &plane, "carrier is not a cone"),
        ("vertex loop only", &only, "exactly one bound besides"),
    ] {
        assert_ne!(step, &supported, "{label}");
        let error = read_step(step, &mut topo).unwrap_err();
        assert!(
            matches!(&error, IoError::UnsupportedEntity { entity }
                if entity.starts_with("VERTEX_LOOP #9001") && entity.contains(detail)),
            "{label}: {error:?}"
        );
        assert_eq!(counts(&topo), before, "{label}");
    }

    let volume = solid_volume(&topo, anchor, 0.01).unwrap();
    assert!((volume - 6.0).abs() < 1e-9);
    let solids = read_step(&supported, &mut topo).unwrap();
    assert_eq!(solids.len(), 1);
    assert_sound(&topo, solids[0], DRILLED_VOLUME);
}

/// The writer's solid cone (radius 4 at `z = 0`, apex at `(0, 0, 3)`) with
/// its cone face closed by an apex vertex loop: the text and its entities.
fn cone_with_apex_loop() -> (String, BTreeMap<u64, String>) {
    let mut source = Topology::new();
    let cone = make_cone(&mut source, 4.0, 0.0, 3.0).unwrap();
    let written = write_step(&source, &[cone]).unwrap();
    let (step, _, _) = with_apex_vertex_loop(&written, ApexBound::Last);
    let map = entities(&step);
    (step, map)
}

fn find(map: &BTreeMap<u64, String>, prefix: &str) -> (u64, String) {
    let mut found = map.iter().filter(|(_, body)| body.starts_with(prefix));
    let (&id, body) = found.next().unwrap_or_else(|| panic!("no {prefix}"));
    assert!(found.next().is_none(), "more than one {prefix}");
    (id, body.clone())
}

/// The cone face's id and its rim bound's id.
fn cone_face(map: &BTreeMap<u64, String>) -> (u64, u64) {
    let (surface, _) = find(map, "CONICAL_SURFACE(");
    let (&face, body) = map
        .iter()
        .find(|(_, body)| body.starts_with("ADVANCED_FACE(") && refs(body).last() == Some(&surface))
        .unwrap();
    (face, refs(body)[0])
}

type Counts = (usize, usize, usize, usize, usize, usize, usize);

fn counts(topo: &Topology) -> Counts {
    (
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
        topo.journal().len(),
    )
}

/// Reads `step` into an arena holding another body and returns the refusal,
/// checking the arena is as it was.
fn refusal(step: &str) -> IoError {
    let mut topo = Topology::new();
    make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let before = counts(&topo);
    let error = read_step(step, &mut topo).unwrap_err();
    assert_eq!(counts(&topo), before, "{error}");
    error
}

fn assert_refused(step: &str, label: &str, detail: &str) {
    let error = refusal(step);
    assert!(
        matches!(&error, IoError::UnsupportedEntity { entity }
            if entity.starts_with("VERTEX_LOOP #9001") && entity.contains(detail)),
        "{label}: {error:?}"
    );
}

/// The solid a closed cone lands in is strictly validated: a rim bound
/// written the wrong way round, and a shell of two copies of the cone face
/// (one reversed) sharing the apex loop, refuse typed instead of returning
/// an invalid solid.
#[test]
fn a_cone_closed_at_its_apex_lands_only_in_a_valid_solid() {
    let (step, map) = cone_with_apex_loop();
    let (face, rim_bound) = cone_face(&map);
    let (topo, solid) = import_one(&step);
    assert_sound(&topo, solid, PI * 16.0);

    let flipped = replace_entity(
        &step,
        rim_bound,
        &map[&rim_bound].replacen(".T.)", ".F.)", 1),
    );
    assert_refused(&flipped, "flipped rim bound", "strict validation");

    let (shell, shell_body) = find(&map, "CLOSED_SHELL(");
    let copy = match map[&face].strip_suffix(".T.)") {
        Some(head) => format!("{head}.F.)"),
        None => format!("{}.T.)", map[&face].strip_suffix(".F.)").unwrap()),
    };
    let doubled = replace_entity(
        &append_entities(&step, &format!("#9010 = {copy};\n")),
        shell,
        &format!("CLOSED_SHELL('', (#{face}, #9010))"),
    );
    assert_ne!(shell_body, format!("CLOSED_SHELL('', (#{face}, #9010))"));
    assert_refused(
        &doubled,
        "two cone faces on one apex loop",
        "strict validation",
    );
}

/// Each reading may be within the tolerance and their sum not: a rim
/// centre `9e-8` off the axis with a radius `9e-8` too large, or an exact
/// rim whose vertex lies `2e-6` off it under a declared `1e-5`
/// uncertainty, would put the rim or the new seam more than `1e-7` off the
/// cone, and refuse. Sums within the tolerance still close.
#[test]
fn a_rim_or_seam_off_the_cone_past_the_tolerance_refuses() {
    let (step, map) = cone_with_apex_loop();
    let (circle, circle_body) = find(&map, "CIRCLE(");
    let placement = refs(&circle_body)[0];
    let centre = refs(&map[&placement])[0];
    let (rim_edge, _) = map
        .iter()
        .find(|(_, body)| body.starts_with("EDGE_CURVE(") && refs(body)[2] == circle)
        .map(|(id, body)| (*id, body.clone()))
        .unwrap();
    let vertex = refs(&map[&rim_edge])[0];
    let point = refs(&map[&vertex])[0];
    // The centre moved `offset` along x and the radius grown by `offset`,
    // the rim's vertex kept on the moved circle: the rim lies `2 offset`
    // off the cone at that vertex.
    let moved = |offset: f64| {
        let mut text = replace_entity(
            &step,
            centre,
            &format!("CARTESIAN_POINT('', ({offset:e}, 0., 0.))"),
        );
        text = replace_entity(
            &text,
            point,
            &format!("CARTESIAN_POINT('', ({:.17e}, 0., 0.))", 4.0 + 2.0 * offset),
        );
        replace_entity(
            &text,
            circle,
            &format!("CIRCLE('', #{placement}, {:.17e})", 4.0 + offset),
        )
    };
    assert_refused(
        &moved(9e-8),
        "rim off the cone",
        "whole parallel of the cone",
    );
    // A rim 4e-8 off the cone at its vertex closes, a valid solid within
    // that rim's change of the cone's volume.
    let (topo, solid) = import_one(&moved(2e-8));
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let volume = solid_volume(&topo, solid, 0.01).unwrap();
    assert!((volume - PI * 16.0).abs() < 1e-6, "{volume}");

    let (uncertainty, uncertainty_body) = find(&map, "UNCERTAINTY_MEASURE_WITH_UNIT(");
    let loose = replace_entity(
        &step,
        uncertainty,
        &uncertainty_body.replacen("1.E-07", "1.E-05", 1),
    );
    assert_ne!(loose, step);
    let off_rim = replace_entity(&loose, point, "CARTESIAN_POINT('', (4.000002, 0., 0.))");
    let error = refusal(&off_rim);
    assert!(
        matches!(&error, IoError::UnsupportedEntity { entity } if entity.contains("seam")),
        "{error:?}"
    );
}

/// The cone's STEP reference radius must not be negative (ISO 10303-42).
#[test]
fn a_cone_with_a_negative_reference_radius_is_not_closed() {
    let (step, map) = cone_with_apex_loop();
    let (surface, body) = find(&map, "CONICAL_SURFACE(");
    let negative = replace_entity(&step, surface, &body.replacen("0.0E0", "-4.", 1));
    assert_ne!(negative, step);
    assert_refused(&negative, "negative radius", "negative reference radius");
}

/// The rim with a `SURFACE_CURVE` whose cone pcurve is the line `v = v_step`
/// running down in `u` from `3π/2` (where the writer's circle starts, read
/// in the cone's frame), as the file would write it.
fn with_rim_pcurve(step: &str, map: &BTreeMap<u64, String>, v_step: f64) -> String {
    let (surface, _) = find(map, "CONICAL_SURFACE(");
    let (circle, _) = find(map, "CIRCLE(");
    let (&rim_edge, rim_body) = map
        .iter()
        .find(|(_, body)| body.starts_with("EDGE_CURVE(") && refs(body)[2] == circle)
        .unwrap();
    let text = append_entities(
        step,
        &format!(
            "#9010 = CARTESIAN_POINT('', ({:.17e}, {v_step:.17e}));\n\
             #9011 = DIRECTION('', (-1., 0.));\n\
             #9012 = VECTOR('', #9011, 1.);\n\
             #9013 = LINE('', #9010, #9012);\n\
             #9014 = ( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() \
             REPRESENTATION_CONTEXT('2D SPACE','') );\n\
             #9015 = DEFINITIONAL_REPRESENTATION('', (#9013), #9014);\n\
             #9016 = PCURVE('', #{surface}, #9015);\n\
             #9017 = SURFACE_CURVE('', #{circle}, (#9016), .PCURVE_S1.);\n",
            1.5 * PI
        ),
    );
    replace_entity(
        &text,
        rim_edge,
        &rim_body.replacen(&format!("#{circle},"), "#9017,", 1),
    )
}

/// A rim pcurve is read in the kernel's cone chart: ISO 10303-42 reads `v`
/// along the axis from the placement, the kernel along the generator from
/// the apex. The rim lies at STEP `v = 3` on the writer's cone, placed at
/// its apex, and at `v = 0` on the same cone placed at the rim with
/// radius 4; both read as the kernel's `v = 5`. A pcurve off the rim still
/// refuses.
#[test]
fn a_rim_pcurve_reads_in_the_kernels_cone_chart() {
    let (step, map) = cone_with_apex_loop();
    let (surface, body) = find(&map, "CONICAL_SURFACE(");
    let placement = refs(&body)[0];
    let origin = refs(&map[&placement])[0];
    let semi_angle = body.rsplit_once(", ").unwrap().1.trim_end_matches(')');
    let at_rim = replace_entity(
        &replace_entity(
            &step,
            surface,
            &format!("CONICAL_SURFACE('', #{placement}, 4., {semi_angle})"),
        ),
        origin,
        "CARTESIAN_POINT('', (0., 0., 0.))",
    );
    for (label, text, v_step) in [("apex placed", &step, 3.0), ("rim placed", &at_rim, 0.0)] {
        let with_pcurve = with_rim_pcurve(text, &map, v_step);
        let (topo, solid) = import_one(&with_pcurve);
        assert_sound(&topo, solid, PI * 16.0);
        let cone = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
            .unwrap();
        let pcurves = topo.pcurves_for_face(cone);
        assert_eq!(pcurves.len(), 1, "{label}: only the rim carries one");
        let pcurve = pcurves[0].2;
        for t in [pcurve.t_start(), pcurve.t_end()] {
            let uv = pcurve.evaluate(t);
            assert!((uv.y() - 5.0).abs() < 1e-12, "{label}: v = {}", uv.y());
            let point = topo
                .face(cone)
                .unwrap()
                .surface()
                .evaluate(uv.x(), uv.y())
                .unwrap();
            assert!(
                (point - Point3::new(4.0, 0.0, 0.0)).length() < 1e-9,
                "{label}: {point:?}"
            );
        }

        let off = with_rim_pcurve(text, &map, v_step + 1.0);
        assert!(
            matches!(refusal(&off), IoError::ParseError { .. }),
            "{label}: a pcurve off the rim"
        );
    }
}

/// The same chart reading on the writer's own pointed cone, whose face
/// carries the seam and no vertex loop: a cone pcurve at STEP `v = 3` reads
/// as the kernel's `v = 5` there too.
#[test]
fn a_rim_pcurve_on_a_seamed_cone_reads_in_the_kernels_cone_chart() {
    let mut source = Topology::new();
    let cone = make_cone(&mut source, 4.0, 0.0, 3.0).unwrap();
    let written = write_step(&source, &[cone]).unwrap();
    let map = entities(&written);
    let (topo, solid) = import_one(&with_rim_pcurve(&written, &map, 3.0));
    assert_sound(&topo, solid, PI * 16.0);
}
