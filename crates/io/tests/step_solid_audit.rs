//! STEP solids that contradict themselves: a face missing from the shell,
//! faces whose `same_sense` points their normal into the material, and edges
//! that leave the surface of a face they bound.
//!
//! Each import succeeded and said nothing, while the body measured wrong: a
//! 60 x 40 x 20 mm block with a bore and one side face turned read 30 492 mm^3
//! instead of 45 738. The reader still builds the file as written, and now
//! reports what it found.
//!
//! The files are written here from bodies the kernel builds, then edited as
//! text. The controls are the same files unedited, faces whose sense and
//! surface normal are turned together (which means nothing), a shell whose
//! faces share no edge, and corpus files whose LOOPS contradict their faces
//! while the normals, and so the volumes, are right.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::fmt::Write as _;
use std::path::Path;

use remus_io::step::{
    StepImportDiagnostic, read_step_structure, read_step_with_report, write_step,
};
use remus_math::diagnostic::ToDiagnostic;
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::shell_op::shell;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;

const BLOCK: f64 = 60.0 * 40.0 * 20.0;
const BORE: f64 = std::f64::consts::PI * 36.0 * 20.0;

/// A 60 x 40 x 20 block with a 12 mm bore through it, as STEP text.
fn bored_block() -> String {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 60.0, 40.0, 20.0).unwrap();
    let drill = make_cylinder(&mut topo, 6.0, 30.0).unwrap();
    transform_solid(&mut topo, drill, &Mat4::translation(30.0, 20.0, -5.0)).unwrap();
    let bored = boolean(&mut topo, BooleanOp::Cut, block, drill).unwrap();
    write_step(&topo, &[bored]).unwrap()
}

/// A 20 mm cube with a closed 14 mm cubic void.
fn hollow_cube() -> String {
    let mut topo = Topology::new();
    let cube = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let hollow = shell(&mut topo, cube, 3.0, &[]).unwrap();
    write_step(&topo, &[hollow]).unwrap()
}

/// Every `#id = TYPE(...);` statement of `file` whose type is `kind`, as
/// (entity number, byte range of the statement).
fn statements(file: &str, kind: &str) -> Vec<(u64, std::ops::Range<usize>)> {
    let mut found = Vec::new();
    let mut at = 0;
    for line in file.split_inclusive('\n') {
        let range = at..at + line.len();
        at = range.end;
        let Some((id, rest)) = line.split_once('=') else {
            continue;
        };
        if let Some(id) = id.trim().strip_prefix('#')
            && rest.trim_start().starts_with(&format!("{kind}("))
        {
            found.push((id.parse().unwrap(), range));
        }
    }
    assert!(!found.is_empty(), "no {kind} in the file");
    found
}

/// `statement` with its last logical (`.T.` / `.F.`) turned.
fn turned(statement: &str) -> String {
    let at = statement.rfind(".T.").max(statement.rfind(".F.")).unwrap();
    let other = if &statement[at..at + 3] == ".T." {
        ".F."
    } else {
        ".T."
    };
    format!("{}{other}{}", &statement[..at], &statement[at + 3..])
}

/// `file` with the trailing logical of the given statements turned.
fn turn(file: &str, mut ranges: Vec<std::ops::Range<usize>>) -> String {
    ranges.sort_by_key(|range| std::cmp::Reverse(range.start));
    let mut out = file.to_owned();
    for range in ranges {
        let statement = turned(&out[range.clone()]);
        out.replace_range(range, &statement);
    }
    out
}

/// The faces of `file` on a surface of type `kind`.
fn faces_on(file: &str, kind: &str) -> Vec<(u64, std::ops::Range<usize>)> {
    let surfaces: Vec<String> = statements(file, kind)
        .into_iter()
        .map(|(id, _)| format!("#{id},."))
        .collect();
    statements(file, "ADVANCED_FACE")
        .into_iter()
        .filter(|(_, range)| {
            let statement = file[range.clone()].replace(' ', "");
            surfaces.iter().any(|surface| statement.contains(surface))
        })
        .collect()
}

struct Read {
    volume: f64,
    diagnostics: Vec<StepImportDiagnostic>,
}

fn read(file: &str) -> Read {
    let mut topo = Topology::new();
    let result = read_step_with_report(file, &mut topo).unwrap();
    let [solid] = result.solids() else {
        panic!("one solid expected");
    };
    let read = Read {
        volume: mass_properties(&topo, *solid).unwrap().mass,
        diagnostics: result.diagnostics().to_vec(),
    };
    // The structure reader reports the same.
    let mut topo = Topology::new();
    let structure = read_step_structure(file, &mut topo).unwrap();
    assert_eq!(structure.diagnostics, read.diagnostics);
    read
}

/// The one `FaceNormalsInward` diagnostic: (lowest face, inward, faces).
fn inward(read: &Read) -> (u64, usize, usize) {
    let [
        diagnostic @ StepImportDiagnostic::FaceNormalsInward {
            face_entity,
            edge_curve_entity,
            inward_face_count,
            face_count,
            ..
        },
    ] = read.diagnostics.as_slice()
    else {
        panic!("one inward report expected, got {:?}", read.diagnostics);
    };
    assert_eq!(diagnostic.diagnostic().code(), "step_face_normals_inward");
    assert_eq!(diagnostic.edge_curve_entity(), *edge_curve_entity);
    assert_ne!(*edge_curve_entity, 0);
    (*face_entity, *inward_face_count, *face_count)
}

#[test]
fn a_consistent_body_reports_nothing() {
    let block = read(&bored_block());
    assert!((block.volume - (BLOCK - BORE)).abs() < 1e-6);
    assert_eq!(block.diagnostics, []);

    let hollow = read(&hollow_cube());
    assert!((hollow.volume - (8000.0 - 14.0_f64.powi(3))).abs() < 1e-6);
    assert_eq!(hollow.diagnostics, []);
}

#[test]
fn each_single_face_turned_inward_is_reported() {
    let file = bored_block();
    let faces = statements(&file, "ADVANCED_FACE");
    assert_eq!(faces.len(), 7);
    for (face, range) in &faces {
        let read = read(&turn(&file, vec![range.clone()]));
        assert_eq!(inward(&read), (*face, 1, 7));
    }
    // The bore wall alone, turned: the volume gains what it should lose.
    let [(bore, range)] = &faces_on(&file, "CYLINDRICAL_SURFACE")[..] else {
        panic!("one bore wall expected");
    };
    let read = read(&turn(&file, vec![range.clone()]));
    assert_eq!(inward(&read).0, *bore);
    assert!((read.volume - (BLOCK - BORE)).abs() > 1000.0);
}

#[test]
fn a_shell_written_inside_out_is_reported() {
    let file = bored_block();
    let senses: Vec<_> = statements(&file, "ADVANCED_FACE");
    let first = senses.iter().map(|(id, _)| *id).min().unwrap();
    let mut ranges: Vec<_> = senses.into_iter().map(|(_, range)| range).collect();
    // The senses alone, against every loop.
    let read_senses = read(&turn(&file, ranges.clone()));
    assert_eq!(inward(&read_senses), (first, 7, 7));
    // Senses and loops together: every face agrees with itself, every edge
    // is used once each way, and the whole shell faces inward.
    for kind in ["FACE_OUTER_BOUND", "FACE_BOUND"] {
        ranges.extend(statements(&file, kind).into_iter().map(|(_, range)| range));
    }
    let read_all = read(&turn(&file, ranges));
    assert_eq!(inward(&read_all), (first, 7, 7));
    assert!((read_all.volume + (BLOCK - BORE)).abs() < 1e-6);
}

#[test]
fn a_void_wound_outward_is_reported() {
    let file = hollow_cube();
    let void = statements(&file, "ORIENTED_CLOSED_SHELL");
    let read = read(&turn(
        &file,
        void.into_iter().map(|(_, range)| range).collect(),
    ));
    let (_, inward_faces, faces) = inward(&read);
    assert_eq!((inward_faces, faces), (6, 12));
    assert!((read.volume - (8000.0 + 14.0_f64.powi(3))).abs() < 1e-6);
}

#[test]
fn a_missing_face_is_reported() {
    let file = bored_block();
    let [(shell_id, shell)] = &statements(&file, "CLOSED_SHELL")[..] else {
        panic!("one shell expected");
    };
    for (face, _) in statements(&file, "ADVANCED_FACE") {
        let statement = &file[shell.clone()];
        let reference = format!("#{face}");
        let (open, list) = statement.split_once("(#").unwrap();
        let kept: Vec<String> = format!("#{}", list.split(')').next().unwrap())
            .split(',')
            .map(|item| item.trim().to_owned())
            .filter(|item| *item != reference)
            .collect();
        assert_eq!(kept.len(), 6);
        let mut edited = file.clone();
        edited.replace_range(shell.clone(), &format!("{open}({}));\n", kept.join(",")));
        let read = read(&edited);
        let [
            diagnostic @ StepImportDiagnostic::ShellNotClosed {
                solid_entity,
                edge_curve_entity,
                open_edge_count,
            },
        ] = read.diagnostics.as_slice()
        else {
            panic!(
                "shell #{shell_id}: one open report, got {:?}",
                read.diagnostics
            );
        };
        assert_eq!(diagnostic.diagnostic().code(), "step_shell_not_closed");
        assert_eq!(*solid_entity, statements(&file, "MANIFOLD_SOLID_BREP")[0].0);
        assert_ne!(*edge_curve_entity, 0);
        // A side, the bore wall (two circles) or a pierced face.
        assert!([4, 2, 5].contains(open_edge_count), "{open_edge_count}");
    }
}

/// A cube whose six faces each carry their own four edges: no edge is
/// shared, yet every one lies on its neighbour's, so the shell is closed.
/// `depth` below 10 leaves the top face short of the walls.
fn unshared_cube(depth: f64) -> String {
    let mut data = String::new();
    let mut next = 100;
    let mut emit = |text: String| {
        next += 1;
        writeln!(data, "#{next}={text};").unwrap();
        next
    };
    let point = |p: [f64; 3]| format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", p[0], p[1], p[2]);
    let direction = |d: [f64; 3]| format!("DIRECTION('',({:?},{:?},{:?}))", d[0], d[1], d[2]);
    let e = |axis: usize, value: f64| {
        let mut v = [0.0; 3];
        v[axis] = value;
        v
    };
    let mut faces = Vec::new();
    for axis in 0..3 {
        for high in [false, true] {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let top = axis == 2 && high;
            let level = if !high {
                0.0
            } else if top {
                depth
            } else {
                10.0
            };
            // Counter-clockwise seen from outside.
            let mut square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
            if !high {
                square.reverse();
            }
            let corners = square.map(|[a, b]| {
                let mut p = e(axis, level);
                p[u] = a;
                p[v] = b;
                p
            });
            let points = corners.map(|p| emit(point(p)));
            let vertices = points.map(|p| emit(format!("VERTEX_POINT('',#{p})")));
            let mut edges = Vec::new();
            for i in 0..4 {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                let along = std::array::from_fn(|k| (b[k] - a[k]) / 10.0);
                let d = emit(direction(along));
                let vector = emit(format!("VECTOR('',#{d},1.)"));
                let line = emit(format!("LINE('',#{},#{vector})", points[i]));
                let edge = emit(format!(
                    "EDGE_CURVE('',#{},#{},#{line},.T.)",
                    vertices[i],
                    vertices[(i + 1) % 4]
                ));
                edges.push(format!(
                    "#{}",
                    emit(format!("ORIENTED_EDGE('',*,*,#{edge},.T.)"))
                ));
            }
            let normal = emit(direction(e(axis, if high { 1.0 } else { -1.0 })));
            let reference = emit(direction(e(u, 1.0)));
            let frame = emit(format!(
                "AXIS2_PLACEMENT_3D('',#{},#{normal},#{reference})",
                points[0]
            ));
            let plane = emit(format!("PLANE('',#{frame})"));
            let edge_loop = emit(format!("EDGE_LOOP('',({}))", edges.join(",")));
            let bound = emit(format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
            faces.push(format!(
                "#{}",
                emit(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
            ));
        }
    }
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\n\
         DATA;\n{data}\
         #1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
         #2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
         #3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n\
         #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) \
         REPRESENTATION_CONTEXT('',''));\n\
         #5=CLOSED_SHELL('',({}));\n\
         #6=MANIFOLD_SOLID_BREP('',#5);\n\
         #7=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#6),#4);\n\
         ENDSEC;\nEND-ISO-10303-21;\n",
        faces.join(",")
    )
}

#[test]
fn unshared_edges_close_a_shell_only_where_they_coincide() {
    let closed = read(&unshared_cube(10.0));
    assert!((closed.volume - 1000.0).abs() < 1e-9);
    assert_eq!(closed.diagnostics, []);

    let ajar = read(&unshared_cube(9.99));
    // The four edges of the top face, and the four of the walls under it.
    assert!(
        matches!(
            ajar.diagnostics.as_slice(),
            [StepImportDiagnostic::ShellNotClosed {
                open_edge_count: 8,
                ..
            }]
        ),
        "{:?}",
        ajar.diagnostics
    );
}

/// Every STEP file of the fixture corpus that reads, foreign and own: the
/// bowed band below is the one real contradiction in it. The loops of some
/// (`lipfuse_lip`, `oring_nested_holes`) contradict their neighbours', which
/// validation reports, but every normal is right and so is the volume; and
/// `iso_cone_lower_nappe` bounds a cone below its apex.
#[test]
fn the_corpus_holds_one_contradiction() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let mut read_files = std::collections::BTreeSet::new();
    let mut reported = Vec::new();
    for directory in [data.clone(), data.join("step_structure")] {
        for entry in std::fs::read_dir(directory).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().is_none_or(|extension| extension != "step") {
                continue;
            }
            let name = path.file_name().unwrap().to_string_lossy().into_owned();
            let file = std::fs::read_to_string(&path).unwrap();
            let mut topo = Topology::new();
            let Ok(result) = read_step_with_report(&file, &mut topo) else {
                continue;
            };
            let audited = |diagnostic: &&StepImportDiagnostic| {
                matches!(
                    diagnostic,
                    StepImportDiagnostic::ShellNotClosed { .. }
                        | StepImportDiagnostic::FaceNormalsInward { .. }
                        | StepImportDiagnostic::EdgesOffFaces { .. }
                )
            };
            if result.diagnostics().iter().any(|d| audited(&d)) {
                reported.push(name.clone());
            }
            read_files.insert(name);
        }
    }
    for name in [
        "lipfuse_lip.step",
        "oring_nested_holes.step",
        "iso_cone_lower_nappe.step",
        "shapr3d_hammer_holder.step",
    ] {
        assert!(read_files.contains(name), "{name}");
    }
    assert_eq!(reported, ["openzcad_e_nurbs_fillet_plate.step"]);
}

/// The one `EdgesOffFaces` diagnostic: (face, edge uses, gap).
fn off_faces(read: &Read) -> (u64, usize, f64) {
    let [
        diagnostic @ StepImportDiagnostic::EdgesOffFaces {
            face_entity,
            edge_curve_entity,
            gap_mm,
            edge_count,
            ..
        },
    ] = read.diagnostics.as_slice()
    else {
        panic!("one gap report expected, got {:?}", read.diagnostics);
    };
    assert_eq!(diagnostic.diagnostic().code(), "step_edges_off_faces");
    assert_ne!(*edge_curve_entity, 0);
    (*face_entity, *edge_count, *gap_mm)
}

/// `file` without its `PCURVE`s: every edge keeps its 3-D curve alone, as
/// exporters write that emit none.
fn without_pcurves(file: &str) -> String {
    let mut curves = std::collections::HashMap::new();
    for kind in ["SURFACE_CURVE", "SEAM_CURVE", "INTERSECTION_CURVE"] {
        if !file.contains(&format!("{kind}(")) {
            continue;
        }
        for (id, range) in statements(file, kind) {
            let curve = file[range].split('#').nth(2).unwrap();
            let curve: String = curve.chars().take_while(char::is_ascii_digit).collect();
            curves.insert(format!("#{id}"), format!("#{curve}"));
        }
    }
    let mut out = file.to_owned();
    let mut edges = statements(file, "EDGE_CURVE");
    edges.reverse();
    for (_, range) in edges {
        let statement = &file[range.clone()];
        let edited: Vec<String> = statement
            .split(',')
            .map(|slot| {
                curves
                    .get(slot.trim())
                    .cloned()
                    .unwrap_or_else(|| slot.to_owned())
            })
            .collect();
        out.replace_range(range, &edited.join(","));
    }
    out
}

/// The bore wall's cylinder written 0.5 mm larger than the circles that
/// bound it.
#[test]
fn a_surface_off_the_edges_that_bound_it_is_reported() {
    let file = without_pcurves(&bored_block());
    assert_eq!(read(&file).diagnostics, []);

    let [(cylinder, range)] = &statements(&file, "CYLINDRICAL_SURFACE")[..] else {
        panic!("one cylinder expected");
    };
    let mut wide = file.clone();
    let statement = file[range.clone()].rsplit_once(',').unwrap().0;
    wide.replace_range(range.clone(), &format!("{statement},6.5);\n"));
    let (face, edges, gap) = off_faces(&read(&wide));
    assert_eq!(
        face,
        faces_on(&file, "CYLINDRICAL_SURFACE")[0].0,
        "{cylinder}"
    );
    assert!((gap - 0.5).abs() < 1e-9, "{gap}");
    // Both rims and both uses of the seam between them.
    assert!((2..=4).contains(&edges), "{edges}");

    // Within the uncertainty the file declares, nothing is reported.
    let (before, after) = wide
        .split_once("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(")
        .unwrap();
    let (_, after) = after.split_once(')').unwrap();
    let loose = format!("{before}UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0){after}");
    assert_eq!(read(&loose).diagnostics, []);
}

/// The caps of this foreign part are straight between points of a B-spline
/// band that bows 1.06 mm past the chord: the band and the caps do not meet,
/// and the part's volume is 9 500 or 9 540 mm^3 depending on which is read.
#[test]
fn chords_across_a_bowed_band_are_reported() {
    let file = include_str!("data/openzcad_e_nurbs_fillet_plate.step");
    let (_, _, gap) = off_faces(&read(file));
    assert!((gap - 1.060_660_171_779_821_2).abs() < 1e-9, "{gap}");
}
