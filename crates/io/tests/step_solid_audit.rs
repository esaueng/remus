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
//! surface normal are turned together (which means nothing), shells whose
//! faces share no edge, however each face states its own, thin fins in every
//! face order, and corpus files whose LOOPS contradict their faces while the
//! normals, and so the volumes, are right.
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
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::shell_op::shell;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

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

/// A STEP file written entity by entity, whose faces share nothing.
struct Unshared {
    data: String,
    next: u64,
    faces: Vec<String>,
    /// How far along x everything stands.
    x: f64,
}

fn triple([x, y, z]: [f64; 3]) -> String {
    format!("({x:?},{y:?},{z:?})")
}

impl Unshared {
    const fn new(x: f64) -> Self {
        Self {
            data: String::new(),
            next: 100,
            faces: Vec::new(),
            x,
        }
    }

    fn emit(&mut self, text: &str) -> u64 {
        self.next += 1;
        writeln!(self.data, "#{}={text};", self.next).unwrap();
        self.next
    }

    fn point(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        let p = [x + self.x, y, z];
        self.emit(&format!("CARTESIAN_POINT('',{})", triple(p)))
    }

    fn vertex(&mut self, p: [f64; 3]) -> u64 {
        let point = self.point(p);
        self.emit(&format!("VERTEX_POINT('',#{point})"))
    }

    fn frame(&mut self, origin: [f64; 3], axis: [f64; 3], reference: [f64; 3]) -> u64 {
        let origin = self.point(origin);
        let [axis, reference] =
            [axis, reference].map(|d| self.emit(&format!("DIRECTION('',{})", triple(d))));
        self.emit(&format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    /// An `EDGE_CURVE` along a straight line.
    fn line(&mut self, [from, to]: [u64; 2], [a, b]: [[f64; 3]; 2]) -> u64 {
        let along: [f64; 3] = std::array::from_fn(|k| b[k] - a[k]);
        let length = along.iter().map(|x| x * x).sum::<f64>().sqrt();
        let start = self.point(a);
        let direction = self.emit(&format!(
            "DIRECTION('',{})",
            triple(along.map(|x| x / length))
        ));
        let vector = self.emit(&format!("VECTOR('',#{direction},1.)"));
        let line = self.emit(&format!("LINE('',#{start},#{vector})"));
        self.emit(&format!("EDGE_CURVE('',#{from},#{to},#{line},.T.)"))
    }

    /// A face with one outer bound, of (edge, orientation) uses.
    fn face(&mut self, surface: &str, uses: &[(u64, bool)]) {
        let uses: Vec<String> = uses
            .iter()
            .map(|&(edge, forward)| {
                let sense = if forward { ".T." } else { ".F." };
                let used = self.emit(&format!("ORIENTED_EDGE('',*,*,#{edge},{sense})"));
                format!("#{used}")
            })
            .collect();
        let surface = self.emit(surface);
        let edge_loop = self.emit(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = self.emit(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
        let face = self.emit(&format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"));
        self.faces.push(format!("#{face}"));
    }

    /// A planar face with `corners` counter-clockwise about `normal`, and
    /// vertices and edges of its own, every other one stated against its use.
    fn polygon(&mut self, corners: &[[f64; 3]], normal: [f64; 3], reference: [f64; 3]) {
        let vertices: Vec<u64> = corners.iter().map(|&p| self.vertex(p)).collect();
        let uses: Vec<(u64, bool)> = (0..corners.len())
            .map(|i| {
                let next = (i + 1) % corners.len();
                let forward = i % 2 == 0;
                let [from, to] = if forward { [i, next] } else { [next, i] };
                let ends = [vertices[from], vertices[to]];
                (self.line(ends, [corners[from], corners[to]]), forward)
            })
            .collect();
        let frame = self.frame(corners[0], normal, reference);
        self.face(&format!("PLANE('',#{frame})"), &uses);
    }

    fn finish(self) -> String {
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\n\
             DATA;\n{}\
             #1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n\
             #2=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n\
             #3=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n\
             #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) \
             REPRESENTATION_CONTEXT('',''));\n\
             #5=CLOSED_SHELL('',({}));\n\
             #6=MANIFOLD_SOLID_BREP('',#5);\n\
             #7=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#6),#4);\n\
             ENDSEC;\nEND-ISO-10303-21;\n",
            self.data,
            self.faces.join(",")
        )
    }
}

/// A 10 mm cube of `n` x `n` squares a side, none of which shares an edge
/// with another, though every edge lies on its neighbour's: the shell is
/// closed. `depth` below 10 leaves the top short of the walls. `cut` holds
/// the corners that the first square of the `x = 10` side alone has along one
/// edge: how far along it each is, and how far off it.
fn unshared_cube(n: u32, depth: f64, cut: &[[f64; 2]]) -> String {
    let mut file = Unshared::new(0.0);
    let unit = |axis: usize, value: f64| {
        let mut v = [0.0; 3];
        v[axis] = value;
        v
    };
    let size = 10.0 / f64::from(n);
    for axis in 0..3 {
        for high in [false, true] {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let level = match (high, axis) {
                (false, _) => 0.0,
                (true, 2) => depth,
                (true, _) => 10.0,
            };
            for (i, j) in (0..n).flat_map(|i| (0..n).map(move |j| (i, j))) {
                let [a, b] = [i, j].map(|k| [f64::from(k) * size, f64::from(k + 1) * size]);
                // Counter-clockwise seen from outside.
                let mut square = vec![[a[0], b[0]], [a[1], b[0]], [a[1], b[1]], [a[0], b[1]]];
                if (high, axis, i, j) == (true, 0, 0, 0) {
                    square.splice(1..1, cut.iter().copied());
                }
                if !high {
                    square.reverse();
                }
                let corners: Vec<[f64; 3]> = square
                    .into_iter()
                    .map(|[a, b]| {
                        let mut p = unit(axis, level);
                        p[u] = a;
                        p[v] = b;
                        p
                    })
                    .collect();
                let normal = unit(axis, if high { 1.0 } else { -1.0 });
                file.polygon(&corners, normal, unit(u, 1.0));
            }
        }
    }
    file.finish()
}

fn open_edges(read: &Read) -> usize {
    let [
        StepImportDiagnostic::ShellNotClosed {
            open_edge_count, ..
        },
    ] = read.diagnostics.as_slice()
    else {
        panic!("one open report expected, got {:?}", read.diagnostics);
    };
    *open_edge_count
}

#[test]
fn unshared_edges_close_a_shell_only_where_they_coincide() {
    let closed = read(&unshared_cube(1, 10.0, &[]));
    assert!((closed.volume - 1000.0).abs() < 1e-9);
    assert_eq!(closed.diagnostics, []);

    // The four edges of the top face, and the four of the walls under it.
    assert_eq!(open_edges(&read(&unshared_cube(1, 9.99, &[]))), 8);
}

/// One face states an edge in two pieces, its neighbour in one: the shell is
/// as closed as before.
#[test]
fn an_unshared_edge_cut_on_one_side_only_closes_the_shell() {
    for at in [5.0, 0.13, 9.9] {
        let closed = read(&unshared_cube(1, 10.0, &[[at, 0.0]]));
        assert!((closed.volume - 1000.0).abs() < 1e-9);
        assert_eq!(closed.diagnostics, [], "cut at {at}");
    }
    // The corner 0.01 mm off the neighbour's edge leaves a sliver open: both
    // pieces and the whole edge.
    assert_eq!(
        open_edges(&read(&unshared_cube(1, 10.0, &[[5.0, 0.01]]))),
        3
    );
}

/// `file` with an uncertainty of 0.001 mm.
fn declaring(file: &str) -> String {
    file.replace(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT",
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
         GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8)) GLOBAL_UNIT",
    )
    .replace(
        "#5=CLOSED_SHELL",
        "#8=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.001),#1,\
         'distance_accuracy_value','');\n#5=CLOSED_SHELL",
    )
}

/// The cut nearer to the edge's end than the uncertainty the file declares:
/// the short piece is no larger than what may be off anywhere.
#[test]
fn a_cut_within_the_declared_uncertainty_of_an_end_closes_the_shell() {
    for at in [5e-4, 10.0 - 5e-4] {
        let closed = read(&declaring(&unshared_cube(1, 10.0, &[[at, 0.0]])));
        assert_eq!(closed.diagnostics, [], "cut at {at}");
    }
    let ajar = declaring(&unshared_cube(1, 9.99, &[]));
    assert_eq!(open_edges(&read(&ajar)), 8);
}

/// Notches in one face's edge deeper than the uncertainty the file declares
/// leave the shell open, though they be narrower. They do however their sides
/// are cut: steps shorter than the uncertainty alone leave no gap that
/// counts, but all of them do, and that the two sides lie on each other does
/// not fill what is between them.
#[test]
fn notches_deeper_than_the_declared_uncertainty_leave_the_shell_open() {
    let notched = |depth: f64, steps: u32, width: f64| {
        let mut corners = Vec::new();
        for notch in 0..6 {
            let at = f64::from(notch).mul_add(1.5, 1.0);
            let part = |k: u32| f64::from(k) / f64::from(steps);
            corners.extend((0..steps).map(|k| [at, depth * part(k)]));
            corners.extend((0..steps).map(|k| [width.mul_add(part(k), at), depth]));
            corners.extend((0..=steps).map(|k| [at + width, depth * part(steps - k)]));
        }
        read(&declaring(&unshared_cube(1, 10.0, &corners)))
    };
    // Six notches: their sides, and for the wide ones their floors and the
    // edge across them.
    assert_eq!(open_edges(&notched(3e-3, 1, 5e-4)), 6 * 2);
    assert_eq!(open_edges(&notched(3e-3, 1, 3e-3)), 6 * 3 + 1);
    // In four steps to a side, the first and the last of which keep to the
    // rest of the edge.
    assert_eq!(open_edges(&notched(3e-3, 4, 5e-4)), 6 * 10);
    assert_eq!(open_edges(&notched(3e-3, 4, 3e-3)), 6 * 10 + 1);
    for steps in [1, 4, 7] {
        // Not as deep, and slits.
        for (depth, width) in [(9e-4, 3e-3), (9e-4, 5e-4), (3e-3, 5e-5), (0.1, 5e-5)] {
            let closed = notched(depth, steps, width);
            assert_eq!(closed.diagnostics, [], "{depth} x {width} in {steps}");
        }
    }
}

/// A slot cut in the middle of a face is as open as one cut from its side,
/// whether it is that of a hole that a face tells by its bounds, and however
/// its sides are cut. A slit is not.
#[test]
fn a_narrow_hole_no_face_fills_leaves_the_shell_open() {
    let pierced = |length: f64, cuts: u32, width: f64| {
        let mut file = unshared_cube(1, 10.0, &[]);
        // The last face is the top one, its plane level at 10.
        let at = file.rfind("ADVANCED_FACE").unwrap();
        let at = file[..at].rfind('#').unwrap();
        let mut hole = Unshared::new(0.0);
        hole.next = 100_000;
        // Up one side, each of its edges as long, and back down the other.
        let up = (0..=cuts).map(|k| [3.0 + length * f64::from(k) / f64::from(cuts), 5.0 + width]);
        let down = up.clone().rev().map(|[x, _]| [x, 5.0]);
        let corners: Vec<[f64; 3]> = up.chain(down).map(|[x, y]| [x, y, 10.0]).collect();
        let count = corners.len();
        let vertices: Vec<u64> = corners.iter().map(|&p| hole.vertex(p)).collect();
        let uses: Vec<String> = (0..count)
            .map(|i| {
                let [from, to] = [i, (i + 1) % count];
                let ends = [vertices[from], vertices[to]];
                let edge = hole.line(ends, [corners[from], corners[to]]);
                let used = hole.emit(&format!("ORIENTED_EDGE('',*,*,#{edge},.T.)"));
                format!("#{used}")
            })
            .collect();
        let edge_loop = hole.emit(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = hole.emit(&format!("FACE_BOUND('',#{edge_loop},.T.)"));
        let face = file.split_off(at);
        file + &hole.data + &face.replacen("),#", &format!(",#{bound}),#"), 1)
    };
    for (length, cuts, width, open) in [
        (4.0, 1, 5e-5, 0),
        (4.0, 1, 5e-4, 2),
        (4.0, 1, 3e-3, 4),
        (1.2e-3, 3, 4.3e-4, 8),
        (8e-4, 2, 4.3e-4, 0),
    ] {
        let found = read(&declaring(&pierced(length, cuts, width)));
        let case = format!("{length} in {cuts} x {width}");
        if open == 0 {
            assert_eq!(found.diagnostics, [], "{case}");
        } else {
            assert_eq!(open_edges(&found), open, "{case}");
        }
    }
}

/// 5 400 faces that share no edge. Each is placed from its neighbours, not
/// by rays of its own, for which the work of one body would not reach.
#[test]
fn a_face_turned_among_thousands_that_share_no_edge_is_reported() {
    let file = unshared_cube(30, 10.0, &[]);
    let (face, range) = statements(&file, "ADVANCED_FACE").pop().unwrap();
    let mut topo = Topology::new();
    let edited = turn(&file, vec![range]);
    let result = read_step_with_report(&edited, &mut topo).unwrap();
    assert!(
        matches!(
            result.diagnostics(),
            [StepImportDiagnostic::FaceNormalsInward {
                face_entity,
                inward_face_count: 1,
                face_count: 5400,
                ..
            }] if *face_entity == face
        ),
        "{:?}",
        result.diagnostics()
    );
}

/// How the caps of [`unshared_drum`] state their circles.
#[derive(Debug, Clone, Copy)]
enum Rim {
    /// As the wall does: from the seam, once round.
    Same,
    /// Starting this far round from the seam.
    Turned(f64),
    /// As a rational quadratic spline from the seam.
    Spline,
    /// The same with its radius this much larger half way round.
    Bulged(f64),
}

/// A cylinder of radius 5 and height 8, `x` along the x axis, whose wall and
/// caps share no edge.
fn unshared_drum(rim: Rim, x: f64) -> String {
    const RADIUS: f64 = 5.0;
    let mut file = Unshared::new(x);
    let circle = |file: &mut Unshared, z: f64, turn: f64| {
        let start = file.vertex([RADIUS * turn.cos(), RADIUS * turn.sin(), z]);
        let frame = file.frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let circle = file.emit(&format!("CIRCLE('',#{frame},{RADIUS:?})"));
        let edge = file.emit(&format!("EDGE_CURVE('',#{start},#{start},#{circle},.T.)"));
        (start, edge)
    };
    let (bottom, low) = circle(&mut file, 0.0, 0.0);
    let (top, high) = circle(&mut file, 8.0, 0.0);
    let seam = file.line([bottom, top], [[RADIUS, 0.0, 0.0], [RADIUS, 0.0, 8.0]]);
    let frame = file.frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    file.face(
        &format!("CYLINDRICAL_SURFACE('',#{frame},{RADIUS:?})"),
        &[(low, true), (seam, true), (high, false), (seam, false)],
    );
    for (z, up) in [(0.0, -1.0), (8.0, 1.0)] {
        let edge = match rim {
            Rim::Same => circle(&mut file, z, 0.0).1,
            Rim::Turned(turn) => circle(&mut file, z, turn).1,
            Rim::Spline => spline_circle(&mut file, z, RADIUS, 0.0),
            Rim::Bulged(by) => spline_circle(&mut file, z, RADIUS, by),
        };
        let frame = file.frame([0.0, 0.0, z], [0.0, 0.0, up], [1.0, 0.0, 0.0]);
        file.face(&format!("PLANE('',#{frame})"), &[(edge, up > 0.0)]);
    }
    file.finish()
}

/// A full circle as four rational quadratic arcs, its point opposite the
/// start moved outward by `bulge`.
fn spline_circle(file: &mut Unshared, z: f64, r: f64, bulge: f64) -> u64 {
    let far = -r - bulge;
    let poles = [
        [r, 0.0],
        [r, r],
        [0.0, r],
        [far, r],
        [far, 0.0],
        [far, -r],
        [0.0, -r],
        [r, -r],
        [r, 0.0],
    ];
    let poles: Vec<String> = poles
        .iter()
        .map(|&[x, y]| format!("#{}", file.point([x, y, z])))
        .collect();
    let start = file.vertex([r, 0.0, z]);
    let side = std::f64::consts::FRAC_1_SQRT_2;
    let weights: Vec<String> = (0..9)
        .map(|i| format!("{:?}", if i % 2 == 0 { 1.0 } else { side }))
        .collect();
    let curve = file.emit(&format!(
        "(BOUNDED_CURVE() B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.) \
         B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.) CURVE() \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) \
         REPRESENTATION_ITEM(''))",
        poles.join(","),
        weights.join(",")
    ));
    file.emit(&format!("EDGE_CURVE('',#{start},#{start},#{curve},.T.)"))
}

#[test]
fn a_circle_stated_two_ways_closes_the_shell() {
    let volume = std::f64::consts::PI * 25.0 * 8.0;
    for rim in [
        Rim::Same,
        Rim::Turned(1.0),
        Rim::Turned(std::f64::consts::PI),
        Rim::Turned(6.0),
        Rim::Spline,
    ] {
        let drum = read(&unshared_drum(rim, 0.0));
        assert_eq!(drum.diagnostics, [], "{rim:?}");
        assert!(
            (drum.volume - volume).abs() < 1e-6 * volume,
            "{rim:?}: {}",
            drum.volume
        );
    }
    // Same ends, another curve between them.
    assert_eq!(open_edges(&read(&unshared_drum(Rim::Bulged(0.05), 0.0))), 4);
}

/// A 1 m heat sink with four fins 1 mm thick and 1 mm apart. A step off a
/// fin's side sized by its length lands past the next fin, and where the
/// first face listed was such a side, the whole body was reported inward.
#[test]
fn thin_fins_are_read_right_whichever_face_comes_first() {
    let mut topo = Topology::new();
    let mut sink = make_box(&mut topo, 1000.0, 7.0, 25.0).unwrap();
    for y in [1.0, 3.0, 5.0] {
        let slot = make_box(&mut topo, 1020.0, 1.0, 30.0).unwrap();
        transform_solid(&mut topo, slot, &Mat4::translation(-10.0, y, 5.0)).unwrap();
        sink = boolean(&mut topo, BooleanOp::Cut, sink, slot).unwrap();
    }
    let file = write_step(&topo, &[sink]).unwrap();
    let faces = statements(&file, "ADVANCED_FACE");
    let [(_, shell)] = &statements(&file, "CLOSED_SHELL")[..] else {
        panic!("one shell expected");
    };
    let mut order: Vec<String> = faces.iter().map(|(id, _)| format!("#{id}")).collect();
    let one_side = &faces[faces.len() / 2];
    for _ in 0..faces.len() {
        order.rotate_left(1);
        let (open, _) = file[shell.clone()].split_once("(#").unwrap();
        let listed = format!("{open}({}));\n", order.join(","));
        // The shell follows its faces, so their places in the text stay.
        assert!(shell.start > one_side.1.end);
        let mut edited = file.clone();
        edited.replace_range(shell.clone(), &listed);
        let sound = read(&edited);
        assert_eq!(sound.diagnostics, [], "first {}", order[0]);
        assert!((sound.volume - 1000.0 * (35.0 + 80.0)).abs() < 1e-3);
        let turned = read(&turn(&edited, vec![one_side.1.clone()]));
        assert_eq!(inward(&turned), (one_side.0, 1, faces.len()));
    }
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

/// `solid` turned out of the axes, then moved `x` along each of them.
fn placed(topo: &mut Topology, solid: SolidId, x: f64) {
    let turn = Mat4::rotation_x(0.4) * Mat4::rotation_z(1.1);
    transform_solid(topo, solid, &(Mat4::translation(x, x, x) * turn)).unwrap();
}

/// A cone's generators were read as points a unit from its apex, which are
/// rounded away far from the origin. Turned bodies are read as far out as an
/// edge's own tolerance holds the rounding, one along the axes further.
#[test]
fn a_sound_body_far_from_the_origin_reports_nothing() {
    for x in [1e9, 1e12] {
        let mut topo = Topology::new();
        let frustum = make_cone(&mut topo, 200.0, 100.0, 100.0).unwrap();
        transform_solid(&mut topo, frustum, &Mat4::translation(x, 0.0, 0.0)).unwrap();
        let file = without_pcurves(&write_step(&topo, &[frustum]).unwrap());
        assert_eq!(read(&file).diagnostics, [], "{x}");
    }
    for x in [0.0, 1e6, 1e8] {
        let mut topo = Topology::new();
        let frustum = make_cone(&mut topo, 200.0, 100.0, 100.0).unwrap();
        placed(&mut topo, frustum, x);
        let block = make_box(&mut topo, 600.0, 400.0, 200.0).unwrap();
        let drill = make_cylinder(&mut topo, 60.0, 300.0).unwrap();
        transform_solid(&mut topo, drill, &Mat4::translation(300.0, 200.0, -50.0)).unwrap();
        let bored = boolean(&mut topo, BooleanOp::Cut, block, drill).unwrap();
        placed(&mut topo, bored, x);
        let file = without_pcurves(&write_step(&topo, &[frustum, bored]).unwrap());
        let mut topo = Topology::new();
        let result = read_step_with_report(&file, &mut topo).unwrap();
        assert_eq!(result.solids().len(), 2);
        assert_eq!(result.diagnostics(), [], "{x}");
    }
}

/// A gap of 0.002 mm is reported wherever coordinates are fine enough to
/// state it.
#[test]
fn a_gap_far_from_the_origin_is_reported() {
    // Moved across its axis and along it, where the radius loses nothing.
    let along = Mat4::rotation_y(std::f64::consts::FRAC_PI_2);
    let places = [
        (0.0, Mat4::identity()),
        (5e9, Mat4::identity()),
        (1e12, Mat4::identity()),
        (3e12, Mat4::identity()),
        (0.0, along),
        (3e12, along),
        (1e14, along),
    ];
    for (x, turn) in places {
        let mut topo = Topology::new();
        let drum = make_cylinder(&mut topo, 6.0, 20.0).unwrap();
        transform_solid(&mut topo, drum, &(Mat4::translation(x, 0.0, 0.0) * turn)).unwrap();
        let mut file = without_pcurves(&write_step(&topo, &[drum]).unwrap());
        let [(_, range)] = &statements(&file, "CYLINDRICAL_SURFACE")[..] else {
            panic!("one cylinder expected");
        };
        let statement = file[range.clone()].rsplit_once(',').unwrap().0;
        let wide = format!("{statement},6.002);\n");
        file.replace_range(range.clone(), &wide);
        let mut topo = Topology::new();
        let result = read_step_with_report(&file, &mut topo).unwrap();
        assert!(
            matches!(
                result.diagnostics(),
                [StepImportDiagnostic::EdgesOffFaces { gap_mm, .. }]
                    if (gap_mm - 0.002).abs() < 1e-3
            ),
            "{x}: {:?}",
            result.diagnostics()
        );
    }
}

/// Edges stated by each face for itself still meet where coordinates are
/// rounded by more than an edge's tolerance.
#[test]
fn unshared_edges_far_from_the_origin_close_the_shell() {
    for x in [1e6, 1e8] {
        for rim in [Rim::Same, Rim::Turned(1.0), Rim::Spline] {
            let file = unshared_drum(rim, x);
            let mut topo = Topology::new();
            let result = read_step_with_report(&file, &mut topo).unwrap();
            assert_eq!(result.diagnostics(), [], "{rim:?} at {x}");
        }
    }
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
