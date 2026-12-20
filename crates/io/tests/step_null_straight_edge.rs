//! A STEP file whose planar loops take a straight step of no length: one
//! corner written as two `VERTEX_POINT`s at one point, joined by an
//! `EDGE_CURVE` on a `LINE` (with a zero-magnitude `VECTOR`) that the top
//! face and a side face both use.
//!
//! The step carries no geometry. Read as written it became an edge shorter
//! than the linear tolerance, which validation rightly reports. The reader
//! now leaves a proven null step out and imports its two vertices as one,
//! reporting each as `NullStraightEdgeRemoved`, and the prism reads as the
//! prism it is: valid, its own counts, volume, area and material.
//!
//! The prisms are written here from their outlines: a rectangle, an L
//! section (a reflex corner) and a hexagon, placed off the origin, with the
//! step at convex and reflex corners, bare or under a `SURFACE_CURVE`,
//! chained, and with the two points up to just under the tolerance apart.
//! The controls keep what is not a null step: a step as long as the
//! tolerance, a short real edge, and every STEP file of the fixture corpus.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use remus_io::step::{StepImportDiagnostic, read_step_with_report};
use remus_math::diagnostic::ToDiagnostic;
use remus_math::vec::Point3;
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::measure::{mass_properties, solid_area_with_ruled_walls, solid_volume};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::solid::SolidId;

/// A null step at outline corner `corner` of the top face: the corner is
/// written once more, `offset` away, for each entry of `offsets` (a chain
/// of steps when there are several).
#[derive(Clone)]
struct Step {
    corner: usize,
    offsets: Vec<[f64; 3]>,
    surface_curve: bool,
}

/// A right prism over the counter-clockwise outline `outline`, from `z0` to
/// `z0 + height`, written as a STEP file with every face a `PLANE` and
/// every edge a `LINE`. Returns the file and the `EDGE_CURVE` entity of
/// each top-face step, in loop order.
fn prism_step(outline: &[[f64; 2]], z0: f64, height: f64, steps: &[Step]) -> (String, Vec<u64>) {
    let n = outline.len();
    let mut points: Vec<[f64; 3]> = Vec::new();
    let bottom: Vec<usize> = outline
        .iter()
        .map(|&[x, y]| {
            points.push([x, y, z0]);
            points.len() - 1
        })
        .collect();
    // Each top corner as the chain of vertices the top loop passes through
    // it: the corner itself, then one more per step.
    let top: Vec<Vec<usize>> = outline
        .iter()
        .enumerate()
        .map(|(i, &[x, y])| {
            let corner = [x, y, z0 + height];
            points.push(corner);
            let mut chain = vec![points.len() - 1];
            for step in steps.iter().filter(|step| step.corner == i) {
                for offset in &step.offsets {
                    points.push([
                        corner[0] + offset[0],
                        corner[1] + offset[1],
                        corner[2] + offset[2],
                    ]);
                    chain.push(points.len() - 1);
                }
            }
            chain
        })
        .collect();
    let surface_curve_at: Vec<bool> = (0..n)
        .map(|i| steps.iter().any(|s| s.corner == i && s.surface_curve))
        .collect();

    // Faces as vertex cycles, counter-clockwise seen from outside.
    let mut faces: Vec<(Vec<usize>, [f64; 3])> = Vec::new();
    faces.push((bottom.iter().rev().copied().collect(), [0.0, 0.0, -1.0]));
    faces.push((top.iter().flatten().copied().collect(), [0.0, 0.0, 1.0]));
    for i in 0..n {
        let j = (i + 1) % n;
        let [dx, dy] = [outline[j][0] - outline[i][0], outline[j][1] - outline[i][1]];
        let length = dx.hypot(dy);
        // The side under top edge i → j runs back along the top from j's
        // first vertex to i's last, then through i's chain backwards.
        let mut cycle = vec![bottom[i], bottom[j], top[j][0]];
        cycle.extend(top[i].iter().rev());
        faces.push((cycle, [dy / length, -dx / length, 0.0]));
    }

    let mut doc = Doc::default();
    let vertex_ids: Vec<u64> = points.iter().map(|&p| doc.vertex(p)).collect();
    let mut edges: BTreeMap<(usize, usize), u64> = BTreeMap::new();
    let mut step_edges = Vec::new();
    let mut face_ids = Vec::new();
    for (cycle, normal) in &faces {
        let plane = doc.plane(points[cycle[0]], *normal);
        let mut uses = Vec::new();
        for k in 0..cycle.len() {
            let (a, b) = (cycle[k], cycle[(k + 1) % cycle.len()]);
            let (edge, forward) = if let Some(&edge) = edges.get(&(b, a)) {
                (edge, false)
            } else {
                let is_step = top
                    .iter()
                    .enumerate()
                    .any(|(i, chain)| chain.windows(2).any(|w| w == [a, b]) && i < n);
                let wrap = is_step
                    && top
                        .iter()
                        .enumerate()
                        .any(|(i, chain)| surface_curve_at[i] && chain.contains(&a));
                let edge = doc.edge(
                    vertex_ids[a],
                    vertex_ids[b],
                    points[a],
                    points[b],
                    wrap.then_some(plane),
                );
                edges.insert((a, b), edge);
                if is_step {
                    step_edges.push(edge);
                }
                (edge, true)
            };
            uses.push((edge, forward));
        }
        face_ids.push(doc.face(&uses, plane));
    }
    (doc.finish(&face_ids), step_edges)
}

#[derive(Default)]
struct Doc {
    body: String,
    next: u64,
}

impl Doc {
    fn add(&mut self, entity: &str) -> u64 {
        self.next += 1;
        writeln!(self.body, "#{}={entity};", self.next).unwrap();
        self.next
    }

    fn point(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    fn direction(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    fn vertex(&mut self, point: [f64; 3]) -> u64 {
        let point = self.point(point);
        self.add(&format!("VERTEX_POINT('',#{point})"))
    }

    /// A straight edge; a step of no length is written as writers do, a
    /// `LINE` whose `VECTOR` has magnitude zero.
    fn edge(
        &mut self,
        start: u64,
        end: u64,
        from: [f64; 3],
        to: [f64; 3],
        surface_curve_on: Option<u64>,
    ) -> u64 {
        let delta = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
        let length = (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
        let unit = if length > 1e-3 {
            delta.map(|c| c / length)
        } else {
            [0.0, 0.0, 1.0]
        };
        let origin = self.point(from);
        let direction = self.direction(unit);
        let magnitude = if length > 1e-3 { length } else { 0.0 };
        let vector = self.add(&format!("VECTOR('',#{direction},{magnitude:?})"));
        let mut curve = self.add(&format!("LINE('',#{origin},#{vector})"));
        if let Some(plane) = surface_curve_on {
            curve = self.add(&format!("SURFACE_CURVE('',#{curve},(#{plane}),.CURVE_3D.)"));
        }
        self.add(&format!("EDGE_CURVE('',#{start},#{end},#{curve},.T.)"))
    }

    fn plane(&mut self, origin: [f64; 3], normal: [f64; 3]) -> u64 {
        let origin = self.point(origin);
        let axis = self.direction(normal);
        let reference = if normal[2].abs() > 0.5 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let reference = self.direction(reference);
        let placement = self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ));
        self.add(&format!("PLANE('',#{placement})"))
    }

    fn face(&mut self, uses: &[(u64, bool)], plane: u64) -> u64 {
        let oriented: Vec<String> = uses
            .iter()
            .map(|&(edge, forward)| {
                let sense = if forward { ".T." } else { ".F." };
                format!(
                    "#{}",
                    self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{sense})"))
                )
            })
            .collect();
        let edge_loop = self.add(&format!("EDGE_LOOP('',({}))", oriented.join(",")));
        let bound = self.add(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
        self.add(&format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
    }

    fn finish(mut self, faces: &[u64]) -> String {
        let faces: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(&format!("CLOSED_SHELL('',({}))", faces.join(",")));
        let brep = self.add(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let length = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let angle = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let solid_angle = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
        let uncertainty = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#{length},'distance_accuracy_value','')"
        ));
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle}))REPRESENTATION_CONTEXT('',''))"
        ));
        let origin = self.point([0.0, 0.0, 0.0]);
        let z = self.direction([0.0, 0.0, 1.0]);
        let x = self.direction([1.0, 0.0, 0.0]);
        let placement = self.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},#{z},#{x})"));
        self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('solid',(#{placement},#{brep}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('prism'),'2;1');\n\
             FILE_NAME('prism','',(''),(''),'','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n\
             {}ENDSEC;\nEND-ISO-10303-21;\n",
            self.body
        )
    }
}

/// Signed area, perimeter and centroid of a closed outline, the centroid
/// taken about its first corner so that placement far out costs nothing.
fn outline_measures(outline: &[[f64; 2]]) -> (f64, f64, [f64; 2]) {
    let n = outline.len();
    let [ox, oy] = outline[0];
    let (mut area, mut perimeter, mut sx, mut sy) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..n {
        let [x0, y0] = outline[i];
        let [x1, y1] = outline[(i + 1) % n];
        let (u0, v0, u1, v1) = (x0 - ox, y0 - oy, x1 - ox, y1 - oy);
        let cross = u0 * v1 - u1 * v0;
        area += 0.5 * cross;
        sx += (u0 + u1) * cross;
        sy += (v0 + v1) * cross;
        perimeter += (x1 - x0).hypot(y1 - y0);
    }
    (
        area,
        perimeter,
        [ox + sx / (6.0 * area), oy + sy / (6.0 * area)],
    )
}

struct Read {
    topo: Topology,
    solid: SolidId,
    diagnostics: Vec<StepImportDiagnostic>,
}

fn read(text: &str) -> Read {
    let mut topo = Topology::new();
    let report = read_step_with_report(text, &mut topo).unwrap();
    let [solid] = report.solids() else {
        panic!("one solid expected, got {:?}", report.solids());
    };
    let solid = *solid;
    Read {
        diagnostics: report.diagnostics().to_vec(),
        topo,
        solid,
    }
}

fn removed(diagnostics: &[StepImportDiagnostic]) -> Vec<u64> {
    diagnostics
        .iter()
        .filter_map(|d| match d {
            StepImportDiagnostic::NullStraightEdgeRemoved {
                edge_curve_entity, ..
            } => Some(*edge_curve_entity),
            _ => None,
        })
        .collect()
}

/// The prism bar: valid under both validators, the outline's vertex, edge
/// and face counts, closed-form volume, area and centroid, a closed
/// manifold mesh, and material classified on either side of every face.
fn assert_prism(read: &Read, outline: &[[f64; 2]], z0: f64, height: f64, label: &str) {
    let (topo, solid) = (&read.topo, read.solid);
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.issues.is_empty(), "{label}: {:?}", report.issues);
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);

    let n = outline.len();
    assert_eq!(solid_vertices(topo, solid).unwrap().len(), 2 * n, "{label}");
    assert_eq!(solid_edges(topo, solid).unwrap().len(), 3 * n, "{label}");
    let faces = solid_faces(topo, solid).unwrap();
    assert_eq!(faces.len(), n + 2, "{label}");
    for &face in &faces {
        let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
        assert!(
            wire.edges().len() == 4 || wire.edges().len() == n,
            "{label}"
        );
    }

    let (area, perimeter, [cx, cy]) = outline_measures(outline);
    let volume = area * height;
    let measured = solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (measured - volume).abs() < 1e-9 * volume,
        "{label}: volume {measured} vs {volume}"
    );
    let properties = mass_properties(topo, solid).unwrap();
    assert!(
        (properties.mass - volume).abs() < 1e-9 * volume,
        "{label}: mass {}",
        properties.mass
    );
    let centroid_z = z0 + 0.5 * height;
    for (measured, expected) in [
        (properties.center.x(), cx),
        (properties.center.y(), cy),
        (properties.center.z(), centroid_z),
    ] {
        assert!(
            (measured - expected).abs() < 1e-9 * expected.abs().max(1.0),
            "{label}: centroid {:?} vs ({cx}, {cy}, {centroid_z})",
            properties.center
        );
    }
    let surface = 2.0 * area + perimeter * height;
    let measured = solid_area_with_ruled_walls(topo, solid, 0.01).unwrap();
    assert!(
        (measured - surface).abs() < 1e-9 * surface,
        "{label}: area {measured} vs {surface}"
    );

    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}");
    assert_eq!(non_manifold_edge_count(&mesh), 0, "{label}");

    // Either side of each side face's middle and of the caps, 1e-3 away.
    let mut probes = Vec::new();
    for i in 0..n {
        let [x0, y0] = outline[i];
        let [x1, y1] = outline[(i + 1) % n];
        let length = (x1 - x0).hypot(y1 - y0);
        let (nx, ny) = ((y1 - y0) / length, (x0 - x1) / length);
        let (mx, my) = (0.5 * (x0 + x1), 0.5 * (y0 + y1));
        for (sign, expected) in [
            (-1.0, PointClassification::Inside),
            (1.0, PointClassification::Outside),
        ] {
            probes.push((
                Point3::new(mx + sign * 1e-3 * nx, my + sign * 1e-3 * ny, centroid_z),
                expected,
            ));
        }
    }
    // Under and over the caps, beside the corner where the steps are.
    let [cx, cy] = outline[0];
    let [nx, ny] = outline[1];
    let [px, py] = outline[n - 1];
    let inner = [
        cx + 0.01 * (nx - cx) + 0.01 * (px - cx),
        cy + 0.01 * (ny - cy) + 0.01 * (py - cy),
    ];
    for (z, expected) in [
        (z0 + 1e-3, PointClassification::Inside),
        (z0 - 1e-3, PointClassification::Outside),
        (z0 + height - 1e-3, PointClassification::Inside),
        (z0 + height + 1e-3, PointClassification::Outside),
    ] {
        probes.push((Point3::new(inner[0], inner[1], z), expected));
    }
    let points: Vec<Point3> = probes.iter().map(|&(p, _)| p).collect();
    let sides = classify_points(topo, solid, &points, 0.01, 1e-7).unwrap();
    for ((point, expected), side) in probes.iter().zip(sides) {
        assert_eq!(side, *expected, "{label}: {point:?}");
    }
}

const RECTANGLE: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 20.0], [0.0, 20.0]];

fn ell(origin: [f64; 2]) -> Vec<[f64; 2]> {
    [
        [0.0, 0.0],
        [7.0, 0.0],
        [7.0, 3.0],
        [3.0, 3.0],
        [3.0, 9.0],
        [0.0, 9.0],
    ]
    .map(|[x, y]| [x + origin[0], y + origin[1]])
    .to_vec()
}

fn hexagon(origin: [f64; 2], radius: f64) -> Vec<[f64; 2]> {
    (0..6)
        .map(|k| {
            let angle = std::f64::consts::FRAC_PI_3 * f64::from(k) + 0.1;
            [
                origin[0] + radius * angle.cos(),
                origin[1] + radius * angle.sin(),
            ]
        })
        .collect()
}

fn step(corner: usize, offset: [f64; 3]) -> Step {
    Step {
        corner,
        offsets: vec![offset],
        surface_curve: false,
    }
}

#[test]
fn a_box_with_a_null_step_on_its_top_corner_reads_as_the_box() {
    let (text, steps) = prism_step(&RECTANGLE, 0.0, 30.0, &[step(2, [0.0; 3])]);
    // Read as written before: a near-zero edge validation rejects. The
    // file still says what it is: one step between two coincident points.
    assert_eq!(steps.len(), 1);
    let read = read(&text);
    assert_eq!(removed(&read.diagnostics), steps);
    assert_eq!(read.diagnostics.len(), 1, "{:?}", read.diagnostics);
    let StepImportDiagnostic::NullStraightEdgeRemoved {
        length_mm,
        moved_mm,
        start_vertex_point_entity,
        end_vertex_point_entity,
        kept_vertex_point_entity,
        ..
    } = read.diagnostics[0]
    else {
        unreachable!()
    };
    assert_eq!((length_mm, moved_mm), (0.0, 0.0));
    assert_eq!(
        kept_vertex_point_entity,
        start_vertex_point_entity.min(end_vertex_point_entity)
    );
    let diagnostic = read.diagnostics[0].diagnostic();
    assert_eq!(diagnostic.code(), "step_null_straight_edge_removed");
    assert_eq!(read.diagnostics[0].edge_curve_entity(), steps[0]);
    assert_prism(&read, &RECTANGLE, 0.0, 30.0, "box");
}

/// Move both copies of the top corner off the true carriers. Write
/// the outgoing straight span as a spline, so its endpoint residual
/// triggers the placement retry after the first walk has skipped the step.
#[test]
fn a_retry_places_the_merged_corner_and_reports_the_step_once() {
    let (text, steps) = prism_step(&RECTANGLE, 0.0, 30.0, &[step(2, [0.0; 3])]);
    // The writer lists the four lower corners and the first three
    // upper corners before the duplicate and its successor.
    let mut vertices = text
        .lines()
        .filter(|line| line.contains("=VERTEX_POINT("))
        .map(|line| line.split_once('=').unwrap().0)
        .skip(7);
    let from = vertices.next().unwrap();
    let to = vertices.next().unwrap();
    let edge = text
        .lines()
        .find(|line| line.contains(&format!("=EDGE_CURVE('',{from},{to},")))
        .unwrap();
    let id = edge.split_once('=').unwrap().0;
    let replacement = format!(
        "#9000=CARTESIAN_POINT('',(10.,20.,30.));\n\
         #9001=CARTESIAN_POINT('',(0.,20.,30.));\n\
         #9003=CARTESIAN_POINT('',(5.,20.,30.));\n\
         #9002=B_SPLINE_CURVE_WITH_KNOTS('',2,(#9000,#9003,#9001),\
         .UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);\n\
         {id}=EDGE_CURVE('',{from},{to},#9002,.T.);"
    );
    let text = text
        .replace(edge, &replacement)
        .replacen("(10.0,20.0,30.0)", "(10.0,20.0025,30.0)", 2)
        .replace("LENGTH_MEASURE(1.E-7)", "LENGTH_MEASURE(5.E-3)");
    let result = read(&text);
    assert_eq!(removed(&result.diagnostics), steps);
    let moves = result
        .diagnostics
        .iter()
        .filter_map(|d| match d {
            StepImportDiagnostic::VertexMovedToCarrierCorner { moved_mm, .. } => Some(*moved_mm),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(moves.len(), 1, "{:?}", result.diagnostics);
    assert!((moves[0] - 0.0025).abs() < 1e-9);
    assert!(
        validate_solid(&result.topo, result.solid)
            .unwrap()
            .is_valid()
    );
    assert_eq!(solid_edges(&result.topo, result.solid).unwrap().len(), 12);
}

#[test]
fn a_shared_step_is_reported_once_per_solid() {
    let (text, steps) = prism_step(&RECTANGLE, 0.0, 30.0, &[step(2, [0.0; 3])]);
    let brep = text
        .lines()
        .find(|line| line.contains("=MANIFOLD_SOLID_BREP("))
        .unwrap();
    let (id, entity) = brep.split_once('=').unwrap();
    let text = text
        .replace(brep, &format!("{brep}\n#9000={entity}"))
        .replace(&format!(",{id}),"), &format!(",{id},#9000),"));
    let mut topo = Topology::new();
    let report = read_step_with_report(&text, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 2);
    for &solid in report.solids() {
        assert!(validate_solid(&topo, solid).unwrap().is_valid());
        assert_eq!(solid_edges(&topo, solid).unwrap().len(), 12);
    }
    assert_eq!(removed(report.diagnostics()), steps.repeat(2));
}

#[test]
fn null_steps_at_any_corner_of_any_prism_read_as_the_prism() {
    let placed = [1234.5, -678.25];
    let outlines = [
        ("rectangle", RECTANGLE.to_vec(), 0.0, 30.0),
        ("ell", ell(placed), -55.5, 4.25),
        ("hexagon", hexagon(placed, 3.5), 1e3, 0.75),
    ];
    for (name, outline, z0, height) in outlines {
        for corner in 0..outline.len() {
            for surface_curve in [false, true] {
                for offsets in [
                    vec![[0.0; 3]],
                    vec![[5e-8, 0.0, 0.0]],
                    vec![[0.0, -3e-8, 6e-8]],
                    vec![[0.0; 3], [2e-8, 2e-8, 0.0]],
                ] {
                    let label = format!("{name} corner {corner} {surface_curve} {offsets:?}");
                    let spec = Step {
                        corner,
                        offsets: offsets.clone(),
                        surface_curve,
                    };
                    let (text, steps) = prism_step(&outline, z0, height, &[spec]);
                    assert_eq!(steps.len(), offsets.len(), "{label}");
                    let read = read(&text);
                    assert_eq!(removed(&read.diagnostics), steps, "{label}");
                    for diagnostic in &read.diagnostics {
                        let StepImportDiagnostic::NullStraightEdgeRemoved {
                            length_mm,
                            moved_mm,
                            ..
                        } = *diagnostic
                        else {
                            panic!("{label}: {diagnostic:?}");
                        };
                        assert!(length_mm < 1e-7 && moved_mm < 1e-7, "{label}");
                    }
                    assert_prism(&read, &outline, z0, height, &label);
                }
            }
        }
    }
}

#[test]
fn null_steps_on_two_corners_are_each_removed() {
    let outline = ell([0.0, 0.0]);
    let (text, steps) = prism_step(
        &outline,
        0.0,
        2.0,
        &[step(1, [0.0; 3]), step(3, [0.0, 0.0, 0.0])],
    );
    let read = read(&text);
    assert_eq!(removed(&read.diagnostics), steps);
    assert_eq!(steps.len(), 2);
    assert_prism(&read, &outline, 0.0, 2.0, "two corners");
}

#[test]
fn a_step_longer_than_the_tolerance_is_a_real_edge_and_kept() {
    // The rectangle's top corner cut back along its top edge by more than
    // validation's null length: a short real edge, collinear with the
    // next, kept as written and valid.
    for cut in [1.2e-7, 2e-7, 1e-6] {
        let (text, steps) = prism_step(&RECTANGLE, 0.0, 30.0, &[step(2, [-cut, 0.0, 0.0])]);
        let read = read(&text);
        assert!(read.diagnostics.is_empty(), "{cut}: {:?}", read.diagnostics);
        assert_eq!(steps.len(), 1);
        assert_eq!(
            solid_edges(&read.topo, read.solid).unwrap().len(),
            13,
            "{cut}"
        );
        assert_eq!(
            solid_vertices(&read.topo, read.solid).unwrap().len(),
            9,
            "{cut}"
        );
        let report = validate_solid(&read.topo, read.solid).unwrap();
        assert!(report.is_valid(), "{cut}: {:?}", report.issues);
        let volume = solid_volume(&read.topo, read.solid, 0.01).unwrap();
        assert!((volume - 6000.0).abs() < 1e-6, "{cut}: {volume}");
    }
}

#[test]
fn a_prism_without_null_steps_reads_as_before() {
    let (text, steps) = prism_step(&RECTANGLE, 0.0, 30.0, &[]);
    assert!(steps.is_empty());
    let read = read(&text);
    assert!(read.diagnostics.is_empty(), "{:?}", read.diagnostics);
    assert_prism(&read, &RECTANGLE, 0.0, 30.0, "plain box");
}

/// No STEP file of the fixture corpus holds a step the reader removes: each
/// reads exactly as it did.
#[test]
fn the_fixture_corpus_has_no_null_steps_removed() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let mut names: Vec<_> = std::fs::read_dir(&data)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| {
            path.extension().is_some_and(|ext| {
                ext.eq_ignore_ascii_case("step") || ext.eq_ignore_ascii_case("stp")
            })
        })
        .collect();
    names.sort();
    let mut read_count = 0;
    for path in names {
        let Ok(text) = std::fs::read_to_string(&path) else {
            continue;
        };
        let mut topo = Topology::new();
        let Ok(report) = read_step_with_report(&text, &mut topo) else {
            continue;
        };
        read_count += 1;
        assert!(
            removed(report.diagnostics()).is_empty(),
            "{}: {:?}",
            path.display(),
            report.diagnostics()
        );
    }
    assert!(read_count >= 20, "{read_count} fixtures read");
}
