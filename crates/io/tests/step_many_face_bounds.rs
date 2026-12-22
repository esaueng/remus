//! Faces with many bounds, and long ones, import: a perforated plate, a board
//! or a housing is an ordinary part (#2026, #2449). What classifying the
//! bounds costs is bounded by what the file states, so a file crafted to cost
//! more than it states is still refused, with a typed error and nothing built.
//!
//! Every fixture is written here from closed forms, entity by entity, and
//! every import is held to them. None goes through the kernel's own writer.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::cast_precision_loss,
    clippy::float_cmp
)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use remus_io::IoError;
use remus_io::step::{read_step, read_step_bodies};
use remus_operations::measure::{face_area, solid_surface_area, solid_volume};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

type P3 = [f64; 3];
type Loop = Vec<[f64; 2]>;

const OUTER: &str = "FACE_OUTER_BOUND";
const GENERIC: &str = "FACE_BOUND";

/// Whether the file says which bound of a multi-bound face is outer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Tag {
    Explicit,
    Generic,
}

/// Writes one Part 21 file, an entity a line.
#[derive(Default)]
struct Step {
    data: String,
    count: usize,
}

fn refs(ids: &[usize]) -> String {
    ids.iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",")
}

const fn flag(value: bool) -> char {
    if value { 'T' } else { 'F' }
}

impl Step {
    fn add(&mut self, entity: &str) -> usize {
        self.count += 1;
        writeln!(self.data, "#{}={entity};", self.count).unwrap();
        self.count
    }

    fn triple(&mut self, keyword: &str, [x, y, z]: P3) -> usize {
        self.add(&format!("{keyword}('',({x:?},{y:?},{z:?}))"))
    }

    fn placement(&mut self, origin: P3, axis: P3, x: P3) -> usize {
        let origin = self.triple("CARTESIAN_POINT", origin);
        let axis = self.triple("DIRECTION", axis);
        let x = self.triple("DIRECTION", x);
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{x})"))
    }

    fn vertex(&mut self, point: P3) -> usize {
        let point = self.triple("CARTESIAN_POINT", point);
        self.add(&format!("VERTEX_POINT('',#{point})"))
    }

    fn edge(&mut self, start: usize, end: usize, curve: usize) -> usize {
        self.add(&format!("EDGE_CURVE('',#{start},#{end},#{curve},.T.)"))
    }

    fn line(&mut self, (start, a): (usize, P3), (end, b): (usize, P3)) -> usize {
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let length = d.iter().map(|c| c * c).sum::<f64>().sqrt();
        let origin = self.triple("CARTESIAN_POINT", a);
        let direction = self.triple("DIRECTION", d.map(|c| c / length));
        let vector = self.add(&format!("VECTOR('',#{direction},1.0)"));
        let line = self.add(&format!("LINE('',#{origin},#{vector})"));
        self.edge(start, end, line)
    }

    /// The arc of the circle about `+z` through `centre` from `start` to
    /// `end`, counter-clockwise.
    fn arc(&mut self, centre: P3, radius: f64, start: usize, end: usize) -> usize {
        let placement = self.placement(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let circle = self.add(&format!("CIRCLE('',#{placement},{radius:?})"));
        self.edge(start, end, circle)
    }

    fn edge_loop(&mut self, uses: &[(usize, bool)]) -> usize {
        let uses: Vec<usize> = uses
            .iter()
            .map(|&(edge, forward)| {
                self.add(&format!(
                    "ORIENTED_EDGE('',*,*,#{edge},.{}.)",
                    flag(forward)
                ))
            })
            .collect();
        self.add(&format!("EDGE_LOOP('',({}))", refs(&uses)))
    }

    fn bound(&mut self, keyword: &str, edge_loop: usize, forward: bool) -> usize {
        self.add(&format!("{keyword}('',#{edge_loop},.{}.)", flag(forward)))
    }

    fn face(&mut self, bounds: &[usize], surface: usize, same_sense: bool) -> usize {
        self.add(&format!(
            "ADVANCED_FACE('',({}),#{surface},.{}.)",
            refs(bounds),
            flag(same_sense)
        ))
    }

    fn plane(&mut self, origin: P3, normal: P3, x: P3) -> usize {
        let placement = self.placement(origin, normal, x);
        self.add(&format!("PLANE('',#{placement})"))
    }

    /// A closed polygon of line edges at height `z`, counter-clockwise.
    fn polygon(&mut self, points: &[[f64; 2]], z: f64) -> Vec<usize> {
        let ends: Vec<(usize, P3)> = points
            .iter()
            .map(|&[x, y]| (self.vertex([x, y, z]), [x, y, z]))
            .collect();
        (0..ends.len())
            .map(|i| self.line(ends[i], ends[(i + 1) % ends.len()]))
            .collect()
    }

    fn finish(mut self, body: usize) -> String {
        let length = self.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        let angle = self.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        let solid = self.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid})) \
             REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{body}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n\
             ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }

    fn solid(mut self, faces: &[usize]) -> String {
        let shell = self.add(&format!("CLOSED_SHELL('',({}))", refs(faces)));
        let solid = self.add(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        self.finish(solid)
    }

    fn sheet(mut self, faces: &[usize]) -> String {
        let shell = self.add(&format!("OPEN_SHELL('',({}))", refs(faces)));
        let model = self.add(&format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        self.finish(model)
    }
}

/// A plate of thickness `HEIGHT` over `outline`, or over a disc, drilled by
/// `(x, y, radius)` through holes. The outer bound of both big faces is
/// listed last, so nothing but its classification finds it.
enum Outline {
    Polygon(Loop),
    Disc(f64),
}

const HEIGHT: f64 = 10.0;

fn drilled_plate(outline: &Outline, holes: &[[f64; 3]], tag: Tag) -> String {
    let mut step = Step::default();
    let mut faces = Vec::new();
    let (mut bottom, mut top) = (Vec::new(), Vec::new());
    // One cylindrical wall: the outside of a disc, or a hole.
    let bore = |step: &mut Step, [x, y, radius]: [f64; 3], outside: bool| {
        let (low, high) = ([x + radius, y, 0.0], [x + radius, y, HEIGHT]);
        let (v_low, v_high) = (step.vertex(low), step.vertex(high));
        let rim_low = step.arc([x, y, 0.0], radius, v_low, v_low);
        let rim_high = step.arc([x, y, HEIGHT], radius, v_high, v_high);
        let seam = step.line((v_low, low), (v_high, high));
        let placement = step.placement([x, y, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let surface = step.add(&format!("CYLINDRICAL_SURFACE('',#{placement},{radius:?})"));
        let wall = step.edge_loop(&[
            (rim_low, true),
            (seam, true),
            (rim_high, false),
            (seam, false),
        ]);
        let bound = step.bound(OUTER, wall, outside);
        let face = step.face(&[bound], surface, outside);
        (face, rim_low, rim_high)
    };
    for &hole in holes {
        let (face, rim_low, rim_high) = bore(&mut step, hole, false);
        faces.push(face);
        let edge_loop = step.edge_loop(&[(rim_low, true)]);
        bottom.push(step.bound(GENERIC, edge_loop, true));
        let edge_loop = step.edge_loop(&[(rim_high, true)]);
        top.push(step.bound(GENERIC, edge_loop, false));
    }
    let outer = if tag == Tag::Explicit { OUTER } else { GENERIC };
    match outline {
        Outline::Disc(radius) => {
            let (face, rim_low, rim_high) = bore(&mut step, [0.0, 0.0, *radius], true);
            faces.push(face);
            let edge_loop = step.edge_loop(&[(rim_low, true)]);
            bottom.push(step.bound(outer, edge_loop, false));
            let edge_loop = step.edge_loop(&[(rim_high, true)]);
            top.push(step.bound(outer, edge_loop, true));
        }
        Outline::Polygon(points) => {
            let n = points.len();
            let at = |i: usize, z: f64| [points[i % n][0], points[i % n][1], z];
            let low: Vec<usize> = (0..n).map(|i| step.vertex(at(i, 0.0))).collect();
            let high: Vec<usize> = (0..n).map(|i| step.vertex(at(i, HEIGHT))).collect();
            let ring = |step: &mut Step, ids: &[usize], z: f64| -> Vec<usize> {
                (0..n)
                    .map(|i| {
                        let j = (i + 1) % n;
                        step.line((ids[i], at(i, z)), (ids[j], at(j, z)))
                    })
                    .collect()
            };
            let ring_low = ring(&mut step, &low, 0.0);
            let ring_high = ring(&mut step, &high, HEIGHT);
            let posts: Vec<usize> = (0..n)
                .map(|i| step.line((low[i], at(i, 0.0)), (high[i], at(i, HEIGHT))))
                .collect();
            for i in 0..n {
                let j = (i + 1) % n;
                let (a, b) = (at(i, 0.0), at(j, 0.0));
                let length = (b[0] - a[0]).hypot(b[1] - a[1]);
                let along = [(b[0] - a[0]) / length, (b[1] - a[1]) / length, 0.0];
                let surface = step.plane(a, [along[1], -along[0], 0.0], along);
                let edge_loop = step.edge_loop(&[
                    (ring_low[i], true),
                    (posts[j], true),
                    (ring_high[i], false),
                    (posts[i], false),
                ]);
                let bound = step.bound(OUTER, edge_loop, true);
                faces.push(step.face(&[bound], surface, true));
            }
            let uses: Vec<(usize, bool)> = ring_low.iter().map(|&edge| (edge, true)).collect();
            let edge_loop = step.edge_loop(&uses);
            bottom.push(step.bound(outer, edge_loop, false));
            let uses: Vec<(usize, bool)> = ring_high.iter().map(|&edge| (edge, true)).collect();
            let edge_loop = step.edge_loop(&uses);
            top.push(step.bound(outer, edge_loop, true));
        }
    }
    let surface = step.plane([0.0, 0.0, HEIGHT], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    faces.push(step.face(&top, surface, true));
    let surface = step.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    faces.push(step.face(&bottom, surface, true));
    step.solid(&faces)
}

fn square(low: f64, high: f64) -> Loop {
    vec![[low, low], [high, low], [high, high], [low, high]]
}

fn holes_area(holes: &[[f64; 3]]) -> f64 {
    holes.iter().map(|[_, _, r]| PI * r * r).sum()
}

/// `n × n` holes of radius `radius`, `gap` apart and `gap` from the outline.
fn drilled_square(n: u32, radius: f64, gap: f64) -> (Outline, Vec<[f64; 3]>, f64) {
    let pitch = 2.0f64.mul_add(radius, gap);
    let side = f64::from(n).mul_add(pitch, gap);
    let at = |i: u32| f64::from(i).mul_add(pitch, gap + radius);
    let holes: Vec<[f64; 3]> = (0..n)
        .flat_map(|i| (0..n).map(move |j| [at(i), at(j), radius]))
        .collect();
    let volume = HEIGHT * side.mul_add(side, -holes_area(&holes));
    (Outline::Polygon(square(0.0, side)), holes, volume)
}

/// Imports the one solid of `step`, which must be valid and have two faces
/// with a hole each for `holes`.
fn import_drilled(step: &str, holes: usize, label: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(step, &mut topo).unwrap_or_else(|error| panic!("{label}: {error}"));
    assert_eq!(solids.len(), 1, "{label}");
    let report = validate_solid(&topo, solids[0]).unwrap();
    assert!(report.is_valid(), "{label}: {report:?}");
    let drilled = solid_faces(&topo, solids[0])
        .unwrap()
        .into_iter()
        .filter(|&face| topo.face(face).unwrap().inner_wires().len() == holes)
        .count();
    assert_eq!(drilled, 2, "{label}: the drilled faces");
    (topo, solids[0])
}

/// [`import_drilled`], held to its closed-form volume.
fn assert_drilled(step: &str, holes: usize, volume: f64, label: &str) {
    let (topo, solid) = import_drilled(step, holes, label);
    let measured = solid_volume(&topo, solid, 0.05).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-9 * volume,
        "{label}: volume {measured}, closed form {volume}"
    );
}

#[test]
fn a_plate_with_several_hundred_holes_imports() {
    let (outline, holes, volume) = drilled_square(18, 2.0, 1.0);
    for tag in [Tag::Generic, Tag::Explicit] {
        let step = drilled_plate(&outline, &holes, tag);
        assert_drilled(&step, 324, volume, &format!("{tag:?}"));
    }
}

/// Every face used to be allowed 128 bounds.
#[test]
fn a_face_with_129_bounds_imports() {
    let (outline, mut holes, _) = drilled_square(12, 1.0, 1.0);
    holes.truncate(128);
    let volume = HEIGHT * 37.0f64.mul_add(37.0, -holes_area(&holes));
    let step = drilled_plate(&outline, &holes, Tag::Generic);
    assert_drilled(&step, 128, volume, "129 bounds");
}

/// Every face used to be allowed 32,768 sampled points. These 101 bounds take
/// about 100 more.
#[test]
fn a_face_just_past_the_former_sample_limit_imports() {
    let (outline, holes, volume) = drilled_square(10, 5.0, 1.0);
    let step = drilled_plate(&outline, &holes, Tag::Generic);
    assert_drilled(&step, 100, volume, "samples");
}

/// Every face used to be allowed 8,000,000 units of containment work, a loop's
/// points times another's for each pair whose areas let one hold the other.
/// A round plate's rim passes it with half the bounds and half the points.
#[test]
fn a_face_just_past_the_former_containment_limit_imports() {
    let holes: Vec<[f64; 3]> = (0..55)
        .map(|k| {
            let (ring, index, count) = if k < 33 {
                (50.0, k, 33.0)
            } else {
                (36.0, k - 33, 22.0)
            };
            let angle = 2.0 * PI * f64::from(index) / count;
            [ring * angle.cos(), ring * angle.sin(), 4.0]
        })
        .collect();
    let volume = HEIGHT * (PI * 60.0f64).mul_add(60.0, -holes_area(&holes));
    let step = drilled_plate(&Outline::Disc(60.0), &holes, Tag::Generic);
    assert_drilled(&step, 55, volume, "containment");
}

/// Holes a few chord deflections from one another and from the outline: the
/// boxes and the margins no longer separate them, only their points do.
#[test]
fn holes_close_to_each_other_and_to_the_outline_stay_holes() {
    let (outline, holes, volume) = drilled_square(13, 2.0, 5e-4);
    let step = drilled_plate(&outline, &holes, Tag::Generic);
    assert_drilled(&step, 169, volume, "square packing");

    // Rows shifted by half a pitch: each hole's box overlaps its neighbours'.
    let (radius, gap) = (2.0, 5e-4);
    let pitch = 2.0 * radius + gap;
    let rise = pitch * 0.75f64.sqrt();
    let (columns, rows) = (12, 13);
    let holes: Vec<[f64; 3]> = (0..rows)
        .flat_map(|row| {
            (0..columns).map(move |column| {
                let shift = if row % 2 == 0 { 0.0 } else { 0.5 };
                [
                    (f64::from(column) + shift).mul_add(pitch, radius + gap),
                    f64::from(row).mul_add(rise, radius + gap),
                    radius,
                ]
            })
        })
        .collect();
    let width = (f64::from(columns) - 0.5).mul_add(pitch, 2.0 * (radius + gap));
    let depth = f64::from(rows - 1).mul_add(rise, 2.0 * (radius + gap));
    let outline = Outline::Polygon(vec![[0.0, 0.0], [width, 0.0], [width, depth], [0.0, depth]]);
    let volume = HEIGHT * width.mul_add(depth, -holes_area(&holes));
    let step = drilled_plate(&outline, &holes, Tag::Generic);
    assert_drilled(&step, 156, volume, "hexagonal packing");
}

/// The one planar face of `loops` on `z = 0`, all generic but the one at
/// `tagged`.
fn planar_sheet(loops: &[Loop], tagged: Option<usize>) -> String {
    let mut step = Step::default();
    let bounds: Vec<usize> = loops
        .iter()
        .enumerate()
        .map(|(index, points)| {
            let uses: Vec<(usize, bool)> = step
                .polygon(points, 0.0)
                .into_iter()
                .map(|edge| (edge, true))
                .collect();
            let edge_loop = step.edge_loop(&uses);
            let keyword = if tagged == Some(index) {
                OUTER
            } else {
                GENERIC
            };
            step.bound(keyword, edge_loop, true)
        })
        .collect();
    let surface = step.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = step.face(&bounds, surface, true);
    step.sheet(&[face])
}

fn only_face(step: &str) -> (Topology, FaceId) {
    let mut topo = Topology::new();
    let sheets = read_step_bodies(step, &mut topo).unwrap().sheets().to_vec();
    assert_eq!(sheets.len(), 1);
    let faces = topo.shell(sheets[0]).unwrap().faces().to_vec();
    assert_eq!(faces.len(), 1);
    (topo, faces[0])
}

fn outer_box(topo: &Topology, face: FaceId) -> [f64; 4] {
    let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
    let mut bounds = [f64::MAX, f64::MAX, f64::MIN, f64::MIN];
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge()).unwrap();
        let point = topo.vertex(edge.start()).unwrap().point();
        bounds = [
            bounds[0].min(point.x()),
            bounds[1].min(point.y()),
            bounds[2].max(point.x()),
            bounds[3].max(point.y()),
        ];
    }
    bounds
}

/// Material, a hole in it, an island in the hole, and small holes in both the
/// material and the island, the outline in the middle of the list.
#[test]
fn nested_loops_among_hundreds_keep_their_nesting() {
    let small =
        |x: f64, y: f64| -> Loop { vec![[x, y], [x + 1.0, y], [x + 1.0, y + 1.0], [x, y + 1.0]] };
    let mut loops = vec![square(20.0, 80.0), square(30.0, 70.0)];
    // Two rows round the outside of the hole, and a grid in the island.
    for i in 0..48 {
        let at = 2.0f64.mul_add(f64::from(i), 2.0);
        loops.extend([small(at, 4.0), small(at, 8.0), small(at, 90.0)]);
    }
    loops.push(square(0.0, 100.0));
    for i in 0..18 {
        for j in 0..18 {
            let at = |k: i32| 2.0f64.mul_add(f64::from(k), 32.0);
            loops.push(small(at(i), at(j)));
        }
    }
    let outline = loops
        .iter()
        .position(|points| *points == square(0.0, 100.0));
    let holes = 3 * 48 + 324;
    let expected = 100.0f64.mul_add(100.0, -(60.0 * 60.0)) + 40.0 * 40.0 - f64::from(holes);
    // Untagged, tagged, and with the big hole tagged in the outline's place.
    for tagged in [None, outline, Some(0)] {
        let (topo, face) = only_face(&planar_sheet(&loops, tagged));
        assert_eq!(outer_box(&topo, face), [0.0, 0.0, 100.0, 100.0]);
        assert_eq!(
            topo.face(face).unwrap().inner_wires().len(),
            loops.len() - 1
        );
        let area = face_area(&topo, face, 0.05).unwrap();
        assert!(
            (area - expected).abs() <= 1e-9 * expected,
            "{tagged:?}: {area}, {expected}"
        );
    }
}

/// Two outlines side by side, with hundreds of holes: no bound contains every
/// other, and a face read with either as outer would be wrong.
#[test]
fn hundreds_of_bounds_without_one_outline_are_refused() {
    let mut loops = vec![square(0.0, 100.0), square(200.0, 300.0)];
    for i in 0..15 {
        for j in 0..15 {
            let at = |k: i32| 6.0f64.mul_add(f64::from(k), 5.0);
            let shift = if (i + j) % 2 == 0 { 0.0 } else { 200.0 };
            let (x, y) = (at(i) + shift, at(j) + shift);
            loops.push(vec![[x, y], [x + 1.0, y], [x + 1.0, y + 1.0], [x, y + 1.0]]);
        }
    }
    let mut topo = Topology::new();
    let error = read_step_bodies(&planar_sheet(&loops, None), &mut topo).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("do not have one enclosing outer boundary"),
        "{error}"
    );
    assert_eq!(topo.num_faces(), 0);
}

/// A window in `(angle, z)`: `[angle, z]` low and high corners.
type Window = [[f64; 2]; 2];

/// The four edges of a window on the cylinder of radius `radius` about `z`:
/// low arc, high arc, and the rulings at its two angles.
struct WindowEdges {
    corners: [(usize, P3); 4],
    low: usize,
    high: usize,
    start: usize,
    end: usize,
}

fn window_edges(step: &mut Step, radius: f64, [[a0, z0], [a1, z1]]: Window) -> WindowEdges {
    let at = |a: f64, z: f64| [radius * a.cos(), radius * a.sin(), z];
    let corners = [at(a0, z0), at(a1, z0), at(a1, z1), at(a0, z1)].map(|p| (step.vertex(p), p));
    WindowEdges {
        low: step.arc([0.0, 0.0, z0], radius, corners[0].0, corners[1].0),
        high: step.arc([0.0, 0.0, z1], radius, corners[3].0, corners[2].0),
        start: step.line(corners[0], corners[3]),
        end: step.line(corners[1], corners[2]),
        corners,
    }
}

/// The sector `outline` of a tube between two radii, with `windows` cut
/// radially through it. Both cylinder faces have a bound per window and one
/// for the outline, which is listed last and not named.
fn windowed_sector(radii: [f64; 2], outline: Window, windows: &[Window]) -> String {
    let mut step = Step::default();
    let mut faces = Vec::new();
    let mut bounds = [Vec::new(), Vec::new()];
    let cells = windows
        .iter()
        .map(|&window| (window, false))
        .chain(std::iter::once((outline, true)));
    for (window, material_inside) in cells {
        let [[a0, z0], [a1, z1]] = window;
        let rings = radii.map(|radius| window_edges(&mut step, radius, window));
        let spokes: Vec<usize> = (0..4)
            .map(|k| step.line(rings[0].corners[k], rings[1].corners[k]))
            .collect();
        for (side, ring) in rings.iter().enumerate() {
            // Counter-clockwise seen from outside the cylinder.
            let edge_loop = step.edge_loop(&[
                (ring.low, true),
                (ring.end, true),
                (ring.high, false),
                (ring.start, false),
            ]);
            let forward = (side == 1) == material_inside;
            bounds[side].push(step.bound(GENERIC, edge_loop, forward));
        }
        // The four walls, each counter-clockwise about the outward normal of
        // the cell; a window's are turned round.
        let (inner, outer) = (&rings[0], &rings[1]);
        let walls = [
            (
                [0.0, 0.0, z0],
                [0.0, 0.0, -1.0],
                [1.0, 0.0, 0.0],
                [
                    (inner.low, true),
                    (spokes[1], true),
                    (outer.low, false),
                    (spokes[0], false),
                ],
            ),
            (
                [0.0, 0.0, z1],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
                [
                    (spokes[3], true),
                    (outer.high, true),
                    (spokes[2], false),
                    (inner.high, false),
                ],
            ),
            (
                [0.0, 0.0, z0],
                [a0.sin(), -a0.cos(), 0.0],
                [a0.cos(), a0.sin(), 0.0],
                [
                    (spokes[0], true),
                    (outer.start, true),
                    (spokes[3], false),
                    (inner.start, false),
                ],
            ),
            (
                [0.0, 0.0, z0],
                [-a1.sin(), a1.cos(), 0.0],
                [a1.cos(), a1.sin(), 0.0],
                [
                    (inner.end, true),
                    (spokes[2], true),
                    (outer.end, false),
                    (spokes[1], false),
                ],
            ),
        ];
        for (origin, normal, x, uses) in walls {
            let surface = step.plane(origin, normal, x);
            let edge_loop = step.edge_loop(&uses);
            let bound = step.bound(OUTER, edge_loop, material_inside);
            faces.push(step.face(&[bound], surface, material_inside));
        }
    }
    for side in 0..2 {
        let placement = step.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let radius = radii[side];
        let surface = step.add(&format!("CYLINDRICAL_SURFACE('',#{placement},{radius:?})"));
        faces.push(step.face(&bounds[side], surface, side == 1));
    }
    step.solid(&faces)
}

/// The same limits held cylinder faces.
#[test]
fn a_tube_sector_with_hundreds_of_windows_imports() {
    let radii = [45.0, 50.0];
    let outline = [[0.1, 0.0], [6.1, 100.0]];
    let windows: Vec<Window> = (0..20)
        .flat_map(|column| {
            (0..14).map(move |row| {
                let a = 0.295f64.mul_add(f64::from(column), 0.15);
                let z = 7.0f64.mul_add(f64::from(row), 1.0);
                [[a, z], [a + 0.2, z + 5.0]]
            })
        })
        .collect();
    let step = windowed_sector(radii, outline, &windows);
    let (topo, solid) = import_drilled(&step, windows.len(), "tube sector");
    let extent = |[[a0, z0], [a1, z1]]: Window| (a1 - a0) * (z1 - z0);
    let open: f64 = windows.iter().map(|&window| extent(window)).sum();
    let ring = 0.5 * 45.0f64.mul_add(-45.0, 50.0 * 50.0);
    // Both cylinders, then each cell's two flat ends and two sides.
    let ends = |[[a0, z0], [a1, z1]]: Window| {
        2.0 * ring.mul_add(a1 - a0, (radii[1] - radii[0]) * (z1 - z0))
    };
    let area = (radii[0] + radii[1]).mul_add(extent(outline) - open, ends(outline))
        + windows.iter().map(|&window| ends(window)).sum::<f64>();
    let measured = solid_surface_area(&topo, solid, 0.05).unwrap();
    assert!(
        (measured - area).abs() <= 1e-9 * area,
        "area {measured}, closed form {area}"
    );
    // The volume of faces with this many trims is read from a mesh, whose
    // chords lie inside both cylinders. One window is 3e-3 of it.
    let volume = ring * (extent(outline) - open);
    let measured = solid_volume(&topo, solid, 0.05).unwrap();
    assert!(
        (measured - volume).abs() <= 2e-4 * volume,
        "volume {measured}, closed form {volume}"
    );
}

fn assert_refused(step: &str, resource: &str) {
    let mut topo = Topology::new();
    match read_step_bodies(step, &mut topo) {
        Err(IoError::LimitExceeded {
            resource: refused, ..
        }) => assert_eq!(refused, resource),
        other => panic!("expected a refusal for {resource}, got {other:?}"),
    }
    assert_eq!(topo.num_faces(), 0);
    assert_eq!(topo.num_edges(), 0);
}

/// Bounds that share one long loop hold its edges once each: a short file
/// must not make the reader build and compare hundreds of copies of it.
#[test]
fn bounds_repeating_one_long_loop_are_refused_before_they_are_compared() {
    let count = 2_000;
    let points: Loop = (0..count)
        .map(|i| {
            let angle = 2.0 * PI * f64::from(i) / f64::from(count);
            [100.0 * angle.cos(), 100.0 * angle.sin()]
        })
        .collect();
    for first in [GENERIC, OUTER] {
        let mut step = Step::default();
        let uses: Vec<(usize, bool)> = step
            .polygon(&points, 0.0)
            .into_iter()
            .map(|edge| (edge, true))
            .collect();
        let edge_loop = step.edge_loop(&uses);
        let bounds: Vec<usize> = (0..1_000)
            .map(|i| step.bound(if i == 0 { first } else { GENERIC }, edge_loop, true))
            .collect();
        let surface = step.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let face = step.face(&bounds, surface, true);
        assert_refused(&step.sheet(&[face]), "STEP bound edges per ADVANCED_FACE");
    }
}

/// Thousands of loops nested in one another all lie over each other, so the
/// certified reader that checks an explicit outer bound gives up on them.
/// The tag is then held to the classification an untagged face gets.
#[test]
fn an_explicit_outer_bound_too_costly_to_certify_is_classified() {
    let count = 3_000;
    let loops: Vec<Loop> = (0..count)
        .map(|i| square(f64::from(-1 - i), f64::from(1 + i)))
        .collect();
    let (topo, face) = only_face(&planar_sheet(&loops, Some(loops.len() - 1)));
    let half = f64::from(count);
    assert_eq!(outer_box(&topo, face), [-half, -half, half, half]);
    assert_eq!(
        topo.face(face).unwrap().inner_wires().len(),
        loops.len() - 1
    );
    let reason = refusal(&planar_sheet(&loops, Some(0)));
    assert!(reason.contains("contains it"), "{reason}");
}

/// Why `step` is refused, with nothing built.
fn refusal(step: &str) -> String {
    let mut topo = Topology::new();
    let error = read_step_bodies(step, &mut topo).unwrap_err();
    assert!(
        matches!(
            error,
            IoError::ParseError { .. } | IoError::UnsupportedEntity { .. }
        ),
        "{error}"
    );
    assert_eq!(topo.num_faces(), 0);
    assert_eq!(topo.num_edges(), 0);
    error.to_string()
}

fn assert_area(topo: &Topology, face: FaceId, expected: f64, label: &str) {
    let area = face_area(topo, face, 0.05).unwrap();
    assert!(
        (area - expected).abs() <= 1e-9 * expected,
        "{label}: area {area}, closed form {expected}"
    );
}

/// What an outline of a test sheet is made of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Rim {
    /// A whole ellipse, semi-axes 60 and 40.
    Ellipse,
    /// A rectangle, 120 by 80, whose top is a parabola 10 higher in the
    /// middle, written as a B-spline.
    Spline,
}

impl Rim {
    const fn area(self) -> f64 {
        match self {
            Self::Ellipse => PI * 60.0 * 40.0,
            Self::Spline => 120.0 * 80.0 + 2.0 / 3.0 * 120.0 * 10.0,
        }
    }

    fn uses(self, step: &mut Step) -> Vec<(usize, bool)> {
        match self {
            Self::Ellipse => {
                let vertex = step.vertex([60.0, 0.0, 0.0]);
                let placement = step.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let ellipse = step.add(&format!("ELLIPSE('',#{placement},60.0,40.0)"));
                vec![(step.edge(vertex, vertex, ellipse), true)]
            }
            Self::Spline => {
                let corners = [
                    [60.0, 40.0, 0.0],
                    [-60.0, 40.0, 0.0],
                    [-60.0, -40.0, 0.0],
                    [60.0, -40.0, 0.0],
                ]
                .map(|p| (step.vertex(p), p));
                let poles = [corners[0].1, [0.0, 60.0, 0.0], corners[1].1]
                    .map(|p| step.triple("CARTESIAN_POINT", p));
                let top = step.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),\
                     .UNSPECIFIED.)",
                    refs(&poles)
                ));
                let mut uses = vec![(step.edge(corners[0].0, corners[1].0, top), true)];
                uses.extend((1..4).map(|k| (step.line(corners[k], corners[(k + 1) % 4]), true)));
                uses
            }
        }
    }
}

/// A sheet on `z = 0` within `rim`, with the holes `loops`, each at its own
/// height; `tagged` names the outer bound, the rim's index being the last.
fn rimmed_sheet(rim: Rim, loops: &[(Loop, f64)], tagged: Option<usize>) -> String {
    let mut step = Step::default();
    let mut bounds = Vec::new();
    for index in 0..=loops.len() {
        let uses = match loops.get(index) {
            Some((points, z)) => step
                .polygon(points, *z)
                .into_iter()
                .map(|edge| (edge, true))
                .collect(),
            None => rim.uses(&mut step),
        };
        let edge_loop = step.edge_loop(&uses);
        let keyword = if tagged == Some(index) {
            OUTER
        } else {
            GENERIC
        };
        bounds.push(step.bound(keyword, edge_loop, true));
    }
    let surface = step.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = step.face(&bounds, surface, true);
    step.sheet(&[face])
}

/// `count` unit squares in rows of 16, about the origin.
fn unit_holes(count: u32) -> Vec<(Loop, f64)> {
    (0..count)
        .map(|i| {
            let x = 4.0f64.mul_add(f64::from(i % 16), -32.0);
            let y = 4.0f64.mul_add(f64::from(i / 16), -16.0);
            let points = vec![[x, y], [x + 1.0, y], [x + 1.0, y + 1.0], [x, y + 1.0]];
            (points, 0.0)
        })
        .collect()
}

fn outer_edges(topo: &Topology, face: FaceId) -> Vec<&'static str> {
    let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
    wire.edges()
        .iter()
        .map(|oriented| topo.edge(oriented.edge()).unwrap().curve().type_tag())
        .collect()
}

/// A hole named the outer bound of a face with 129 bounds, inside an outline
/// that is neither lines nor arcs. The outline is certified to contain every
/// other bound: a whole ellipse, simple as it stands, takes the hole's place;
/// one that is not certified simple leaves nothing to build the face on.
#[test]
fn a_hole_tagged_outer_in_a_large_face_is_never_built_as_its_outline() {
    let holes = unit_holes(128);
    for rim in [Rim::Ellipse, Rim::Spline] {
        // Tagged right, and not at all.
        for tagged in [Some(128), None] {
            let label = format!("{rim:?}, {tagged:?}");
            let (topo, face) = only_face(&rimmed_sheet(rim, &holes, tagged));
            assert_eq!(topo.face(face).unwrap().inner_wires().len(), 128, "{label}");
            assert_area(&topo, face, rim.area() - 128.0, &label);
        }
    }
    let (topo, face) = only_face(&rimmed_sheet(Rim::Ellipse, &holes, Some(0)));
    assert_eq!(outer_edges(&topo, face), ["ellipse"]);
    assert_eq!(topo.face(face).unwrap().inner_wires().len(), 128);
    assert_area(&topo, face, Rim::Ellipse.area() - 128.0, "retagged");

    let reason = refusal(&rimmed_sheet(Rim::Spline, &holes, Some(0)));
    assert!(reason.contains("contains it"), "{reason}");
}

/// The certified reader does not decide every face: here one hole lies a
/// little off the plane, two touch, or no bound contains the others. A tag it
/// could not check stands in a large face only if classifying the bounds
/// finds the same one.
#[test]
fn a_tag_the_certified_reader_cannot_check_is_classified_in_a_large_face() {
    let holes = unit_holes(128);
    let mut off_plane = holes.clone();
    off_plane[5].1 = 1e-5;
    let mut touching = holes.clone();
    touching[1].0 = vec![
        [-31.0, -16.0],
        [-30.0, -16.0],
        [-30.0, -15.0],
        [-31.0, -15.0],
    ];
    for (label, loops) in [("off plane", &off_plane), ("touching", &touching)] {
        for rim in [Rim::Ellipse, Rim::Spline] {
            let (topo, face) = only_face(&rimmed_sheet(rim, loops, Some(128)));
            let vertices = outer_edges(&topo, face).len();
            assert_eq!(vertices, if rim == Rim::Ellipse { 1 } else { 4 });
            assert_area(&topo, face, rim.area() - 128.0, label);
            let reason = refusal(&rimmed_sheet(rim, loops, Some(0)));
            assert!(reason.contains("contains it"), "{label}, {rim:?}: {reason}");
        }
    }

    // Two squares side by side, the holes in the one that is tagged.
    let mut loops: Vec<Loop> = holes.into_iter().map(|(points, _)| points).collect();
    loops.extend([square(-50.0, 50.0), square(60.0, 160.0)]);
    let reason = refusal(&planar_sheet(&loops, Some(128)));
    assert!(reason.contains("one enclosing outer boundary"), "{reason}");
}

/// The former limit on a face's sampled points held faces with few bounds.
/// These 71 take about 36,000.
#[test]
fn a_hole_tagged_outer_past_the_former_sample_limit_is_refused() {
    let sheet = |tagged: usize| {
        let mut step = Step::default();
        let mut bounds = Vec::new();
        for index in 0..=70_usize {
            let uses = if index == 70 {
                Rim::Spline.uses(&mut step)
            } else {
                let (x, y) = ((index % 10) as f64, (index / 10) as f64);
                let centre = [11.0f64.mul_add(x, -49.5), 11.0f64.mul_add(y, -33.0), 0.0];
                let vertex = step.vertex([centre[0] + 5.0, centre[1], 0.0]);
                vec![(step.arc(centre, 5.0, vertex, vertex), true)]
            };
            let edge_loop = step.edge_loop(&uses);
            let keyword = if index == tagged { OUTER } else { GENERIC };
            bounds.push(step.bound(keyword, edge_loop, true));
        }
        let surface = step.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let face = step.face(&bounds, surface, true);
        step.sheet(&[face])
    };
    let (topo, face) = only_face(&sheet(70));
    assert_eq!(topo.face(face).unwrap().inner_wires().len(), 70);
    assert_area(&topo, face, Rim::Spline.area() - 70.0 * 25.0 * PI, "tagged");
    let reason = refusal(&sheet(0));
    assert!(reason.contains("contains it"), "{reason}");
}

/// A sheet on the cylinder of radius 50 about `z`, bounded by loops of
/// rulings and level arcs given in `(angle, z)`.
fn cylinder_sheet(loops: &[Loop], tagged: Option<usize>) -> String {
    let radius = 50.0;
    let mut step = Step::default();
    let bounds: Vec<usize> = loops
        .iter()
        .enumerate()
        .map(|(index, points)| {
            let n = points.len();
            let ends: Vec<(usize, P3)> = points
                .iter()
                .map(|&[a, z]| {
                    let point = [radius * a.cos(), radius * a.sin(), z];
                    (step.vertex(point), point)
                })
                .collect();
            let uses: Vec<(usize, bool)> = (0..n)
                .map(|i| {
                    let j = (i + 1) % n;
                    let ([a, z], [b, _]) = (points[i], points[j]);
                    if a == b {
                        (step.line(ends[i], ends[j]), true)
                    } else {
                        let (from, to) = if a < b { (i, j) } else { (j, i) };
                        let arc = step.arc([0.0, 0.0, z], radius, ends[from].0, ends[to].0);
                        (arc, a < b)
                    }
                })
                .collect();
            let edge_loop = step.edge_loop(&uses);
            let keyword = if tagged == Some(index) {
                OUTER
            } else {
                GENERIC
            };
            // The outline, listed last, runs counter-clockwise, and the
            // holes the other way.
            step.bound(keyword, edge_loop, index + 1 == loops.len())
        })
        .collect();
    let placement = step.placement([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = step.add(&format!("CYLINDRICAL_SURFACE('',#{placement},{radius:?})"));
    let face = step.face(&bounds, surface, true);
    step.sheet(&[face])
}

fn rectangle([x0, y0]: [f64; 2], [x1, y1]: [f64; 2]) -> Loop {
    vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
}

/// An outline 100 wide and 100 high with a notch 20 wide down from the middle
/// of its top to half its height, `count` unit holes along its bottom, and
/// one hole 60 wide and 10 high whose bottom is at `y`. Widths are multiplied
/// by `scale`.
fn notched(count: u32, y: f64, scale: f64) -> Vec<Loop> {
    let mut loops: Vec<Loop> = (0..count)
        .map(|i| {
            let x = 2.0f64.mul_add(f64::from(i % 45), 5.0);
            let y = 2.0f64.mul_add(f64::from(i / 45), 5.0);
            rectangle([x, y], [x + 1.0, y + 1.0])
        })
        .collect();
    loops.push(rectangle([20.0, y], [80.0, y + 10.0]));
    loops.push(vec![
        [0.0, 0.0],
        [100.0, 0.0],
        [100.0, 100.0],
        [60.0, 100.0],
        [60.0, 50.0],
        [40.0, 50.0],
        [40.0, 100.0],
        [0.0, 100.0],
    ]);
    for points in &mut loops {
        for point in points {
            point[0] *= scale;
        }
    }
    loops
}

/// The same sheet turned a quarter on a cylinder of radius 50, its notch
/// coming in from one side: the hole crosses it along a ruling, which is
/// read by its two ends, where a level arc is read at many points.
fn notched_across_rulings(count: u32, y: f64) -> Vec<Loop> {
    let mut loops = notched(count, y, 1.0);
    for points in &mut loops {
        for point in points.iter_mut() {
            *point = [0.02 * point[1], point[0]];
        }
        points.reverse();
    }
    loops
}

/// A hole whose corners all lie inside a concave outline, while one side
/// spans the notch between them, is not inside it.
#[test]
fn a_hole_that_spans_a_notch_of_a_large_face_is_refused() {
    // The hole's top 1e-3 above the notch's floor crosses it as well.
    for y in [60.0, 45.0, 40.001] {
        for tagged in [None, Some(128)] {
            let reason = refusal(&planar_sheet(&notched(127, y, 1.0), tagged));
            assert!(
                reason.contains("one enclosing outer boundary"),
                "{y}, {tagged:?}: {reason}"
            );
        }
        for loops in [notched(127, y, 0.02), notched_across_rulings(127, y)] {
            let reason = refusal(&cylinder_sheet(&loops, None));
            assert!(
                reason.contains("one enclosing outer boundary"),
                "{y}, cylinder: {reason}"
            );
        }
    }
    // Below the notch, 1e-3 from it, and touching it, it is a hole.
    let expected = 100.0 * 100.0 - 20.0 * 50.0 - 60.0 * 10.0 - 127.0;
    for y in [30.0, 39.999, 40.0] {
        for tagged in [None, Some(128)] {
            let label = format!("{y}, {tagged:?}");
            let (topo, face) = only_face(&planar_sheet(&notched(127, y, 1.0), tagged));
            assert_eq!(outer_box(&topo, face), [0.0, 0.0, 100.0, 100.0], "{label}");
            assert_eq!(topo.face(face).unwrap().inner_wires().len(), 128);
            assert_area(&topo, face, expected, &label);

            // One radian of arc is 50 long.
            for loops in [notched(127, y, 0.02), notched_across_rulings(127, y)] {
                let (topo, face) = only_face(&cylinder_sheet(&loops, tagged));
                assert_eq!(outer_edges(&topo, face).len(), 8, "{label}");
                assert_eq!(topo.face(face).unwrap().inner_wires().len(), 128);
                assert_area(&topo, face, expected, &label);
            }
        }
    }
}

/// A tag on a cylinder face past the former limits is held to the
/// classification too, and one on a surface whose bounds nothing classifies
/// is refused.
#[test]
fn a_tag_on_a_large_curved_face_is_checked_or_refused() {
    let reason = refusal(&cylinder_sheet(&notched(127, 30.0, 0.02), Some(0)));
    assert!(reason.contains("contains it"), "{reason}");

    let bilinear = |holes: u32, tagged: usize| {
        let mut step = Step::default();
        let mut loops: Vec<Loop> = unit_holes(holes).into_iter().map(|(l, _)| l).collect();
        loops.push(square(-50.0, 50.0));
        let bounds: Vec<usize> = loops
            .iter()
            .enumerate()
            .map(|(index, points)| {
                let edges = step.polygon(points, 0.0);
                let uses: Vec<(usize, bool)> = edges.into_iter().map(|edge| (edge, true)).collect();
                let edge_loop = step.edge_loop(&uses);
                step.bound(
                    if index == tagged { OUTER } else { GENERIC },
                    edge_loop,
                    true,
                )
            })
            .collect();
        let poles = [[-50.0, -50.0], [-50.0, 50.0], [50.0, -50.0], [50.0, 50.0]]
            .map(|[x, y]| step.triple("CARTESIAN_POINT", [x, y, 0.0]));
        let surface = step.add(&format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,\
             (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            poles[0], poles[1], poles[2], poles[3]
        ));
        let face = step.face(&bounds, surface, true);
        step.sheet(&[face])
    };
    // Within the former limits the tag is the file's word, as it was.
    let (topo, face) = only_face(&bilinear(127, 127));
    assert_eq!(outer_box(&topo, face), [-50.0, -50.0, 50.0, 50.0]);
    let reason = refusal(&bilinear(128, 128));
    assert!(reason.contains("cannot be checked"), "{reason}");
}
