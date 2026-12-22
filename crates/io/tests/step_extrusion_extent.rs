//! `SURFACE_OF_LINEAR_EXTRUSION` is unbounded along its sweep: the `VECTOR`'s
//! magnitude scales `v` and does not end the surface. The reader built it over
//! `v` in `[0, 1]` alone, so a wall anywhere else (a 5 mm wall on a unit
//! vector, or MAMBO's B15, whose ellipse is stated 10 000 mm above the plate)
//! was imported on a patch that does not carry it.
//!
//! The fixtures are hand-written half plates: a wall swept from half an
//! ellipse or a spline, a flat back, and two planar caps, with the swept
//! curve and the vector stated wherever a writer may put them.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_math::nurbs::NurbsSurface;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{solid_bounding_box, solid_volume};
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const A: f64 = 50.0;
const B: f64 = 25.0;
const HEIGHT: f64 = 5.0;

/// The curve a wall is swept from.
#[derive(Clone, Copy, Debug)]
enum Profile {
    /// The upper half of the `A` by `B` ellipse.
    Ellipse,
    /// A quadratic arch `(-A, 0)`, `(0, 2B)`, `(A, 0)`.
    Arch,
    /// The arch from a twisted curve that rises and falls by about this much.
    RisingArch(f64),
    /// The arch as the first span of a spline whose second span, which no
    /// face uses, runs on past it to this height.
    ArchRunningOn(f64),
    /// The same with a second span that first turns square to the chord: two
    /// of the control points lie side by side across the sweep.
    ArchTurningOff(f64),
    /// The same with a second span that comes back over the arch's start.
    ArchComingBack(f64),
}

/// A half plate from `z = 0` to `HEIGHT` leaning by `lean` in `x` over its
/// height, its wall swept by `magnitude` along `(lean, 0, HEIGHT)` (downwards
/// when `magnitude` is negative) from a curve stated at height `level`.
#[derive(Clone, Copy)]
struct Plate {
    profile: Profile,
    level: f64,
    magnitude: f64,
    down: bool,
    lean: f64,
}

impl Plate {
    const fn new(profile: Profile, level: f64, magnitude: f64, down: bool) -> Self {
        Self {
            profile,
            level,
            magnitude,
            down,
            lean: 0.0,
        }
    }

    fn volume(self) -> f64 {
        HEIGHT
            * match self.profile {
                Profile::Ellipse => PI * A * B / 2.0,
                // A parabolic segment of chord `2A` and rise `B`.
                _ => 4.0 / 3.0 * A * B,
            }
    }

    fn step(self) -> String {
        let mut step = Step::default();
        let shift = |z: f64| self.lean * z / HEIGHT;
        let at = |x: f64, z: f64| [x + shift(z), 0.0, z];
        let corners = [
            step.vertex(at(-A, 0.0)),
            step.vertex(at(A, 0.0)),
            step.vertex(at(-A, HEIGHT)),
            step.vertex(at(A, HEIGHT)),
        ];
        // The curved rims run from +A to -A, counter-clockwise from above.
        // The rims are the swept curve moved up, unless it is out of level.
        let rim = match self.profile {
            Profile::RisingArch(_) => Self {
                profile: Profile::Arch,
                ..self
            },
            _ => self,
        };
        let low_curve = rim.curve(&mut step, shift(0.0), 0.0);
        let top_curve = rim.curve(&mut step, shift(HEIGHT), HEIGHT);
        let low = step.edge(corners[1], corners[0], low_curve);
        let top = step.edge(corners[3], corners[2], top_curve);
        let low_chord = step.line(corners[0], at(-A, 0.0), corners[1], at(A, 0.0));
        let top_chord = step.line(corners[2], at(-A, HEIGHT), corners[3], at(A, HEIGHT));
        let left = step.line(corners[0], at(-A, 0.0), corners[2], at(-A, HEIGHT));
        let right = step.line(corners[1], at(A, 0.0), corners[3], at(A, HEIGHT));

        let swept = self.curve(&mut step, shift(self.level), self.level);
        let sign = if self.down { -1.0 } else { 1.0 };
        let length = self.lean.hypot(HEIGHT);
        let direction = step.direction([sign * self.lean / length, 0.0, sign * HEIGHT / length]);
        let vector = step.add(&format!("VECTOR('',#{direction},{:?})", self.magnitude));
        let wall = step.add(&format!(
            "SURFACE_OF_LINEAR_EXTRUSION('',#{swept},#{vector})"
        ));
        let bottom = step.plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let lid = step.plane([0.0, 0.0, HEIGHT], [0.0, 0.0, 1.0]);
        let back = step.plane([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);

        // The curve runs counter-clockwise, so `C' x V` points out of the
        // plate for an upward sweep.
        let faces = [
            step.face(
                wall,
                !self.down,
                &[(low, true), (left, true), (top, false), (right, false)],
            ),
            step.face(bottom, false, &[(low_chord, false), (low, false)]),
            step.face(lid, true, &[(top_chord, true), (top, true)]),
            step.face(
                back,
                false,
                &[
                    (low_chord, true),
                    (right, true),
                    (top_chord, false),
                    (left, false),
                ],
            ),
        ];
        step.solid(&faces)
    }

    fn curve(self, step: &mut Step, x: f64, z: f64) -> u64 {
        match self.profile {
            Profile::Ellipse => {
                let placement = step.placement([x, 0.0, z], [0.0, 0.0, 1.0]);
                step.add(&format!("ELLIPSE('',#{placement},{A:?},{B:?})"))
            }
            Profile::Arch => {
                let poles = [[A, 0.0], [0.0, 2.0 * B], [-A, 0.0]]
                    .map(|[px, py]| step.point([px + x, py, z]));
                step.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),\
                     (0.,1.),.UNSPECIFIED.)",
                    poles[0], poles[1], poles[2]
                ))
            }
            // As a cubic: three control points always lie in a plane.
            Profile::RisingArch(rise) => {
                let poles = [
                    [A, 0.0, 0.0],
                    [A / 3.0, 4.0 / 3.0 * B, rise],
                    [-A / 3.0, 4.0 / 3.0 * B, -rise],
                    [-A, 0.0, 0.3 * rise],
                ]
                .map(|[px, py, pz]| step.point([px + x, py, pz + z]));
                step.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',3,(#{},#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,\
                     (4,4),(0.,1.),.UNSPECIFIED.)",
                    poles[0], poles[1], poles[2], poles[3]
                ))
            }
            Profile::ArchRunningOn(far)
            | Profile::ArchTurningOff(far)
            | Profile::ArchComingBack(far) => {
                let [next, last] = match self.profile {
                    Profile::ArchComingBack(_) => [-A, A],
                    Profile::ArchTurningOff(_) => [-A, -2.0 * A],
                    _ => [-1.5 * A, -2.0 * A],
                };
                let poles = [
                    [A, 0.0, 0.0],
                    [0.0, 2.0 * B, 0.0],
                    [-A, 0.0, 0.0],
                    [next, -10.0, 0.0],
                    [last, 0.0, far],
                ]
                .map(|[px, py, pz]| step.point([px + x, py, pz + z]));
                step.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,\
                     (3,2,3),(0.,1.,2.),.UNSPECIFIED.)",
                    poles[0], poles[1], poles[2], poles[3], poles[4]
                ))
            }
        }
    }
}

/// A STEP data section under construction: entities numbered from `#1`.
#[derive(Default)]
struct Step {
    data: String,
    next: u64,
}

impl Step {
    fn add(&mut self, body: &str) -> u64 {
        self.next += 1;
        writeln!(self.data, "#{} = {body};", self.next).unwrap();
        self.next
    }

    fn point(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    fn direction(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    fn placement(&mut self, origin: [f64; 3], axis: [f64; 3]) -> u64 {
        let (origin, axis) = (self.point(origin), self.direction(axis));
        let reference = self.direction([1.0, 0.0, 0.0]);
        self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    fn plane(&mut self, origin: [f64; 3], normal: [f64; 3]) -> u64 {
        let placement = self.placement(origin, normal);
        self.add(&format!("PLANE('',#{placement})"))
    }

    fn vertex(&mut self, at: [f64; 3]) -> u64 {
        let point = self.point(at);
        self.add(&format!("VERTEX_POINT('',#{point})"))
    }

    fn edge(&mut self, from: u64, to: u64, curve: u64) -> u64 {
        self.add(&format!("EDGE_CURVE('',#{from},#{to},#{curve},.T.)"))
    }

    fn line(&mut self, from: u64, p: [f64; 3], to: u64, q: [f64; 3]) -> u64 {
        let delta: [f64; 3] = std::array::from_fn(|i| q[i] - p[i]);
        let length = delta.iter().map(|d| d * d).sum::<f64>().sqrt();
        let (origin, direction) = (self.point(p), self.direction(delta.map(|d| d / length)));
        let vector = self.add(&format!("VECTOR('',#{direction},1.)"));
        let line = self.add(&format!("LINE('',#{origin},#{vector})"));
        self.edge(from, to, line)
    }

    fn face(&mut self, surface: u64, same_sense: bool, uses: &[(u64, bool)]) -> u64 {
        let flag = |forward: bool| if forward { ".T." } else { ".F." };
        let uses: Vec<String> = uses
            .iter()
            .map(|&(edge, forward)| {
                let id = self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{})", flag(forward)));
                format!("#{id}")
            })
            .collect();
        let edge_loop = self.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = self.add(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
        self.add(&format!(
            "ADVANCED_FACE('',(#{bound}),#{surface},{})",
            flag(same_sense)
        ))
    }

    fn solid(mut self, faces: &[u64]) -> String {
        let faces: Vec<String> = faces.iter().map(|face| format!("#{face}")).collect();
        let shell = self.add(&format!("CLOSED_SHELL('',({}))", faces.join(",")));
        let brep = self.add(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let length = self.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        let angle = self.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        let solid_angle = self.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) \
             REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{brep}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\n\
             ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }
}

fn import(plate: Plate) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(&plate.step(), &mut topo).unwrap();
    assert_eq!(solids.len(), 1);
    (topo, solids[0])
}

fn wall(topo: &Topology, solid: SolidId) -> &NurbsSurface {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|face| match topo.face(face).unwrap().surface() {
            FaceSurface::Nurbs(surface) => Some(surface),
            _ => None,
        })
        .expect("the swept wall is a NURBS face")
}

/// Every boundary point of every face lies on that face's own carrier.
fn assert_edges_on_faces(topo: &Topology, solid: SolidId, label: &str) {
    for id in solid_faces(topo, solid).unwrap() {
        let surface = topo.face(id).unwrap().surface();
        for edge in face_edges(topo, id).unwrap() {
            let edge = topo.edge(edge).unwrap();
            let start = topo.vertex(edge.start()).unwrap().point();
            let end = topo.vertex(edge.end()).unwrap().point();
            let (first, last) = edge.strict_domain().unwrap();
            for step in 0..=16 {
                let t = (last - first).mul_add(f64::from(step) / 16.0, first);
                let point = edge.curve().evaluate_with_endpoints(t, start, end);
                let distance = if let FaceSurface::Plane { normal, d } = surface {
                    (normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs()
                } else {
                    let (u, v) = surface.project_point(point).unwrap();
                    (surface.evaluate(u, v).unwrap() - point).length()
                };
                assert!(distance < 1e-7, "{label}: {point:?} is {distance:e} off");
            }
        }
    }
}

fn assert_sound(topo: &Topology, solid: SolidId, volume: f64, label: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    assert_edges_on_faces(topo, solid, label);
    let measured = solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (measured - volume).abs() < 1e-7 * volume,
        "{label}: volume {measured}, expected {volume}"
    );
    let mesh = tessellate_solid(topo, solid, 0.05).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}");
    assert_eq!(non_manifold_edge_count(&mesh), 0, "{label}");
}

/// Where writers put the swept curve and how long they state the vector.
const PLACEMENTS: [(f64, f64, bool); 9] = [
    // A unit vector from the bottom of a 5 mm wall, up and from its top down.
    (0.0, 1.0, false),
    (HEIGHT, 1.0, true),
    // MAMBO B15: the curve 10 000 mm above the plate.
    (10_000.0, 1.0, true),
    (-10_000.0, 1.0, false),
    // The curve within the wall, and the wall behind it.
    (2.0, 1.0, false),
    (HEIGHT + 3.0, 1.0, false),
    // Vectors longer and shorter than the wall.
    (-20.0, 7.5, false),
    (0.0, 0.01, false),
    (0.0, 2.0 * HEIGHT, false),
];

#[test]
fn a_wall_anywhere_along_its_sweep_imports_on_its_carrier() {
    for profile in [Profile::Ellipse, Profile::Arch] {
        for (level, magnitude, down) in PLACEMENTS {
            let plate = Plate::new(profile, level, magnitude, down);
            let label = format!("level {level}, vector {magnitude}, down {down}");
            let (topo, solid) = import(plate);
            assert_sound(&topo, solid, plate.volume(), &label);
            // A patch the vector already carries past the wall stays as long
            // as it was, and the box of a NURBS face reads its patch.
            if magnitude <= HEIGHT || level != 0.0 {
                let bounds = solid_bounding_box(&topo, solid).unwrap();
                assert!(
                    bounds.min.z() > -1e-6 && bounds.max.z() < HEIGHT + 1e-6,
                    "{label}: {bounds:?}"
                );
            }

            let text = write_step(&topo, &[solid]).unwrap();
            let mut again = Topology::new();
            let solids = read_step(&text, &mut again).unwrap();
            assert_sound(&again, solids[0], plate.volume(), &label);
        }
    }
}

/// A sweep that leans over its curve's plane: the curve still lies square to
/// neither the sweep nor the wall's rulings.
#[test]
fn a_leaning_wall_imports_on_its_carrier() {
    for profile in [Profile::Ellipse, Profile::Arch] {
        for (level, magnitude, down) in PLACEMENTS {
            let plate = Plate {
                lean: 3.0,
                ..Plate::new(profile, level, magnitude, down)
            };
            let label = format!("leaning, level {level}, vector {magnitude}, down {down}");
            let (topo, solid) = import(plate);
            assert_sound(&topo, solid, plate.volume(), &label);
        }
    }
}

/// `v` keeps STEP's meaning, `C(u) + v V`, so pcurves still apply, and a wall
/// the vector already spans is built as before.
#[test]
fn the_patch_keeps_the_parameters_of_the_file() {
    let (topo, solid) = import(Plate::new(Profile::Arch, 0.0, HEIGHT, false));
    assert_eq!(wall(&topo, solid).knots_v(), [0.0, 0.0, 1.0, 1.0]);
    let (topo, solid) = import(Plate::new(Profile::Arch, 0.0, 2.0 * HEIGHT, false));
    assert_eq!(wall(&topo, solid).knots_v(), [0.0, 0.0, 1.0, 1.0]);

    let (topo, solid) = import(Plate::new(Profile::Arch, 10_000.0, 1.0, true));
    let surface = wall(&topo, solid);
    assert_eq!(surface.knots_v(), [9_995.0, 9_995.0, 10_000.0, 10_000.0]);
    let point = surface.evaluate(0.25, 9_997.0);
    assert!((point - Point3::new(A / 2.0, 0.75 * B, 3.0)).length() < 1e-9);
}

/// Cuts, intersects and fuses a plate whose wall is stated 10 000 mm away with
/// a box over `x < -30`, where the plate's section has area `removed`.
fn assert_cut(profile: Profile, removed: f64) {
    let plate = Plate::new(profile, 10_000.0, 1.0, true);
    let (mut topo, solid) = import(plate);
    let tool = make_box(&mut topo, 40.0, 60.0, 20.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(-70.0, -30.0, -10.0)).unwrap();
    for (op, volume) in [
        (BooleanOp::Cut, plate.volume() - HEIGHT * removed),
        (BooleanOp::Intersect, HEIGHT * removed),
        (
            BooleanOp::Fuse,
            plate.volume() - HEIGHT * removed + 40.0 * 60.0 * 20.0,
        ),
    ] {
        let result = boolean(&mut topo, op, solid, tool).unwrap();
        assert_sound(&topo, result, volume, &format!("{op:?}"));
    }
}

/// On the patch `v` in `[0, 1]` the wall was not where the plate is, and no
/// boolean could find its sections.
#[test]
fn an_imported_wall_can_be_cut() {
    // Under the arch `y = B (1 - x^2 / A^2)` from -50 to -30.
    assert_cut(
        Profile::Arch,
        B * (20.0 - (125_000.0 - 27_000.0) / (3.0 * A * A)),
    );
}

/// The same on half an ellipse. A plate whose vector spans its wall exactly,
/// which the reader has always imported whole, is refused alike.
#[test]
#[ignore = "ready repro: the GFA leaves free edges cutting half a closed elliptic NURBS wall"]
fn an_imported_half_ellipse_wall_can_be_cut() {
    let t = 30.0 / A;
    assert_cut(
        Profile::Ellipse,
        A * B / 2.0 * (t.acos() - t * t.mul_add(-t, 1.0).sqrt()),
    );
}

/// A curve that is not level: the stretch depends on where along it the wall
/// runs, and a part no face uses may lie far from the wall.
#[test]
fn a_wall_swept_from_a_curve_out_of_level_is_carried() {
    for profile in [
        Profile::RisingArch(1.0),
        Profile::RisingArch(-40.0),
        Profile::ArchRunningOn(1.0),
        Profile::ArchRunningOn(1e3),
        Profile::ArchRunningOn(-1e6),
        Profile::ArchTurningOff(1.0),
        Profile::ArchTurningOff(-1e6),
    ] {
        let plate = Plate::new(profile, 0.0, 1.0, false);
        let (topo, solid) = import(plate);
        assert_sound(&topo, solid, plate.volume(), &format!("{profile:?}"));
        if !matches!(profile, Profile::RisingArch(_)) {
            let (low, high) = wall(&topo, solid).domain_v();
            assert!(high - low < 6.0, "{profile:?}: swept from {low} to {high}");
        }
    }
}

/// The second span comes back over the arch's start at another height, so a
/// longer sweep would cover the wall's edge twice. Swept over the wall alone it
/// does not, and that patch stands. (A longer one measured 187 000 times the
/// plate at 2e7 mm.)
#[test]
fn a_wall_its_patch_already_carries_keeps_that_patch() {
    for far in [1.0, 100.0, -1e3, 2e7] {
        let plate = Plate::new(Profile::ArchComingBack(far), 0.0, HEIGHT, false);
        let (topo, solid) = import(plate);
        assert_eq!(wall(&topo, solid).domain_v(), (0.0, 1.0), "{far:e}");
        let measured = solid_volume(&topo, solid, 0.01).unwrap();
        assert!(
            (measured - plate.volume()).abs() < 1e-9 * plate.volume(),
            "{far:e}: volume {measured}"
        );
    }
}
