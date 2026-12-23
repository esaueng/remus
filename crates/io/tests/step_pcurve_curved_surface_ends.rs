//! #2027: pcurve ends on curved analytic surfaces, held to their vertices
//! by distance rather than by angle.
//!
//! - A vertex at a sphere's pole has no longitude of its own, so an
//!   untrimmed B-spline `PCURVE` that reaches the pole at any other than
//!   the projection's arbitrary one was refused as a miss of a radian.
//! - An end a few billionths of a radian from its vertex, nanometres' less
//!   than the linear tolerance on the surface, passed the endpoint check
//!   and was then refused as no lift of the vertex.
//!
//! The files this was found in are not committed. The fixture is a
//! hand-written STEP octant of a ball in the same entity pattern: its three
//! arcs are `SURFACE_CURVE`s whose only pcurve is a cubic B-spline on the
//! sphere with no declared trim, and two of them meet at the pole.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt::Write as _;

use remus_io::IoError;
use remus_io::step::read_step_with_report;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const RADIUS: f64 = 2.0;
const VOLUME: f64 = PI * RADIUS * RADIUS * RADIUS / 6.0;

/// A STEP data section under construction: entities numbered from `#1`.
#[derive(Default)]
struct Step {
    data: String,
    next: u64,
    /// Radius of the circles [`Step::arc`] writes.
    carrier: f64,
}

impl Step {
    fn add(&mut self, body: &str) -> u64 {
        self.next += 1;
        writeln!(self.data, "#{} = {body};", self.next).unwrap();
        self.next
    }

    fn list(&mut self, bodies: impl IntoIterator<Item = String>) -> String {
        bodies
            .into_iter()
            .map(|body| format!("#{}", self.add(&body)))
            .collect::<Vec<_>>()
            .join(",")
    }

    fn point(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    fn direction(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    fn placement(&mut self, origin: [f64; 3], axis: [f64; 3], reference: [f64; 3]) -> u64 {
        let origin = self.point(origin);
        let axis = self.direction(axis);
        let reference = self.direction(reference);
        self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    /// The straight edge from the octant's corner to `to`, on the sphere.
    fn spoke(&mut self, (corner, from): (u64, [f64; 3]), (vertex, to): (u64, [f64; 3])) -> u64 {
        let origin = self.point(from);
        let along = minus(to, from);
        let direction = self.direction(along.map(|x| x / length(along)));
        let vector = self.add(&format!("VECTOR('',#{direction},1.)"));
        let line = self.add(&format!("LINE('',#{origin},#{vector})"));
        self.add(&format!("EDGE_CURVE('',#{corner},#{vertex},#{line},.T.)"))
    }

    /// The circle arc about `axis` through `centre` from `from` to `to`,
    /// whose one pcurve on `sphere` is a straight cubic B-spline between the
    /// two points of `trace`, or the polyline through more of them, trimmed
    /// to `declared` in steps of it.
    fn arc(
        &mut self,
        sphere: u64,
        (centre, axis): ([f64; 3], [f64; 3]),
        (from, start): (u64, [f64; 3]),
        to: u64,
        (trace, declared): (&[[f64; 2]], Option<f64>),
    ) -> u64 {
        let out = minus(start, centre);
        let radius = self.carrier - RADIUS + length(out);
        let placement = self.placement(centre, axis, out.map(|x| x / length(out)));
        let circle = self.add(&format!("CIRCLE('',#{placement},{radius:?})"));
        let (degree, poles, knots) = if let [[u0, v0], [u1, v1]] = *trace {
            let between = |t: f64| [u0 + t * (u1 - u0), v0 + t * (v1 - v0)];
            let poles = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(between).to_vec();
            (3, poles, "(4,4),(0.,1.)".to_owned())
        } else {
            let last = trace.len() - 1;
            let inner = "1,".repeat(last - 1);
            let knots: Vec<_> = (0..=last).map(|k| format!("{k}.")).collect();
            (
                1,
                trace.to_vec(),
                format!("(2,{inner}2),({})", knots.join(",")),
            )
        };
        let poles = self.list(
            poles
                .into_iter()
                .map(|[u, v]| format!("CARTESIAN_POINT('',({u:?},{v:?}))")),
        );
        let mut spline = self.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({poles}),.UNSPECIFIED.,.F.,.F.,{knots},.UNSPECIFIED.)"
        ));
        if let Some(end) = declared {
            spline = self.add(&format!(
                "TRIMMED_CURVE('',#{spline},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({end:?})),.T.,.PARAMETER.)"
            ));
        }
        let context = self.add(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() \
REPRESENTATION_CONTEXT('2D SPACE','') )",
        );
        let representation = self.add(&format!(
            "DEFINITIONAL_REPRESENTATION('',(#{spline}),#{context})"
        ));
        let pcurve = self.add(&format!("PCURVE('',#{sphere},#{representation})"));
        let curve = self.add(&format!(
            "SURFACE_CURVE('',#{circle},(#{pcurve}),.PCURVE_S1.)"
        ));
        self.add(&format!("EDGE_CURVE('',#{from},#{to},#{curve},.T.)"))
    }

    /// A face bounded by one loop of `(edge, forward)` uses.
    fn face(&mut self, uses: [(u64, bool); 3], surface: u64) -> u64 {
        let uses = self.list(uses.map(|(edge, forward)| {
            let sense = if forward { ".T." } else { ".F." };
            format!("ORIENTED_EDGE('',*,*,#{edge},{sense})")
        }));
        let edge_loop = self.add(&format!("EDGE_LOOP('',({uses}))"));
        let bound = self.add(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
        self.add(&format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"))
    }

    fn file(mut self, faces: [u64; 4], uncertainty: f64) -> String {
        let faces = faces.map(|id| format!("#{id}")).join(",");
        let shell = self.add(&format!("CLOSED_SHELL('',({faces}))"));
        let brep = self.add(&format!("MANIFOLD_SOLID_BREP('octant',#{shell})"));
        let length = self.add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )");
        let angle = self.add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )");
        let solid_angle = self.add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )");
        let uncertainty = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({uncertainty:?}),#{length},'distance_accuracy_value','')"
        ));
        let context = self.add(&format!(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) REPRESENTATION_CONTEXT('','') )"
        ));
        self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('octant',(#{brep}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
FILE_NAME('octant.stp','2026-12-23T00:00:00',(''),(''),'','','');\n\
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }
}

fn minus(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn length([x, y, z]: [f64; 3]) -> f64 {
    x.hypot(y).hypot(z)
}

/// How a ball octant's file departs from the exact one.
#[derive(Clone, Copy)]
struct Octant {
    /// How far round every pcurve on the sphere lies from its arc.
    turned: f64,
    /// How far the equator's pcurve lies from its arc besides, in `(u, v)`.
    equator_off: [f64; 2],
    /// Longitude of the sphere's reference direction.
    reference: f64,
    /// How far below the pole the pcurve from `x` ends.
    short: f64,
    /// A longitude that pcurve turns to there and runs on past the pole at.
    detour: Option<f64>,
    /// The pcurve from `y` stops short and turns so, not the one from `x`.
    from_y: bool,
    /// That pcurve declares its trim, and it ends where the turn does.
    declared: bool,
    /// The octant's corner lies at `y = -1`, so the arc from `x` to the pole
    /// is one of a small circle, whose longitude runs from 0 to `atan(1/2)`.
    small_circle: bool,
    /// Radius of the circles the arcs lie on.
    carrier: f64,
    /// The file's declared uncertainty.
    uncertainty: f64,
}

impl Octant {
    const EXACT: Self = Self {
        turned: 0.0,
        equator_off: [0.0; 2],
        reference: 0.0,
        short: 0.0,
        detour: None,
        from_y: false,
        declared: false,
        small_circle: false,
        carrier: RADIUS,
        uncertainty: 1e-7,
    };
}

/// The octant `x, y, z ≥ 0` of a ball about the origin. Every pcurve on the
/// sphere lies `turned` radians round from the arc it stands for.
fn octant(turned: f64, uncertainty: f64) -> String {
    octant_file(Octant {
        turned,
        uncertainty,
        ..Octant::EXACT
    })
}

fn octant_file(octant: Octant) -> String {
    let mut step = Step {
        carrier: octant.carrier,
        ..Step::default()
    };
    let (x, y, z) = ([RADIUS, 0.0, 0.0], [0.0, RADIUS, 0.0], [0.0, 0.0, RADIUS]);
    let corner = [0.0, if octant.small_circle { -1.0 } else { 0.0 }, 0.0];
    let [o, vx, vy, vz] = [corner, x, y, z].map(|at| {
        let point = step.point(at);
        step.add(&format!("VERTEX_POINT('',#{point})"))
    });
    let origin = [0.0; 3];
    let (sin, cos) = octant.reference.sin_cos();
    let frame = step.placement(origin, [0.0, 0.0, 1.0], [cos, sin, 0.0]);
    let sphere = step.add(&format!("SPHERICAL_SURFACE('',#{frame},{RADIUS:?})"));
    let uv = |u: f64, v: f64| [u - octant.reference + octant.turned, v];
    let off = |at: [f64; 2]| [at[0] + octant.equator_off[0], at[1] + octant.equator_off[1]];
    let quarter = FRAC_PI_2;
    let equator = step.arc(
        sphere,
        (origin, [0.0, 0.0, 1.0]),
        (vx, x),
        vy,
        (&[off(uv(0.0, 0.0)), off(uv(quarter, 0.0))], None),
    );
    let mut meridians = [0.0, quarter].map(|u| vec![uv(u, 0.0), uv(u, quarter)]);
    // The plane of the arc from `x`: its outward normal, and its centre.
    let mut front = ([0.0, -1.0, 0.0], origin);
    if octant.small_circle {
        // The plane x - 2y + z = 2.
        let sixth = 1.0 / 6.0_f64.sqrt();
        let third = 1.0 / 3.0;
        front = ([sixth, -2.0 * sixth, sixth], [third, -2.0 * third, third]);
        let from = minus(x, front.1);
        let to = minus(z, front.1);
        let radius = length(from);
        let sweep = 2.0 * (0.5 * length(minus(z, x)) / radius).asin();
        meridians[0] = (0..64)
            .map(|step| {
                let angle = sweep * f64::from(step) / 64.0;
                let (a, b) = (
                    (sweep - angle).sin() / sweep.sin(),
                    angle.sin() / sweep.sin(),
                );
                let [x, y, z] = [0, 1, 2].map(|k| a * from[k] + b * to[k] + front.1[k]);
                uv(y.atan2(x), z.atan2(x.hypot(y)))
            })
            .chain([uv(0.5_f64.atan(), quarter)])
            .collect();
    }
    let turning = usize::from(octant.from_y);
    let below = quarter - octant.short;
    let mut declared = [None; 2];
    if let Some(last) = meridians[turning].last_mut() {
        last[1] = below;
    }
    if let Some(u) = octant.detour {
        meridians[turning].extend([[u, below], [u, 1.7]]);
        if octant.declared {
            declared[turning] = Some(meridians[turning].len() as f64 - 2.0);
        }
    }
    let from_x = step.arc(
        sphere,
        (front.1, front.0),
        (vx, x),
        vz,
        (&meridians[0], declared[0]),
    );
    let from_y = step.arc(
        sphere,
        (origin, [1.0, 0.0, 0.0]),
        (vy, y),
        vz,
        (&meridians[1], declared[1]),
    );
    let [ox, oy, oz] = [(vx, x), (vy, y), (vz, z)].map(|to| step.spoke((o, corner), to));
    let mut plane = |normal: [f64; 3], reference: [f64; 3]| {
        let frame = step.placement(corner, normal, reference);
        step.add(&format!("PLANE('',#{frame})"))
    };
    let along = minus(x, corner);
    let floor = plane([0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let front = plane(front.0, along.map(|x| x / length(along)));
    let side = plane([-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let faces = [
        step.face([(equator, true), (from_y, true), (from_x, false)], sphere),
        step.face([(oy, true), (equator, false), (ox, false)], floor),
        step.face([(ox, true), (from_x, true), (oz, false)], front),
        step.face([(oz, true), (from_y, false), (oy, false)], side),
    ];
    step.file(faces, octant.uncertainty)
}

/// The sphere face of `solid`, after checking the census: one sphere and
/// three planes.
fn sphere_face(topo: &Topology, solid: SolidId) -> FaceId {
    let mut spheres = Vec::new();
    let mut planes = 0;
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Sphere(_) => spheres.push(face),
            FaceSurface::Plane { .. } => planes += 1,
            other => panic!("unexpected carrier {other:?}"),
        }
    }
    assert_eq!((spheres.len(), planes), (1, 3));
    spheres[0]
}

/// Every use of the sphere face keeps a pcurve that runs between its
/// oriented vertices within their tolerance, on the lift `turns`.
fn assert_uses(topo: &Topology, solid: SolidId, turns: i32) {
    assert_uses_lift(topo, solid, &[(turns, 0); 3]);
}

/// [`assert_uses`] with each use's own lift count, in loop order.
fn assert_uses_lift(topo: &Topology, solid: SolidId, turns: &[(i32, i32); 3]) {
    let face = sphere_face(topo, solid);
    let surface = topo.face(face).unwrap().surface();
    let loops = topo.face(face).unwrap().boundary_loops().to_vec();
    assert_eq!(loops.len(), 1);
    let uses = topo.face_loop(loops[0]).unwrap().coedges().to_vec();
    assert_eq!(uses.len(), 3);
    for (id, &turns) in uses.into_iter().zip(turns) {
        let coedge = topo.coedge(id).unwrap();
        let edge = topo.edge(coedge.edge()).unwrap();
        let pcurve = coedge.pcurve().expect("stored pcurve");
        let (start, end) = if coedge.is_forward() {
            (edge.start(), edge.end())
        } else {
            (edge.end(), edge.start())
        };
        for (t, vertex) in [(pcurve.t_start(), start), (pcurve.t_end(), end)] {
            let uv = pcurve.evaluate(t);
            let vertex = topo.vertex(vertex).unwrap();
            let gap = (surface.evaluate(uv.x(), uv.y()).unwrap() - vertex.point()).length();
            assert!(gap <= vertex.tolerance(), "{gap:e}");
        }
        let winding = coedge.periodic_winding();
        assert_eq!((winding.u(), winding.v()), turns);
    }
}

fn assert_octant(topo: &Topology, solid: SolidId, turns: i32) {
    assert_uses(topo, solid, turns);
    let validation = validate_solid(topo, solid).unwrap();
    assert!(validation.is_valid(), "{:?}", validation.issues);
    let volume = solid_volume(topo, solid, 0.001).unwrap();
    assert!((volume - VOLUME).abs() <= 1e-6 * VOLUME, "{volume}");
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
}

fn import(step: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let report = read_step_with_report(step, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 1);
    assert!(
        report.diagnostics().is_empty(),
        "{:?}",
        report.diagnostics()
    );
    let solid = report.solids()[0];
    (topo, solid)
}

/// Pcurves that reach the pole at their own longitude import, on any lift,
/// and survive a write, a move and a write of the moved solid.
#[test]
fn pcurves_that_meet_at_a_pole_import_on_every_lift() {
    for (turned, turns) in [(0.0, 0), (TAU, 1), (-2.0 * TAU, -2)] {
        let (mut topo, solid) = import(&octant(turned, 1e-7));
        assert_octant(&topo, solid, turns);

        let written = write_step(&topo, &[solid]).unwrap();
        let (again, reread) = import(&written);
        assert_octant(&again, reread, turns);

        let moved = Mat4::translation(3.0, -4.0, 5.0) * Mat4::rotation_x(0.7);
        transform_solid(&mut topo, solid, &moved).unwrap();
        assert_octant(&topo, solid, turns);
        let written = write_step(&topo, &[solid]).unwrap();
        let (again, reread) = import(&written);
        assert_octant(&again, reread, turns);
    }
}

/// Ends `5e-9` rad off their vertices lie `1e-8` mm from them, a tenth of
/// the linear tolerance: the solid imports, writes and moves like the exact
/// one.
#[test]
fn an_end_within_tolerance_of_its_vertex_is_a_lift_of_it() {
    for (turned, turns) in [(5e-9, 0), (-5e-9, 0), (TAU + 5e-9, 1)] {
        let (mut topo, solid) = import(&octant(turned, 1e-7));
        assert_octant(&topo, solid, turns);
        let moved = Mat4::translation(-1.0, 2.0, 0.5) * Mat4::rotation_y(1.1);
        transform_solid(&mut topo, solid, &moved).unwrap();
        assert_octant(&topo, solid, turns);
        let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
        assert_octant(&again, reread, turns);
    }
}

/// The distance decides, and a file cannot loosen it: ends `9e-8` rad off
/// lie `1.8e-7` mm from their vertices, past the linear tolerance, and are
/// refused also when the file declares a looser uncertainty. So is an end
/// on no lift at all.
#[test]
fn an_end_past_its_vertex_tolerance_is_still_refused() {
    for (turned, reason) in [
        (9e-8, "integral lift"),
        (1e-6, "misses its endpoint"),
        (1.0, "misses its endpoint"),
    ] {
        for uncertainty in [1e-7, 1.0] {
            let error = read_step_with_report(&octant(turned, uncertainty), &mut Topology::new())
                .unwrap_err();
            assert!(
                matches!(&error, IoError::ParseError { reason: got } if got.contains(reason)),
                "{turned} {uncertainty}: {error}"
            );
        }
    }
}

/// Nor can an edge the file loosens. Arcs `1e-5` mm wider than the sphere
/// import within the declared uncertainty and carry it as their tolerance,
/// which covers `1.8e-7` mm, but their pcurves' ends are still held to the
/// kernel's own.
#[test]
fn a_loose_edge_does_not_loosen_its_pcurve_ends() {
    let widened = |turned: f64| {
        let step = octant(turned, 1e-3);
        let wide = step
            .lines()
            .map(|line| {
                if line.contains("= CIRCLE(") {
                    line.replace(",2.0)", ",2.00001)")
                } else {
                    line.to_owned()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        assert_eq!(wide.matches(",2.00001)").count(), 3);
        wide
    };
    let (topo, solid) = import(&widened(0.0));
    let face = sphere_face(&topo, solid);
    let arcs = face_edges(&topo, face).unwrap();
    assert_eq!(arcs.len(), 3);
    for edge in arcs {
        let tolerance = topo.edge(edge).unwrap().tolerance().unwrap();
        assert!((9e-6..=1.1e-5).contains(&tolerance), "{tolerance:e}");
    }
    let error = read_step_with_report(&widened(9e-8), &mut Topology::new()).unwrap_err();
    assert!(
        matches!(&error, IoError::ParseError { reason } if reason.contains("integral lift")),
        "{error}"
    );
}

/// What imports can be written: an end whose longitude and latitude are each
/// within the tolerance of its vertex's, but whose point is not, is refused.
#[test]
fn an_end_off_in_both_directions_is_held_to_its_whole_distance() {
    let file = |off: f64| {
        octant_file(Octant {
            equator_off: [off, off],
            ..Octant::EXACT
        })
    };
    // 1.13e-7 mm off, 8e-8 mm along each direction.
    let error = read_step_with_report(&file(4e-8), &mut Topology::new()).unwrap_err();
    assert!(
        matches!(&error, IoError::ParseError { reason } if reason.contains("integral lift")),
        "{error}"
    );
    // 8.5e-8 mm off.
    let (topo, solid) = import(&file(3e-8));
    let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
    assert_octant(&again, reread, 0);
}

/// An edge looser than the kernel's tolerance does not change the lift count
/// its use is written with: a pcurve that stops just short of the pole takes
/// its lift from the other end, in the reader and in the writer, also after
/// a move that turns the longitude the pole itself projects to.
#[test]
fn a_loose_edge_keeps_its_lift_count_through_a_write() {
    let lifts = [(0, 0), (0, 0), (-1, 0)];
    let (mut topo, solid) = import(&octant_file(Octant {
        reference: 0.5,
        short: 4e-8,
        carrier: RADIUS + 1e-5,
        uncertainty: 1e-3,
        ..Octant::EXACT
    }));
    assert_uses_lift(&topo, solid, &lifts);
    let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
    assert_uses_lift(&again, reread, &lifts);
    for angle in [0.7, -1.9, 2.6] {
        let moved = Mat4::translation(3.0, -4.0, 5.0) * Mat4::rotation_x(angle);
        transform_solid(&mut topo, solid, &moved).unwrap();
        assert_uses_lift(&topo, solid, &lifts);
        let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
        assert_uses_lift(&again, reread, &lifts);
    }
}

/// Reopens `solid` after each of a few moves.
fn assert_reopens(topo: &mut Topology, solid: SolidId, case: &str) {
    for k in 0..=12 {
        let k = f64::from(k);
        let written = write_step(topo, &[solid]).unwrap();
        let again = read_step_with_report(&written, &mut Topology::new());
        assert!(again.is_ok(), "{case}, move {k}: {}", again.unwrap_err());
        let moved = Mat4::translation(36.0, -27.0, 45.0)
            * Mat4::rotation_x(0.7 * (k + 1.0))
            * Mat4::rotation_z(0.61 * (k + 1.0));
        transform_solid(topo, solid, &moved).unwrap();
    }
}

/// Every longitude is the pole's, so a pcurve may turn there and end at any
/// other within three quarters of a turn, whether the file declares its trim
/// or not. It keeps that trim through a write. One that turns further adds a
/// turn its edge does not make and is refused.
#[test]
fn a_longitude_turned_at_the_pole_survives_a_write_or_is_refused() {
    let own = -PI + 1e-8;
    for from_y in [false, true] {
        for declared in [false, true] {
            // 8e-8 mm from the pole.
            let file = |turn: f64| {
                octant_file(Octant {
                    reference: if from_y { FRAC_PI_2 } else { 0.0 } - own,
                    short: 4e-8,
                    detour: Some(own + turn),
                    from_y,
                    declared,
                    ..Octant::EXACT
                })
            };
            // An undeclared trim is looked for at the longitude the pole
            // projects to, half a turn from the arc's.
            let turns: &[f64] = if declared {
                &[1.0, -1.0, 3.0, PI - 1e-8, PI, PI + 1e-8, 3.3, 4.7, -4.7]
            } else {
                &[PI - 1e-8, PI, 3.3, 4.7, 7.0]
            };
            for &turn in turns {
                let (mut topo, solid) = import(&file(turn));
                assert_reopens(&mut topo, solid, &format!("{from_y} {declared} {turn}"));
            }
            if declared {
                for turn in [4.8, 5.0, -5.0, TAU, -TAU, 7.0] {
                    let error =
                        read_step_with_report(&file(turn), &mut Topology::new()).unwrap_err();
                    assert!(
                        matches!(&error, IoError::ParseError { reason } if reason.contains("not oriented endpoints")),
                        "{turn}: {error}"
                    );
                }
            }
        }
    }
}

/// The edge itself turns on its way from a pole when it is an arc of a small
/// circle. That is not counted to the pcurve's own turn there.
#[test]
fn a_small_circle_keeps_its_turn_at_the_pole() {
    for reference in [0.0, 1.3] {
        for turned in [0.0, TAU] {
            let file = |turn: f64| {
                octant_file(Octant {
                    reference,
                    turned,
                    detour: Some(0.5_f64.atan() - reference + turned + turn),
                    declared: true,
                    small_circle: true,
                    ..Octant::EXACT
                })
            };
            for turn in [0.0, 1.0, -1.0, 3.1, -3.1, PI, -PI, 4.0, -4.0] {
                let (mut topo, solid) = import(&file(turn));
                assert_reopens(&mut topo, solid, &format!("{reference} {turned} {turn}"));
            }
            for turn in [TAU, -TAU] {
                assert!(read_step_with_report(&file(turn), &mut Topology::new()).is_err());
            }
        }
    }
}

/// A solid whose pcurves meet at a pole reopens wherever it is moved: the
/// pole's projection loses no digits of its latitude, and the rounding of
/// the edge's points beside it is not read as a longitude.
#[test]
fn a_pole_reopens_after_any_move() {
    // Off the sphere's seam, where a vertex may project to either side.
    let written = octant_file(Octant {
        reference: -0.5,
        ..Octant::EXACT
    });
    for k in 1..=40 {
        let k = f64::from(k);
        let (mut topo, solid) = import(&written);
        let moved = Mat4::translation(20.0 + k, -27.0, 45.0)
            * Mat4::rotation_x(0.37 * k)
            * Mat4::rotation_z(0.61 * k);
        transform_solid(&mut topo, solid, &moved).unwrap();
        assert_uses(&topo, solid, 0);
        let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
        assert_uses(&again, reread, 0);
    }
}

/// Nor does it matter how near half a turn a pcurve turns at the pole, or
/// how far beside it within the file's tolerance: how far it turned is read
/// off the pcurve, clear of the pole, and not off points a move rounds.
#[test]
fn half_a_turn_at_the_pole_reopens_after_any_move() {
    let own = -PI + 1e-8;
    for from_y in [false, true] {
        for (short, uncertainty) in [(0.0, 1e-7), (4e-8, 1e-7), (1e-4, 1e-3)] {
            for past in [-1e-9, -1e-12, 0.0, 1e-12, 1e-9] {
                let (mut topo, solid) = import(&octant_file(Octant {
                    reference: if from_y { FRAC_PI_2 } else { 0.0 } - own,
                    short,
                    detour: Some(own + PI + past),
                    from_y,
                    uncertainty,
                    ..Octant::EXACT
                }));
                assert_reopens(&mut topo, solid, &format!("{from_y} {short} {past}"));
            }
        }
    }
}
