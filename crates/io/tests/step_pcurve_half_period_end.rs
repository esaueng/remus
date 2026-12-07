//! #2027: an untrimmed B-spline `PCURVE` on a cylinder whose edge use
//! starts exactly half a period from the curve's first pole. The use's
//! start lifts to either side of that pole, and the reader's tie-break
//! picks the side the curve does not reach. The derived trim then missed
//! its end by π and the import failed. linkrods' `PCURVE #377` is a
//! straight cubic B-spline from `u = 0` to `u = π`, used from `u = π`.
//!
//! The file is not committed. The fixture is a hand-written STEP half
//! cylinder in the same entity pattern: its two semicircle edges are
//! `SURFACE_CURVE`s whose only pcurve is such a B-spline on the cylinder,
//! with no declared trim, so the reader derives the trim from the use's
//! vertices.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use remus_io::step::read_step_with_report;
use remus_io::step::writer::write_step;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 3.0;
const VOLUME: f64 = PI * RADIUS * RADIUS * HEIGHT / 2.0;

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

    /// A placement at `origin` with axis `axis` and reference `+x`.
    fn placement(&mut self, origin: [f64; 3], axis: [f64; 3]) -> u64 {
        let origin = self.point(origin);
        let axis = self.direction(axis);
        let reference = self.direction([1.0, 0.0, 0.0]);
        self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    fn vertex(&mut self, at: [f64; 3]) -> u64 {
        let point = self.point(at);
        self.add(&format!("VERTEX_POINT('',#{point})"))
    }

    fn line(&mut self, from: (u64, [f64; 3]), to: (u64, [f64; 3])) -> u64 {
        let delta = [
            to.1[0] - from.1[0],
            to.1[1] - from.1[1],
            to.1[2] - from.1[2],
        ];
        let length = delta.iter().map(|d| d * d).sum::<f64>().sqrt();
        let origin = self.point(from.1);
        let direction = self.direction(delta.map(|d| d / length));
        let vector = self.add(&format!("VECTOR('',#{direction},{length:?})"));
        let line = self.add(&format!("LINE('',#{origin},#{vector})"));
        self.add(&format!("EDGE_CURVE('',#{},#{},#{line},.T.)", from.0, to.0))
    }

    /// The semicircle at height `z` from `+x` round through `+y` to `-x`,
    /// carried by a `SURFACE_CURVE` whose one pcurve on `cylinder` is a
    /// straight cubic B-spline in `(u, v)`: from `u = 0` to `u = π`, or
    /// from `u = π` to `u = 0` when `reversed`.
    fn semicircle(&mut self, z: f64, ends: (u64, u64), cylinder: u64, reversed: bool) -> u64 {
        let placement = self.placement([0.0, 0.0, z], [0.0, 0.0, 1.0]);
        let circle = self.add(&format!("CIRCLE('',#{placement},{RADIUS:?})"));
        let mut poles = (0..4)
            .map(|i| {
                self.add(&format!(
                    "CARTESIAN_POINT('',({:?},{z:?}))",
                    PI * f64::from(i) / 3.0
                ))
            })
            .collect::<Vec<_>>();
        if reversed {
            poles.reverse();
        }
        let poles = poles
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let spline = self.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({poles}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)"
        ));
        let context = self.add(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() \
REPRESENTATION_CONTEXT('2D SPACE','') )",
        );
        let representation = self.add(&format!(
            "DEFINITIONAL_REPRESENTATION('',(#{spline}),#{context})"
        ));
        let pcurve = self.add(&format!("PCURVE('',#{cylinder},#{representation})"));
        let curve = self.add(&format!(
            "SURFACE_CURVE('',#{circle},(#{pcurve}),.PCURVE_S1.)"
        ));
        self.add(&format!(
            "EDGE_CURVE('',#{},#{},#{curve},.T.)",
            ends.0, ends.1
        ))
    }

    /// A face bounded by one loop of `(edge, forward)` uses.
    fn face(&mut self, uses: &[(u64, bool)], surface: u64) -> u64 {
        let uses = uses
            .iter()
            .map(|&(edge, forward)| {
                let sense = if forward { ".T." } else { ".F." };
                format!(
                    "#{}",
                    self.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{sense})"))
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let edge_loop = self.add(&format!("EDGE_LOOP('',({uses}))"));
        let bound = self.add(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
        self.add(&format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"))
    }

    fn plane(&mut self, origin: [f64; 3], normal: [f64; 3]) -> u64 {
        let placement = self.placement(origin, normal);
        self.add(&format!("PLANE('',#{placement})"))
    }

    fn file(mut self, faces: &[u64]) -> String {
        let faces = faces
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let shell = self.add(&format!("CLOSED_SHELL('',({faces}))"));
        let brep = self.add(&format!("MANIFOLD_SOLID_BREP('half',#{shell})"));
        let length = self.add("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )");
        let angle = self.add("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )");
        let solid_angle = self.add("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )");
        let uncertainty = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{length},'distance_accuracy_value','')"
        ));
        let context = self.add(&format!(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) REPRESENTATION_CONTEXT('','') )"
        ));
        self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('half',(#{brep}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
FILE_NAME('half.stp','2026-12-07T00:00:00',(''),(''),'','','');\n\
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }
}

/// A half cylinder about `z` over `y ≥ 0`: the cylinder face, two
/// semicircular caps and the flat face on `y = 0`. The cylinder face runs
/// its top semicircle from `-x` (`u = π`) back to `+x`, and its bottom one
/// from `+x` (`u = 0`) to `-x`. Every pcurve's poles run from `u = 0`
/// (or from `u = π`, `reversed`), so one of the two uses starts half a
/// period from the first pole.
fn half_cylinder(reversed: bool) -> String {
    let mut step = Step::default();
    let corner = |x: f64, z: f64| [x, 0.0, z];
    let (a, b, c, d) = (
        corner(RADIUS, 0.0),
        corner(-RADIUS, 0.0),
        corner(RADIUS, HEIGHT),
        corner(-RADIUS, HEIGHT),
    );
    let (va, vb, vc, vd) = (
        step.vertex(a),
        step.vertex(b),
        step.vertex(c),
        step.vertex(d),
    );
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let cylinder = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{RADIUS:?})"));
    let bottom = step.semicircle(0.0, (va, vb), cylinder, reversed);
    let top = step.semicircle(HEIGHT, (vc, vd), cylinder, reversed);
    let right = step.line((va, a), (vc, c));
    let left = step.line((vb, b), (vd, d));
    let bottom_diameter = step.line((vb, b), (va, a));
    let top_diameter = step.line((vd, d), (vc, c));
    let wall = step.face(
        &[(bottom, true), (left, true), (top, false), (right, false)],
        cylinder,
    );
    let floor = step.plane([0.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let floor = step.face(&[(bottom, false), (bottom_diameter, false)], floor);
    let roof = step.plane([0.0, 0.0, HEIGHT], [0.0, 0.0, 1.0]);
    let roof = step.face(&[(top, true), (top_diameter, true)], roof);
    let flat = step.plane([0.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    let flat = step.face(
        &[
            (bottom_diameter, true),
            (right, true),
            (top_diameter, false),
            (left, false),
        ],
        flat,
    );
    step.file(&[wall, floor, roof, flat])
}

/// The cylinder face of `solid`, after checking the census: one cylinder
/// and three planes.
fn cylinder_face(topo: &Topology, solid: SolidId) -> remus_topology::face::FaceId {
    let mut cylinders = Vec::new();
    let mut planes = 0;
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(_) => cylinders.push(face),
            FaceSurface::Plane { .. } => planes += 1,
            other => panic!("unexpected carrier {other:?}"),
        }
    }
    assert_eq!((cylinders.len(), planes), (1, 3));
    cylinders[0]
}

/// A half cylinder whose semicircles carry untrimmed B-spline pcurves on
/// the cylinder imports whether the poles run from `u = 0` or from
/// `u = π`, either way one use starting half a period from the first pole.
/// The solid is sound, of the closed-form volume, and each stored pcurve
/// runs between its edge's two vertices on the cylinder.
#[test]
fn a_pcurve_used_from_half_a_period_off_its_first_pole_imports() {
    for reversed in [false, true] {
        let step = half_cylinder(reversed);
        let mut topo = Topology::new();
        let report = read_step_with_report(&step, &mut topo).unwrap();
        assert_eq!(report.solids().len(), 1);
        assert!(
            report.diagnostics().is_empty(),
            "{:?}",
            report.diagnostics()
        );
        let solid = report.solids()[0];
        let wall = cylinder_face(&topo, solid);

        let validation = validate_solid(&topo, solid).unwrap();
        assert!(validation.is_valid(), "{:?}", validation.issues);
        for deflection in [0.01, 0.001] {
            let volume = solid_volume(&topo, solid, deflection).unwrap();
            assert!((volume - VOLUME).abs() <= 1e-9 * VOLUME, "{volume}");
        }
        let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0);
        assert_eq!(non_manifold_edge_count(&mesh), 0);

        // Both semicircles keep their B-spline pcurve on the wall, trimmed
        // between their own vertices.
        let surface = topo.face(wall).unwrap().surface().clone();
        let mut checked = 0;
        for edge_id in face_edges(&topo, wall).unwrap() {
            let edge = topo.edge(edge_id).unwrap();
            if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_)) {
                continue;
            }
            let pcurve = topo.pcurve(edge_id, wall).unwrap().expect("stored pcurve");
            let ends = [pcurve.t_start(), pcurve.t_end()].map(|t| {
                let uv = pcurve.evaluate(t);
                surface.evaluate(uv.x(), uv.y()).unwrap()
            });
            let vertices = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
            let apart = |p: remus_math::vec::Point3, q: remus_math::vec::Point3| (p - q).length();
            let direct = apart(ends[0], vertices[0]).max(apart(ends[1], vertices[1]));
            let swapped = apart(ends[0], vertices[1]).max(apart(ends[1], vertices[0]));
            assert!(direct.min(swapped) < 1e-9, "{ends:?} {vertices:?}");
            checked += 1;
        }
        assert_eq!(checked, 2);

        let written = write_step(&topo, &[solid]).unwrap();
        let mut again = Topology::new();
        let reread = read_step_with_report(&written, &mut again).unwrap();
        assert_eq!(reread.solids().len(), 1);
        let volume = solid_volume(&again, reread.solids()[0], 0.01).unwrap();
        assert!((volume - VOLUME).abs() <= 1e-9 * VOLUME, "{volume}");
    }
}

/// The lift retry spends the same import budget as every projection, and
/// a budget it runs out of is reported as such: at every entity budget up
/// to the one the import needs, the half cylinder either imports or
/// refuses with `LimitExceeded`, never with the first lift's miss. Two
/// solid roots sharing its shell spend twice the budget.
#[test]
fn a_spent_budget_in_the_lift_retry_is_reported_as_a_limit() {
    use remus_io::step::reader::read_step_with_limits;
    use remus_io::{ImportLimits, IoError};
    for reversed in [false, true] {
        let one = half_cylinder(reversed);
        // A second `MANIFOLD_SOLID_BREP` root on the same shell.
        let shell = one
            .lines()
            .find_map(|line| {
                line.split_once(" = CLOSED_SHELL")
                    .map(|(id, _)| id.to_string())
            })
            .unwrap();
        let two = one.replacen(
            "ENDSEC;\nEND-ISO",
            &format!(
                "#99990 = MANIFOLD_SOLID_BREP('again',{shell});\n\
#99991 = SHAPE_REPRESENTATION('again',(#99990),#99992);\n\
#99992 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) REPRESENTATION_CONTEXT('','') );\n\
ENDSEC;\nEND-ISO"
            ),
            1,
        );
        for step in [one, two] {
            let mut imported = false;
            for budget in 1..=600 {
                let limits = ImportLimits {
                    max_model_entities: budget,
                    ..ImportLimits::default()
                };
                match read_step_with_limits(&step, &mut Topology::new(), limits) {
                    Ok(_) => {
                        imported = true;
                        break;
                    }
                    Err(IoError::LimitExceeded { .. }) => {}
                    Err(error) => panic!("budget {budget}: {error}"),
                }
            }
            assert!(imported, "the half cylinder imports within 600 entities");
        }
    }
}
