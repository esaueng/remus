//! #2027: an untrimmed B-spline `PCURVE` on a B-spline surface whose
//! parameter moves slowly along one axis. The reader projects each vertex
//! of the edge's use onto the surface and held the pcurve's end to that
//! projection in UV. A vertex within its tolerance of the pcurve's end in
//! model space can still project far off in UV when the surface moves
//! slowly along one axis, so the import failed. linkrods' `PCURVE #7864`
//! missed by 8.2e-7 in UV while its ends lie 3.3e-8 mm from their
//! vertices.
//!
//! The file is not committed. The fixture is a hand-written STEP box in
//! the same entity pattern: its `y = 0` side lies on a degree-one
//! B-spline surface with `x = u / 1000 − 1`, and the side's four edges
//! are `SURFACE_CURVE`s whose only pcurve is a straight B-spline on it,
//! with no declared trim. The vertices on `x = 1` lie `5e-8` mm out along
//! `x`, inside the linear tolerance, which is `5e-5` along `u`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::fmt::Write as _;

use remus_io::IoError;
use remus_io::step::read_step_with_report;
use remus_io::step::writer::write_step;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// Model millimetres per unit of the side's `u`, the slow axis.
const SLOW: f64 = 1.0e-3;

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

    fn point2(&mut self, [u, v]: [f64; 2]) -> u64 {
        self.add(&format!("CARTESIAN_POINT('',({u:?},{v:?}))"))
    }

    fn direction(&mut self, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    fn plane(&mut self, origin: [f64; 3], normal: [f64; 3]) -> u64 {
        let origin = self.point(origin);
        let axis = self.direction(normal);
        let reference = if normal[0] == 0.0 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let reference = self.direction(reference);
        let placement = self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ));
        self.add(&format!("PLANE('',#{placement})"))
    }

    /// The `y = 0` side's carrier: a degree-one B-spline surface with
    /// `x = SLOW · u − 1` over `u ∈ [0, 3 / SLOW]` and `z = v`.
    fn slow_surface(&mut self) -> u64 {
        let corners = [
            [-1.0, 0.0, 0.0],
            [-1.0, 0.0, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 1.0],
        ]
        .map(|corner| self.point(corner));
        let end = 3.0 / SLOW;
        self.add(&format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,\
(2,2),(2,2),(0.,{end:?}),(0.,1.),.UNSPECIFIED.)",
            corners[0], corners[1], corners[2], corners[3]
        ))
    }

    fn vertex(&mut self, at: [f64; 3]) -> u64 {
        let point = self.point(at);
        self.add(&format!("VERTEX_POINT('',#{point})"))
    }

    fn line(&mut self, from: [f64; 3], to: [f64; 3]) -> u64 {
        let delta = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
        let length = delta.iter().map(|d| d * d).sum::<f64>().sqrt();
        let origin = self.point(from);
        let direction = self.direction(delta.map(|d| d / length));
        let vector = self.add(&format!("VECTOR('',#{direction},{length:?})"));
        self.add(&format!("LINE('',#{origin},#{vector})"))
    }

    /// The `SURFACE_CURVE` of `line` whose one pcurve on `surface` is the
    /// straight degree-one B-spline from `from` to `to` in `(u, v)`.
    fn surface_curve(&mut self, line: u64, surface: u64, from: [f64; 2], to: [f64; 2]) -> u64 {
        let poles = [self.point2(from), self.point2(to)];
        let spline = self.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,(#{},#{}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)",
            poles[0], poles[1]
        ));
        let context = self.add(
            "( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() \
REPRESENTATION_CONTEXT('2D SPACE','') )",
        );
        let representation = self.add(&format!(
            "DEFINITIONAL_REPRESENTATION('',(#{spline}),#{context})"
        ));
        let pcurve = self.add(&format!("PCURVE('',#{surface},#{representation})"));
        self.add(&format!(
            "SURFACE_CURVE('',#{line},(#{pcurve}),.PCURVE_S1.)"
        ))
    }

    fn file(mut self, faces: &[u64]) -> String {
        let faces = faces
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let shell = self.add(&format!("CLOSED_SHELL('',({faces}))"));
        let brep = self.add(&format!("MANIFOLD_SOLID_BREP('box',#{shell})"));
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
            "ADVANCED_BREP_SHAPE_REPRESENTATION('box',(#{brep}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
FILE_NAME('box.stp','2026-12-07T00:00:00',(''),(''),'','','');\n\
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }
}

/// A plane's origin and outward normal.
type Placement = ([f64; 3], [f64; 3]);

/// The unit box `[0, 1]³` with its vertices on `x = 1` moved `drift` mm
/// out along `x`, and the `x = 1` side moved with them. The `y = 0` side
/// lies on the slow B-spline surface, and its four edges carry pcurves on
/// it that end where the box's unmoved corners lie: on `x = 1`, at
/// `u = 2 / SLOW`.
fn slow_side_box(drift: f64) -> String {
    let mut step = Step::default();
    let corner = |i: usize| {
        let bit = |b: usize| if i >> b & 1 == 1 { 1.0 } else { 0.0 };
        [bit(2) + bit(2) * drift, bit(1), bit(0)]
    };
    let vertices: Vec<u64> = (0..8).map(|i| step.vertex(corner(i))).collect();
    let slow = step.slow_surface();
    // The pcurve point of an unmoved corner on the `y = 0` side.
    let uv = |i: usize| {
        let bit = |b: usize| if i >> b & 1 == 1 { 1.0 } else { 0.0 };
        [(bit(2) + 1.0) / SLOW, bit(0)]
    };
    // Corners are numbered `4x + 2y + z`; each face lists its corners
    // anticlockwise seen from outside.
    let faces_corners: [([usize; 4], Option<Placement>); 6] = [
        ([0, 4, 5, 1], None),
        ([2, 3, 7, 6], Some(([0.0, 1.0, 0.0], [0.0, 1.0, 0.0]))),
        ([0, 1, 3, 2], Some(([0.0, 0.0, 0.0], [-1.0, 0.0, 0.0]))),
        (
            [4, 6, 7, 5],
            Some(([1.0 + drift, 0.0, 0.0], [1.0, 0.0, 0.0])),
        ),
        ([0, 2, 6, 4], Some(([0.0, 0.0, 0.0], [0.0, 0.0, -1.0]))),
        ([1, 5, 7, 3], Some(([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]))),
    ];
    let mut edges = std::collections::BTreeMap::<(usize, usize), u64>::new();
    let mut faces = Vec::new();
    for (corners, plane) in faces_corners {
        let surface = match plane {
            Some((origin, normal)) => step.plane(origin, normal),
            None => slow,
        };
        let mut uses = Vec::new();
        for k in 0..4 {
            let (a, b) = (corners[k], corners[(k + 1) % 4]);
            let key = (a.min(b), a.max(b));
            let edge = if let Some(&edge) = edges.get(&key) {
                edge
            } else {
                let line = step.line(corner(key.0), corner(key.1));
                // Edges of the `y = 0` side carry their pcurve on it.
                let curve = if key.0 & 2 == 0 && key.1 & 2 == 0 {
                    step.surface_curve(line, slow, uv(key.0), uv(key.1))
                } else {
                    line
                };
                let edge = step.add(&format!(
                    "EDGE_CURVE('',#{},#{},#{curve},.T.)",
                    vertices[key.0], vertices[key.1]
                ));
                edges.insert(key, edge);
                edge
            };
            let sense = if a < b { ".T." } else { ".F." };
            uses.push(format!(
                "#{}",
                step.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{sense})"))
            ));
        }
        let edge_loop = step.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        let bound = step.add(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));
        faces.push(step.add(&format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)")));
    }
    step.file(&faces)
}

/// The B-spline side of `solid`, after checking the census: one B-spline
/// face and five planes.
fn slow_face(topo: &Topology, solid: SolidId) -> FaceId {
    let mut splines = Vec::new();
    let mut planes = 0;
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Nurbs(_) => splines.push(face),
            FaceSurface::Plane { .. } => planes += 1,
            other => panic!("unexpected carrier {other:?}"),
        }
    }
    assert_eq!((splines.len(), planes), (1, 5));
    splines[0]
}

/// A box whose B-spline side's pcurves end `5e-8` mm from their vertices,
/// `5e-5` off along the slow `u`, imports: the census keeps the B-spline
/// side, the solid is sound, its volume is the box's, and each stored
/// pcurve ends within its vertex's tolerance in model space.
#[test]
fn a_pcurve_end_within_its_vertex_on_a_slow_surface_imports() {
    let drift = 5.0e-8;
    let step = slow_side_box(drift);
    let mut topo = Topology::new();
    let report = read_step_with_report(&step, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 1);
    assert!(
        report.diagnostics().is_empty(),
        "{:?}",
        report.diagnostics()
    );
    let solid = report.solids()[0];
    let side = slow_face(&topo, solid);

    let validation = validate_solid(&topo, solid).unwrap();
    assert!(validation.is_valid(), "{:?}", validation.issues);
    let volume_expected = 1.0 + drift;
    for deflection in [0.01, 0.001] {
        let volume = solid_volume(&topo, solid, deflection).unwrap();
        assert!((volume - volume_expected).abs() <= 1e-9, "{volume}");
    }
    let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);

    // Every edge of the side keeps its B-spline pcurve, and each end of it
    // lies on its own vertex within the vertex's tolerance.
    let surface = topo.face(side).unwrap().surface().clone();
    let mut checked = 0;
    for edge_id in face_edges(&topo, side).unwrap() {
        let edge = topo.edge(edge_id).unwrap();
        let pcurve = topo.pcurve(edge_id, side).unwrap().expect("stored pcurve");
        let ends = [pcurve.t_start(), pcurve.t_end()].map(|t| {
            let uv = pcurve.evaluate(t);
            surface.evaluate(uv.x(), uv.y()).unwrap()
        });
        let vertices = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap());
        let apart = |p: remus_math::vec::Point3, q: remus_math::vec::Point3| (p - q).length();
        let direct = apart(ends[0], vertices[0].point()).max(apart(ends[1], vertices[1].point()));
        let swapped = apart(ends[0], vertices[1].point()).max(apart(ends[1], vertices[0].point()));
        let ball = vertices[0].tolerance().max(vertices[1].tolerance());
        assert!(direct.min(swapped) <= ball, "{ends:?} {ball}");
        checked += 1;
    }
    assert_eq!(checked, 4);

    let written = write_step(&topo, &[solid]).unwrap();
    let mut again = Topology::new();
    let reread = read_step_with_report(&written, &mut again).unwrap();
    assert_eq!(reread.solids().len(), 1);
    let volume = solid_volume(&again, reread.solids()[0], 0.01).unwrap();
    assert!((volume - volume_expected).abs() <= 1e-9, "{volume}");
}

/// The end is held to its vertex in model space, not loosened: a vertex
/// `5e-7` mm from its pcurve's end, past its `1e-7` tolerance, is still
/// refused as a miss, also when the file declares a looser uncertainty.
#[test]
fn a_pcurve_end_past_its_vertex_tolerance_is_still_refused() {
    let step = slow_side_box(5.0e-7);
    // A looser declared uncertainty does not widen the ball either.
    let loose = step.replace("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(1.)");
    assert_ne!(loose, step);
    for step in [step, loose] {
        let error = read_step_with_report(&step, &mut Topology::new()).unwrap_err();
        assert!(
            matches!(&error, IoError::ParseError { reason } if reason.contains("misses its endpoint")),
            "{error}"
        );
    }
}
