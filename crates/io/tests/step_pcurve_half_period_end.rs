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
use remus_io::step::reader::read_step_with_limits;
use remus_io::step::writer::write_step;
use remus_io::{ImportLimits, IoError};
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::attributes::EntityAttributes;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::image::{ArenaImage, TopologyImage};
use remus_topology::solid::SolidId;

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 3.0;
const VOLUME: f64 = PI * RADIUS * RADIUS * HEIGHT / 2.0;

struct Spline<'a> {
    poles: &'a [[f64; 2]],
    degree: usize,
    multiplicities: &'a str,
    knots: &'a str,
}

struct RingFixture {
    translation: [f64; 3],
    rotation: f64,
    edge_radius: f64,
    uncertainty: f64,
    circle_offset_y: f64,
    circle_tilt: f64,
}

impl Default for RingFixture {
    fn default() -> Self {
        Self {
            translation: [0.0; 3],
            rotation: 0.0,
            edge_radius: RADIUS,
            uncertainty: 1e-7,
            circle_offset_y: 0.0,
            circle_tilt: 0.0,
        }
    }
}

/// A STEP data section under construction: entities numbered from `#1`.
#[derive(Default)]
struct Step {
    data: String,
    next: u64,
    fixture: RingFixture,
}

impl Step {
    fn add(&mut self, body: &str) -> u64 {
        self.next += 1;
        writeln!(self.data, "#{} = {body};", self.next).unwrap();
        self.next
    }

    fn point(&mut self, point: [f64; 3]) -> u64 {
        let rotated = self.rotate(point);
        let [x, y, z] = std::array::from_fn(|i| rotated[i] + self.fixture.translation[i]);
        self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}))"))
    }

    fn direction(&mut self, vector: [f64; 3]) -> u64 {
        let [x, y, z] = self.rotate(vector);
        self.add(&format!("DIRECTION('',({x:?},{y:?},{z:?}))"))
    }

    fn rotate(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let (sin, cos) = self.fixture.rotation.sin_cos();
        [x, y * cos - z * sin, y * sin + z * cos]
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
    fn semicircle(
        &mut self,
        z: f64,
        ends: (u64, u64),
        cylinder: u64,
        reversed: bool,
        spline: Option<Spline<'_>>,
    ) -> u64 {
        let (sin, cos) = self.fixture.circle_tilt.sin_cos();
        let placement = self.placement([0.0, self.fixture.circle_offset_y, z], [0.0, -sin, cos]);
        let radius = self.fixture.edge_radius;
        let circle = self.add(&format!("CIRCLE('',#{placement},{radius:?})"));
        let mut standard = [0.0, PI / 3.0, 2.0 * PI / 3.0, PI].map(|u| [u, z]);
        if reversed {
            standard.reverse();
        }
        let Spline {
            poles,
            degree,
            multiplicities,
            knots,
        } = spline.unwrap_or(Spline {
            poles: &standard,
            degree: 3,
            multiplicities: "4,4",
            knots: "0.,1.",
        });
        let poles = poles
            .iter()
            .map(|[u, v]| {
                format!(
                    "#{}",
                    self.add(&format!("CARTESIAN_POINT('',({u:?},{v:?}))"))
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let spline = self.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({poles}),.UNSPECIFIED.,.F.,.F.,({multiplicities}),({knots}),.UNSPECIFIED.)"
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
        let uncertainty_mm = self.fixture.uncertainty;
        let uncertainty = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({uncertainty_mm:?}),#{length},'distance_accuracy_value','')"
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
    half_cylinder_with_bottom(reversed, None)
}

fn half_cylinder_with_bottom(reversed: bool, spline: Option<Spline<'_>>) -> String {
    half_cylinder_fixture(reversed, spline, RingFixture::default())
}

fn half_cylinder_fixture(
    reversed: bool,
    spline: Option<Spline<'_>>,
    fixture: RingFixture,
) -> String {
    let mut step = Step {
        fixture,
        ..Default::default()
    };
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
    let bottom = step.semicircle(0.0, (va, vb), cylinder, reversed, spline);
    let top = step.semicircle(HEIGHT, (vc, vd), cylinder, reversed, None);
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

#[test]
fn derived_trim_follows_the_bottom_semicircle() {
    let detour_first = [[0.0, 0.0], [PI / 2.0, 1.0], [PI, 0.0], [0.0, 0.0]];
    let straight_first = [[0.0, 0.0], [PI, 0.0], [PI / 2.0, 1.0], [0.0, 0.0]];
    for (poles, wanted) in [(detour_first, (3.0, 2.0)), (straight_first, (0.0, 1.0))] {
        let step = half_cylinder_with_bottom(
            false,
            Some(Spline {
                poles: &poles,
                degree: 1,
                multiplicities: "2,1,1,2",
                knots: "0.,1.,2.,3.",
            }),
        );
        let range = assert_bottom_ring(&step);
        assert!((range.0 - wanted.0).abs() < 1e-9 && (range.1 - wanted.1).abs() < 1e-9);
    }
}

#[test]
fn shifted_nonuniform_ring_preserves_its_native_trim() {
    let shift = 2.0 * std::f64::consts::TAU;
    let mut poles =
        [[-0.2, 0.0], [0.2, 0.0], [1.0, 0.0], [PI + 0.3, 0.0]].map(|[u, v]| [u + shift, v]);
    for reversed in [false, true] {
        if reversed {
            poles.reverse();
        }
        let step = half_cylinder_with_bottom(
            reversed,
            Some(Spline {
                poles: &poles,
                degree: 1,
                multiplicities: "2,1,1,2",
                knots: "2.,2.01,4.,9.",
            }),
        );
        let (from, to) = assert_bottom_ring(&step);
        assert_eq!(from > to, reversed);
        assert!(from > 2.0 && from < 9.0 && to > 2.0 && to < 9.0);
    }
}

#[test]
fn cubic_ring_can_be_monotone_with_unordered_poles() {
    // The derivative's Bernstein coefficients are proportional to
    // (3, -2, 3). The quadratic they describe is strictly positive.
    let poles = [
        [0.0, 0.0],
        [3.0 * PI / 4.0, 0.0],
        [PI / 4.0, 0.0],
        [PI, 0.0],
    ];
    let step = half_cylinder_with_bottom(
        false,
        Some(Spline {
            poles: &poles,
            degree: 3,
            multiplicities: "4,4",
            knots: "0.,1.",
        }),
    );
    assert_bottom_ring(&step);
}

#[test]
fn translated_cubic_rings_import_at_the_default_uncertainty() {
    for rotation in [0.0, 0.37] {
        for reversed in [false, true] {
            assert_ring_fixture(
                reversed,
                RingFixture {
                    translation: [1e6, -1e6, 1e6],
                    rotation,
                    ..RingFixture::default()
                },
            );
        }
    }
}

#[test]
fn far_cubic_rings_import_at_the_declared_uncertainty() {
    assert_ring_fixture(
        true,
        RingFixture {
            translation: [1e7, -1e7, 1e7],
            uncertainty: 1e-3,
            ..RingFixture::default()
        },
    );
}

#[test]
fn distant_cubic_rings_import_at_the_default_uncertainty() {
    for rotation in [0.0, 0.37, 1.3] {
        for reversed in [false, true] {
            assert_ring_fixture(
                reversed,
                RingFixture {
                    translation: [5e7, -5e7, 5e7],
                    rotation,
                    ..RingFixture::default()
                },
            );
        }
    }
}

#[test]
fn distant_ring_refuses_when_placement_rounding_spends_the_uncertainty() {
    let step = half_cylinder_fixture(
        false,
        None,
        RingFixture {
            translation: [2e8, -2e8, 2e8],
            ..RingFixture::default()
        },
    );
    assert_uncertified_bottom_ring(&step, &mut Topology::new());
}

#[test]
fn sideways_circle_offset_within_default_uncertainty_imports() {
    assert_ring_fixture(
        false,
        RingFixture {
            circle_offset_y: 9e-8,
            ..RingFixture::default()
        },
    );
}

#[test]
fn sideways_circle_offsets_within_declared_uncertainty_import() {
    for circle_offset_y in [2e-6, 1e-4] {
        assert_ring_fixture(
            false,
            RingFixture {
                circle_offset_y,
                uncertainty: 1e-3,
                ..RingFixture::default()
            },
        );
    }
}

#[test]
fn sideways_ring_can_recover_the_straight_pcurve_branch() {
    let poles = [[0.0, 0.0], [PI / 2.0, 1.0], [PI, 0.0], [0.0, 0.0]];
    let step = half_cylinder_fixture(
        false,
        Some(Spline {
            poles: &poles,
            degree: 1,
            multiplicities: "2,1,1,2",
            knots: "0.,1.,2.,3.",
        }),
        RingFixture {
            circle_offset_y: 1e-4,
            uncertainty: 1e-3,
            ..RingFixture::default()
        },
    );
    let (from, to) = assert_bottom_ring(&step);
    assert!((from - 3.0).abs() < 1e-9 && (to - 2.0).abs() < 1e-9);
}

#[test]
fn tilted_offset_rings_within_default_uncertainty_import() {
    for (translation, rotation) in [([0.0; 3], 0.0), ([1e6, -1e6, 1e6], 0.37)] {
        for reversed in [false, true] {
            assert_ring_fixture(
                reversed,
                RingFixture {
                    edge_radius: 2.000_000_05,
                    circle_offset_y: 3e-8,
                    circle_tilt: 1.5e-8,
                    translation,
                    rotation,
                    ..RingFixture::default()
                },
            );
        }
    }
}

#[test]
fn tilted_offset_ring_within_declared_uncertainty_imports() {
    assert_ring_fixture(
        false,
        RingFixture {
            edge_radius: 2.0004,
            circle_offset_y: 3e-4,
            circle_tilt: 1e-4,
            uncertainty: 1e-3,
            ..RingFixture::default()
        },
    );
}

/// A STEP file can permit more deviation than a portable arena document.
/// The native reader may keep that geometry, but the bridge must not
/// return bytes that its own decoder will refuse (#2025).
#[test]
fn step_ring_over_arena_budget_is_refused_before_handoff() {
    use remus_io::arena_io::{deserialize_solids, serialize_solids};

    let step = half_cylinder_fixture(
        false,
        None,
        RingFixture {
            edge_radius: 2.0004,
            circle_offset_y: 3e-4,
            circle_tilt: 1e-4,
            uncertainty: 1e-3,
            ..RingFixture::default()
        },
    );
    let mut topo = Topology::new();
    let report = read_step_with_report(&step, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 1);
    let error = serialize_solids(&topo, report.solids()).unwrap_err();
    assert!(error.to_string().contains("arena edge"));
    assert!(error.to_string().contains("maximum is"));

    let control = read_step_with_report(&half_cylinder(false), &mut topo).unwrap();
    let bytes = serialize_solids(&topo, control.solids()).unwrap();
    assert_eq!(
        deserialize_solids(&bytes, &mut Topology::new())
            .unwrap()
            .len(),
        1
    );
}

#[test]
fn displaced_rings_past_uncertainty_are_refused() {
    for fixture in [
        RingFixture {
            circle_offset_y: 1.1e-7,
            ..RingFixture::default()
        },
        RingFixture {
            edge_radius: 2.000_000_07,
            circle_offset_y: 3e-8,
            circle_tilt: 1.5e-8,
            ..RingFixture::default()
        },
        RingFixture {
            edge_radius: 2.0004,
            circle_offset_y: 8e-4,
            circle_tilt: 1e-4,
            uncertainty: 1e-3,
            ..RingFixture::default()
        },
    ] {
        let step = half_cylinder_fixture(false, None, fixture);
        assert_uncertified_bottom_ring(&step, &mut Topology::new());
    }
}

#[test]
fn radius_offset_fits_within_the_default_uncertainty() {
    assert_ring_fixture(
        false,
        RingFixture {
            edge_radius: 2.000_000_05,
            ..RingFixture::default()
        },
    );
}

#[test]
fn radius_offset_fits_within_the_declared_uncertainty() {
    assert_ring_fixture(
        true,
        RingFixture {
            edge_radius: 2.000_002,
            uncertainty: 1e-3,
            ..RingFixture::default()
        },
    );
}

#[test]
fn translated_ring_still_refuses_an_excursion_just_past_uncertainty() {
    let poles = [[0.0, 0.0], [PI / 2.0, 1.1e-7], [PI, 0.0]];
    let step = half_cylinder_fixture(
        false,
        Some(Spline {
            poles: &poles,
            degree: 1,
            multiplicities: "2,1,2",
            knots: "0.,1.,2.",
        }),
        RingFixture {
            translation: [1e6, -1e6, 1e6],
            rotation: 0.37,
            ..RingFixture::default()
        },
    );
    assert_uncertified_bottom_ring(&step, &mut Topology::new());
}

#[test]
fn loose_carrier_uncertainty_does_not_admit_a_bad_trace() {
    let axial = [[0.0, 0.0], [PI / 2.0, 1.05e-6], [PI, 0.0]];
    // The detour returns through u = 0, but the remaining trace still
    // reverses before reaching u = pi. Neither start gives a valid branch.
    let wrong_branch = [
        [0.0, 0.0],
        [-PI / 2.0, 0.0],
        [1.7, 0.0],
        [0.9, 0.0],
        [PI, 0.0],
    ];
    let backtrack = [[0.0, 0.0], [1.0, 0.0], [1.0 - 1e-8, 0.0], [PI, 0.0]];
    for (poles, multiplicities, knots) in [
        (axial.as_slice(), "2,1,2", "0.,1.,2."),
        (wrong_branch.as_slice(), "2,1,1,1,2", "0.,1.,2.,3.,4."),
        (backtrack.as_slice(), "2,1,1,2", "0.,1.,2.,3."),
    ] {
        let step = half_cylinder_fixture(
            false,
            Some(Spline {
                poles,
                degree: 1,
                multiplicities,
                knots,
            }),
            RingFixture {
                edge_radius: 2.000_002,
                uncertainty: 1e-3,
                ..RingFixture::default()
            },
        );
        assert_uncertified_bottom_ring(&step, &mut Topology::new());
    }
}

fn assert_ring_fixture(reversed: bool, fixture: RingFixture) {
    let tolerance = fixture.uncertainty;
    let step = half_cylinder_fixture(reversed, None, fixture);
    let mut topo = Topology::new();
    let report = read_step_with_report(&step, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 1);
    assert!(
        report.diagnostics().is_empty(),
        "{:?}",
        report.diagnostics()
    );
    let solid = report.solids()[0];
    let validation = validate_solid(&topo, solid).unwrap();
    assert!(validation.is_valid(), "{:?}", validation.issues);
    let wall = cylinder_face(&topo, solid);
    let surface = topo.face(wall).unwrap().surface();
    let mut rings = 0;
    let mut max_gap = 0.0_f64;
    for (id, forward, pcurve) in topo.pcurves_for_face(wall) {
        let edge = topo.edge(id).unwrap();
        let remus_topology::edge::EdgeCurve::Circle(circle) = edge.curve() else {
            continue;
        };
        let (a, b) = edge.strict_domain().unwrap();
        let (a, b) = if forward { (a, b) } else { (b, a) };
        let (p, q) = (pcurve.t_start(), pcurve.t_end());
        for i in 0..=256 {
            let fraction = f64::from(i) / 256.0;
            let uv = pcurve.evaluate((q - p).mul_add(fraction, p));
            let point = surface.evaluate(uv.x(), uv.y()).unwrap();
            let expected = circle.evaluate((b - a).mul_add(fraction, a));
            max_gap = max_gap.max((point - expected).length());
        }
        rings += 1;
    }
    assert_eq!(rings, 2);
    assert!(max_gap <= tolerance, "max pcurve residual {max_gap:.3e} mm");
}

fn assert_bottom_ring(step: &str) -> (f64, f64) {
    let mut topo = Topology::new();
    let report = read_step_with_report(step, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 1);
    assert!(
        report.diagnostics().is_empty(),
        "{:?}",
        report.diagnostics()
    );
    let solid = report.solids()[0];
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let wall = cylinder_face(&topo, solid);
    let surface = topo.face(wall).unwrap().surface();
    let edge_id = face_edges(&topo, wall)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let edge = topo.edge(id).unwrap();
            matches!(edge.curve(), remus_topology::edge::EdgeCurve::Circle(_))
                && topo.vertex(edge.start()).unwrap().point().z().abs() < 1e-12
        })
        .unwrap();
    let pcurve = topo.pcurve(edge_id, wall).unwrap().unwrap();
    let range = (pcurve.t_start(), pcurve.t_end());
    let middle = pcurve.evaluate(f64::midpoint(range.0, range.1));
    let z = surface.evaluate(middle.x(), middle.y()).unwrap().z();
    assert!(
        z.abs() < 1e-7,
        "valid solid with zero diagnostics, pcurve trim {range:?} maps to z={z} mm at its midpoint"
    );
    let start = pcurve.evaluate(range.0);
    for i in 0..=32 {
        let t = (range.1 - range.0).mul_add(f64::from(i) / 32.0, range.0);
        let uv = pcurve.evaluate(t);
        let travel = uv.x() - start.x();
        assert!((-1e-9..=PI + 1e-9).contains(&travel), "u={travel}");
        assert!(uv.y().abs() < 1e-7, "v={}", uv.y());
    }
    assert!((pcurve.evaluate(range.1).x() - start.x() - PI).abs() < 1e-9);
    range
}

#[test]
fn narrow_detours_and_backtracking_are_refused_atomically() {
    let spike = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0 + 1e-9, 1e-3],
        [1.0 + 2e-9, 0.0],
        [PI, 0.0],
    ];
    let backtrack = [[0.0, 0.0], [2.0, 0.0], [1.0, 0.0], [PI, 0.0]];
    // The middle quadratic span departs from the ring while both of its
    // knots lie on it. The span is too narrow for a uniform probe grid.
    let quadratic = [
        [0.0, 0.0],
        [0.7, 0.0],
        [1.0, 0.0],
        [1.1, 1e-3],
        [1.2, 0.0],
        [2.0, 0.0],
        [PI, 0.0],
    ];
    let mut topo = Topology::new();
    let solid = read_step_with_report(&half_cylinder(false), &mut topo)
        .unwrap()
        .solids()[0];
    topo.set_solid_attributes(
        solid,
        EntityAttributes {
            name: Some("pre-existing half cylinder".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let wall = cylinder_face(&topo, solid);
    topo.set_face_attributes(
        wall,
        EntityAttributes {
            name: Some("pre-existing curved wall".into()),
            ..Default::default()
        },
    )
    .unwrap();
    let pending = topo.journal_begin("seed");
    topo.journal_record_barrier(pending, vec![]);
    let image = topo.to_image();
    let before = write_step(&topo, &[solid]).unwrap();
    for (poles, degree, mult, knots) in [
        (
            spike.as_slice(),
            1,
            "2,1,1,1,2",
            "0.,0.341,0.3410000001,0.3410000002,1.",
        ),
        (backtrack.as_slice(), 1, "2,1,1,2", "0.,1.,2.,3."),
        (
            quadratic.as_slice(),
            2,
            "3,2,2,3",
            "0.,0.341,0.3410000001,1.",
        ),
    ] {
        let step = half_cylinder_with_bottom(
            false,
            Some(Spline {
                poles,
                degree,
                multiplicities: mult,
                knots,
            }),
        );
        let slots_before = topo.allocated_slot_count();
        assert_uncertified_bottom_ring(&step, &mut topo);
        assert!(topo.allocated_slot_count() > slots_before);
        assert_rolled_back(&image, &topo.to_image());
        assert_eq!(write_step(&topo, &[solid]).unwrap(), before);
    }
}

fn assert_uncertified_bottom_ring(step: &str, topo: &mut Topology) {
    // The fixture emits the bottom ring's pcurve before the top one's.
    let (entity, _) = step
        .lines()
        .find_map(|line| line.split_once(" = PCURVE("))
        .expect("bottom ring pcurve entity");
    let error = read_step_with_report(step, topo).unwrap_err();
    let IoError::ParseError { reason } = error else {
        panic!("expected a derived trim parse error for {entity}, got {error}");
    };
    assert_eq!(
        reason,
        format!("PCURVE {entity} has no derived trim certified on its 3D edge")
    );
}

fn assert_rolled_back(before: &TopologyImage, after: &TopologyImage) {
    fn assert_arena_restored<T: std::fmt::Debug>(before: &ArenaImage<T>, after: &ArenaImage<T>) {
        // Failed allocations retain their slot numbers as tombstones.
        let count = before.items.len();
        assert_eq!(&after.live[..count], before.live);
        assert!(after.live[count..].iter().all(|&live| !live));
        assert_eq!(
            format!("{:?}", &after.items[..count]),
            format!("{:?}", before.items)
        );
    }

    assert_arena_restored(&before.vertices, &after.vertices);
    assert_arena_restored(&before.edges, &after.edges);
    assert_arena_restored(&before.wires, &after.wires);
    assert_arena_restored(&before.faces, &after.faces);
    assert_arena_restored(&before.shells, &after.shells);
    assert_arena_restored(&before.solids, &after.solids);
    assert_arena_restored(&before.compounds, &after.compounds);
    assert_arena_restored(&before.compsolids, &after.compsolids);
    assert_arena_restored(&before.loops, &after.loops);
    assert_arena_restored(&before.coedges, &after.coedges);
    assert_eq!(after.pcurve_uses, before.pcurve_uses);
    assert_eq!(after.solid_attributes, before.solid_attributes);
    assert_eq!(after.face_attributes, before.face_attributes);
    assert_eq!(
        format!("{:?}", after.journal),
        format!("{:?}", before.journal)
    );
    assert_eq!(after.journal_ticks, before.journal_ticks);
    assert_eq!(after.mutation_ticks, before.mutation_ticks);
}

#[test]
fn alternate_trim_search_spends_the_import_budget() {
    let poles = [[0.0, 0.0], [PI / 2.0, 1.0], [PI, 0.0], [0.0, 0.0]];
    let step = half_cylinder_with_bottom(
        false,
        Some(Spline {
            poles: &poles,
            degree: 1,
            multiplicities: "2,1,1,2",
            knots: "0.,1.,2.,3.",
        }),
    );
    for budget in 1..=600 {
        let limits = ImportLimits {
            max_model_entities: budget,
            ..ImportLimits::default()
        };
        match read_step_with_limits(&step, &mut Topology::new(), limits) {
            Ok(_) => return,
            Err(IoError::LimitExceeded { .. }) => {}
            Err(error) => panic!("budget {budget}: {error}"),
        }
    }
    panic!("the alternate trim imports within 600 entities");
}
