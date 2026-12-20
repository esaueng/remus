//! #2027: a cylinder or torus face bounded by two whole circles that wind
//! its period, with no seam edge and no pcurves (NIST STC 10 face `#7009`,
//! FTC 11 faces `#1195` and `#1198`), imports as the kernel's own band: the
//! two circles and one exact seam between their vertices.
//!
//! STC 10 starts its two circles at vertices on different generators of
//! the cylinder; the reader moves one circle's vertex along its circle onto
//! the other's generator, where nothing else holds it, and discloses the
//! move (`ClosedCircleVertexReseated`). FTC 11 bounds a torus fillet by two
//! parallels, whose seam is a meridian arc of the tube. The FTC 11 AP203
//! export (#2251) tags one parallel of each bead `FACE_OUTER_BOUND`; the tag
//! cannot pick a torus band, so the circles' senses do there too.
//!
//! The NIST files are not committed. The fixtures are hand-written STEP
//! solids in the same entity pattern: a tube whose two walls are cylinder
//! bands, and rings whose outer or inner wall is a torus band between two
//! parallels, each with closed-form volumes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use remus_io::IoError;
use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_io::step::{StepImportDiagnostic, read_step_with_report};
use remus_math::diagnostic::{FailureCategory, ToDiagnostic};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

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

    /// A placement at `origin` with axis `axis` and reference `+x` (or `+z`
    /// for an axis along `x`).
    fn placement(&mut self, origin: [f64; 3], axis: [f64; 3]) -> u64 {
        let reference = if axis[0].abs() > 0.5 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let origin = self.point(origin);
        let axis = self.direction(axis);
        let reference = self.direction(reference);
        self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
        ))
    }

    /// A whole circle about the `z` axis at height `z`, as one closed
    /// `EDGE_CURVE` starting at the angle `start` (radians from `+x`).
    fn circle(&mut self, radius: f64, z: f64, start: f64) -> Circle {
        let at = [radius * start.cos(), radius * start.sin(), z];
        let point = self.point(at);
        let vertex = self.add(&format!("VERTEX_POINT('',#{point})"));
        let placement = self.placement([0.0, 0.0, z], [0.0, 0.0, 1.0]);
        let curve = self.add(&format!("CIRCLE('',#{placement},{radius:?})"));
        let edge = self.add(&format!("EDGE_CURVE('',#{vertex},#{vertex},#{curve},.T.)"));
        Circle { edge, vertex }
    }

    /// A whole circle of `radius` about `center` in the plane normal to
    /// `normal`, its parameter measured from `reference`, as one closed
    /// `EDGE_CURVE` starting at `start`.
    fn framed_circle(
        &mut self,
        center: [f64; 3],
        normal: [f64; 3],
        reference: [f64; 3],
        radius: f64,
        start: [f64; 3],
    ) -> Circle {
        let point = self.point(start);
        let vertex = self.add(&format!("VERTEX_POINT('',#{point})"));
        let center = self.point(center);
        let normal = self.direction(normal);
        let reference = self.direction(reference);
        let placement = self.add(&format!(
            "AXIS2_PLACEMENT_3D('',#{center},#{normal},#{reference})"
        ));
        let curve = self.add(&format!("CIRCLE('',#{placement},{radius:?})"));
        let edge = self.add(&format!("EDGE_CURVE('',#{vertex},#{vertex},#{curve},.T.)"));
        Circle { edge, vertex }
    }

    /// A bound holding one use of `circle`.
    fn bound(&mut self, kind: &str, circle: Circle, forward: bool) -> u64 {
        let sense = if forward { ".T." } else { ".F." };
        let oriented = self.add(&format!("ORIENTED_EDGE('',*,*,#{},{sense})", circle.edge));
        let edge_loop = self.add(&format!("EDGE_LOOP('',(#{oriented}))"));
        self.add(&format!("{kind}('',#{edge_loop},.T.)"))
    }

    fn face(&mut self, bounds: &[u64], surface: u64, same_sense: bool) -> u64 {
        let bounds = bounds
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let sense = if same_sense { ".T." } else { ".F." };
        self.add(&format!("ADVANCED_FACE('',({bounds}),#{surface},{sense})"))
    }

    /// A planar annulus at height `z` between `outer` and `inner`, facing
    /// `+z` (`up`) or `-z`.
    fn cap(&mut self, z: f64, up: bool, outer: Circle, inner: Circle) -> u64 {
        let normal = if up { 1.0 } else { -1.0 };
        let placement = self.placement([0.0, 0.0, z], [0.0, 0.0, normal]);
        let plane = self.add(&format!("PLANE('',#{placement})"));
        let outer = self.bound("FACE_OUTER_BOUND", outer, up);
        let inner = self.bound("FACE_BOUND", inner, !up);
        self.face(&[outer, inner], plane, true)
    }

    /// A wall between a `lower` and an `upper` circle on `surface`: an outer
    /// wall (`outward`, material towards the axis) or a bore. Its bounds are
    /// two plain `FACE_BOUND`s, in the order given.
    fn wall(
        &mut self,
        surface: u64,
        same_sense: bool,
        lower: Circle,
        upper: Circle,
        outward: bool,
        upper_first: bool,
    ) -> u64 {
        self.tagged_wall(
            surface,
            same_sense,
            lower,
            upper,
            outward,
            upper_first,
            None,
        )
    }

    /// [`Self::wall`] with one bound tagged `FACE_OUTER_BOUND`: the upper
    /// one (`Some(true)`) or the lower one (`Some(false)`).
    #[allow(clippy::too_many_arguments)]
    fn tagged_wall(
        &mut self,
        surface: u64,
        same_sense: bool,
        lower: Circle,
        upper: Circle,
        outward: bool,
        upper_first: bool,
        tagged_upper: Option<bool>,
    ) -> u64 {
        let kind = |upper: bool| {
            if tagged_upper == Some(upper) {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            }
        };
        let lower = self.bound(kind(false), lower, outward);
        let upper = self.bound(kind(true), upper, !outward);
        let bounds = if upper_first {
            [upper, lower]
        } else {
            [lower, upper]
        };
        self.face(&bounds, surface, same_sense)
    }

    fn file(mut self, faces: &[u64]) -> String {
        let faces = faces
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let shell = self.add(&format!("CLOSED_SHELL('',({faces}))"));
        let brep = self.add(&format!("MANIFOLD_SOLID_BREP('band',#{shell})"));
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
            "ADVANCED_BREP_SHAPE_REPRESENTATION('band',(#{brep}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
FILE_NAME('band.stp','2026-12-07T00:00:00',(''),(''),'','','');\n\
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }
}

#[derive(Clone, Copy)]
struct Circle {
    edge: u64,
    vertex: u64,
}

/// Where each circle of a fixture starts, in radians from `+x`, and in
/// which order its walls list their two bounds.
#[derive(Clone, Copy)]
struct Layout {
    starts: [f64; 4],
    upper_first: bool,
}

const ALIGNED: Layout = Layout {
    starts: [0.0; 4],
    upper_first: false,
};

const OUTER: f64 = 5.0;
const BORE: f64 = 3.0;
const HEIGHT: f64 = 10.0;
const TUBE_VOLUME: f64 = PI * (OUTER * OUTER - BORE * BORE) * HEIGHT;

/// A tube about `z`: an outer and a bore cylinder wall, each bounded by two
/// whole circles and nothing else, and two annular caps. `layout.starts`
/// are the lower outer, upper outer, lower bore and upper bore circles.
fn tube(layout: Layout) -> String {
    let mut step = Step::default();
    let [lower_outer, upper_outer, lower_bore, upper_bore] = layout.starts;
    let lower_outer = step.circle(OUTER, 0.0, lower_outer);
    let upper_outer = step.circle(OUTER, HEIGHT, upper_outer);
    let lower_bore = step.circle(BORE, 0.0, lower_bore);
    let upper_bore = step.circle(BORE, HEIGHT, upper_bore);
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let outer_surface = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{OUTER:?})"));
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let bore_surface = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{BORE:?})"));
    let faces = [
        step.wall(
            outer_surface,
            true,
            lower_outer,
            upper_outer,
            true,
            layout.upper_first,
        ),
        step.wall(
            bore_surface,
            false,
            lower_bore,
            upper_bore,
            false,
            layout.upper_first,
        ),
        step.cap(0.0, false, lower_outer, lower_bore),
        step.cap(HEIGHT, true, upper_outer, upper_bore),
    ];
    step.file(&faces)
}

const MAJOR: f64 = 10.0;
const MINOR: f64 = 2.0;
/// Half the tube angle each torus band spans about its equator.
const HALF_SPAN: f64 = PI / 3.0;
const RING_BORE: f64 = 5.0;
const RING_OUTER: f64 = 14.0;

/// `∫ (R ± √(r² − z²))² dz` over the band's height `[-h, h]`.
fn torus_section_integral(sign: f64) -> f64 {
    let h = MINOR * HALF_SPAN.sin();
    let root = h * MINOR * HALF_SPAN.cos() + MINOR * MINOR * HALF_SPAN;
    2.0 * h * MAJOR * MAJOR + sign * 2.0 * MAJOR * root + 2.0 * h * MINOR * MINOR
        - 2.0 * h.powi(3) / 3.0
}

/// A ring about `z` bounded by two parallels of a torus: its outer wall the
/// torus band across the tube's outer equator (`outer`), a cylinder bore
/// inside; or its inner wall the band across the tube's inner equator, a
/// cylinder outside. Two annular caps close it.
fn ring(outer: bool, layout: Layout) -> (String, f64) {
    tagged_ring(outer, layout, None)
}

/// [`ring`] with one of the torus band's circles tagged
/// `FACE_OUTER_BOUND` (see [`Step::tagged_wall`]).
fn tagged_ring(outer: bool, layout: Layout, tagged_upper: Option<bool>) -> (String, f64) {
    let h = MINOR * HALF_SPAN.sin();
    let torus_radius = if outer {
        MAJOR + MINOR * HALF_SPAN.cos()
    } else {
        MAJOR - MINOR * HALF_SPAN.cos()
    };
    let cylinder_radius = if outer { RING_BORE } else { RING_OUTER };
    let mut step = Step::default();
    let [lower_torus, upper_torus, lower_cylinder, upper_cylinder] = layout.starts;
    let lower_torus = step.circle(torus_radius, -h, lower_torus);
    let upper_torus = step.circle(torus_radius, h, upper_torus);
    let lower_cylinder = step.circle(cylinder_radius, -h, lower_cylinder);
    let upper_cylinder = step.circle(cylinder_radius, h, upper_cylinder);
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{MAJOR:?},{MINOR:?})"));
    let axis = step.placement([0.0, 0.0, -h], [0.0, 0.0, 1.0]);
    let cylinder = step.add(&format!(
        "CYLINDRICAL_SURFACE('',#{axis},{cylinder_radius:?})"
    ));
    let (outer_wall, inner_wall) = if outer {
        (
            step.tagged_wall(
                torus,
                true,
                lower_torus,
                upper_torus,
                true,
                layout.upper_first,
                tagged_upper,
            ),
            step.wall(
                cylinder,
                false,
                lower_cylinder,
                upper_cylinder,
                false,
                layout.upper_first,
            ),
        )
    } else {
        (
            step.wall(
                cylinder,
                true,
                lower_cylinder,
                upper_cylinder,
                true,
                layout.upper_first,
            ),
            step.tagged_wall(
                torus,
                true,
                lower_torus,
                upper_torus,
                false,
                layout.upper_first,
                tagged_upper,
            ),
        )
    };
    let (lower_out, upper_out, lower_in, upper_in) = if outer {
        (lower_torus, upper_torus, lower_cylinder, upper_cylinder)
    } else {
        (lower_cylinder, upper_cylinder, lower_torus, upper_torus)
    };
    let faces = [
        outer_wall,
        inner_wall,
        step.cap(-h, false, lower_out, lower_in),
        step.cap(h, true, upper_out, upper_in),
    ];
    let volume = if outer {
        PI * (torus_section_integral(1.0) - 2.0 * h * RING_BORE * RING_BORE)
    } else {
        PI * (2.0 * h * RING_OUTER * RING_OUTER - torus_section_integral(-1.0))
    };
    (step.file(&faces), volume)
}

/// The face carriers of `solid`: planes, cylinders and tori.
fn census(topo: &Topology, solid: SolidId) -> [usize; 3] {
    let mut census = [0; 3];
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => census[0] += 1,
            FaceSurface::Cylinder(_) => census[1] += 1,
            FaceSurface::Torus(_) => census[2] += 1,
            other => panic!("unexpected carrier {other:?}"),
        }
    }
    census
}

/// Imports `step` as one sound solid of `volume` with the given carriers,
/// round-trips it through the writer, and returns the import's
/// diagnostics.
fn assert_imports(step: &str, carriers: [usize; 3], volume: f64) -> Vec<StepImportDiagnostic> {
    let mut topo = Topology::new();
    let result = read_step_with_report(step, &mut topo).unwrap();
    let [solid] = result.solids() else {
        panic!("one solid: {:?}", result.solids())
    };
    assert_eq!(census(&topo, *solid), carriers);
    let report = validate_solid(&topo, *solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    for deflection in [0.01, 0.001] {
        let measured = solid_volume(&topo, *solid, deflection).unwrap();
        assert!(
            (measured - volume).abs() <= 1e-9 * volume,
            "{measured} vs {volume} at deflection {deflection}"
        );
    }
    let mesh = tessellate_solid(&topo, *solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);

    let written = write_step(&topo, &[*solid]).unwrap();
    let mut again = Topology::new();
    let [round] = read_step(&written, &mut again).unwrap()[..] else {
        panic!("one solid after the round trip")
    };
    assert_eq!(census(&again, round), carriers);
    let measured = solid_volume(&again, round, 0.01).unwrap();
    assert!((measured - volume).abs() <= 1e-9 * volume, "{measured}");
    result.diagnostics().to_vec()
}

fn reseated(diagnostics: &[StepImportDiagnostic]) -> Vec<(u64, f64)> {
    diagnostics
        .iter()
        .map(|diagnostic| match diagnostic {
            StepImportDiagnostic::ClosedCircleVertexReseated {
                vertex_point_entity,
                moved_mm,
                ..
            } => {
                let report = diagnostic.diagnostic();
                assert_eq!(report.code(), "step_closed_circle_vertex_reseated");
                assert_eq!(report.category(), FailureCategory::InvalidInput);
                (*vertex_point_entity, *moved_mm)
            }
            other => panic!("unexpected diagnostic {other:?}"),
        })
        .collect()
}

/// The chord between two points of a circle of `radius` at `a` and `b`.
fn chord(radius: f64, a: f64, b: f64) -> f64 {
    2.0 * radius * ((a - b) / 2.0).sin().abs()
}

/// A tube whose walls are bounded only by their two circles imports as two
/// cylinder bands with exact seams, in either bound order, with the
/// circles starting on one generator (nothing moved) or on different ones
/// (one vertex of each wall moved onto the other's generator, disclosed).
#[test]
fn cylinder_walls_bounded_by_two_circles_import_as_bands() {
    for upper_first in [false, true] {
        let aligned = tube(Layout {
            upper_first,
            ..ALIGNED
        });
        let diagnostics = assert_imports(&aligned, [2, 2, 0], TUBE_VOLUME);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");

        let starts = [0.0, 0.7, -2.0, 1.25];
        let skewed = tube(Layout {
            starts,
            upper_first,
        });
        let moves = reseated(&assert_imports(&skewed, [2, 2, 0], TUBE_VOLUME));
        assert_eq!(moves.len(), 2, "{moves:?}");
        let outer = chord(OUTER, starts[0], starts[1]);
        let bore = chord(BORE, starts[2], starts[3]);
        for (_, moved) in &moves {
            assert!(
                (moved - outer).abs() < 1e-9 || (moved - bore).abs() < 1e-9,
                "{moves:?}"
            );
        }
    }
}

/// A ring whose outer or inner wall is a torus band between two parallels
/// imports with a meridian seam, choosing the side of the tube its bounds
/// enclose: across the outer equator, or across the inner one, where the
/// band runs over the tube's `v` period.
#[test]
fn torus_walls_between_two_parallels_import_as_bands() {
    for outer in [true, false] {
        for upper_first in [false, true] {
            let (aligned, volume) = ring(
                outer,
                Layout {
                    upper_first,
                    ..ALIGNED
                },
            );
            let diagnostics = assert_imports(&aligned, [2, 1, 1], volume);
            assert!(diagnostics.is_empty(), "{diagnostics:?}");

            let (skewed, volume) = ring(
                outer,
                Layout {
                    starts: [0.4, -1.1, 2.5, 0.0],
                    upper_first,
                },
            );
            let moves = reseated(&assert_imports(&skewed, [2, 1, 1], volume));
            assert_eq!(moves.len(), 2, "{moves:?}");
        }
    }
}

/// #2251 (NIST FTC 11 AP203 export): a torus band whose two parallels are
/// tagged `FACE_OUTER_BOUND` and `FACE_BOUND` is the band its circles'
/// senses enclose, whichever circle carries the tag and in either bound
/// order. Read as an outer circle and a hole, the face became the other
/// band and the solid a valid one of the wrong volume.
#[test]
fn a_torus_band_with_a_tagged_outer_bound_is_read_from_its_senses() {
    for outer in [true, false] {
        for upper_first in [false, true] {
            for tagged_upper in [false, true] {
                let (step, volume) = tagged_ring(
                    outer,
                    Layout {
                        upper_first,
                        ..ALIGNED
                    },
                    Some(tagged_upper),
                );
                let diagnostics = assert_imports(&step, [2, 1, 1], volume);
                assert!(diagnostics.is_empty(), "{diagnostics:?}");
            }
        }
    }
}

/// #2266 review: a tagged torus face the band resolution cannot read, and
/// refuses before it changes anything, keeps the explicit reading it
/// always had, which these files import correctly with: a tagged band
/// between cylinder bands whose rims start 0.01 rad apart (no band may move
/// a rim another band holds), a band whose rims are too long to sample at
/// the classification deflection (a 1000 mm torus), and a torus split
/// along two Villarceau circles, which wind both of its periods.
#[test]
fn a_tagged_torus_face_the_band_resolution_cannot_read_keeps_its_explicit_bounds() {
    for tagged_upper in [false, true] {
        let (step, volume) = stacked_ring_split(
            [0.0, 0.01, 0.0, 0.0],
            false,
            &STACK_ORDERS[0],
            Some(tagged_upper),
        );
        assert_sound(&step, volume);
    }

    let (step, volume) = large_ring(1000.0, false);
    assert_sound(&step, volume);

    let mut step = Step::default();
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{MAJOR:?},{MINOR:?})"));
    let tilt = MINOR / MAJOR;
    let cosine = tilt.mul_add(-tilt, 1.0).sqrt();
    let first = step.framed_circle(
        [MINOR, 0.0, 0.0],
        [0.0, -tilt, cosine],
        [1.0, 0.0, 0.0],
        MAJOR,
        [MAJOR + MINOR, 0.0, 0.0],
    );
    let second = step.framed_circle(
        [0.0, MINOR, 0.0],
        [tilt, 0.0, cosine],
        [0.0, 1.0, 0.0],
        MAJOR,
        [0.0, MAJOR + MINOR, 0.0],
    );
    let mut faces = Vec::new();
    for forward in [false, true] {
        let outer = step.bound("FACE_OUTER_BOUND", first, forward);
        let inner = step.bound("FACE_BOUND", second, !forward);
        faces.push(step.face(&[outer, inner], torus, true));
    }
    assert_sound(&step.file(&faces), 2.0 * PI * PI * MAJOR * MINOR * MINOR);
}

/// #2266 re-check: the explicit reading is kept only for a layout the band
/// resolution cannot read, never for a defect it found. A ring whose top
/// cap holds its bore circle wound like its outline, with the torus bore's
/// lower parallel tagged `FACE_OUTER_BOUND`, is refused in every face
/// order (by the band, its circles wound alike once the cap listed first
/// turns the rim, or by the cap when it comes later); a tagged band whose
/// torus is 0.05 mm larger than its rims are on is refused, either
/// parallel tagged. A refusal for a layout the band cannot read may come
/// before it checked every rim, so the explicit reading is checked too:
/// the 1000 mm ring's rims, too long to sample, are refused on a torus
/// 0.05 mm larger and wound alike, and a parallel with a meridian is
/// refused on a torus of either size.
#[test]
fn a_tagged_torus_band_the_resolution_finds_defective_is_refused() {
    for order in orders_of_four() {
        let (step, _) = faulty_cap(true, CapFault::SameWoundHole, order);
        let step = tag_torus_first_bound(&step);
        let error = read_step(&step, &mut Topology::new()).expect_err("wound alike");
        let reason = error.to_string();
        assert!(
            reason.contains("opposite directions") || reason.contains("wound the same way"),
            "{order:?}: {error}"
        );
    }
    for tagged_upper in [false, true] {
        let (step, _) = stacked_ring_split([0.0; 4], false, &STACK_ORDERS[0], Some(tagged_upper));
        let step = step
            .lines()
            .map(|line| {
                if line.contains("TOROIDAL_SURFACE") {
                    line.replace(&format!(",{MAJOR:?},"), &format!(",{:?},", MAJOR + 0.05))
                } else {
                    line.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        let error = read_step(&step, &mut Topology::new()).expect_err("off the torus");
        assert!(
            error.to_string().contains("leaves its torus surface"),
            "{error}"
        );
    }
    // Rims too long to sample keep the explicit reading only when they lie
    // on the torus and are wound as a band's rims are.
    let (step, _) = large_ring(1000.05, false);
    let error = read_step(&step, &mut Topology::new()).expect_err("off the large torus");
    assert!(
        error.to_string().contains("leaves its torus surface"),
        "{error}"
    );
    let (step, _) = large_ring(1000.0, true);
    read_step(&step, &mut Topology::new()).expect_err("wound alike on the large torus");
    // A parallel and a meridian bound no band, however large the torus
    // that puts the parallel past the sampling limit.
    for major in [MAJOR, 1000.0] {
        read_step(&parallel_and_meridian(major), &mut Topology::new())
            .expect_err("a parallel with a meridian");
    }
}

/// #2266 re-check 2: the explicit reading's rims are read from their
/// geometry, not from samples. A torus of major radius 10 mm and minor
/// radius 9.999 mm, whose Villarceau circles pass 0.001 mm from its axis,
/// imports split along two of them wherever they start (sampled, a turn
/// about the axis was lost between two samples); Villarceau circles of the
/// two families, which cross, are refused; so are two faces using both
/// rims the same way (the solid uses each rim once each way, as a band's),
/// two closed edges on one equator, and an outer equator 0.0002002 mm off
/// the torus wherever its samples fall about the deviation's peak. Two
/// parallels 0.00015 mm apart, closer than the surface residual, import as
/// a narrow band's rims when they are apart along the torus, and are
/// refused as one boundary when apart along its normal; two circles
/// crossing at a 1e-6 tilt are refused 1e10 mm from the origin too.
#[test]
fn tagged_torus_rims_are_read_from_their_geometry() {
    let (horn_major, horn_minor) = (10.0, 9.999);
    let horn_volume = 2.0 * PI * PI * horn_major * horn_minor * horn_minor;
    for starts in [[0.0, PI / 64.0], [PI / 64.0, PI / 64.0], [0.3, 1.1]] {
        let step = villarceau_split(horn_major, horn_minor, starts, false, false);
        assert_sound(&step, horn_volume);
    }
    for (major, minor) in [(horn_major, horn_minor), (MAJOR, MINOR)] {
        for starts in [[0.0, 0.0], [PI / 64.0, PI / 64.0]] {
            refusal(&villarceau_split(major, minor, starts, true, false));
        }
        let error = refusal(&villarceau_split(major, minor, [0.0, 0.0], false, true));
        assert!(error.to_string().contains("not once each way"), "{error}");
    }
    for major in [MAJOR, 1000.0] {
        refusal(&coincident_equators(major));
    }
    // Rims a fraction of the surface residual apart along the torus are a
    // narrow band's, on the tube's outer equator and across its top; apart
    // along its normal (in the plane of the outer equator, or stacked over
    // the top), they are one boundary.
    let large_volume = 2.0 * PI * PI * 1000.0 * MINOR * MINOR;
    let half = 0.000_075;
    let side = (MINOR * MINOR - half * half).sqrt();
    assert_sound(
        &parallel_pair(1000.0, (1000.0 + side, half), (1000.0 + side, -half)),
        large_volume,
    );
    let top = (MINOR * MINOR - half * half).sqrt();
    assert_sound(
        &parallel_pair(1000.0, (1000.0 + half, top), (1000.0 - half, top)),
        large_volume,
    );
    refusal(&parallel_pair(
        1000.0,
        (1000.0 + MINOR + 0.000_15, 0.0),
        (1000.0 + MINOR, 0.0),
    ));
    refusal(&parallel_pair(
        1000.0,
        (1000.0, MINOR + 0.000_15),
        (1000.0, MINOR),
    ));
    // Two circles crossing at a 1e-6 tilt, near the origin and 1e10 mm out.
    for centre in [[0.0, 0.0, 0.0], [1e10, 1e10, 0.0]] {
        refusal(&tilted_equators(centre));
    }
    for start in [0.0, PI / 2048.0, PI / 64.0] {
        let error = refusal(&shifted_equator(start));
        assert!(
            error.to_string().contains("leaves its torus surface"),
            "{start}: {error}"
        );
    }
}

/// A torus of major radius `major` and minor radius `minor` split into two
/// faces along two Villarceau circles, the first tagged `FACE_OUTER_BOUND`,
/// each starting `starts[i]` radians along its own parameter; the second
/// of the other family when `crossed`. Each face uses both circles once,
/// the other face the opposite way, or the same way when `alike`.
fn villarceau_split(
    major: f64,
    minor: f64,
    starts: [f64; 2],
    crossed: bool,
    alike: bool,
) -> String {
    let mut step = Step::default();
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{major:?},{minor:?})"));
    let tilt = minor / major;
    let cosine = tilt.mul_add(-tilt, 1.0).sqrt();
    let [a, b] = starts;
    let first = step.framed_circle(
        [minor, 0.0, 0.0],
        [0.0, -tilt, cosine],
        [1.0, 0.0, 0.0],
        major,
        [
            major.mul_add(a.cos(), minor),
            major * cosine * a.sin(),
            major * tilt * a.sin(),
        ],
    );
    // The second circle is the first turned a quarter about the axis, or
    // that circle mirrored in the equatorial plane (the other family).
    let lean = if crossed { -1.0 } else { 1.0 };
    let second = step.framed_circle(
        [0.0, minor, 0.0],
        [lean * tilt, 0.0, cosine],
        [0.0, 1.0, 0.0],
        major,
        [
            -major * cosine * b.sin(),
            major.mul_add(b.cos(), minor),
            lean * major * tilt * b.sin(),
        ],
    );
    let mut faces = Vec::new();
    for forward in [false, true] {
        let forward = forward && !alike;
        let outer = step.bound("FACE_OUTER_BOUND", first, forward);
        let inner = step.bound("FACE_BOUND", second, !forward);
        faces.push(step.face(&[outer, inner], torus, true));
    }
    step.file(&faces)
}

/// A torus of major radius `major` split into two faces by two closed
/// edges on its outer equator, the first tagged `FACE_OUTER_BOUND`, each
/// face using both once, the other the opposite way.
fn coincident_equators(major: f64) -> String {
    let mut step = Step::default();
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{major:?},{MINOR:?})"));
    let first = step.circle(major + MINOR, 0.0, 0.0);
    let second = step.circle(major + MINOR, 0.0, 1.0);
    let mut faces = Vec::new();
    for forward in [false, true] {
        let outer = step.bound("FACE_OUTER_BOUND", first, forward);
        let inner = step.bound("FACE_BOUND", second, !forward);
        faces.push(step.face(&[outer, inner], torus, true));
    }
    step.file(&faces)
}

/// A torus of major radius `major` split into two faces by two parallels,
/// each given as its radius and height, the first tagged
/// `FACE_OUTER_BOUND`, each face using both once, the other the opposite
/// way (#2266 re-checks 3 and 4).
fn parallel_pair(major: f64, upper: (f64, f64), lower: (f64, f64)) -> String {
    let mut step = Step::default();
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{major:?},{MINOR:?})"));
    let upper = step.circle(upper.0, upper.1, 0.0);
    let lower = step.circle(lower.0, lower.1, 0.0);
    let mut faces = Vec::new();
    for forward in [false, true] {
        let outer = step.bound("FACE_OUTER_BOUND", upper, forward);
        let inner = step.bound("FACE_BOUND", lower, !forward);
        faces.push(step.face(&[outer, inner], torus, true));
    }
    step.file(&faces)
}

/// A torus of major radius 1000 mm about `centre` split into two faces by
/// its outer equator, tagged `FACE_OUTER_BOUND`, and a circle of the same
/// centre and radius tilted 1e-6 off it, which crosses it twice; each face
/// uses both once, the other the opposite way (#2266 re-check 4).
fn tilted_equators(centre: [f64; 3]) -> String {
    let (major, radius) = (1000.0, 1000.0 + MINOR);
    let length = 8e-7_f64.hypot(6e-7).hypot(1.0);
    let normal = [8e-7 / length, -6e-7 / length, 1.0 / length];
    // The reference `+x` made square to the normal.
    let reference = [
        1.0 - normal[0] * normal[0],
        -normal[0] * normal[1],
        -normal[0] * normal[2],
    ];
    let reach = reference.iter().map(|c| c * c).sum::<f64>().sqrt();
    let at = |direction: [f64; 3], scale: f64| {
        [0, 1, 2].map(|i| centre[i] + radius * direction[i] / scale)
    };
    let mut step = Step::default();
    let axis = step.placement(centre, [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{major:?},{MINOR:?})"));
    let first = step.framed_circle(
        centre,
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        radius,
        at([1.0, 0.0, 0.0], 1.0),
    );
    let second = step.framed_circle(
        centre,
        normal,
        [1.0, 0.0, 0.0],
        radius,
        at(reference, reach),
    );
    let mut faces = Vec::new();
    for forward in [false, true] {
        let outer = step.bound("FACE_OUTER_BOUND", first, forward);
        let inner = step.bound("FACE_BOUND", second, !forward);
        faces.push(step.face(&[outer, inner], torus, true));
    }
    step.file(&faces)
}

/// A torus of major radius 1000 mm split into two faces by its inner
/// equator and a circle of its outer equator's radius whose centre lies
/// 0.0002002 mm along `+x` (off the torus by that much at its `+x` point,
/// just past the residual the classification accepts), starting `start`
/// radians from `+x` and tagged `FACE_OUTER_BOUND`.
fn shifted_equator(start: f64) -> String {
    let major = 1000.0;
    let shift = 0.000_200_2;
    let radius = major + MINOR;
    let mut step = Step::default();
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{major:?},{MINOR:?})"));
    let outer_equator = step.framed_circle(
        [shift, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        radius,
        [
            radius.mul_add(start.cos(), shift),
            radius * start.sin(),
            0.0,
        ],
    );
    let inner_equator = step.circle(major - MINOR, 0.0, 0.0);
    let mut faces = Vec::new();
    for forward in [false, true] {
        let outer = step.bound("FACE_OUTER_BOUND", outer_equator, forward);
        let inner = step.bound("FACE_BOUND", inner_equator, !forward);
        faces.push(step.face(&[outer, inner], torus, true));
    }
    step.file(&faces)
}

/// A torus of major radius `major` split into two faces by its outer
/// equator, tagged `FACE_OUTER_BOUND`, and a meridian, each face using
/// both circles once, the other the opposite way (#2266 re-check).
fn parallel_and_meridian(major: f64) -> String {
    let mut step = Step::default();
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{major:?},{MINOR:?})"));
    let rim = [major + MINOR, 0.0, 0.0];
    let equator = step.framed_circle(
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        major + MINOR,
        rim,
    );
    let meridian = step.framed_circle(
        [major, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        MINOR,
        rim,
    );
    let mut faces = Vec::new();
    for forward in [false, true] {
        let outer = step.bound("FACE_OUTER_BOUND", equator, forward);
        let inner = step.bound("FACE_BOUND", meridian, !forward);
        faces.push(step.face(&[outer, inner], torus, true));
    }
    step.file(&faces)
}

/// A ring whose outer wall is a torus band of major radius 1000 mm (its
/// rims too long to sample at the classification deflection) between two
/// parallels, the lower tagged `FACE_OUTER_BOUND`, about a bore; the rims
/// on a torus of major radius `torus_major`, and wound alike when
/// `same_wound`. With the closed-form volume of the sound ring.
fn large_ring(torus_major: f64, same_wound: bool) -> (String, f64) {
    let major = 1000.0;
    let h = MINOR * HALF_SPAN.sin();
    let radius = MINOR.mul_add(HALF_SPAN.cos(), major);
    let mut step = Step::default();
    let lower = step.circle(radius, -h, 0.0);
    let upper = step.circle(radius, h, 0.0);
    let lower_bore = step.circle(RING_BORE, -h, 0.0);
    let upper_bore = step.circle(RING_BORE, h, 0.0);
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!(
        "TOROIDAL_SURFACE('',#{axis},{torus_major:?},{MINOR:?})"
    ));
    let bore = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{RING_BORE:?})"));
    let outer_lower = step.bound("FACE_OUTER_BOUND", lower, true);
    let outer_upper = step.bound("FACE_BOUND", upper, same_wound);
    let faces = [
        step.face(&[outer_lower, outer_upper], torus, true),
        step.wall(bore, false, lower_bore, upper_bore, false, false),
        step.cap(-h, false, lower, lower_bore),
        step.cap(h, true, upper, upper_bore),
    ];
    let root = h * MINOR * HALF_SPAN.cos() + MINOR * MINOR * HALF_SPAN;
    let volume = PI
        * (2.0 * h * (major * major + MINOR * MINOR - RING_BORE * RING_BORE) + 2.0 * major * root
            - 2.0 * h.powi(3) / 3.0);
    (step.file(&faces), volume)
}

/// `step` with the first bound of its torus face tagged `FACE_OUTER_BOUND`.
fn tag_torus_first_bound(step: &str) -> String {
    let torus = step
        .lines()
        .find(|line| line.contains("TOROIDAL_SURFACE"))
        .and_then(|line| line.split(' ').next())
        .expect("a torus");
    let face = step
        .lines()
        .find(|line| line.contains("ADVANCED_FACE") && line.contains(&format!("),{torus},")))
        .expect("a torus face");
    let bound = face
        .split("',(")
        .nth(1)
        .and_then(|bounds| bounds.split([',', ')']).next())
        .expect("a bound");
    step.replace(
        &format!("{bound} = FACE_BOUND("),
        &format!("{bound} = FACE_OUTER_BOUND("),
    )
}

/// Imports `step` as one validator-clean solid of `volume`.
fn assert_sound(step: &str, volume: f64) {
    let mut topo = Topology::new();
    let [solid] = read_step(step, &mut topo).unwrap()[..] else {
        panic!("one solid")
    };
    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let measured = solid_volume(&topo, solid, 0.005).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-9 * volume,
        "{measured} vs {volume}"
    );
}

/// Circles skewed by far less than the bound residual, but more than the
/// linear tolerance a torus seam is held to: the upper torus circle
/// starting 1e-6 rad round (1.1e-5 mm along it) has its vertex moved by
/// the chord, since the meridian seam through the lower vertex would miss
/// it. A cylinder's straight seam joins its two vertices exactly, so the
/// tube's upper outer circle 1e-6 rad round (5e-6 mm) is kept, as before.
#[test]
fn circles_skewed_by_less_than_the_residual_are_moved_on_a_torus() {
    for upper_first in [false, true] {
        let layout = Layout {
            starts: [0.0, 1e-6, 0.0, 0.0],
            upper_first,
        };
        let (ring, volume) = ring(true, layout);
        let moves = reseated(&assert_imports(&ring, [2, 1, 1], volume));
        assert_eq!(moves.len(), 1, "{moves:?}");
        let radius = MAJOR + MINOR * HALF_SPAN.cos();
        assert!(
            (moves[0].1 - chord(radius, 0.0, 1e-6)).abs() < 1e-9,
            "{moves:?}"
        );

        let diagnostics = assert_imports(&tube(layout), [2, 2, 0], TUBE_VOLUME);
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
    }
}

/// Length of each cylinder band above and below the stacked torus band.
const STACK_LENGTH: f64 = 3.0;

/// Face orders the stacked fixtures are listed in: every face first and
/// last at least once, the torus before and after its neighbours.
const STACK_ORDERS: [[usize; 6]; 6] = [
    [0, 1, 2, 3, 4, 5],
    [0, 2, 3, 4, 5, 1],
    [1, 0, 2, 3, 4, 5],
    [5, 4, 3, 2, 1, 0],
    [2, 0, 4, 5, 3, 1],
    [3, 4, 0, 5, 2, 1],
];

/// A ring whose outer wall is a cylinder band, the torus band across the
/// tube's outer equator, and another cylinder band, stacked on the torus's
/// two parallels; one cylinder bore and two annular caps. `starts` are the
/// free bottom, lower torus, upper torus and free top circles'. Faces are
/// listed in `order`, indices into (lower cylinder, torus, upper cylinder,
/// bore, bottom cap, top cap).
fn stacked_ring(starts: [f64; 4], order: [usize; 6]) -> (String, f64) {
    stacked_ring_split(starts, false, &order, None)
}

/// [`stacked_ring`], its lower cylinder band split, when `split`, into two
/// bands at its middle by a circle starting at `+x`, listed as face 6, and
/// one of the torus band's parallels tagged `FACE_OUTER_BOUND` as
/// [`Step::tagged_wall`] says.
fn stacked_ring_split(
    starts: [f64; 4],
    split: bool,
    order: &[usize],
    tagged_upper: Option<bool>,
) -> (String, f64) {
    let h = MINOR * HALF_SPAN.sin();
    let radius = MAJOR + MINOR * HALF_SPAN.cos();
    let (bottom, top) = (-h - STACK_LENGTH, h + STACK_LENGTH);
    let mut step = Step::default();
    let free_bottom = step.circle(radius, bottom, starts[0]);
    let lower_torus = step.circle(radius, -h, starts[1]);
    let upper_torus = step.circle(radius, h, starts[2]);
    let free_top = step.circle(radius, top, starts[3]);
    let bore_bottom = step.circle(RING_BORE, bottom, 0.0);
    let bore_top = step.circle(RING_BORE, top, 0.0);
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{MAJOR:?},{MINOR:?})"));
    let axis = step.placement([0.0, 0.0, bottom], [0.0, 0.0, 1.0]);
    let wall = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{radius:?})"));
    let axis = step.placement([0.0, 0.0, bottom], [0.0, 0.0, 1.0]);
    let bore = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{RING_BORE:?})"));
    let middle = split.then(|| step.circle(radius, -h - STACK_LENGTH / 2.0, 0.0));
    let mut faces = vec![
        step.wall(
            wall,
            true,
            middle.unwrap_or(free_bottom),
            lower_torus,
            true,
            false,
        ),
        step.tagged_wall(
            torus,
            true,
            lower_torus,
            upper_torus,
            true,
            false,
            tagged_upper,
        ),
        step.wall(wall, true, upper_torus, free_top, true, false),
        step.wall(bore, false, bore_bottom, bore_top, false, false),
        step.cap(bottom, false, free_bottom, bore_bottom),
        step.cap(top, true, free_top, bore_top),
    ];
    if let Some(middle) = middle {
        faces.push(step.wall(wall, true, free_bottom, middle, true, false));
    }
    let volume = PI
        * (torus_section_integral(1.0) - 2.0 * h * RING_BORE * RING_BORE
            + 2.0 * STACK_LENGTH * (radius * radius - RING_BORE * RING_BORE));
    let listed = order.iter().map(|&index| faces[index]).collect::<Vec<_>>();
    (step.file(&listed), volume)
}

/// A torus band between two cylinder bands that share its parallels, in
/// every listed face order. With the free bottom circle 1e-6 rad round
/// (1.1e-5 mm along it), the lower cylinder keeps its straight seam and
/// nothing is moved.
///
/// The torus's rims are each shared with a cylinder band, so no band moves
/// them: a band that did would decide the other band's seam, and which was
/// built first would decide the import. With the torus's lower rim 1e-6 rad
/// round, its meridian seam misses the upper rim and the file is refused
/// in every order. So it is at 0.01 rad round, past the cylinder's residual
/// too, with the lower cylinder whole (it moves its free bottom circle,
/// which only a cap shares) or split in two bands at a circle on the bottom
/// circle's generator (both its rims are then shared).
#[test]
fn a_torus_band_between_cylinder_bands_imports_in_any_face_order() {
    for order in STACK_ORDERS {
        let (step, volume) = stacked_ring([1e-6, 0.0, 0.0, 0.0], order);
        let diagnostics = assert_imports(&step, [2, 3, 1], volume);
        assert!(diagnostics.is_empty(), "{order:?}: {diagnostics:?}");

        for skew in [1e-6, 0.01] {
            let (step, _) = stacked_ring([0.0, skew, 0.0, 0.0], order);
            let error = refusal(&step);
            assert!(
                matches!(&error, IoError::ParseError { reason }
                    if reason.contains("do not share one torus meridian")),
                "{order:?} {skew}: {error:?}"
            );
        }
    }
    for order in STACK_ORDERS {
        for at in [0, 6] {
            let mut order = order.to_vec();
            order.insert(at, 6);
            let (step, _) = stacked_ring_split([0.0, 0.01, 0.0, 0.0], true, &order, None);
            let error = refusal(&step);
            assert!(
                matches!(&error, IoError::ParseError { reason }
                    if reason.contains("do not share one")),
                "{order:?}: {error:?}"
            );
        }
    }
}

/// `∫ (R - √(r² - z²))² dz` over `[-h, h]`, `h = r sin a`: the squared
/// radius of a torus's inner side between two parallels `a` either side of
/// its inner equator.
fn inner_torus_integral(major: f64, minor: f64, a: f64) -> f64 {
    let h = minor * a.sin();
    let root = h * minor * a.cos() + minor * minor * a;
    2.0 * h * major * major - 2.0 * major * root + 2.0 * h * minor * minor - 2.0 * h.powi(3) / 3.0
}

/// An hourglass: a torus of major radius 1 + 1.1e-7 mm and minor radius
/// 1 mm whose inner side, split at its inner equator (a circle of radius
/// 1.1e-7 mm), forms two bands between parallels 0.4 rad either side; a
/// cylinder bore 1 mm long below the lower band; a radius-3 outer cylinder
/// and two annular caps. The upper parallel starts at `+x`, the equator,
/// lower parallel and bore at 0.92 rad: on the equator that is a 9.77e-8
/// mm chord, within the linear tolerance, though 1.01e-7 mm along it.
/// Faces are listed in `order`, indices into (bore, upper band, lower
/// band, outer cylinder, top cap, bottom cap).
fn hourglass(order: [usize; 6]) -> (String, f64) {
    const MAJOR: f64 = 1.0 + 1.1e-7;
    const MINOR: f64 = 1.0;
    const SPAN: f64 = 0.4;
    const OUTSIDE: f64 = 3.0;
    let h = MINOR * SPAN.sin();
    let rim = MAJOR - MINOR * SPAN.cos();
    let bottom = -h - 1.0;
    let mut step = Step::default();
    let top_rim = step.circle(rim, h, 0.0);
    let equator = step.circle(MAJOR - MINOR, 0.0, 0.92);
    let bottom_rim = step.circle(rim, -h, 0.92);
    let bore_bottom = step.circle(rim, bottom, 0.92);
    let outer_top = step.circle(OUTSIDE, h, 0.0);
    let outer_bottom = step.circle(OUTSIDE, bottom, 0.0);
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let torus = step.add(&format!("TOROIDAL_SURFACE('',#{axis},{MAJOR:?},{MINOR:?})"));
    let axis = step.placement([0.0, 0.0, bottom], [0.0, 0.0, 1.0]);
    let bore = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{rim:?})"));
    let axis = step.placement([0.0, 0.0, bottom], [0.0, 0.0, 1.0]);
    let outside = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{OUTSIDE:?})"));
    let faces = [
        step.wall(bore, false, bore_bottom, bottom_rim, false, false),
        step.wall(torus, true, equator, top_rim, false, false),
        step.wall(torus, true, bottom_rim, equator, false, false),
        step.wall(outside, true, outer_bottom, outer_top, true, false),
        step.cap(h, true, outer_top, top_rim),
        step.cap(bottom, false, outer_bottom, bore_bottom),
    ];
    let volume = PI
        * (2.0 * h * OUTSIDE * OUTSIDE - inner_torus_integral(MAJOR, MINOR, SPAN)
            + OUTSIDE * OUTSIDE
            - rim * rim);
    (step.file(&order.map(|index| faces[index])), volume)
}

/// Two torus bands sharing a tiny inner equator whose circles start
/// 9.77e-8 mm apart, within the linear tolerance their meridian seam is
/// held to, below a cylinder bore: the shared equator is never moved, so
/// the lower band meets the bore's rim, in every listed face order. Only
/// the upper parallel, half a radian round, is moved.
#[test]
fn torus_bands_sharing_a_rim_within_the_tolerance_import_in_any_face_order() {
    for order in STACK_ORDERS {
        let (step, volume) = hourglass(order);
        let moves = reseated(&assert_imports(&step, [2, 2, 2], volume));
        assert!(moves.len() <= 1, "{order:?}: {moves:?}");
    }
}

/// A rod of `radius` whose wall circles start half a turn apart.
fn rod(radius: f64) -> (String, Circle, Circle) {
    let mut step = Step::default();
    let lower = step.circle(radius, 0.0, 0.0);
    let upper = step.circle(radius, 1.0, PI);
    let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let wall = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{radius:?})"));
    let wall = step.wall(wall, true, lower, upper, true, false);
    let placement = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let plane = step.add(&format!("PLANE('',#{placement})"));
    let bound = step.bound("FACE_OUTER_BOUND", lower, false);
    let floor = step.face(&[bound], plane, true);
    let placement = step.placement([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
    let plane = step.add(&format!("PLANE('',#{placement})"));
    let bound = step.bound("FACE_OUTER_BOUND", upper, true);
    let roof = step.face(&[bound], plane, true);
    (step.file(&[wall, floor, roof]), lower, upper)
}

/// Thin rods whose wall circles start half a turn apart: the two vertices
/// are 2r apart in a straight line and πr along the circle, both within
/// the bound residual for r = 5e-5 mm, but a straight seam between them
/// would run through the axis, r off the cylinder. With the vertices free,
/// one is moved and the seam is a ruling of the cylinder; with both held,
/// the band refuses, as at r = 9.9e-5 mm.
#[test]
fn circles_half_a_turn_apart_on_a_thin_rod_never_join_through_the_axis() {
    const RADIUS: f64 = 5e-5;
    let (free, _, _) = rod(RADIUS);
    let mut topo = Topology::new();
    let result = read_step_with_report(&free, &mut topo).unwrap();
    let [solid] = result.solids() else {
        panic!("one solid: {:?}", result.solids())
    };
    assert_eq!(reseated(result.diagnostics()).len(), 1);
    let report = validate_solid(&topo, *solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let mut seams = 0;
    for edge in remus_topology::explorer::solid_edges(&topo, *solid).unwrap() {
        let edge = topo.edge(edge).unwrap();
        if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
            let [a, b] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
            let middle = a + (b - a) * 0.5;
            let off = (middle.x().hypot(middle.y()) - RADIUS).abs();
            assert!(off <= 1e-12, "the seam's middle is {off} off the cylinder");
            seams += 1;
        }
    }
    assert_eq!(seams, 1);

    for radius in [RADIUS, 9.9e-5] {
        let (step, lower, upper) = rod(radius);
        let held = hold(&hold(&step, lower.vertex, 9001), upper.vertex, 9101);
        let error = refusal(&held);
        assert!(
            matches!(&error, IoError::ParseError { reason }
                if reason.contains("do not share one cylinder generator")),
            "{error:?}"
        );
    }
}

type Counts = (usize, usize, usize, usize, usize, usize);

fn counts(topo: &Topology) -> Counts {
    (
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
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

/// A loose edge from `vertex` to itself on a line, in no face, appended to
/// `step`: an entity other than the circle's own edge that holds it, numbered
/// from `id`, its `EDGE_CURVE` `#(id + 4)`.
fn hold(step: &str, vertex: u64, id: u64) -> String {
    let extra = format!(
        "#{id} = CARTESIAN_POINT('',(0.,0.,0.));\n#{} = DIRECTION('',(1.,0.,0.));\n\
#{} = VECTOR('',#{},1.);\n#{} = LINE('',#{id},#{});\n\
#{} = EDGE_CURVE('',#{vertex},#{vertex},#{},.T.);\n",
        id + 1,
        id + 2,
        id + 1,
        id + 3,
        id + 2,
        id + 4,
        id + 3,
    );
    step.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1)
}

/// A circle vertex is moved only where nothing but its own closed edge
/// holds it: with one wall circle's vertex held by another entity, the
/// other circle's vertex moves; with both held, the band refuses and the
/// arena is unchanged.
#[test]
fn a_circle_vertex_another_entity_holds_is_not_moved() {
    let skewed = tube(Layout {
        starts: [0.0, 0.7, 0.0, 0.0],
        upper_first: false,
    });
    // The tube's first two circles, numbered as `tube` numbers them.
    let mut step = Step::default();
    let lower = step.circle(OUTER, 0.0, 0.0);
    let upper = step.circle(OUTER, HEIGHT, 0.7);
    assert!(skewed.contains(&format!("#{} = VERTEX_POINT", lower.vertex)));
    assert!(skewed.contains(&format!("#{} = VERTEX_POINT", upper.vertex)));

    // The holding edge numbered 9005, and numbered `u64::MAX`, an id the
    // reference count must not mistake for "no referrer yet". Whether that
    // id is visited before the circle's own edge depends on the entity
    // map's order, which differs per import: read it many times.
    for (edge_id, reads) in [(9005, 1), (u64::MAX, 16)] {
        for (held, free) in [(lower, upper), (upper, lower)] {
            let step = hold(&skewed, held.vertex, edge_id - 4);
            for _ in 0..reads {
                let moves = reseated(&assert_imports(&step, [2, 2, 0], TUBE_VOLUME));
                assert_eq!(moves.len(), 1, "{moves:?}");
                assert_eq!(moves[0].0, free.vertex);
            }
        }
    }

    let both = hold(&hold(&skewed, lower.vertex, 9001), upper.vertex, 9101);
    let error = refusal(&both);
    assert!(
        matches!(&error, IoError::ParseError { reason }
            if reason.contains("do not share one cylinder generator")),
        "{error:?}"
    );
}

/// A bullet: a cylinder band between a cone's rim and a top circle starting
/// on another generator, the cone closed at its apex by a `VERTEX_LOOP`
/// (its rim vertex then ends the cone's seam), and a disc on top. The
/// cylinder's axis runs up or down, so either circle may be tried first.
fn bullet(axis_up: bool, cone_first: bool) -> (String, Circle, Circle, f64) {
    const RADIUS: f64 = 2.0;
    const LENGTH: f64 = 6.0;
    const POINT: f64 = 3.0;
    let mut step = Step::default();
    let rim = step.circle(RADIUS, 0.0, 0.0);
    let top = step.circle(RADIUS, LENGTH, 1.9);
    let apex_point = step.point([0.0, 0.0, -POINT]);
    let apex = step.add(&format!("VERTEX_POINT('',#{apex_point})"));
    let placement = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let semi_angle = (RADIUS / POINT).atan();
    let cone = step.add(&format!(
        "CONICAL_SURFACE('',#{placement},{RADIUS:?},{semi_angle:?})"
    ));
    let rim_bound = step.bound("FACE_BOUND", rim, false);
    let vertex_loop = step.add(&format!("VERTEX_LOOP('',#{apex})"));
    let apex_bound = step.add(&format!("FACE_BOUND('',#{vertex_loop},.T.)"));
    let cone_face = step.face(&[rim_bound, apex_bound], cone, true);
    let (origin, direction) = if axis_up {
        ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    } else {
        ([0.0, 0.0, LENGTH], [0.0, 0.0, -1.0])
    };
    let axis = step.placement(origin, direction);
    let cylinder = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{RADIUS:?})"));
    let wall = step.wall(cylinder, true, rim, top, true, false);
    let placement = step.placement([0.0, 0.0, LENGTH], [0.0, 0.0, 1.0]);
    let plane = step.add(&format!("PLANE('',#{placement})"));
    let top_bound = step.bound("FACE_OUTER_BOUND", top, true);
    let disc = step.face(&[top_bound], plane, true);
    let faces = if cone_first {
        [cone_face, wall, disc]
    } else {
        [disc, wall, cone_face]
    };
    let volume = PI * RADIUS * RADIUS * (LENGTH + POINT / 3.0);
    (step.file(&faces), rim, top, volume)
}

/// A circle vertex that already ends a seam (a cone's rim closed at its
/// apex) is never the one moved: built after the cone, the band moves the
/// other circle's vertex, whichever circle it tries first. Every order
/// imports one valid solid.
#[test]
fn a_vertex_ending_a_seam_is_not_moved() {
    for axis_up in [true, false] {
        for cone_first in [true, false] {
            let (step, rim, top, volume) = bullet(axis_up, cone_first);
            let mut topo = Topology::new();
            let result = read_step_with_report(&step, &mut topo).unwrap();
            let [solid] = result.solids() else {
                panic!("one solid")
            };
            let report = validate_solid(&topo, *solid).unwrap();
            assert!(report.is_valid(), "{:?}", report.issues);
            let measured = solid_volume(&topo, *solid, 0.001).unwrap();
            assert!((measured - volume).abs() <= 1e-9 * volume, "{measured}");
            let mesh = tessellate_solid(&topo, *solid, 0.01).unwrap();
            assert_eq!(boundary_edge_count(&mesh), 0);
            assert_eq!(non_manifold_edge_count(&mesh), 0);
            let moves = reseated(result.diagnostics());
            assert_eq!(moves.len(), 1, "{moves:?}");
            // Built after the cone, the band must leave the rim's vertex
            // (a seam end) alone; built before it, either may move, and the
            // cone then closes on the rim vertex the band left.
            if cone_first {
                assert_eq!(moves[0].0, top.vertex, "axis up {axis_up}");
            } else {
                assert!([rim.vertex, top.vertex].contains(&moves[0].0));
            }
        }
    }
}

/// How [`faulty_cap`] writes its top cap wrong.
#[derive(Clone, Copy, Debug)]
enum CapFault {
    /// The cap's hole is wound the same way as its outline.
    SameWoundHole,
    /// As `SameWoundHole`, the bore using that circle the other way round
    /// too, so each edge is still used once each way, as when the circle
    /// itself runs backwards.
    BackwardsCircle,
    /// Both the cap's bounds run the wrong way round: its loops still wind
    /// against each other, but each circle is used the same way by the cap
    /// and the wall beside it.
    BothBoundsReversed,
}

/// A ring about `z`: a cylinder wall outside and a bore inside, which is
/// the torus band across the tube's inner equator (`torus`) or a cylinder
/// band through the same two circles; two annular caps, the top one
/// written with `fault`. Faces are listed in `order`, indices into
/// (outside, bore, bottom cap, top cap).
fn faulty_cap(torus: bool, fault: CapFault, order: [usize; 4]) -> (String, f64) {
    let h = MINOR * HALF_SPAN.sin();
    let bore_radius = MAJOR - MINOR * HALF_SPAN.cos();
    let mut step = Step::default();
    let lower_bore = step.circle(bore_radius, -h, 0.0);
    let upper_bore = step.circle(bore_radius, h, 0.0);
    let lower_out = step.circle(RING_OUTER, -h, 0.0);
    let upper_out = step.circle(RING_OUTER, h, 0.0);
    let axis = step.placement([0.0, 0.0, -h], [0.0, 0.0, 1.0]);
    let outside = step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{RING_OUTER:?})"));
    let bore = if torus {
        let axis = step.placement([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        step.add(&format!("TOROIDAL_SURFACE('',#{axis},{MAJOR:?},{MINOR:?})"))
    } else {
        let axis = step.placement([0.0, 0.0, -h], [0.0, 0.0, 1.0]);
        step.add(&format!("CYLINDRICAL_SURFACE('',#{axis},{bore_radius:?})"))
    };
    let outside_wall = step.wall(outside, true, lower_out, upper_out, true, false);
    let lower = step.bound("FACE_BOUND", lower_bore, false);
    let backwards = matches!(fault, CapFault::BackwardsCircle);
    let upper = step.bound("FACE_BOUND", upper_bore, !backwards);
    let bore_wall = step.face(&[lower, upper], bore, torus);
    let bottom = step.cap(-h, false, lower_out, lower_bore);
    let placement = step.placement([0.0, 0.0, h], [0.0, 0.0, 1.0]);
    let plane = step.add(&format!("PLANE('',#{placement})"));
    let (outline_forward, hole_forward) = match fault {
        CapFault::SameWoundHole | CapFault::BackwardsCircle => (true, true),
        CapFault::BothBoundsReversed => (false, true),
    };
    let outline = step.bound("FACE_OUTER_BOUND", upper_out, outline_forward);
    let hole = step.bound("FACE_BOUND", upper_bore, hole_forward);
    let top = step.face(&[outline, hole], plane, true);
    let faces = [outside_wall, bore_wall, bottom, top];
    let volume = if torus {
        PI * (2.0 * h * RING_OUTER * RING_OUTER - torus_section_integral(-1.0))
    } else {
        PI * 2.0 * h * (RING_OUTER * RING_OUTER - bore_radius * bore_radius)
    };
    (step.file(&order.map(|index| faces[index])), volume)
}

/// Every order of four faces.
fn orders_of_four() -> Vec<[usize; 4]> {
    let mut orders = Vec::new();
    for a in 0..4 {
        for b in (0..4).filter(|&b| b != a) {
            for c in (0..4).filter(|&c| c != a && c != b) {
                orders.push([a, b, c, 6 - a - b - c]);
            }
        }
    }
    orders
}

/// A cap whose hole is wound like its outline never turns a band's rim
/// after the band is built. The cap reverses that circle to repair itself,
/// but a band already built on it took its region from the circle's sense.
///
/// With only the cap's use flipped, the band refuses when the cap comes
/// first (its circles then wind the same way) and the cap refuses when the
/// band comes first: refused in every order. Before, a cylinder bore listed
/// first imported as an invalid solid with no diagnostic. With the circle
/// itself running backwards, a torus band refuses in every order: built
/// after the cap, it refuses a circle the cap reversed, since it takes its
/// region from the circles' senses. A cylinder bore keeps the cap's repair
/// when the cap comes first, and refuses otherwise, as before.
#[test]
fn a_cap_hole_wound_like_its_outline_never_turns_a_band_rim() {
    for torus in [true, false] {
        for order in orders_of_four() {
            let position = |face| order.iter().position(|&index| index == face).unwrap();
            let cap_first = position(3) < position(1);

            let (step, _) = faulty_cap(torus, CapFault::SameWoundHole, order);
            let expected = if cap_first {
                "in opposite directions"
            } else {
                "already bounds a period-winding band"
            };
            let error = refusal(&step);
            assert!(
                matches!(&error, IoError::ParseError { reason } if reason.contains(expected)),
                "torus {torus} {order:?}: {error:?}"
            );

            let (step, volume) = faulty_cap(torus, CapFault::BackwardsCircle, order);
            if cap_first && !torus {
                let diagnostics = assert_imports(&step, [2, 2, 0], volume);
                assert!(diagnostics.is_empty(), "{diagnostics:?}");
            } else {
                let expected = if cap_first {
                    "reversed one of its circles to repair its own winding"
                } else {
                    "in opposite directions"
                };
                let error = refusal(&step);
                assert!(
                    matches!(&error, IoError::ParseError { reason } if reason.contains(expected)),
                    "torus {torus} {order:?}: {error:?}"
                );
            }
        }
    }
}

/// A cap whose two bounds both run the wrong way round still winds its hole
/// against its outline, so it repairs nothing; but each of its circles is
/// then used the same way by the cap and the wall beside it. The solid's
/// band rims are checked once it is built, and the file is refused in every
/// order, beside a torus band or a cylinder band.
#[test]
fn a_cap_with_both_bounds_reversed_is_refused_beside_a_band() {
    for torus in [true, false] {
        for order in orders_of_four() {
            let (step, _) = faulty_cap(torus, CapFault::BothBoundsReversed, order);
            let error = refusal(&step);
            assert!(
                matches!(&error, IoError::UnsupportedEntity { entity }
                    if entity.contains("not once each way")),
                "torus {torus} {order:?}: {error:?}"
            );
        }
    }
}

/// Import reconstructs angular trims from shared Cartesian vertices. The
/// resulting intervals can straddle the branch cut even on a paired seam.
#[test]
fn perforated_horn_keeps_its_moments_through_exchange() {
    use remus_math::context::{FallbackPolicy, OperationContext};
    use remus_math::mat::Mat4;
    use remus_math::vec::{Point3, Vec3};
    use remus_operations::boolean::{BooleanOp, boolean_with_context};
    use remus_operations::measure::mass_properties;
    use remus_operations::primitives::make_cylinder;
    use remus_operations::transform::transform_solid;
    use remus_topology::builder::make_circle_edge;
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let normal = Vec3::new(0., -1., 0.);
    let rim = make_circle_edge(&mut topo, Point3::new(4., 0., 0.), normal, 4., 1e-7).unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal, d: 0. },
    ));
    let horn = remus_operations::revolve::revolve(
        &mut topo,
        face,
        Point3::new(0., 0., 0.),
        Vec3::new(0., 0., 1.),
        2. * PI,
    )
    .unwrap();
    let drill = make_cylinder(&mut topo, 1., 16.).unwrap();
    let pose = Mat4::translation(7., -9., 3.) * Mat4::rotation_x(0.37) * Mat4::rotation_z(0.56);
    transform_solid(&mut topo, horn, &pose).unwrap();
    transform_solid(
        &mut topo,
        drill,
        &(pose
            * Mat4::translation(4., 1., 0.)
            * Mat4::rotation_y(0.31)
            * Mat4::translation(0., 0., -8.)),
    )
    .unwrap();
    for op in [BooleanOp::Fuse, BooleanOp::Cut] {
        let result = boolean_with_context(
            &mut topo,
            op,
            horn,
            drill,
            &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
        )
        .unwrap();
        let before = mass_properties(&topo, result.solid).unwrap();
        let text = write_step(&topo, &[result.solid]).unwrap();
        let mut read = Topology::new();
        let ids = read_step(&text, &mut read).unwrap();
        assert_eq!(ids.len(), 1);
        let after = mass_properties(&read, ids[0]).unwrap();
        assert!(
            (after.mass - before.mass).abs() < 1e-7,
            "{op:?}: {before:?} -> {after:?}"
        );
        assert!((after.center - before.center).length() < 1e-8, "{op:?}");
    }
}
