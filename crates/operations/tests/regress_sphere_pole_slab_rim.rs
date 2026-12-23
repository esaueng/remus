//! A slab whose near face cuts a ball along a circle through the ball's
//! chart pole. At a 45° tilt that circle also touches the equator between
//! the ball's two hemisphere faces from inside one of them.
//!
//! The fused hemisphere's hole was wound like its rim (the chart that orients
//! it folds at the pole), and the slab face's hole was then rewound to agree
//! with it. Both the fused and the cut hemisphere were measured on a sampled
//! longitude chart instead of their two circles, 0.19 too large in volume.
//! Where the touching point is an equator vertex the hole's circle is
//! spliced into the hemisphere's outer wire, and that face was measured 0.21
//! too small.
//!
//! The intersection is a lens of one planar disc and one spherical cap,
//! each bounded by a closed circle on a single vertex. Its rim and cap
//! have measurable extent even though its vertex box is a point.
#![allow(clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_4, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_check::validate::check_face_inner_wire_orientation;
use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    vec::{Point3, Vec3},
};
use remus_operations::{
    OperationsError,
    boolean::{BooleanOp, BooleanQuality, boolean_with_context},
    measure::{face_area, mass_properties, solid_volume},
    primitives::{make_box, make_sphere},
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{Topology, explorer::solid_faces, face::FaceSurface, solid::SolidId};

const RADIUS: f64 = 10.0;
const SIDE: f64 = 24.0;
const THICKNESS: f64 = 5.0;

/// Placement, tilt, theta and spin indices of one case.
type Case = (usize, usize, usize, usize);

/// The exact-only refusals today (each also refused before the fix), by
/// placement, tilt, theta and spin index: mostly a rim through an equator
/// vertex (spin 0 at 45°), more at the far placement.
const REFUSED: [(Case, &[BooleanOp]); 12] = {
    use BooleanOp::{Cut, Fuse, Intersect};
    [
        ((0, 0, 0, 0), &[Fuse, Cut, Intersect]),
        ((0, 0, 1, 0), &[Fuse, Cut, Intersect]),
        ((1, 0, 0, 0), &[Intersect]),
        ((1, 0, 1, 0), &[Fuse, Cut, Intersect]),
        ((2, 0, 0, 0), &[Fuse, Cut, Intersect]),
        ((2, 0, 0, 1), &[Fuse, Cut, Intersect]),
        ((2, 0, 1, 0), &[Fuse, Cut, Intersect]),
        ((2, 0, 1, 2), &[Fuse, Cut, Intersect]),
        ((2, 1, 1, 2), &[Cut]),
        ((2, 2, 0, 0), &[Cut]),
        ((2, 2, 0, 1), &[Cut, Intersect]),
        ((2, 2, 0, 2), &[Cut, Intersect]),
    ]
};

/// The exact-only refusals today of the slab less the ball, the cap then a
/// reversed sphere face: the rim through an equator vertex wherever all
/// three ball-first operations refuse it.
const DENT_REFUSED: [(Case, &[BooleanOp]); 8] = [
    ((0, 0, 0, 0), &[BooleanOp::Cut]),
    ((0, 0, 1, 0), &[BooleanOp::Cut]),
    ((1, 0, 0, 0), &[BooleanOp::Cut]),
    ((1, 0, 1, 0), &[BooleanOp::Cut]),
    ((2, 0, 0, 0), &[BooleanOp::Cut]),
    ((2, 0, 0, 1), &[BooleanOp::Cut]),
    ((2, 0, 1, 0), &[BooleanOp::Cut]),
    ((2, 0, 1, 2), &[BooleanOp::Cut]),
];

/// The exact result, or `None` for a refusal `refused` lists for `case`,
/// which must leave both operands as they were.
fn exact(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    case: Case,
    refused: &[(Case, &[BooleanOp])],
) -> Option<SolidId> {
    let before = [a, b].map(|s| mass_properties(topo, s).unwrap().mass);
    let result = match boolean_with_context(
        topo,
        op,
        a,
        b,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    ) {
        Ok(result) => result,
        Err(e) => {
            assert!(
                matches!(e, OperationsError::ExactOnlyUnattainable { .. })
                    && refused
                        .iter()
                        .any(|(listed, ops)| *listed == case && ops.contains(&op)),
                "{op:?} {case:?}: {e:?}"
            );
            for (solid, volume) in [a, b].into_iter().zip(before) {
                assert!(validate_solid(topo, solid).unwrap().is_valid());
                assert_eq!(
                    mass_properties(topo, solid).unwrap().mass.to_bits(),
                    volume.to_bits()
                );
            }
            return None;
        }
    };
    assert!(matches!(result.quality, BooleanQuality::Exact));
    // No warning either: Euler characteristic, normals and the rest.
    let report = validate_solid(topo, result.solid).unwrap();
    assert!(report.issues.is_empty(), "{op:?}: {:?}", report.issues);
    for face in solid_faces(topo, result.solid).unwrap() {
        let issues = check_face_inner_wire_orientation(topo, face).unwrap();
        assert!(issues.is_empty(), "{op:?}: {issues:?}");
    }
    Some(result.solid)
}

fn direction(m: Mat4, v: Vec3) -> Vec3 {
    m.mul_point(Point3::new(v.x(), v.y(), v.z())) - m.mul_point(Point3::new(0.0, 0.0, 0.0))
}

/// Volume and first moment `∫ p dV`.
struct Mass {
    volume: f64,
    moment: Vec3,
}

impl Mass {
    fn at(volume: f64, centre: Point3) -> Self {
        Self {
            volume,
            moment: (centre - Point3::new(0.0, 0.0, 0.0)) * volume,
        }
    }

    fn combine(parts: &[(f64, &Self)]) -> Self {
        parts.iter().fold(
            Self {
                volume: 0.0,
                moment: Vec3::new(0.0, 0.0, 0.0),
            },
            |sum, (sign, part)| Self {
                volume: sum.volume + sign * part.volume,
                moment: sum.moment + part.moment * *sign,
            },
        )
    }
}

/// The closed-form volume, first moment and spherical area of `solid`.
fn check_mass(topo: &Topology, solid: SolidId, expected: &Mass, sphere_area: f64, label: &str) {
    let area: f64 = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Sphere(_)))
        .map(|f| face_area(topo, f, 0.01).unwrap())
        .sum();
    assert!(
        (area - sphere_area).abs() < 1e-9 * sphere_area,
        "{label}: spherical area {area} vs {sphere_area}"
    );
    let volume = solid_volume(topo, solid, 0.01).unwrap();
    let allowed = 1e-9 * expected.volume;
    assert!(
        (volume - expected.volume).abs() < allowed,
        "{label}: solid_volume {volume} vs {}",
        expected.volume
    );
    let props = mass_properties(topo, solid).unwrap();
    let moment = (props.center - Point3::new(0.0, 0.0, 0.0)) * props.mass;
    assert!(
        (props.mass - expected.volume).abs() < 1e-9 * expected.volume,
        "{label}: volume {} vs {}",
        props.mass,
        expected.volume
    );
    assert!(
        (moment - expected.moment).length() < 1e-9 * expected.volume * RADIUS,
        "{label}: first moment {moment:?} vs {:?}",
        expected.moment
    );
}

/// The ball, spun about its own axis, and a slab whose near face lies
/// `height` from the ball's centre along an axis `theta` from its pole,
/// both placed by `place`.
fn scene(place: Mat4, spin: f64, theta: f64, height: f64) -> (Topology, SolidId, SolidId) {
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, RADIUS, 16).unwrap();
    let slab = make_box(&mut topo, SIDE, SIDE, THICKNESS).unwrap();
    transform_solid(&mut topo, ball, &(place * Mat4::rotation_z(spin))).unwrap();
    transform_solid(
        &mut topo,
        slab,
        &(place * Mat4::rotation_y(theta) * Mat4::translation(-0.5 * SIDE, -0.5 * SIDE, height)),
    )
    .unwrap();
    (topo, ball, slab)
}

fn placements() -> [Mat4; 3] {
    [
        Mat4::identity(),
        Mat4::translation(3.0, -2.0, 5.0) * Mat4::rotation_x(0.43) * Mat4::rotation_y(0.23),
        Mat4::translation(-2.1e3, 1.7e3, 0.9e3)
            * Mat4::rotation_z(1.1)
            * Mat4::rotation_x(-0.8)
            * Mat4::rotation_y(2.6),
    ]
}

#[test]
fn slab_rim_through_a_pole_and_onto_the_equator_keeps_holes_and_mass() {
    // `tilt` 45° touches the equator; the shallower tilt keeps the rim inside
    // one hemisphere and the steeper one crosses into the other.
    for (ti, tilt) in [FRAC_PI_4, 0.8_f64.acos(), 0.9].into_iter().enumerate() {
        let cap_angle = tilt.min(FRAC_PI_4);
        let height = RADIUS * cap_angle.cos();
        let cap = RADIUS - height;
        let cap_volume = PI * cap * cap * (3.0 * RADIUS - cap) / 3.0;
        let cap_offset = 3.0 * (2.0 * RADIUS - cap).powi(2) / (4.0 * (3.0 * RADIUS - cap));
        let cap_area = 2.0 * PI * RADIUS * cap;
        let ball_area = 4.0 * PI * RADIUS * RADIUS;
        for (pi, place) in placements().into_iter().enumerate() {
            for (hi, theta) in [tilt, PI - tilt].into_iter().enumerate() {
                for (si, spin) in [0.0, 0.7, 2.3].into_iter().enumerate() {
                    let case = (pi, ti, hi, si);
                    let label = format!("{case:?} tilt {tilt} theta {theta} spin {spin}");
                    let normal =
                        direction(place * Mat4::rotation_y(theta), Vec3::new(0.0, 0.0, 1.0));
                    let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
                    let ball = Mass::at(4.0 / 3.0 * PI * RADIUS.powi(3), centre);
                    let slab = Mass::at(
                        SIDE * SIDE * THICKNESS,
                        centre + normal * (height + 0.5 * THICKNESS),
                    );
                    let lens = Mass::at(cap_volume, centre + normal * cap_offset);

                    let (mut topo, a, b) = scene(place, spin, theta, height);
                    if let Some(union) = exact(&mut topo, BooleanOp::Fuse, a, b, case, &REFUSED) {
                        check_mass(
                            &topo,
                            union,
                            &Mass::combine(&[(1.0, &ball), (1.0, &slab), (-1.0, &lens)]),
                            ball_area - cap_area,
                            &format!("{label} union"),
                        );
                    }

                    let (mut topo, a, b) = scene(place, spin, theta, height);
                    if let Some(cut) = exact(&mut topo, BooleanOp::Cut, a, b, case, &REFUSED) {
                        check_mass(
                            &topo,
                            cut,
                            &Mass::combine(&[(1.0, &ball), (-1.0, &lens)]),
                            ball_area - cap_area,
                            &format!("{label} cut"),
                        );
                        let probes = [
                            (centre, PointClassification::Inside),
                            (
                                centre + normal * (height - 0.2),
                                PointClassification::Inside,
                            ),
                            (
                                centre + normal * (height + 0.2),
                                PointClassification::Outside,
                            ),
                        ];
                        for (point, expected) in probes {
                            assert_eq!(
                                classify_point(&topo, cut, point, &ClassifyOptions::default())
                                    .unwrap(),
                                expected,
                                "{label} cut at {point:?}"
                            );
                        }
                    }

                    let (mut topo, a, b) = scene(place, spin, theta, height);
                    if let Some(common) =
                        exact(&mut topo, BooleanOp::Intersect, a, b, case, &REFUSED)
                    {
                        check_mass(
                            &topo,
                            common,
                            &lens,
                            cap_area,
                            &format!("{label} intersection"),
                        );
                    }

                    // The other way round the cap is a reversed sphere face.
                    let (mut topo, a, b) = scene(place, spin, theta, height);
                    if let Some(dent) = exact(&mut topo, BooleanOp::Cut, b, a, case, &DENT_REFUSED)
                    {
                        check_mass(
                            &topo,
                            dent,
                            &Mass::combine(&[(1.0, &slab), (-1.0, &lens)]),
                            cap_area,
                            &format!("{label} dent"),
                        );
                    }
                }
            }
        }
    }
}

/// A cut away from both the pole and the equator still has just one
/// seam vertex. Its volume must be independent of the tessellation.
#[test]
fn oblique_single_rim_cap_uses_its_geometric_extent() {
    let height = RADIUS * FRAC_PI_4.cos();
    let h = RADIUS - height;
    let expected = PI * h * h * (RADIUS - h / 3.0);
    let (mut topo, a, b) = scene(Mat4::identity(), 0.7, 0.3, height);
    let solid = exact(&mut topo, BooleanOp::Intersect, a, b, (0, 0, 0, 0), &[]).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    assert_eq!(faces.len(), 2);
    let edges = faces
        .iter()
        .map(|f| {
            let wire = topo.wire(topo.face(*f).unwrap().outer_wire()).unwrap();
            assert_eq!(wire.edges().len(), 1);
            wire.edges()[0].edge()
        })
        .collect::<Vec<_>>();
    assert_eq!(edges[0], edges[1]);
    assert!(topo.edge(edges[0]).unwrap().is_closed());
    for deflection in [0.1, 0.01] {
        let actual = solid_volume(&topo, solid, deflection).unwrap();
        assert!(
            (actual - expected).abs() < 1e-9 * expected,
            "{actual} vs {expected}"
        );
    }
}
