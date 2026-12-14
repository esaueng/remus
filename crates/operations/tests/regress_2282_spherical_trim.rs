//! #2282: a thin spherical band between two nested circular sections.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_check::properties::face_integrator::{integrate_face_area, is_circular_sphere_band};
use remus_geometry::convert::curve_to_nurbs::{circle_to_nurbs, ellipse_to_nurbs};
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::mat::Mat4;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

#[derive(Clone, Copy, Debug)]
enum Rim {
    Circle,
    CircularEllipse,
    RationalCircle,
    PerturbedCircle(f64),
    EccentricEllipse,
    RationalEllipse,
    AlteredControl,
    DoubleTurn,
    PartialTrim,
}

#[derive(Clone, Copy)]
struct Cut {
    height: f64,
    tilt: f64,
    azimuth: f64,
    seam: f64,
    seam_drop: f64,
    rim: Rim,
}

impl Cut {
    fn new(height: f64, tilt: f64, seam: f64, rim: Rim) -> Self {
        Self {
            height,
            tilt,
            azimuth: 0.0,
            seam,
            seam_drop: 0.0,
            rim,
        }
    }
}

fn direction(mut place: Mat4, x: f64, y: f64, z: f64) -> Vec3 {
    for row in &mut place.0[..3] {
        row[3] = 0.0;
    }
    place.mul_point(Point3::new(x, y, z)) - Point3::new(0.0, 0.0, 0.0)
}

fn circular_band(radius: f64, cuts: [Cut; 2], swap: bool, place: Mat4) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
    let z = direction(place, 0.0, 0.0, 1.0);
    let mut caps = Vec::new();
    let mut rims = Vec::new();
    for (index, cut) in cuts.into_iter().enumerate() {
        let is_upper = index == 1;
        let (sin_tilt, cos_tilt) = cut.tilt.sin_cos();
        let (sin_azimuth, cos_azimuth) = cut.azimuth.sin_cos();
        let axis = direction(
            place,
            sin_tilt * cos_azimuth,
            sin_tilt * sin_azimuth,
            cos_tilt,
        );
        let low_point = direction(
            place,
            cos_tilt * cos_azimuth,
            cos_tilt * sin_azimuth,
            -sin_tilt,
        );
        let radial = ((radius - cut.height) * (radius + cut.height)).sqrt();
        let circle =
            Circle3D::new_with_ref(centre + axis * cut.height, axis, radial, low_point).unwrap();
        let angle = cut.seam;
        let point = circle.evaluate(angle) - z * cut.seam_drop;
        let vertex = topo.add_vertex(Vertex::new(point, (2.0 * cut.seam_drop).max(1e-7)));
        let (curve, domain) = rim_curve(cut.rim, circle, angle);
        let mut edge = Edge::new(vertex, vertex, curve);
        edge.set_trim(Some(domain));
        let edge = topo.add_edge(edge);
        let cap = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, is_upper)], true).unwrap());
        rims.push(
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, !is_upper)], true).unwrap()),
        );
        let normal = if is_upper { axis } else { -axis };
        let offset = if is_upper { cut.height } else { -cut.height };
        caps.push(topo.add_face(Face::new(
            cap,
            vec![],
            FaceSurface::Plane {
                normal,
                d: normal.dot(centre - Point3::new(0.0, 0.0, 0.0)) + offset,
            },
        )));
    }
    let (outer, hole) = if swap {
        (rims[1], rims[0])
    } else {
        (rims[0], rims[1])
    };
    caps.push(topo.add_face(Face::new(
        outer,
        vec![hole],
        FaceSurface::Sphere(SphericalSurface::with_axis(centre, radius, z).unwrap()),
    )));
    let shell = topo.add_shell(Shell::new(caps).unwrap());
    let body = topo.add_solid(Solid::new(shell, vec![]));
    (topo, body)
}

fn rim_curve(rim: Rim, circle: Circle3D, seam: f64) -> (EdgeCurve, (f64, f64)) {
    let domain = (seam, seam + TAU);
    let ellipse = |factor| {
        Ellipse3D::new_with_ref(
            circle.center(),
            circle.normal(),
            circle.radius(),
            circle.radius() * factor,
            circle.u_axis(),
        )
        .unwrap()
    };
    let nurbs = match rim {
        Rim::Circle => return (EdgeCurve::Circle(circle), domain),
        Rim::PerturbedCircle(relative) => {
            let perturbed = Circle3D::new_with_ref(
                circle.center(),
                circle.normal(),
                circle.radius() * (1.0 + relative),
                circle.u_axis(),
            )
            .unwrap();
            return (EdgeCurve::Circle(perturbed), domain);
        }
        Rim::CircularEllipse => return (EdgeCurve::Ellipse(ellipse(1.0)), domain),
        Rim::EccentricEllipse => return (EdgeCurve::Ellipse(ellipse(0.999)), domain),
        Rim::RationalEllipse => ellipse_to_nurbs(&ellipse(0.999), domain.0, domain.1).unwrap(),
        Rim::DoubleTurn => circle_to_nurbs(&circle, seam, seam + 2.0 * TAU).unwrap(),
        Rim::RationalCircle | Rim::AlteredControl | Rim::PartialTrim => {
            circle_to_nurbs(&circle, domain.0, domain.1).unwrap()
        }
    };
    let mut domain = nurbs.domain();
    if matches!(rim, Rim::PartialTrim) {
        domain.1 = f64::midpoint(domain.0, domain.1);
    }
    let nurbs = if matches!(rim, Rim::AlteredControl) {
        let mut controls = nurbs.control_points().to_vec();
        controls[1] = controls[1] + circle.u_axis() * (1e-4 * circle.radius());
        NurbsCurve::new(
            nurbs.degree(),
            nurbs.knots().to_vec(),
            controls,
            nurbs.weights().to_vec(),
        )
        .unwrap()
    } else {
        nurbs
    };
    (EdgeCurve::NurbsCurve(nurbs), domain)
}

/// A difference of nested spherical caps, independent of tilt and seam.
/// Factor the height difference out of the cubic cap-volume difference.
fn band_volume(radius: f64, lower: f64, upper: f64) -> f64 {
    PI * (upper - lower) * (radius * radius - (upper * upper + upper * lower + lower * lower) / 3.0)
}

#[test]
fn spherical_trim_contributes_once_to_volume_and_mass() {
    use Rim::{Circle, CircularEllipse, RationalCircle};

    let mut failures = Vec::new();
    for (name, lower, lower_tilt, upper, upper_tilt, drop, rim) in [
        ("shallow tilt", 2.999_995, 0.0, 3.0, 4e-7, 0.0, Circle),
        ("latitudes", 2.999_995, 0.0, 3.0, 0.0, 0.0, Circle),
        ("tilted outer rim", 2.0, 0.04, 3.0, 4e-7, 0.0, Circle),
        (
            "tilted outer and flat inner",
            2.0,
            0.04,
            3.0,
            0.0,
            0.0,
            Circle,
        ),
        ("tilted rims", 2.0, 0.04, 3.0, 0.08, 0.0, Circle),
        ("near equator", 0.0, 0.0, 0.003, 5.05e-7, 0.0, Circle),
        (
            "off-curve seam vertex",
            0.0,
            0.0,
            0.003,
            5.05e-7,
            8e-5,
            Circle,
        ),
        ("latitude ellipse", 2.6, 0.0, 3.0, 0.0, 0.0, CircularEllipse),
        (
            "tilted sampled outer",
            2.0,
            4e-8,
            3.0,
            0.0,
            0.0,
            CircularEllipse,
        ),
        (
            "latitude rational spline",
            2.6,
            0.0,
            3.0,
            0.0,
            0.0,
            RationalCircle,
        ),
    ] {
        for scale in [1e-3_f64, 1.0, 1e3] {
            let places = [
                Mat4::identity(),
                Mat4::translation(-16.0 * scale, 39.0 * scale, 7.0 * scale),
                Mat4::translation(-1e3 * scale, 250.0 * scale, 700.0 * scale)
                    * Mat4::rotation_z(0.3)
                    * Mat4::rotation_x(0.7),
            ];
            let expected = band_volume(6.0, lower, upper) * scale.powi(3);
            for (placement, place) in places.into_iter().enumerate() {
                for seam in [0.0, PI / 16.0, PI] {
                    let lower = Cut::new(lower * scale, lower_tilt, 0.4, Rim::Circle);
                    let mut upper = Cut::new(upper * scale, upper_tilt, seam, rim);
                    upper.seam_drop = drop * scale;
                    let (topo, body) = circular_band(6.0 * scale, [lower, upper], false, place);
                    let volume = solid_volume(&topo, body, 1e-4 * scale);
                    let mass = mass_properties(&topo, body).map(|props| props.mass);
                    let (Ok(volume), Ok(mass)) = (&volume, &mass) else {
                        failures.push(format!("{name}, scale {scale:e}, placement {placement}, seam {seam}: volume {volume:?}, mass {mass:?}"));
                        continue;
                    };
                    if ![volume, mass]
                        .iter()
                        .all(|&&value| (value - expected).abs() <= 1e-6 * expected)
                    {
                        failures.push(format!(
                            "{name}, scale {scale:e}, placement {placement}, seam {seam}: \
                             volume {volume:e}, mass {mass:e}, expected {expected:e}"
                        ));
                    }
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} cases failed:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn oblique_band_reads_equivalent_rims_in_either_wire_order() {
    use Rim::{Circle, CircularEllipse, PerturbedCircle, RationalCircle};

    let shallow = [(2.999_995, 0.0, 0.0), (3.0, 4e-7, 0.0)];
    let tilted = [(2.0, 0.04, 0.0), (3.0, 0.08, 1.0)];
    let perturbed = PerturbedCircle(1e-12);
    for (planes, rims) in [
        (shallow, [Circle, RationalCircle]),
        (shallow, [Circle, CircularEllipse]),
        (shallow, [RationalCircle, RationalCircle]),
        (
            [(2.999_995, 4e-7, 1.0), (3.0, 0.0, 0.0)],
            [RationalCircle, RationalCircle],
        ),
        (
            [(2.999_995, 4e-7, 1.0), (3.0, 4e-7, 2.0)],
            [RationalCircle, CircularEllipse],
        ),
        (tilted, [RationalCircle, RationalCircle]),
        (tilted, [Circle, CircularEllipse]),
        (shallow, [perturbed, perturbed]),
        (shallow, [Circle, perturbed]),
        (tilted, [perturbed, perturbed]),
    ] {
        for scale in [1e-3_f64, 1.0, 1e3] {
            let expected = band_volume(6.0, planes[0].0, planes[1].0) * scale.powi(3);
            let places = [
                Mat4::identity(),
                Mat4::translation(-16.0 * scale, 39.0 * scale, 7.0 * scale),
                Mat4::translation(-1e3 * scale, 250.0 * scale, 700.0 * scale)
                    * Mat4::rotation_z(0.3)
                    * Mat4::rotation_x(0.7),
            ];
            for (placement, place) in places.into_iter().enumerate() {
                for seams in [
                    [0.4, 0.0],
                    [0.4, PI / 16.0],
                    [0.4, PI],
                    [2.5, 0.1],
                    [0.0, 4.0],
                ] {
                    let cuts = std::array::from_fn(|i| {
                        let (height, tilt, azimuth) = planes[i];
                        let mut cut = Cut::new(height * scale, tilt, seams[i], rims[i]);
                        cut.azimuth = azimuth;
                        cut
                    });
                    for swap in [false, true] {
                        let (topo, body) = circular_band(6.0 * scale, cuts, swap, place);
                        let volume = solid_volume(&topo, body, 1e-4 * scale);
                        let mass = mass_properties(&topo, body).map(|props| props.mass);
                        assert!(
                            [&volume, &mass].into_iter().all(|reading| reading
                                .as_ref()
                                .is_ok_and(|v| (v - expected).abs() <= 1e-6 * expected)),
                            "{rims:?} {planes:?}, scale {scale:e}, placement {placement}, seams {seams:?}, swapped {swap}: volume {volume:?}, mass {mass:?}, expected {expected:e}"
                        );
                    }
                }
            }
        }
    }
}

fn sphere_side(topo: &Topology, body: SolidId) -> remus_topology::face::FaceId {
    solid_faces(topo, body)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Sphere(_)))
        .unwrap()
}

#[test]
fn exact_rims_keep_very_thin_bands_in_both_wire_orders() {
    for (height, spacing, tilt) in [(3.0, 3e-10, 3e-11), (5.9, 1e-8, 1e-10)] {
        for scale in [1e-3, 1.0, 1e3] {
            let radius = 6.0 * scale;
            let low = (height - spacing) * scale;
            let high = height * scale;
            let expected_volume = band_volume(radius, low, high);
            let expected_area = TAU * radius * (high - low);
            for swapped in [false, true] {
                for seams in [
                    [0.4, 0.0],
                    [0.4, PI / 16.0],
                    [0.4, PI],
                    [2.5, 0.1],
                    [0.0, 4.0],
                ] {
                    let cuts = [
                        Cut::new(low, 0.0, seams[0], Rim::Circle),
                        Cut::new(high, tilt, seams[1], Rim::Circle),
                    ];
                    let (topo, body) = circular_band(radius, cuts, swapped, Mat4::identity());
                    let side = sphere_side(&topo, body);
                    let case = format!(
                        "height {height}, scale {scale}, swapped {swapped}, seams {seams:?}"
                    );
                    assert!(
                        is_circular_sphere_band(&topo, side).unwrap(),
                        "{case}: rejected band"
                    );
                    let area = integrate_face_area(&topo, side, 5).unwrap();
                    assert!(
                        (area - expected_area).abs() <= 1e-6 * expected_area,
                        "{case}: area {area:e}, expected {expected_area:e}"
                    );
                    let volume = solid_volume(&topo, body, 1e-4 * scale).unwrap();
                    let mass = mass_properties(&topo, body).unwrap().mass;
                    let error = (volume - expected_volume)
                        .abs()
                        .max((mass - expected_volume).abs());
                    assert!(
                        error <= 1e-6 * expected_volume,
                        "{case}: volume {volume:e}, mass {mass:e}, expected {expected_volume:e}, relative error {:e}",
                        error / expected_volume
                    );
                }
            }
        }
    }
}

#[test]
fn circular_band_route_requires_roundness_one_turn_and_small_disk_defect() {
    for (lower, lower_tilt, upper_tilt, rim) in [
        (2.0, 0.04, 0.08, Rim::EccentricEllipse),
        (2.0, 0.04, 0.08, Rim::RationalEllipse),
        (2.0, 0.04, 0.08, Rim::AlteredControl),
        (2.0, 0.04, 0.08, Rim::DoubleTurn),
        (2.0, 0.04, 0.08, Rim::PartialTrim),
        (2.0, 0.04, 0.08, Rim::PerturbedCircle(1e-8)),
        // The same tolerated radius error as the passing shallow case
        // removes too much of this thinner band's disk-area budget.
        (2.999_999_95, 0.0, 4e-9, Rim::PerturbedCircle(1e-12)),
        (3.0 - 3e-10, 0.0, 3e-11, Rim::PerturbedCircle(1e-14)),
    ] {
        let cuts = [
            Cut::new(lower, lower_tilt, 0.4, Rim::Circle),
            Cut::new(3.0, upper_tilt, PI, rim),
        ];
        let (topo, body) = circular_band(6.0, cuts, false, Mat4::identity());
        let side = sphere_side(&topo, body);
        assert!(
            !is_circular_sphere_band(&topo, side).unwrap(),
            "{rim:?} qualified"
        );
    }
}

/// Raw moments from integrating planar disks of radius sqrt(R² − z²)
/// along the cap's axis, independently of the spherical boundary flux.
fn cap_moments(radius: f64, cut: f64, axis: Vec3) -> (Vec3, [[f64; 3]; 3]) {
    let r2 = radius * radius;
    let c2 = cut * cut;
    let cubic = (radius.powi(3) - cut.powi(3)) / 3.0;
    let quintic = (radius.powi(5) - cut.powi(5)) / 5.0;
    let first = axis * (PI * (r2 - c2).powi(2) / 4.0);
    let axial = PI * (r2 * cubic - quintic);
    let transverse = PI * (r2 * r2 * (radius - cut) - 2.0 * r2 * cubic + quintic) / 4.0;
    let second = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (axial - transverse) * axis.0[i] * axis.0[j] + if i == j { transverse } else { 0.0 }
        })
    });
    (first, second)
}

#[test]
fn shallow_tilt_preserves_centroid_and_inertia() {
    let radius = 6.0;
    let cuts = [(2.999_995, 0.0), (3.0, 4e-7_f64)];
    let place =
        Mat4::translation(-1e3, 250.0, 700.0) * Mat4::rotation_z(0.3) * Mat4::rotation_x(0.7);
    let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
    let [(outer_first, outer_second), (inner_first, inner_second)] = cuts.map(|(height, tilt)| {
        cap_moments(
            radius,
            height,
            direction(place, tilt.sin(), 0.0, tilt.cos()),
        )
    });
    let mass = band_volume(radius, cuts[0].0, cuts[1].0);
    let centroid = (outer_first - inner_first) * mass.recip();
    let centered = |i: usize, j: usize| {
        outer_second[i][j] - inner_second[i][j] - mass * centroid.0[i] * centroid.0[j]
    };
    let trace = centered(0, 0) + centered(1, 1) + centered(2, 2);

    for (rims, seam, swap) in [
        ([Rim::Circle; 2], 0.0, false),
        ([Rim::Circle; 2], PI / 16.0, false),
        ([Rim::Circle; 2], PI, false),
        ([Rim::RationalCircle, Rim::CircularEllipse], PI, false),
        ([Rim::RationalCircle, Rim::CircularEllipse], PI, true),
        ([Rim::PerturbedCircle(1e-12); 2], PI, false),
    ] {
        let rims = [
            Cut::new(cuts[0].0, cuts[0].1, 0.4, rims[0]),
            Cut::new(cuts[1].0, cuts[1].1, seam, rims[1]),
        ];
        let (topo, body) = circular_band(radius, rims, swap, place);
        let props = mass_properties(&topo, body).unwrap();
        let centroid_error = (props.center - (centre + centroid)).length();
        assert!(
            centroid_error <= 1e-6 * radius,
            "seam {seam}: centroid error {centroid_error:e}"
        );
        for (i, row) in props.matrix_of_inertia().iter().enumerate() {
            for (j, &entry) in row.iter().enumerate() {
                let expected = if i == j { trace } else { 0.0 } - centered(i, j);
                assert!(
                    (entry - expected).abs() <= 1e-6 * trace,
                    "seam {seam}: inertia ({i}, {j}) {entry:e}, expected {expected:e}"
                );
            }
        }
    }
}
