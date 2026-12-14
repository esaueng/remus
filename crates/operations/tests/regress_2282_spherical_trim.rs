//! #2282: a thin spherical band between two nested circular sections.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_geometry::convert::curve_to_nurbs::circle_to_nurbs;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::mat::Mat4;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

#[derive(Clone, Copy)]
enum Rim {
    Circle,
    CircularEllipse,
    RationalCircle,
}

fn direction(mut place: Mat4, x: f64, y: f64, z: f64) -> Vec3 {
    for row in &mut place.0[..3] {
        row[3] = 0.0;
    }
    place.mul_point(Point3::new(x, y, z)) - Point3::new(0.0, 0.0, 0.0)
}

fn circular_band(
    radius: f64,
    cuts: [(f64, f64); 2],
    seam: f64,
    seam_drop: f64,
    upper_rim: Rim,
    place: Mat4,
) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
    let z = direction(place, 0.0, 0.0, 1.0);
    let [lower, upper] = cuts.map(|(height, tilt)| {
        let axis = direction(place, tilt.sin(), 0.0, tilt.cos());
        let low_point = direction(place, tilt.cos(), 0.0, -tilt.sin());
        let circle = Circle3D::new_with_ref(
            centre + axis * height,
            axis,
            ((radius - height) * (radius + height)).sqrt(),
            low_point,
        )
        .unwrap();
        (height, axis, circle)
    });
    let mut caps = Vec::new();
    let mut rims = Vec::new();
    for (is_upper, (height, axis, circle)) in [(false, lower), (true, upper)] {
        let (angle, drop) = if is_upper {
            (seam, seam_drop)
        } else {
            (0.4, 0.0)
        };
        let point = circle.evaluate(angle) - z * drop;
        let vertex = topo.add_vertex(Vertex::new(point, (2.0 * drop).max(1e-7)));
        let rim = if is_upper { upper_rim } else { Rim::Circle };
        let (curve, domain) = match rim {
            Rim::Circle => (EdgeCurve::Circle(circle), (angle, angle + TAU)),
            Rim::CircularEllipse => (
                EdgeCurve::Ellipse(
                    Ellipse3D::new_with_ref(
                        circle.center(),
                        circle.normal(),
                        circle.radius(),
                        circle.radius(),
                        circle.u_axis(),
                    )
                    .unwrap(),
                ),
                (angle, angle + TAU),
            ),
            Rim::RationalCircle => {
                let nurbs = circle_to_nurbs(&circle, angle, angle + TAU).unwrap();
                let domain = nurbs.domain();
                (EdgeCurve::NurbsCurve(nurbs), domain)
            }
        };
        let mut edge = Edge::new(vertex, vertex, curve);
        edge.set_trim(Some(domain));
        let edge = topo.add_edge(edge);
        let cap = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, is_upper)], true).unwrap());
        rims.push(
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, !is_upper)], true).unwrap()),
        );
        let normal = if is_upper { axis } else { -axis };
        let offset = if is_upper { height } else { -height };
        caps.push(topo.add_face(Face::new(
            cap,
            vec![],
            FaceSurface::Plane {
                normal,
                d: normal.dot(centre - Point3::new(0.0, 0.0, 0.0)) + offset,
            },
        )));
    }
    caps.push(topo.add_face(Face::new(
        rims[0],
        vec![rims[1]],
        FaceSurface::Sphere(SphericalSurface::with_axis(centre, radius, z).unwrap()),
    )));
    let shell = topo.add_shell(Shell::new(caps).unwrap());
    let body = topo.add_solid(Solid::new(shell, vec![]));
    (topo, body)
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
                    let (topo, body) = circular_band(
                        6.0 * scale,
                        [(lower * scale, lower_tilt), (upper * scale, upper_tilt)],
                        seam,
                        drop * scale,
                        rim,
                        place,
                    );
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

    for seam in [0.0, PI / 16.0, PI] {
        let (topo, body) = circular_band(radius, cuts, seam, 0.0, Rim::Circle, place);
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
