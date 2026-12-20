//! A cylinder band stored as two rings (its outer wire one whole rim circle,
//! its inner wire the other, no seam) on a carrier whose axis is not a
//! coordinate axis, measured against closed forms.
//!
//! The rim circle lies square to the axis, so every point on it has one `v`
//! on the carrier; projected, its samples come back only within a few units
//! in the last place of that `v`. That spread read as a `v` extent, so the
//! outline bounded a band of zero height instead of falling back to the
//! face's whole boundary extent: the adaptive rule refused
//! `invalid adaptive parameter domain` and the fixed rule read the band as
//! nothing. NIST FTC 07 (`nist_ftc_07_asme1_rd.stp`) has four such bores, on
//! an axis tilted 1° about `x`, their carriers' origins about 400 along it;
//! `mass_properties` refused and `solid_volume` read it 384 high.
//!
//! The expectations are closed forms: a solid cylinder of radius `r` and
//! length `L` has volume `π r² L` and its centroid midway along the axis; a
//! full-turn band has area `2π r L`, and its volume term `⅓ ∫ (P − R)·n dA`
//! is `±⅔ π r² L` about any reference (the axial offset of `R` integrates to
//! zero round a whole turn).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_check::properties::face_integrator::integrate_face_with_options;
use remus_check::properties::{PropertiesOptions, solid_properties, solid_volume};
use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

/// The order `mass_properties` integrates with.
fn order_8() -> PropertiesOptions {
    PropertiesOptions {
        gauss_order: 8,
        ..Default::default()
    }
}

/// A unit axis tilted `degrees` from `−z` towards `−y`, written as NIST FTC
/// 07 writes its 1° bores, then turned `twist` about `z`.
fn axis(degrees: f64, twist: f64) -> Vec3 {
    let (s, c) = degrees.to_radians().sin_cos();
    let (st, ct) = twist.to_radians().sin_cos();
    Vec3::new(s * st, -s * ct, -c)
}

/// One whole circle as a closed edge on its own vertex.
fn ring(topo: &mut Topology, center: Point3, normal: Vec3, radius: f64, start: f64) -> EdgeId {
    let circle = Circle3D::new(center, normal, radius).unwrap();
    let vertex = topo.add_vertex(Vertex::new(circle.evaluate(start), 1e-7));
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
    edge.set_trim(Some((start, start + TAU)));
    topo.add_edge(edge)
}

fn wire(topo: &mut Topology, edge: EdgeId, forward: bool) -> WireId {
    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
}

/// The two disc caps of a cylinder from `base` to `top` along `a`.
fn caps(
    topo: &mut Topology,
    base: Point3,
    top: Point3,
    a: Vec3,
    bottom_rim: EdgeId,
    top_rim: EdgeId,
) -> (FaceId, FaceId) {
    let plane = |p: Point3, normal: Vec3| FaceSurface::Plane {
        normal,
        d: normal.dot(Vec3::new(p.x(), p.y(), p.z())),
    };
    let bottom = wire(topo, bottom_rim, false);
    let bottom = topo.add_face(Face::new(bottom, vec![], plane(base, -a)));
    let cap = wire(topo, top_rim, true);
    let cap = topo.add_face(Face::new(cap, vec![], plane(top, a)));
    (bottom, cap)
}

/// A solid cylinder from `base` along `a` for `length`, its wall a two-ring
/// band (bottom rim outer, top rim inner) on a carrier whose origin lies
/// `offset` behind `base` along the axis.
fn tilted_cylinder(
    base: Point3,
    a: Vec3,
    radius: f64,
    length: f64,
    offset: f64,
) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let top = base + a * length;
    let bottom_rim = ring(&mut topo, base, a, radius, 0.0);
    let top_rim = ring(&mut topo, top, a, radius, 0.0);
    let carrier = CylindricalSurface::new(base - a * offset, a, radius).unwrap();
    let (outer, inner) = (
        wire(&mut topo, bottom_rim, true),
        wire(&mut topo, top_rim, false),
    );
    let wall = topo.add_face(Face::new(
        outer,
        vec![inner],
        FaceSurface::Cylinder(carrier),
    ));
    let (bottom, cap) = caps(&mut topo, base, top, a, bottom_rim, top_rim);
    let shell = topo.add_shell(Shell::new(vec![wall, bottom, cap]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (topo, solid, wall)
}

fn distance(p: Point3, q: Point3) -> f64 {
    Vec3::new(p.x() - q.x(), p.y() - q.y(), p.z() - q.z()).length()
}

fn close(got: f64, want: f64, rel: f64) -> bool {
    (got - want).abs() <= rel * want.abs()
}

/// Tilts that put the rim's samples off one `v` by rounding, carriers whose
/// origin lies on the face or far behind it, at three sizes: the closed-form
/// volume and wall area, and the closed-form centroid once refined (the
/// default estimator's tolerance is relative to the face's magnitude, which a
/// carrier origin far along the axis inflates, seamed walls alike).
#[test]
fn tilted_two_ring_cylinder_measures_its_closed_form() {
    let mut checked = 0;
    for degrees in [1.0, 7.0, 33.0, 60.0, 89.0] {
        for twist in [0.0, 25.0] {
            for offset in [0.0, 37.0, 406.4, 1.0e4] {
                for scale in [1e-2, 1.0, 1e2] {
                    let a = axis(degrees, twist);
                    let base = Point3::new(-71.12 * scale, -38.708 * scale, -107.274 * scale);
                    let (radius, length) = (2.1971 * scale, 9.53 * scale);
                    let (topo, solid, wall) =
                        tilted_cylinder(base, a, radius, length, offset * scale);
                    let case = format!("{degrees}° twist {twist}° offset {offset} scale {scale}");
                    let volume = PI * radius * radius * length;
                    let props = solid_properties(&topo, solid, &order_8())
                        .unwrap_or_else(|e| panic!("{case}: {e}"));
                    assert!(
                        close(props.mass, volume, 1e-9),
                        "{case}: {} vs {volume}",
                        props.mass
                    );
                    let fixed = solid_volume(&topo, solid, &PropertiesOptions::default()).unwrap();
                    assert!(
                        close(fixed, volume, 1e-9),
                        "{case}: fixed rule {fixed} vs {volume}"
                    );
                    let band = integrate_face_with_options(&topo, wall, &order_8()).unwrap();
                    let area = TAU * radius * length;
                    assert!(
                        close(band.area, area, 1e-9),
                        "{case}: area {} vs {area}",
                        band.area
                    );
                    let refined = PropertiesOptions {
                        adaptive_eps: 1e-10,
                        ..order_8()
                    };
                    let refined = solid_properties(&topo, solid, &refined).unwrap();
                    let mid = base + a * (length / 2.0);
                    assert!(
                        close(refined.mass, volume, 1e-12),
                        "{case}: refined {}",
                        refined.mass
                    );
                    assert!(
                        distance(refined.center, mid) <= 1e-12 * length,
                        "{case}: refined centroid {:?} vs {mid:?}",
                        refined.center
                    );
                    checked += 1;
                }
            }
        }
    }
    assert_eq!(checked, 120);
}

/// One of NIST FTC 07's bores as the STEP reader stores it: a reversed band
/// on a carrier 1° off `−z` whose origin lies 406.4 behind the upper rim,
/// that rim the outer wire running against the carrier's `u`, the lower rim
/// the inner wire starting half a turn round.
#[test]
fn nist_ftc_07_bore_band_reads_its_closed_form() {
    let a = Vec3::new(0.0, -0.017_452_406_437_284_004, -0.999_847_695_156_391_3);
    let radius = 2.1971;
    let carrier = CylindricalSurface::new(
        Point3::new(-71.12, -31.615_405_120_901_706, 299.065_351_084_227_64),
        a,
        radius,
    )
    .unwrap();
    let upper = Point3::new(-71.12, -38.708_090_947_127_36, -107.274_347_759_270_61);
    let lower = Point3::new(-71.12, -38.541_991_598_569_06, -97.758_522_453_471_04);
    let length = (upper - lower).dot(a);
    assert!(length > 9.0);
    for (outer_start, inner_start) in [(0.0, PI), (5.644_112_974_168_224e-16, PI), (0.0, 0.0)] {
        let mut topo = Topology::new();
        let outer = ring(&mut topo, upper, -a, radius, outer_start);
        let inner = ring(&mut topo, lower, a, radius, inner_start);
        let (outer, inner) = (wire(&mut topo, outer, true), wire(&mut topo, inner, true));
        let face = topo.add_face(Face::new_reversed(
            outer,
            vec![inner],
            FaceSurface::Cylinder(carrier.clone()),
        ));
        let band = integrate_face_with_options(&topo, face, &order_8()).unwrap();
        let area = TAU * radius * length;
        let volume = -2.0 / 3.0 * PI * radius * radius * length;
        assert!(close(band.area, area, 1e-9), "area {} vs {area}", band.area);
        assert!(
            close(band.volume, volume, 1e-9),
            "volume {} vs {volume}",
            band.volume
        );
        let fixed =
            integrate_face_with_options(&topo, face, &PropertiesOptions::default()).unwrap();
        assert!(
            close(fixed.volume, volume, 1e-9),
            "fixed volume {} vs {volume}",
            fixed.volume
        );
    }
}
