#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::cell::Cell;
use std::f64::consts::FRAC_PI_2;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::super::super::{IntegrationRule, MomentRequest};
use super::super::with_fitted_edge_readings;
use super::super::{GreenReading, integrate};
use super::native::{kept, key};
use super::read;

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 3.0;

/// A quarter of the wall `r = 2`, `z ∈ [0, 3]` between two rim arcs and two
/// rulings, wound counter-clockwise in `(u, v)` (a fillet band's layout).
/// `top` replaces the top rim's carrier when given (it must pass through
/// the same end points).
fn quarter(top: Option<EdgeCurve>, x_axis: Vec3) -> (Topology, Face, CylindricalSurface) {
    let mut topo = Topology::new();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rim = |h: f64| {
        Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, h),
            z,
            RADIUS,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let (bottom, upper) = (rim(0.0), rim(HEIGHT));
    let v = [
        bottom.evaluate(0.0),
        bottom.evaluate(FRAC_PI_2),
        upper.evaluate(FRAC_PI_2),
        upper.evaluate(0.0),
    ]
    .map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
    let mut arc = |start, end, curve: EdgeCurve| {
        let mut edge = Edge::new(start, end, curve);
        edge.set_trim(Some((0.0, FRAC_PI_2)));
        topo.add_edge(edge)
    };
    let low = arc(v[0], v[1], EdgeCurve::Circle(bottom));
    let high = arc(v[3], v[2], top.unwrap_or(EdgeCurve::Circle(upper)));
    let right = topo.add_edge(Edge::new(v[1], v[2], EdgeCurve::Line));
    let left = topo.add_edge(Edge::new(v[0], v[3], EdgeCurve::Line));
    let wire = Wire::new(
        vec![
            OrientedEdge::new(low, true),
            OrientedEdge::new(right, true),
            OrientedEdge::new(high, false),
            OrientedEdge::new(left, false),
        ],
        true,
    )
    .unwrap();
    let wire = topo.add_wire(wire);
    let cylinder =
        CylindricalSurface::with_ref_dir(Point3::new(0.0, 0.0, 0.0), z, RADIUS, x_axis).unwrap();
    let face = Face::new(wire, vec![], FaceSurface::Cylinder(cylinder.clone()));
    (topo, face, cylinder)
}

fn x() -> Vec3 {
    Vec3::new(1.0, 0.0, 0.0)
}

fn rule(order: usize, moments: MomentRequest, reference: Point3) -> IntegrationRule<'static> {
    IntegrationRule {
        order,
        adaptive: None,
        knots: None,
        reference,
        moments,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    }
}

fn origin() -> Point3 {
    Point3::new(0.0, 0.0, 0.0)
}

fn bits(reading: &GreenReading) -> Vec<u64> {
    let c = &reading.contribution;
    [
        c.area,
        c.volume,
        c.volume_moment_x,
        c.volume_moment_y,
        c.volume_moment_z,
        c.volume_second_x,
        c.volume_second_y,
        c.volume_second_z,
        c.volume_product_xy,
        c.volume_product_xz,
        c.volume_product_yz,
        c.centroid_x,
        c.centroid_y,
        c.centroid_z,
        reading.flux.x(),
        reading.flux.y(),
        reading.flux.z(),
    ]
    .map(f64::to_bits)
    .into_iter()
    .chain([u64::from(reading.fitted.is_some())])
    .collect()
}

/// The boundary reading does not depend on the order, so a second order
/// reads the first's reading, bit for bit what it would compute.
#[test]
fn a_second_order_reads_the_first_orders_reading_bit_for_bit() {
    let (topo, face, cylinder) = quarter(None, x());
    let reference = Point3::new(0.5, -0.25, 1.0);
    for moments in [MomentRequest::Full, MomentRequest::VolumeAreaAndFlux] {
        let fresh = |order| {
            integrate::<false>(
                &topo,
                &face,
                &cylinder,
                &rule(order, moments, reference),
                1.0,
            )
            .unwrap()
            .expect("an exact boundary reading")
        };
        let (five, three) = (fresh(5), fresh(3));
        assert_eq!(
            bits(&five),
            bits(&three),
            "the reading depends on the order"
        );
        // The quarter wall: area r·(π/2)·h.
        let area = RADIUS * FRAC_PI_2 * HEIGHT;
        assert!((five.contribution.area - area).abs() <= 1e-12 * area);
        with_fitted_edge_readings(|| {
            assert_eq!(bits(&fresh(5)), bits(&five));
            assert_eq!(kept(), Some(1));
            let computed = Cell::new(false);
            let served = read(
                &topo,
                &face,
                &cylinder,
                &rule(3, moments, reference),
                1.0,
                false,
                || {
                    computed.set(true);
                    Ok(None)
                },
            )
            .unwrap()
            .expect("the kept reading");
            assert!(!computed.get(), "the second order recomputed the reading");
            assert_eq!(bits(&served), bits(&three));
            assert_eq!(bits(&fresh(3)), bits(&three));
            assert_eq!(kept(), Some(1));
        });
    }
}

/// Every input the reading depends on enters the key: the request, the
/// cylinder's frame, the reference, and each edge's direction, domain, end
/// points and carrier.
#[test]
fn the_key_tells_apart_every_input_of_the_reading() {
    let (topo, face, cylinder) = quarter(None, x());
    let base_rule = rule(5, MomentRequest::Full, origin());
    let base = key(&topo, &face, &cylinder, &base_rule, 1.0, false).unwrap();
    assert_eq!(
        key(
            &topo,
            &face,
            &cylinder,
            &rule(3, MomentRequest::Full, origin()),
            1.0,
            false
        ),
        Some(base.clone()),
        "the order is no input of the reading"
    );
    let differs = |other: Option<Vec<u64>>, what: &str| {
        assert_ne!(other.unwrap(), base, "{what} left the key unchanged");
    };
    differs(
        key(&topo, &face, &cylinder, &base_rule, -1.0, false),
        "the sign",
    );
    differs(
        key(&topo, &face, &cylinder, &base_rule, 1.0, true),
        "an area-only request",
    );
    for moments in [
        MomentRequest::VolumeAreaAndFlux,
        MomentRequest::SignedVolume,
    ] {
        differs(
            key(
                &topo,
                &face,
                &cylinder,
                &rule(5, moments, origin()),
                1.0,
                false,
            ),
            "the moments",
        );
    }
    let shifted = rule(5, MomentRequest::Full, Point3::new(0.0, 0.0, -0.0));
    differs(
        key(&topo, &face, &cylinder, &shifted, 1.0, false),
        "the reference's bits",
    );
    // The same carrier with its seam turned: another frame.
    let turned = CylindricalSurface::with_ref_dir(
        origin(),
        Vec3::new(0.0, 0.0, 1.0),
        RADIUS,
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    differs(
        key(&topo, &face, &turned, &base_rule, 1.0, false),
        "the cylinder's frame",
    );
    let wider = CylindricalSurface::new(origin(), Vec3::new(0.0, 0.0, 1.0), RADIUS * 2.0).unwrap();
    differs(
        key(&topo, &face, &wider, &base_rule, 1.0, false),
        "the radius",
    );

    // The same rim through the same points on a circle framed another way.
    let reframed = EdgeCurve::Circle(
        Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, HEIGHT),
            Vec3::new(0.0, 0.0, 1.0),
            RADIUS,
            Vec3::new(1.0, 1e-300, 0.0),
        )
        .unwrap(),
    );
    let (t, f, c) = quarter(Some(reframed), x());
    differs(key(&t, &f, &c, &base_rule, 1.0, false), "the rim's frame");
    // An ellipse through the same rim points.
    let ellipse = EdgeCurve::Ellipse(
        Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, HEIGHT),
            Vec3::new(0.0, 0.0, 1.0),
            RADIUS,
            RADIUS,
            x(),
        )
        .unwrap(),
    );
    let (t, f, c) = quarter(Some(ellipse), x());
    differs(
        key(&t, &f, &c, &base_rule, 1.0, false),
        "the rim's carrier kind",
    );

    // A vertex moved, a trim changed and a use reversed.
    let mut moved = topo.clone();
    let start = moved
        .edge(moved.wire(face.outer_wire()).unwrap().edges()[1].edge())
        .unwrap()
        .end();
    moved
        .vertex_mut(start)
        .unwrap()
        .set_point(Point3::new(0.0, 2.0, HEIGHT + 1e-15));
    differs(
        key(&moved, &face, &cylinder, &base_rule, 1.0, false),
        "a vertex",
    );
    let mut trimmed = topo.clone();
    let low = trimmed.wire(face.outer_wire()).unwrap().edges()[0].edge();
    trimmed
        .edge_mut(low)
        .unwrap()
        .set_trim(Some((0.0, FRAC_PI_2 * (1.0 + 1e-15))));
    differs(
        key(&trimmed, &face, &cylinder, &base_rule, 1.0, false),
        "a trim",
    );
    let mut flipped = topo;
    let uses: Vec<_> = flipped
        .wire(face.outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(|e| OrientedEdge::new(e.edge(), !e.is_forward()))
        .rev()
        .collect();
    let wire = flipped.add_wire(Wire::new(uses, true).unwrap());
    let reversed = Face::new(wire, vec![], FaceSurface::Cylinder(cylinder.clone()));
    differs(
        key(&flipped, &reversed, &cylinder, &base_rule, 1.0, false),
        "the wire's direction",
    );
}

/// A face with a fitted trim keeps its own per-edge reuse, and nothing is
/// kept outside a scope, from a failed reading, or past the scope's end.
#[test]
fn keeps_only_exact_trim_readings_within_one_operation() {
    let (topo, face, cylinder) = quarter(None, x());
    let full = rule(5, MomentRequest::Full, origin());
    let reading = || integrate::<false>(&topo, &face, &cylinder, &full, 1.0).unwrap();
    assert!(reading().is_some());
    assert_eq!(kept(), None);

    // A fitted rim (the top arc as a degree-one chord, off the wall) and
    // an open conic are never kept.
    let chord = NurbsCurve::new(
        1,
        vec![0.0, 0.0, FRAC_PI_2, FRAC_PI_2],
        vec![
            Point3::new(RADIUS, 0.0, HEIGHT),
            Point3::new(0.0, RADIUS, HEIGHT),
        ],
        vec![1.0, 1.0],
    )
    .unwrap();
    let (t, f, c) = quarter(Some(EdgeCurve::NurbsCurve(chord)), x());
    assert_eq!(key(&t, &f, &c, &full, 1.0, false), None);

    with_fitted_edge_readings(|| {
        let failed = read(&topo, &face, &cylinder, &full, 1.0, false, || {
            Err(crate::CheckError::IntegrationFailed("injected".into()))
        });
        assert!(failed.is_err());
        assert_eq!(kept(), Some(0), "an error was kept");
        let first = reading().unwrap();
        // Nested scopes share the outer one.
        let nested = with_fitted_edge_readings(|| {
            read(&topo, &face, &cylinder, &full, 1.0, false, || Ok(None)).unwrap()
        });
        assert_eq!(bits(&nested.unwrap()), bits(&first));
        // Eight newer requests evict it.
        for k in 1..=8_u32 {
            let reference = Point3::new(f64::from(k), 0.0, 0.0);
            let other = rule(5, MomentRequest::Full, reference);
            assert!(
                read(&topo, &face, &cylinder, &other, 1.0, false, || Ok(None))
                    .unwrap()
                    .is_none()
            );
        }
        assert_eq!(kept(), Some(8));
        assert!(
            read(&topo, &face, &cylinder, &full, 1.0, false, || Ok(None))
                .unwrap()
                .is_none()
        );
    });
    assert_eq!(kept(), None);
    assert!(
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| with_fitted_edge_readings(
            || {
                assert!(reading().is_some());
                std::panic::resume_unwind(Box::new("unwind the operation"));
            }
        )))
        .is_err()
    );
    assert_eq!(kept(), None);
}

/// The whole face reading (the boundary reading and its sampled guard) at
/// several orders within a scope reads bit for bit what each order reads
/// alone, on the quarter wall as built, turned in its chart and placed far
/// out. The scope keeps the guard's trim index and limits and leaves none
/// behind, also when the operation unwinds.
#[test]
fn whole_face_readings_keep_their_trims_bit_for_bit() {
    use super::super::super::prepared_trims::kept as kept_trims;
    use crate::properties::face_integrator::integrate_face_fixed_about;

    let fields = |c: &crate::properties::face_integrator::FaceContribution| {
        [
            c.area,
            c.volume,
            c.volume_moment_x,
            c.volume_moment_y,
            c.volume_moment_z,
            c.volume_second_x,
            c.volume_second_y,
            c.volume_second_z,
            c.volume_product_xy,
            c.volume_product_xz,
            c.volume_product_yz,
            c.centroid_x,
            c.centroid_y,
            c.centroid_z,
        ]
        .map(f64::to_bits)
    };
    let turned = Vec3::new(0.6, 0.8, 0.0);
    let orders = [5, 3, 8, 5];
    for (x_axis, reference) in [
        (x(), origin()),
        (turned, origin()),
        (x(), Point3::new(-3e4, 1e4, 7e3)),
    ] {
        let (mut topo, face, _) = quarter(None, x_axis);
        let id = topo.add_face(face);
        let read =
            |order| fields(&integrate_face_fixed_about(&topo, id, order, reference).unwrap());
        let alone: Vec<_> = orders.iter().map(|&order| read(order)).collect();
        assert_eq!(kept_trims(), None);
        with_fitted_edge_readings(|| {
            for (&order, want) in orders.iter().zip(&alone) {
                assert_eq!(&read(order), want, "order {order}");
            }
            assert!(kept_trims().is_some_and(|n| n > 0), "no trim was kept");
        });
        assert_eq!(kept_trims(), None);
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                with_fitted_edge_readings(|| {
                    read(5);
                    std::panic::resume_unwind(Box::new("unwind the operation"));
                })
            }))
            .is_err()
        );
        assert_eq!(kept_trims(), None);
    }
}
