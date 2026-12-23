#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]
//! The plane of a face built from a wire follows the wire's real winding.
//!
//! `make_planar_face_from_wire` orients the plane normal by Newell's method
//! over boundary samples. Those samples used to take an open conic arc the
//! short way between its endpoints (so an arc past π traced its complement),
//! ignore which way a single closed conic was used, and reduce a NURBS edge
//! to its chord. A counter-clockwise 270° arc closed by its chord came out
//! with a −z plane, and `thicken` then grew the body on the wrong side. The
//! samples now follow each edge's traced parameter span in traversal order.

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::TopologyError;
use remus_topology::builder::{
    make_circle_edge, make_ellipse_arc, make_planar_face_from_wire, wire_is_clockwise, wire_plane,
};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::FaceSurface;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

fn plane_normal(topo: &Topology, wire: Wire) -> Vec3 {
    let mut topo = topo.clone();
    let wid = topo.add_wire(wire);
    let fid = make_planar_face_from_wire(&mut topo, wid).expect("planar face");
    match topo.face(fid).unwrap().surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        other => panic!("expected plane, got {}", other.type_tag()),
    }
}

/// 270-degree CCW circle arc A -> B (A = c(0), B = c(1.5 pi)) closed by the
/// chord B -> A. The wire traverses its region counter-clockwise about +z.
#[test]
fn circle_270_arc_plus_chord_normal_follows_winding() {
    let mut topo = Topology::new();
    let c = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let a = c.evaluate(0.0);
    let b = c.evaluate(1.5 * PI);
    let va = topo.add_vertex(Vertex::new(a, 1e-7));
    let vb = topo.add_vertex(Vertex::new(b, 1e-7));
    let mut arc = Edge::new(va, vb, EdgeCurve::Circle(c));
    arc.set_trim(Some((0.0, 1.5 * PI)));
    let arc = topo.add_edge(arc);
    let chord = topo.add_edge(Edge::new(vb, va, EdgeCurve::Line));
    let wire = Wire::new(
        vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
        true,
    )
    .unwrap();
    let n = plane_normal(&topo, wire);
    assert!(
        n.z() > 0.5,
        "CCW 270-degree arc + chord must give +z normal, got {n:?}"
    );
}

/// Control: a 90-degree arc + two lines (short arc) is oriented correctly.
#[test]
fn control_circle_90_arc_normal_follows_winding() {
    let mut topo = Topology::new();
    let c = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let a = c.evaluate(0.0);
    let b = c.evaluate(0.5 * PI);
    let va = topo.add_vertex(Vertex::new(a, 1e-7));
    let vb = topo.add_vertex(Vertex::new(b, 1e-7));
    let vo = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
    let mut arc = Edge::new(va, vb, EdgeCurve::Circle(c));
    arc.set_trim(Some((0.0, 0.5 * PI)));
    let arc = topo.add_edge(arc);
    let l1 = topo.add_edge(Edge::new(vb, vo, EdgeCurve::Line));
    let l2 = topo.add_edge(Edge::new(vo, va, EdgeCurve::Line));
    let wire = Wire::new(
        vec![
            OrientedEdge::new(arc, true),
            OrientedEdge::new(l1, true),
            OrientedEdge::new(l2, true),
        ],
        true,
    )
    .unwrap();
    let n = plane_normal(&topo, wire);
    assert!(n.z() > 0.5, "control: got {n:?}");
}

/// Same defect with an ellipse arc built by the public `make_ellipse_arc`.
#[test]
fn ellipse_270_arc_plus_chord_normal_follows_winding() {
    let mut topo = Topology::new();
    let o = Point3::new(0.0, 0.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let e = Ellipse3D::new_with_ref(o, z, 2.0, 1.0, x).unwrap();
    let a = e.evaluate(0.0);
    let b = e.evaluate(1.5 * PI);
    let arc = make_ellipse_arc(&mut topo, o, z, 2.0, 1.0, x, a, b, 1e-7).unwrap();
    let (va, vb) = {
        let ed = topo.edge(arc).unwrap();
        (ed.start(), ed.end())
    };
    let chord = topo.add_edge(Edge::new(vb, va, EdgeCurve::Line));
    let wire = Wire::new(
        vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
        true,
    )
    .unwrap();
    let n = plane_normal(&topo, wire);
    assert!(
        n.z() > 0.5,
        "CCW 270-degree ellipse arc + chord must give +z normal, got {n:?}"
    );
}

/// A single closed circle edge used reversed winds clockwise about +z, so
/// the plane normal must be -z.
#[test]
fn reversed_closed_circle_normal_is_minus_z() {
    let mut topo = Topology::new();
    let e = make_circle_edge(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        1e-7,
    )
    .unwrap();
    let fwd = plane_normal(
        &topo,
        Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap(),
    );
    let rev = plane_normal(
        &topo,
        Wire::new(vec![OrientedEdge::new(e, false)], true).unwrap(),
    );
    assert!(fwd.z() > 0.5, "forward closed circle: got {fwd:?}");
    assert!(
        rev.z() < -0.5,
        "reversed closed circle must give -z normal, got {rev:?}"
    );
}

fn nurbs_unit_circle_ccw() -> NurbsCurve {
    let w = FRAC_1_SQRT_2;
    let pts = vec![
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(-1.0, 1.0, 0.0),
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(-1.0, -1.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(1.0, -1.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
    ];
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(2, knots, pts, weights).unwrap()
}

fn nurbs_unit_circle_cw() -> NurbsCurve {
    let c = nurbs_unit_circle_ccw();
    let mut pts = c.control_points().to_vec();
    for p in &mut pts {
        *p = Point3::new(p.x(), -p.y(), p.z());
    }
    let w = FRAC_1_SQRT_2;
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(2, knots, pts, weights).unwrap()
}

/// A single closed NURBS circle edge: the CCW and CW versions must get
/// opposite normals (+z and -z). Reduced to its chord, the edge gave Newell
/// nothing to wind, and both versions took the sign of an order-independent
/// fit.
#[test]
fn closed_nurbs_circle_normal_follows_winding() {
    let mut topo = Topology::new();
    let v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
    let ccw = topo.add_edge(Edge::new(
        v,
        v,
        EdgeCurve::NurbsCurve(nurbs_unit_circle_ccw()),
    ));
    let cw = topo.add_edge(Edge::new(
        v,
        v,
        EdgeCurve::NurbsCurve(nurbs_unit_circle_cw()),
    ));
    let n_ccw = plane_normal(
        &topo,
        Wire::new(vec![OrientedEdge::new(ccw, true)], true).unwrap(),
    );
    let n_cw = plane_normal(
        &topo,
        Wire::new(vec![OrientedEdge::new(cw, true)], true).unwrap(),
    );
    assert!(
        n_ccw.z() > 0.5,
        "CCW closed NURBS circle must give +z, got {n_ccw:?}"
    );
    assert!(
        n_cw.z() < -0.5,
        "CW closed NURBS circle must give -z, got {n_cw:?}"
    );
}

/// An open 270-degree NURBS arc + chord. Reduced to chords, the boundary was
/// the collinear [A, mid(AB), B, mid(BA)], which Newell cannot wind. Both
/// winding directions must give opposite normals.
#[test]
fn nurbs_270_arc_plus_chord_normal_follows_winding() {
    let w = FRAC_1_SQRT_2;
    let mk = |sign: f64| {
        let pts = vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, sign, 0.0),
            Point3::new(0.0, sign, 0.0),
            Point3::new(-1.0, sign, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(-1.0, -sign, 0.0),
            Point3::new(0.0, -sign, 0.0),
        ];
        let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0];
        let third = 1.0 / 3.0;
        let knots = vec![
            0.0,
            0.0,
            0.0,
            third,
            third,
            2.0 * third,
            2.0 * third,
            1.0,
            1.0,
            1.0,
        ];
        NurbsCurve::new(2, knots, pts, weights).unwrap()
    };
    let mut results = Vec::new();
    for sign in [1.0, -1.0] {
        let mut topo = Topology::new();
        let va = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let vb = topo.add_vertex(Vertex::new(Point3::new(0.0, -sign, 0.0), 1e-7));
        let arc = topo.add_edge(Edge::new(va, vb, EdgeCurve::NurbsCurve(mk(sign))));
        let chord = topo.add_edge(Edge::new(vb, va, EdgeCurve::Line));
        let wire = Wire::new(
            vec![OrientedEdge::new(arc, true), OrientedEdge::new(chord, true)],
            true,
        )
        .unwrap();
        results.push(plane_normal(&topo, wire));
    }
    assert!(
        results[0].z() > 0.5 && results[1].z() < -0.5,
        "CCW wire must give +z and CW wire -z; got ccw {:?}, cw {:?}",
        results[0],
        results[1]
    );
}

/// The same closed CCW NURBS circle edge used reversed winds clockwise, so
/// the normal must flip to -z. The scatter fit only sees control-point
/// positions, which do not change with the oriented-edge direction.
#[test]
fn reversed_closed_nurbs_circle_normal_is_minus_z() {
    let mut topo = Topology::new();
    let v = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
    let ccw = topo.add_edge(Edge::new(
        v,
        v,
        EdgeCurve::NurbsCurve(nurbs_unit_circle_ccw()),
    ));
    let rev = plane_normal(
        &topo,
        Wire::new(vec![OrientedEdge::new(ccw, false)], true).unwrap(),
    );
    assert!(
        rev.z() < -0.5,
        "reversed CCW NURBS circle winds CW and must give -z, got {rev:?}"
    );
}

/// The same 270-degree NURBS arc used reversed (B -> A) closed by the chord
/// A -> B winds clockwise: normal must be -z.
#[test]
fn reversed_nurbs_270_arc_plus_chord_normal_is_minus_z() {
    let w = FRAC_1_SQRT_2;
    let pts = vec![
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(-1.0, 1.0, 0.0),
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(-1.0, -1.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
    ];
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0];
    let third = 1.0 / 3.0;
    let knots = vec![
        0.0,
        0.0,
        0.0,
        third,
        third,
        2.0 * third,
        2.0 * third,
        1.0,
        1.0,
        1.0,
    ];
    let curve = NurbsCurve::new(2, knots, pts, weights).unwrap();
    let mut topo = Topology::new();
    let va = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
    let vb = topo.add_vertex(Vertex::new(Point3::new(0.0, -1.0, 0.0), 1e-7));
    let arc = topo.add_edge(Edge::new(va, vb, EdgeCurve::NurbsCurve(curve)));
    let chord = topo.add_edge(Edge::new(va, vb, EdgeCurve::Line));
    let wire = Wire::new(
        vec![
            OrientedEdge::new(arc, false),
            OrientedEdge::new(chord, true),
        ],
        true,
    )
    .unwrap();
    let n = plane_normal(&topo, wire);
    assert!(n.z() < -0.5, "CW wire must give -z, got {n:?}");
}

/// This simple CCW polygon has a positive exact shoelace area, although
/// samples at parameter thirds shortcut its large lobe clockwise. Every knot
/// span must contribute, irrespective of its parameter width or scale.
#[test]
fn knot_localized_nurbs_winding_uses_the_whole_trimmed_curve() {
    for scale in [0.001, 1.0, 1000.0] {
        for elevated in [false, true] {
            for reversed in [false, true] {
                let point = |x: f64, y: f64| Point3::new(x * scale, y * scale, 0.0);
                let a = point(0.1, 0.0);
                let b = point(0.1, -0.1);
                let c = point(0.2, -0.02);
                let mut topo = Topology::new();
                let va = topo.add_vertex(Vertex::new(a, 1e-7));
                let vb = topo.add_vertex(Vertex::new(b, 1e-7));
                let vc = topo.add_vertex(Vertex::new(c, 1e-7));
                // The unused end spans also test authoritative trimming of a
                // shared NURBS, rather than sampling the whole natural domain.
                let points = vec![
                    point(200., 200.),
                    a,
                    point(100., 100.),
                    point(-100., 100.),
                    point(-100., -100.),
                    point(100., -100.),
                    b,
                    point(200., -200.),
                ];
                let knots = vec![
                    0.,
                    0.,
                    0.1,
                    0.1 + 0.8 / 3.,
                    0.42,
                    0.58,
                    0.1 + 1.6 / 3.,
                    0.9,
                    1.,
                    1.,
                ];
                let curve = NurbsCurve::new(1, knots, points, vec![1.; 8]).unwrap();
                let curve = if elevated {
                    remus_math::nurbs::decompose::curve_degree_elevate(&curve, 2).unwrap()
                } else {
                    curve
                };
                let mut edge = Edge::new(va, vb, EdgeCurve::NurbsCurve(curve));
                edge.set_trim(Some((0.1, 0.9)));
                let edge = topo.add_edge(edge);
                let bc = topo.add_edge(Edge::new(vb, vc, EdgeCurve::Line));
                let ca = topo.add_edge(Edge::new(vc, va, EdgeCurve::Line));
                let mut edges = vec![
                    OrientedEdge::new(edge, true),
                    OrientedEdge::new(bc, true),
                    OrientedEdge::new(ca, true),
                ];
                if reversed {
                    edges.reverse();
                    edges = edges
                        .into_iter()
                        .map(|edge| OrientedEdge::new(edge.edge(), false))
                        .collect();
                }
                let normal = plane_normal(&topo, Wire::new(edges, true).unwrap());
                let expected = if reversed { -1.0 } else { 1.0 };
                assert!(
                    (normal.z() - expected).abs() < 1e-12,
                    "scale {scale}, elevated {elevated}, reversed {reversed}: {normal:?}"
                );
            }
        }
    }
}

#[test]
fn unclamped_nurbs_winding_uses_evaluated_domain_ends() {
    let curve = NurbsCurve::new(
        2,
        vec![0., 1., 2., 3., 4., 5.],
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 1., 0.),
            Point3::new(2., 0., 0.),
        ],
        vec![1.; 3],
    )
    .unwrap();
    let mut topo = Topology::new();
    let a = topo.add_vertex(Vertex::new(curve.evaluate(2.), 1e-7));
    let b = topo.add_vertex(Vertex::new(curve.evaluate(3.), 1e-7));
    let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((2., 3.)));
    let edge = topo.add_edge(edge);
    let chord = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let n = plane_normal(
        &topo,
        Wire::new(
            vec![
                OrientedEdge::new(edge, true),
                OrientedEdge::new(chord, true),
            ],
            true,
        )
        .unwrap(),
    );
    assert!(
        n.z() < -0.5,
        "arch followed left to right winds clockwise: {n:?}"
    );
}

#[test]
fn ambiguous_nurbs_winding_refuses_without_adding_a_face() {
    let mut topo = Topology::new();
    let curve = nurbs_unit_circle_ccw();
    let v = topo.add_vertex(Vertex::new(curve.evaluate(0.), 1e-7));
    let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((0., 1.)));
    let edge = topo.add_edge(edge);
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(edge, true),
                OrientedEdge::new(edge, false),
            ],
            true,
        )
        .unwrap(),
    );
    let faces_before = topo.faces().len();
    let error = make_planar_face_from_wire(&mut topo, wire).unwrap_err();
    assert!(matches!(
        error,
        remus_topology::TopologyError::NonManifold { .. }
    ));
    assert_eq!(topo.faces().len(), faces_before);
}

/// The circle's four-point polygon has less area than this inscribed
/// polyline, although the actual circular arc encloses a thin positive-area
/// region. Mixed boundaries require the analytic arc's area correction too.
#[test]
fn mixed_circle_and_nurbs_winding_includes_the_exact_arc_area() {
    for reversed in [false, true] {
        let circle = Circle3D::new_with_ref(
            Point3::new(0., 0., 0.),
            Vec3::new(0., 0., 1.),
            1.,
            Vec3::new(1., 0., 0.),
        )
        .unwrap();
        let mut topo = Topology::new();
        let a = circle.evaluate(0.);
        let b = circle.evaluate(PI / 2.);
        let va = topo.add_vertex(Vertex::new(a, 1e-7));
        let vb = topo.add_vertex(Vertex::new(b, 1e-7));
        let mut arc = Edge::new(va, vb, EdgeCurve::Circle(circle.clone()));
        arc.set_trim(Some((0., PI / 2.)));
        let arc = topo.add_edge(arc);
        let mut points = vec![b];
        for i in (1..6).rev() {
            let angle = f64::from(i) * PI / 12.;
            points.push(Point3::new(0.99 * angle.cos(), 0.99 * angle.sin(), 0.));
        }
        points.push(a);
        let nc = NurbsCurve::new(
            1,
            vec![0., 0., 1. / 6., 2. / 6., 3. / 6., 4. / 6., 5. / 6., 1., 1.],
            points,
            vec![1.; 7],
        )
        .unwrap();
        let mut close = Edge::new(vb, va, EdgeCurve::NurbsCurve(nc));
        close.set_trim(Some((0., 1.)));
        let close = topo.add_edge(close);
        let edges = if reversed {
            vec![
                OrientedEdge::new(close, false),
                OrientedEdge::new(arc, false),
            ]
        } else {
            vec![OrientedEdge::new(arc, true), OrientedEdge::new(close, true)]
        };
        let n = plane_normal(&topo, Wire::new(edges, true).unwrap());
        assert!(
            (n.z() - if reversed { -1. } else { 1. }).abs() < 1e-12,
            "{n:?}"
        );
    }
}

#[test]
fn nonplanar_nurbs_face_keeps_its_fallback_when_winding_is_unqualified() {
    use remus_topology::builder::make_face_from_wire;
    let points: Vec<Point3> = (0..34)
        .map(|i| {
            let x = f64::from(i);
            Point3::new(x, x * x, if i == 17 { 1. } else { 0. })
        })
        .collect();
    let mut knots = vec![0.; 34];
    knots.extend(vec![1.; 34]);
    let curve = NurbsCurve::new(33, knots, points, vec![1.; 34]).unwrap();
    let mut topo = Topology::new();
    let a = topo.add_vertex(Vertex::new(curve.evaluate(0.), 1e-7));
    let b = topo.add_vertex(Vertex::new(curve.evaluate(1.), 1e-7));
    let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((0., 1.)));
    let edge = topo.add_edge(edge);
    let chord = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(edge, true),
                OrientedEdge::new(chord, true),
            ],
            true,
        )
        .unwrap(),
    );
    let face = make_face_from_wire(&mut topo, wire).unwrap();
    assert!(matches!(
        topo.face(face).unwrap().surface(),
        FaceSurface::Nurbs(_)
    ));
}

#[test]
fn rational_winding_qualification_is_translation_and_scale_invariant() {
    let template = nurbs_unit_circle_ccw();
    for scale in [0.001, 1., 1000.] {
        for origin in [Point3::new(0., 0., 0.), Point3::new(17., -23., 5.)] {
            for reversed in [false, true] {
                let points = template
                    .control_points()
                    .iter()
                    .map(|point| origin + (*point - Point3::new(0., 0., 0.)) * scale)
                    .collect();
                let curve = NurbsCurve::new(
                    template.degree(),
                    template.knots().to_vec(),
                    points,
                    template.weights().to_vec(),
                )
                .unwrap();
                let mut topo = Topology::new();
                let v = topo.add_vertex(Vertex::new(curve.evaluate(0.), 1e-7));
                let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(curve));
                edge.set_trim(Some((0., 1.)));
                let edge = topo.add_edge(edge);
                let n = plane_normal(
                    &topo,
                    Wire::new(vec![OrientedEdge::new(edge, !reversed)], true).unwrap(),
                );
                assert!(
                    (n.z() - if reversed { -1. } else { 1. }).abs() < 1e-12,
                    "scale {scale}, origin {origin:?}: {n:?}"
                );
            }
        }
    }
}

#[test]
fn descending_authoritative_nurbs_trim_combines_with_wire_reversal() {
    for reversed in [false, true] {
        let curve = nurbs_unit_circle_ccw();
        let mut topo = Topology::new();
        let v = topo.add_vertex(Vertex::new(curve.evaluate(0.), 1e-7));
        let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((1., 0.)));
        let edge = topo.add_edge(edge);
        let n = plane_normal(
            &topo,
            Wire::new(vec![OrientedEdge::new(edge, !reversed)], true).unwrap(),
        );
        assert!(
            (n.z() - if reversed { 1. } else { -1. }).abs() < 1e-12,
            "{n:?}"
        );
    }
}

#[test]
fn unresolved_distinct_knot_spans_refuse_before_planar_face_allocation() {
    let curve = NurbsCurve::new(
        2,
        vec![0., 0., 0., 0.5, 0.5 + 1e-15, 1., 1., 1.],
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(1., 1., 0.),
            Point3::new(1., -1., 0.),
            Point3::new(2., 0., 0.),
        ],
        vec![1.; 5],
    )
    .unwrap();
    let mut topo = Topology::new();
    let a = topo.add_vertex(Vertex::new(curve.evaluate(0.), 1e-7));
    let b = topo.add_vertex(Vertex::new(curve.evaluate(1.), 1e-7));
    let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((0., 1.)));
    let edge = topo.add_edge(edge);
    let chord = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(edge, true),
                OrientedEdge::new(chord, true),
            ],
            true,
        )
        .unwrap(),
    );
    assert!(
        make_planar_face_from_wire(&mut topo, wire)
            .unwrap_err()
            .to_string()
            .contains("winding")
    );
    assert_eq!(topo.faces().len(), 0);
}

/// Two cubic arches around the origin, each on a carrier that leaves the
/// plane by `stray` beyond its trim and by `bend` within it.
fn arches(topo: &mut Topology, stray: f64, bend: f64) -> Wire {
    let va = topo.add_vertex(Vertex::new(Point3::new(-5.0, 0.0, 0.0), 1e-7));
    let vb = topo.add_vertex(Vertex::new(Point3::new(5.0, 0.0, 0.0), 1e-7));
    let uses = [(1.0, va, vb), (-1.0, vb, va)].map(|(turn, from, to)| {
        let poles = [
            [-5.0, 0.0, 0.0],
            [-3.0, -4.0, bend],
            [3.0, -4.0, bend],
            [5.0, 0.0, 0.0],
            [11.0, 12.0, 0.0],
            [-8.0, 12.0, 0.4 * stray],
            [-10.0, 12.0, stray],
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 4.0, 4.0, 4.0, 4.0];
        let poles = poles.map(|[x, y, z]| Point3::new(turn * x, turn * y, z));
        let curve = NurbsCurve::new(3, knots, poles.to_vec(), vec![1.0; 7]).unwrap();
        let mut edge = Edge::new(from, to, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0.0, 1.0)));
        OrientedEdge::new(topo.add_edge(edge), true)
    });
    Wire::new(uses.to_vec(), true).unwrap()
}

fn backwards(wire: &Wire) -> Wire {
    let uses = wire.edges().iter().rev();
    let uses = uses.map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()));
    Wire::new(uses.collect(), true).unwrap()
}

/// Only the part of a spline that an edge traces must lie in the plane.
#[test]
fn a_carrier_may_leave_the_plane_beyond_its_trim() {
    let mut topo = Topology::new();
    let wire = arches(&mut topo, 5.0, 0.0);
    let back = backwards(&wire);
    for (wire, z) in [(wire, 1.0), (back, -1.0)] {
        let id = topo.add_wire(wire);
        let (normal, d) = wire_plane(&topo, id).unwrap();
        assert!((normal.z() - z).abs() < 1e-14 && d.abs() < 1e-14);
    }
    // The traced part itself off the plane is still refused.
    let bent = arches(&mut topo, 5.0, 1e-3);
    let id = topo.add_wire(bent);
    assert!(matches!(
        wire_plane(&topo, id),
        Err(TopologyError::NotPlanar)
    ));
}

/// The winding against an axis needs no plane, only an area seen that way.
#[test]
fn winding_against_an_axis_reads_the_traced_spans() {
    let mut topo = Topology::new();
    for bend in [0.0, 1e-3, 2.0] {
        let wire = arches(&mut topo, 5.0, bend);
        let back = backwards(&wire);
        for (wire, clockwise) in [(wire, false), (back, true)] {
            let id = topo.add_wire(wire);
            for tilt in [0.0, 0.6, -3.0] {
                let axis = Vec3::new(0.0, tilt, 1e-3 + tilt.abs());
                assert_eq!(wire_is_clockwise(&topo, id, axis).unwrap(), clockwise);
                assert_eq!(wire_is_clockwise(&topo, id, -axis).unwrap(), !clockwise);
            }
            // Edge on, it encloses nothing.
            assert!(wire_is_clockwise(&topo, id, Vec3::new(1.0, 0.0, 0.0)).is_err());
            assert!(wire_is_clockwise(&topo, id, Vec3::new(0.0, 0.0, 0.0)).is_err());
        }
    }
}

/// A loop of one spline over the given knots and poles, closed by a line.
fn closed_by_a_line(
    topo: &mut Topology,
    degree: usize,
    knots: Vec<f64>,
    poles: &[[f64; 3]],
    weights: Vec<f64>,
    trim: (f64, f64),
) -> Wire {
    let poles = poles.iter().map(|&[x, y, z]| Point3::new(x, y, z));
    let curve = NurbsCurve::new(degree, knots, poles.collect(), weights).unwrap();
    let ends = [trim.0, trim.1].map(|t| topo.add_vertex(Vertex::new(curve.evaluate(t), 1e-7)));
    let mut edge = Edge::new(ends[0], ends[1], EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some(trim));
    let edge = topo.add_edge(edge);
    let line = topo.add_edge(Edge::new(ends[1], ends[0], EdgeCurve::Line));
    let uses = [edge, line].map(|id| OrientedEdge::new(id, true));
    Wire::new(uses.to_vec(), true).unwrap()
}

fn winds_both_ways(topo: &mut Topology, wire: Wire, clockwise: bool) {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let back = backwards(&wire);
    for (wire, clockwise) in [(wire, clockwise), (back, !clockwise)] {
        let id = topo.add_wire(wire);
        assert_eq!(wire_is_clockwise(topo, id, z).unwrap(), clockwise);
        assert_eq!(wire_is_clockwise(topo, id, -z).unwrap(), !clockwise);
    }
}

/// Knots of every multiplicity, and spans a million times shorter than their
/// neighbours, are only places where a new span starts.
#[test]
fn winding_survives_full_knots_and_very_uneven_spans() {
    // The first span holds nearly the whole arch below the axis; the second,
    // over nearly all parameters, a small one above it.
    let below = [[0.0, 0.0], [3.0, -6.0], [7.0, -6.0], [10.0, 0.0]];
    let above = [[10.0, 0.0], [10.1, 0.3], [10.3, 0.3], [10.4, 0.0]];
    for first in [0.19, 1e-3, 1e-6, 1e-12] {
        for (count, tail) in [(4, &above[..]), (3, &above[1..])] {
            let knots = [vec![0.0; 4], vec![first; count], vec![1.0; 4]].concat();
            let poles = below.iter().chain(tail).map(|&[x, y]| [x, y, 0.0]);
            let poles: Vec<_> = poles.collect();
            let mut topo = Topology::new();
            let weights = vec![1.0; poles.len()];
            let wire = closed_by_a_line(&mut topo, 3, knots, &poles, weights, (0.0, 1.0));
            winds_both_ways(&mut topo, wire, false);
        }
    }
}

/// A rational span is bounded by its weights, however far apart they are.
#[test]
fn winding_of_a_rational_loop_is_proven_from_bounds() {
    // An S whose two bows weigh on either side of its chord. The heavy poles
    // decide which one is larger, against the control polygon.
    let poles = [
        [0.0, 0.0, 0.0],
        [2.0, 5.0, 0.0],
        [4.0, -4.0, 0.0],
        [6.0, 0.0, 0.0],
    ];
    let knots = [[0.0; 4], [1.0; 4]].concat();
    for (weights, clockwise) in [
        ([1.0, 1.0, 1.0, 1.0], true),
        ([1.0, 1e-3, 1.0, 1.0], false),
        ([1e-3, 1.0, 1e-3, 1e-3], true),
        ([1e-3, 1e-3, 1.0, 1e-3], false),
    ] {
        let mut topo = Topology::new();
        let wire = closed_by_a_line(
            &mut topo,
            3,
            knots.clone(),
            &poles,
            weights.to_vec(),
            (0.0, 1.0),
        );
        winds_both_ways(&mut topo, wire, clockwise);
    }
}

/// A slot between two waves of rational cubics, one `gap` over the other.
/// The upper one runs on out of the plane. Every span weighs `[1, heavy, 0.75, 1]`.
#[allow(clippy::cast_precision_loss)]
fn corrugated_slot(topo: &mut Topology, waves: usize, gap: f64, heavy: f64) -> Wire {
    let side = |rise: f64, runs_on: bool| {
        let mut poles = vec![Point3::new(0.0, rise, 0.0)];
        let (mut knots, mut weights) = (vec![0.0; 4], vec![1.0]);
        for i in 0..waves + usize::from(runs_on) {
            let x = i as f64;
            let lift = if i == waves { 1.0 } else { 0.0 };
            poles.push(Point3::new(x + 0.25, rise - 1.0, lift));
            poles.push(Point3::new(x + 0.75, rise + 1.0, lift));
            poles.push(Point3::new(x + 1.0, rise, lift));
            weights.extend([heavy, 0.75, 1.0]);
            knots.extend([x + 1.0; 3]);
        }
        knots.push(knots[knots.len() - 1]);
        NurbsCurve::new(3, knots, poles, weights).unwrap()
    };
    let x = waves as f64;
    let corners = [[0.0, 0.0], [x, 0.0], [x, gap], [0.0, gap]]
        .map(|[x, y]| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)));
    let mut wave = |a: usize, b: usize, curve| {
        let mut edge = Edge::new(corners[a], corners[b], EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0.0, x)));
        topo.add_edge(edge)
    };
    let (lower, upper) = (wave(0, 1, side(0.0, false)), wave(3, 2, side(gap, true)));
    let [right, left] = [(1, 2), (3, 0)]
        .map(|(a, b)| topo.add_edge(Edge::new(corners[a], corners[b], EdgeCurve::Line)));
    let uses = [(lower, true), (right, true), (upper, false), (left, true)];
    Wire::new(
        uses.map(|(id, along)| OrientedEdge::new(id, along))
            .to_vec(),
        true,
    )
    .unwrap()
}

/// The two sides of a thin slot all but cancel, and every span of them has to
/// be known that well: the work a proof may take goes with their number.
#[test]
fn winding_of_a_thin_corrugated_slot_is_proven() {
    for (waves, gap, heavy) in [
        (64, 1e-2, 0.5),
        (64, 1e-7, 0.5),
        (512, 1e-2, 0.5),
        (512, 1e-3, 0.5),
        (512, 1e-4, 0.5),
        (2048, 1e-4, 0.5),
        // Uneven weights take several halvings for every span.
        (64, 1e-4, 1e3),
        (512, 1e-2, 1e3),
    ] {
        let mut topo = Topology::new();
        let wire = corrugated_slot(&mut topo, waves, gap, heavy);
        winds_both_ways(&mut topo, wire, false);
    }
}

/// A figure of eight encloses as much one way as the other: no answer.
#[test]
fn a_loop_without_a_winding_is_refused() {
    let poles = [
        [0.0, 0.0, 0.0],
        [2.0, 4.0, 0.0],
        [4.0, -4.0, 0.0],
        [6.0, 0.0, 0.0],
    ];
    let knots = [[0.0; 4], [1.0; 4]].concat();
    for weights in [[1.0; 4], [1.0, 1e-3, 1e-3, 1.0]] {
        let mut topo = Topology::new();
        let wire = closed_by_a_line(
            &mut topo,
            3,
            knots.clone(),
            &poles,
            weights.to_vec(),
            (0.0, 1.0),
        );
        let id = topo.add_wire(wire);
        let up = Vec3::new(0.0, 0.0, 1.0);
        assert!(wire_is_clockwise(&topo, id, up).is_err());
    }
}
