//! B-splines as other CAD systems write them: with the knots left to the
//! entity's name.
//!
//! The fixture is a prism of this crate's own making, exported by its writer
//! and respelled; the files that showed these forms are not committed.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::step::{read_step_with_report, write_step};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::extrude::extrude;
use remus_operations::measure::solid_volume;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// A plate 30 long and 8 thick under a cubic of two spans.
fn prism(knots: Vec<f64>, top: &[(f64, f64)]) -> String {
    let mut topo = Topology::new();
    let corners = [(0.0, 0.0), (30.0, 0.0), (30.0, 10.0), (0.0, 10.0)]
        .map(|(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)));
    let curve = NurbsCurve::new(
        3,
        knots,
        top.iter().map(|&(x, y)| Point3::new(x, y, 0.0)).collect(),
        vec![1.0; top.len()],
    )
    .unwrap();
    let mut edges = Vec::new();
    for (from, to, curve) in [
        (0, 1, EdgeCurve::Line),
        (1, 2, EdgeCurve::Line),
        (2, 3, EdgeCurve::NurbsCurve(curve)),
        (3, 0, EdgeCurve::Line),
    ] {
        let edge = topo.add_edge(Edge::new(corners[from], corners[to], curve));
        edges.push(OrientedEdge::new(edge, true));
    }
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));
    let solid = extrude(&mut topo, face, Vec3::new(0.0, 0.0, 1.0), 8.0).unwrap();
    write_step(&topo, &[solid]).unwrap()
}

/// The prism under a cubic with one knot inside, as `QUASI_UNIFORM_CURVE`
/// implies it.
fn quasi_uniform_prism() -> String {
    prism(
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        &[
            (30.0, 10.0),
            (24.0, 14.0),
            (15.0, 10.0),
            (6.0, 6.0),
            (0.0, 10.0),
        ],
    )
}

/// The solid's volume with every B-spline curve and surface it holds.
fn read(text: &str) -> (f64, Vec<NurbsCurve>, Vec<NurbsSurface>) {
    let mut topo = Topology::new();
    let result = read_step_with_report(text, &mut topo).unwrap();
    assert_eq!(result.diagnostics(), []);
    let [solid] = result.solids() else {
        panic!("one solid, got {}", result.solids().len());
    };
    assert!(validate_solid(&topo, *solid).unwrap().is_valid());
    let (mut curves, mut surfaces) = (Vec::new(), Vec::new());
    for edge in solid_edges(&topo, *solid).unwrap() {
        if let EdgeCurve::NurbsCurve(curve) = topo.edge(edge).unwrap().curve() {
            curves.push(curve.clone());
        }
    }
    for face in solid_faces(&topo, *solid).unwrap() {
        if let FaceSurface::Nurbs(surface) = topo.face(face).unwrap().surface() {
            surfaces.push(surface.clone());
        }
    }
    let volume = solid_volume(&topo, *solid, 0.01).unwrap();
    (volume, curves, surfaces)
}

/// Write each B-spline that states its knots with `spell`, which is given
/// `CURVE` or `SURFACE` and the attributes up to the knots.
fn respell(text: &str, spell: impl Fn(&str, &str) -> String) -> String {
    let mut respelled = 0;
    let lines: Vec<String> = text
        .lines()
        .map(|line| {
            let Some((id, rest)) = line.split_once("B_SPLINE_") else {
                return line.to_string();
            };
            let (kind, attrs) = rest.split_once("_WITH_KNOTS(").unwrap();
            let last_flag = attrs.rfind(".F., (").unwrap();
            respelled += 1;
            format!("{id}{};", spell(kind, &attrs[..last_flag + 3]))
        })
        .collect();
    assert_eq!(respelled, 3, "two edges and the face between them");
    lines.join("\n")
}

/// The attributes without the name, which a complex instance states apart.
fn unnamed(attrs: &str) -> &str {
    attrs.split_once(',').unwrap().1
}

#[test]
fn quasi_uniform_splines_read_with_the_knots_their_name_implies() {
    let stated = quasi_uniform_prism();
    let expected = read(&stated);
    assert_eq!((expected.1.len(), expected.2.len()), (2, 1));

    let simple = respell(&stated, |kind, attrs| {
        format!("QUASI_UNIFORM_{kind}({attrs})")
    });
    assert_eq!(read(&simple), expected);

    let complex = respell(&stated, |kind, attrs| {
        format!(
            "(BOUNDED_{kind}() B_SPLINE_{kind} ({}) GEOMETRIC_REPRESENTATION_ITEM() \
             QUASI_UNIFORM_{kind}() REPRESENTATION_ITEM('') {kind}())",
            unnamed(attrs)
        )
    });
    assert_eq!(read(&complex), expected);
}

#[test]
fn bezier_splines_read_as_spans_that_share_their_end_points() {
    let stated = prism(
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        &[
            (30.0, 10.0),
            (25.0, 14.0),
            (20.0, 12.0),
            (15.0, 10.0),
            (10.0, 8.0),
            (5.0, 6.0),
            (0.0, 10.0),
        ],
    );
    let expected = read(&stated);
    let simple = respell(&stated, |kind, attrs| format!("BEZIER_{kind}({attrs})"));
    assert_eq!(read(&simple), expected);

    // Six control points make no whole number of cubic spans.
    let short = simple
        .lines()
        .map(|line| {
            if !line.contains("BEZIER_CURVE") {
                return line.to_string();
            }
            let end = line.find("), .UNSPECIFIED.").unwrap();
            let last = line[..end].rfind(", #").unwrap();
            format!("{}{}", &line[..last], &line[end..])
        })
        .collect::<Vec<_>>()
        .join("\n");
    let error = read_step_with_report(&short, &mut Topology::new()).unwrap_err();
    assert!(error.to_string().contains("BEZIER_CURVE"), "{error}");
}

#[test]
fn uniform_splines_read_with_unrepeated_knots() {
    // Its ends lie between control points, on the corners of the prism.
    let stated = prism(
        (-3..=5).map(f64::from).collect(),
        &[
            (45.0, 14.0),
            (30.0, 8.0),
            (15.0, 14.0),
            (0.0, 8.0),
            (-15.0, 14.0),
        ],
    );
    let expected = read(&stated);
    let simple = respell(&stated, |kind, attrs| {
        // Along the extrusion the surface is linear: two points, clamped by
        // no uniform rule, so it keeps its stated knots.
        if kind == "SURFACE" {
            format!(
                "B_SPLINE_SURFACE_WITH_KNOTS({attrs}, (2, 2), (1, 1, 1, 1, 1, 1, 1, 1, 1), \
                 (0., 1.), (-3., -2., -1., 0., 1., 2., 3., 4., 5.), .UNSPECIFIED.)"
            )
        } else {
            format!("UNIFORM_{kind}({attrs})")
        }
    });
    assert_eq!(read(&simple), expected);
}
