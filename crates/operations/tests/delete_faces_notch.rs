//! Restore a missing outer boundary of a trimmed freeform support.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_io::{
    arena_io::serialize_solid,
    step::{reader::read_step, writer::write_step},
};
use remus_math::{mat::Mat4, nurbs::surface::NurbsSurface, vec::Point3};
use remus_operations::{
    OperationsError,
    boolean::{BooleanOp, boolean},
    delete_faces::{DeleteFacesError, DeleteRoute, delete_faces},
    measure::solid_volume,
    primitives::make_box,
    transform::transform_solid,
};
use remus_topology::{
    Topology,
    explorer::{face_edges, face_vertices, solid_edges, solid_faces},
    face::{FaceId, FaceSurface},
    journal::EntityKey,
    solid::SolidId,
};

fn selection(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            face_vertices(topo, f).unwrap().iter().all(|&v| {
                let p = topo.vertex(v).unwrap().point();
                (9.9..30.1).contains(&p.x()) && p.y() < 20.1
            })
        })
        .collect()
}

// The notch spans x=10..30, y=0..20, z=5..10. A tent on the roof is
// hidden inside it. A second tent outside stays visible throughout.
fn notch(peak: f64, bow: f64, fold: bool) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let blank = make_box(&mut topo, 40., 40., 10.).unwrap();
    let tool = make_box(&mut topo, 20., 25., 10.).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(10., -5., 5.)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, blank, tool).unwrap();
    let roof = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            face_vertices(&topo, f)
                .unwrap()
                .iter()
                .all(|&v| topo.vertex(v).unwrap().point().z() > 9.)
        })
        .unwrap();
    let knots = vec![0., 0., 0.25, 0.5, 0.75, 1., 1.];
    let coords = [0., 10., 20., 30., 40.];
    let net = coords
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            coords
                .iter()
                .enumerate()
                .map(|(j, &y)| {
                    let z = match (i, j) {
                        (2, 1) => peak,
                        (2, 0) => 10. + bow,
                        (2, 3) => 11.,
                        _ => 10.,
                    };
                    Point3::new(if fold && i == 2 { 9. } else { x }, y, z)
                })
                .collect()
        })
        .collect();
    let surface = NurbsSurface::new(1, 1, knots.clone(), knots, net, vec![vec![1.; 5]; 5]).unwrap();
    for edge in face_edges(&topo, roof).unwrap() {
        topo.remove_pcurve(edge, roof).unwrap();
    }
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(surface));
    (topo, solid)
}

#[test]
fn closes_an_open_notch_natively_and_after_step() {
    for import in [false, true] {
        let (mut topo, mut solid) = notch(13., 0., false);
        if import {
            let text = write_step(&topo, &[solid]).unwrap();
            topo = Topology::new();
            solid = read_step(&text, &mut topo).unwrap()[0];
        }
        let selected = selection(&topo, solid);
        assert_eq!(selected.len(), 4);
        let before = serialize_solid(&topo, solid).unwrap();
        let result = delete_faces(&mut topo, solid, &selected).unwrap();
        assert_eq!(result.route, DeleteRoute::Closure);
        assert_eq!(before, serialize_solid(&topo, solid).unwrap());
        let faces = solid_faces(&topo, result.solid).unwrap();
        assert_eq!(faces.len(), 6);
        let roof = faces
            .iter()
            .find_map(|&f| match topo.face(f).unwrap().surface() {
                FaceSurface::Nurbs(n) => Some(n),
                _ => None,
            })
            .unwrap();
        assert_eq!(roof.evaluate(0.5, 0.25), Point3::new(20., 10., 13.));
        let volume = solid_volume(&topo, result.solid, 0.01).unwrap();
        assert!((volume - 16_400.).abs() < 0.1, "volume {volume}");
        let history = result
            .boundary_history
            .iter()
            .copied()
            .collect::<std::collections::BTreeMap<_, _>>();
        let rims = selected
            .iter()
            .flat_map(|&f| face_edges(&topo, f).unwrap())
            .filter_map(|e| history[&EntityKey::edge(e.index())])
            .collect::<Vec<_>>();
        assert_eq!(rims.len(), 6);
        assert!(rims.iter().all(|&e| e == rims[0]));
        let seam = solid_edges(&topo, result.solid)
            .unwrap()
            .into_iter()
            .find(|e| EntityKey::edge(e.index()) == rims[0])
            .unwrap();
        let edge = topo.edge(seam).unwrap();
        let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
        assert!(ends.contains(&Point3::new(10., 0., 10.)));
        assert!(ends.contains(&Point3::new(30., 0., 10.)));
        assert_eq!(
            faces
                .iter()
                .filter(|&&f| face_edges(&topo, f).unwrap().contains(&seam))
                .count(),
            2
        );
    }
}

#[test]
fn declines_non_linear_section_fold_or_intrusion_without_mutation() {
    for (peak, bow, fold, reason) in [
        (13., 1., false, "straight section"),
        (13., 1e-10, false, "straight section"),
        (13., 0., true, "straight section"),
        (-1., 0., false, "may meet"),
    ] {
        let (mut topo, solid) = notch(peak, bow, fold);
        let selected = selection(&topo, solid);
        let before = serialize_solid(&topo, solid).unwrap();
        let counts = |t: &Topology| {
            (
                t.num_solids(),
                t.num_faces(),
                t.num_edges(),
                t.num_vertices(),
            )
        };
        let old = counts(&topo);
        let error = delete_faces(&mut topo, solid, &selected).unwrap_err();
        assert!(
            matches!(
                &error,
                OperationsError::DeleteFaces(DeleteFacesError::UnsupportedNeighbour { detail, .. }) if detail.contains(reason) && !detail.contains("other routes")
            ),
            "{error:?}"
        );
        assert_eq!(old, counts(&topo));
        assert_eq!(before, serialize_solid(&topo, solid).unwrap());
    }
}

#[test]
fn transposed_roof_on_a_reversed_face_keeps_the_shared_edge_orientation() {
    let (mut topo, solid) = notch(13., 0., false);
    let selected = selection(&topo, solid);
    transpose_roof(&mut topo, solid);
    let result = delete_faces(&mut topo, solid, &selected).unwrap();
    assert_eq!(result.route, DeleteRoute::Closure);
    let volume = solid_volume(&topo, result.solid, 0.01).unwrap();
    assert!((volume - 16_400.).abs() < 0.1, "volume {volume}");
}

// A quadratic span between two double knots. The peak at the open
// boundary is hidden in the cut. Its height falls linearly to zero at y=10.
fn curved_notch(bow: f64, reverse: bool) -> (Topology, SolidId) {
    quadratic_notch(&[(20., bow)], &[], reverse)
}

fn quadratic_notch(interior: &[(f64, f64)], knots: &[f64], reverse: bool) -> (Topology, SolidId) {
    let (mut topo, solid) = notch(10., 0., false);
    let roof = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let mut xs = vec![(0., 0.), (5., 0.), (10., 0.)];
    xs.extend_from_slice(interior);
    xs.extend([(30., 0.), (35., 0.), (40., 0.)]);
    let mut u = vec![0., 0., 0., 0.25, 0.25];
    u.extend_from_slice(knots);
    u.extend([0.75, 0.75, 1., 1., 1.]);
    let mut net: Vec<Vec<_>> = xs
        .iter()
        .map(|&(x, bow)| {
            [0., 10., 20., 30., 40.]
                .into_iter()
                .map(|y| Point3::new(x, y, if y < 1. { 10. + bow } else { 10. }))
                .collect()
        })
        .collect();
    if reverse {
        u = u.into_iter().rev().map(|k| 1. - k).collect();
        net.reverse();
        for row in &mut net {
            row.reverse();
        }
    }
    let s = NurbsSurface::new(
        2,
        1,
        u,
        vec![0., 0., 0.25, 0.5, 0.75, 1., 1.],
        net,
        vec![vec![1.; 5]; xs.len()],
    )
    .unwrap();
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(s));
    (topo, solid)
}

#[test]
fn recovers_the_exact_curved_seam_in_either_direction() {
    for (reverse, transpose) in [(false, false), (true, false), (false, true), (true, true)] {
        let (native, source) = curved_notch(3., reverse);
        let text = write_step(&native, &[source]).unwrap();
        let mut topo = Topology::new();
        let solid = read_step(&text, &mut topo).unwrap()[0];
        if transpose {
            transpose_roof(&mut topo, solid);
        }
        let selected = selection(&topo, solid);
        let before = serialize_solid(&topo, solid).unwrap();
        let out = delete_faces(&mut topo, solid, &selected).unwrap();
        assert_eq!(out.route, DeleteRoute::Closure);
        assert_eq!(before, serialize_solid(&topo, solid).unwrap());
        let edges = solid_edges(&topo, out.solid).unwrap();
        let curves = edges
            .iter()
            .filter_map(|&e| {
                let edge = topo.edge(e).unwrap();
                if let remus_topology::edge::EdgeCurve::NurbsCurve(c) = edge.curve() {
                    Some((e, edge, c))
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(curves.len(), 1);
        let (seam, edge, c) = curves[0];
        let history = out
            .boundary_history
            .iter()
            .copied()
            .collect::<std::collections::BTreeMap<_, _>>();
        let replacements = selected
            .iter()
            .flat_map(|&f| face_edges(&topo, f).unwrap())
            .filter_map(|e| history[&EntityKey::edge(e.index())])
            .collect::<Vec<_>>();
        assert_eq!(replacements, vec![EntityKey::edge(seam.index()); 6]);
        assert_eq!(edge.strict_domain().unwrap(), (0.25, 0.75));
        assert_eq!(c.evaluate(0.25), topo.vertex(edge.start()).unwrap().point());
        assert_eq!(c.evaluate(0.75), topo.vertex(edge.end()).unwrap().point());
        assert_eq!(c.evaluate(0.5), Point3::new(20., 0., 11.5));
        // Integral of 6t(1-t) over the 20-wide span times the triangular depth.
        let volume = solid_volume(&topo, out.solid, 0.001).unwrap();
        assert!((volume - 16_100.).abs() < 0.2, "volume {volume}");
    }
}

#[test]
fn a_curved_section_crossing_the_cut_floor_is_refused() {
    let (mut topo, solid) = curved_notch(-12., false);
    let selected = selection(&topo, solid);
    let before = serialize_solid(&topo, solid).unwrap();
    let error = delete_faces(&mut topo, solid, &selected).unwrap_err();
    assert!(matches!(
        error,
        OperationsError::DeleteFaces(DeleteFacesError::UnsupportedNeighbour { .. })
    ));
    assert_eq!(before, serialize_solid(&topo, solid).unwrap());
}

fn transpose_roof(topo: &mut Topology, solid: SolidId) {
    let (roof, n) = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|f| match topo.face(f).unwrap().surface() {
            FaceSurface::Nurbs(n) => Some((f, n)),
            _ => None,
        })
        .unwrap();
    let net = n.control_points();
    let transposed = (0..net[0].len())
        .map(|j| net.iter().map(|row| row[j]).collect())
        .collect();
    let surface = NurbsSurface::new(
        n.degree_v(),
        n.degree_u(),
        n.knots_v().to_vec(),
        n.knots_u().to_vec(),
        transposed,
        (0..net[0].len())
            .map(|j| n.weights().iter().map(|r| r[j]).collect())
            .collect(),
    )
    .unwrap();
    topo.reverse_face_boundaries(&[roof]).unwrap();
    let face = topo.face_mut(roof).unwrap();
    face.set_surface(FaceSurface::Nurbs(surface));
    face.set_reversed(!face.is_reversed());
}

#[test]
fn step_notch_preserves_nonuniform_spans_and_their_parameter_direction() {
    for (reverse, transpose) in [(false, false), (true, false), (false, true), (true, true)] {
        // Greville abscissae give x linear in the parameter. The two
        // heights make different quadratics on either side of the knot.
        let (native, source) = quadratic_notch(&[(12.5, 1.), (22.5, 3.)], &[0.375], reverse);
        let mut topo = Topology::new();
        let solid = read_step(&write_step(&native, &[source]).unwrap(), &mut topo).unwrap()[0];
        if transpose {
            transpose_roof(&mut topo, solid);
        }
        let selected = selection(&topo, solid);
        let out = delete_faces(&mut topo, solid, &selected).unwrap();
        assert_eq!(out.route, DeleteRoute::Closure);
        let curves = solid_edges(&topo, out.solid)
            .unwrap()
            .into_iter()
            .filter_map(|e| {
                if let remus_topology::edge::EdgeCurve::NurbsCurve(c) =
                    topo.edge(e).unwrap().curve()
                {
                    Some(c)
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(curves.len(), 1);
        let c = curves[0];
        let k = if reverse { 0.625 } else { 0.375 };
        assert_eq!(c.knots(), &[0.25, 0.25, 0.25, k, 0.75, 0.75, 0.75]);
        assert_eq!(c.evaluate(k), Point3::new(15., 0., 11.5));
        // Each interior quadratic basis integrates to 1/3 of the full
        // width. The bow falls to zero linearly over depth 10.
        let volume = solid_volume(&topo, out.solid, 0.001).unwrap();
        assert!(
            (volume - (16_000. + 20. * (1. + 3.) / 3. * 5.)).abs() < 0.2,
            "{volume}"
        );
    }
}

#[test]
fn refuses_a_hidden_corner_or_an_inward_control_in_a_later_span() {
    for (interior, knots) in [
        (vec![(15., 1.), (20., 4.), (25., 1.)], vec![0.5, 0.5]),
        (vec![(12.5, 1.), (22.5, -12.)], vec![0.375]),
    ] {
        let (mut topo, solid) = quadratic_notch(&interior, &knots, false);
        let selected = selection(&topo, solid);
        let before = serialize_solid(&topo, solid).unwrap();
        let error = delete_faces(&mut topo, solid, &selected).unwrap_err();
        assert!(matches!(
            error,
            OperationsError::DeleteFaces(DeleteFacesError::UnsupportedNeighbour { .. })
        ));
        assert_eq!(before, serialize_solid(&topo, solid).unwrap());
    }
}

fn rational_notch(reverse: bool, perturb: bool) -> (Topology, SolidId) {
    let (mut topo, solid) = curved_notch(3., reverse);
    let roof = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let FaceSurface::Nurbs(n) = topo.face(roof).unwrap().surface() else {
        unreachable!()
    };
    let mut weights: Vec<Vec<f64>> = (0..7)
        .map(|i| {
            [1., 2., 1., 2., 3.]
                .map(|v| if i == 3 { 2. * v } else { v })
                .to_vec()
        })
        .collect();
    if perturb {
        weights[3][1] = weights[3][1].next_up();
    }
    let s = NurbsSurface::new(
        2,
        1,
        n.knots_u().to_vec(),
        n.knots_v().to_vec(),
        n.control_points().to_vec(),
        weights,
    )
    .unwrap();
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(s));
    (topo, solid)
}

#[test]
fn step_rational_notch_keeps_the_actual_boundary_weights() {
    for (reverse, transpose) in [(false, false), (true, false), (false, true), (true, true)] {
        let (native, source) = rational_notch(reverse, false);
        let mut topo = Topology::new();
        let solid = read_step(&write_step(&native, &[source]).unwrap(), &mut topo).unwrap()[0];
        if transpose {
            transpose_roof(&mut topo, solid);
        }
        let selected = selection(&topo, solid);
        let out = delete_faces(&mut topo, solid, &selected).unwrap();
        assert_eq!(out.route, DeleteRoute::Closure);
        let (edge, curve) = solid_edges(&topo, out.solid)
            .unwrap()
            .into_iter()
            .find_map(|e| {
                if let remus_topology::edge::EdgeCurve::NurbsCurve(c) =
                    topo.edge(e).unwrap().curve()
                {
                    Some((topo.edge(e).unwrap(), c))
                } else {
                    None
                }
            })
            .unwrap();
        assert_eq!(edge.strict_domain().unwrap(), (0.25, 0.75));
        assert_eq!(
            curve.evaluate(0.25),
            topo.vertex(edge.start()).unwrap().point()
        );
        assert_eq!(
            curve.evaluate(0.75),
            topo.vertex(edge.end()).unwrap().point()
        );
        let w = if reverse { 3. } else { 1. };
        assert_eq!(curve.weights(), &[w, 2. * w, w]);
        assert_eq!(curve.evaluate(0.5), Point3::new(20., 0., 12.));
    }
}

#[test]
fn one_ulp_of_weight_coupling_refuses_without_mutation() {
    let (mut topo, solid) = rational_notch(false, true);
    let selected = selection(&topo, solid);
    let old = serialize_solid(&topo, solid).unwrap();
    let err = delete_faces(&mut topo, solid, &selected).unwrap_err();
    assert!(matches!(
        err,
        OperationsError::DeleteFaces(DeleteFacesError::UnsupportedNeighbour { .. })
    ));
    assert_eq!(old, serialize_solid(&topo, solid).unwrap());
}
