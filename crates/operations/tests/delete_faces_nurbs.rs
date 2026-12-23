//! Exact removal of inner trims on a freeform support.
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
    explorer::{face_edges, face_vertices, solid_faces},
    face::{FaceId, FaceSurface},
    journal::EntityKey,
    solid::SolidId,
};

fn feature_faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            face_vertices(topo, f).unwrap().iter().all(|&v| {
                let p = topo.vertex(v).unwrap().point();
                (9.9..30.1).contains(&p.x()) && (9.9..30.1).contains(&p.y())
            })
        })
        .collect()
}

/// A 40 x 40 plate. The tensor-product tent on its roof vanishes on the
/// rectangular rim and on all four outer edges. Its peak is hidden in the
/// trim until the delete. The roof is nonplanar outside the trim too.
fn pocket(through: bool, peak: f64, fold: bool) -> (Topology, SolidId, FaceId, Vec<FaceId>) {
    let mut topo = Topology::new();
    let blank = make_box(&mut topo, 40., 40., 10.).unwrap();
    let tool = make_box(&mut topo, 20., 20., 14.).unwrap();
    let bottom = if through { -1. } else { 5. };
    transform_solid(&mut topo, tool, &Mat4::translation(10., 10., bottom)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, blank, tool).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let roof = *faces
        .iter()
        .find(|&&f| {
            !topo.face(f).unwrap().inner_wires().is_empty()
                && face_vertices(&topo, f)
                    .unwrap()
                    .iter()
                    .all(|&v| topo.vertex(v).unwrap().point().z() > 9.)
        })
        .unwrap();
    let selected = feature_faces(&topo, solid);
    assert_eq!(selected.len(), if through { 4 } else { 5 });
    let knots = vec![0., 0., 0.125, 0.25, 0.5, 0.75, 1., 1.];
    let coords = [0., 5., 10., 20., 30., 40.];
    let net = coords
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            coords
                .iter()
                .enumerate()
                .map(|(j, &y)| {
                    let z = match (i, j) {
                        (3, 3) => peak,
                        (1, 1) => 11.,
                        _ => 10.,
                    };
                    Point3::new(if fold && i == 3 { 9. } else { x }, y, z)
                })
                .collect()
        })
        .collect();
    let surface = NurbsSurface::new(1, 1, knots.clone(), knots, net, vec![vec![1.; 6]; 6]).unwrap();
    for edge in face_edges(&topo, roof).unwrap() {
        topo.remove_pcurve(edge, roof).unwrap();
    }
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(surface));
    (topo, solid, roof, selected)
}

#[test]
fn restores_the_hidden_patch_without_flattening_or_extrapolating() {
    for through in [false, true] {
        let (mut topo, solid, roof, selected) = pocket(through, 13., false);
        let original = topo.face(roof).unwrap().surface().clone();
        let result = delete_faces(&mut topo, solid, &selected).unwrap();
        assert_eq!(result.route, DeleteRoute::Closure);
        let faces = solid_faces(&topo, result.solid).unwrap();
        assert_eq!(faces.len(), 6);
        assert!(
            faces
                .iter()
                .all(|&f| topo.face(f).unwrap().inner_wires().is_empty())
        );
        let restored = faces
            .iter()
            .find_map(|&f| match topo.face(f).unwrap().surface() {
                FaceSurface::Nurbs(n) => Some(n),
                _ => None,
            })
            .unwrap();
        assert!(matches!(&original, FaceSurface::Nurbs(n) if restored == n));
        assert!(
            matches!(&result.witness, remus_operations::delete_faces::WitnessVerdict::Declined(why) if why.contains("NURBS")),
            "{:?}",
            result.witness
        );
        assert_eq!(restored.evaluate(0.5, 0.5), Point3::new(20., 20., 13.));
        assert_eq!(topo.face(roof).unwrap().inner_wires().len(), 1);
        assert!(result.evolution.is_complete());
        let history = result
            .boundary_history
            .iter()
            .copied()
            .collect::<std::collections::BTreeMap<_, _>>();
        for &face in &selected {
            for e in face_edges(&topo, face).unwrap() {
                assert_eq!(history[&EntityKey::edge(e.index())], None);
            }
            for v in face_vertices(&topo, face).unwrap() {
                assert_eq!(history[&EntityKey::vertex(v.index())], None);
            }
        }
        let outer = topo.face(roof).unwrap().outer_wire();
        for oe in topo.wire(outer).unwrap().edges() {
            assert!(history[&EntityKey::edge(oe.edge().index())].is_some());
        }
        // Each bilinear tent integrates to one quarter of base area times height.
        let volume = solid_volume(&topo, result.solid, 0.01).unwrap();
        assert!((volume - 16_325.).abs() < 0.1, "volume {volume}");
    }
}

#[test]
fn declines_a_fold_or_a_patch_through_the_bottom_without_mutation() {
    for (peak, fold) in [(13., true), (-1., false)] {
        let (mut topo, solid, roof, selected) = pocket(false, peak, fold);
        let bytes = serialize_solid(&topo, solid).unwrap();
        let counts = |t: &Topology| {
            (
                t.num_solids(),
                t.num_faces(),
                t.num_edges(),
                t.num_vertices(),
            )
        };
        let before = counts(&topo);
        let error = delete_faces(&mut topo, solid, &selected).unwrap_err();
        assert!(
            matches!(&error, OperationsError::DeleteFaces(
                DeleteFacesError::UnsupportedNeighbour { face, detail, .. }
            ) if *face == roof.index() && detail.contains(if fold { "graph" } else { "may meet" })),
            "{error:?}"
        );
        assert_eq!(counts(&topo), before);
        assert_eq!(bytes, serialize_solid(&topo, solid).unwrap());
        assert_eq!(topo.face(roof).unwrap().inner_wires().len(), 1);
    }
}

#[test]
fn a_step_import_restores_the_same_roof_and_consumes_only_the_pocket() {
    let (native, source, _, _) = pocket(false, 13., false);
    let text = write_step(&native, &[source]).unwrap();
    let mut topo = Topology::new();
    let solid = read_step(&text, &mut topo).unwrap()[0];
    let bytes = serialize_solid(&topo, solid).unwrap();
    let selected = feature_faces(&topo, solid);
    assert_eq!(selected.len(), 5);
    let result = delete_faces(&mut topo, solid, &selected).unwrap();
    assert_eq!(result.route, DeleteRoute::Closure);
    assert_eq!(result.evolution.deleted.len(), selected.len());
    assert!(
        selected
            .iter()
            .all(|f| result.evolution.deleted.contains(&f.index()))
    );
    assert_eq!(bytes, serialize_solid(&topo, solid).unwrap());
    let volume = solid_volume(&topo, result.solid, 0.01).unwrap();
    assert!((volume - 16_325.).abs() < 0.1, "volume {volume}");
}

/// Use an affine NURBS here so strict SameParameter can prove all four
/// stored line pcurves on the surviving inner wire.
fn install_roof_traces(
    topo: &mut Topology,
    roof: FaceId,
    kept: &[remus_topology::wire::OrientedEdge],
) {
    use remus_math::{
        curves2d::{Curve2D, Line2D},
        vec::Point2,
    };
    use remus_topology::pcurve::PCurve;

    let knots = vec![0., 0., 40., 40.];
    let net = [0., 40.]
        .into_iter()
        .map(|x| vec![Point3::new(x, 0., 10.), Point3::new(x, 40., 10.)])
        .collect();
    let surface = NurbsSurface::new(1, 1, knots.clone(), knots, net, vec![vec![1.; 2]; 2]).unwrap();
    for e in face_edges(topo, roof).unwrap() {
        topo.remove_pcurve(e, roof).unwrap();
    }
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(surface));
    for oe in kept {
        let edge = topo.edge(oe.edge()).unwrap();
        let uv = |v| {
            let p = topo.vertex(v).unwrap().point();
            Point2::new(p.x(), p.y())
        };
        let a = uv(oe.oriented_start(edge));
        let dir = uv(oe.oriented_end(edge)) - a;
        let pc = PCurve::new(
            Curve2D::Line(Line2D::new(a, dir).unwrap()),
            0.,
            dir.length(),
        );
        topo.set_pcurve_oriented(oe.edge(), roof, oe.is_forward(), pc)
            .unwrap();
    }
}

#[test]
fn deleting_the_second_pocket_preserves_the_first_rim_and_its_pcurves() {
    let mut topo = Topology::new();
    let mut solid = make_box(&mut topo, 40., 40., 10.).unwrap();
    for x in [4., 24.] {
        let tool = make_box(&mut topo, 8., 8., 8.).unwrap();
        transform_solid(&mut topo, tool, &Mat4::translation(x, 16., 5.)).unwrap();
        solid = boolean(&mut topo, BooleanOp::Cut, solid, tool).unwrap();
    }
    let faces = solid_faces(&topo, solid).unwrap();
    let roof = *faces
        .iter()
        .find(|&&f| topo.face(f).unwrap().inner_wires().len() == 2)
        .unwrap();
    let rims = topo.face(roof).unwrap().inner_wires().to_vec();
    let kept = topo.wire(rims[0]).unwrap().edges().to_vec();
    let second = topo.wire(rims[1]).unwrap().edges()[0].edge();
    let right = topo
        .vertex(topo.edge(second).unwrap().start())
        .unwrap()
        .point()
        .x()
        > 20.;
    let selected = faces
        .into_iter()
        .filter(|&f| {
            face_vertices(&topo, f).unwrap().iter().all(|&v| {
                let p = topo.vertex(v).unwrap().point();
                (p.x() > 20.) == right && (15.9..24.1).contains(&p.y())
            })
        })
        .collect::<Vec<_>>();
    assert_eq!(selected.len(), 5);
    install_roof_traces(&mut topo, roof, &kept);
    let bytes = serialize_solid(&topo, solid).unwrap();
    let result = delete_faces(&mut topo, solid, &selected).unwrap();
    assert_eq!(result.route, DeleteRoute::Closure);
    assert_eq!(bytes, serialize_solid(&topo, solid).unwrap());
    let out = solid_faces(&topo, result.solid)
        .unwrap()
        .into_iter()
        .find(|f| matches!(topo.face(*f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    assert_eq!(result.evolution.modified[&roof.index()], vec![out.index()]);
    let remaining = topo.face(out).unwrap().inner_wires();
    assert_eq!(remaining.len(), 1);
    let after = topo.wire(remaining[0]).unwrap().edges();
    assert_eq!(after.len(), 4);
    let history = result
        .boundary_history
        .iter()
        .copied()
        .collect::<std::collections::BTreeMap<_, _>>();
    assert_eq!(history[&EntityKey::edge(second.index())], None);
    for (a, b) in kept.iter().zip(after) {
        assert_eq!(a.is_forward(), b.is_forward());
        assert_eq!(
            history[&EntityKey::edge(a.edge().index())],
            Some(EntityKey::edge(b.edge().index()))
        );
        let start = a.oriented_start(topo.edge(a.edge()).unwrap());
        let target = b.oriented_start(topo.edge(b.edge()).unwrap());
        assert_eq!(
            history[&EntityKey::vertex(start.index())],
            Some(EntityKey::vertex(target.index()))
        );
        let before = topo
            .pcurve_oriented(a.edge(), roof, a.is_forward())
            .unwrap();
        let copied = topo.pcurve_oriented(b.edge(), out, b.is_forward()).unwrap();
        assert_eq!(before.t_start().to_bits(), copied.t_start().to_bits());
        assert_eq!(before.t_end().to_bits(), copied.t_end().to_bits());
        for t in [0., 4., 8.] {
            assert_eq!(before.evaluate(t), copied.evaluate(t));
        }
    }
    let volume = solid_volume(&topo, result.solid, 0.01).unwrap();
    assert!((volume - 15_680.).abs() < 0.01, "volume {volume}");
}

#[test]
fn rational_bilinear_pocket_restores_the_same_hidden_tent() {
    let (mut topo, solid, roof, selected) = pocket(false, 13., false);
    let FaceSurface::Nurbs(n) = topo.face(roof).unwrap().surface() else {
        unreachable!()
    };
    // On a degree-one span these factors only reparameterize each
    // ruling, leaving the physical bilinear patches and volume intact.
    let weights = [1., 2., 3., 2., 1., 2.]
        .map(|u| [2., 1., 2., 1., 2., 1.].map(|v| u * v).to_vec())
        .to_vec();
    let s = NurbsSurface::new(
        1,
        1,
        n.knots_u().to_vec(),
        n.knots_v().to_vec(),
        n.control_points().to_vec(),
        weights,
    )
    .unwrap();
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(s.clone()));
    let out = delete_faces(&mut topo, solid, &selected).unwrap();
    assert_eq!(out.route, DeleteRoute::Closure);
    assert!(
        solid_faces(&topo, out.solid)
            .unwrap()
            .iter()
            .any(|&f| matches!(topo.face(f).unwrap().surface(),FaceSurface::Nurbs(n) if n==&s))
    );
    let volume = solid_volume(&topo, out.solid, 0.01).unwrap();
    assert!((volume - 16_325.).abs() < 0.1, "volume {volume}");
}

#[test]
fn refuses_a_hidden_span_that_loses_its_normalized_weights() {
    let (mut topo, solid, roof, selected) = pocket(false, 13., false);
    let FaceSurface::Nurbs(n) = topo.face(roof).unwrap().surface() else {
        unreachable!()
    };
    let mut weights = vec![vec![1.; 6]; 6];
    weights[0].fill(2_f64.powi(600));
    weights[2].fill(2_f64.powi(-600));
    weights[3].fill(2_f64.powi(-600));
    let s = NurbsSurface::new(
        1,
        1,
        n.knots_u().to_vec(),
        n.knots_v().to_vec(),
        n.control_points().to_vec(),
        weights,
    )
    .unwrap();
    assert_eq!((s.weights()[2][0] / s.max_weight()).to_bits(), 0);
    topo.face_mut(roof)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(s));
    let before = serialize_solid(&topo, solid).unwrap();
    let err = delete_faces(&mut topo, solid, &selected).unwrap_err();
    assert!(matches!(
        err,
        OperationsError::DeleteFaces(DeleteFacesError::UnsupportedNeighbour { .. })
    ));
    assert_eq!(before, serialize_solid(&topo, solid).unwrap());
    let err = delete_faces(&mut topo, solid, &[roof]).unwrap_err();
    assert!(matches!(
        err,
        OperationsError::DeleteFaces(DeleteFacesError::InvalidSelection { .. })
    ));
    assert_eq!(before, serialize_solid(&topo, solid).unwrap());
}
