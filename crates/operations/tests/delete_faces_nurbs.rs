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
