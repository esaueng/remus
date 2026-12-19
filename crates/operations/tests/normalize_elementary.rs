//! Normalization to elementary carriers (imported feature editing, Layer 1)
//! through the operations layer: NURBS bodies come back as planes,
//! cylinders and cones with their volume, validity and outward normals; a
//! face whose parameters run the other way is flipped to keep facing out;
//! a fit that is not exact stays NURBS; the journaled edit keeps every
//! persistent reference; a refusal changes nothing.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;
use remus_operations::heal::{
    DeviationBound, NormalizeOptions, convert_to_bspline, normalize_to_elementary,
};
use remus_operations::journal_ops::{
    begin_scoped, normalize_to_elementary_journaled, solid_entity_keys,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::query::effective_face_normal;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKind;
use remus_topology::naming::{PersistentRef, Provenance, Resolution, resolve};
use remus_topology::solid::SolidId;

fn kinds(topo: &Topology, solid: SolidId) -> Vec<&'static str> {
    solid_faces(topo, solid)
        .unwrap()
        .iter()
        .map(|&face| topo.face(face).unwrap().surface().type_tag())
        .collect()
}

/// A point inside a NURBS face: its carrier at the middle of the domain.
fn point_on(topo: &Topology, face: FaceId) -> Point3 {
    let FaceSurface::Nurbs(nurbs) = topo.face(face).unwrap().surface() else {
        panic!("{face:?} is not NURBS");
    };
    let middle = |knots: &[f64]| 0.5 * (knots[0] + knots[knots.len() - 1]);
    nurbs.evaluate(middle(nurbs.knots_u()), middle(nurbs.knots_v()))
}

#[test]
fn a_bspline_cylinder_comes_back_exact() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1.5, 4.0).unwrap();
    let exact = std::f64::consts::PI * 1.5 * 1.5 * 4.0;
    convert_to_bspline(&mut topo, solid).unwrap();
    assert!(kinds(&topo, solid).iter().all(|kind| *kind == "nurbs"));

    let report = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();

    let mut carriers: Vec<_> = report.faces.iter().map(|face| face.carrier).collect();
    remus_math::compact_sort::CompactSort::compact_sort_unstable(&mut carriers[..]);
    assert_eq!(carriers, ["cylinder", "plane", "plane"]);
    assert!(report.declined_faces.is_empty());
    assert!(!report.edges.is_empty());
    assert!(report.max_deviation() <= report.tolerance);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let volume = solid_volume(&topo, solid, 0.01).unwrap();
    assert!((volume - exact).abs() < 1e-9 * exact, "{volume} vs {exact}");
}

#[test]
fn a_face_whose_parameters_run_the_other_way_is_flipped_to_face_out() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1.5, 4.0).unwrap();
    let exact = std::f64::consts::PI * 1.5 * 1.5 * 4.0;
    convert_to_bspline(&mut topo, solid).unwrap();
    let lateral = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            let FaceSurface::Nurbs(nurbs) = topo.face(face).unwrap().surface() else {
                return false;
            };
            nurbs
                .weights()
                .iter()
                .flatten()
                .any(|w| (w - 1.0).abs() > 1e-9)
        })
        .expect("the converted cylinder wall is rational");
    // Exchange the wall's parameters, which turns its natural normal
    // inward, and reverse the face so it still faces out.
    let outward = {
        let p = point_on(&topo, lateral);
        (p, effective_face_normal(&topo, lateral, p).unwrap())
    };
    {
        let FaceSurface::Nurbs(nurbs) = topo.face(lateral).unwrap().surface().clone() else {
            unreachable!()
        };
        let points = nurbs.control_points();
        let weights = nurbs.weights();
        let exchanged = NurbsSurface::new(
            nurbs.degree_v(),
            nurbs.degree_u(),
            nurbs.knots_v().to_vec(),
            nurbs.knots_u().to_vec(),
            (0..points[0].len())
                .map(|j| points.iter().map(|row| row[j]).collect())
                .collect(),
            (0..weights[0].len())
                .map(|j| weights.iter().map(|row| row[j]).collect())
                .collect(),
        )
        .unwrap();
        // Wires run relative to the carrier's natural side, so the face's
        // wires turn with its flag.
        let face = topo.face_mut(lateral).unwrap();
        face.set_surface(FaceSurface::Nurbs(exchanged));
        face.compose_orientation(true);
        topo.reverse_face_boundaries(&[lateral]).unwrap();
    }
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let still_out = effective_face_normal(&topo, lateral, outward.0).unwrap();
    assert!(
        still_out.dot(outward.1) > 0.99,
        "the fixture still faces out"
    );

    let report = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();

    let wall = report
        .faces
        .iter()
        .find(|face| face.face == lateral)
        .expect("the wall is a cylinder again");
    assert_eq!(wall.carrier, "cylinder");
    assert!(wall.flipped, "a cylinder's natural normal points out");
    assert!(matches!(
        topo.face(lateral).unwrap().surface(),
        FaceSurface::Cylinder(_)
    ));
    let now = effective_face_normal(&topo, lateral, outward.0).unwrap();
    assert!(now.dot(outward.1) > 0.99, "{now:?} vs {:?}", outward.1);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    let volume = solid_volume(&topo, solid, 0.01).unwrap();
    assert!((volume - exact).abs() < 1e-9 * exact, "{volume} vs {exact}");
}

#[test]
fn a_sampled_cone_wall_that_is_not_a_cone_stays_nurbs() {
    let mut topo = Topology::new();
    let solid = make_cone(&mut topo, 2.0, 1.0, 3.0).unwrap();
    convert_to_bspline(&mut topo, solid).unwrap();
    let before = solid_volume(&topo, solid, 0.01).unwrap();

    let report = normalize_to_elementary(&mut topo, solid, NormalizeOptions::default()).unwrap();

    // The converter's cone wall is an approximation farther from any cone
    // than the tolerance: it keeps its NURBS, the caps become planes.
    assert!(kinds(&topo, solid).contains(&"nurbs"));
    assert!(report.faces.iter().all(|face| face.carrier == "plane"));
    assert!(
        report
            .faces
            .iter()
            .all(|face| face.bound == DeviationBound::ControlNet)
    );
    // The NURBS wall is read by quadrature against its rims, which are
    // exact circles now: the reading moves within its own error, far
    // inside the fit's 0.6 % departure from the cone.
    let after = solid_volume(&topo, solid, 0.01).unwrap();
    assert!(
        (after - before).abs() < 1e-5 * before,
        "{after} vs {before}"
    );
}

#[test]
fn the_journaled_edit_keeps_every_reference() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 20.0, 30.0).unwrap();
    convert_to_bspline(&mut topo, solid).unwrap();
    let keys = solid_entity_keys(&topo, solid).unwrap();
    let pending = begin_scoped(&mut topo, "imported", &[solid]).unwrap();
    let mut draft = remus_topology::journal::EvolutionDraft::construction();
    for &key in &keys {
        draft.push(
            key,
            remus_topology::journal::EventDraft::Generated {
                sources: Vec::new(),
            },
        );
    }
    let anchor = topo.journal_record_evolution(pending, draft).unwrap();

    let journaled =
        normalize_to_elementary_journaled(&mut topo, solid, NormalizeOptions::default()).unwrap();

    assert_eq!(journaled.report.faces.len(), 6);
    assert!(kinds(&topo, solid).iter().all(|kind| *kind == "plane"));
    for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
        let count = keys.iter().filter(|key| key.kind == kind).count();
        for index in 0..count {
            match resolve(&topo, &PersistentRef::operation_output(anchor, kind, index)) {
                Resolution::Bound {
                    entity,
                    provenance: Provenance::Construction,
                } => assert!(keys.contains(&entity), "{kind:?}/{index} -> {entity:?}"),
                other => panic!("normalization lost {kind:?}/{index}: {other:?}"),
            }
        }
    }
    let volume = solid_volume(&topo, solid, 0.01).unwrap();
    assert!((volume - 6000.0).abs() < 1e-9 * 6000.0, "{volume}");
}

#[test]
fn a_refused_journaled_edit_changes_nothing() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 20.0, 30.0).unwrap();
    convert_to_bspline(&mut topo, solid).unwrap();
    let history = topo.journal().snapshot();
    let before = kinds(&topo, solid);

    let result = normalize_to_elementary_journaled(
        &mut topo,
        solid,
        NormalizeOptions {
            tolerance: Some(-1.0),
        },
    );

    assert!(result.is_err());
    assert_eq!(kinds(&topo, solid), before);
    assert_eq!(topo.journal().snapshot(), history);
}
