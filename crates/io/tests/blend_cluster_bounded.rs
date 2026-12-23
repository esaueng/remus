//! Blend-group recognition with bounded rolling-ball members (imported
//! feature editing, phase 4b), on files read back with no history. Every
//! face of each solid seeds a recognition.
//!
//! - The R10 pipe tee fixture (`data/pipe-tee-10-mm-fillet.step`) and the
//!   tee filleted fresh at R4 and round-tripped through STEP: the run-out
//!   bands, which no exact or measured read proves, are read within their
//!   bound, so every group that reaches one now gets as far as its sharp
//!   edge and refuses there (`NoSharpForm`: the two walls cross in a curve
//!   with no line or circle form), never on an unrecognized band.
//! - The hammer holder (`data/shapr3d_hammer_holder.step`), the Gentle-Gecko
//!   fillet (`data/Gentle-Gecko-W-Fillet.step`) and the OpenZCAD NURBS
//!   fillet plate (`data/openzcad_e_nurbs_fillet_plate.step`): their groups
//!   are recognized and refused as before; no member is bounded. The hammer
//!   holder's R8 rounds turn off their cylinders near their run-out tips and
//!   stay unrecognized, refused by name.
//! - A bounded member fails closed in every removal: see
//!   `blend_face::tests::a_bounded_round_joins_its_group_and_removal_refuses_it`.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::unwrap_used
)]

use std::collections::BTreeMap;

use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_operations::OperationsError;
use remus_operations::blend_cluster::{BlendClusterError, recognize_blend_cluster};
use remus_operations::blend_face::{BlendFaceTier, recognize_blend_faces};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::query::filter_filletable_edges;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

/// What recognition seeded at each face of `solid` gave, by face.
fn outcomes(
    topo: &Topology,
    solid: SolidId,
) -> BTreeMap<FaceId, Result<Vec<String>, BlendClusterError>> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| {
            let outcome = match recognize_blend_cluster(topo, solid, face) {
                Ok(cluster) => Ok(cluster
                    .members
                    .iter()
                    .map(|member| {
                        assert!(!member.form.is_bounded(), "{member:?}");
                        format!("{:?}", member.form)
                    })
                    .collect()),
                Err(OperationsError::BlendCluster(error)) => Err(error),
                Err(other) => panic!("face {}: {other}", face.index()),
            };
            (face, outcome)
        })
        .collect()
}

/// Counts of outcomes by code (`ok` for a recognized group).
fn tally(
    outcomes: &BTreeMap<FaceId, Result<Vec<String>, BlendClusterError>>,
) -> BTreeMap<&'static str, usize> {
    let mut counts = BTreeMap::new();
    for outcome in outcomes.values() {
        let code = outcome
            .as_ref()
            .map_or_else(BlendClusterError::code, |_| "ok");
        *counts.entry(code).or_default() += 1;
    }
    counts
}

/// Every group of the tee that reaches a run-out band reads it within its
/// bound and refuses at its sharp edge, naming a band; none refuses on an
/// unrecognized band.
fn tee_groups_reach_their_sharp_edge(topo: &Topology, solid: SolidId, tier: BlendFaceTier) {
    let bands: Vec<FaceId> = recognize_blend_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|result| {
            let reading = result.unwrap();
            assert_eq!(reading.tier, tier, "{reading:?}");
            reading.face
        })
        .collect();
    assert_eq!(bands.len(), 2);
    let outcomes = outcomes(topo, solid);
    for (face, outcome) in &outcomes {
        println!("face {}: {outcome:?}", face.index());
        match outcome {
            Err(BlendClusterError::NoDependentBlends { .. }) => {}
            Err(BlendClusterError::NoSharpForm { face, .. }) => {
                assert!(
                    bands.iter().any(|band| band.index() == *face),
                    "{outcome:?}"
                );
            }
            _ => panic!("face {}: {outcome:?}", face.index()),
        }
    }
    // Both bands, and the walls they roll on, reach them.
    for band in &bands {
        assert!(
            matches!(outcomes[band], Err(BlendClusterError::NoSharpForm { .. })),
            "band {}",
            band.index()
        );
    }
    assert!(tally(&outcomes)["blend-cluster-no-sharp-form"] >= 4);
}

#[test]
fn the_r10_tee_fixtures_groups_read_its_bands_within_their_bound() {
    let mut topo = Topology::new();
    let solids = read_step(include_str!("data/pipe-tee-10-mm-fillet.step"), &mut topo).unwrap();
    tee_groups_reach_their_sharp_edge(&topo, solids[0], BlendFaceTier::Approximate);
}

#[test]
fn a_fresh_r4_tees_groups_read_its_bands_within_their_bound() {
    let mut topo = Topology::new();
    let solid = read_step(include_str!("data/pipe-tee.step"), &mut topo).unwrap()[0];
    let edges: Vec<_> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(),
                EdgeCurve::Ellipse(ellipse) if (ellipse.semi_minor() - 15.0).abs() < 1e-9)
        })
        .collect();
    let edges = filter_filletable_edges(&topo, solid, &edges).unwrap();
    let filleted = fillet_cascade(&mut topo, solid, &edges, 4.0).unwrap().solid;
    let text = write_step(&topo, &[filleted]).unwrap();
    let mut reread = Topology::new();
    let solids = read_step(&text, &mut reread).unwrap();
    tee_groups_reach_their_sharp_edge(&reread, solids[0], BlendFaceTier::Recognized);
}

#[test]
fn the_hammer_holders_groups_are_unchanged_and_its_r8_rounds_refused_by_name() {
    let mut topo = Topology::new();
    let solids = read_step(include_str!("data/shapr3d_hammer_holder.step"), &mut topo).unwrap();
    let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
    let mut not_tangent = 0;
    for &solid in &solids {
        let outcomes = outcomes(&topo, solid);
        for outcome in outcomes.values() {
            if let Err(BlendClusterError::UnrecognizedMember { reason, .. }) = outcome
                && reason.contains("past the tangency limit")
            {
                not_tangent += 1;
            }
            if let Ok(forms) = outcome {
                assert_eq!(forms, &["Cone".to_owned()], "{outcome:?}");
            }
        }
        for (code, count) in tally(&outcomes) {
            *counts.entry(code).or_default() += count;
        }
    }
    println!("{counts:?}, {not_tangent} refused on a not-tangent round");
    assert_eq!(counts["ok"], 4);
    assert_eq!(counts["blend-cluster-no-blends"], 41);
    assert_eq!(counts["blend-cluster-unrecognized-member"], 115);
    assert!(not_tangent >= 4);
}

#[test]
fn the_gecko_and_nurbs_plate_groups_are_unchanged() {
    let mut topo = Topology::new();
    let gecko = read_step(include_str!("data/Gentle-Gecko-W-Fillet.step"), &mut topo).unwrap();
    let counts = tally(&outcomes(&topo, gecko[0]));
    assert_eq!(counts["ok"], 11, "{counts:?}");
    assert_eq!(counts["blend-cluster-no-blends"], 4, "{counts:?}");
    let mut topo = Topology::new();
    let plate = read_step(
        include_str!("data/openzcad_e_nurbs_fillet_plate.step"),
        &mut topo,
    )
    .unwrap();
    let counts = tally(&outcomes(&topo, plate[0]));
    assert_eq!(counts["blend-cluster-unrecognized-member"], 8, "{counts:?}");
    assert_eq!(counts["blend-cluster-no-blends"], 2, "{counts:?}");
}
