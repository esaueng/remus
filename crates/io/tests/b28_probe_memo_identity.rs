//! B28 strict-validation probes under the opt-in face-integral cache.
//!
//! The orientation probe may be answered from
//! `remus_check::properties::face_cache` once an application enables it (the
//! WASM kernel does). The cache keys faces by content, so the probes must
//! agree — verdict, shell, Gauss order and face count exactly — whether the
//! cache is off, cold, warm, or serving a deserialized copy of the body in a
//! fresh topology, the way a consumer's short-lived probe kernel validates
//! it; the face areas exactly too.
//!
//! The signed volume is the one reading allowed to move, and only in its
//! last bits: a face whose content is a rigid translation of one integrated
//! before (a patterned hole, a repeated blend) reads that face's volume term
//! re-expressed by its vector area instead of integrating again, which
//! regroups the same sum. So the cached probes are compared with the
//! uncached one at relative 1e-12 — the tolerance the recorded values were
//! already pinned at, far below the 1e-9 × diag³ floor the verdict reads —
//! and with each other bit for bit (warm and copy replay the cold pass).
//! The signed volumes are also pinned against the values recorded before
//! the cache and the first-order NURBS solve landed (relative 1e-12: platform
//! `libm` may move the last bits of the analytic faces). The hammer holder's
//! was re-recorded when the fixed rule was aligned to NURBS knot spans
//! (B131): 50 245.521 289 691 05 before, 2.2e-7 off the converged adaptive
//! volume 50 245.532 161 522 77 that it now meets to 4e-17. It was
//! re-recorded again (50 245.219 468 574 97 before, 4.1e-11 lower) when the
//! trimmed rule began laying NURBS edges along a carrier's own iso curves as
//! chords: three faces' outlines lost the projection noise of 128 dense
//! samples, and the one that moved most (6e-7 of its area) now sits about
//! ten times closer to the limit of its ever finer meshes. It was
//! re-recorded once more (50 245.219 470 636 64 before, 1.73e-3 lower) when
//! the probe began reading cylinder and cone faces with fitted trims on
//! their own boundary: its eight such faces had read 128-sample trim
//! polygons, 9e-5 to 2.3e-3 off an independent quadrature of their stored
//! boundary that they now meet to 3e-12 (checked below); every other face's
//! term is unchanged. It was re-recorded again (50 245.217 741 724 84
//! before, 7.4e-3 higher) when every reading of a sampled trim began ending
//! its spans on smooth limits through the samples rather than their chords
//! (RFC 0011 stage 2). Read at 256 to 2048 trim samples, both the chord and
//! the limit readings converge to 50 245.236 12; at the 128 samples the
//! probe reads, the chords sat 3.7e-7 below it and the limits sat 2.2e-7
//! below. It was re-recorded again (50 245.225 159 181 03 before, 2.2e-3
//! higher) when sphere faces bounded by latitudes and meridians of one frame
//! began reading their exact `(u, v)` polygon, poles included (#2303): the
//! holder's four octant faces, three quarter great circles meeting at right
//! angles, had read the corner at their pole cut off, 2.5e-5 short of their
//! closed form πr²/2 = 14.137 166 941 154 07 (r = 3), which they now meet to
//! 2e-14. Every other face's term is unchanged, and the probe now sits
//! 1.7e-7 below the converged 50 245.236 12.

#![allow(clippy::expect_used, clippy::unwrap_used)]

#[path = "../../operations/tests/fitted_face_oracle/mod.rs"]
mod fitted_face_oracle;

use remus_check::properties::face_cache::{
    enable_thread_face_cache, set_thread_face_cache_limits, thread_face_cache_stats,
};
use remus_io::arena_io::{deserialize_solids, serialize_solids};
use remus_io::step::reader::read_step;
use remus_operations::measure::face_area;
use remus_operations::validate::{ValidationOptions, validate_solid_with_budget_probes};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

/// Fixture, then (faces, signed volume) of its one measured outer shell.
const FIXTURES: [(&str, &str, usize, f64); 4] = [
    (
        "hammer holder",
        include_str!("data/shapr3d_hammer_holder.step"),
        160,
        50_245.227_377_378_08,
    ),
    (
        "bored plate",
        include_str!("data/openzcad_a_export_bored_plate.step"),
        7,
        8_814.601_836_602_664,
    ),
    (
        "analytic fillet plate",
        include_str!("data/openzcad_e_analytic_fillet_plate.step"),
        10,
        9_522.743_338_823_033,
    ),
    (
        "NURBS fillet plate",
        include_str!("data/openzcad_e_nurbs_fillet_plate.step"),
        10,
        9_499.999_999_999_985,
    ),
];

struct CacheOff;

impl Drop for CacheOff {
    fn drop(&mut self) {
        set_thread_face_cache_limits(0, 0);
    }
}

type Reading = (String, Vec<(usize, usize, usize, u64)>, Vec<u64>);

fn read(topo: &Topology, solid: SolidId) -> Reading {
    let (report, probes) =
        validate_solid_with_budget_probes(topo, solid, &ValidationOptions::default())
            .expect("strict validation runs");
    let areas = solid_faces(topo, solid)
        .expect("faces")
        .into_iter()
        .map(|face| face_area(topo, face, 0.08).expect("face area").to_bits())
        .collect();
    (
        format!("{report:?}"),
        probes
            .shells
            .iter()
            .map(|p| (p.shell, p.order, p.faces, p.signed_volume.to_bits()))
            .collect(),
        areas,
    )
}

/// Report, probe shells/orders/face counts and face areas exactly; the
/// signed volume to relative 1e-12 (see the module docs).
fn assert_agrees(cached: &Reading, uncached: &Reading, label: &str) {
    assert_eq!(cached.0, uncached.0, "{label}: report");
    assert_eq!(cached.2, uncached.2, "{label}: face areas");
    assert_eq!(cached.1.len(), uncached.1.len(), "{label}: probes");
    for (c, u) in cached.1.iter().zip(&uncached.1) {
        assert_eq!((c.0, c.1, c.2), (u.0, u.1, u.2), "{label}: probe");
        let (c, u) = (f64::from_bits(c.3), f64::from_bits(u.3));
        assert!(
            (c - u).abs() <= u.abs() * 1e-12,
            "{label}: signed volume {c} vs uncached {u}"
        );
    }
}

#[test]
fn b28_probes_are_identical_with_the_face_cache() {
    set_thread_face_cache_limits(0, 0);
    let _off = CacheOff;
    let order = remus_check::properties::PropertiesOptions::default().gauss_order;
    for (label, step, faces, signed) in FIXTURES {
        let mut topo = Topology::new();
        let solids = read_step(step, &mut topo).expect("import");
        assert_eq!(solids.len(), 1, "{label}");
        let solid = solids[0];

        set_thread_face_cache_limits(0, 0);
        let uncached = read(&topo, solid);
        assert!(!uncached.0.contains("Error"), "{label}: strictly valid");
        assert_eq!(uncached.1.len(), 1, "{label}: one measured shell");
        let (shell, probe_order, probe_faces, bits) = uncached.1[0];
        assert_eq!(
            (shell, probe_order, probe_faces),
            (0, order, faces),
            "{label}"
        );
        let measured = f64::from_bits(bits);
        assert!(
            (measured - signed).abs() <= signed.abs() * 1e-12,
            "{label}: signed volume {measured} moved from the recorded {signed}"
        );
        // The faces read on their fitted boundary: eight on the hammer
        // holder, none on the plates.
        let fitted = fitted_face_oracle::assert_fitted_faces_match(&topo, solid, 1e-9);
        assert_eq!(fitted, usize::from(label == "hammer holder") * 8, "{label}");

        enable_thread_face_cache();
        let cold = read(&topo, solid);
        let before_warm = thread_face_cache_stats();
        let warm = read(&topo, solid);
        let after_warm = thread_face_cache_stats();
        assert_agrees(&cold, &uncached, &format!("{label}: cold cache"));
        assert_eq!(warm, cold, "{label}: warm cache replays the cold pass");
        assert_eq!(
            after_warm.misses, before_warm.misses,
            "{label}: warm must hit"
        );

        // A deserialized copy in a fresh topology is the same content.
        let bytes = serialize_solids(&topo, &[solid]).expect("serialize");
        let mut copy = Topology::new();
        let copied = deserialize_solids(&bytes, &mut copy).expect("deserialize")[0];
        let before_copy = thread_face_cache_stats();
        assert_eq!(
            read(&copy, copied),
            cold,
            "{label}: deserialized copy replays the cold pass"
        );
        assert_eq!(
            thread_face_cache_stats().misses,
            before_copy.misses,
            "{label}: the copy must hit"
        );
    }
}
