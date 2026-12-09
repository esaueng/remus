//! `shell` placed its inner skin from outer points rounded to a 1e-7
//! absolute grid, so small parts measured off (B367).
//!
//! Phase 2 of `shell_op.rs` keys each outer vertex by `quantize_pt`
//! (`tol.linear` = 1e-7 absolute) to pool the normals of the faces meeting
//! there, and passed `compute_miter_offset` the point rebuilt from that key
//! rather than the outer point stored under it. Every miter-placed inner
//! vertex carried up to 5e-8 per coordinate of rounding whatever the part's
//! size: the B365 pocketed cylinder hollowed closed at 0.05 read
//! `solid_volume` 4.5e-5 relative high at scale 1e-3, 2.7e-7 at 1e-2,
//! 4.4e-8 at 1 and 2e-11 at 1e3, while `mass_properties`, which integrates
//! the exact carriers, read the closed form at every scale. In a turned
//! frame the same rounding scattered each rim's arcs by 7e-8 to 8.4e-8 along
//! the axis, put planar vertices 9e-8 off their planes and moved inner
//! planes and their boundaries by 2e-8 to 4e-8 against the cylinders they
//! touch, so the B369 crossing check refused legal contacts at 1e-3
//! depending on the turn about z. Fix: the miter starts from the stored
//! outer point, as the coaxial-bore repair beside it already did.

#![allow(clippy::unwrap_used, clippy::expect_used, missing_docs)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::make_cylinder;
use remus_operations::shell_op::shell;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

/// The B365 pocketed cylinder (r6 h6, a blind r1.5 pocket from its top
/// centred 4.27 off the axis, floor at z = 2.5) at scale `s`, placed by `m`.
fn pocket(topo: &mut Topology, s: f64, m: Mat4) -> SolidId {
    let stock = make_cylinder(topo, 6.0 * s, 6.0 * s).unwrap();
    let tool = make_cylinder(topo, 1.5 * s, 6.0 * s).unwrap();
    transform_solid(topo, tool, &Mat4::translation(-4.0 * s, -1.5 * s, 2.5 * s)).unwrap();
    let body = boolean(topo, BooleanOp::Cut, stock, tool).unwrap();
    transform_solid(topo, body, &m).unwrap();
    body
}

/// Closed form of the pocketed cylinder hollowed closed at `t` (below half
/// its 0.228 wall), at scale 1: the outer wall offset to `6 - t` over
/// `[t, 6 - t]`, less the pocket widened to `1.5 + t` from its floor
/// lowered to `2.5 - t` up to the cavity's top at `6 - t`.
fn hollow_volume(t: f64) -> f64 {
    let source = PI * 6.0f64.powi(2) * 6.0 - PI * 1.5f64.powi(2) * 3.5;
    let cavity = PI * (6.0 - t).powi(2) * (6.0 - 2.0 * t) - PI * (1.5 + t).powi(2) * 3.5;
    source - cavity
}

/// The row's exit: hollowed closed at 0.05, the pocketed cylinder reads its
/// closed form by `solid_volume` (from the skin's vertices) as well as by
/// `mass_properties` at every scale from 1e-3 to 1e3, in place, off the
/// origin and turned.
#[test]
fn pocket_hollow_measures_its_closed_form_at_every_scale() {
    for s in [1e-3, 1e-2, 1.0, 1e3] {
        for (place, m) in [
            ("in place", Mat4::identity()),
            ("moved", Mat4::translation(1e3 * s, -2e3 * s, 5e2 * s)),
            (
                "turned",
                Mat4::translation(3e2 * s, 1e2 * s, -4e2 * s)
                    * Mat4::rotation_x(0.7)
                    * Mat4::rotation_z(-1.1),
            ),
        ] {
            let what = format!("pocket s={s} {place}");
            let mut topo = Topology::new();
            let body = pocket(&mut topo, s, m);
            let hollow = shell(&mut topo, body, 0.05 * s, &[]).expect(&what);
            let expected = hollow_volume(0.05) * s.powi(3);
            let v = solid_volume(&topo, hollow, 1e-3 * s).unwrap();
            assert!(
                (v - expected).abs() < 1e-9 * expected,
                "{what}: solid_volume {v} vs {expected}"
            );
            let mass = mass_properties(&topo, hollow).unwrap().mass;
            assert!(
                (mass - expected).abs() < 1e-9 * expected,
                "{what}: mass {mass} vs {expected}"
            );
        }
    }
}
