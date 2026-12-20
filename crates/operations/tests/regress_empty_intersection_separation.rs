//! Exact-only intersections of operands apart by a clear gap while their
//! world bounding boxes overlap. The general pipeline's shell assembly
//! selected no faces and the result was refused; the separation
//! certificates now return the empty solid. Each case's oracle is the
//! configuration's closed form: a centre distance against radii, an axis
//! distance against radii, a torus's hole radius. The certificates are lower
//! bounds past the tolerance and the operands' stored uncertainty, so
//! operands that touch (at a point, along a line, round a circle) or come
//! within the tolerance are not certified: they keep the pipeline's own
//! answer, which is never an overlap's empty solid. Overlaps a hair past
//! contact (`1e-6`, `5e-8`, `1.2e-7` on a bar `2e7` long, `2e-5` past loose
//! vertices) and containment must never come back empty, in either operand
//! order and in every placement.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::{solid_bounding_box, solid_volume};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::{SolidId, Topology};

/// Placements applied to both operands: none, a turn and shift, and a turn
/// and shift far from the origin.
fn placements() -> [Mat4; 3] {
    [
        Mat4::identity(),
        Mat4::translation(13.7, -4.2, 8.1)
            * Mat4::rotation_z(0.7)
            * Mat4::rotation_x(0.4)
            * Mat4::rotation_y(-1.1),
        Mat4::translation(1.0e5, -3.0e4, 2.0e4) * Mat4::rotation_x(0.38) * Mat4::rotation_y(0.69),
    ]
}

fn place(topo: &mut Topology, solid: SolidId, m: &Mat4) {
    if *m != Mat4::identity() {
        transform_solid(topo, solid, m).unwrap();
    }
}

/// What the intersection must be.
#[derive(Debug, Clone, Copy)]
enum Expect {
    /// Interiors are apart: the empty solid.
    Empty,
    /// Interiors touch at a point, along a line or round a circle, or are
    /// apart by less than the tolerance: no certificate decides it, and the
    /// exact pipeline refuses, as it did before the certificates, leaving
    /// the arena as it was. Only where the world boxes themselves touch
    /// (the identity placement of the cone on the box) may the existing box
    /// shortcut answer with the empty solid instead.
    Contact,
    /// Interiors overlap: never the empty solid (a refusal is allowed for
    /// slivers the exact pipeline cannot build).
    NotEmpty,
    /// Interiors overlap by this closed-form volume: built and measured.
    Volume(f64),
}

/// Builds both operands for each placement and checks the intersection in
/// both orders.
fn check(build: impl Fn(&mut Topology) -> (SolidId, SolidId), expect: Expect, label: &str) {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let mut boxes_overlap = false;
    for (index, m) in placements().iter().enumerate() {
        let mut topo = Topology::new();
        let (a, b) = build(&mut topo);
        place(&mut topo, a, m);
        place(&mut topo, b, m);
        let ba = solid_bounding_box(&topo, a).unwrap();
        let bb = solid_bounding_box(&topo, b).unwrap();
        boxes_overlap |= ba.intersects(bb);
        // The pipeline's own box shortcut reads boxes apart within the
        // tolerance as separated.
        let boxes_touch = [
            bb.min.x() - ba.max.x(),
            ba.min.x() - bb.max.x(),
            bb.min.y() - ba.max.y(),
            ba.min.y() - bb.max.y(),
            bb.min.z() - ba.max.z(),
            ba.min.z() - bb.max.z(),
        ]
        .into_iter()
        .any(|gap| gap > -1e-7);
        for (x, y) in [(a, b), (b, a)] {
            let before = live_counts(&topo);
            let result = boolean_with_context(&mut topo, BooleanOp::Intersect, x, y, &ctx);
            match expect {
                Expect::Contact => match result {
                    Ok(out) if boxes_touch => {
                        assert!(topo.is_empty_solid(out.solid), "{label}: not empty");
                    }
                    Err(OperationsError::ExactOnlyUnattainable) => {
                        assert_eq!(live_counts(&topo), before, "{label}: the arena changed");
                    }
                    other => panic!(
                        "{label} placement {index}: {:?}",
                        other.map(|out| topo.is_empty_solid(out.solid))
                    ),
                },
                Expect::Empty => {
                    let out = result.unwrap_or_else(|e| {
                        panic!("{label} placement {index}: refused: {e}");
                    });
                    assert!(
                        topo.is_empty_solid(out.solid),
                        "{label} placement {index}: not empty"
                    );
                }
                Expect::NotEmpty => {
                    if let Ok(out) = result {
                        assert!(
                            !topo.is_empty_solid(out.solid),
                            "{label} placement {index}: an overlap came back empty"
                        );
                    }
                }
                Expect::Volume(volume) => {
                    let out = result.unwrap_or_else(|e| {
                        panic!("{label} placement {index}: refused: {e}");
                    });
                    assert!(!topo.is_empty_solid(out.solid), "{label}: empty");
                    let v = solid_volume(&topo, out.solid, 0.001).unwrap();
                    // The overlap's own measurement (trimmed sphere faces
                    // read within about 1e-4), not the certificate, sets the
                    // bound.
                    assert!(
                        (v - volume).abs() <= 1e-3 * volume,
                        "{label} placement {index}: volume {v} vs {volume}"
                    );
                }
            }
        }
    }
    if matches!(expect, Expect::Empty) {
        // The certificate is needed: world bounds alone do not separate the
        // operands in some placement.
        assert!(boxes_overlap, "{label}: boxes apart in every placement");
    }
}

fn live_counts(topo: &Topology) -> [usize; 6] {
    [
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    ]
}

fn sphere_at(topo: &mut Topology, radius: f64, x: f64, y: f64, z: f64) -> SolidId {
    let s = make_sphere(topo, radius, 32).unwrap();
    place(topo, s, &Mat4::translation(x, y, z));
    s
}

/// Volume of the lens two balls of radii `r1`, `r2` with centres `d` apart
/// share.
fn lens_volume(r1: f64, r2: f64, d: f64) -> f64 {
    let h = r1 + r2 - d;
    PI * h
        * h
        * (d * d + 2.0 * d * r2 - 3.0 * r2 * r2 + 2.0 * d * r1 + 6.0 * r1 * r2 - 3.0 * r1 * r1)
        / (12.0 * d)
}

#[test]
fn spheres_apart_touching_and_overlapping() {
    // Centres on a diagonal, so the boxes overlap for every gap below.
    let (r1, r2) = (3.0, 2.0);
    let unit = 1.0 / 3.0_f64.sqrt();
    for (gap, expect) in [
        (0.25, Expect::Empty),
        (1e-9, Expect::Contact),
        (0.0, Expect::Contact),
        (-1e-6, Expect::NotEmpty),
        (-0.5, Expect::Volume(lens_volume(r1, r2, r1 + r2 - 0.5))),
    ] {
        let d = (r1 + r2 + gap) * unit;
        check(
            |t| (sphere_at(t, r1, 0.0, 0.0, 0.0), sphere_at(t, r2, d, d, d)),
            expect,
            &format!("spheres gap {gap}"),
        );
    }
}

#[test]
fn sphere_at_a_box_corner_and_edge() {
    // A unit cube's corner (1, 1, 1); a ball of radius 0.8 out along the
    // diagonal, and one out across the edge x = y = 1.
    let r = 0.8;
    let unit = 1.0 / 3.0_f64.sqrt();
    let across = 1.0 / 2.0_f64.sqrt();
    for (gap, expect) in [
        (0.01, Expect::Empty),
        (0.0, Expect::Contact),
        (-1e-6, Expect::NotEmpty),
    ] {
        let c = 1.0 + (r + gap) * unit;
        check(
            |t| {
                (
                    make_box(t, 1.0, 1.0, 1.0).unwrap(),
                    sphere_at(t, r, c, c, c),
                )
            },
            expect,
            &format!("corner gap {gap}"),
        );
        let e = 1.0 + (r + gap) * across;
        check(
            |t| {
                (
                    make_box(t, 1.0, 1.0, 1.0).unwrap(),
                    sphere_at(t, r, e, e, 0.5),
                )
            },
            expect,
            &format!("edge gap {gap}"),
        );
    }
}

#[test]
fn ball_inside_a_box_is_not_empty() {
    let r = 0.4;
    check(
        |t| {
            (
                make_box(t, 1.0, 1.0, 1.0).unwrap(),
                sphere_at(t, r, 0.5, 0.5, 0.5),
            )
        },
        Expect::Volume(4.0 / 3.0 * PI * r * r * r),
        "contained ball",
    );
}

#[test]
fn cylinders_along_a_line_and_crossing_at_a_point() {
    // Parallel axes `2 + 1 + gap` apart: line contact at gap 0.
    for (gap, expect) in [
        (1e-3, Expect::Empty),
        (0.0, Expect::Contact),
        (-1e-6, Expect::NotEmpty),
    ] {
        let d = (3.0 + gap) / 2.0_f64.sqrt();
        check(
            |t| {
                let a = make_cylinder(t, 2.0, 5.0).unwrap();
                let b = make_cylinder(t, 1.0, 4.0).unwrap();
                place(t, b, &Mat4::translation(d, d, 0.5));
                (a, b)
            },
            expect,
            &format!("parallel gap {gap}"),
        );
    }
    // Skew axes, the thin rod across the wide one: point contact when the
    // axes are `4 + 1.5` apart (the `5e-8` overlap is the harness's
    // "rod crossing a wider rod touching it" witness, which is no contact).
    for (gap, expect) in [
        (1e-3, Expect::Empty),
        (0.0, Expect::Contact),
        (-5e-8, Expect::NotEmpty),
        (-1e-3, Expect::NotEmpty),
    ] {
        check(
            |t| {
                let a = make_cylinder(t, 4.0, 9.0).unwrap();
                let b = make_cylinder(t, 1.5, 14.0).unwrap();
                // Axis along x at height 4.5, `5.5 + gap` from a's axis, then
                // turned about a's axis.
                let along_x = Mat4::translation(-7.0, 5.5 + gap, 4.5) * Mat4::rotation_y(PI / 2.0);
                place(t, b, &(Mat4::rotation_z(0.3) * along_x));
                (a, b)
            },
            expect,
            &format!("skew gap {gap}"),
        );
    }
}

#[test]
fn cones_touching_a_box_and_a_frustum_below_its_apex() {
    // A cone (radius 2, height 4) lying on its side on a box top: line
    // contact along a generator.
    let lean = (2.0_f64).atan2(4.0);
    for (gap, expect) in [
        (1e-3, Expect::Empty),
        (0.0, Expect::Contact),
        (-1e-6, Expect::NotEmpty),
    ] {
        check(
            |t| {
                let a = make_box(t, 6.0, 6.0, 1.0).unwrap();
                let b = make_cone(t, 2.0, 0.0, 4.0).unwrap();
                // Tip the cone so its generator through (2, 0, 0) lies along
                // x at z = −2 cos(lean), lowest, then rest it on z = 1.
                let tip = Mat4::rotation_y(PI / 2.0 + lean);
                let lift = 1.0 + 2.0 * lean.cos() + gap;
                place(t, b, &(Mat4::translation(1.5, 3.0, lift) * tip));
                (a, b)
            },
            expect,
            &format!("cone on box gap {gap}"),
        );
    }
    // A frustum (2 → 1 over height 1) whose cone would close at z = 2, and
    // a ball between its top and that apex: the apex is no part of the
    // frustum. Turned so the bounding boxes overlap.
    let turn = Mat4::rotation_x(0.9) * Mat4::rotation_y(0.4);
    for (z, expect) in [
        (1.7, Expect::Empty),
        (1.2, Expect::Contact),
        (1.15, Expect::NotEmpty),
    ] {
        check(
            |t| {
                let a = make_cone(t, 2.0, 1.0, 1.0).unwrap();
                let b = sphere_at(t, 0.2, 0.0, 0.0, z);
                place(t, a, &turn);
                place(t, b, &turn);
                (a, b)
            },
            expect,
            &format!("ball above frustum at {z}"),
        );
    }
}

#[test]
fn bodies_in_a_torus_hole_and_beside_it() {
    let (major, minor) = (5.0, 1.5);
    let hole = major - minor;
    // A coaxial cylinder through the hole: circle contact with the inner
    // equator at radius 3.5.
    for (grow, expect) in [
        (-1e-3, Expect::Empty),
        (0.0, Expect::Contact),
        (1e-6, Expect::NotEmpty),
    ] {
        check(
            |t| {
                let a = make_torus(t, major, minor, 32).unwrap();
                let b = make_cylinder(t, hole + grow, 6.0).unwrap();
                place(t, b, &Mat4::translation(0.0, 0.0, -3.0));
                (a, b)
            },
            expect,
            &format!("cylinder in hole grown {grow}"),
        );
        check(
            |t| {
                let a = make_torus(t, major, minor, 32).unwrap();
                (a, sphere_at(t, hole + grow, 0.0, 0.0, 0.0))
            },
            expect,
            &format!("ball in hole grown {grow}"),
        );
    }
    // A ball on the axis above the torus, touching the tube round a circle:
    // centre (0, 0, 3) is 5 from the core circle of radius 4.
    let (major, minor) = (4.0, 1.0);
    for (grow, expect) in [
        (-1e-3, Expect::Empty),
        (0.0, Expect::Contact),
        (1e-6, Expect::NotEmpty),
    ] {
        check(
            |t| {
                let a = make_torus(t, major, minor, 32).unwrap();
                (a, sphere_at(t, 4.0 + grow, 0.0, 0.0, 3.0))
            },
            expect,
            &format!("ball on torus grown {grow}"),
        );
    }
}

#[test]
fn bodies_in_a_spherical_cavity() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let hollow = |t: &mut Topology| {
        let block = make_box(t, 10.0, 10.0, 10.0).unwrap();
        let void = sphere_at(t, 3.0, 5.0, 5.0, 5.0);
        boolean_with_context(t, BooleanOp::Cut, block, void, &ctx)
            .unwrap()
            .solid
    };
    // A ball floating in the cavity, one touching its wall from inside, one
    // reaching past the wall, and one holding the whole cavity.
    for (radius, offset, expect) in [
        (1.0, 0.0, Expect::Empty),
        (1.0, 2.0, Expect::Contact),
        (1.0, 2.0 + 1e-6, Expect::NotEmpty),
        (
            3.5,
            0.0,
            Expect::Volume(4.0 / 3.0 * PI * (3.5_f64.powi(3) - 3.0_f64.powi(3))),
        ),
    ] {
        check(
            |t| (hollow(t), sphere_at(t, radius, 5.0 + offset, 5.0, 5.0)),
            expect,
            &format!("ball r {radius} off {offset} in cavity"),
        );
    }
}

/// A small deterministic generator for the seeded sweep.
struct Lcg(u64);

impl Lcg {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        // 53 high bits as a fraction in [0, 1).
        #[allow(clippy::cast_precision_loss)]
        let fraction = (self.0 >> 11) as f64 / (1_u64 << 53) as f64;
        fraction
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
}

/// Seeded balls beside a box, at gaps either side of contact, against the
/// closed-form distance from the ball's centre to the box. Never empty when
/// they overlap; empty when they are apart by more than the placement's
/// rounding.
#[test]
fn seeded_balls_beside_a_box_match_the_closed_form_distance() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let mut rng = Lcg(0x5eed_0b0c_e5a1_2026);
    let (mut apart, mut overlapping) = (0, 0);
    for case in 0..48 {
        let size = [
            rng.range(0.5, 4.0),
            rng.range(0.5, 4.0),
            rng.range(0.5, 4.0),
        ];
        let radius = rng.range(0.2, 3.0);
        // A direction out of the box's centre, through a face, edge or corner.
        let dir = [
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
        ];
        let gap = [1e-3, 1e-6, -1e-6, -1e-3][case % 4];
        // March the centre out until its closed-form distance to the box is
        // `radius + gap` (bisection on the ray from the centre).
        let half = size.map(|s| s / 2.0);
        let distance = |t: f64| {
            (0..3)
                .map(|i| {
                    let q = (t * dir[i]).abs() - half[i];
                    q.max(0.0).powi(2)
                })
                .sum::<f64>()
                .sqrt()
        };
        let target = radius + gap;
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..64 {
            if distance(hi) >= target {
                break;
            }
            hi *= 2.0;
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if distance(mid) < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let centre = [
            half[0] + hi * dir[0],
            half[1] + hi * dir[1],
            half[2] + hi * dir[2],
        ];
        let separation = distance(hi) - radius;
        let m = Mat4::translation(rng.range(-50.0, 50.0), rng.range(-50.0, 50.0), 0.0)
            * Mat4::rotation_z(rng.range(0.0, 6.0))
            * Mat4::rotation_x(rng.range(0.0, 6.0));
        let mut topo = Topology::new();
        let a = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
        let b = sphere_at(&mut topo, radius, centre[0], centre[1], centre[2]);
        place(&mut topo, a, &m);
        place(&mut topo, b, &m);
        for (x, y) in [(a, b), (b, a)] {
            let result = boolean_with_context(&mut topo, BooleanOp::Intersect, x, y, &ctx);
            if separation > 0.0 {
                let out =
                    result.unwrap_or_else(|e| panic!("case {case}: apart by {separation}: {e}"));
                assert!(
                    topo.is_empty_solid(out.solid),
                    "case {case}: apart, not empty"
                );
            } else if let Ok(out) = result {
                assert!(
                    !topo.is_empty_solid(out.solid),
                    "case {case}: overlapping by {separation}, came back empty"
                );
            }
        }
        if separation > 0.0 {
            apart += 1;
        } else {
            overlapping += 1;
        }
    }
    assert_eq!((apart, overlapping), (24, 24));
}

/// The review's witness through the boolean: a bar `2e7` long and a unit box
/// sunk `1.2e-7` into its top, turned so the world boxes cannot decide. A
/// rounding allowance added to the gap (about `1.4e-7` at that extent) once
/// returned the overlap as the empty solid; it never comes back empty now, in
/// either order. The same box `1e-3` above the bar is certified apart.
#[test]
fn long_bar_overlap_below_the_rounding_scale_never_comes_back_empty() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let turn = Mat4::rotation_x(0.31) * Mat4::rotation_z(-0.47);
    for (z, apart) in [(1.0 - 1.2e-7, false), (1.0 + 1e-3, true)] {
        let mut topo = Topology::new();
        let bar = make_box(&mut topo, 2e7, 1.0, 1.0).unwrap();
        let unit = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        place(&mut topo, unit, &Mat4::translation(5.0, 0.0, z));
        place(&mut topo, bar, &turn);
        place(&mut topo, unit, &turn);
        let ba = solid_bounding_box(&topo, bar).unwrap();
        let bb = solid_bounding_box(&topo, unit).unwrap();
        assert!(ba.intersects(bb), "z {z}: the boxes decide it");
        for (x, y) in [(bar, unit), (unit, bar)] {
            let result = boolean_with_context(&mut topo, BooleanOp::Intersect, x, y, &ctx);
            if apart {
                let out = result.unwrap_or_else(|e| panic!("z {z}: refused: {e}"));
                assert!(topo.is_empty_solid(out.solid), "z {z}: not empty");
            } else if let Ok(out) = result {
                assert!(
                    !topo.is_empty_solid(out.solid),
                    "z {z}: an overlap of 1.2e-7 came back empty"
                );
            }
        }
    }
}

/// A box whose top vertices are stored `5e-5` below its top plane `z = 1`
/// with the given tolerance, and the operand `other` builds, with a shared
/// placement. In both layouts the material of the box reaches the plane,
/// whatever its stored vertices say.
fn loose_top_box_and(
    declared: f64,
    turned: bool,
    other: impl Fn(&mut Topology) -> SolidId,
) -> (Topology, SolidId, SolidId) {
    let turn = Mat4::translation(3.0, -2.0, 1.0) * Mat4::rotation_y(0.6) * Mat4::rotation_x(0.45);
    let mut topo = Topology::new();
    let a = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let b = other(&mut topo);
    let placement = if turned { turn } else { Mat4::identity() };
    let mut moved = Vec::new();
    for id in remus_topology::explorer::solid_vertices(&topo, a).unwrap() {
        let p = topo.vertex(id).unwrap().point();
        if p.z() > 0.5 {
            let off = remus_math::vec::Point3::new(p.x(), p.y(), 1.0 - 5e-5);
            moved.push((id, placement.mul_point(off)));
        }
    }
    assert_eq!(moved.len(), 4);
    if turned {
        place(&mut topo, a, &turn);
        place(&mut topo, b, &turn);
    }
    // Transform first. Placement re-anchors each plane to a vertex.
    for (id, point) in moved {
        let vertex = topo.vertex_mut(id).unwrap();
        vertex.set_point(point);
        vertex.set_tolerance(declared).unwrap();
    }
    (topo, a, b)
}

/// A ball whose bottom dips `2e-5` below the loose box's top plane overlaps
/// the box, though the stored vertices leave a gap of `3e-5`: never the
/// empty solid, in either order. A ball `2e-4` above the plane is certified
/// apart (the box is no polyhedron pair, so only the separation
/// certificate decides it).
#[test]
fn loose_vertices_never_hide_an_overlap() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (bottom, apart) in [(1.0 - 2e-5, false), (1.0 + 2e-4, true)] {
        let (mut topo, a, b) =
            loose_top_box_and(1e-4, true, |t| sphere_at(t, 0.3, 0.5, 0.5, bottom + 0.3));
        for (x, y) in [(a, b), (b, a)] {
            let result = boolean_with_context(&mut topo, BooleanOp::Intersect, x, y, &ctx);
            if apart {
                let out = result.unwrap_or_else(|e| panic!("bottom {bottom}: refused: {e}"));
                assert!(topo.is_empty_solid(out.solid), "bottom {bottom}: not empty");
            } else if let Ok(out) = result {
                assert!(
                    !topo.is_empty_solid(out.solid),
                    "bottom {bottom}: an overlap past loose vertices came back empty"
                );
            }
        }
    }
}

/// The top plane reaches past its stored vertices. Both a rotated
/// separating plane and axis-aligned bounds must respect that uncertainty.
#[test]
fn loose_vertices_never_hide_a_box_overlap() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (turned, declared) in [(false, 1e-4), (true, 1e-4), (true, 1e-7)] {
        let (mut topo, a, b) = loose_top_box_and(declared, turned, |t| {
            let b = make_box(t, 1.0, 1.0, 1.0).unwrap();
            place(t, b, &Mat4::translation(0.2, 0.3, 1.0 - 2e-5));
            b
        });
        for (x, y) in [(a, b), (b, a)] {
            let before = live_counts(&topo);
            match boolean_with_context(&mut topo, BooleanOp::Intersect, x, y, &ctx) {
                Ok(out) => assert!(
                    !topo.is_empty_solid(out.solid),
                    "an overlap past loose vertices came back empty, turned={turned}, declared={declared}"
                ),
                Err(_) => assert_eq!(live_counts(&topo), before),
            }
        }
    }
}

/// The far corner of the planes is farther along the diagonal than
/// the displaced vertices by sqrt(3) times a single face's residual.
#[test]
fn three_understated_offsets_cannot_hide_a_corner_cut() {
    use remus_math::vec::Point3;
    for (delta, tolerance) in [(5e-5, 1e-7), (5e-5, 5.001e-5), (9e-8, 1e-7)] {
        let mut topo = Topology::new();
        let a = make_box(&mut topo, 1., 1., 1.).unwrap();
        let inset = |v: f64| if v == 0. { delta } else { 1. - delta };
        for id in remus_topology::explorer::solid_vertices(&topo, a).unwrap() {
            let v = topo.vertex_mut(id).unwrap();
            let p = v.point();
            v.set_point(Point3::new(inset(p.x()), inset(p.y()), inset(p.z())));
            v.set_tolerance(tolerance).unwrap();
        }
        // Centre B's bottom face on the space diagonal, half a delta
        // inside the corner, with the local x-axis along (1, 1, 1).
        let b = make_box(&mut topo, 1., 2., 2.).unwrap();
        let x = 1. - 0.5 * delta / 3_f64.sqrt();
        let tr = Mat4::translation(x, x, x)
            * Mat4::rotation_z(PI / 4.)
            * Mat4::rotation_y(-(1. / 3_f64.sqrt()).asin())
            * Mat4::translation(0., -1., -1.);
        place(&mut topo, b, &tr);
        let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        for (left, right) in [(a, b), (b, a)] {
            let before = live_counts(&topo);
            match boolean_with_context(&mut topo, BooleanOp::Intersect, left, right, &ctx) {
                Ok(out) => assert!(
                    !topo.is_empty_solid(out.solid),
                    "lost a diagonal overlap at {delta}, tolerance {tolerance}"
                ),
                Err(_) => assert_eq!(live_counts(&topo), before),
            }
        }
    }
}
