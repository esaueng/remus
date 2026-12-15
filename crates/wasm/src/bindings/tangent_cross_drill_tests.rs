//! Direct (`cutDetailed` / `intersectDetailed`) and both batch WASM
//! qualification of the #2375 K10 cross drill, and `booleanRegions` through
//! both batches. Tier: core — the booleans write the live session.
//!
//! A radius-7 drill along Z at `y = 3` touches a radius-10 bar along X from
//! inside at one point. The cut's boundary pinches there and is refused,
//! with the session unchanged, on the region route too, and with a cube
//! fused to the bar beside the point; the intersection is exact. At a
//! hundredth of the scale, a drill just short of the wall keeps the bridge
//! and one just past it opens the slot. The native oracle is in
//! `crates/operations/tests/regress_issue_2375_tangent_cross_drill.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use serde_json::{Value, json};

use crate::kernel::RemusKernel;
use remus_operations::boolean::BooleanOp;

/// Volume shared by the bar and the drill (Simpson, 2e5 intervals).
const SHARED: f64 = 2_684.248_081_022;

/// Row-major placement of the bar: `rotation_y(90°)`, then 30 back along X.
fn bar() -> Vec<f64> {
    vec![
        0.0, 0.0, 1.0, -30.0, //
        0.0, 1.0, 0.0, 0.0, //
        -1.0, 0.0, 0.0, 0.0, //
        0.0, 0.0, 0.0, 1.0,
    ]
}

/// Row-major placement of the drill: its axis at `(0, 3)`, 30 down along Z.
fn drill() -> Vec<f64> {
    vec![
        1.0, 0.0, 0.0, 0.0, //
        0.0, 1.0, 0.0, 3.0, //
        0.0, 0.0, 1.0, -30.0, //
        0.0, 0.0, 0.0, 1.0,
    ]
}

fn place(kernel: &mut RemusKernel) -> (u32, u32) {
    let a = kernel.make_cylinder_solid(10.0, 60.0).unwrap();
    kernel.transform_solid_binding(a, bar()).unwrap();
    let b = kernel.make_cylinder_solid(7.0, 60.0).unwrap();
    kernel.transform_solid_binding(b, drill()).unwrap();
    (a, b)
}

#[test]
fn detailed_cut_refuses_and_intersection_is_exact() {
    let mut kernel = RemusKernel::new();
    let (a, b) = place(&mut kernel);
    let counts = |kernel: &RemusKernel| {
        (
            kernel.topo().num_vertices(),
            kernel.topo().num_edges(),
            kernel.topo().num_faces(),
            kernel.topo().num_solids(),
        )
    };
    let before = counts(&kernel);
    let result =
        serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Cut, "cut", a, b))
            .unwrap();
    assert_eq!(result["status"], "error", "{result}");
    assert!(result["code"].is_string(), "{result}");
    assert!(result["value"].is_null(), "{result}");
    assert_eq!(result["details"]["operation"], "cut", "{result}");
    assert_eq!(
        counts(&kernel),
        before,
        "a typed refusal must not mutate topology"
    );

    let result = serde_json::to_value(kernel.binary_boolean_detailed_impl(
        BooleanOp::Intersect,
        "intersect",
        a,
        b,
    ))
    .unwrap();
    assert_eq!(result["status"], "ok", "{result}");
    let solid = u32::try_from(result["value"].as_u64().unwrap()).unwrap();
    assert_eq!(kernel.validate_solid(solid).unwrap(), 0);
    let volume = kernel.volume(solid, 0.01).unwrap();
    assert!(
        (volume - SHARED).abs() <= 1e-9 * SHARED,
        "volume {volume} vs closed form {SHARED}"
    );
}

#[test]
fn both_batches_refuse_the_cut_and_intersect_exactly() {
    for v2 in [false, true] {
        let request = json!([
            {"op": "makeCylinder", "args": {"radius": 10.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 0, "matrix": bar()}},
            {"op": "makeCylinder", "args": {"radius": 7.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 1, "matrix": drill()}},
            {"op": "cut", "args": {"solidA": 0, "solidB": 1}},
            {"op": "intersect", "args": {"solidA": 0, "solidB": 1}},
        ])
        .to_string();
        let mut kernel = RemusKernel::new();
        let response = if v2 {
            kernel.execute_batch_v2(&request)
        } else {
            kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        assert!(cells[4].get("error").is_some(), "v2={v2}: {response}");
        let solid = u32::try_from(cells[5]["ok"].as_u64().unwrap()).unwrap();
        let volume = kernel.volume(solid, 0.01).unwrap();
        assert!(
            (volume - SHARED).abs() <= 1e-9 * SHARED,
            "v2={v2}: volume {volume} vs closed form {SHARED}"
        );
    }
}

#[test]
fn both_batches_refuse_the_regions_cut_and_intersect_exactly() {
    for v2 in [false, true] {
        let request = json!([
            {"op": "makeCylinder", "args": {"radius": 10.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 0, "matrix": bar()}},
            {"op": "makeCylinder", "args": {"radius": 7.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 1, "matrix": drill()}},
            {"op": "booleanRegions", "args": {"operation": "cut", "solidA": 0, "solidB": 1}},
            {"op": "booleanRegions", "args": {"operation": "intersect", "solidA": 0, "solidB": 1}},
        ])
        .to_string();
        let mut kernel = RemusKernel::new();
        let response = if v2 {
            kernel.execute_batch_v2(&request)
        } else {
            kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        assert!(cells[4].get("error").is_some(), "v2={v2}: {response}");
        let compound = u32::try_from(cells[5]["ok"].as_u64().unwrap()).unwrap();
        let solids = kernel.get_compound_solids(compound).unwrap();
        assert_eq!(solids.len(), 1, "v2={v2}: {solids:?}");
        assert_eq!(kernel.validate_solid(solids[0]).unwrap(), 0);
        let volume = kernel.volume(solids[0], 0.01).unwrap();
        assert!(
            (volume - SHARED).abs() <= 1e-9 * SHARED,
            "v2={v2}: volume {volume} vs closed form {SHARED}"
        );
    }
}

/// `matrix` with its translation scaled by `scale`.
fn scaled(matrix: Vec<f64>, scale: f64) -> Vec<f64> {
    let mut matrix = matrix;
    for row in 0..3 {
        matrix[4 * row + 3] *= scale;
    }
    matrix
}

/// The review of #2383 (round 2, finding 1): at a hundredth of the scale, a
/// 0.004 cube fused to the bar 4e-4 above the contact point, clear of the
/// drill, counted as a second piece and the pinched cut was kept. It is
/// refused directly and through `cut` and `booleanRegions` in both batches;
/// the drill less the bar and cube is still the two bodies touching there.
#[test]
fn a_lump_beside_the_contact_does_not_hide_the_pinch() {
    let cube = vec![
        1.0, 0.0, 0.0, -0.002, //
        0.0, 1.0, 0.0, 0.1004, //
        0.0, 0.0, 1.0, -0.002, //
        0.0, 0.0, 0.0, 1.0,
    ];
    let mut kernel = RemusKernel::new();
    let a = kernel.make_cylinder_solid(0.1, 0.6).unwrap();
    kernel
        .transform_solid_binding(a, scaled(bar(), 0.01))
        .unwrap();
    let b = kernel.make_cylinder_solid(0.07, 0.6).unwrap();
    kernel
        .transform_solid_binding(b, scaled(drill(), 0.01))
        .unwrap();
    let c = kernel.make_box_solid(0.004, 0.004, 0.004).unwrap();
    kernel.transform_solid_binding(c, cube.clone()).unwrap();
    let both =
        serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Fuse, "fuse", a, c))
            .unwrap();
    assert_eq!(both["status"], "ok", "{both}");
    let both = u32::try_from(both["value"].as_u64().unwrap()).unwrap();
    let counts = |kernel: &RemusKernel| {
        (
            kernel.topo().num_vertices(),
            kernel.topo().num_edges(),
            kernel.topo().num_faces(),
            kernel.topo().num_solids(),
        )
    };
    let before = counts(&kernel);
    let result =
        serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Cut, "cut", both, b))
            .unwrap();
    assert_eq!(result["status"], "error", "{result}");
    assert_eq!(
        counts(&kernel),
        before,
        "a typed refusal must not mutate topology"
    );

    for v2 in [false, true] {
        let request = json!([
            {"op": "makeCylinder", "args": {"radius": 0.1, "height": 0.6}},
            {"op": "transform", "args": {"solid": 0, "matrix": scaled(bar(), 0.01)}},
            {"op": "makeCylinder", "args": {"radius": 0.07, "height": 0.6}},
            {"op": "transform", "args": {"solid": 1, "matrix": scaled(drill(), 0.01)}},
            {"op": "makeBox", "args": {"width": 0.004, "height": 0.004, "depth": 0.004}},
            {"op": "transform", "args": {"solid": 2, "matrix": cube}},
            {"op": "fuse", "args": {"solidA": 0, "solidB": 2}},
            {"op": "cut", "args": {"solidA": 3, "solidB": 1}},
            {"op": "booleanRegions", "args": {"operation": "cut", "solidA": 3, "solidB": 1}},
            {"op": "booleanRegions", "args": {"operation": "cut", "solidA": 1, "solidB": 3}},
        ])
        .to_string();
        let mut kernel = RemusKernel::new();
        let response = if v2 {
            kernel.execute_batch_v2(&request)
        } else {
            kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        assert!(cells[6].get("ok").is_some(), "v2={v2}: {response}");
        assert!(cells[7].get("error").is_some(), "v2={v2}: {response}");
        assert!(cells[8].get("error").is_some(), "v2={v2}: {response}");
        let compound = u32::try_from(cells[9]["ok"].as_u64().unwrap()).unwrap();
        let solids = kernel.get_compound_solids(compound).unwrap();
        assert_eq!(solids.len(), 2, "v2={v2}: {solids:?}");
        for solid in solids {
            assert_eq!(kernel.validate_solid(solid).unwrap(), 0);
            let volume = kernel.volume(solid, 1e-4).unwrap();
            assert!(
                (volume - HALF_REVERSED).abs() <= 1e-6 * HALF_REVERSED,
                "v2={v2}: region volume {volume:e} vs closed form {HALF_REVERSED:e}"
            );
        }
    }
}

/// Each of the two bodies of the drill less the bar at a hundredth of the
/// scale: `(π·49·60 − SHARED) / 2 · 1e-6`.
const HALF_REVERSED: f64 = (std::f64::consts::PI * 49.0 * 60.0 - SHARED) / 2.0 * 1e-6;

/// Volume shared by the bar and a radius-7 drill at `y = offset`, at full
/// scale (Simpson, 2e5 intervals): over the drill's disc the bar is
/// `2√(100 − y²)` deep.
fn shared(offset: f64) -> f64 {
    use std::f64::consts::FRAC_PI_2;
    let f = |t: f64| {
        let y = 7.0f64.mul_add(t.sin(), offset);
        4.0 * (100.0 - y * y).max(0.0).sqrt() * 49.0 * t.cos() * t.cos()
    };
    let simpson = |a: f64, b: f64| {
        let n = 200_000_u32;
        let h = (b - a) / f64::from(n);
        let mut sum = f(a) + f(b);
        for i in 1..n {
            sum += f(a + f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        sum * h / 3.0
    };
    let top = (10.0 - offset) / 7.0;
    if top < 1.0 {
        simpson(-FRAC_PI_2, top.asin()) + simpson(top.asin(), FRAC_PI_2)
    } else {
        simpson(-FRAC_PI_2, FRAC_PI_2)
    }
}

/// `V − E + 2F − L` of `solid`'s B-rep (0 with a tunnel, 2 without) and the
/// components of its section, where a face on the bar's carrier (radius
/// 0.1) meets one on the drill's (0.07), read without meshing.
fn bridge_census(kernel: &RemusKernel, solid: u32) -> (i64, usize) {
    use remus_topology::face::FaceSurface;
    use std::collections::{BTreeMap, BTreeSet};
    let topo = kernel.topo();
    let id = kernel.resolve_solid(solid).unwrap();
    let faces = remus_topology::explorer::solid_faces(topo, id).unwrap();
    let (mut loops, mut edges, mut vertices) = (0_i64, BTreeSet::new(), BTreeSet::new());
    let mut sides: BTreeMap<usize, (bool, bool, usize, usize)> = BTreeMap::new();
    for &face in &faces {
        let data = topo.face(face).unwrap();
        let radius = match data.surface() {
            FaceSurface::Cylinder(c) => c.radius(),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => 0.0,
        };
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            loops += 1;
            for used in topo.wire(wire).unwrap().edges() {
                let edge = topo.edge(used.edge()).unwrap();
                let (a, b) = (edge.start().index(), edge.end().index());
                edges.insert(used.edge().index());
                vertices.insert(a);
                vertices.insert(b);
                let entry = sides
                    .entry(used.edge().index())
                    .or_insert((false, false, a, b));
                entry.0 |= (radius - 0.1).abs() < 1e-12;
                entry.1 |= (radius - 0.07).abs() < 1e-12;
            }
        }
    }
    // Union-find over the section's vertices: a component per root.
    let mut parent: BTreeMap<usize, usize> = BTreeMap::new();
    let root = |parent: &BTreeMap<usize, usize>, mut x: usize| {
        while let Some(&up) = parent.get(&x).filter(|&&up| up != x) {
            x = up;
        }
        x
    };
    for &(bar, drill, a, b) in sides.values() {
        if bar && drill {
            parent.entry(a).or_insert(a);
            parent.entry(b).or_insert(b);
            let (ra, rb) = (root(&parent, a), root(&parent, b));
            parent.insert(ra, rb);
        }
    }
    let components = parent.iter().filter(|(k, up)| k == up).count();
    let count = |n: usize| i64::try_from(n).unwrap();
    let euler = count(vertices.len()) - count(edges.len()) + 2 * count(faces.len()) - loops;
    (euler, components)
}

/// At a hundredth of the scale the drill `3e-10` or `2e-9` short of the
/// bar's wall leaves a bridge (a tunnel, two section loops) and the same
/// distance past it a slot (one loop), through `cutDetailed`, `cut` and
/// `booleanRegions` in both batches, valid and of the closed-form volume.
/// Before, every one of these cuts was a slot (#2375 follow-up); the native
/// oracle is `small_scale_cuts_keep_the_bridge_or_open_the_slot`.
#[test]
fn small_scale_cut_keeps_the_bridge_or_opens_the_slot() {
    for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
        let (euler, loops) = if dy < 0.0 { (0, 2) } else { (2, 1) };
        let expected = (std::f64::consts::PI * 6000.0 - shared(3.0 + dy)) * 1e-6;
        let mut drill_at = drill();
        drill_at[7] = 3.0 + dy;
        let check = |kernel: &RemusKernel, solid: u32, label: &str| {
            assert_eq!(kernel.validate_solid(solid).unwrap(), 0, "{label}");
            assert_eq!(bridge_census(kernel, solid), (euler, loops), "{label}");
            let volume = kernel.volume(solid, 1e-5).unwrap();
            assert!(
                (volume - expected).abs() <= 1e-6 * expected,
                "{label}: volume {volume:e} vs closed form {expected:e}"
            );
        };

        let mut kernel = RemusKernel::new();
        let a = kernel.make_cylinder_solid(0.1, 0.6).unwrap();
        kernel
            .transform_solid_binding(a, scaled(bar(), 0.01))
            .unwrap();
        let b = kernel.make_cylinder_solid(0.07, 0.6).unwrap();
        kernel
            .transform_solid_binding(b, scaled(drill_at.clone(), 0.01))
            .unwrap();
        let result =
            serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Cut, "cut", a, b))
                .unwrap();
        assert_eq!(result["status"], "ok", "dy {dy}: {result}");
        let solid = u32::try_from(result["value"].as_u64().unwrap()).unwrap();
        check(&kernel, solid, &format!("dy {dy}, cutDetailed"));

        for v2 in [false, true] {
            let request = json!([
                {"op": "makeCylinder", "args": {"radius": 0.1, "height": 0.6}},
                {"op": "transform", "args": {"solid": 0, "matrix": scaled(bar(), 0.01)}},
                {"op": "makeCylinder", "args": {"radius": 0.07, "height": 0.6}},
                {"op": "transform", "args": {"solid": 1, "matrix": scaled(drill_at.clone(), 0.01)}},
                {"op": "cut", "args": {"solidA": 0, "solidB": 1}},
                {"op": "booleanRegions", "args": {"operation": "cut", "solidA": 0, "solidB": 1}},
            ])
            .to_string();
            let mut kernel = RemusKernel::new();
            let response = if v2 {
                kernel.execute_batch_v2(&request)
            } else {
                kernel.execute_batch(&request)
            };
            let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
            let solid = u32::try_from(cells[4]["ok"].as_u64().unwrap()).unwrap();
            check(&kernel, solid, &format!("dy {dy}, v2={v2}, cut"));
            let compound = u32::try_from(cells[5]["ok"].as_u64().unwrap()).unwrap();
            let solids = kernel.get_compound_solids(compound).unwrap();
            assert_eq!(solids.len(), 1, "dy {dy}, v2={v2}: {solids:?}");
            check(
                &kernel,
                solids[0],
                &format!("dy {dy}, v2={v2}, booleanRegions"),
            );
        }
    }
}
