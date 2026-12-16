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
/// `10 · scale`) meets one on the drill's (`7 · scale`), read without
/// meshing.
fn bridge_census(kernel: &RemusKernel, solid: u32, scale: f64) -> (i64, usize) {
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
                entry.0 |= (radius - 10.0 * scale).abs() < 1e-9 * scale;
                entry.1 |= (radius - 7.0 * scale).abs() < 1e-9 * scale;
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
            assert_eq!(
                bridge_census(kernel, solid, 0.01),
                (euler, loops),
                "{label}"
            );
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

/// The K10 pair at `scale` (the drill's axis at `y = 3 + dy`), moved `x`
/// along the bar after scaling, then `ops` on it through a batch.
fn batch_at(scale: f64, x: f64, dy: f64, v2: bool, ops: &[Value]) -> (RemusKernel, Vec<Value>) {
    let mut bar_at = scaled(bar(), scale);
    bar_at[3] += x;
    let mut drill_at = drill();
    drill_at[7] = 3.0 + dy;
    let mut drill_at = scaled(drill_at, scale);
    drill_at[3] += x;
    let mut request = vec![
        json!({"op": "makeCylinder", "args": {"radius": 10.0 * scale, "height": 60.0 * scale}}),
        json!({"op": "transform", "args": {"solid": 0, "matrix": bar_at}}),
        json!({"op": "makeCylinder", "args": {"radius": 7.0 * scale, "height": 60.0 * scale}}),
        json!({"op": "transform", "args": {"solid": 1, "matrix": drill_at}}),
    ];
    request.extend_from_slice(ops);
    let request = Value::Array(request).to_string();
    let mut kernel = RemusKernel::new();
    let response = if v2 {
        kernel.execute_batch_v2(&request)
    } else {
        kernel.execute_batch(&request)
    };
    let cells = serde_json::from_str(&response).unwrap();
    (kernel, cells)
}

/// #2375 review: at a hundredth of the scale, moved 2000 and 5000 along the
/// bar after scaling, the cut keeps the bridge (or opens the slot), through
/// `cut` and `booleanRegions` in both batches, valid and of the closed-form
/// volume; the bridge's intersection is exact in both orders, of the shared
/// volume, and the slot's is refused in both orders, as where the pair lies.
/// Before, 2000 out every bridge was cut as a slot, and 5000 out the slot's
/// intersection with the drill first was accepted with two section loops.
#[test]
fn far_placed_cuts_and_intersections_read_as_where_they_lie() {
    let scale = 0.01;
    for x in [2000.0, 5000.0] {
        for dy in [-3e-8, 3e-8] {
            let bridge = dy < 0.0;
            let census = if bridge { (0, 2) } else { (2, 1) };
            let cut = (std::f64::consts::PI * 6000.0 - shared(3.0 + dy)) * 1e-6;
            let common = shared(3.0 + dy) * 1e-6;
            for v2 in [false, true] {
                let label = format!("x {x}, dy {dy}, v2={v2}");
                let (kernel, cells) = batch_at(
                    scale,
                    x,
                    dy,
                    v2,
                    &[
                        json!({"op": "cut", "args": {"solidA": 0, "solidB": 1}}),
                        json!({"op": "booleanRegions",
                               "args": {"operation": "cut", "solidA": 0, "solidB": 1}}),
                        json!({"op": "intersect", "args": {"solidA": 0, "solidB": 1}}),
                        json!({"op": "intersect", "args": {"solidA": 1, "solidB": 0}}),
                    ],
                );
                let check = |solid: u32, census: (i64, usize), volume: f64, what: &str| {
                    assert_eq!(kernel.validate_solid(solid).unwrap(), 0, "{label}, {what}");
                    assert_eq!(
                        bridge_census(&kernel, solid, scale),
                        census,
                        "{label}, {what}"
                    );
                    let got = kernel.volume(solid, 1e-3 * scale).unwrap();
                    assert!(
                        (got - volume).abs() <= 1e-6 * volume,
                        "{label}, {what}: volume {got:e} vs closed form {volume:e}"
                    );
                };
                let solid = u32::try_from(cells[4]["ok"].as_u64().unwrap()).unwrap();
                check(solid, census, cut, "cut");
                let compound = u32::try_from(cells[5]["ok"].as_u64().unwrap()).unwrap();
                let solids = kernel.get_compound_solids(compound).unwrap();
                assert_eq!(solids.len(), 1, "{label}: {solids:?}");
                check(solids[0], census, cut, "booleanRegions");
                for (cell, what) in [(6, "intersect"), (7, "intersect, drill first")] {
                    if bridge {
                        let solid = u32::try_from(cells[cell]["ok"].as_u64().unwrap()).unwrap();
                        check(solid, (2, 2), common, what);
                    } else {
                        assert!(
                            cells[cell].get("error").is_some(),
                            "{label}, {what}: {cells:?}"
                        );
                    }
                }
            }
        }
    }
}

/// #2375 review: at `7e-4` of the scale, where the pair lies, the drill
/// `2.1e-11` short of the bar's wall keeps the bridge through `cutDetailed`,
/// `cut` and `booleanRegions` in both batches (before, a slot through the
/// wall); the same distance past it opens a neck narrower than the
/// section's fit target and is refused on every route with the session
/// unchanged, never a body of the wrong shape.
#[test]
fn bridge_at_seven_ten_thousandths_is_kept_and_its_neck_refused() {
    let scale: f64 = 7e-4;
    let dy = -3e-8;
    let expected = (std::f64::consts::PI * 6000.0 - shared(3.0 + dy)) * scale.powi(3);
    let check = |kernel: &RemusKernel, solid: u32, label: &str| {
        assert_eq!(kernel.validate_solid(solid).unwrap(), 0, "{label}");
        assert_eq!(bridge_census(kernel, solid, scale), (0, 2), "{label}");
        let volume = kernel.volume(solid, 1e-3 * scale).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-6 * expected,
            "{label}: volume {volume:e} vs closed form {expected:e}"
        );
    };
    let mut kernel = RemusKernel::new();
    let a = kernel
        .make_cylinder_solid(10.0 * scale, 60.0 * scale)
        .unwrap();
    kernel
        .transform_solid_binding(a, scaled(bar(), scale))
        .unwrap();
    let b = kernel
        .make_cylinder_solid(7.0 * scale, 60.0 * scale)
        .unwrap();
    let mut drill_at = drill();
    drill_at[7] = 3.0 + dy;
    kernel
        .transform_solid_binding(b, scaled(drill_at, scale))
        .unwrap();
    let result =
        serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Cut, "cut", a, b))
            .unwrap();
    assert_eq!(result["status"], "ok", "{result}");
    let solid = u32::try_from(result["value"].as_u64().unwrap()).unwrap();
    check(&kernel, solid, "cutDetailed");
    let ops = [
        json!({"op": "cut", "args": {"solidA": 0, "solidB": 1}}),
        json!({"op": "booleanRegions", "args": {"operation": "cut", "solidA": 0, "solidB": 1}}),
    ];
    for v2 in [false, true] {
        let (kernel, cells) = batch_at(scale, 0.0, dy, v2, &ops);
        let solid = u32::try_from(cells[4]["ok"].as_u64().unwrap()).unwrap();
        check(&kernel, solid, &format!("v2={v2}, cut"));
        let compound = u32::try_from(cells[5]["ok"].as_u64().unwrap()).unwrap();
        let solids = kernel.get_compound_solids(compound).unwrap();
        assert_eq!(solids.len(), 1, "v2={v2}: {solids:?}");
        check(&kernel, solids[0], &format!("v2={v2}, booleanRegions"));

        let (kernel, cells) = batch_at(scale, 0.0, -dy, v2, &ops);
        for cell in [4, 5] {
            assert!(cells[cell].get("error").is_some(), "v2={v2}: {cells:?}");
        }
        assert_eq!(
            kernel.topo().num_solids(),
            2,
            "v2={v2}: the session changed"
        );
    }
}

/// The K10 bar over `x ∈ [6.8, 30]` and drill over `z ∈ [9.95, 30]` at
/// `scale` (the drill's axis at `y = 3 + dy`), through a batch: their faces
/// never come near the point where their carriers touch.
fn trimmed_batch(scale: f64, dy: f64, v2: bool, ops: &[Value]) -> (RemusKernel, Vec<Value>) {
    let mut bar_at = scaled(bar(), scale);
    bar_at[3] = 6.8 * scale;
    let mut drill_at = drill();
    drill_at[7] = 3.0 + dy;
    drill_at[11] = 9.95;
    let drill_at = scaled(drill_at, scale);
    let mut request = vec![
        json!({"op": "makeCylinder", "args": {"radius": 10.0 * scale, "height": 23.2 * scale}}),
        json!({"op": "transform", "args": {"solid": 0, "matrix": bar_at}}),
        json!({"op": "makeCylinder", "args": {"radius": 7.0 * scale, "height": 20.05 * scale}}),
        json!({"op": "transform", "args": {"solid": 1, "matrix": drill_at}}),
    ];
    request.extend_from_slice(ops);
    let request = Value::Array(request).to_string();
    let mut kernel = RemusKernel::new();
    let response = if v2 {
        kernel.execute_batch_v2(&request)
    } else {
        kernel.execute_batch(&request)
    };
    let cells = serde_json::from_str(&response).unwrap();
    (kernel, cells)
}

/// #2375 review (round 4): at `7e-4` of the scale the bar trimmed to
/// `x ∈ [6.8, 30]` and the drill to `z ∈ [9.95, 30]` (the drill `3e-8`
/// past the wall) lie `2.4e-4` apart where their extents overlap. The cut
/// returns the bar, valid and of its volume, through `cutDetailed` and
/// `cut` in both batches. Before, the neck where the carriers touch, far
/// from either face, refused every route with `exact_only_unattainable`.
#[test]
fn trimmed_pair_clear_of_the_contact_cuts_to_the_bar() {
    let scale: f64 = 7e-4;
    let dy = 3e-8;
    let expected = std::f64::consts::PI * 100.0 * 23.2 * scale.powi(3);
    let check = |kernel: &RemusKernel, solid: u32, label: &str| {
        assert_eq!(kernel.validate_solid(solid).unwrap(), 0, "{label}");
        let volume = kernel.volume(solid, 1e-3 * scale).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "{label}: volume {volume:e} vs the bar's {expected:e}"
        );
    };
    for v2 in [false, true] {
        let (mut kernel, cells) = trimmed_batch(
            scale,
            dy,
            v2,
            &[json!({"op": "cut", "args": {"solidA": 0, "solidB": 1}})],
        );
        let solid = u32::try_from(cells[4]["ok"].as_u64().unwrap()).unwrap();
        check(&kernel, solid, &format!("v2={v2}, cut"));
        let result =
            serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Cut, "cut", 0, 1))
                .unwrap();
        assert_eq!(result["status"], "ok", "{result}");
        let solid = u32::try_from(result["value"].as_u64().unwrap()).unwrap();
        check(&kernel, solid, &format!("v2={v2}, cutDetailed"));
    }
}

/// #2375 review (round 4): at `1e-4` of the scale, where the section is
/// refused, the region routes report the refusal as the plain cut does:
/// `quality_refused`, native code `exact_only_unattainable`, through
/// `booleanRegions` and `booleanCompoundRegions` in `executeBatchV2` (an
/// error in the legacy batch), with the session unchanged. Before, they
/// reported the sampler's refusal as an internal `newton_nonconvergence`.
#[test]
fn refused_regions_below_the_resolved_scales_are_quality_refusals() {
    let ops = [
        json!({"op": "cut", "args": {"solidA": 0, "solidB": 1}}),
        json!({"op": "booleanRegions", "args": {"operation": "cut", "solidA": 0, "solidB": 1}}),
        json!({"op": "makeCompound", "args": {"solids": [0]}}),
        json!({"op": "makeCompound", "args": {"solids": [1]}}),
        json!({"op": "booleanCompoundRegions",
               "args": {"operation": "cut", "compoundA": 0, "compoundB": 1}}),
    ];
    for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
        for v2 in [false, true] {
            let label = format!("dy {dy}, v2={v2}");
            let (kernel, cells) = batch_at(1e-4, 0.0, dy, v2, &ops);
            for cell in [4, 5, 8] {
                let error = &cells[cell]["error"];
                assert!(error.is_object() || error.is_string(), "{label}: {cells:?}");
                if v2 {
                    assert_eq!(error["category"], "quality_refused", "{label}: {error}");
                    assert_eq!(
                        error["details"]["kernelCode"], "exact_only_unattainable",
                        "{label}: {error}"
                    );
                }
            }
            assert_eq!(
                kernel.topo().num_solids(),
                2,
                "{label}: the session changed"
            );
        }
    }
}

/// #2375 review (round 5): `validateSolid` on the faces of the trimmed bar
/// (`x ∈ [6.8, 30]`) and drill gathered into one outer shell, at `3e-4` of the
/// scale, at the origin and moved off it. With the drill trimmed to
/// `z ≥ 9.71` its cap meets the bar's in a sliver `0.053` deep (times the
/// scale), which the overlap veto's first meshes cut off and which held no
/// vertex of either lump: it validated. It is now reported, while the drill
/// trimmed to `z ≥ 9.95`, `0.0351` clear, still validates.
#[test]
fn shell_merged_sliver_of_the_trimmed_pair_is_reported() {
    let scale: f64 = 3e-4;
    for offset in [
        [0.0, 0.0, 0.0],
        [2000.0 * scale, 0.0, 0.0],
        [1.0, -2.0, 0.5],
    ] {
        for (drill_z, errors) in [(9.71, true), (9.95, false)] {
            let mut kernel = RemusKernel::new();
            let mut bar_at = scaled(bar(), scale);
            bar_at[3] = 6.8 * scale + offset[0];
            bar_at[7] += offset[1];
            bar_at[11] += offset[2];
            let mut drill_at = drill();
            drill_at[7] = 3.0 + 3e-8;
            drill_at[11] = drill_z;
            let mut drill_at = scaled(drill_at, scale);
            for (axis, shift) in [3, 7, 11].into_iter().zip(offset) {
                drill_at[axis] += shift;
            }
            let a = kernel
                .make_cylinder_solid(10.0 * scale, 23.2 * scale)
                .unwrap();
            kernel.transform_solid_binding(a, bar_at).unwrap();
            let b = kernel
                .make_cylinder_solid(7.0 * scale, (30.0 - drill_z) * scale)
                .unwrap();
            kernel.transform_solid_binding(b, drill_at).unwrap();
            for lump in [a, b] {
                assert_eq!(kernel.validate_solid(lump).unwrap(), 0);
            }
            let mut faces = Vec::new();
            for lump in [a, b] {
                let solid = kernel.resolve_solid(lump).unwrap();
                let shell = kernel.topo().solid(solid).unwrap().outer_shell();
                faces.extend_from_slice(kernel.topo().shell(shell).unwrap().faces());
            }
            let topo = kernel.topo_mut();
            let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
            let union = topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]));
            let union = crate::handles::solid_id_to_u32(union);
            let count = kernel.validate_solid(union).unwrap();
            assert_eq!(
                count > 0,
                errors,
                "drill from z {drill_z}, offset {offset:?}: {count} errors"
            );
        }
    }
}

/// Row-major `a · b`.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; 16];
    for row in 0..4 {
        for col in 0..4 {
            out[4 * row + col] = (0..4).map(|k| a[4 * row + k] * b[4 * k + col]).sum();
        }
    }
    out
}

/// `validateSolid`'s error count on the outer-shell faces of `lumps` gathered
/// into one shell, each lump valid alone.
fn merged_errors(kernel: &mut RemusKernel, lumps: &[u32]) -> u32 {
    let mut faces = Vec::new();
    for &lump in lumps {
        assert_eq!(kernel.validate_solid(lump).unwrap(), 0);
        let solid = kernel.resolve_solid(lump).unwrap();
        let shell = kernel.topo().solid(solid).unwrap().outer_shell();
        faces.extend_from_slice(kernel.topo().shell(shell).unwrap().faces());
    }
    let topo = kernel.topo_mut();
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    let union = topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]));
    kernel
        .validate_solid(crate::handles::solid_id_to_u32(union))
        .unwrap()
}

/// #2375 review (round 7): `validateSolid` through the binding, at full scale
/// and at `3e-4`, at the origin and moved off it, unturned and turned (`0.5`
/// about x after an eighth of a turn about y). The trimmed bar and the drill from
/// `z ≥ 9.905` share a sliver (an inscribed ball `1.6e-3` across in radius,
/// times the scale) that validated turned; it is reported, while the drill
/// from `z ≥ 9.92` validates. A `2` cube buried in a `10` cube with one face
/// flush with its `x = 10` face, probed at a vertex on that face, validated;
/// it is reported, while the cube `0.01` outside validates.
#[test]
fn turned_sliver_and_flush_buried_cube_are_reported() {
    let (c, s) = (
        std::f64::consts::FRAC_PI_4.cos(),
        std::f64::consts::FRAC_PI_4.sin(),
    );
    let quarter_y = [
        c, 0.0, s, 0.0, //
        0.0, 1.0, 0.0, 0.0, //
        -s, 0.0, c, 0.0, //
        0.0, 0.0, 0.0, 1.0,
    ];
    let (c5, s5) = (0.5_f64.cos(), 0.5_f64.sin());
    let half_x = [
        1.0, 0.0, 0.0, 0.0, //
        0.0, c5, -s5, 0.0, //
        0.0, s5, c5, 0.0, //
        0.0, 0.0, 0.0, 1.0,
    ];
    let turn = product(&half_x, &quarter_y);
    let mut read = 0;
    for scale in [1.0, 3e-4] {
        for offset in [[0.0, 0.0, 0.0], [1.0, -2.0, 0.5]] {
            for turned in [false, true] {
                // `matrix`, then the turn (if any), then the offset.
                let frame = |matrix: Vec<f64>| {
                    let mut out = if turned {
                        product(&turn, &matrix)
                    } else {
                        matrix
                    };
                    for (axis, shift) in [3, 7, 11].into_iter().zip(offset) {
                        out[axis] += shift;
                    }
                    out
                };
                let label = format!("scale {scale}, offset {offset:?}, turned {turned}");
                for (drill_z, errors) in [(9.905, true), (9.92, false)] {
                    let mut kernel = RemusKernel::new();
                    let mut bar_at = scaled(bar(), scale);
                    bar_at[3] = 6.8 * scale;
                    let mut drill_at = drill();
                    drill_at[7] = 3.0 + 3e-8;
                    drill_at[11] = drill_z;
                    let a = kernel
                        .make_cylinder_solid(10.0 * scale, 23.2 * scale)
                        .unwrap();
                    kernel.transform_solid_binding(a, frame(bar_at)).unwrap();
                    let b = kernel
                        .make_cylinder_solid(7.0 * scale, (30.0 - drill_z) * scale)
                        .unwrap();
                    kernel
                        .transform_solid_binding(b, frame(scaled(drill_at, scale)))
                        .unwrap();
                    read += 1;
                    let count = merged_errors(&mut kernel, &[a, b]);
                    assert_eq!(
                        count > 0,
                        errors,
                        "{label}, drill from z {drill_z}: {count} errors"
                    );
                }
                for (at, errors) in [([10.0, 6.0, 4.0], true), ([12.01, 6.0, 4.0], false)] {
                    let mut kernel = RemusKernel::new();
                    let big = kernel
                        .make_box_solid(10.0 * scale, 10.0 * scale, 10.0 * scale)
                        .unwrap();
                    let identity = vec![
                        1.0, 0.0, 0.0, 0.0, //
                        0.0, 1.0, 0.0, 0.0, //
                        0.0, 0.0, 1.0, 0.0, //
                        0.0, 0.0, 0.0, 1.0,
                    ];
                    kernel
                        .transform_solid_binding(big, frame(identity))
                        .unwrap();
                    let small = kernel
                        .make_box_solid(2.0 * scale, 2.0 * scale, 2.0 * scale)
                        .unwrap();
                    // Half a turn about z, then to `at`.
                    let placed = vec![
                        -1.0,
                        0.0,
                        0.0,
                        at[0] * scale, //
                        0.0,
                        -1.0,
                        0.0,
                        at[1] * scale, //
                        0.0,
                        0.0,
                        1.0,
                        at[2] * scale, //
                        0.0,
                        0.0,
                        0.0,
                        1.0,
                    ];
                    kernel
                        .transform_solid_binding(small, frame(placed))
                        .unwrap();
                    read += 1;
                    let count = merged_errors(&mut kernel, &[big, small]);
                    assert_eq!(count > 0, errors, "{label}, cube at {at:?}: {count} errors");
                }
            }
        }
    }
    assert_eq!(read, 32);
}

/// #2375 review (round 8): `validateSolid` through the binding on the two
/// readings 57988ac5 got wrong. A `0.5` cube standing clear in the slot of a
/// U block (`makePolygon`, then `extrude` by `10`) at `(4.5917, 2.3589,
/// 0.1276)`: a face probe's ray passed a shared diagonal of the slot wall's
/// mesh and counted it twice, so the pair read disconnected; it validates,
/// while the cube buried in the block's arm (also flush with its outside) is
/// reported. The sphere less a lidded box (radius `1`, walls `±0.9`, lid at
/// `0.5769`, the CI failure in `regress_sphere_lidded_box_collar`): a probe on
/// a wall cap's disc cast a ray through a sliver between the lid cap's meshed
/// faces; the five caps validate.
#[test]
fn clear_cube_in_a_slot_and_lidded_box_caps_validate() {
    let translation = |x: f64, y: f64, z: f64| {
        vec![
            1.0, 0.0, 0.0, x, //
            0.0, 1.0, 0.0, y, //
            0.0, 0.0, 1.0, z, //
            0.0, 0.0, 0.0, 1.0,
        ]
    };
    for (at, errors) in [
        (
            [
                4.591_666_666_666_667,
                2.358_909_520_470_864_3,
                0.127_581_430_824_450_36,
            ],
            false,
        ),
        ([8.75, 5.0, 4.0], true),
        ([9.5, 5.0, 4.0], true),
    ] {
        let mut kernel = RemusKernel::new();
        let outline: Vec<f64> = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (8.0, 10.0),
            (8.0, 2.0),
            (2.0, 2.0),
            (2.0, 10.0),
            (0.0, 10.0),
        ]
        .iter()
        .flat_map(|&(x, y)| [x, y, 0.0])
        .collect();
        let face = kernel.make_polygon(outline).unwrap();
        let block = kernel.extrude_face(face, 0.0, 0.0, 1.0, 10.0).unwrap();
        let cube = kernel.make_box_solid(0.5, 0.5, 0.5).unwrap();
        kernel
            .transform_solid_binding(cube, translation(at[0], at[1], at[2]))
            .unwrap();
        for lumps in [[block, cube], [cube, block]] {
            let count = merged_errors(&mut kernel, &lumps);
            assert_eq!(
                count > 0,
                errors,
                "cube at {at:?}, {lumps:?}: {count} errors"
            );
        }
    }

    let (r, a) = (1.0_f64, 0.9_f64);
    let rho = a.mul_add(-a, r * r).sqrt();
    let c = 0.25_f64.mul_add(r - rho, rho);
    let mut kernel = RemusKernel::new();
    let sphere = kernel.make_sphere_solid(r, 64).unwrap();
    let walls = kernel
        .make_box_solid(2.0 * a, 2.0 * a, r + 5.0 + c)
        .unwrap();
    kernel
        .transform_solid_binding(walls, translation(-a, -a, -r - 5.0))
        .unwrap();
    let caps = kernel.cut(sphere, walls).unwrap();
    assert_eq!(kernel.validate_solid(caps).unwrap(), 0);
}
