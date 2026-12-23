//! `moveFaces` on a face pushed until it is flush with the one it reaches,
//! and on a boss's wall, through both batch envelopes. The flush move's
//! result has fewer faces than its source, so `moveFacesJournaled`, which
//! returns a history, refuses it; both build the boss.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The one result of `op`, whichever envelope runs it.
fn run(kernel: &mut RemusKernel, v2: bool, op: &str, args: &Value) -> Value {
    let plan = json!([{"op": op, "args": args}]).to_string();
    let out = if v2 {
        kernel.execute_batch_v2(&plan)
    } else {
        kernel.execute_batch(&plan)
    };
    serde_json::from_str::<Value>(&out).unwrap()[0].clone()
}

fn ok(kernel: &mut RemusKernel, v2: bool, op: &str, args: &Value) -> Value {
    let item = run(kernel, v2, op, args);
    assert!(item.get("ok").is_some(), "{op} {args}: {item}");
    item["ok"].clone()
}

/// The handle of the face of `solid` whose surface `pick` accepts.
fn face(kernel: &RemusKernel, solid: &Value, pick: impl Fn(&FaceSurface, bool) -> bool) -> usize {
    let id = kernel
        .resolve_solid(u32::try_from(solid.as_u64().unwrap()).unwrap())
        .unwrap();
    solid_faces(kernel.topo(), id)
        .unwrap()
        .into_iter()
        .find(|&face| {
            let data = kernel.topo().face(face).unwrap();
            pick(data.surface(), data.is_reversed())
        })
        .expect("the face")
        .index()
}

fn volume(kernel: &mut RemusKernel, v2: bool, solid: &Value) -> f64 {
    let args = json!({"solid": solid, "deflection": 0.01});
    ok(kernel, v2, "volume", &args).as_f64().unwrap()
}

#[test]
fn a_step_raised_flush_is_a_box_and_a_boss_grows() {
    for v2 in [false, true] {
        let mut kernel = RemusKernel::new();
        // 8 × 5 × 2 with 4 × 5 × 6 standing on its left half.
        let low = ok(
            &mut kernel,
            v2,
            "makeBox",
            &json!({"width": 8, "height": 5, "depth": 2}),
        );
        let high = ok(
            &mut kernel,
            v2,
            "makeBox",
            &json!({"width": 4, "height": 5, "depth": 6}),
        );
        let step = ok(
            &mut kernel,
            v2,
            "fuse",
            &json!({"solidA": low, "solidB": high}),
        );
        ok(&mut kernel, v2, "unifyFaces", &json!({"solid": step}));
        let lower = face(&kernel, &step, |surface, reversed| {
            matches!(surface, FaceSurface::Plane { normal, d }
                if normal.z() * if reversed { -1.0 } else { 1.0 } > 0.9
                    && (d / normal.z() - 2.0).abs() < 1e-9)
        });
        let args = json!({"solid": step, "faces": [lower], "distance": 4.0});
        let refused = run(&mut kernel, v2, "moveFacesJournaled", &args);
        assert!(refused.get("ok").is_none(), "{refused}");
        let block = ok(&mut kernel, v2, "moveFaces", &args);
        let got = volume(&mut kernel, v2, &block);
        assert!((got - 240.0).abs() < 1e-9, "{got}");
        let id = kernel
            .resolve_solid(u32::try_from(block.as_u64().unwrap()).unwrap())
            .unwrap();
        assert_eq!(solid_faces(kernel.topo(), id).unwrap().len(), 6);
        // Past it, still refused, and the source is still there.
        let past = json!({"solid": step, "faces": [lower], "distance": 5.0});
        let refused = run(&mut kernel, v2, "moveFaces", &past);
        assert!(refused.get("ok").is_none(), "{refused}");
        assert!((volume(&mut kernel, v2, &step) - 160.0).abs() < 1e-9);

        let post = ok(
            &mut kernel,
            v2,
            "makeCylinder",
            &json!({"radius": 3, "height": 5}),
        );
        let wall = face(&kernel, &post, |surface, _| {
            matches!(surface, FaceSurface::Cylinder(_))
        });
        let args = json!({"solid": post, "faces": [wall], "distance": 1.0});
        let grown = ok(&mut kernel, v2, "moveFaces", &args);
        let want = std::f64::consts::PI * 80.0;
        assert!((volume(&mut kernel, v2, &grown) - want).abs() < 1e-9 * want);
        ok(&mut kernel, v2, "moveFacesJournaled", &args);
    }
}
