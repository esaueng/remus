//! P-Class 8.1 execution-surface cross-check: native vs batch contract.
//!
//! Every committed `opseq81-*.json` bundle replays natively (see
//! `crates/operations/tests/op_seq_81.rs`, whose finding tests pin
//! the verdicts) and here through the actual `executeBatchV2` dispatch path
//! — the same contract the built WASM package serves. For each bundle the
//! test appends read-only probes (`validateSolid`, `volume`, `meshQuality`)
//! on the final produced solid and checks the pinned acceptance or defect signature:
//!
//! - fixed orientation findings F1/F2/F5/F10/F11/F12/F16/F17 and the B38
//!   sphere–torus intersect legs must validate clean and mesh
//!   watertight with their closed-form volumes through batch.
//! - fixed material findings F3/F6/F8 must retain their independently derived
//!   remainders and mesh watertight through batch.
//!
//! A mismatch between the native verdict and the batch signature separates
//! engine defects from binding, package-provenance, and harness defects:
//! the native battery is the reference, batch is the surface under test.
//! Exact/approximate quality distinctions are preserved by pinning volumes,
//! never just success.

#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// Campaign diagnostics print per-bundle signatures by design; the workspace
// denies `print_stdout`, so allow it file-wide here.
#![allow(clippy::print_stdout)]

use remus_wasm::repro::ReproBundle;
use serde_json::Value;

// Share the native-only bundle adapter without exporting a second kernel API.
#[path = "../src/repro/opseq81.rs"]
mod opseq81;
use opseq81::{is_producer, produced_handle};
use remus_wasm::kernel::RemusKernel;

#[derive(Clone, Copy)]
enum ValidateExpect {
    /// The result must validate clean.
    Clean,
}

struct CrossCheck {
    file: &'static str,
    signature: Signature,
}

enum Signature {
    /// A produced solid carries the pinned defect signature (volume,
    /// validation, watertightness).
    Probes {
        volume_near: (f64, f64),
        validate: ValidateExpect,
        /// When set, the mesh watertightness flag must equal it.
        watertight: Option<bool>,
    },
    /// The sequence ends in a typed refusal at `op_index`, with every
    /// earlier operation succeeding exactly.
    TerminalError { op_index: usize, refusal: Refusal },
}

/// The pinned `executeBatchV2` envelope of a terminal refusal.
#[derive(Clone, Copy)]
struct Refusal {
    code: &'static str,
    category: &'static str,
    /// Native registry code in `details.kernelCode`, when one exists.
    kernel_code: Option<&'static str>,
    message: &'static str,
}

/// F7: the offset of a body with trimmed arcs between a plane and a
/// cylinder, refused before construction as unsupported (still the generic
/// `operation_failed` envelope).
const TRIMMED_ARC_REFUSAL: Refusal = Refusal {
    code: "operation_failed",
    category: "internal",
    kernel_code: None,
    message: "no construction for trimmed circle edge",
};

/// A certified inward-offset collapse of a planar body.
const COLLAPSE_REFUSAL: Refusal = Refusal {
    code: "invalid_argument",
    category: "invalid_input",
    kernel_code: Some("offset_collapsed"),
    message: "collapsed the solid",
};

/// Pinned batch signatures for the retained 8.1 findings. Volumes use the
/// native `READ_DEFLECTION` (0.1); tolerances are gross-agreement bands —
/// precise oracles live in the native battery, this file separates engine
/// from surface.
fn cross_checks() -> Vec<CrossCheck> {
    vec![
        CrossCheck {
            file: "opseq81-sphere-cap-classification.json",
            signature: Signature::Probes {
                // Independent two-sphere lens formula; the native geometric
                // matrix retains the exact material and tighter quantity gates.
                volume_near: (867.071_429_497_175_1, 0.01),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-coax-intersect-orientation.json",
            signature: Signature::Probes {
                volume_near: (std::f64::consts::PI, 1e-9),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-coax-fuse-orientation.json",
            signature: Signature::Probes {
                volume_near: (2.75 * std::f64::consts::PI, 1e-9),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-rotated-cut-material.json",
            signature: Signature::Probes {
                volume_near: (30.240_105_421_226_68, 1e-4),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-box-cyl-cut-orientation.json",
            signature: Signature::Probes {
                // Cylinder minus the first-quadrant rectangle [0,1.5] x [0,1].
                // The overlap area is sqrt(5)/4 + 9 asin(2/3)/8.
                volume_near: (
                    6.5 * (2.25 * std::f64::consts::PI
                        - (5.0_f64.sqrt() / 4.0 + 1.125 * (2.0_f64 / 3.0).asin())),
                    1e-4,
                ),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-rotated-intersect-volumes.json",
            signature: Signature::Probes {
                volume_near: (32.210_818, 0.5),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-sphere-minus-box-mesh.json",
            signature: Signature::Probes {
                volume_near: (
                    7.0 * std::f64::consts::PI / 6.0,
                    1e-4 * 7.0 * std::f64::consts::PI / 6.0,
                ),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-inward-offset-fuse-untyped.json",
            signature: Signature::TerminalError {
                op_index: 3,
                refusal: TRIMMED_ARC_REFUSAL,
            },
        },
        CrossCheck {
            file: "opseq81-box-offset-zero-thickness.json",
            signature: Signature::TerminalError {
                op_index: 3,
                refusal: COLLAPSE_REFUSAL,
            },
        },
        CrossCheck {
            file: "opseq81-box-offset-pass-through.json",
            signature: Signature::TerminalError {
                op_index: 6,
                refusal: COLLAPSE_REFUSAL,
            },
        },
        CrossCheck {
            file: "opseq81-sphere-box-fuse-mesh.json",
            signature: Signature::Probes {
                volume_near: (
                    1.0 + 7.0 * std::f64::consts::PI / 6.0,
                    1e-4 * (1.0 + 7.0 * std::f64::consts::PI / 6.0),
                ),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-pointed-cone-offset-mesh.json",
            signature: Signature::Probes {
                volume_near: (
                    std::f64::consts::PI * (1.25 + std::f64::consts::SQRT_2 / 4.0).powi(3) / 3.0,
                    1e-6,
                ),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-sphere-cyl-fuse-orientation.json",
            signature: Signature::Probes {
                // Cylinder plus lower hemisphere: π + 2π/3. The batch
                // preview request uses the measurement mesh's fine clamp.
                volume_near: (5.0 * std::f64::consts::PI / 3.0, 0.001),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-translated-cyl-cut-orientation.json",
            signature: Signature::Probes {
                // Height-2 crescent: r6 stock minus r8 tool at distance sqrt5.
                // Independent circle-sector overlap, not a kernel reading.
                volume_near: (
                    2.0 * (36.0 * (23.0 / (12.0 * 5.0_f64.sqrt())).acos()
                        - 64.0 * (33.0 / (16.0 * 5.0_f64.sqrt())).acos()
                        + 191.0_f64.sqrt() / 2.0),
                    1e-4,
                ),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-pointed-cone-fuse-orientation.json",
            signature: Signature::Probes {
                // A placed unit cylinder and a disjoint unit apex-down cone:
                // pi + pi/3 exactly. The batch `volume` probe meshes this
                // two-lump shell and reads 4.18730 (-3.6e-4).
                volume_near: (std::f64::consts::PI * 4.0 / 3.0, 2e-3),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-placed-sphere-box-cut-mesh.json",
            signature: Signature::Probes {
                volume_near: (112.711_520_498_865_48, 1e-4),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-frustum-cone-offset-mesh.json",
            signature: Signature::Probes {
                volume_near: (
                    {
                        let a = 4.0 + (13.0_f64.sqrt() + 2.0) / 12.0;
                        let b = 2.0 + (13.0_f64.sqrt() - 2.0) / 12.0;
                        std::f64::consts::PI * 3.5 * (a * a + a * b + b * b) / 3.0
                    },
                    2e-5,
                ),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-cylinder-offset-mesh.json",
            signature: Signature::Probes {
                volume_near: (9.0 * std::f64::consts::PI / 32.0, 1e-9),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-equal-frustum-fuse-orientation.json",
            signature: Signature::Probes {
                // Independent horizontal-disc overlap integral; the native
                // and packaged matrices retain the tighter quantity gates.
                volume_near: (426.554_124_672_275_07, 0.05),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-sphere-torus-crescent-intersect.json",
            signature: Signature::Probes {
                // B38 seed 5201: sphere r5 at (0,3,0) ∩ torus R5.5/r2.75, an
                // independent slice integral of disc ∩ annulus areas.
                volume_near: (241.467_103_793_182_87, 0.05),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-torus-sphere-disc-intersect.json",
            signature: Signature::Probes {
                // B38 seed 1146: torus R4/r2 at (-7,0,-3) ∩ sphere r8, the
                // same independent slice integral.
                volume_near: (135.979_005_791_330_85, 0.05),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
        CrossCheck {
            file: "opseq81-mirrored-box-intersect-orientation.json",
            signature: Signature::Probes {
                // The quarter of the unit disc in x >= 0, y <= 0, one tall.
                volume_near: (std::f64::consts::FRAC_PI_4, 1e-9),
                validate: ValidateExpect::Clean,
                watertight: Some(true),
            },
        },
    ]
}

fn ok_at(results: &[Value], index: usize) -> &Value {
    results
        .get(index)
        .unwrap_or_else(|| panic!("batch returned no result for op {index}"))
}

#[test]
fn opseq81_native_batch_crosscheck() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/repro");
    for check in cross_checks() {
        // Fresh kernel per bundle: handles are dense from zero only in a
        // fresh arena (reusing one kernel across bundles aliases solid 2
        // of bundle N onto bundle 1's result — a harness defect that once
        // read F1's pi as F2's fuse volume).
        let mut kernel = remus_wasm::kernel::RemusKernel::new();
        let path = format!("{dir}/{}", check.file);
        let json = std::fs::read_to_string(&path).unwrap_or_else(|_| {
            panic!(
                "{}: bundle must exist — commit it with the finding",
                check.file
            )
        });
        let bundle =
            ReproBundle::from_json(&json).unwrap_or_else(|e| panic!("{}: {e}", check.file));
        // Deterministic replay through the batch contract (two fresh-kernel
        // runs must agree byte-for-byte before any signature is checked).
        bundle
            .run()
            .unwrap_or_else(|e| panic!("{}: {e}", check.file));

        let response = opseq81::execute(&bundle, &mut kernel).unwrap();
        let prefix: Vec<Value> =
            serde_json::from_str(&response).expect("batch response must parse");
        match check.signature {
            Signature::TerminalError { op_index, refusal } => {
                // No probes: nothing is produced past the terminal op. The
                // prefix must succeed exactly as natively; the terminal op
                // must error (never silently succeed, never crash the
                // batch); nothing may execute past it with a fabricated ok.
                let results = &prefix;
                assert_eq!(
                    results.len(),
                    bundle.operations.len(),
                    "{}: batch must answer every op",
                    check.file
                );
                for (i, result) in results.iter().enumerate().take(op_index) {
                    assert!(
                        result.get("ok").is_some(),
                        "{}: prefix op {i} errors through batch but succeeds natively: {result}",
                        check.file
                    );
                }
                let terminal = ok_at(results, op_index);
                let code = terminal
                    .get("error")
                    .and_then(|e| e.get("code"))
                    .and_then(Value::as_str)
                    .unwrap_or_else(|| {
                        panic!(
                            "{}: terminal op must refuse through batch, got {terminal}",
                            check.file
                        )
                    });
                assert_eq!(code, refusal.code, "{}", check.file);
                assert_eq!(
                    terminal["error"]["category"], refusal.category,
                    "{}",
                    check.file
                );
                assert_eq!(
                    terminal["error"]["details"]["kernelCode"].as_str(),
                    refusal.kernel_code,
                    "{}",
                    check.file
                );
                assert!(
                    terminal["error"]["message"]
                        .as_str()
                        .unwrap()
                        .contains(refusal.message),
                    "{}: {terminal}",
                    check.file
                );
                println!(
                    "B81XCHECK {}: terminal error `{code}` at op {op_index}",
                    check.file
                );
                continue;
            }
            Signature::Probes { .. } => {}
        }
        let Signature::Probes {
            volume_near,
            validate,
            watertight,
        } = check.signature
        else {
            unreachable!("terminal-error bundles continue above");
        };
        // Run the prefix alone first: every op must succeed through batch
        // exactly as it does natively (a batch-side error where native
        // succeeds is a binding/package defect, never the retained engine
        // defect).
        assert_eq!(
            prefix.len(),
            bundle.operations.len(),
            "{}: batch must answer every op",
            check.file
        );
        for (i, result) in prefix.iter().enumerate() {
            assert!(
                result.get("ok").is_some(),
                "{}: op {i} errors through batch but succeeds natively: {result}",
                check.file
            );
        }
        // Read the final produced handle back out of its response envelope
        // — never predict it. Some booleans retain internal intermediate
        // solids (F11's fuse lands on 5, not the dense 3); probing a
        // predicted slot reads whatever the intermediate happens to be.
        let solid = bundle
            .operations
            .iter()
            .zip(prefix.iter())
            .filter(|(op, _)| is_producer(op))
            .filter_map(|(_, res)| produced_handle(res))
            .next_back()
            .unwrap_or_else(|| {
                panic!(
                    "{}: last producer op reports no handle through batch",
                    check.file
                )
            });
        let probes = vec![
            serde_json::json!({"op": "validateSolid", "args": {"solid": solid}}),
            serde_json::json!({"op": "volume", "args": {"solid": solid, "deflection": 0.1}}),
            serde_json::json!({"op": "meshQuality", "args": {"solid": solid, "deflection": 0.01}}),
        ];
        let request = serde_json::to_string(&probes).expect("probe batch serializes");
        let response = kernel.execute_batch_v2(&request);
        let results: Vec<Value> =
            serde_json::from_str(&response).expect("batch response must parse");
        assert_eq!(
            results.len(),
            3,
            "{}: batch must answer every probe",
            check.file
        );
        let base = 0;
        let validation = ok_at(&results, base);
        let volume = ok_at(&results, base + 1);
        let mesh = ok_at(&results, base + 2);

        match validate {
            ValidateExpect::Clean => {
                assert_eq!(
                    validation.get("ok").and_then(Value::as_u64),
                    Some(0),
                    "{}: native validates clean but batch reports errors: {validation}",
                    check.file
                );
            }
        }
        let v = volume.get("ok").and_then(Value::as_f64).unwrap_or_else(|| {
            panic!(
                "{}: volume must read through batch, got {volume}",
                check.file
            )
        });
        assert!(
            (v - volume_near.0).abs() <= volume_near.1,
            "{}: batch volume {v} outside {:?} (engine/binding divergence)",
            check.file,
            volume_near
        );
        if let Some(want) = watertight {
            let got = mesh
                .get("ok")
                .and_then(|m| m.get("isWatertight"))
                .and_then(Value::as_bool)
                .unwrap_or_else(|| {
                    panic!(
                        "{}: meshQuality must report watertightness, got {mesh}",
                        check.file
                    )
                });
            assert_eq!(
                got, want,
                "{}: batch watertight={got}, native battery says {want}",
                check.file
            );
        }
        println!(
            "B81XCHECK {}: batch signature holds (volume {v:.6})",
            check.file
        );
    }
}

#[test]
fn f13_both_batches_keep_holed_sphere_mesh_closed_on_cache_replay() {
    let bundle = ReproBundle::from_json(include_str!(
        "repro/opseq81-placed-sphere-box-cut-mesh.json"
    ))
    .unwrap();
    for v2 in [false, true] {
        for (operation, reverse, expected) in [
            ("cut", false, 112.711_520_498_865_48),
            ("fuse", false, 113.711_520_498_865_48),
            ("fuse", true, 113.711_520_498_865_48),
            ("intersect", false, 0.385_815_030_367_076_43),
        ] {
            let mut kernel = remus_wasm::kernel::RemusKernel::new();
            let mut ops = bundle.operations.clone();
            ops[3]["args"]["operation"] = serde_json::json!(operation);
            if reverse {
                ops[3]["args"]["solidA"] = serde_json::json!(0);
                ops[3]["args"]["solidB"] = serde_json::json!(1);
            }
            let run = |kernel: &mut remus_wasm::kernel::RemusKernel, request: &str| {
                if v2 {
                    kernel.execute_batch_v2(request)
                } else {
                    kernel.execute_batch(request)
                }
            };
            let prefix: Vec<Value> =
                serde_json::from_str(&run(&mut kernel, &serde_json::to_string(&ops).unwrap()))
                    .unwrap();
            assert!(
                prefix.iter().all(|cell| cell.get("ok").is_some()),
                "{prefix:?}"
            );
            assert_eq!(prefix[3]["ok"]["quality"], "exact");
            let solid = produced_handle(&prefix[3]).unwrap();
            for deflection in [0.1, 0.01, 0.003] {
                let probes = serde_json::json!([
                    {"op":"validateSolid","args":{"solid":solid}},
                    {"op":"volume","args":{"solid":solid,"deflection":0.0001}},
                    {"op":"meshQuality","args":{"solid":solid,"deflection":deflection}}
                ])
                .to_string();
                let cold = run(&mut kernel, &probes);
                let warm = run(&mut kernel, &probes);
                assert_eq!(cold, warm, "F13 {operation} batchv2={v2}: cache replay");
                let cells: Vec<Value> = serde_json::from_str(&cold).unwrap();
                assert_eq!(cells[0]["ok"], 0);
                assert!((cells[1]["ok"].as_f64().unwrap() - expected).abs() < expected * 2e-4);
                assert_eq!(
                    cells[2]["ok"]["isWatertight"], true,
                    "F13 {operation} d={deflection}: {cells:?}"
                );
                assert_eq!(cells[2]["ok"]["boundaryEdges"], 0);
                assert_eq!(cells[2]["ok"]["nonManifoldEdges"], 0);
            }
        }
    }
}

/// The intersection leaves scratch solids. Both transforms and the fuse
/// must use public results even though the positional handles still exist.
#[test]
fn campaign_v3_sphere_box_replays_returned_solids() {
    let mut bundle =
        ReproBundle::from_json(include_str!("repro/opseq81-seed-4023379407181500831.json"))
            .unwrap();
    // The last producer is an independent box. Probe the preceding fuse
    // by logical handle, comparing with the native battery's volume.
    bundle.operations.push(serde_json::json!(
        {"op":"volume", "args":{"solid":4, "deflection":0.1}}
    ));
    // A point in each placed component, outside the original pair. A
    // disjoint fuse's volume alone cannot distinguish missed transforms.
    for [x, y, z] in [[2.0, -2.5, -2.0], [8.0, -1.0, 1.5]] {
        bundle.operations.push(serde_json::json!(
            {"op":"classifyPoint","args":{"solid":4,"x":x,"y":y,"z":z}}
        ));
    }
    bundle.expect.resize_with(8, || None);
    bundle.expect.push(Some(remus_wasm::repro::Expectation {
        ok_near: Some(163.590_232),
        tol: Some(0.05),
        ..Default::default()
    }));
    bundle.run().unwrap();

    let response = opseq81::execute(&bundle, &mut RemusKernel::new()).unwrap();
    let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
    assert!(cells.iter().all(|c| c.get("ok").is_some()), "{cells:?}");
    assert_eq!(cells[2]["ok"]["quality"], "exact");
    assert_eq!(cells[6]["ok"]["quality"], "exact");
    assert!((cells[8]["ok"].as_f64().unwrap() - 163.590_232).abs() < 0.05);
    assert_eq!(cells[9]["ok"], "inside");
    assert_eq!(cells[10]["ok"], "inside");
}

#[test]
fn campaign_v3_rejects_consumed_operands_and_v2_keeps_arena_ids() {
    let mut bundle =
        ReproBundle::from_json(include_str!("repro/opseq81-seed-4023379407181500831.json"))
            .unwrap();
    bundle.operations.truncate(3);
    bundle
        .operations
        .push(serde_json::json!({"op":"copySolid","args":{"solid":0}}));
    assert!(
        bundle
            .run()
            .unwrap_err()
            .to_string()
            .contains("unbound logical solid 0")
    );
    bundle.description = bundle.description.replace("op_seq_81/v3", "op_seq_81/v2");
    let response = opseq81::execute(&bundle, &mut RemusKernel::new()).unwrap();
    let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
    assert!(produced_handle(&cells[3]).is_some(), "{cells:?}");
    bundle.run().unwrap();
}

#[test]
fn campaign_v3_failed_producer_stops_before_later_bindings() {
    let mut bundle =
        ReproBundle::from_json(include_str!("repro/opseq81-seed-4023379407181500831.json"))
            .unwrap();
    bundle.operations[1]["args"]["width"] = Value::Null;
    let output = opseq81::execute(&bundle, &mut RemusKernel::new()).unwrap();
    let cells: Vec<Value> = serde_json::from_str(&output).unwrap();
    assert_eq!(cells.len(), 2);
    assert_eq!(cells[0]["ok"], 0);
    assert_eq!(cells[1]["error"]["code"], "invalid_argument");
    // The complete bundle fails with its original, short prefix.
    let failure = bundle.run().unwrap_err().to_string();
    assert!(failure.contains("expected 8 results, got 2") && failure.contains("invalid_argument"));
}
