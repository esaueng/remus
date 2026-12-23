//! A plan runner for batch contract tests: the AI CAD demo's plans sent one
//! step per batch, through `executeBatch` or `executeBatchV2`, as the demo's
//! plan runner sends them, and the checks a built solid is held to.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// Runs plan steps one batch each, so later steps name the solids earlier
/// ones returned. A step's `"$n"` string arguments are the result of step
/// `n`. Returns every step's cell.
pub(super) struct Plan {
    kernel: RemusKernel,
    v2: bool,
    /// Every step's cell, in order.
    pub(super) results: Vec<Value>,
}

impl Plan {
    pub(super) fn new(v2: bool) -> Self {
        Self {
            kernel: RemusKernel::new(),
            v2,
            results: Vec::new(),
        }
    }

    fn resolve(&self, value: &Value) -> Value {
        match value {
            Value::String(s) if s.starts_with('$') => {
                let n: usize = s[1..].parse().unwrap();
                self.results[n]["ok"].clone()
            }
            Value::Array(items) => Value::Array(items.iter().map(|v| self.resolve(v)).collect()),
            Value::Object(map) => Value::Object(
                map.iter()
                    .map(|(k, v)| (k.clone(), self.resolve(v)))
                    .collect(),
            ),
            other => other.clone(),
        }
    }

    pub(super) fn call(&mut self, op: &str, args: &Value) -> Value {
        let request = json!([{"op": op, "args": self.resolve(args)}]).to_string();
        let response = if self.v2 {
            self.kernel.execute_batch_v2(&request)
        } else {
            self.kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        cells.into_iter().next().unwrap()
    }

    /// Runs one step and records its cell; panics when it fails.
    fn step(&mut self, op: &str, args: &Value) -> Value {
        let cell = self.call(op, args);
        assert!(
            cell.get("ok").is_some(),
            "v2={} {op} {args}: {cell}",
            self.v2
        );
        self.results.push(cell.clone());
        cell["ok"].clone()
    }

    pub(super) fn run(&mut self, steps: &[(&str, Value)]) -> Value {
        let mut last = Value::Null;
        for (op, args) in steps {
            last = self.step(op, args);
        }
        last
    }

    /// Validation, a watertight mesh, the volume within `rel` and the
    /// probes, all through the batch.
    pub(super) fn check(
        &mut self,
        what: &str,
        solid: &Value,
        volume: f64,
        rel: f64,
        probes: &[([f64; 3], bool)],
    ) {
        let what = format!("v2={} {what}", self.v2);
        let cell = self.call("validateSolid", &json!({"solid": solid}));
        assert_eq!(cell["ok"], 0, "{what}: {cell}");
        let cell = self.call("meshQuality", &json!({"solid": solid, "deflection": 0.05}));
        assert_eq!(cell["ok"]["isWatertight"], true, "{what}: {cell}");
        let cell = self.call("massProperties", &json!({"solid": solid}));
        let got = cell["ok"]["volume"].as_f64().unwrap();
        assert!(
            (got - volume).abs() <= rel * volume,
            "{what}: volume {got} vs {volume}"
        );
        for &([x, y, z], inside) in probes {
            let cell = self.call(
                "classifyPoint",
                &json!({"solid": solid, "x": x, "y": y, "z": z}),
            );
            let want = if inside { "inside" } else { "outside" };
            assert_eq!(
                cell["ok"].as_str().map(str::to_ascii_lowercase).as_deref(),
                Some(want),
                "{what}: probe ({x}, {y}, {z}): {cell}"
            );
        }
    }
}
