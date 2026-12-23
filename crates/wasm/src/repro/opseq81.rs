//! Bind logical operands for the native 8.1 campaign before batch dispatch.
use super::{RemusKernel, ReproBundle};
use serde_json::Value;

/// Producer-op names, shared with the response parser below.
pub fn is_producer(op: &Value) -> bool {
    matches!(
        op.get("op").and_then(Value::as_str).unwrap_or(""),
        "makeBox"
            | "makeCylinder"
            | "makeSphere"
            | "makeCone"
            | "makeTorus"
            | "booleanWithQuality"
            | "copySolid"
            | "copyAndTransformSolid"
            | "mirror"
            | "offsetSolidV2"
    )
}

/// Read the produced handle back out of a batch response envelope: bare
/// numbers (`{"ok": 2}`) or quality envelopes (`{"ok": {"solid": 5,
/// ...}}`). Never predict when the surface tells you: some booleans
/// retain internal intermediate solids (F11's fuse lands on 5, not the
/// dense 3), so dense prediction misprobes them. Returns `None` for
/// read-only ops.
pub fn produced_handle(result: &Value) -> Option<u32> {
    let ok = result.get("ok")?;
    if let Some(h) = ok.as_u64() {
        return u32::try_from(h).ok();
    }
    ok.get("solid")?.as_u64()?.try_into().ok()
}

/// V3 alone uses producer numbers. Retain the original single request for
/// positional bundles, including their batch limits and operation indices.
pub fn execute(bundle: &ReproBundle, kernel: &mut RemusKernel) -> Result<String, String> {
    if !bundle
        .description
        .split_whitespace()
        .any(|word| word == "source=op_seq_81/v3")
    {
        return Ok(kernel.execute_batch_v2(&Value::Array(bundle.operations.clone()).to_string()));
    }

    let mut bindings: Vec<Option<u32>> = Vec::new();
    let mut output = String::from("[");
    for (index, original) in bundle.operations.iter().enumerate() {
        let mut op = original.clone();
        for key in ["solid", "solidA", "solidB"] {
            if let Some(operand) = op["args"].get_mut(key) {
                let handle = operand.as_u64().and_then(|h| usize::try_from(h).ok());
                let id = handle
                    .and_then(|h| bindings.get(h))
                    .copied()
                    .flatten()
                    .ok_or_else(|| format!("op {index}: unbound logical {key} {operand}"))?;
                *operand = Value::from(id);
            }
        }

        let response = kernel.execute_batch_v2(&Value::Array(vec![op]).to_string());
        let [result]: [Value; 1] =
            serde_json::from_str(&response).map_err(|e| format!("op {index}: {e}"))?;
        // Preserve the raw response bytes for the two-run determinism check.
        if index != 0 {
            output.push(',');
        }
        output.push_str(&response[1..response.len() - 1]);
        if is_producer(original) {
            if result.get("error").is_some() {
                // No later handle can be assigned reliably. The runner will
                // report a short prefix if the failure was not terminal.
                break;
            }
            let id = produced_handle(&result)
                .ok_or_else(|| format!("op {index}: missing produced solid in {result}"))?;
            if original["op"] == "booleanWithQuality" {
                for key in ["solidA", "solidB"] {
                    if let Some(slot) = original["args"][key]
                        .as_u64()
                        .and_then(|h| usize::try_from(h).ok())
                        .and_then(|h| bindings.get_mut(h))
                    {
                        *slot = None;
                    }
                }
            }
            bindings.push(Some(id));
        }
    }
    output.push(']');
    Ok(output)
}
