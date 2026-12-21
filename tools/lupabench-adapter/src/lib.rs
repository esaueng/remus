//! The Remus adapter for lupabench, the real-part qualification suite.
//!
//! lupabench (a separate, kernel-neutral repository) replays real CAD
//! feature histories in a kernel and judges each result against the B-rep
//! the reference kernel produced. A kernel plugs in through the
//! `lupabench/1` adapter protocol: one process per request, one JSON request
//! line on stdin, one JSON response line on stdout. This crate is that
//! adapter for Remus:
//!
//! - `hello`: names the kernel and the features it replays.
//! - `replay`: builds a `lupabench.history/1` history (sketch profiles of
//!   lines, arcs and circles, extruded and combined by exact booleans) and
//!   measures the result.
//! - `reference`: reads STEP files with Remus's reader and measures them,
//!   for runs where Remus also reads the reference.
//!
//! A body is measured as Remus measures it: exact volume and area, the box
//! of its edges (exact for lines, circles and ellipses), its face, edge and
//! vertex counts and face kinds, both validators' verdict, and a display
//! mesh for the judge's surface-distance and material checks.

pub mod lumps;
pub mod measure;
pub mod protocol;
pub mod replay;

use std::time::Instant;

use remus_topology::Topology;
use serde_json::Value;

use crate::protocol::{Envelope, HISTORY_FORMAT, PROTOCOL, Request, Response};

/// Answer one request line, as the adapter reads it from stdin.
///
/// A replay request whose history uses a feature or segment `type` this
/// adapter does not know is answered `unsupported`, naming the type (the
/// judge reads that as an unsupported feature, not a crash). Any other
/// request that does not parse is an `error`.
#[must_use]
pub fn handle_line(text: &str) -> Response {
    let bad = |e: &dyn std::fmt::Display| Response::Error {
        reason: format!("bad request: {e}"),
    };
    let value: Value = match serde_json::from_str(text.trim()) {
        Ok(value) => value,
        Err(e) => return bad(&e),
    };
    if let Some(protocol) = value.get("protocol").and_then(Value::as_str)
        && protocol != PROTOCOL
    {
        return Response::Error {
            reason: format!("protocol {protocol} is not {PROTOCOL}"),
        };
    }
    if value.get("op").and_then(Value::as_str) == Some("replay")
        && let Some(history) = value.get("history")
    {
        if let Some(format) = history.get("format").and_then(Value::as_str)
            && format != HISTORY_FORMAT
        {
            return Response::Unsupported {
                feature: format!("history format {format}"),
                reason: String::new(),
            };
        }
        if let Some((kind, name)) = unknown_type(history) {
            return Response::Unsupported {
                feature: name.to_owned(),
                reason: format!("{HISTORY_FORMAT} {kind} type the adapter does not replay"),
            };
        }
    }
    match serde_json::from_value::<Envelope>(value) {
        Ok(envelope) => handle(envelope),
        Err(e) => bad(&e),
    }
}

/// The first feature or segment `type` in `history` this adapter does not
/// replay, with what it types (`feature` or `segment`). Parts of the
/// history that are not shaped as the format says are left to the typed
/// parse, which reports them as malformed.
fn unknown_type(history: &Value) -> Option<(&'static str, &str)> {
    for feature in history.get("features").and_then(Value::as_array)? {
        match feature.get("type").and_then(Value::as_str) {
            Some("extrude") | None => {}
            Some(other) => return Some(("feature", other)),
        }
        for placed in feature
            .get("profiles")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            let Some(profile) = placed.get("profile") else {
                continue;
            };
            let loops = profile.get("outer").into_iter().chain(
                profile
                    .get("holes")
                    .and_then(Value::as_array)
                    .into_iter()
                    .flatten(),
            );
            for l in loops {
                for segment in l
                    .get("segments")
                    .and_then(Value::as_array)
                    .into_iter()
                    .flatten()
                {
                    match segment.get("type").and_then(Value::as_str) {
                        Some("line" | "arc" | "circle") | None => {}
                        Some(other) => return Some(("segment", other)),
                    }
                }
            }
        }
    }
    None
}

/// Answer one request.
#[must_use]
pub fn handle(envelope: Envelope) -> Response {
    if envelope.protocol != PROTOCOL {
        return Response::Error {
            reason: format!("protocol {} is not {PROTOCOL}", envelope.protocol),
        };
    }
    match envelope.request {
        Request::Hello => Response::Hello {
            kernel: "remus".to_owned(),
            version: env!("CARGO_PKG_VERSION").to_owned(),
            capabilities: vec!["extrude".to_owned()],
        },
        Request::Replay {
            history, options, ..
        } => {
            if history.format != HISTORY_FORMAT {
                return Response::Unsupported {
                    feature: format!("history format {}", history.format),
                    reason: String::new(),
                };
            }
            let started = Instant::now();
            let mut topo = Topology::new();
            match replay::replay(&mut topo, &history) {
                Ok(solid) => {
                    measure::respond(&mut topo, &[solid], options, started, "measure:empty")
                }
                Err(refusal) => refusal.into_response(),
            }
        }
        Request::Reference { files, options, .. } => {
            let started = Instant::now();
            let mut topo = Topology::new();
            let mut solids = Vec::new();
            for file in &files {
                let text = match std::fs::read_to_string(file) {
                    Ok(text) => text,
                    Err(e) => {
                        return Response::Error {
                            reason: format!("{}: {e}", file.display()),
                        };
                    }
                };
                match remus_io::step::reader::read_step(&text, &mut topo) {
                    Ok(read) => solids.extend(read),
                    Err(e) => {
                        return Response::Refused {
                            stage: "import".to_owned(),
                            reason: e.to_string(),
                        };
                    }
                }
            }
            if solids.is_empty() {
                return Response::Refused {
                    stage: "import".to_owned(),
                    reason: "no solids".to_owned(),
                };
            }
            measure::respond(&mut topo, &solids, options, started, "import")
        }
    }
}
