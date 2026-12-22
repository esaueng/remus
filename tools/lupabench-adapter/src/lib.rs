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
//! - `replay`: builds a `lupabench.history/1` or `/2` history (sketch
//!   profiles of lines, arcs and circles, extruded or revolved and combined
//!   by exact booleans, with fillets and chamfers on selected edges) and
//!   measures the result.
//! - `reference`: reads STEP files with Remus's reader and measures them,
//!   for runs where Remus also reads the reference.
//!
//! A body is measured as Remus measures it: exact volume and area, the box
//! of its edges and of the faces that bulge past them (exact but for
//! splines, see [`measure`]), its face, edge and vertex counts and face kinds, both validators' verdict, and a display
//! mesh for the judge's surface-distance and material checks.

pub mod lumps;
pub mod measure;
pub mod protocol;
pub mod replay;
pub mod select;

use std::time::Instant;

use remus_topology::Topology;
use serde::Deserialize;
use serde_json::Value;

use crate::protocol::{Envelope, Options, PROTOCOL, Request, Response, feature_types};

/// The response line the adapter writes for one request line: what
/// [`handle_line`] answers, serialized, or an `error` line when that answer
/// cannot be written (a body holding a number that is not finite).
#[must_use]
pub fn answer_line(text: &str) -> String {
    handle_line(text).to_line().unwrap_or_else(|e| {
        Response::Error {
            reason: format!("unwritable response: {e}"),
        }
        .to_line()
        .unwrap_or_default()
    })
}

/// The fields every replay request must carry, read before its history's
/// types are looked at, so a malformed request is an `error` whatever
/// features it names.
#[derive(Deserialize)]
struct ReplayFields {
    protocol: String,
    #[serde(rename = "id")]
    _id: String,
    #[serde(rename = "options")]
    _options: Options,
    history: HistoryFields,
}

/// The shape of a history, its features left unread.
#[derive(Deserialize)]
struct HistoryFields {
    format: String,
    features: Vec<Value>,
}

/// Answer one request line, as the adapter reads it from stdin.
///
/// A replay request whose envelope is well formed but whose history uses a
/// feature, segment or edge selector `type` this adapter does not know,
/// anywhere in it, is answered `unsupported`, naming the type (the judge
/// reads that as an unsupported feature, not a crash). Any other request
/// that does not parse, a malformed envelope included, is an `error`.
#[must_use]
pub fn handle_line(text: &str) -> Response {
    let bad = |e: &dyn std::fmt::Display| Response::Error {
        reason: format!("bad request: {e}"),
    };
    let value: Value = match serde_json::from_str(text.trim()) {
        Ok(value) => value,
        Err(e) => return bad(&e),
    };
    if value.get("op").and_then(Value::as_str) == Some("replay") {
        let fields = match ReplayFields::deserialize(&value) {
            Ok(fields) => fields,
            Err(e) => return bad(&e),
        };
        if fields.protocol != PROTOCOL {
            return Response::Error {
                reason: format!("protocol {} is not {PROTOCOL}", fields.protocol),
            };
        }
        let format = &fields.history.format;
        let Some(known) = feature_types(format) else {
            return unknown_format(format);
        };
        if let Some((kind, name)) = unknown_type(&fields.history.features, known) {
            return Response::Unsupported {
                feature: name,
                reason: format!("{format} {kind} type the adapter does not replay"),
            };
        }
    }
    match serde_json::from_value::<Envelope>(value) {
        Ok(envelope) => handle(envelope),
        Err(e) => bad(&e),
    }
}

fn unknown_format(format: &str) -> Response {
    Response::Unsupported {
        feature: format!("history format {format}"),
        reason: String::new(),
    }
}

/// The first feature, segment or edge selector `type` in `features` this
/// adapter does not replay, with what it types; `known` are the feature
/// types of the history's format. Parts of the history that are not shaped
/// as the format says are left to the typed parse, which reports them as
/// malformed.
fn unknown_type(features: &[Value], known: &[&str]) -> Option<(&'static str, String)> {
    for feature in features {
        match feature.get("type").and_then(Value::as_str) {
            Some(name) if !known.contains(&name) => return Some(("feature", name.to_owned())),
            _ => {}
        }
        for selector in feature
            .get("edges")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            match selector.get("type").and_then(Value::as_str) {
                Some("all" | "through" | "nearest" | "parallel" | "extreme" | "face") | None => {}
                Some(other) => return Some(("edge selector", other.to_owned())),
            }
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
                        Some(other) => return Some(("segment", other.to_owned())),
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
            capabilities: ["extrude", "revolve", "fillet", "chamfer"]
                .map(str::to_owned)
                .to_vec(),
        },
        Request::Replay {
            history, options, ..
        } => {
            let Some(known) = feature_types(&history.format) else {
                return unknown_format(&history.format);
            };
            if let Some(kind) = history
                .features
                .iter()
                .map(protocol::Feature::kind)
                .find(|kind| !known.contains(kind))
            {
                return Response::Unsupported {
                    feature: kind.to_owned(),
                    reason: format!("{} has no such feature type", history.format),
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
