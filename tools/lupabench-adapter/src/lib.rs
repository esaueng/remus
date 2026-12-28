//! The Remus adapter for lupabench, the real-part qualification suite.
//!
//! lupabench (a separate, kernel-neutral repository) replays real CAD
//! feature histories in a kernel and judges each result against the B-rep
//! the reference kernel produced. A kernel plugs in through the
//! `lupabench/1` adapter protocol: JSON requests on stdin, one line each, and
//! one line on stdout for each answer. This crate is that adapter for Remus:
//!
//! - `hello`: names the kernel and the features it replays.
//! - `replay`: builds a `lupabench.history/1`, `/2` or `/3` history (sketch
//!   profiles of lines, arcs and circles, extruded or revolved and combined
//!   by exact booleans, with fillets and chamfers on selected edges, patterns
//!   and mirrors, shells, and edits by faces) and measures the result.
//! - `reference`: reads STEP files with Remus's reader and measures them,
//!   for runs where Remus also reads the reference.
//! - `open`, `edit`, `measure`, `export` and `cancel`: a job, in which one
//!   process keeps a part and changes it step by step (see [`job`]).
//!
//! A body is measured as Remus measures it: exact volume and area, the box
//! of its edges and of the faces that bulge past them (exact but for
//! splines, see [`measure`]), its face, edge and vertex counts and face kinds, both validators' verdict, and a display
//! mesh for the judge's surface-distance and material checks.

pub mod copies;
mod edit;
pub mod job;
pub mod lumps;
pub mod measure;
pub mod protocol;
pub mod replay;
pub mod select;

use std::time::Instant;

use remus_math::context::CancellationToken;
use remus_topology::Topology;
use serde::Deserialize;
use serde_json::Value;

use crate::job::Session;
use crate::protocol::{
    Envelope, FEATURE_TYPES, History, OPERATIONS, Options, PROTOCOL, Request, Response, Source,
    feature_types,
};

/// The response line the adapter writes for one request line on its own:
/// what [`handle_line`] answers, serialized.
#[must_use]
pub fn answer_line(text: &str) -> String {
    Session::default().answer_line(text, &CancellationToken::new())
}

/// Answer one request line on its own, as the adapter reads it from stdin.
#[must_use]
pub fn handle_line(text: &str) -> Response {
    Session::default().handle_line(text, &CancellationToken::new())
}

/// Answer one request on its own.
#[must_use]
pub fn handle(envelope: Envelope) -> Response {
    Session::default().handle(envelope, &CancellationToken::new())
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

/// The fields every request to open or edit a part must carry, read before
/// the types of its history are looked at.
#[derive(Deserialize)]
struct JobFields {
    protocol: String,
    /// Only a part that is opened may come from files instead.
    history: Option<HistoryFields>,
}

/// The shape of a history, its features left unread.
#[derive(Deserialize)]
struct HistoryFields {
    format: String,
    /// A version this adapter does not know need not have any.
    #[serde(default)]
    features: Vec<Value>,
}

/// The history of a request that has one, its features left unread, once the
/// rest of the request is known to be well formed.
fn history_of(value: &Value) -> Result<Option<HistoryFields>, String> {
    let bad = |e: serde_json::Error| format!("bad request: {e}");
    let (protocol, history) = match value.get("op").and_then(Value::as_str) {
        Some("replay") => {
            let fields = ReplayFields::deserialize(value).map_err(bad)?;
            (fields.protocol, Some(fields.history))
        }
        Some(op @ ("open" | "edit")) => {
            let fields = JobFields::deserialize(value).map_err(bad)?;
            // Only `open` has to name the case.
            if op == "open" && !value.get("id").is_some_and(Value::is_string) {
                return Err("bad request: `id` is missing or no string".to_owned());
            }
            (fields.protocol, fields.history)
        }
        _ => return Ok(None),
    };
    if protocol == PROTOCOL {
        Ok(history)
    } else {
        Err(format!("protocol {protocol} is not {PROTOCOL}"))
    }
}

fn unknown_format(format: &str) -> Response {
    Response::Unsupported {
        feature: format!("history format {format}"),
        reason: "the adapter does not know this version".to_owned(),
    }
}

/// The members of an array, or none for anything else.
fn items(value: Option<&Value>) -> &[Value] {
    value.and_then(Value::as_array).map_or(&[], Vec::as_slice)
}

/// The `type` an object names.
fn kind(value: &Value) -> Option<&str> {
    value.get("type").and_then(Value::as_str)
}

/// The first feature, segment or edge selector `type` in `features` this
/// adapter does not replay, with what it types; `known` are the feature
/// types of the history's format. Parts of the history that are not shaped
/// as the format says are left to the typed parse, which reports them as
/// malformed.
fn unknown_type(features: &[Value], known: &[&str]) -> Option<(&'static str, String)> {
    for feature in features {
        let name = kind(feature);
        if let Some(name) = name
            && !known.contains(&name)
        {
            return Some(("feature", name.to_owned()));
        }
        // Only the fields a feature has are read: any other is ignored,
        // whatever it holds.
        let faces = match name {
            Some("shell") => feature.get("open"),
            Some(
                "move_faces" | "delete_faces" | "resize_hole" | "resize_fillet" | "resize_chamfer",
            ) => feature.get("faces"),
            _ => None,
        };
        for selector in items(faces) {
            match kind(selector) {
                Some("through" | "extreme") | None => {}
                Some(other) => return Some(("face selector", other.to_owned())),
            }
        }
        if let Some("linear_pattern" | "circular_pattern" | "mirror") = name {
            match feature.get("of").and_then(kind) {
                Some("features" | "body") | None => {}
                Some(other) => return Some(("copied", other.to_owned())),
            }
        }
        if let Some("fillet" | "chamfer") = name {
            for selector in items(feature.get("edges")) {
                match kind(selector) {
                    Some("all" | "through" | "nearest" | "parallel" | "extreme" | "face")
                    | None => {}
                    Some(other) => return Some(("edge selector", other.to_owned())),
                }
            }
            continue;
        }
        for placed in items(feature.get("profiles")) {
            let Some(profile) = placed.get("profile") else {
                continue;
            };
            let loops = profile
                .get("outer")
                .into_iter()
                .chain(items(profile.get("holes")));
            for segment in loops.flat_map(|l| items(l.get("segments"))) {
                match kind(segment) {
                    Some("line" | "arc" | "circle") | None => {}
                    Some(other) => return Some(("segment", other.to_owned())),
                }
            }
        }
    }
    None
}

/// Why this adapter cannot replay `history`, when its format is unknown or
/// has no such feature.
fn unknown(history: &History) -> Option<Response> {
    let Some(known) = feature_types(&history.format) else {
        return Some(unknown_format(&history.format));
    };
    history
        .features
        .iter()
        .map(protocol::Feature::kind)
        .find(|kind| !known.contains(kind))
        .map(|kind| Response::Unsupported {
            feature: kind.to_owned(),
            reason: format!("{} has no such feature type", history.format),
        })
}

impl Session {
    /// The response line for one request line: what [`Self::handle_line`]
    /// answers, serialized, or an `error` line when that answer cannot be
    /// written (a body holding a number that is not finite).
    #[must_use]
    pub fn answer_line(&mut self, text: &str, cancel: &CancellationToken) -> String {
        self.handle_line(text, cancel)
            .to_line()
            .unwrap_or_else(|e| {
                Response::Error {
                    reason: format!("unwritable response: {e}"),
                }
                .to_line()
                .unwrap_or_default()
            })
    }

    /// Answer one request line. `cancel` gives the request up from another
    /// thread.
    ///
    /// A request whose envelope is well formed but whose history uses a
    /// feature, segment or selector `type` this adapter does not know,
    /// anywhere in it, is answered `unsupported`, naming the type (the judge
    /// reads that as an unsupported feature, not a crash). Any other request
    /// that does not parse, a malformed envelope included, is an `error`.
    #[must_use]
    pub fn handle_line(&mut self, text: &str, cancel: &CancellationToken) -> Response {
        let bad = |e: &dyn std::fmt::Display| Response::Error {
            reason: format!("bad request: {e}"),
        };
        let value: Value = match serde_json::from_str(text.trim()) {
            Ok(value) => value,
            Err(e) => return bad(&e),
        };
        match history_of(&value) {
            Err(reason) => return Response::Error { reason },
            Ok(None) => {}
            Ok(Some(HistoryFields { format, features })) => {
                let Some(known) = feature_types(&format) else {
                    return unknown_format(&format);
                };
                if let Some((kind, name)) = unknown_type(&features, known) {
                    return Response::Unsupported {
                        feature: name,
                        reason: format!("{format} {kind} type the adapter does not replay"),
                    };
                }
            }
        }
        if let Some(op) = value.get("op").and_then(Value::as_str)
            && !OPERATIONS.contains(&op)
        {
            return Response::Unsupported {
                feature: format!("request {op}"),
                reason: "the adapter does not know it".to_owned(),
            };
        }
        match serde_json::from_value::<Envelope>(value) {
            Ok(envelope) => self.handle(envelope, cancel),
            Err(e) => bad(&e),
        }
    }

    /// Answer one request. `cancel` gives it up from another thread.
    #[must_use]
    pub fn handle(&mut self, envelope: Envelope, cancel: &CancellationToken) -> Response {
        if envelope.protocol != PROTOCOL {
            return Response::Error {
                reason: format!("protocol {} is not {PROTOCOL}", envelope.protocol),
            };
        }
        let history = match &envelope.request {
            Request::Replay { history, .. }
            | Request::Edit { history }
            | Request::Open {
                source: Source::History(history),
                ..
            } => Some(history),
            _ => None,
        };
        if let Some(response) = history.and_then(unknown) {
            return response;
        }
        match envelope.request {
            Request::Hello => Response::Hello {
                kernel: "remus".to_owned(),
                version: env!("CARGO_PKG_VERSION").to_owned(),
                capabilities: FEATURE_TYPES.map(str::to_owned).to_vec(),
                jobs: job::REQUESTS.iter().map(|&op| op.to_owned()).collect(),
            },
            Request::Replay {
                history, options, ..
            } => {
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
                match job::read(&mut topo, &files) {
                    Ok(solids) => measure::respond(&mut topo, &solids, options, started, "import"),
                    Err(response) => response,
                }
            }
            Request::Open { source, .. } => self.open(&source, cancel),
            Request::Edit { history } => self.edit(&history, cancel),
            Request::Measure { options } => self.measure(options),
            Request::Export { file } => self.export(&file),
            // The reader takes these out: here nothing is left to give up.
            Request::Cancel => Response::Error {
                reason: "there is nothing to cancel".to_owned(),
            },
        }
    }
}
