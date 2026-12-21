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

pub mod measure;
pub mod protocol;
pub mod replay;

use std::time::Instant;

use remus_topology::Topology;

use crate::protocol::{Envelope, HISTORY_FORMAT, PROTOCOL, Request, Response};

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
                Ok(solid) => measure::respond(&topo, &[solid], options, started),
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
            measure::respond(&topo, &solids, options, started)
        }
    }
}
