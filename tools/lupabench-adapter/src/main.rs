//! `remus-lupabench-adapter`: answers one `lupabench/1` request from stdin
//! on stdout. See the crate documentation.

use std::io::{Read as _, Write as _};
use std::process::ExitCode;

use remus_lupabench_adapter::handle;
use remus_lupabench_adapter::protocol::{Envelope, Response};

fn main() -> ExitCode {
    let mut text = String::new();
    if std::io::stdin().read_to_string(&mut text).is_err() {
        return ExitCode::from(2);
    }
    let response = match serde_json::from_str::<Envelope>(text.trim()) {
        Ok(envelope) => handle(envelope),
        Err(e) => Response::Error {
            reason: format!("bad request: {e}"),
        },
    };
    let line = response.to_line().unwrap_or_else(|e| {
        Response::Error {
            reason: format!("unwritable response: {e}"),
        }
        .to_line()
        .unwrap_or_default()
    });
    let mut out = std::io::stdout().lock();
    if writeln!(out, "{line}").is_err() {
        return ExitCode::from(2);
    }
    ExitCode::SUCCESS
}
