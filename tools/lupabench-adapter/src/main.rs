//! `remus-lupabench-adapter`: answers one `lupabench/1` request from stdin
//! on stdout. See the crate documentation.

use std::io::{Read as _, Write as _};
use std::process::ExitCode;

use remus_lupabench_adapter::answer_line;

fn main() -> ExitCode {
    let mut text = String::new();
    if std::io::stdin().read_to_string(&mut text).is_err() {
        return ExitCode::from(2);
    }
    let line = answer_line(&text);
    let mut out = std::io::stdout().lock();
    if writeln!(out, "{line}").is_err() {
        return ExitCode::from(2);
    }
    ExitCode::SUCCESS
}
