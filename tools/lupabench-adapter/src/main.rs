//! `remus-lupabench-adapter`: answers the `lupabench/1` requests on stdin,
//! one line on stdout for each. See the crate documentation.

use std::process::ExitCode;

use remus_lupabench_adapter::job::serve;

fn main() -> ExitCode {
    let input = std::io::BufReader::new(std::io::stdin());
    match serve(input, &mut std::io::stdout().lock()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(_) => ExitCode::from(2),
    }
}
