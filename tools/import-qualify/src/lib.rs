//! Feature editing on imported STEP bodies (phase 0 of
//! `docs/roadmap/imported-feature-editing.md`).
//!
//! Two job families, each run in its own bounded worker subprocess:
//!
//! - **corpus**: every STEP fixture in `crates/io/tests/data` is imported
//!   with no history, and every face is offered to blend recognition, every
//!   recognized blend group is removed and resized, every heuristic feature
//!   (hole, pocket, chamfer) is deleted with `defeature`, and every NURBS face
//!   is read as an elementary surface. No twin exists, so a built result is
//!   judged only by strict validation.
//! - **features**: a matrix of features built natively, written to STEP and
//!   read back, then deleted by every route and edited at one dimension. Each
//!   result is judged against the volume of the same part built fresh.
//!
//! Every outcome is one [`row::Row`] keyed by what it did; the ledger keeps
//! them, and a committed baseline gates the nightly run.

pub mod corpus;
pub mod features;
pub mod ledger;
pub mod row;
pub mod runner;

use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use crate::row::Status;

/// Deflection for every volume reading.
pub const DEFLECTION: f64 = 0.01;

/// Strict validation of a built result by both validators.
///
/// The kernel holds results to two: the operations validator, and the check crate's, which
/// blend-group removal and resize use as their postcondition (it also
/// refuses edge uses whose SameParameter it cannot prove). [`Status::Built`]
/// when both pass, [`Status::Invalid`] with the first error otherwise.
#[must_use]
pub fn judge_built(topo: &Topology, solid: SolidId) -> (Status, Option<String>) {
    let first = match validate_solid(topo, solid) {
        Ok(report) if report.is_valid() => None,
        Ok(report) => Some(
            report
                .issues
                .iter()
                .find(|issue| issue.severity == remus_operations::validate::Severity::Error)
                .map_or_else(String::new, |issue| issue.description.clone()),
        ),
        Err(error) => Some(error.to_string()),
    };
    let first = first.or_else(|| {
        match remus_check::validate::validate_solid(
            topo,
            solid,
            &remus_check::validate::ValidateOptions::default(),
        ) {
            Ok(report) if report.is_valid() => None,
            Ok(report) => Some(format!(
                "check: {}",
                report
                    .issues
                    .iter()
                    .find(|issue| issue.severity == remus_check::validate::Severity::Error)
                    .map_or_else(String::new, |issue| issue.description.clone())
            )),
            Err(error) => Some(format!("check: {error}")),
        }
    });
    first.map_or((Status::Built, None), |reason| {
        (Status::Invalid, Some(row::short(&reason)))
    })
}

/// The independent witness's verdict on a `delete_faces` result, for a
/// row's detail: empty on the routes that have none.
#[must_use]
pub fn witness_detail(verdict: &remus_operations::delete_faces::WitnessVerdict) -> String {
    use remus_operations::delete_faces::WitnessVerdict;
    match verdict {
        WitnessVerdict::Agreed => ", witness agreed".to_owned(),
        WitnessVerdict::Declined(reason) => format!(", witness declined ({})", row::short(reason)),
        WitnessVerdict::NotRun => String::new(),
    }
}
