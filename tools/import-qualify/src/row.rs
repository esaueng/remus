//! One outcome of the ledger.

use serde::{Deserialize, Serialize};

/// The step of the one row a job's worker leaves when it crashes, runs out
/// of time or prints no ledger rows.
pub const WORKER_STEP: &str = "worker";

/// What an attempted step did.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    /// Built and matched an independent twin (feature matrix).
    Pass,
    /// Built and passed strict validation; no twin to compare with (corpus),
    /// or a read that succeeded (import, recognition, elementary surface).
    Built,
    /// Refused with a typed reason.
    Refused,
    /// Built, valid, and different from its twin: a wrong result.
    Wrong,
    /// Built and failed strict validation.
    Invalid,
    /// The worker timed out, crashed or wrote nothing readable, or a built
    /// matrix result had no twin to check its volume against.
    Inconclusive,
}

impl Status {
    /// Whether the step succeeded.
    #[must_use]
    pub const fn ok(self) -> bool {
        matches!(self, Self::Pass | Self::Built)
    }

    /// Whether the step built something it should not have.
    #[must_use]
    pub const fn defect(self) -> bool {
        matches!(self, Self::Wrong | Self::Invalid)
    }

    /// Short lowercase name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Pass => "pass",
            Self::Built => "built",
            Self::Refused => "refused",
            Self::Wrong => "wrong",
            Self::Invalid => "invalid",
            Self::Inconclusive => "inconclusive",
        }
    }
}

/// One ledger row.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Row {
    /// Stable key: `<job>/<subject>/<step>`, such as
    /// `corpus/pipe-tee.step/s0/f12/recognize` or
    /// `feature/through-hole/delete/defeature`.
    pub key: String,
    /// The step kind (the key's last component), for grouping.
    pub step: String,
    /// What happened.
    pub status: Status,
    /// Refusal or defect text, shortened.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// What the subject is (face kind, member count, feature kind, measured
    /// volume against its twin).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
    /// Wall-clock milliseconds of the step.
    pub ms: f64,
}

impl Row {
    /// A row for `key`; the step is its last component.
    #[must_use]
    pub fn new(key: String, status: Status, ms: f64) -> Self {
        let step = key.rsplit('/').next().unwrap_or("").to_owned();
        Self {
            key,
            step,
            status,
            reason: None,
            detail: None,
            ms,
        }
    }

    /// With a reason.
    #[must_use]
    pub fn reason(mut self, reason: Option<String>) -> Self {
        self.reason = reason.map(|r| short(&r));
        self
    }

    /// With a detail.
    #[must_use]
    pub fn detail(mut self, detail: impl Into<String>) -> Self {
        self.detail = Some(detail.into());
        self
    }
}

/// The first 500 characters of `text` on one line.
#[must_use]
pub fn short(text: &str) -> String {
    text.split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .chars()
        .take(500)
        .collect()
}
