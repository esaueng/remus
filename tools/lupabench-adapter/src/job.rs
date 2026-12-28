//! Jobs: one process that opens a part, edits it step by step, measures it
//! and saves it.
//!
//! A [`Session`] answers one request line after another and keeps the part
//! between them. Whatever a request does to the part it does to a copy of
//! it, which takes its place only when all went well, so a refused or
//! cancelled request leaves the part as it was.
//!
//! [`serve`] reads the requests. It reads while Remus works, on a thread of
//! its own, because a `cancel` arrives in the middle of a request. A build
//! for browsers has no threads: it answers line by line and does not offer
//! `cancel`.

use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use remus_math::context::CancellationToken;
#[cfg(feature = "step")]
use remus_math::frame::Frame3;
#[cfg(feature = "step")]
use remus_math::vec::Point3;
use remus_topology::Topology;
#[cfg(feature = "step")]
use remus_topology::TopologyError;
#[cfg(feature = "step")]
use remus_topology::edge::EdgeId;
#[cfg(feature = "step")]
use remus_topology::explorer::solid_faces;
#[cfg(feature = "step")]
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
#[cfg(feature = "step")]
use remus_topology::validation::{
    CurveUseValidationError, check_same_parameter_strict, check_same_range_strict,
};
use serde_json::Value;

use crate::lumps::{Lumps, lumps};
use crate::measure;
use crate::protocol::{History, Options, PROTOCOL, Response, Source};
use crate::replay::{EMPTY_RESULT, Refusal, carry_on, unite};

/// The requests of a job that this build answers.
pub(crate) const REQUESTS: &[&str] = if cfg!(not(feature = "step")) {
    &["open", "edit", "measure"]
} else if cfg!(target_family = "wasm") {
    &["open", "edit", "measure", "export"]
} else {
    &["open", "edit", "measure", "export", "cancel"]
};

/// Samples along a curve on a face, to compare it with its edge.
#[cfg(feature = "step")]
const SAMPLES: u32 = 64;
/// How far from its edge a curve on a face may be to repeat it, millimetres.
/// The check crate's validator allows as much.
#[cfg(feature = "step")]
const STRAY: f64 = 1e-4;

/// The part of a job.
struct Part {
    topo: Topology,
    /// Its solids; a file may hold several.
    solids: Vec<SolidId>,
}

/// What an adapter process keeps between requests.
#[derive(Default)]
pub struct Session {
    part: Option<Part>,
}

/// Remus's time for a step.
fn done(started: Instant) -> Response {
    Response::Done {
        ms: started.elapsed().as_secs_f64() * 1000.0,
    }
}

/// Refused, since no part is open.
fn no_part(stage: &str) -> Response {
    Refusal::adapter(stage, "no part is open").into_response()
}

/// Read STEP files into `topo`.
#[cfg(feature = "step")]
pub(crate) fn read(topo: &mut Topology, files: &[PathBuf]) -> Result<Vec<SolidId>, Response> {
    let mut solids = Vec::new();
    for file in files {
        let text = std::fs::read_to_string(file).map_err(|e| {
            Refusal::adapter("import", format!("{}: {e}", file.display())).into_response()
        })?;
        solids.extend(
            remus_io::step::reader::read_step(&text, topo)
                .map_err(|e| Refusal::kernel("import", e).into_response())?,
        );
    }
    if solids.is_empty() {
        return Err(Refusal::kernel("import", "no solids").into_response());
    }
    for &solid in &solids {
        drop_copies(topo, solid).map_err(|e| Refusal::kernel("import", e).into_response())?;
    }
    Ok(solids)
}

/// Drop the curves that a file gives for the edges of `solid` on its faces
/// where they only repeat the edge and Remus cannot prove that they do.
///
/// Such a curve says where an edge runs on the surface of a face. Other
/// kernels write most of them as splines, also for a straight edge on a
/// plane. Remus has no proof for many of those, and then calls the body
/// invalid and refuses to edit it. It needs none of them, since it works
/// them out from the edge where there is none. A face loses all of its
/// curves or none, because Remus does not cut one that has only some. Where
/// a curve strays from its edge all stay, for the validators to find.
#[cfg(feature = "step")]
fn drop_copies(topo: &mut Topology, solid: SolidId) -> Result<(), TopologyError> {
    for id in solid_faces(topo, solid)? {
        let face = topo.face(id)?;
        let mut uses = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let edges = topo.wire(wire)?.edges().iter();
            uses.extend(edges.map(|used| (used.edge(), used.is_forward())));
        }
        let mut unproven = false;
        let mut strays = false;
        for &(edge, forward) in &uses {
            unproven |= !proven(topo, edge, id, forward);
            strays |= deviation(topo, edge, id, forward)?.is_none_or(|by| by > STRAY);
        }
        if unproven && !strays {
            for (edge, forward) in uses {
                topo.remove_pcurve_oriented(edge, id, forward)?;
            }
        }
    }
    Ok(())
}

/// How far the curve stored for `edge` on `face` strays from the edge, both
/// followed from one end to the other. `None` when that is no number.
#[cfg(feature = "step")]
fn deviation(
    topo: &Topology,
    edge: EdgeId,
    face: FaceId,
    forward: bool,
) -> Result<Option<f64>, TopologyError> {
    let Some(curve) = topo.pcurve_oriented(edge, face, forward) else {
        return Ok(Some(0.0));
    };
    let surface = topo.face(face)?.surface();
    // The chart of a plane, as Remus's STEP reader sets it up.
    let chart = match surface {
        FaceSurface::Plane { normal, d } => {
            let foot = *normal * (d / normal.length_squared());
            Frame3::from_normal(Point3::new(foot.x(), foot.y(), foot.z()), *normal).ok()
        }
        _ => None,
    };
    let edge = topo.edge(edge)?;
    let (start, end) = (
        topo.vertex(edge.start())?.point(),
        topo.vertex(edge.end())?.point(),
    );
    let (mut from, mut to) = edge.domain_with_endpoints(start, end);
    if !forward {
        std::mem::swap(&mut from, &mut to);
    }
    let mut farthest = 0.0_f64;
    for i in 0..=SAMPLES {
        let f = f64::from(i) / f64::from(SAMPLES);
        let uv = curve.evaluate((curve.t_end() - curve.t_start()).mul_add(f, curve.t_start()));
        let on_face = match &chart {
            Some(chart) => Some(chart.origin + chart.x * uv.x() + chart.y * uv.y()),
            None => surface.evaluate(uv.x(), uv.y()),
        };
        let on_edge =
            edge.curve()
                .evaluate_with_endpoints((to - from).mul_add(f, from), start, end);
        match on_face.map(|p| (p - on_edge).length()) {
            Some(by) if by.is_finite() => farthest = farthest.max(by),
            _ => return Ok(None),
        }
    }
    Ok(Some(farthest))
}

/// Whether Remus can tell if the curve stored for `edge` on `face` follows
/// the edge, whatever the answer.
#[cfg(feature = "step")]
fn proven(topo: &Topology, edge: EdgeId, face: FaceId, forward: bool) -> bool {
    !matches!(
        check_same_parameter_strict(topo, edge, face, forward, 0),
        Err(CurveUseValidationError::SameParameterProofUnavailable { .. })
    ) && !matches!(
        check_same_range_strict(topo, edge, face, forward),
        Err(CurveUseValidationError::SameRangeProofUnavailable { .. })
    )
}

/// This build reads no files.
#[cfg(not(feature = "step"))]
pub(crate) fn read(_: &mut Topology, _: &[PathBuf]) -> Result<Vec<SolidId>, Response> {
    Err(no_files("reading a file"))
}

#[cfg(not(feature = "step"))]
fn no_files(what: &str) -> Response {
    Response::Unsupported {
        feature: what.to_owned(),
        reason: "this build has no STEP reader or writer".to_owned(),
    }
}

#[cfg(feature = "step")]
fn write(topo: &Topology, pieces: &[SolidId], file: &Path) -> Result<(), Response> {
    let text = remus_io::step::writer::write_step(topo, pieces)
        .map_err(|e| Refusal::kernel("export", e).into_response())?;
    std::fs::write(file, text).map_err(|e| Response::Error {
        reason: format!("{}: {e}", file.display()),
    })
}

#[cfg(not(feature = "step"))]
fn write(_: &Topology, _: &[SolidId], _: &Path) -> Result<(), Response> {
    Err(no_files("writing a file"))
}

impl Session {
    /// Begin with another part. The one before stays when this fails.
    pub(crate) fn open(&mut self, source: &Source, cancel: &CancellationToken) -> Response {
        let started = Instant::now();
        let mut topo = Topology::new();
        let solids = match source {
            Source::History(history) => {
                carry_on(&mut topo, None, &history.features, Some(cancel)).map(|solid| vec![solid])
            }
            Source::Files(files) => match read(&mut topo, files) {
                Ok(solids) => Ok(solids),
                Err(response) => return response,
            },
        };
        self.replace(solids.map(|solids| Part { topo, solids }), started, cancel)
    }

    /// Carry out features on the part.
    pub(crate) fn edit(&mut self, history: &History, cancel: &CancellationToken) -> Response {
        let started = Instant::now();
        let Some(part) = &self.part else {
            return no_part("edit");
        };
        let mut topo = part.topo.clone();
        let edited = unite(&mut topo, &part.solids, cancel)
            .and_then(|body| carry_on(&mut topo, Some(body), &history.features, Some(cancel)));
        self.replace(
            edited.map(|solid| Part {
                topo,
                solids: vec![solid],
            }),
            started,
            cancel,
        )
    }

    /// Put `next` in the place of the part, unless it was refused.
    fn replace(
        &mut self,
        next: Result<Part, Refusal>,
        started: Instant,
        cancel: &CancellationToken,
    ) -> Response {
        match next {
            Ok(part) => {
                self.part = Some(part);
                done(started)
            }
            // What stopped halfway may give any error.
            Err(_) if cancel.is_cancelled() => Response::Cancelled,
            Err(refusal) => refusal.into_response(),
        }
    }

    /// The part as it is now.
    pub(crate) fn measure(&self, options: Options) -> Response {
        let started = Instant::now();
        let Some(part) = &self.part else {
            return no_part("measure");
        };
        // Splitting it into lumps adds to the topology.
        let mut topo = part.topo.clone();
        measure::respond(&mut topo, &part.solids, options, started, "measure:empty")
    }

    /// Write the part to a STEP file, each of its pieces as a solid.
    pub(crate) fn export(&self, file: &Path) -> Response {
        let started = Instant::now();
        let Some(part) = &self.part else {
            return no_part("export");
        };
        let mut topo = part.topo.clone();
        let mut pieces = Vec::new();
        for &solid in &part.solids {
            match lumps(&mut topo, solid) {
                Ok(Lumps::Pieces(found)) => pieces.extend(found),
                Ok(Lumps::Defect(reason)) | Err(reason) => {
                    return Refusal::kernel("export", reason).into_response();
                }
            }
        }
        if pieces.is_empty() {
            return Refusal::kernel("export", EMPTY_RESULT).into_response();
        }
        match write(&topo, &pieces, file) {
            Ok(()) => done(started),
            Err(response) => response,
        }
    }
}

/// Whether a line asks to give up the request that is worked on.
fn is_cancel(line: &str) -> bool {
    // A long one holds a history.
    line.len() < 1024
        && serde_json::from_str::<Value>(line).is_ok_and(|value| {
            value.get("protocol").and_then(Value::as_str) == Some(PROTOCOL)
                && value.get("op").and_then(Value::as_str) == Some("cancel")
        })
}

/// Answer the requests of `input` on `output`, a line for each, until the
/// input ends. Empty lines are no requests.
///
/// # Errors
///
/// When `input` cannot be read or `output` cannot be written.
pub fn serve(input: impl BufRead + Send + 'static, output: &mut impl Write) -> std::io::Result<()> {
    let mut session = Session::default();
    let mut answer = |line: &str, cancel: &CancellationToken| {
        writeln!(output, "{}", session.answer_line(line, cancel))?;
        output.flush()
    };
    if cfg!(target_family = "wasm") {
        for line in input.lines() {
            let line = line?;
            if !line.trim().is_empty() {
                answer(&line, &CancellationToken::new())?;
            }
        }
        return Ok(());
    }
    let (send, requests) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let mut last: Option<CancellationToken> = None;
        for line in input.lines() {
            match &line {
                Ok(line) if line.trim().is_empty() => continue,
                Ok(line) if is_cancel(line) => {
                    // After the answer nobody looks at the token again.
                    if let Some(request) = &last {
                        request.cancel();
                    }
                    continue;
                }
                _ => {}
            }
            let cancel = CancellationToken::new();
            last = Some(cancel.clone());
            if send.send((line, cancel)).is_err() {
                break;
            }
        }
    });
    for (line, cancel) in requests {
        answer(&line?, &cancel)?;
    }
    Ok(())
}
