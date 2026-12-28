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
use remus_math::curves2d::Curve2D;
#[cfg(feature = "step")]
use remus_math::frame::Frame3;
#[cfg(feature = "step")]
use remus_math::vec::{Point2, Point3};
use remus_operations::measure::solid_volume;
use remus_topology::Topology;
#[cfg(feature = "step")]
use remus_topology::TopologyError;
#[cfg(feature = "step")]
use remus_topology::edge::{EdgeCurve, EdgeId};
#[cfg(feature = "step")]
use remus_topology::explorer::solid_faces;
#[cfg(feature = "step")]
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
#[cfg(feature = "step")]
use remus_topology::validation::{
    CurveUseValidationError, check_same_parameter_strict, check_same_range_strict,
};
use serde::Deserialize;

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

/// Samples along each piece of a curve on a face, to compare it with its
/// edge. A piece is a polynomial, or a quotient of two. One of degree `n`
/// that stays below a bound at `n²` even steps stays below a few times that
/// bound between them, so a piece of a high degree gets more.
#[cfg(feature = "step")]
const SAMPLES: usize = 64;
/// How many times as heavy as the lightest point of a curve its heaviest may
/// be. That is how much more a quotient can stray between samples.
#[cfg(feature = "step")]
const WEIGHTS: f64 = 10.0;
/// The farthest that a curve may go around a face from one sample to the
/// next, radians. One that goes around more often could look like its edge at
/// every sample.
#[cfg(feature = "step")]
const TURN: f64 = 1.0;
/// How far from its edge a curve on a face may be to repeat it, millimetres.
/// The check crate's validator allows as much.
#[cfg(feature = "step")]
const STRAY: f64 = 1e-4;
/// The share of their volume that the solids of a file may lose where they
/// become one body.
const OVERLAP: f64 = 1e-5;
/// How fine a mesh Remus takes for a volume that it has no formula for,
/// millimetres.
const FINE: f64 = 0.01;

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
        if uses
            .iter()
            .all(|&(edge, forward)| proven(topo, edge, id, forward))
        {
            continue;
        }
        let mut strays = false;
        for &(edge, forward) in &uses {
            strays |= deviation(topo, edge, id, forward)?.is_none_or(|by| by > STRAY);
        }
        if !strays {
            for (edge, forward) in uses {
                topo.remove_pcurve_oriented(edge, id, forward)?;
            }
        }
    }
    Ok(())
}

/// The ends of the pieces of a spline between `from` and `to`, as fractions
/// of that way. Nothing when its weights differ too much.
#[cfg(feature = "step")]
fn pieces(knots: &[f64], weights: &[f64], from: f64, to: f64) -> Option<Vec<f64>> {
    let heaviest = weights.iter().copied().fold(0.0, f64::max);
    if weights.iter().any(|&weight| weight * WEIGHTS < heaviest) {
        return None;
    }
    let fractions = knots.iter().map(|knot| (knot - from) / (to - from));
    Some(fractions.filter(|f| *f > 0.0 && *f < 1.0).collect())
}

/// How far the curve stored for `edge` on `face` strays from the edge, both
/// followed from one end to the other. `None` when that cannot be told.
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
    // The chart of a plane, as Remus's STEP reader sets it up, and which of
    // the two parameters of another surface are angles.
    let (chart, angles) = match surface {
        FaceSurface::Plane { normal, d } => {
            let foot = *normal * (d / normal.length_squared());
            let chart = Frame3::from_normal(Point3::new(foot.x(), foot.y(), foot.z()), *normal);
            (chart.ok(), [false, false])
        }
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => (None, [true, false]),
        FaceSurface::Sphere(_) | FaceSurface::Torus(_) => (None, [true, true]),
        // It has pieces of its own.
        FaceSurface::Nurbs(_) => return Ok(None),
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
    let mut ends = vec![0.0, 1.0];
    let mut degree = 1;
    if let Curve2D::Nurbs(spline) = curve.curve() {
        let (first, last) = (curve.t_start(), curve.t_end());
        let Some(inner) = pieces(spline.knots(), spline.weights(), first, last) else {
            return Ok(None);
        };
        ends.extend(inner);
        degree = degree.max(spline.degree());
    }
    if let EdgeCurve::NurbsCurve(spline) = edge.curve() {
        let Some(inner) = pieces(spline.knots(), spline.weights(), from, to) else {
            return Ok(None);
        };
        ends.extend(inner);
        degree += spline.degree();
    }
    ends.sort_by(f64::total_cmp);
    ends.dedup();
    let samples = SAMPLES.max(degree * degree);
    let mut farthest = 0.0_f64;
    let mut before: Option<Point2> = None;
    for piece in ends.windows(2) {
        for i in 0..=samples {
            #[allow(clippy::cast_precision_loss)]
            let f = (piece[1] - piece[0]).mul_add(i as f64 / samples as f64, piece[0]);
            let uv = curve.evaluate((curve.t_end() - curve.t_start()).mul_add(f, curve.t_start()));
            if let Some(last) = before.replace(uv)
                && ((angles[0] && (uv.x() - last.x()).abs() > TURN)
                    || (angles[1] && (uv.y() - last.y()).abs() > TURN))
            {
                return Ok(None);
            }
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

/// The `solids` of a part as one body. Those of a file may lie apart or
/// touch, but where two overlap the file does not say what the part is.
fn whole(
    topo: &mut Topology,
    solids: &[SolidId],
    cancel: &CancellationToken,
) -> Result<SolidId, Refusal> {
    if let &[solid] = solids {
        return Ok(solid);
    }
    let volume = |topo: &Topology, solid: SolidId| {
        solid_volume(topo, solid, FINE).map_err(|e| Refusal::kernel("import", e))
    };
    let mut apart = 0.0;
    for &solid in solids {
        apart += volume(topo, solid)?;
    }
    let body = unite(topo, solids, cancel)?;
    if apart - volume(topo, body)? > OVERLAP * apart {
        return Err(Refusal::adapter(
            "import",
            "the solids of the file overlap, so they are not one body",
        ));
    }
    Ok(body)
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
        let edited = whole(&mut topo, &part.solids, cancel)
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

/// What a line has to say to be a `cancel`. The rest is passed over, however
/// long it is.
#[derive(Deserialize)]
struct Asked {
    protocol: String,
    op: String,
}

/// Whether a line asks to give up the request that is worked on.
fn is_cancel(line: &str) -> bool {
    serde_json::from_str::<Asked>(line)
        .is_ok_and(|asked| asked.protocol == PROTOCOL && asked.op == "cancel")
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

#[cfg(all(test, feature = "step"))]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::TAU;

    use remus_math::curves2d::NurbsCurve2D;
    use remus_operations::primitives::make_cylinder;
    use remus_topology::pcurve::PCurve;

    use super::*;

    /// A curve that goes round 65 times is at the same places as its edge at
    /// all of the 65 samples.
    #[test]
    fn a_curve_that_goes_round_too_often_does_not_repeat_its_edge() {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
        let mut tried = 0;
        for id in solid_faces(&topo, solid).unwrap() {
            let face = topo.face(id).unwrap();
            let FaceSurface::Cylinder(wall) = face.surface().clone() else {
                continue;
            };
            for used in topo.wire(face.outer_wire()).unwrap().edges().to_vec() {
                let edge = topo.edge(used.edge()).unwrap();
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    continue;
                };
                let start = topo.vertex(edge.start()).unwrap().point();
                let (from, to) = edge.domain_with_endpoints(start, start);
                let (u, v) = wall.project_point(circle.evaluate(from));
                let (next, _) = wall.project_point(circle.evaluate(from + 0.01));
                let way = if (next - u).rem_euclid(TAU) < 1.0 {
                    1.0
                } else {
                    -1.0
                };
                let (u, way) = if used.is_forward() {
                    (u, way)
                } else {
                    (u + way * (to - from), -way)
                };
                for (times, repeats) in [(1.0, true), (65.0, false)] {
                    let ends = vec![
                        Point2::new(u, v),
                        Point2::new((way * TAU).mul_add(times, u), v),
                    ];
                    let knots = vec![0.0, 0.0, 1.0, 1.0];
                    let spline = NurbsCurve2D::new(1, knots, ends, vec![1.0; 2]).unwrap();
                    let curve = PCurve::new(Curve2D::Nurbs(spline), 0.0, 1.0);
                    topo.set_pcurve_oriented(used.edge(), id, used.is_forward(), curve)
                        .unwrap();
                    let by = deviation(&topo, used.edge(), id, used.is_forward()).unwrap();
                    assert_eq!(by.is_some_and(|by| by < 1e-9), repeats, "{by:?}");
                }
                tried += 1;
            }
        }
        assert_eq!(tried, 2);
    }
}
