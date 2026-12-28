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

#[cfg(feature = "step")]
use std::f64::consts::PI;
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
use remus_operations::boolean::BooleanOp;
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
use crate::replay::{EMPTY_RESULT, Refusal, carry_on, combine, exactly};

/// The requests of a job that this build answers.
pub(crate) const REQUESTS: &[&str] = if cfg!(not(feature = "step")) {
    &["open", "edit", "measure"]
} else if cfg!(target_family = "wasm") {
    &["open", "edit", "measure", "export"]
} else {
    &["open", "edit", "measure", "export", "cancel"]
};

/// The fewest steps along each piece of a curve on a face, to compare it with
/// its edge.
#[cfg(feature = "step")]
const STEPS: u32 = 32;
/// The highest degree at which the comparison can tell anything.
#[cfg(feature = "step")]
const HIGHEST: u32 = 1024;
/// How far from its edge a curve on a face may be to repeat it, millimetres.
/// The check crate's validator allows as much.
#[cfg(feature = "step")]
const STRAY: f64 = 1e-4;
/// How close the polynomials that stand for a sine and a cosine come to them.
#[cfg(feature = "step")]
const CLOSE: f64 = 1e-12;
/// How far off a place on a curve can be, as a part of the largest number on
/// the way there.
#[cfg(feature = "step")]
const ROUNDING: f64 = 8.0 * f64::EPSILON;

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

/// The knots of a spline between `from` and `to`, as fractions of that way.
#[cfg(feature = "step")]
fn inner(knots: &[f64], from: f64, to: f64) -> impl Iterator<Item = f64> + '_ {
    let fractions = knots.iter().map(move |knot| (knot - from) / (to - from));
    fractions.filter(|f| *f > 0.0 && *f < 1.0)
}

/// How far a spline can move, anywhere between `from` and `to`, while the
/// place on it changes by no more than rounding. `step` is the distance from
/// the control point before the one with this number.
///
/// That is next to nothing, except where the curve jumps, or nearly does: one
/// knot more than its degree come together there, and what is measured can
/// belong to the other side.
///
/// The curve moves by a part of each step. That part grows from nothing to
/// all of it between the knot of that number and the one `degree` further,
/// and no faster than `degree` times as fast as evenly.
#[cfg(feature = "step")]
fn slip(
    knots: &[f64],
    degree: usize,
    weights: &[f64],
    step: impl Fn(usize) -> f64,
    (from, to): (f64, f64),
) -> f64 {
    let (low, high) = (from.min(to), from.max(to));
    let off = ROUNDING * low.abs().max(high.abs());
    let lightest = weights.iter().copied().fold(f64::INFINITY, f64::min);
    let length: f64 = (1..weights.len()).map(&step).sum();
    let mut most = 0.0;
    for i in 1..weights.len() {
        let (first, last) = (knots[i], knots[i + degree]);
        if last < low - off || first > high + off {
            continue;
        }
        let part = match last - first {
            way if way > 0.0 => (degree as f64 * off / way).min(1.0),
            _ => 1.0,
        };
        // Where the weights differ, the steps before and after count too.
        let (before, now) = (weights[i - 1], weights[i]);
        most += part * now.mul_add(step(i), (now - before).abs() * length) / lightest;
    }
    most
}

/// How many times as heavy as its lightest point the heaviest of a spline is.
#[cfg(feature = "step")]
fn unevenness(weights: &[f64]) -> f64 {
    let heaviest = weights.iter().copied().fold(0.0, f64::max);
    let lightest = weights.iter().copied().fold(f64::INFINITY, f64::min);
    heaviest / lightest
}

/// The degree of a polynomial that follows a sine and a cosine through this
/// angle as closely as [`CLOSE`] says.
#[cfg(feature = "step")]
fn bend(angle: f64) -> u32 {
    let mut error = 2.0;
    for degree in 1..HIGHEST {
        error *= angle / 4.0 / f64::from(degree);
        if error < CLOSE {
            return degree;
        }
    }
    HIGHEST
}

/// Where to measure a polynomial of this degree on a piece, and how much of
/// its largest value the largest of these numbers is at least.
///
/// The places are those of `cos` at even steps, so on them the polynomial is
/// a sum of waves, none faster than the `degree`. By a lemma of M. Riesz such
/// a sum falls from its top no faster than a wave of that speed does, and
/// from any top the next place is at most half a step away.
#[cfg(feature = "step")]
fn places(piece: &[f64], degree: u32) -> (impl Iterator<Item = f64>, f64) {
    let steps = STEPS.max(3 * degree);
    let step = PI / f64::from(steps);
    let (middle, half) = (
        f64::midpoint(piece[0], piece[1]),
        (piece[1] - piece[0]) / 2.0,
    );
    (
        (0..=steps).map(move |i| half.mul_add(-(f64::from(i) * step).cos(), middle)),
        (f64::from(degree) * step / 2.0).cos(),
    )
}

/// The most that the curve stored for `edge` on `face` strays from the edge,
/// both followed from one end to the other. `None` when that cannot be told.
///
/// Between two knots both are polynomials, or quotients of two, and an arc is
/// as good as one but for a little. So the most follows from what [`places`]
/// finds. A quotient can be larger by as much as its weights differ.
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
    let (first, last) = (curve.t_start(), curve.t_end());
    let at = |f: f64| curve.evaluate((last - first).mul_add(f, first));

    let mut ends = vec![0.0, 1.0];
    let mut uneven = 1.0;
    // How far what is measured can be off on each of the two.
    let (mut slip_on_chart, mut slip_on_edge) = (0.0, 0.0);
    if let Curve2D::Nurbs(spline) = curve.curve() {
        let points = spline.control_points();
        slip_on_chart = slip(
            spline.knots(),
            spline.degree(),
            spline.weights(),
            |i| (points[i] - points[i - 1]).length(),
            (first, last),
        );
        ends.extend(inner(spline.knots(), first, last));
        uneven *= unevenness(spline.weights());
    }
    // Round a face, only what has one weight stays a polynomial.
    if uneven > 1.0 && chart.is_none() {
        return Ok(None);
    }
    if let EdgeCurve::NurbsCurve(spline) = edge.curve() {
        let points = spline.control_points();
        slip_on_edge = slip(
            spline.knots(),
            spline.degree(),
            spline.weights(),
            |i| (points[i] - points[i - 1]).length(),
            (from, to),
        );
        ends.extend(inner(spline.knots(), from, to));
        uneven *= unevenness(spline.weights());
    }
    ends.sort_by(f64::total_cmp);
    ends.dedup();

    let mut most = 0.0_f64;
    for piece in ends.windows(2) {
        let share = piece[1] - piece[0];
        // The degree of each part of the way, and how large the sines in it are.
        let (on_chart, flat) = match curve.curve() {
            Curve2D::Line(_) => (1, 0.0),
            Curve2D::Nurbs(spline) => (u32::try_from(spline.degree()).unwrap_or(HIGHEST), 0.0),
            Curve2D::Circle(arc) if chart.is_some() => (bend((last - first) * share), arc.radius()),
            Curve2D::Ellipse(arc) if chart.is_some() => {
                (bend((last - first) * share), arc.semi_major())
            }
            Curve2D::Circle(_) | Curve2D::Ellipse(_) => return Ok(None),
        };
        if on_chart >= HIGHEST {
            return Ok(None);
        }
        // Between what values a coordinate on the face stays, by the same rule.
        let range = |coordinate: fn(Point2) -> f64| {
            let (places, seen) = places(piece, on_chart);
            let (low, high) = places
                .map(|f| coordinate(at(f)))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), u| {
                    (low.min(u), high.max(u))
                });
            let middle = f64::midpoint(low, high);
            let half = ((high - low) / 2.0 + slip_on_chart) / seen;
            (middle - half, middle + half)
        };
        let round = |(low, high): (f64, f64)| on_chart.saturating_mul(bend(high - low));
        let (on_face, wide) = match surface {
            FaceSurface::Plane { .. } => (on_chart, flat),
            FaceSurface::Cylinder(wall) => (
                round(range(Point2::x)).saturating_add(on_chart),
                wall.radius(),
            ),
            FaceSurface::Cone(_) => {
                let (low, high) = range(Point2::y);
                (
                    round(range(Point2::x)).saturating_add(on_chart),
                    low.abs().max(high.abs()),
                )
            }
            FaceSurface::Sphere(ball) => (
                round(range(Point2::x)).saturating_add(round(range(Point2::y))),
                ball.radius(),
            ),
            FaceSurface::Torus(ring) => (
                round(range(Point2::x)).saturating_add(round(range(Point2::y))),
                ring.major_radius() + ring.minor_radius(),
            ),
            // It has pieces of its own.
            FaceSurface::Nurbs(_) => return Ok(None),
        };
        let way = (to - from).abs() * share;
        let (on_edge, long) = match edge.curve() {
            EdgeCurve::Line => (1, 0.0),
            EdgeCurve::NurbsCurve(spline) => {
                (u32::try_from(spline.degree()).unwrap_or(HIGHEST), 0.0)
            }
            EdgeCurve::Circle(arc) => (bend(way), arc.radius()),
            EdgeCurve::Ellipse(arc) => (bend(way), arc.semi_major()),
            EdgeCurve::Parabola(_) => (2, 0.0),
            // Its sine and cosine are hyperbolic. A short way is no harder to
            // follow than an arc of the size it has at its far end.
            EdgeCurve::Hyperbola(arc) if way <= 4.0 => (
                bend(way),
                (arc.semi_major() + arc.semi_minor()) * from.abs().max(to.abs()).exp(),
            ),
            EdgeCurve::Hyperbola(_) => return Ok(None),
        };
        // Up to two of them are multiplied, in each of three directions.
        let sines = 4.0 * CLOSE * (wide + long);
        let missed = slip_on_chart.mul_add(wide.max(1.0), sines + slip_on_edge);
        let degree = if uneven > 1.0 {
            on_face.saturating_add(on_edge)
        } else {
            on_face.max(on_edge)
        };
        if degree >= HIGHEST {
            return Ok(None);
        }
        let (places, seen) = places(piece, degree);
        let mut farthest = 0.0_f64;
        for f in places {
            let uv = at(f);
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
        let bound = uneven.mul_add((farthest + missed) / seen, missed);
        if !bound.is_finite() {
            return Ok(None);
        }
        most = most.max(bound);
    }
    Ok(Some(most))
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
/// touch, but where two have material in common the file does not say what
/// the part is.
fn whole(
    topo: &mut Topology,
    solids: &[SolidId],
    cancel: &CancellationToken,
) -> Result<SolidId, Refusal> {
    let context = exactly(Some(cancel));
    let mut solids = solids.iter();
    let Some(&(mut body)) = solids.next() else {
        return Err(Refusal::adapter("select", "the part has no solids"));
    };
    for &solid in solids {
        let common = combine(
            topo,
            &context,
            BooleanOp::Intersect,
            body,
            solid,
            "boolean:intersect-pieces",
        )?;
        if !topo.is_empty_solid(common) {
            return Err(Refusal::adapter(
                "import",
                "the solids of the file overlap, so they are not one body",
            ));
        }
        body = combine(
            topo,
            &context,
            BooleanOp::Fuse,
            body,
            solid,
            "boolean:fuse-pieces",
        )?;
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
    // An array of the two words would pass for one otherwise.
    line.trim_start().starts_with('{')
        && serde_json::from_str::<Asked>(line)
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

    /// The value at `x` of the Chebyshev polynomial of this degree, which
    /// swings between -1 and 1 as often as a polynomial can.
    fn swing(degree: u32, x: f64) -> f64 {
        let (mut before, mut now) = (1.0, x);
        for _ in 1..degree {
            (before, now) = (now, (2.0 * x).mul_add(now, -before));
        }
        now
    }

    #[test]
    fn no_polynomial_is_larger_between_the_places_than_they_say() {
        for degree in [1, 2, 3, 5, 8, 13, 21, 34, 55, 79] {
            for squeeze in [0.9, 0.99, 0.999] {
                let (places, seen) = places(&[2.0, 5.0], degree);
                let value = |f: f64| swing(degree, squeeze * (f - 3.5) / 1.5).abs();
                let found = places.map(value).fold(0.0, f64::max);
                let most = (0..=20_000)
                    .map(|i| value(f64::from(i).mul_add(3.0 / 20_000.0, 2.0)))
                    .fold(0.0, f64::max);
                assert!(
                    seen > 0.8 && most <= found / seen,
                    "{degree}: {found} {most}"
                );
            }
        }
    }

    #[test]
    fn a_polynomial_of_that_degree_follows_an_arc() {
        for angle in [0.01, 0.5, 2.0, TAU, 20.0] {
            // The one through the sine at the zeros of the next polynomial.
            let count = bend(angle) + 1;
            let node = |i: u32| ((f64::from(i) + 0.5) * PI / f64::from(count)).cos();
            let sine = |x: f64| (x * angle / 2.0 + 1.0).sin();
            for x in (0..200).map(|i| f64::from(i).mul_add(0.01, -0.995)) {
                let through: f64 = (0..count)
                    .map(|i| {
                        let others = (0..count).filter(|&j| j != i);
                        sine(node(i))
                            * others
                                .map(|j| (x - node(j)) / (node(i) - node(j)))
                                .product::<f64>()
                    })
                    .sum();
                assert!((through - sine(x)).abs() < 1e-11, "{angle} at {x}");
            }
        }
    }

    /// Splines with knots so close together that they jump, or nearly, near
    /// each of which the curve is followed in steps as small as rounding.
    #[test]
    fn a_spline_moves_no_further_by_rounding_than_it_says() {
        let mut state = 1_u64;
        let mut random = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 40) as f64 / f64::from(1 << 24)
        };
        let mut largest = 0.0_f64;
        for round in 0..400 {
            let degree = 1 + round % 4;
            let mut knots = vec![0.0; degree + 1];
            for place in [0.3, 0.6] {
                let mut at = place;
                for _ in 0..=degree {
                    knots.push(at);
                    at += [0.0, 1e-16, 1e-15, 1e-14, 1e-3][(random() * 5.0) as usize];
                }
            }
            knots.extend(vec![1.0; degree + 1]);
            let count = knots.len() - degree - 1;
            let points: Vec<Point2> = (0..count)
                .map(|_| Point2::new(random(), random()))
                .collect();
            let weights: Vec<f64> = (0..count)
                .map(|_| if round % 3 == 0 { 1.0 } else { 0.5 + random() })
                .collect();
            let step = |i: usize| (points[i] - points[i - 1]).length();
            let most = slip(&knots, degree, &weights, step, (0.0, 1.0));
            let spline = NurbsCurve2D::new(degree, knots.clone(), points.clone(), weights).unwrap();
            for knot in &knots[degree + 1..count] {
                for i in -80..80 {
                    let from = f64::from(i).mul_add(ROUNDING / 4.0, *knot);
                    let moved = spline.evaluate(from + ROUNDING) - spline.evaluate(from);
                    assert!(moved.length() <= most + 1e-9, "{knots:?} {moved:?} {most}");
                    largest = largest.max(moved.length() / most);
                }
            }
        }
        assert!(largest > 0.9, "{largest}");
    }

    /// A curve that goes round 65 times is at the same places as its edge at
    /// each 64th of its length.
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
