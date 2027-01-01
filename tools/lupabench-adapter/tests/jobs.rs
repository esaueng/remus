//! Jobs on synthetic parts (written for these tests, no dataset content):
//! one process opens a part, edits it, measures it and saves it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;
use std::io::{BufReader, Read, Write};
use std::path::PathBuf;
use std::sync::mpsc::{Receiver, Sender, channel};

use remus_io::step::writer::write_step;
use remus_lupabench_adapter::job::{Session, serve};
use remus_lupabench_adapter::protocol::{Body, By, Response};
use remus_math::context::CancellationToken;
use remus_math::curves2d::{Curve2D, NurbsCurve2D};
use remus_math::frame::Frame3;
use remus_math::mat::Mat4;
use remus_math::vec::{Point2, Point3};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::pcurve::PCurve;
use remus_topology::solid::SolidId;
use serde_json::{Value, json};

/// Ask `session` for `op` with these fields.
fn ask(session: &mut Session, op: &str, fields: &Value) -> Response {
    session.handle_line(&line(op, fields), &CancellationToken::new())
}

fn line(op: &str, fields: &Value) -> String {
    let mut request = fields.clone();
    request["protocol"] = json!("lupabench/1");
    request["op"] = json!(op);
    request.to_string()
}

fn history(features: &Value) -> Value {
    json!({"id": "synthetic",
        "history": {"format": "lupabench.history/3", "id": "synthetic", "features": features}})
}

fn done(response: Response) {
    assert!(
        matches!(response, Response::Done { ms } if ms >= 0.0),
        "{response:?}"
    );
}

fn measured(session: &mut Session) -> Body {
    let options = json!({"options": {"deflection": 0.01, "mesh": false}});
    match ask(session, "measure", &options) {
        Response::Ok { body } => *body,
        other => panic!("expected a body, got {other:?}"),
    }
}

fn assert_volume(session: &mut Session, volume: f64) {
    let body = measured(session);
    assert!(body.valid, "{:?}", body.invalid_reason);
    assert!(
        (body.volume - volume).abs() <= 1e-8 * volume,
        "volume {}, expected {volume}",
        body.volume
    );
}

/// `segments` on the plane z = 0, extruded from one height to another.
fn extrude(name: &str, operation: &str, segments: &Value, from: f64, to: f64) -> Value {
    let frame = json!({"origin": [0, 0, 0], "x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]});
    json!({"type": "extrude", "name": name, "operation": operation, "from": from, "to": to,
        "profiles": [{"frame": frame, "profile": {"outer": {"segments": segments}, "holes": []}}]})
}

/// A block of 40 x 30 x 10 mm on the plane z = 0.
fn block() -> Value {
    let points = [[0, 0], [40, 0], [40, 30], [0, 30]];
    let sides: Vec<Value> = (0..4)
        .map(|i| json!({"type": "line", "start": points[i], "end": points[(i + 1) % 4]}))
        .collect();
    extrude("block", "new", &json!(sides), 0.0, 10.0)
}

const BLOCK: f64 = 40.0 * 30.0 * 10.0;

/// A hole of 3 mm radius through the block.
fn hole(x: f64, y: f64) -> Value {
    let circle = json!([{"type": "circle", "center": [x, y], "radius": 3, "ccw": true}]);
    extrude("hole", "cut", &circle, -1.0, 11.0)
}

/// The top of the block, wherever it is by then, goes up by `by`.
fn raise(by: f64) -> Value {
    json!({"type": "move_faces", "name": "raise", "by": [0, 0, by],
        "faces": [{"type": "extreme", "direction": [0, 0, 1]}]})
}

/// More than the block has room for.
fn hollow() -> Value {
    json!({"type": "shell", "name": "hollow", "thickness": 5, "open": []})
}

/// A directory for the files of one test, gone with it.
struct Files(PathBuf);

impl Files {
    fn new(test: &str) -> Self {
        // A directory made here: a nextest archive run has no build-time
        // target directory to write into.
        let name = format!("remus-lupabench-adapter-{test}-{}", std::process::id());
        let dir = std::env::temp_dir().join(name);
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    /// These solids in a file of their own.
    fn step(&self, topo: &Topology, solids: &[SolidId]) -> Value {
        let path = self.path("part.step");
        std::fs::write(&path, write_step(topo, solids).unwrap()).unwrap();
        json!({"id": "synthetic", "files": [path]})
    }
}

impl Drop for Files {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn a_job_edits_measures_saves_and_opens_again() {
    let files = Files::new("job");
    let mut session = Session::default();
    done(ask(&mut session, "open", &history(&json!([block()]))));
    assert_volume(&mut session, BLOCK);
    done(ask(
        &mut session,
        "edit",
        &history(&json!([hole(10.0, 10.0)])),
    ));
    done(ask(&mut session, "edit", &history(&json!([raise(2.0)]))));
    let volume = (40.0 * 30.0 - 9.0 * PI) * 12.0;
    assert_volume(&mut session, volume);

    let saved = files.path("saved.step");
    done(ask(&mut session, "export", &json!({"file": saved})));
    let before = measured(&mut session);
    let mut other = Session::default();
    let source = json!({"id": "synthetic", "files": [saved]});
    done(ask(&mut other, "open", &source));
    assert_volume(&mut other, volume);
    let after = measured(&mut other);
    assert_eq!(after.face_kinds, before.face_kinds);
    // The part from the file can be edited like the other.
    let wall = json!({"type": "resize_hole", "name": "wider", "radius": 5,
        "faces": [{"type": "through", "point": [13, 10, 5]}]});
    done(ask(&mut other, "edit", &history(&json!([wall]))));
    assert_volume(&mut other, (40.0 * 30.0 - 25.0 * PI) * 12.0);
}

#[test]
fn a_refused_request_leaves_the_part_alone() {
    let files = Files::new("refused");
    let mut session = Session::default();
    done(ask(&mut session, "open", &history(&json!([block()]))));
    // The hole is cut before the shell is refused, but not in the part.
    let steps = json!([hole(10.0, 10.0), hollow()]);
    match ask(&mut session, "edit", &history(&steps)) {
        Response::Refused { stage, by, .. } => {
            assert_eq!((stage.as_str(), by), ("shell", By::Kernel));
        }
        other => panic!("expected a refusal, got {other:?}"),
    }
    assert_volume(&mut session, BLOCK);
    let missing = json!({"id": "synthetic", "files": [files.path("missing.step")]});
    for (source, who) in [
        (missing, By::Adapter),
        (history(&json!([block(), hollow()])), By::Kernel),
    ] {
        match ask(&mut session, "open", &source) {
            Response::Refused { by, .. } => assert_eq!(by, who),
            other => panic!("expected a refusal, got {other:?}"),
        }
        assert_volume(&mut session, BLOCK);
    }
}

#[test]
fn without_a_part_there_is_nothing_to_do() {
    let files = Files::new("empty");
    let mut session = Session::default();
    for (op, fields) in [
        ("edit", history(&json!([raise(1.0)]))),
        (
            "measure",
            json!({"options": {"deflection": 0.01, "mesh": false}}),
        ),
        ("export", json!({"file": files.path("nothing.step")})),
    ] {
        match ask(&mut session, op, &fields) {
            Response::Refused { stage, by, .. } => {
                assert_eq!((stage.as_str(), by), (op, By::Adapter));
            }
            other => panic!("expected a refusal, got {other:?}"),
        }
    }
    assert!(!files.path("nothing.step").exists());
}

#[test]
fn a_cancelled_edit_leaves_the_part_alone() {
    let mut session = Session::default();
    done(ask(&mut session, "open", &history(&json!([block()]))));
    let token = CancellationToken::new();
    token.cancel();
    let edit = line("edit", &history(&json!([hole(10.0, 10.0)])));
    let response = session.handle_line(&edit, &token);
    assert!(matches!(response, Response::Cancelled), "{response:?}");
    assert_volume(&mut session, BLOCK);
}

/// Requests that say so when all of them have been read.
struct Requests {
    text: std::io::Cursor<String>,
    read: Sender<()>,
}

impl Read for Requests {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        let count = self.text.read(buffer)?;
        if count == 0 {
            let _ = self.read.send(());
        }
        Ok(count)
    }
}

/// Takes no answer before all requests have been read.
struct Answers {
    text: Vec<u8>,
    read: Option<Receiver<()>>,
}

impl Write for Answers {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if let Some(read) = self.read.take() {
            read.recv().unwrap();
        }
        self.text.write(bytes)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[test]
fn a_cancel_ends_the_request_before_it_and_no_other() {
    // It is read while the first request is worked on.
    let requests = [
        line("open", &history(&json!([block()]))),
        String::new(),
        line("edit", &history(&json!([hole(10.0, 10.0)]))),
        // However long it is.
        line("cancel", &json!({"note": "x".repeat(5000)})),
        line("edit", &history(&json!([raise(2.0)]))),
        // The words alone are none.
        json!(["lupabench/1", "cancel"]).to_string(),
        line(
            "measure",
            &json!({"options": {"deflection": 0.01, "mesh": false}}),
        ),
    ];
    let (send, receive) = channel();
    let input = Requests {
        text: std::io::Cursor::new(requests.join("\n")),
        read: send,
    };
    let mut output = Answers {
        text: Vec::new(),
        read: Some(receive),
    };
    serve(BufReader::new(input), &mut output).unwrap();
    let answers: Vec<Value> = String::from_utf8(output.text)
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    let said: Vec<&str> = answers
        .iter()
        .map(|answer| answer["status"].as_str().unwrap())
        .collect();
    assert_eq!(said, ["done", "cancelled", "done", "error", "ok"]);
    let volume = answers[4]["body"]["volume"].as_f64().unwrap();
    assert!((volume - 40.0 * 30.0 * 12.0).abs() < 1e-6, "{volume}");
}

/// A curve from one point to another whose middle is pulled `off` the line.
fn bent(off: f64) -> impl Fn(Point2, Point2) -> NurbsCurve2D {
    move |from, to| {
        let middle = on_the_way(from, to, 0.5, off);
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        NurbsCurve2D::new(2, knots, vec![from, middle, to], vec![1.0; 3]).unwrap()
    }
}

fn on_the_way(from: Point2, to: Point2, part: f64, off: f64) -> Point2 {
    Point2::new(
        (to.x() - from.x()).mul_add(part, from.x()) + off,
        (to.y() - from.y()).mul_add(part, from.y()) + off,
    )
}

/// A block whose faces hold the curves of their edges as splines, as other
/// kernels write them. `last` makes the last one, by where it starts and ends.
fn splined(last: impl Fn(Point2, Point2) -> NurbsCurve2D) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 40.0, 30.0, 10.0).unwrap();
    let mut curves = Vec::new();
    for id in solid_faces(&topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            panic!("a block has planes only")
        };
        // The chart in which Remus reads a curve on a plane.
        let chart = Frame3::from_normal(Point3::new(0.0, 0.0, 0.0) + normal * d, normal).unwrap();
        for used in topo.wire(face.outer_wire()).unwrap().edges() {
            let edge = topo.edge(used.edge()).unwrap();
            let ends = [used.oriented_start(edge), used.oriented_end(edge)];
            let [from, to] = ends.map(|vertex| {
                let from_origin = topo.vertex(vertex).unwrap().point() - chart.origin;
                Point2::new(from_origin.dot(chart.x), from_origin.dot(chart.y))
            });
            curves.push((used.edge(), id, used.is_forward(), from, to));
        }
    }
    let count = curves.len();
    for (index, (edge, face, forward, from, to)) in curves.into_iter().enumerate() {
        let spline = if index + 1 == count {
            last(from, to)
        } else {
            bent(0.0)(from, to)
        };
        let curve = PCurve::new(Curve2D::Nurbs(spline), 0.0, 1.0);
        topo.set_pcurve_oriented(edge, face, forward, curve)
            .unwrap();
    }
    (topo, solid)
}

#[test]
fn curves_that_only_repeat_their_edges_do_not_stop_an_edit() {
    let files = Files::new("splines");
    let (topo, solid) = splined(bent(0.0));
    let mut session = Session::default();
    done(ask(&mut session, "open", &files.step(&topo, &[solid])));
    assert_volume(&mut session, BLOCK);
    done(ask(
        &mut session,
        "edit",
        &history(&json!([hole(10.0, 10.0)])),
    ));
    assert_volume(&mut session, (40.0 * 30.0 - 9.0 * PI) * 10.0);
}

/// The knots, but for the first and the last, of two lines that need not meet.
const HALVES: [f64; 4] = [0.0, 0.5, 0.5, 1.0];

#[test]
fn a_curve_that_strays_from_its_edge_is_found() {
    let files = Files::new("stray");
    // It leaves the edge for less than a hundredth of its length.
    let spike = |from: Point2, to: Point2| {
        let [out, top, back] = [10.2, 10.5, 10.8].map(|part| part / 64.0);
        let points = vec![
            from,
            on_the_way(from, to, out, 0.0),
            on_the_way(from, to, top, 0.1),
            on_the_way(from, to, back, 0.0),
            to,
        ];
        let knots = vec![0.0, 0.0, out, top, back, 1.0, 1.0];
        NurbsCurve2D::new(1, knots, points, vec![1.0; 5]).unwrap()
    };
    // A cubic that is farthest away, by this much, a third of the way along.
    let cubic = |by: f64| {
        move |from: Point2, to: Point2| {
            let points = vec![
                from,
                on_the_way(from, to, 1.0 / 3.0, by * 9.0 / 4.0 / 2.0f64.sqrt()),
                on_the_way(from, to, 2.0 / 3.0, 0.0),
                to,
            ];
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
            NurbsCurve2D::new(3, knots, points, vec![1.0; 4]).unwrap()
        }
    };
    // Straight lines through these points at these knots, away from the edge
    // by so much in each direction.
    let lines = |parts: &'static [f64], offs: &'static [f64]| {
        move |from: Point2, to: Point2| {
            let points: Vec<Point2> = std::iter::zip(parts, offs)
                .map(|(part, off)| on_the_way(from, to, *part, *off))
                .collect();
            let mut knots = vec![0.0];
            knots.extend(parts);
            knots.push(1.0);
            let weights = vec![1.0; points.len()];
            NurbsCurve2D::new(1, knots, points, weights).unwrap()
        }
    };
    for ((topo, solid), repeats) in [
        (splined(bent(0.1)), false),
        (splined(spike), false),
        // It jumps in its middle. On one side of that it is on the edge, and
        // on the other a hair more than the limit of 1e-4 mm away.
        (splined(lines(&HALVES, &[0.0, 0.7075e-4, 0.0, 0.0])), false),
        (splined(lines(&HALVES, &[0.0, 0.0, 0.7075e-4, 0.0])), false),
        // A needle no wider than the rounding of a number.
        (
            splined(lines(
                &[0.0, 0.5, 0.5 + 1e-16, 0.5 + 2e-16, 1.0],
                &[0.0, 0.0, 1.0, 0.0, 0.0],
            )),
            false,
        ),
        // As many knots in one place, or almost, and it follows the edge.
        (splined(lines(&HALVES, &[0.0; 4])), true),
        (
            splined(lines(&[0.0, 0.5, 0.5 + 1e-15, 1.0], &[0.0; 4])),
            true,
        ),
        (
            splined(lines(&[0.0, 0.5, 0.500_000_5, 1.0], &[0.0; 4])),
            true,
        ),
        (
            splined(lines(&[0.0, 1e-9, 0.5, 1.0 - 1e-9, 1.0], &[0.0; 5])),
            true,
        ),
        // Below the limit of 1e-4 mm at each 64th of its length.
        (splined(cubic(1.0001e-4)), false),
        (splined(cubic(0.8e-4)), true),
    ] {
        let mut session = Session::default();
        done(ask(&mut session, "open", &files.step(&topo, &[solid])));
        assert_eq!(measured(&mut session).valid, repeats);
    }
}

#[test]
fn solids_that_overlap_are_not_one_body() {
    let files = Files::new("solids");
    // Where the second cube of 10 mm begins, how wide the cubes after it are,
    // and whether the first two only touch or lie apart.
    let far = 50.0;
    for (at, more, apart) in [
        ([5.0, 0.0, 0.0], None, false),
        ([9.9999, 0.0, 0.0], None, false),
        ([10.0, 0.0, 0.0], None, true),
        ([20.0, 0.0, 0.0], None, true),
        // What they have in common is small, or small beside the rest.
        ([9.9999, 9.9, 9.9], None, false),
        ([9.9999, 0.0, 0.0], Some(200.0), false),
        ([10.0, 0.0, 0.0], Some(200.0), true),
    ] {
        for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
            let mut topo = Topology::new();
            let cubes = [
                Some((10.0, [0.0; 3])),
                Some((10.0, at)),
                more.map(|size| (size, [far, 0.0, 0.0])),
            ];
            let solids: Vec<SolidId> = order
                .into_iter()
                .filter_map(|index| cubes[index])
                .map(|(size, [x, y, z])| {
                    let cube = make_box(&mut topo, size, size, size).unwrap();
                    transform_solid(&mut topo, cube, &Mat4::translation(x, y, z)).unwrap();
                    cube
                })
                .collect();
            let volume = 2000.0 + more.map_or(0.0, |size: f64| size.powi(3));
            let mut session = Session::default();
            done(ask(&mut session, "open", &files.step(&topo, &solids)));
            assert_volume(&mut session, volume);
            let slide = json!({"type": "move_faces", "name": "slide", "by": [1, 0, 0],
                "faces": [{"type": "through", "point": [2, 2, 10]}]});
            match ask(&mut session, "edit", &history(&json!([slide]))) {
                Response::Done { .. } => assert!(apart, "{at:?} {more:?}"),
                Response::Refused { by, .. } => {
                    assert!(!apart && by == By::Adapter, "{at:?} {more:?}");
                }
                other => panic!("{at:?} {more:?}: {other:?}"),
            }
            assert_volume(&mut session, volume);
        }
    }
}

#[test]
fn a_request_to_open_a_part_names_its_case() {
    let mut session = Session::default();
    let mut request = history(&json!([{"type": "draft"}]));
    let response = ask(&mut session, "open", &request);
    assert!(
        matches!(response, Response::Unsupported { .. }),
        "{response:?}"
    );
    request.as_object_mut().unwrap().remove("id");
    let response = ask(&mut session, "open", &request);
    assert!(matches!(response, Response::Error { .. }), "{response:?}");
    // An edit has none, so whatever it says there is passed over.
    done(ask(&mut session, "open", &history(&json!([block()]))));
    let mut request = history(&json!([raise(2.0)]));
    request["id"] = json!(123);
    done(ask(&mut session, "edit", &request));
}
