//! Every point where an edge of one body runs through a face of the other.

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;

use super::body::{Body, EdgeG, FaceG, Trim};
use super::bounds::{Box3, Patch, Piece, angle, apart};
use super::{Scale, Stop, Work, stop};

/// Where an edge meets a surface: along the edge, in the surface's chart,
/// and in space.
#[derive(Clone, Copy, Debug)]
struct Root {
    s: f64,
    uv: (f64, f64),
    point: Point3,
}

/// Solve `edge(s) = face(u, v)` from a start.
fn solve(edge: &EdgeG, face: &FaceG, start: f64, chart: (f64, f64)) -> Option<Root> {
    let (mut s, mut uv) = (start, chart);
    let mut last = f64::INFINITY;
    for _ in 0..30 {
        let c = edge.point(s);
        let along = edge.tangent(s);
        // A point of the surface near `c`, and a normal there of any length.
        let (gap, normal, partials) = if face.is_spline() {
            let (p, du, dv) = face.first_order(uv.0, uv.1);
            (p - c, du.cross(dv), Some((du, dv)))
        } else {
            let (p, n) = face.foot(c)?;
            (p - c, n, None)
        };
        let det = along.dot(normal);
        let scale = along.length() * normal.length();
        if !det.is_finite() || det.abs() <= 1e-9 * scale {
            return None;
        }
        let ds = gap.dot(normal) / det;
        s += ds;
        let mut moved = (along * ds).length();
        if let Some((du, dv)) = partials {
            // What is left over in the surface's own tangent plane.
            let rest = along * ds - gap;
            let square = normal.length_squared();
            let step = (
                rest.cross(dv).dot(normal) / square,
                du.cross(rest).dot(normal) / square,
            );
            uv = (uv.0 + step.0, uv.1 + step.1);
            moved += (du * step.0).length() + (dv * step.1).length();
        }
        if !moved.is_finite() || !(-1.0..=2.0).contains(&s) {
            return None;
        }
        // Down to rounding: a step that no longer shrinks is noise.
        let noise = 1e-14 * (1.0 + (c - Point3::new(0.0, 0.0, 0.0)).length());
        if moved <= noise || (moved <= 1e3 * noise && moved >= 0.5 * last) {
            let point = edge.point(s);
            let uv = if face.is_spline() {
                uv
            } else {
                face.chart(point)?
            };
            return Some(Root { s, uv, point });
        }
        last = moved;
    }
    None
}

struct Search<'a, 'w> {
    edge: &'a EdgeG,
    face: &'a FaceG,
    /// The body of `face`, its place there and its trim.
    of: (&'a Body, usize, &'a Trim<'a>),
    scale: Scale,
    work: &'w Work<'w>,
    found: Vec<Root>,
}

impl Search<'_, '_> {
    fn run(&mut self, piece: &Piece, patch: &Patch, depth: u32) -> Result<(), Stop> {
        self.work.step()?;
        let mut axes = [
            patch.normal.axis,
            patch.normal.axis,
            patch.du.axis,
            patch.dv.axis,
        ];
        if let Ok(across) = piece.tangent.axis.cross(patch.normal.axis).normalize() {
            axes[1] = across;
        }
        if apart(
            (&piece.ends, piece.fat),
            (&patch.corners, patch.fat),
            &axes,
            self.scale.apart,
        ) {
            return Ok(());
        }
        // Every tangent of the piece crosses every tangent plane of the
        // patch: they meet once at most.
        let across = angle(piece.tangent.axis, patch.normal.axis);
        let lean = (std::f64::consts::FRAC_PI_2 - across).abs();
        let crosses = piece.tangent.is_bounded()
            && patch.normal.is_bounded()
            && lean > piece.tangent.half + patch.normal.half;
        if crosses {
            let middle = (0.5 * (patch.u.0 + patch.u.1), 0.5 * (patch.v.0 + patch.v.1));
            let start = 0.5 * (piece.s0 + piece.s1);
            if let Some(root) = solve(self.edge, self.face, start, middle) {
                // A meeting just past either border is this one all the same:
                // nothing is told apart nearer than the tolerance.
                let slack = (4.0 * self.scale.near / piece.size()).min(0.5) * (piece.s1 - piece.s0);
                let room = (4.0 * self.scale.near / patch.size()).min(0.5);
                if (piece.s0 - slack..=piece.s1 + slack).contains(&root.s)
                    && self.face.holds(patch, root.uv, room)
                {
                    self.found.push(root);
                    return Ok(());
                }
                // A plane goes on past its patch: the one meeting is there.
                if self.face.is_plane() {
                    return Ok(());
                }
            }
        }
        // The edge may run along the rest of the face's surface.
        if depth.is_multiple_of(4) && self.of.0.is_off(self.of.1, patch, self.of.2) {
            return Ok(());
        }
        if depth == 0 || piece.size().max(patch.size()) < self.scale.least {
            return stop("an edge touches a face, or runs along it");
        }
        if piece.size() >= patch.size() {
            for half in self.edge.halves(piece) {
                self.run(&half, patch, depth - 1)?;
            }
        } else {
            for half in self.face.halves(patch) {
                self.run(piece, &half, depth - 1)?;
            }
        }
        Ok(())
    }
}

/// How plainly an edge must cross a face, and turn between its own two faces,
/// for the corner there to be evident: the sine of the angle.
pub(super) const PLAIN: f64 = 1e-2;

/// The most steps one pair of an edge and a face, or of two faces, may take,
/// and all such pairs together. A pair that needs more touches or nearly does.
pub(super) const PAIR_STEPS: u64 = 1 << 9;
pub(super) const ALL_STEPS: u64 = 1 << 17;

/// Where an edge between two faces of one body plainly runs through a face of
/// the other, clear of every other edge and vertex.
#[derive(Clone, Copy, Debug)]
pub(super) struct Pierced {
    pub point: Point3,
    /// Whether the edge is a crease there: the two faces do not run on as one.
    pub sharp: bool,
}

/// The points where edges plainly run through faces. What cannot be decided is
/// passed over, so points may be missing, but none is wrong.
pub(super) fn evident(
    topo: &Topology,
    bodies: [&Body; 2],
    scale: Scale,
    work: &Work<'_>,
) -> Vec<Pierced> {
    let mut all = Vec::new();
    for (body, other) in [(bodies[0], bodies[1]), (bodies[1], bodies[0])] {
        let boxes: Vec<Box3> = body.edges.iter().map(EdgeG::round).collect();
        for (face_index, face) in other.faces.iter().enumerate() {
            let trim = Trim::new(topo, face.id);
            let round = face.round();
            for (edge, apart) in body.edges.iter().zip(&boxes) {
                if apart.apart(&round, scale.apart) || edge.is_seam() {
                    continue;
                }
                if work.done.get() > ALL_STEPS {
                    return all;
                }
                let pair = Work::limited(work.context, PAIR_STEPS);
                let mut search = Search {
                    edge,
                    face,
                    of: (other, face_index, &trim),
                    scale,
                    work: &pair,
                    found: Vec::new(),
                };
                // What was found before a pair is given up stands.
                let _ = edge
                    .pieces
                    .iter()
                    .flat_map(|piece| face.patches.iter().map(move |patch| (piece, patch)))
                    .try_for_each(|(piece, patch)| search.run(piece, patch, 90));
                let found = std::mem::take(&mut search.found);
                work.done.set(work.done.get() + pair.done.get());
                let sound = |root: &Root| {
                    let Root { s, uv, point } = *root;
                    // A meeting just past an end is none of the edge's.
                    if !(0.0..=1.0).contains(&s) {
                        return false;
                    }
                    let along = edge.tangent(s);
                    let Some(Ok(normal)) = face.outward_at(point, uv).map(Vec3::normalize) else {
                        return false;
                    };
                    let sine = along.dot(normal).abs() / along.length();
                    if sine.is_nan() || sine <= PLAIN {
                        return false;
                    }
                    let run = scale.run(sine);
                    let step = run / along.length();
                    let deep = (step..=1.0 - step).contains(&s)
                        && face.parts(
                            [s - step, s + step].map(|s| edge.point(s)),
                            uv,
                            2.0 * scale.near,
                        );
                    let clear = edge.points.iter().all(|&end| (end - point).length() > run);
                    deep && clear
                        && !other.beside_boundary(face_index, point, run)
                        && matches!(
                            other.on_face(face_index, &trim, point, uv, scale.near),
                            Ok(true)
                        )
                };
                all.extend(found.iter().filter(|r| sound(r)).map(|r| Pierced {
                    point: r.point,
                    sharp: body.creases(edge, r.point, PLAIN),
                }));
            }
        }
    }
    all
}
