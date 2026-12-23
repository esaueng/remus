//! A lone straight stripe ending at a strictly convex or strictly concave
//! planar corner, or one ending at a rim or foot of the opposite sense.
//!
//! When every face at the stripe's end vertex is a plane and every edge
//! there is convex, the material near the vertex is the intersection of
//! those planes' half-spaces, so the band is the rolling-ball cylinder cut
//! by them and each contact line runs until the first side plane it meets —
//! wherever along its line that is, before the vertex's own section or past
//! it. When every edge there is concave (a pocket's floor corner), the same
//! holds of the air near the vertex, where a concave stripe's ball rolls.
//! When the concave stripe instead ends under one side plane `P` whose two
//! edges there are convex rims (an undercut pocket's top corner), the air
//! near the vertex is the walls' wedge joined with the air beyond `P`; the
//! ball rolls in the wedge, and the band is the part of its cylinder on
//! `P`'s material side. At a boss foot the senses reverse: the convex
//! stripe lies on the air side of `P` and its two foot edges are concave.
//! Two cells:
//!
//! - **Three planes** (`f1`, `f2` and one side `P`), convex, concave, or
//!   mixed at a rim or foot: both contacts run out on `P`. The pre-pass
//!   already does this when both reach `P` within the edge's own span;
//!   [`qualify_single`] covers the contacts that reach it beyond the vertex
//!   — a chamfer's upper contact line, whose chamfer contact runs on to the
//!   mitre, a fillet of the mitre, whose contacts run on to the top, a round
//!   of a drafted pocket's leaning corner, whose contacts run down to the
//!   floor (#1780), or a round of an undercut pocket's leaning corner, whose
//!   contacts run up to the top (#1815). That last corner lies on the top
//!   face's hole, an inner wire.
//! - **Four planes** ([`qualify`]), convex only: a chamfered box's mitred
//!   corner bounds the
//!   chamfer's lower contact line by the stripe's own supports `f1` (wall)
//!   and `f2` (chamfer), the neighbouring wall `Pa` (meeting `f1`) and the
//!   neighbouring chamfer `Pb` (meeting `f2` along the mitre), `Pa` and `Pb`
//!   meeting along a third edge `Ek`. Contact 1 runs out on `Pa`, contact 2
//!   on `Pb`, and the end boundary is the cylinder's section by `Pa` up to
//!   the point `kink` where the cylinder crosses `Ek`, then its section by
//!   `Pb`. Each side face trades the vertex for its two points of that
//!   boundary. The mitre's own lower end, bounded by the two walls, is the
//!   same cell.
//!
//! Anything else returns `None` and the caller keeps its previous handling.

use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::FaceId;

use super::{FacePolygon, HashMap, intersect_contact_line_with_plane, on_segment_past_start};
use crate::dot_normal_point;

/// The two-plane end of one stripe at one vertex.
#[derive(Clone, Copy, Debug)]
pub(super) struct SplitRunout {
    /// The selected edge this end belongs to.
    pub(super) edge: usize,
    /// The side faces `[Pa, Pb]` that end contact 1 and contact 2.
    pub(super) faces: [usize; 2],
    /// Their outward planes `(n, d)`, `n · p = d`, `n` unit.
    pub(super) planes: [(Vec3, f64); 2],
    /// The stripe's end contacts on `f1 ∩ Pa` and `f2 ∩ Pb`.
    pub(super) contacts: [Point3; 2],
    /// Where the stripe's end boundary crosses `Ek = Pa ∩ Pb`.
    pub(super) kink: Point3,
}

impl SplitRunout {
    /// The two points side face `face` takes in place of the vertex at
    /// `pos`, ordered along its wire (`prev_pos → pos → next_pos`); `None`
    /// when `face` is not one of this end's side faces.
    pub(super) fn side_corner(
        &self,
        face: usize,
        pos: Point3,
        prev_pos: Point3,
        next_pos: Point3,
        tol: Tolerance,
    ) -> Option<Result<[Point3; 2], crate::OperationsError>> {
        let contact = if face == self.faces[0] {
            self.contacts[0]
        } else if face == self.faces[1] {
            self.contacts[1]
        } else {
            return None;
        };
        let on = |p: Point3, toward: Point3| on_segment_past_start(p, pos, toward, tol);
        Some(if on(contact, prev_pos) && on(self.kink, next_pos) {
            Ok([contact, self.kink])
        } else if on(self.kink, prev_pos) && on(contact, next_pos) {
            Ok([self.kink, contact])
        } else {
            Err(crate::OperationsError::InvalidInput {
                reason: "two-plane fillet runout points do not lie on the side face's corner edges"
                    .into(),
            })
        })
    }
}

/// One edge at the vertex: unit direction away from the vertex, length, and
/// the two faces it separates.
struct CornerEdge {
    id: usize,
    dir: Vec3,
    len: f64,
    faces: [usize; 2],
}

/// How the edges of a [`Cone`] must leave its vertex.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Sense {
    /// Every edge strictly on the material side of every plane not
    /// containing it: the material near the vertex is the intersection of
    /// the planes' half-spaces.
    Convex,
    /// Every edge strictly on the air side: the air near the vertex is the
    /// intersection of the planes' inward half-spaces.
    Concave,
    /// The concave stripe `stripe` (between walls `f1` and `f2`) under a side
    /// plane `P` whose edges at the vertex are convex rims: the stripe leaves
    /// strictly on `P`'s material side, each rim strictly on the air side of
    /// the wall it does not lie in, the walls' corners at the vertex are
    /// convex and `P`'s is reflex. The air near the vertex is then the wedge
    /// between the walls (the intersection of their inward half-spaces)
    /// joined with the air beyond `P`.
    UnderRim { stripe: usize },
    /// The material/air dual of UnderRim: a convex boss stripe rises
    /// from a plane whose two edges against its walls are concave.
    AboveFoot { stripe: usize },
}

/// The planar faces and straight edges around one vertex, qualified as a
/// strict cone of one [`Sense`].
struct Cone {
    vertex: Point3,
    /// `(face, outward unit normal, d)`.
    planes: Vec<(usize, Vec3, f64)>,
    edges: Vec<CornerEdge>,
}

impl Cone {
    fn plane(&self, face: usize) -> Option<(Vec3, f64)> {
        self.planes
            .iter()
            .find(|(id, ..)| *id == face)
            .map(|&(_, n, d)| (n, d))
    }

    fn edge_between(&self, a: usize, b: usize) -> Option<&CornerEdge> {
        (a != b)
            .then(|| {
                self.edges
                    .iter()
                    .find(|e| e.faces.contains(&a) && e.faces.contains(&b))
            })
            .flatten()
    }

    /// The edge other than `not` on `face`, and the face across it.
    fn other_edge(&self, face: usize, not: usize) -> Option<(&CornerEdge, usize)> {
        let edge = self
            .edges
            .iter()
            .find(|e| e.id != not && e.faces.contains(&face))?;
        let across = if edge.faces[0] == face {
            edge.faces[1]
        } else {
            edge.faces[0]
        };
        Some((edge, across))
    }
}

/// A face's corner at a vertex: the vertex's position, and the wire's edge
/// into it and edge out of it, each with its far end.
type FaceCorner = (Point3, [(EdgeId, Point3); 2]);

/// The vertex's corner on one of `face`'s inner wires (a hole's corner).
/// `None` unless the vertex appears exactly once there.
fn inner_corner(
    topo: &Topology,
    face: FaceId,
    vertex_index: usize,
) -> Result<Option<FaceCorner>, crate::OperationsError> {
    let mut found = None;
    for &wid in topo.face(face)?.inner_wires() {
        let oes = topo.wire(wid)?.edges();
        let n = oes.len();
        let mut starts = Vec::with_capacity(n);
        for oe in oes {
            starts.push(oe.oriented_start(topo.edge(oe.edge())?));
        }
        for i in (0..n).filter(|&i| starts[i].index() == vertex_index) {
            if found.is_some() {
                return Ok(None);
            }
            let prev = (i + n - 1) % n;
            let next = (i + 1) % n;
            found = Some((
                topo.vertex(starts[i])?.point(),
                [
                    (oes[prev].edge(), topo.vertex(starts[prev])?.point()),
                    (oes[i].edge(), topo.vertex(starts[next])?.point()),
                ],
            ));
        }
    }
    Ok(found)
}

/// Every face at the vertex planar and visited once, every edge straight,
/// `count` of each, and the cone strict in `sense`: each edge lies in the
/// two planes that contain it and leaves the vertex strictly on the side
/// `sense` names of every other plane.
///
/// [`Sense::Convex`]: the material near the vertex is then exactly the
/// intersection of the planes' half-spaces. [`Sense::Concave`]: the air
/// near the vertex is exactly the intersection of the planes' inward
/// half-spaces, and a concave stripe's ball rolls in it.
/// [`Sense::UnderRim`] and [`Sense::AboveFoot`]: see there.
///
/// The vertex is a corner of each face's outer wire, except that under
/// either mixed sense it may instead be a corner of one of a face's inner
/// wires (a hole's corner, such as a pocket's mouth in the top face).
fn planar_cone(
    topo: &Topology,
    vertex_index: usize,
    count: usize,
    sense: Sense,
    vertex_faces: &HashMap<usize, Vec<FaceId>>,
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    face_polygons: &HashMap<usize, FacePolygon>,
) -> Result<Option<Cone>, crate::OperationsError> {
    let mut faces: Vec<FaceId> = vertex_faces
        .get(&vertex_index)
        .map_or(&[][..], Vec::as_slice)
        .to_vec();
    let listed = faces.len();
    faces.compact_sort_by_key(|f| f.index());
    faces.dedup();
    // A face touching the vertex twice is a pinched corner, not a cone.
    if faces.len() != count || listed != count {
        return Ok(None);
    }
    let mut planes = Vec::with_capacity(count);
    let mut edges: Vec<CornerEdge> = Vec::with_capacity(count);
    // Per face, whether its corner at the vertex turns left about the
    // direction its wires wind about (a convex corner of the face), or
    // `None` when the turn is too slight to call.
    let mut convex_corner: Vec<(usize, Option<bool>)> = Vec::with_capacity(count);
    let mut vertex: Option<Point3> = None;
    for &face in &faces {
        let f = face.index();
        let Some(poly) = face_polygons.get(&f) else {
            return Ok(None);
        };
        let length = poly.normal.length();
        let Ok(normal) = poly.normal.normalize() else {
            return Ok(None);
        };
        planes.push((f, normal, poly.d / length));
        let n = poly.vertex_ids.len();
        let at: Vec<usize> = (0..n)
            .filter(|&i| poly.vertex_ids[i].index() == vertex_index)
            .collect();
        let (pos, sides) = match at.as_slice() {
            &[i] => {
                let prev = (i + n - 1) % n;
                let next = (i + 1) % n;
                (
                    poly.positions[i],
                    [
                        (poly.wire_edge_ids[prev], poly.positions[prev]),
                        (poly.wire_edge_ids[i], poly.positions[next]),
                    ],
                )
            }
            [] if matches!(sense, Sense::UnderRim { .. } | Sense::AboveFoot { .. }) => {
                match inner_corner(topo, face, vertex_index)? {
                    Some(corner) => corner,
                    None => return Ok(None),
                }
            }
            _ => return Ok(None),
        };
        vertex = Some(pos);
        let winding = if poly.reversed { -normal } else { normal };
        let (Ok(into), Ok(out)) = (
            (pos - sides[0].1).normalize(),
            (sides[1].1 - pos).normalize(),
        ) else {
            return Ok(None);
        };
        let turn = into.cross(out).dot(winding);
        convex_corner.push((f, (turn.abs() > 1e-9).then_some(turn > 0.0)));
        for (edge_id, far) in sides {
            if edges.iter().any(|e| e.id == edge_id.index()) {
                continue;
            }
            if !matches!(topo.edge(edge_id)?.curve(), EdgeCurve::Line) {
                return Ok(None);
            }
            let Some(&[a, b]) = edge_to_faces.get(&edge_id.index()).map(Vec::as_slice) else {
                return Ok(None);
            };
            let Ok(dir) = (far - pos).normalize() else {
                return Ok(None);
            };
            edges.push(CornerEdge {
                id: edge_id.index(),
                dir,
                len: (far - pos).length(),
                faces: [a.index(), b.index()],
            });
        }
    }
    let Some(vertex) = vertex else {
        return Ok(None);
    };
    if edges.len() != count {
        return Ok(None);
    }
    // Unit normals against unit directions: a dimensionless slack.
    let slack = 1e-9;
    for e in &edges {
        // Whether `e` must leave the vertex on the air side of the planes
        // not containing it.
        let airward = match sense {
            Sense::Convex => false,
            Sense::Concave => true,
            Sense::UnderRim { stripe } => e.id != stripe,
            Sense::AboveFoot { stripe } => e.id == stripe,
        };
        for &(f, normal, _) in &planes {
            let along = normal.dot(e.dir);
            if e.faces.contains(&f) {
                if along.abs() > slack {
                    return Ok(None);
                }
            } else if (airward && along <= slack) || (!airward && along >= -slack) {
                return Ok(None);
            }
        }
    }
    if let Sense::UnderRim { stripe } | Sense::AboveFoot { stripe } = sense {
        // The stripe's two walls turn convex corners at the vertex and the
        // side plane a reflex one: its face wraps around the walls' wedge.
        let Some(walls) = edges.iter().find(|e| e.id == stripe).map(|e| e.faces) else {
            return Ok(None);
        };
        if convex_corner
            .iter()
            .any(|&(f, convex)| convex != Some(walls.contains(&f)))
        {
            return Ok(None);
        }
    }
    Ok(Some(Cone {
        vertex,
        planes,
        edges,
    }))
}

/// Run a contact line along the stripe (`reach`, the whole edge from the
/// vertex) to `plane`, and accept the point only if it lies on `side_edge`,
/// strictly between the vertex and that edge's far end, and short of the
/// stripe's far end.
fn run_out(
    vertex: Point3,
    contact: Point3,
    reach: Vec3,
    plane: (Vec3, f64),
    side_edge: &CornerEdge,
    tol: Tolerance,
) -> Option<Point3> {
    let (end, delta) = intersect_contact_line_with_plane(contact, reach, plane, tol)?;
    let along = (end - vertex).dot(side_edge.dir);
    let eps = tol.linear * 100.0;
    (delta.abs() < 1.0
        && along > eps
        && along < side_edge.len - eps
        && (vertex + side_edge.dir * along - end).length() <= eps)
        .then_some(end)
}

/// The three-plane end of the lone straight stripe `edge` at vertex
/// `vertex_index`, convex or (with `concave`) concave, at a cone of the same
/// sense or at a rim or foot of the opposite sense:
/// both contacts (`contacts`, on `f1`, `f2` at the vertex section) run out
/// on the one side plane, wherever they meet it. `None` outside the cell.
#[allow(clippy::too_many_arguments)]
pub(super) fn qualify_single(
    topo: &Topology,
    vertex_index: usize,
    edge: EdgeId,
    supports: [FaceId; 2],
    contacts: [Point3; 2],
    vertex_faces: &HashMap<usize, Vec<FaceId>>,
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    face_polygons: &HashMap<usize, FacePolygon>,
    concave: bool,
    tol: Tolerance,
) -> Result<Option<[Point3; 2]>, crate::OperationsError> {
    let [f1, f2] = [supports[0].index(), supports[1].index()];
    let senses: &[Sense] = if concave {
        &[
            Sense::Concave,
            Sense::UnderRim {
                stripe: edge.index(),
            },
        ]
    } else {
        &[
            Sense::Convex,
            Sense::AboveFoot {
                stripe: edge.index(),
            },
        ]
    };
    let mut cone = None;
    for &sense in senses {
        cone = planar_cone(
            topo,
            vertex_index,
            3,
            sense,
            vertex_faces,
            edge_to_faces,
            face_polygons,
        )?;
        if cone.is_some() {
            break;
        }
    }
    let Some(cone) = cone else {
        return Ok(None);
    };
    let Some(stripe) = cone.edge_between(f1, f2).filter(|e| e.id == edge.index()) else {
        return Ok(None);
    };
    let (Some((edge_a, side_a)), Some((edge_b, side_b))) = (
        cone.other_edge(f1, stripe.id),
        cone.other_edge(f2, stripe.id),
    ) else {
        return Ok(None);
    };
    let Some(plane) = cone.plane(side_a).filter(|_| side_a == side_b) else {
        return Ok(None);
    };
    let reach = stripe.dir * stripe.len;
    let (Some(c1), Some(c2)) = (
        run_out(cone.vertex, contacts[0], reach, plane, edge_a, tol),
        run_out(cone.vertex, contacts[1], reach, plane, edge_b, tol),
    ) else {
        return Ok(None);
    };
    Ok(Some([c1, c2]))
}

/// The four-plane end of the lone straight convex stripe `edge` at vertex
/// `vertex_index`, given its pre-pass contacts `contacts` (on `f1`, `f2`) at
/// the vertex section. `None` outside the cell.
#[allow(clippy::too_many_arguments)]
pub(super) fn qualify(
    topo: &Topology,
    vertex_index: usize,
    edge: EdgeId,
    supports: [FaceId; 2],
    contacts: [Point3; 2],
    vertex_faces: &HashMap<usize, Vec<FaceId>>,
    edge_to_faces: &HashMap<usize, Vec<FaceId>>,
    face_polygons: &HashMap<usize, FacePolygon>,
    radius: f64,
    tol: Tolerance,
) -> Result<Option<SplitRunout>, crate::OperationsError> {
    let [f1, f2] = [supports[0].index(), supports[1].index()];
    let Some(cone) = planar_cone(
        topo,
        vertex_index,
        4,
        Sense::Convex,
        vertex_faces,
        edge_to_faces,
        face_polygons,
    )?
    else {
        return Ok(None);
    };
    let vertex = cone.vertex;
    let Some(stripe) = cone.edge_between(f1, f2).filter(|e| e.id == edge.index()) else {
        return Ok(None);
    };
    let (Some((edge_a, pa)), Some((edge_b, pb))) = (
        cone.other_edge(f1, stripe.id),
        cone.other_edge(f2, stripe.id),
    ) else {
        return Ok(None);
    };
    if pa == pb || [pa, pb].iter().any(|p| *p == f1 || *p == f2) {
        return Ok(None);
    }
    let (Some(edge_k), Some(plane_a), Some(plane_b), Some(plane_1)) = (
        cone.edge_between(pa, pb),
        cone.plane(pa),
        cone.plane(pb),
        cone.plane(f1),
    ) else {
        return Ok(None);
    };

    // Each contact meets its own side plane on that side's edge; convexity
    // puts that point inside the other side's half-space, checked anyway.
    let inside =
        |p: Point3, plane: (Vec3, f64)| dot_normal_point(plane.0, p) - plane.1 <= tol.linear;
    let reach = stripe.dir * stripe.len;
    let (Some(c1), Some(c2)) = (
        run_out(vertex, contacts[0], reach, plane_a, edge_a, tol),
        run_out(vertex, contacts[1], reach, plane_b, edge_b, tol),
    ) else {
        return Ok(None);
    };
    if !inside(c1, plane_b) || !inside(c2, plane_a) {
        return Ok(None);
    }

    // The ball's axis, through the vertex section where both pre-pass
    // contacts lie: one radius in from contact 1 along f1's inward normal,
    // and one radius from contact 2.
    let centre = contacts[0] - plane_1.0 * radius;
    if ((contacts[1] - centre).length() - radius).abs() > tol.linear * 100.0 {
        return Ok(None);
    }
    let axis = stripe.dir;
    let radial = |p: Point3| {
        let w = p - centre;
        w - axis * w.dot(axis)
    };

    // The kink: the nearer root where `Ek` enters the cylinder. The vertex
    // is outside it (`qc > 0`), so both roots share a sign.
    let w = radial(vertex);
    let d = edge_k.dir - axis * edge_k.dir.dot(axis);
    let qa = d.dot(d);
    let qb = w.dot(d);
    let qc = w.dot(w) - radius * radius;
    let disc = qb * qb - qa * qc;
    if qa <= tol.angular || qc <= 0.0 || disc <= 0.0 {
        return Ok(None);
    }
    let q = -(qb + qb.signum() * disc.sqrt());
    let mut roots = [q / qa, qc / q];
    roots.compact_sort_by(f64::total_cmp);
    let eps = tol.linear * 100.0;
    let Some(s) = roots.into_iter().find(|s| *s > eps) else {
        return Ok(None);
    };
    if s >= edge_k.len - eps {
        return Ok(None);
    }
    let kink = vertex + edge_k.dir * s;

    // It must lie on the band's own arc, strictly between the contacts.
    let angle = |a: Vec3, b: Vec3| {
        let (Ok(a), Ok(b)) = (a.normalize(), b.normalize()) else {
            return None;
        };
        Some(a.cross(b).length().atan2(a.dot(b)))
    };
    let (Some(whole), Some(first), Some(second)) = (
        angle(radial(c1), radial(c2)),
        angle(radial(c1), radial(kink)),
        angle(radial(kink), radial(c2)),
    ) else {
        return Ok(None);
    };
    if first <= tol.angular || second <= tol.angular || (first + second - whole).abs() > 1e-9 {
        return Ok(None);
    }

    Ok(Some(SplitRunout {
        edge: edge.index(),
        faces: [pa, pb],
        planes: [plane_a, plane_b],
        contacts: [c1, c2],
        kink,
    }))
}
