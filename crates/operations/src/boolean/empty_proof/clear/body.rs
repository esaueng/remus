//! An operand read for the clear-boundary proof.
//!
//! The boundary is taken as the solid's faces, each the part of its stored
//! carrier inside its stored edges drawn onto that carrier, and the slivers
//! between those edges and the carriers. Everything is read relative to a
//! vertex of the part, so the hulls round with the part's size and only the
//! shift itself with its distance from the origin.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::projection::project_point_to_surface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use crate::boolean::separation::{
    PlaneUse, ROUNDING, across, cone_face_reaches_apex, distance_to_carrier, edges_deviation,
    face_deviation, magnitude, plane_junctions,
};
use crate::distance::exact_trim::{
    Budget, FaceContext, Frame, Patch, Piece, edge_pieces, homogeneous, projected, surface_patches,
};

use super::cover::{Rim, cover};
use super::pieces::{Planar, Tree, Work, apart, off_face};

/// Pieces an operand may start with.
const MAX_PIECES: usize = 1 << 14;
/// Rounding of the local coordinates, relative to the operand's extent: far
/// more than the few hundred roundings any of them takes.
const PAD: f64 = 1e-12;
/// How many times farther than either is off their common edge the corner of
/// two carriers may lie: by both over the sine of their angle, so this holds
/// down to 7 degrees. Corners of planes alone are read exactly.
pub(super) const JUNCTION: f64 = 16.0;
/// The most two planes may be turned to run on as one.
const SAME_PLANE: f64 = 1e-8;
/// Directions and points tried to decide a side.
const MAX_DIRECTIONS: usize = 12;
const SPREAD_DIRECTIONS: usize = 96;
const MAX_POINTS: usize = 3;

/// The carriers strips are measured against.
pub(super) struct Carriers<'a> {
    surfaces: Vec<&'a FaceSurface>,
    origin: Point3,
}

impl Carriers<'_> {
    /// No less than the distance from a local point to one point of the
    /// carrier.
    pub(super) fn distance(&self, carrier: usize, local: Point3) -> Option<f64> {
        let surface = *self.surfaces.get(carrier)?;
        let p = self.origin + (local - Point3::new(0.0, 0.0, 0.0));
        let distance = if let FaceSurface::Nurbs(surface) = surface {
            let foot = project_point_to_surface(surface, p, 1e-12).ok()?;
            // Wherever the projection stopped, it is a point of the surface.
            (surface.evaluate(foot.u, foot.v) - p).length()
        } else {
            distance_to_carrier(surface, p)?
        };
        let bound = distance + ROUNDING * magnitude(p);
        bound.is_finite().then_some(bound)
    }
}

/// How far a circle lies from a sphere or torus at most, when it is one of
/// the torus's parallels or meridians; `None` for any other edge.
fn circle_deviation(surface: &FaceSurface, curve: &EdgeCurve) -> Option<f64> {
    let EdgeCurve::Circle(circle) = curve else {
        return None;
    };
    let (c, n, r) = (circle.center(), circle.normal(), circle.radius());
    let bound = match surface {
        FaceSurface::Sphere(sphere) => {
            let d = c - sphere.center();
            let square = d.length_squared() + r * r;
            let swing = 2.0 * r * across(d, n);
            let off = |s: f64| (s.max(0.0).sqrt() - sphere.radius()).abs();
            off(square - swing).max(off(square + swing))
        }
        FaceSurface::Torus(torus) => {
            let k = torus.z_axis().normalize().ok()?;
            let n = n.normalize().ok()?;
            let d = c - torus.center();
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            let height = d.dot(k);
            let radial = d - k * height;
            // Turned square to the axis and centred on it, a parallel.
            let parallel =
                across(d, k) + 2.0 * r * across(n, k) + ((r - major).hypot(height) - minor).abs();
            // Centred on the core circle and turned across it, a meridian.
            let meridian = radial.normalize().map_or(f64::INFINITY, |out| {
                (radial.length() - major).hypot(height)
                    + 2.0 * r * across(n, k.cross(out))
                    + (r - minor).abs()
            });
            let bound = parallel.min(meridian);
            // Anything else is measured piece by piece.
            if bound > 1e-3 * minor {
                return None;
            }
            bound
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Nurbs(_) => return None,
    };
    let scale = ROUNDING * (magnitude(c) + r);
    // Rounding of a square root near zero is that of its square's root; a
    // sphere's circle stays a radius away from it.
    bound.is_finite().then_some(bound + 4.0 * scale)
}

/// The curves a NURBS carrier's patches end on, to find the edges that are
/// such curves: a swept wall's rails and end sections are.
struct Borders {
    /// Each curve both ways round, in order of its first point's `x`.
    curves: Vec<Piece>,
}

/// The most two control points of one curve may lie apart, and how much
/// their weights' ratio may change along it.
const SAME_POINT: f64 = 1e-7;
const SAME_WEIGHT: f64 = 1e-12;

impl Borders {
    fn of(net: &[Patch]) -> Self {
        let mut curves = Vec::new();
        for patch in net {
            let column = |j: usize| patch.iter().map(|row| row[j]).collect::<Piece>();
            let (Some(first), Some(last)) = (patch.first(), patch.last()) else {
                continue;
            };
            for curve in [
                first.clone(),
                last.clone(),
                column(0),
                column(first.len() - 1),
            ] {
                curves.push(curve.iter().rev().copied().collect());
                curves.push(curve);
            }
        }
        curves.compact_sort_by(|a: &Piece, b: &Piece| {
            projected(a[0]).x().total_cmp(&projected(b[0]).x())
        });
        Self { curves }
    }

    /// How far an edge lies from the carrier at most, when each of its
    /// pieces is one of the curves: same degree, weights in one ratio, and
    /// control points close together.
    ///
    /// With equal weights two rational curves differ at each parameter by a
    /// weighted mean of their control points' differences. Weights off by a
    /// share `s` move such a mean by no more than `2 s / (1 - s)` of the
    /// control points' spread.
    fn deviation(&self, pieces: &[Piece]) -> Option<f64> {
        let mut most = 0.0_f64;
        for piece in pieces {
            let first = projected(*piece.first()?);
            let from = self
                .curves
                .partition_point(|c| projected(c[0]).x() < first.x() - SAME_POINT);
            let near = self.curves[from..]
                .iter()
                .take_while(|c| projected(c[0]).x() <= first.x() + SAME_POINT)
                .filter_map(|c| Self::between(piece, c))
                .fold(f64::INFINITY, f64::min);
            if near > SAME_POINT {
                return None;
            }
            most = most.max(near);
        }
        Some(most)
    }

    fn between(a: &Piece, b: &Piece) -> Option<f64> {
        if a.len() != b.len() {
            return None;
        }
        let ratio = b[0][3] / a[0][3];
        let first = projected(a[0]);
        let (mut apart, mut spread) = (0.0_f64, 0.0_f64);
        for (&p, &q) in a.iter().zip(b) {
            let steady = (q[3] / (p[3] * ratio) - 1.0).abs() <= SAME_WEIGHT;
            if !(p[3] > 0.0 && q[3] > 0.0 && steady) {
                return None;
            }
            let (p, q) = (projected(p), projected(q));
            apart = apart.max((p - q).length());
            spread = spread.max((p - first).length());
        }
        let bound = apart + 8.0 * SAME_WEIGHT * spread;
        bound.is_finite().then_some(bound)
    }
}

/// An operand's boundary as pieces.
pub(super) struct Body<'a> {
    pub(super) tree: Tree,
    pub(super) carriers: Carriers<'a>,
    /// Curved faces' patches and the strips along their edges.
    pub(super) curved: Vec<usize>,
    pub(super) planar: Vec<Planar>,
    contexts: Vec<FaceContext>,
    /// The planar faces' edges, each once.
    pub(super) edges: Vec<usize>,
    /// How far the boundary may lie from the pieces: what the entities state,
    /// what the stored numbers are measured to disagree by, with the corners
    /// that makes of their carriers, and the rounding.
    pub(super) slack: f64,
    /// Points of each part of the boundary connected through shared edges.
    components: Vec<Vec<Point3>>,
    /// Directions a side is read along.
    directions: Vec<Vec3>,
    low: [f64; 3],
    high: [f64; 3],
}

impl<'a> Body<'a> {
    /// Read a solid's boundary, or `None` when a part of it has no reading.
    #[allow(clippy::too_many_lines)]
    pub(super) fn read(topo: &'a Topology, solid: SolidId, frame: &Frame) -> Option<Self> {
        let faces = solid_faces(topo, solid).ok()?;
        if faces.is_empty() || faces.len() > MAX_PIECES {
            return None;
        }
        let point = |v: VertexId| Some(frame.local(topo.vertex(v).ok()?.point()));
        let (mut stated, mut measured) = (0.0_f64, 0.0_f64);
        // Each plane at each of its vertices, and the way out of the solid.
        let mut corners = Vec::new();
        let mut outward = Vec::new();
        for v in solid_vertices(topo, solid).ok()? {
            stated = stated.max(topo.vertex(v).ok()?.tolerance());
        }
        let mut pieces: DetHashMap<EdgeId, Vec<Piece>> = DetHashMap::default();
        for e in solid_edges(topo, solid).ok()? {
            let edge = topo.edge(e).ok()?;
            stated = stated.max(edge.tolerance().unwrap_or(0.0));
            let list = edge_pieces(topo, e, frame).ok().flatten()?;
            let first = projected(*list.first()?.first()?);
            let last = projected(*list.last()?.last()?);
            let (start, end) = (point(edge.start())?, point(edge.end())?);
            let ends = |s: Point3, t: Point3| (first - s).length().max((last - t).length());
            measured = measured.max(ends(start, end).min(ends(end, start)));
            pieces.insert(e, list);
        }

        let mut body = Self {
            tree: Tree::default(),
            carriers: Carriers {
                surfaces: Vec::new(),
                origin: frame.origin,
            },
            curved: Vec::new(),
            planar: Vec::new(),
            contexts: Vec::new(),
            edges: Vec::new(),
            slack: 0.0,
            components: Vec::new(),
            directions: Vec::new(),
            low: [f64::INFINITY; 3],
            high: [f64::NEG_INFINITY; 3],
        };
        let mut planar_edges: DetHashMap<EdgeId, Vec<usize>> = DetHashMap::default();
        let mut missed = 0.0_f64;
        for &face in &faces {
            let data = topo.face(face).ok()?;
            let surface = data.surface();
            let edges = face_edges(topo, face).ok()?;
            if let FaceSurface::Plane { normal, d } = surface {
                measured = measured.max(face_deviation(topo, face, surface, &mut corners)?);
                let length = normal.length();
                if !(0.5..=2.0).contains(&length) {
                    return None;
                }
                let sense = if data.is_reversed() { -1.0 } else { 1.0 };
                outward.resize(corners.len(), sense);
                let offset = d - normal.dot(frame.origin - Point3::new(0.0, 0.0, 0.0));
                let mut own = Vec::new();
                for e in edges {
                    if let Some(known) = planar_edges.get(&e) {
                        own.extend(known);
                        continue;
                    }
                    let mut nodes = Vec::new();
                    for piece in pieces.get(&e)? {
                        nodes.push(
                            body.tree
                                .push(vec![piece.clone()], None, 0, &body.carriers)?,
                        );
                    }
                    own.extend(&nodes);
                    body.edges.extend(&nodes);
                    planar_edges.insert(e, nodes);
                }
                let normal = *normal * (1.0 / length);
                body.look_along(normal);
                body.planar.push(Planar {
                    normal,
                    offset: offset / length,
                    edges: own,
                });
                body.contexts
                    .push(FaceContext::read(topo, face, frame).ok()?);
                continue;
            }
            let carrier = body.carriers.surfaces.len();
            body.carriers.surfaces.push(surface);
            let net = match surface {
                FaceSurface::Nurbs(surface) => surface_patches(surface, frame)?,
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => Vec::new(),
            };
            let borders = Borders::of(&net);
            let mut rims = Vec::new();
            for e in edges {
                let list = pieces.get(&e)?;
                let deviation = match surface {
                    FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
                        edges_deviation(topo, &[e], surface, &mut Vec::new())
                    }
                    FaceSurface::Nurbs(_) => borders.deviation(list),
                    FaceSurface::Plane { .. } | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => {
                        circle_deviation(surface, topo.edge(e).ok()?.curve())
                    }
                };
                if let Some(deviation) = deviation {
                    measured = measured.max(deviation);
                } else {
                    for piece in list {
                        let node = body.tree.push(
                            vec![piece.clone()],
                            Some(carrier),
                            0,
                            &body.carriers,
                        )?;
                        body.curved.push(node);
                    }
                }
                rims.push(Rim {
                    pieces: list,
                    deviation,
                });
            }
            let holds_apex = matches!(
                surface,
                FaceSurface::Cone(cone) if cone_face_reaches_apex(topo, face, cone)
            );
            match surface {
                FaceSurface::Cylinder(c) => body.look_along(c.axis()),
                FaceSurface::Cone(c) => body.look_along(c.axis()),
                FaceSurface::Torus(t) => body.look_along(t.z_axis()),
                FaceSurface::Plane { .. } | FaceSurface::Sphere(_) | FaceSurface::Nurbs(_) => {}
            }
            let on_face = |local: Point3| {
                let p = frame.origin + (local - Point3::new(0.0, 0.0, 0.0));
                remus_check::classify::surface_point_in_face(topo, face, p).ok()
            };
            let (patches, near_apex) = if matches!(surface, FaceSurface::Nurbs(_)) {
                (net, 0.0)
            } else {
                cover(surface, &rims, holds_apex, frame, &on_face)?
            };
            missed = missed.max(near_apex);
            for patch in patches {
                let node = body.tree.push(patch, None, 0, &body.carriers)?;
                body.curved.push(node);
            }
            if body.tree.nodes.len() > MAX_PIECES {
                return None;
            }
        }
        let mut extent = 0.0_f64;
        for node in &body.tree.nodes {
            for p in &node.points {
                for (k, x) in p.0.into_iter().enumerate() {
                    body.low[k] = body.low[k].min(x - node.extra);
                    body.high[k] = body.high[k].max(x + node.extra);
                    extent = extent.max(x.abs());
                }
            }
        }
        for surface in &body.carriers.surfaces {
            let origin = match surface {
                FaceSurface::Cylinder(c) => c.origin(),
                FaceSurface::Cone(c) => c.apex(),
                FaceSurface::Sphere(s) => s.center(),
                FaceSurface::Torus(t) => t.center(),
                FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => continue,
            };
            extent = extent.max(magnitude(frame.local(origin)));
        }
        // The planes' own corners lie farther out than any one plane is off
        // the vertex stored for them.
        let mut corners = flat_joints_merged(&corners, &outward, 4.0 * extent);
        let mut corner = 0.0;
        plane_junctions(&mut corners, &mut corner)?;
        let measured = corner.max(JUNCTION * measured);
        body.slack = stated + measured + missed + 4.0 * frame.error + PAD * extent;
        // An empty box would hold no point, and read everything outside it.
        if !body.slack.is_finite() || (0..3).any(|k| body.low[k] > body.high[k]) {
            return None;
        }
        body.components = components(topo, &faces, &point)?;
        Some(body)
    }

    fn look_along(&mut self, n: Vec3) {
        let seen = |d: &Vec3| d.dot(n).abs() > 1.0 - 1e-9;
        if self.directions.len() < MAX_DIRECTIONS && !self.directions.iter().any(seen) {
            self.directions.push(n);
        }
    }

    /// Whether every part of this boundary lies strictly inside `other`
    /// (`Some(true)`) or every part outside it, given boundaries proven
    /// apart; `None` when they lie on both sides or a side is undecided.
    pub(super) fn side_of(
        &self,
        other: &mut Self,
        margin: f64,
        work: &mut Work<'_>,
        trims: &mut Budget,
    ) -> Option<bool> {
        let mut side = None;
        for points in &self.components {
            let here = points
                .iter()
                .find_map(|&p| other.beyond(p, margin).then_some(false))
                .or_else(|| {
                    points
                        .iter()
                        .take(MAX_POINTS)
                        .find_map(|&p| other.holds(p, &self.directions, margin, work, trims))
                })?;
            if side.is_some_and(|s| s != here) {
                return None;
            }
            side = Some(here);
        }
        side
    }

    /// Whether `p` lies outside the box of the boundary by more than
    /// `margin`.
    fn beyond(&self, p: Point3, margin: f64) -> bool {
        (0..3).any(|k| p.0[k] < self.low[k] - margin || p.0[k] > self.high[k] + margin)
    }

    /// Whether the solid holds `p`, by the parity of the boundary's
    /// crossings with a segment from `p` to a point outside its box; `None`
    /// when no direction settles it, `toward` among those tried. A segment
    /// counts only when it is proven clear of every curved face, strip and
    /// planar edge, and of every planar face but those it crosses at a point
    /// decided on the face.
    pub(super) fn holds(
        &mut self,
        p: Point3,
        toward: &[Vec3],
        margin: f64,
        work: &mut Work<'_>,
        trims: &mut Budget,
    ) -> Option<bool> {
        let size = (0..3)
            .map(|k| (self.high[k] - self.low[k]) + (p.0[k] - self.low[k]).abs())
            .fold(0.0, f64::max);
        let mut directions = self.directions.clone();
        directions.extend(toward);
        directions.extend([
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ]);
        directions.extend(spread());
        for direction in directions {
            for sense in [1.0, -1.0] {
                let end = p + direction * (sense * (4.0 * size + 8.0 * margin));
                if !self.beyond(end, margin) {
                    continue;
                }
                if let Some(crossings) = self.crossings([p, end], margin, work, trims) {
                    return Some(crossings % 2 == 1);
                }
            }
        }
        None
    }

    /// How often the segment crosses the boundary; `None` when undecided.
    fn crossings(
        &mut self,
        [p, end]: [Point3; 2],
        margin: f64,
        work: &mut Work<'_>,
        trims: &mut Budget,
    ) -> Option<usize> {
        let mut segment = Tree::default();
        let piece = vec![vec![homogeneous(p, 1.0), homogeneous(end, 1.0)]];
        let root = segment.push(piece, None, 0, &self.carriers)?;
        let carriers = [&self.carriers, &self.carriers];
        for &node in &self.curved {
            let trees = [&mut segment, &mut self.tree];
            if !apart(trees, [root, node], carriers, margin, work) {
                return None;
            }
        }
        let mut count = 0;
        for (face, context) in self.planar.iter().zip(&self.contexts) {
            let (from, to) = (face.signed(p), face.signed(end));
            let ends_near = [(from, p), (to, end)]
                .into_iter()
                .find(|(h, _)| h.abs() <= margin);
            if ends_near.is_none() && (from > 0.0) == (to > 0.0) {
                continue;
            }
            // The segment widened by the margin is convex, so it meets the
            // plane in one region. Clear of the face's edges, that region
            // lies wholly on the face or wholly off it.
            for &edge in &face.edges {
                let trees = [&mut segment, &mut self.tree];
                if !apart(trees, [root, edge], carriers, margin, work) {
                    return None;
                }
            }
            let q = ends_near.map_or_else(|| p + (end - p) * (from / (from - to)), |(_, q)| q);
            let q = q - face.normal * face.signed(q);
            if context.contains_exactly(q, trims).ok()?? {
                // A segment that ends on the face crosses it or does not.
                if ends_near.is_some() {
                    return None;
                }
                count += 1;
            }
        }
        Some(count)
    }
}

/// The planes at each vertex, those that run on as one through it read as
/// one, as a swept wall does from a straight run into a bend.
///
/// Turned by no more than [`SAME_PLANE`], and facing out of the solid the
/// same way, such planes make no corner: where exactly they cross is rounding,
/// but wherever it is, either lies off the other by no more than their
/// distances at the vertex and the turn over the solid's `reach`. Facing
/// opposite ways they are the sides of a blade, whose edge may lie anywhere.
pub(super) fn flat_joints_merged(
    corners: &[PlaneUse],
    outward: &[f64],
    reach: f64,
) -> Vec<PlaneUse> {
    let mut kept: Vec<PlaneUse> = Vec::with_capacity(corners.len());
    let mut at: DetHashMap<VertexId, Vec<(usize, Vec3)>> = DetHashMap::default();
    for (&(vertex, normal, off), &sense) in corners.iter().zip(outward) {
        let out = normal * sense;
        let known = at.entry(vertex).or_default();
        let turn = |n: Vec3| n.cross(out).length() + 128.0 * f64::EPSILON;
        let along = known
            .iter()
            .find(|&&(_, n)| n != out && n.dot(out) > 0.0 && turn(n) <= SAME_PLANE);
        if let Some(&(i, n)) = along {
            let first = kept[i].1;
            kept.push((vertex, first, off + turn(n) * reach));
        } else {
            known.push((kept.len(), out));
            kept.push((vertex, normal, off));
        }
    }
    kept
}

/// Whether every piece `body` has among `pieces` is proven clear of the
/// planar faces of `other`.
pub(super) fn off_planar_faces(
    body: &mut Body<'_>,
    pieces: &[usize],
    other: &mut Body<'_>,
    margin: f64,
    work: &mut Work<'_>,
    trims: &mut Budget,
) -> bool {
    for (face, context) in other.planar.iter().zip(&other.contexts) {
        let mut on_face = |q: Point3| context.contains_exactly(q, trims).ok().flatten();
        for &piece in pieces {
            if !off_face(
                [&mut body.tree, &mut other.tree],
                piece,
                face,
                [&body.carriers, &other.carriers],
                margin,
                work,
                &mut on_face,
            ) {
                return false;
            }
        }
    }
    true
}

/// Directions spread evenly over a half sphere: points a golden angle apart
/// on parallels of equal area.
fn spread() -> impl Iterator<Item = Vec3> {
    #[allow(clippy::cast_precision_loss)]
    (0..SPREAD_DIRECTIONS).map(|i| {
        let z = (i as f64 + 0.5) / SPREAD_DIRECTIONS as f64;
        let radius = (1.0 - z * z).sqrt();
        let (sin, cos) = (2.399_963_229_728_653 * i as f64).sin_cos();
        Vec3::new(radius * cos, radius * sin, z)
    })
}

/// The vertices of each set of faces connected through shared edges.
fn components(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    point: &dyn Fn(VertexId) -> Option<Point3>,
) -> Option<Vec<Vec<Point3>>> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut first: DetHashMap<EdgeId, usize> = DetHashMap::default();
    for (i, &face) in faces.iter().enumerate() {
        for e in face_edges(topo, face).ok()? {
            let j = *first.entry(e).or_insert(i);
            let (a, b) = (root(&mut parent, i), root(&mut parent, j));
            parent[a.max(b)] = a.min(b);
        }
    }
    let mut points: Vec<Vec<Point3>> = vec![Vec::new(); faces.len()];
    for (i, &face) in faces.iter().enumerate() {
        let set = root(&mut parent, i);
        for e in face_edges(topo, face).ok()? {
            points[set].push(point(topo.edge(e).ok()?.start())?);
        }
    }
    let out: Vec<Vec<Point3>> = (0..faces.len())
        .filter(|&i| parent[i] == i)
        .map(|i| std::mem::take(&mut points[i]))
        .collect();
    out.iter().all(|set| !set.is_empty()).then_some(out)
}
