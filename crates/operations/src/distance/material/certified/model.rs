//! A solid's boundary as pieces: trimmed faces, edges and vertices.

use super::off::{self, Side};
use super::shape::{Axis, Carrier, Curve, Kids, NONE, Piece, State, Surface, Vec2};
use super::trim::{Boundary, Kind, Trim, parameters};
use crate::OperationsError;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::decompose::surface_to_bezier_patches;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_faces;
use remus_topology::face::Face;
use remus_topology::solid::SolidId;
use std::collections::hash_map::Entry;
use std::f64::consts::{FRAC_PI_2, PI};

/// The farthest an edge may stand off its carriers, or a vertex off its
/// edge's end: the linear tolerance. What it does is charged to the bound.
const STRAY: f64 = 1e-7;

/// Faces, edges and spans past which the pair is left alone.
const MAX_PIECES: usize = 20_000;

/// A piece of a model by kind and index.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Id {
    Face(usize),
    Edge(usize),
    Vertex(usize),
}

pub(super) struct FaceTrim {
    pub(super) trim: Trim,
    pub(super) reversed: bool,
}

#[derive(Default)]
pub(super) struct Model {
    pub(super) faces: Vec<Piece>,
    pub(super) trims: Vec<FaceTrim>,
    pub(super) edges: Vec<Piece>,
    pub(super) vertices: Vec<Piece>,
    /// The stored vertices that end an edge's curve to rounding.
    pub(super) stored: Vec<Vec3>,
    /// One boundary point of each connected part of the boundary.
    pub(super) parts: Vec<Vec3>,
    /// The most any edge or vertex stands off what it should lie on.
    pub(super) stray: f64,
    /// A bound of every number behind a point of the boundary.
    pub(super) size: f64,
    /// Rulings drawn on a face that winds round its carrier with no seam
    /// across it, by edge: the face each is on.
    rulings: DetHashMap<usize, usize>,
}

impl Model {
    /// A lone point.
    pub(super) fn point(p: Vec3) -> Self {
        Self {
            vertices: vec![Piece::vertex(p, true)],
            stored: vec![p],
            size: p.length(),
            ..Self::default()
        }
    }

    pub(super) fn piece(&self, id: Id) -> &Piece {
        match id {
            Id::Face(i) => &self.faces[i],
            Id::Edge(i) => &self.edges[i],
            Id::Vertex(i) => &self.vertices[i],
        }
    }

    pub(super) fn ids(&self) -> impl Iterator<Item = Id> + '_ {
        (0..self.vertices.len())
            .map(Id::Vertex)
            .chain((0..self.edges.len()).map(Id::Edge))
            .chain((0..self.faces.len()).map(Id::Face))
    }

    /// The certified children of a cell; `NONE` for one off the trim.
    pub(super) fn split(&mut self, id: Id, node: u32) -> [u32; 2] {
        let i = match id {
            Id::Vertex(_) => return [node, NONE],
            Id::Edge(i) => {
                let kids = self.edges[i].split_curve(node);
                return kids.map(|kid| if self.off(i, kid) { NONE } else { kid });
            }
            Id::Face(i) => i,
        };
        let piece = &mut self.faces[i];
        if let Kids::Split(kids) = piece.nodes[node as usize].kids {
            return kids;
        }
        let (axis, boxes) = piece.halves(node);
        let parent = &piece.nodes[node as usize];
        let state = parent.state;
        let nets = parent
            .net
            .as_ref()
            .map(|net| net.halve(axis == 0).map(|n| Some(Box::new(n))));
        let nets = nets.unwrap_or([None, None]);
        let mut kids = [NONE; 2];
        for ((slot, (lo, hi)), net) in kids.iter_mut().zip(boxes).zip(nets) {
            let state = if state == State::Inside {
                State::Inside
            } else if let Carrier::Surface(surface) = &piece.carrier {
                match self.trims[i].trim.holds(surface, &mut self.edges, (lo, hi)) {
                    Some(true) => State::Inside,
                    Some(false) => continue,
                    None => State::Maybe,
                }
            } else {
                State::Maybe
            };
            *slot = piece.push(lo, hi, state, net);
        }
        piece.nodes[node as usize].kids = Kids::Split(kids);
        kids
    }

    /// Whether the piece is a drawn ruling, which only planes need.
    pub(super) fn drawn(&self, id: Id) -> bool {
        matches!(id, Id::Edge(i) if self.rulings.contains_key(&i))
    }

    /// Whether a cell of a drawn ruling is proven off its face.
    fn off(&mut self, edge: usize, node: u32) -> bool {
        let Some(&face) = self.rulings.get(&edge) else {
            return false;
        };
        let Carrier::Surface(surface) = &self.faces[face].carrier else {
            return false;
        };
        if node == NONE {
            return false;
        }
        let n = &self.edges[edge].nodes[node as usize];
        let at = [n.lo[0], n.hi[0]].map(|t| parameters(surface, self.edges[edge].jet([t, 0.0]).p));
        let (lo, hi) = ([-PI, at[0][1].min(at[1][1])], [-PI, at[0][1].max(at[1][1])]);
        self.trims[face]
            .trim
            .holds(surface, &mut self.edges, (lo, hi))
            == Some(false)
    }

    /// Whether the piece's point at `at` is proven to be on the boundary.
    pub(super) fn holds(&mut self, id: Id, at: Vec2) -> bool {
        if !self.piece(id).proven {
            return false;
        }
        let (i, at) = match id {
            Id::Face(i) => (i, at),
            Id::Vertex(_) => return true,
            Id::Edge(e) => {
                let Some(&face) = self.rulings.get(&e) else {
                    return true;
                };
                let Carrier::Surface(surface) = &self.faces[face].carrier else {
                    return false;
                };
                (face, parameters(surface, self.edges[e].jet(at).p))
            }
        };
        let Carrier::Surface(surface) = &self.faces[i].carrier else {
            return false;
        };
        if matches!(surface, Surface::Nurbs(_)) {
            return self.trims[i].trim.kind == Kind::Whole;
        }
        // The point's own chart place: `at` may lie past a pole or an apex.
        let p = surface.jet(at[0], at[1]).p;
        let own = parameters(surface, p);
        let round = 64.0 * f64::EPSILON * (surface.size() + p.length());
        (surface.jet(own[0], own[1]).p - p).length() <= round
            && self.trims[i].trim.contains(surface, &mut self.edges, own) == Some(true)
    }

    pub(super) fn read(
        topo: &Topology,
        solid: SolidId,
        origin: Point3,
    ) -> Result<Option<Self>, OperationsError> {
        let mut model = Self::default();
        let ids = solid_faces(topo, solid)?;
        let mut edges: DetHashMap<EdgeId, usize> = DetHashMap::default();
        // Connected parts of the boundary, joined through shared vertices.
        let mut roots: Vec<usize> = (0..ids.len()).collect();
        let mut owners = DetHashMap::default();
        // How often each edge is run one way more than the other.
        let mut turns: DetHashMap<EdgeId, i32> = DetHashMap::default();
        for (f, &id) in ids.iter().enumerate() {
            let face = topo.face(id)?;
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wire)?.edges() {
                    let edge = topo.edge(oe.edge())?;
                    let way = if oe.is_forward() == face.is_reversed() {
                        -1
                    } else {
                        1
                    };
                    *turns.entry(oe.edge()).or_insert(0) += way;
                    for vertex in [edge.start(), edge.end()] {
                        let owner = *owners.entry(vertex).or_insert(f);
                        let (a, b) = (find(&mut roots, owner), find(&mut roots, f));
                        roots[a] = b;
                    }
                    if let Entry::Vacant(slot) = edges.entry(oe.edge()) {
                        let Some(piece) = model.read_edge(topo, oe.edge(), origin)? else {
                            return Ok(None);
                        };
                        slot.insert(model.edges.len());
                        model.edges.push(piece);
                    }
                }
            }
            if model.edges.len() > MAX_PIECES {
                return Ok(None);
            }
        }
        // An open boundary holds no material.
        if turns
            .iter()
            .any(|(id, &n)| n != 0 && model.edges[edges[id]].dims == 1)
        {
            return Ok(None);
        }
        for (f, &id) in ids.iter().enumerate() {
            let face = topo.face(id)?;
            let Some(first) = topo.wire(face.outer_wire())?.edges().first().copied() else {
                return Ok(None);
            };
            let corner = topo.vertex(topo.edge(first.edge())?.start())?.point();
            if find(&mut roots, f) == f {
                model.parts.push(corner - origin);
            }
            if model
                .read_face(topo, face, origin, corner, &edges)?
                .is_none()
            {
                return Ok(None);
            }
        }
        model.size = model
            .faces
            .iter()
            .chain(&model.edges)
            .map(|p| match &p.carrier {
                Carrier::Surface(s) => s.size(),
                Carrier::Curve(c) => c.size(),
            })
            .fold(0.0, f64::max);
        Ok((model.size.is_finite() && model.stray <= STRAY).then_some(model))
    }

    fn read_edge(
        &mut self,
        topo: &Topology,
        id: EdgeId,
        origin: Point3,
    ) -> Result<Option<Piece>, OperationsError> {
        let edge = topo.edge(id)?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(None);
        };
        let Some(curve) = Curve::read(edge.curve(), origin, start, end) else {
            return Ok(None);
        };
        for (t, vertex) in [(t0, start), (t1, end)] {
            let p = curve.jet(t).p;
            let off = (p - (vertex - origin)).length();
            self.stray = self.stray.max(off);
            if off <= 16.0 * f64::EPSILON * curve.size() {
                self.stored.push(vertex - origin);
            }
            self.corner(p, true);
        }
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        if let Curve::Nurbs(c) = &curve {
            for t in breaks(c.knots(), c.degree()) {
                if t > lo && t < hi {
                    let p = curve.jet(t).p;
                    self.corner(p, true);
                }
            }
        }
        Ok(Piece::curve(curve, lo, hi))
    }

    /// Add a vertex once.
    fn corner(&mut self, p: Vec3, proven: bool) {
        let same = |piece: &Piece| {
            piece.proven == proven && piece.nodes.first().is_some_and(|n| n.span.c == p)
        };
        if !self.vertices.iter().rev().take(16).any(same) {
            self.vertices.push(Piece::vertex(p, proven));
        }
    }

    #[allow(clippy::too_many_lines)]
    fn read_face(
        &mut self,
        topo: &Topology,
        face: &Face,
        origin: Point3,
        corner: Point3,
        edges: &DetHashMap<EdgeId, usize>,
    ) -> Result<Option<()>, OperationsError> {
        let Some(surface) = Surface::read(face.surface(), origin, corner) else {
            return Ok(None);
        };
        let mut uses: Vec<(EdgeId, bool)> = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            uses.extend(
                topo.wire(wire)?
                    .edges()
                    .iter()
                    .map(|oe| (oe.edge(), oe.is_forward())),
            );
        }
        if let Surface::Nurbs(s) = &surface {
            return Ok(self.read_nurbs(s, face, &uses, edges));
        }
        let mut trim = Trim::new(Kind::Whole, 16.0 * f64::EPSILON * surface.size());
        for &(id, forward) in &uses {
            let index = edges[&id];
            let piece = &self.edges[index];
            // A pole or an apex written as an edge bounds nothing.
            if piece.dims == 0 {
                continue;
            }
            if let Carrier::Curve(curve) = &piece.carrier {
                let off = off::surface(&surface, curve, piece.lo[0], piece.hi[0], STRAY);
                self.stray = self.stray.max(off);
            }
            // Used both ways: a seam.
            if uses
                .iter()
                .any(|&(other, way)| other == id && way != forward)
            {
                continue;
            }
            let edge = topo.edge(id)?;
            let (t0, t1) = edge.strict_domain().unwrap_or((0.0, 1.0));
            let mut ends = [edge.start(), edge.end()];
            if t1 < t0 {
                ends.swap(0, 1);
            }
            trim.boundary.push(Boundary {
                edge: index,
                up: (t1 > t0) == forward,
                ends: [
                    topo.vertex(ends[0])?.point() - origin,
                    topo.vertex(ends[1])?.point() - origin,
                ],
            });
        }
        if self.stray > STRAY {
            return Ok(None);
        }
        if !trim.boundary.is_empty() {
            trim.kind = match surface {
                Surface::Sphere { .. } | Surface::Torus { .. } => {
                    // Read with the sided rule first, then keep it only if
                    // the edges agree with it.
                    trim.kind = Kind::Sided;
                    if trim.consistent(&surface, &mut self.edges) {
                        Kind::Sided
                    } else {
                        Kind::Superset
                    }
                }
                Surface::Plane { .. }
                | Surface::Cylinder { .. }
                | Surface::Cone { .. }
                | Surface::Nurbs(_) => Kind::Parity,
            };
        }
        let whole = trim.boundary.is_empty();
        // Seams that leave a torus open along a circle are not its boundary.
        if whole && matches!(surface, Surface::Torus { .. }) && !unrolls(topo, &uses)? {
            return Ok(None);
        }
        let (lo, hi) = match &surface {
            Surface::Sphere { .. } => ([-PI, -FRAC_PI_2], [PI, FRAC_PI_2]),
            // The tube ends where it reaches its axis.
            Surface::Torus { big, small, .. } if big < small => {
                let end = (-big / small).acos();
                ([-PI, -end], [PI, end])
            }
            Surface::Torus { .. } => ([-PI, -PI], [PI, PI]),
            // Nothing bounds an endless carrier.
            _ if whole => return Ok(None),
            Surface::Plane { .. } => {
                let mut ranges = [(0.0, 0.0); 2];
                for (axis, range) in ranges.iter_mut().enumerate() {
                    let Some(found) = trim.extent(&surface, &mut self.edges, axis) else {
                        return Ok(None);
                    };
                    *range = found;
                }
                ([ranges[0].0, ranges[1].0], [ranges[0].1, ranges[1].1])
            }
            Surface::Cylinder { .. } | Surface::Cone { .. } | Surface::Nurbs(_) => {
                let Some((mut lo, hi)) = trim.extent(&surface, &mut self.edges, 1) else {
                    return Ok(None);
                };
                if matches!(surface, Surface::Cone { .. })
                    && (lo <= 0.0
                        || trim.contains(&surface, &mut self.edges, [0.3, 0.5 * lo]) != Some(false))
                {
                    lo = 0.0;
                }
                ([-PI, lo], [PI, hi])
            }
        };
        // Points without a tangent plane are strata of their own.
        match &surface {
            Surface::Cone { frame, .. } if lo[1] <= 0.0 => {
                let on = trim.contains(&surface, &mut self.edges, [0.3, 0.0]) == Some(true);
                self.corner(frame.o, on);
            }
            Surface::Torus { frame, big, small } if big <= small => {
                let z = ((small - big) * (small + big)).sqrt();
                self.corner(frame.o + frame.z * z, false);
                self.corner(frame.o - frame.z * z, false);
            }
            Surface::Plane { .. }
            | Surface::Cylinder { .. }
            | Surface::Cone { .. }
            | Surface::Sphere { .. }
            | Surface::Torus { .. }
            | Surface::Nurbs(_) => {}
        }
        let Some(mut piece) = Piece::surface(surface, lo, hi) else {
            return Ok(None);
        };
        if !whole {
            for node in &mut piece.nodes {
                node.state = State::Maybe;
            }
        }
        piece.proven = trim.kind != Kind::Superset;
        // A plane may cut a cylinder or cone in one closed curve. It crosses
        // the seam, or a ruling drawn where the chart is cut.
        if matches!(
            piece.carrier,
            Carrier::Surface(Surface::Cylinder { .. } | Surface::Cone { .. })
        ) && !self.seamed(topo, &uses, edges, &piece, hi[1] - lo[1])?
        {
            let ends = [lo[1], hi[1]].map(|v| piece.jet([-PI, v]).p);
            if let Some(ruling) = Piece::curve(Curve::Line(ends[0], ends[1]), 0.0, 1.0) {
                self.rulings.insert(self.edges.len(), self.faces.len());
                self.edges.push(ruling);
            }
        }
        self.faces.push(piece);
        self.trims.push(FaceTrim {
            trim,
            reversed: face.is_reversed(),
        });
        Ok(Some(()))
    }

    /// Whether one straight seam runs along the whole face.
    fn seamed(
        &self,
        topo: &Topology,
        uses: &[(EdgeId, bool)],
        edges: &DetHashMap<EdgeId, usize>,
        face: &Piece,
        height: f64,
    ) -> Result<bool, OperationsError> {
        let Carrier::Surface(surface) = &face.carrier else {
            return Ok(false);
        };
        for &(id, forward) in uses {
            let edge = &self.edges[edges[&id]];
            if forward
                && edge.dims == 1
                && matches!(
                    topo.edge(id)?.curve(),
                    remus_topology::edge::EdgeCurve::Line
                )
                && uses.contains(&(id, false))
            {
                let [p, q] = [0.0, 1.0].map(|t| parameters(surface, edge.jet([t, 0.0]).p)[1]);
                if (p - q).abs() >= height * (1.0 - 1e-6) - 2.0 * STRAY {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    fn read_nurbs(
        &mut self,
        s: &NurbsSurface,
        face: &Face,
        uses: &[(EdgeId, bool)],
        edges: &DetHashMap<EdgeId, usize>,
    ) -> Option<()> {
        let sides = sides(s)?;
        let seams = self.covers(&sides, uses, edges);
        let whole = seams.is_some();
        let mut piece = Piece::surface(Surface::Nurbs(Box::new(s.clone())), start(s), end(s))?;
        // Where the surface is only continuous, its crease is an edge.
        let (us, vs) = (
            breaks(s.knots_u(), s.degree_u()),
            breaks(s.knots_v(), s.degree_v()),
        );
        let mut creases: Vec<NurbsCurve> = Vec::new();
        if !us.is_empty() || !vs.is_empty() {
            for patch in surface_to_bezier_patches(s).ok()? {
                let sides = self::sides(&patch.surface)?;
                #[allow(clippy::float_cmp)] // The same stored knots.
                {
                    if us.contains(&patch.u_range.0) {
                        creases.push(sides[0].clone());
                    }
                    if vs.contains(&patch.v_range.0) {
                        creases.push(sides[2].clone());
                    }
                }
            }
        }
        if !whole {
            for node in &mut piece.nodes {
                node.state = State::Maybe;
            }
        }
        creases.extend(seams.unwrap_or_else(|| sides.to_vec()));
        for c in creases {
            let curve = Curve::Nurbs(Box::new(c.clone()));
            let (lo, hi) = c.domain();
            for t in [lo, hi].into_iter().chain(breaks(c.knots(), c.degree())) {
                self.corner(curve.jet(t).p, whole);
            }
            let mut crease = Piece::curve(curve, lo, hi)?;
            crease.proven = whole;
            self.edges.push(crease);
        }
        piece.proven = whole;
        self.faces.push(piece);
        self.trims.push(FaceTrim {
            trim: Trim::new(if whole { Kind::Whole } else { Kind::Superset }, 0.0),
            reversed: face.is_reversed(),
        });
        Some(())
    }

    /// Whether the face's edges run round the whole natural boundary of its
    /// patch and nowhere else: every edge along sides, and every side under
    /// edges, collapsed to a point, or the same curve as the opposite side.
    /// Edges and sides are compared over their whole length ([`off`]), never
    /// at samples. Answers with the sides under no edge.
    fn covers(
        &mut self,
        sides: &[NurbsCurve; 4],
        uses: &[(EdgeId, bool)],
        edges: &DetHashMap<EdgeId, usize>,
    ) -> Option<Vec<NurbsCurve>> {
        let carriers: Vec<Side> = sides.iter().map(Side::new).collect::<Option<_>>()?;
        let corners: Vec<Vec3> = [0, 1]
            .iter()
            .flat_map(|&i| [carriers[i].lo, carriers[i].hi].map(|t| carriers[i].curve.jet(t).p))
            .collect();
        let mut seen: Vec<EdgeId> = Vec::new();
        let mut own: Vec<Stretch> = Vec::new();
        for &(id, _) in uses {
            let piece = &self.edges[edges[&id]];
            let Carrier::Curve(curve) = &piece.carrier else {
                return None;
            };
            if piece.dims == 1 && !seen.contains(&id) {
                seen.push(id);
                own.extend(at_corners(curve, piece.lo[0], piece.hi[0], &corners));
            }
        }
        let hulls: Vec<Hull> = carriers
            .iter()
            .map(|side| hull(&side.curve, side.lo, side.hi))
            .collect();
        let mut worst = 0.0_f64;
        // The stretches of each side an edge runs along.
        let mut under: [Vec<(f64, f64)>; 4] = Default::default();
        for (curve, lo, hi) in &own {
            let mut found = false;
            for ((side, hull), under) in carriers.iter().zip(&hulls).zip(&mut under) {
                if let Some((from, to, off)) = along(curve, (*lo, *hi), side, hull) {
                    found = true;
                    worst = worst.max(off);
                    under.push((from.min(to), from.max(to)));
                }
            }
            if !found {
                return None;
            }
        }
        let mut seams = Vec::new();
        for (i, (side, under)) in carriers.iter().zip(&mut under).enumerate() {
            under.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
            // What no edge runs along must be as good as a point.
            let (mut at, mut off) = (side.lo, 0.0_f64);
            for (from, to) in under.iter().copied().chain([(side.hi, side.hi)]) {
                if from > at {
                    off = off.max(side.reach(at, from, side.curve.jet(at).p));
                }
                at = at.max(to);
            }
            let open = off > STRAY;
            if open {
                // No edge, so the patch must close here: on its opposite
                // side. That is a stratum of the face.
                off = side.apart(&carriers[i ^ 1]);
                if off > STRAY {
                    return None;
                }
            }
            if open || under.is_empty() {
                seams.push(sides[i].clone());
            }
            worst = worst.max(off);
        }
        self.stray = self.stray.max(worst);
        Some(seams)
    }
}

/// A curve between two of its parameters.
type Stretch = (Curve, f64, f64);

/// A curve cut where it passes a corner of the patch.
fn at_corners(curve: &Curve, lo: f64, hi: f64, corners: &[Vec3]) -> Vec<Stretch> {
    let ends = [curve.jet(lo).p, curve.jet(hi).p];
    let mut cuts = vec![lo];
    for &corner in corners {
        if ends.iter().any(|&p| (p - corner).length() <= STRAY) {
            continue;
        }
        let (off, t) = nearest((curve, lo, hi), corner, 0.5);
        if off <= STRAY && t > lo && t < hi {
            cuts.push(t);
        }
    }
    cuts.push(hi);
    cuts.compact_sort_by(f64::total_cmp);
    cuts.windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| (curve.clone(), w[0], w[1]))
        .collect()
}

/// The parameters of a side between which a curve runs along it over its
/// whole length, and how far off.
fn along(curve: &Curve, (lo, hi): (f64, f64), side: &Side, hull: &Hull) -> Option<(f64, f64, f64)> {
    let whole = (side.lo, side.hi);
    let near = |p: Vec3, guess: f64| {
        let clear = (0..3).any(|k| p.0[k] < hull.0.0[k] - STRAY || p.0[k] > hull.1.0[k] + STRAY);
        if clear {
            return None;
        }
        let (off, t) = nearest((&side.curve, whole.0, whole.1), p, guess);
        (off <= STRAY).then_some(t)
    };
    let mid = curve.jet(lo.midpoint(hi)).p;
    // Only a hint of which way round a closed side the curve runs.
    let middle = near(mid, 0.5);
    let (p, q) = (curve.jet(lo).p, curve.jet(hi).p);
    // An end of the side may be its other end too.
    let places = |p: Vec3, guess: f64| -> Option<Vec<f64>> {
        let mut out = Vec::new();
        for t in [whole.0, whole.1] {
            if (side.curve.jet(t).p - p).length() <= STRAY {
                out.push(t);
            }
        }
        if out.is_empty() {
            out.push(near(p, guess)?);
        }
        Some(out)
    };
    let (starts, ends) = (places(p, 0.0)?, places(q, 1.0)?);
    let mut best: Option<(f64, f64, f64)> = None;
    for &from in &starts {
        for &to in &ends {
            #[allow(clippy::float_cmp)] // One place of the side.
            if from != to && middle.is_some_and(|m| m < from.min(to) || m > from.max(to)) {
                continue;
            }
            let off = side.follows(
                curve,
                (lo, hi),
                (from, to),
                &|p, a, b| nearest((&side.curve, a, b), p, 0.5),
                STRAY,
            );
            if off <= STRAY && best.is_none_or(|b| off < b.2) {
                best = Some((from, to, off));
            }
        }
    }
    best
}

/// Least and greatest coordinates of a curve.
type Hull = (Vec3, Vec3);

fn hull(curve: &Curve, lo: f64, hi: f64) -> Hull {
    let mut out = (
        Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    if let Some(piece) = Piece::curve(curve.clone(), lo, hi) {
        for &root in &piece.roots {
            let span = &piece.nodes[root as usize].span;
            let r = span.reach();
            let r = Vec3::new(r, r, r);
            let (low, high) = (span.c - r, span.c + r);
            out = (
                Vec3::new(
                    out.0.x().min(low.x()),
                    out.0.y().min(low.y()),
                    out.0.z().min(low.z()),
                ),
                Vec3::new(
                    out.1.x().max(high.x()),
                    out.1.y().max(high.y()),
                    out.1.z().max(high.z()),
                ),
            );
        }
    }
    out
}

fn find(roots: &mut [usize], mut i: usize) -> usize {
    while roots[i] != i {
        roots[i] = roots[roots[i]];
        i = roots[i];
    }
    i
}

fn start(s: &NurbsSurface) -> Vec2 {
    [s.domain_u().0, s.domain_v().0]
}

fn end(s: &NurbsSurface) -> Vec2 {
    [s.domain_u().1, s.domain_v().1]
}

/// Interior knots at which a spline of this degree may be only continuous.
#[allow(clippy::float_cmp)] // Equal stored knots.
fn breaks(knots: &[f64], degree: usize) -> Vec<f64> {
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let mut i = 0;
    while i < knots.len() {
        let count = knots[i..].iter().take_while(|&&k| k == knots[i]).count();
        if knots[i] > first && knots[i] < last && count >= degree {
            out.push(knots[i]);
        }
        i += count;
    }
    out
}

/// The four sides of a clamped patch: `u` least and greatest, `v` least and
/// greatest.
fn sides(s: &NurbsSurface) -> Option<[NurbsCurve; 4]> {
    let (points, weights) = (s.control_points(), s.weights());
    let clamped = |knots: &[f64], degree: usize| {
        let n = knots.len();
        #[allow(clippy::float_cmp)] // Equal stored knots.
        let same = |a: f64, b: f64| a == b;
        n > 2 * degree + 1
            && same(knots[0], knots[degree])
            && same(knots[n - 1], knots[n - 1 - degree])
    };
    if !clamped(s.knots_u(), s.degree_u()) || !clamped(s.knots_v(), s.degree_v()) {
        return None;
    }
    let (rows, cols) = (points.len(), points.first()?.len());
    let across = |i: usize| {
        NurbsCurve::new(
            s.degree_v(),
            s.knots_v().to_vec(),
            points[i].clone(),
            weights[i].clone(),
        )
        .ok()
    };
    let along = |j: usize| {
        NurbsCurve::new(
            s.degree_u(),
            s.knots_u().to_vec(),
            points.iter().map(|row| row[j]).collect(),
            weights.iter().map(|row| row[j]).collect(),
        )
        .ok()
    };
    Some([across(0)?, across(rows - 1)?, along(0)?, along(cols - 1)?])
}

/// The distance from `p` to a point of the curve between two parameters
/// found by local descent, and that point's parameter. The distance bounds
/// the least one from above.
fn nearest((c, lo, hi): (&Curve, f64, f64), p: Vec3, guess: f64) -> (f64, f64) {
    let away = |t: f64| (c.jet(t).p - p).length();
    // Most curves that coincide share their parameters, either way round.
    let mut best = (f64::INFINITY, lo);
    for f in [guess, 1.0 - guess] {
        let t = lo + (hi - lo) * f;
        let found = settle(c, (lo, hi), p, (away(t), t));
        if found.0 < best.0 {
            best = found;
        }
        if best.0 <= 1e-3 * STRAY {
            return best;
        }
    }
    // Every span has its own pace, however uneven the knots are.
    let mut stops = vec![lo];
    if let Curve::Nurbs(curve) = c {
        stops.extend(curve.knots().iter().copied().filter(|t| *t > lo && *t < hi));
        #[allow(clippy::float_cmp)] // Equal stored knots.
        stops.dedup_by(|a, b| a == b);
    }
    stops.push(hi);
    let count = if stops.len() > 2 { 12 } else { 48 };
    let mut starts = Vec::with_capacity(stops.len() * (count + 1));
    for span in stops.windows(2) {
        #[allow(clippy::cast_precision_loss)]
        for k in 0..=count {
            let t = span[0] + (span[1] - span[0]) * k as f64 / count as f64;
            starts.push((away(t), t));
        }
    }
    starts.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    for &start in starts.iter().take(4) {
        let found = settle(c, (lo, hi), p, start);
        if found.0 < best.0 {
            best = found;
        }
        if best.0 <= 1e-3 * STRAY {
            break;
        }
    }
    best
}

/// Newton's method on the squared distance, damped until it descends.
fn settle(c: &Curve, (lo, hi): (f64, f64), p: Vec3, start: (f64, f64)) -> (f64, f64) {
    let (mut d, mut t) = start;
    for _ in 0..40 {
        let jet = c.jet(t);
        let off = jet.p - p;
        let slope = off.dot(jet.d[0]);
        let square = jet.d[0].dot(jet.d[0]);
        let bend = square + off.dot(jet.dd[0]);
        let bend = if bend > 0.0 { bend } else { square };
        if bend <= 0.0 {
            break;
        }
        let mut step = slope / bend;
        let mut better = None;
        for _ in 0..12 {
            let next = (t - step).clamp(lo, hi);
            let e = (c.jet(next).p - p).length();
            if e < d {
                better = Some((e, next));
                break;
            }
            step *= 0.25;
        }
        let Some(found) = better else {
            break;
        };
        (d, t) = found;
    }
    (d, t)
}

/// The axis of a circle, or the axes of a surface of revolution.
pub(super) fn axis(piece: &Piece) -> Axis {
    #[allow(clippy::float_cmp)] // A stored circle has one radius.
    match &piece.carrier {
        Carrier::Surface(s) => s.axis(),
        Carrier::Curve(Curve::Ellipse { frame, a, b }) if a == b => Axis::Line(frame.o, frame.z),
        Carrier::Curve(_) => Axis::None,
    }
}

/// Whether the seams of a torus cut it to one disc: a vertex and a face for
/// every edge.
fn unrolls(topo: &Topology, uses: &[(EdgeId, bool)]) -> Result<bool, OperationsError> {
    let (mut edges, mut vertices) = (Vec::new(), Vec::new());
    for &(id, _) in uses {
        if !edges.contains(&id) {
            edges.push(id);
            let edge = topo.edge(id)?;
            for vertex in [edge.start(), edge.end()] {
                if !vertices.contains(&vertex) {
                    vertices.push(vertex);
                }
            }
        }
    }
    Ok(vertices.len() + 1 == edges.len())
}
