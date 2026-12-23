//! Exact faces of a full turn: the bands a meridian piece sweeps about an axis.
//!
//! Tier: native (`grow_solid` only; no binding reaches it).
//!
//! A piece is given in the meridian half-plane of an [`Axis`], `x` the radius
//! and `y` the height, traversed with the material on its left, so the outward
//! side is on its right. Every band has its seam on the half-plane towards
//! `e1`. With `from` and `to` its rims, the band's boundary seen from outside
//! is `from`, up the seam, `to` backwards, down the seam; a face whose carrier
//! normal points inward stores that loop reversed.
//!
//! A line sweeps a plane, a cylinder or a cone and an arc a sphere or a torus.
//! The one exception is an arc of a circle off the axis that ends *on* the
//! axis: the torus folds to a point there and its angular chart with it.
//! Its band is carried by four exact rational biquadratic patches, each a
//! quarter of the turn with a side collapsed at the pole. A circle such a
//! patch ends on is stored as the patch's own end column, in quarters, which
//! is what the kernel's certificates for whole patches ask for. That circle is
//! a line of constant height in the chart of every curved band, but a flat
//! face would read all its trims as sampled chords beside it, so [`full_turn`]
//! keeps a stretch of the torus between the patches and a flat neighbour.

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};

use remus_math::curves::Circle3D;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::outline::{Piece, WELD, right};
use super::unsupported;
use crate::OperationsError;

/// A right-handed orthonormal frame turning about `e3` through `origin`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Axis {
    pub(super) origin: Point3,
    pub(super) e1: Vec3,
    pub(super) e2: Vec3,
    pub(super) e3: Vec3,
}

impl Axis {
    pub(super) fn point(&self, x: f64, y: f64, z: f64) -> Point3 {
        self.origin + self.e1 * x + self.e2 * y + self.e3 * z
    }

    /// The same frame about another origin, given in this one.
    pub(super) fn moved(&self, x: f64, y: f64, z: f64) -> Self {
        Self {
            origin: self.point(x, y, z),
            ..*self
        }
    }
}

/// One end of a band.
#[derive(Debug, Clone)]
pub(super) enum Rim {
    /// The band closes on the axis.
    Pole(VertexId),
    /// A circle about the axis, anticlockwise from the seam vertex, in one
    /// closed edge or in four quarters, each starting at its vertex.
    Circle {
        edges: Vec<EdgeId>,
        quarters: Vec<VertexId>,
    },
}

impl Rim {
    /// Where the band's seam, or its rail number `i`, ends.
    fn at(&self, i: usize) -> Option<VertexId> {
        match self {
            Self::Pole(vertex) => Some(*vertex),
            Self::Circle { quarters, .. } => quarters.get(i).copied(),
        }
    }

    /// The rim's uses, traversed anticlockwise about the axis or clockwise.
    pub(super) fn uses(&self, forward: bool) -> Vec<OrientedEdge> {
        let Self::Circle { edges, .. } = self else {
            return Vec::new();
        };
        let mut uses: Vec<_> = edges
            .iter()
            .map(|&edge| OrientedEdge::new(edge, forward))
            .collect();
        if !forward {
            uses.reverse();
        }
        uses
    }
}

pub(super) fn vertex(topo: &mut Topology, point: Point3) -> VertexId {
    topo.add_vertex(Vertex::new(point, Tolerance::new().linear))
}

/// An arc edge in the plane of `u` and `v`: from `start` at `from` through
/// the positive or negative `sweep` to `end`, angles from `u` towards `v`.
#[allow(clippy::too_many_arguments)]
pub(super) fn arc_edge(
    topo: &mut Topology,
    center: Point3,
    radius: f64,
    (u, v): (Vec3, Vec3),
    from: f64,
    sweep: f64,
    start: VertexId,
    end: VertexId,
) -> Result<EdgeId, OperationsError> {
    // Edges run with their curve's parameter, so a clockwise arc is stored
    // on the circle seen from its other side.
    let (normal, first) = if sweep > 0.0 {
        (u.cross(v), from)
    } else {
        (v.cross(u), -from)
    };
    let circle = Circle3D::new_with_ref(center, normal, radius, u)?;
    let first = first.rem_euclid(TAU);
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some((first, first + sweep.abs())));
    Ok(topo.add_edge(edge))
}

/// The poles of a circle in rational quadratic quarters, on the unit circle's
/// tangent square: its cardinal points and the corners between them.
const RING: [(f64, f64); 8] = [
    (1.0, 0.0),
    (1.0, 1.0),
    (0.0, 1.0),
    (-1.0, 1.0),
    (-1.0, 0.0),
    (-1.0, -1.0),
    (0.0, -1.0),
    (1.0, -1.0),
];

/// A meridian point turned to one of the poles of its circle.
fn turned(axis: &Axis, p: Point2, (x, y): (f64, f64)) -> Point3 {
    axis.point(p.x() * x, p.x() * y, p.y())
}

/// The end of a band at `at`: a pole on the axis, else a circle, cut into
/// quarters for a neighbour made of quarter patches.
fn rim(
    topo: &mut Topology,
    axis: &Axis,
    at: Point2,
    quartered: bool,
) -> Result<Rim, OperationsError> {
    if at.x() <= WELD {
        let pole = vertex(topo, axis.point(0.0, 0.0, at.y()));
        return Ok(Rim::Pole(pole));
    }
    if !quartered {
        let seam = vertex(topo, turned(axis, at, RING[0]));
        let center = axis.point(0.0, 0.0, at.y());
        let turn = (axis.e1, axis.e2);
        let edge = arc_edge(topo, center, at.x(), turn, 0.0, TAU, seam, seam)?;
        return Ok(Rim::Circle {
            edges: vec![edge],
            quarters: vec![seam],
        });
    }
    let quarters: Vec<_> = (0..4)
        .map(|i| vertex(topo, turned(axis, at, RING[2 * i])))
        .collect();
    let mut edges = Vec::with_capacity(4);
    for i in 0..4 {
        let poles = [2 * i, 2 * i + 1, (2 * i + 2) % 8].map(|k| turned(axis, at, RING[k]));
        let curve = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            poles.to_vec(),
            vec![1.0, FRAC_1_SQRT_2, 1.0],
        )?;
        let ends = (quarters[i], quarters[(i + 1) % 4]);
        let mut edge = Edge::new(ends.0, ends.1, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0.0, 1.0)));
        edges.push(topo.add_edge(edge));
    }
    Ok(Rim::Circle { edges, quarters })
}

/// The faces a run of pieces sweeps in one turn, with its first and last rims.
///
/// A rim an open run ends on off the axis is the caller's to close, with a
/// flat face; a closed run returns the same rim twice.
pub(super) fn full_turn(
    topo: &mut Topology,
    axis: &Axis,
    pieces: &[Piece],
    closed: bool,
) -> Result<(Vec<FaceId>, Rim, Rim), OperationsError> {
    let pieces = clear_of_flats(pieces, closed);
    let n = pieces.len();
    if n == 0 {
        return Err(unsupported("nothing to sweep"));
    }
    let quartered = |i: usize| pieces.get(i).is_some_and(needs_quarters);
    let first = quartered(0) || (closed && quartered(n - 1));
    let first = rim(topo, axis, pieces[0].start(), first)?;
    let mut faces = Vec::new();
    let mut from = first.clone();
    for (i, piece) in pieces.iter().enumerate() {
        let to = if closed && i + 1 == n {
            first.clone()
        } else {
            rim(topo, axis, piece.end(), quartered(i) || quartered(i + 1))?
        };
        faces.extend(band(topo, axis, piece, &from, &to)?);
        from = to;
    }
    Ok((faces, first, from))
}

/// The pieces with every arc that ends on the axis cut in two where its other
/// end meets a flat face or the end of an open run.
fn clear_of_flats(pieces: &[Piece], closed: bool) -> Vec<Piece> {
    let n = pieces.len();
    let curved = |i: Option<usize>| i.and_then(|i| pieces.get(i)).is_some_and(|p| !is_flat(p));
    let mut out = Vec::with_capacity(n + 2);
    for (i, piece) in pieces.iter().enumerate() {
        let before = if i > 0 {
            Some(i - 1)
        } else {
            closed.then_some(n - 1)
        };
        let after = if i + 1 < n {
            Some(i + 1)
        } else {
            closed.then_some(0)
        };
        let (a, b) = (piece.start(), piece.end());
        let beside_flat = (a.x() > WELD && !curved(before)) || (b.x() > WELD && !curved(after));
        match *piece {
            Piece::Arc {
                center,
                radius,
                from,
                sweep,
                ..
            } if needs_quarters(piece) && beside_flat => {
                let half = 0.5 * sweep;
                let near = Piece::arc(center, radius, from, half);
                let far = Piece::arc(center, radius, from + half, half);
                let middle = near.end();
                out.push(near.with_ends(a, middle));
                out.push(far.with_ends(middle, b));
            }
            _ => out.push(*piece),
        }
    }
    out
}

/// Whether the piece sweeps a disc or a ring square to the axis.
fn is_flat(piece: &Piece) -> bool {
    matches!(piece, Piece::Line { a, b } if (b.y() - a.y()).abs() <= WELD)
}

/// Whether the piece's band is made of quarter patches.
fn needs_quarters(piece: &Piece) -> bool {
    matches!(piece, Piece::Arc { center, .. } if center.x().abs() > WELD)
        && (piece.start().x() <= WELD || piece.end().x() <= WELD)
}

/// Add a face on `surface` whose boundary, seen from outside, is `outside`;
/// `outward` says whether the carrier's normal points out.
pub(super) fn add_face(
    topo: &mut Topology,
    outside: Vec<OrientedEdge>,
    surface: FaceSurface,
    outward: bool,
) -> Result<FaceId, OperationsError> {
    if outward {
        let wire = topo.add_wire(Wire::new(outside, true)?);
        Ok(topo.add_face(Face::new(wire, vec![], surface)))
    } else {
        let wire = topo.add_wire(Wire::new(reversed(outside), true)?);
        Ok(topo.add_face(Face::new_reversed(wire, vec![], surface)))
    }
}

/// The same loop traversed the other way.
pub(super) fn reversed(uses: Vec<OrientedEdge>) -> Vec<OrientedEdge> {
    uses.into_iter()
        .rev()
        .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
        .collect()
}

/// The faces `piece` sweeps in one turn from rim `from` to rim `to`.
///
/// A piece from pole to pole on a circle about a point of the axis must be
/// split at its equator first.
fn band(
    topo: &mut Topology,
    axis: &Axis,
    piece: &Piece,
    from: &Rim,
    to: &Rim,
) -> Result<Vec<FaceId>, OperationsError> {
    if needs_quarters(piece) {
        return quarter_patches(topo, axis, piece, from, to);
    }
    let &Axis { e1, e3, .. } = axis;
    let (a, b) = (piece.start(), piece.end());
    let rise = b.y() - a.y();
    if is_flat(piece) {
        // A disc or a ring; its outer rim is where the radius is greater.
        let outward = right(piece.tangent(0.0)).y().signum();
        let normal = e3 * outward;
        let (outer, inner) = if b.x() > a.x() {
            (to.uses(false), from.uses(true))
        } else {
            (from.uses(true), to.uses(false))
        };
        let outer = topo.add_wire(Wire::new(outer, true)?);
        let mut holes = Vec::new();
        if !inner.is_empty() {
            holes.push(topo.add_wire(Wire::new(inner, true)?));
        }
        let level = axis.point(0.0, 0.0, a.y()) - Point3::new(0.0, 0.0, 0.0);
        let surface = FaceSurface::Plane {
            normal,
            d: normal.dot(level),
        };
        return Ok(vec![topo.add_face(Face::new(outer, holes, surface))]);
    }
    let (surface, outward) = match *piece {
        Piece::Line { a, b } if (b.x() - a.x()).abs() <= WELD => {
            let foot = axis.point(0.0, 0.0, 0.0);
            (
                FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(foot, e3, a.x(), e1)?),
                rise > 0.0,
            )
        }
        Piece::Line { a, b } => {
            let run = b.x() - a.x();
            let half_angle = rise.abs().atan2(run.abs());
            if half_angle < 1e-6 || FRAC_PI_2 - half_angle < 1e-6 {
                return Err(unsupported("a grown cone is too flat or too steep"));
            }
            let apex = a.y() - a.x() * rise / run;
            // The cone widens along `e3` when radius and height grow together.
            let up = if (rise > 0.0) == (run > 0.0) {
                1.0
            } else {
                -1.0
            };
            let surface =
                ConicalSurface::with_ref_dir(axis.point(0.0, 0.0, apex), e3 * up, half_angle, e1)?;
            // The carrier's normal leans away from the axis.
            (FaceSurface::Cone(surface), rise > 0.0)
        }
        Piece::Arc {
            center,
            radius,
            sweep,
            ..
        } => {
            let at = axis.point(0.0, 0.0, center.y());
            let surface = if center.x().abs() <= WELD {
                FaceSurface::Sphere(SphericalSurface::with_frame(at, radius, e3, e1)?)
            } else {
                FaceSurface::Torus(ToroidalSurface::with_axis_and_ref_dir(
                    at,
                    center.x(),
                    radius,
                    e3,
                    e1,
                )?)
            };
            (surface, sweep > 0.0)
        }
    };
    let on_sphere = matches!(surface, FaceSurface::Sphere(_));
    let pole = matches!(from, Rim::Pole(_)) || matches!(to, Rim::Pole(_));
    let mut outside = from.uses(true);
    if on_sphere && pole {
        // A cap is bounded by its rim alone.
        outside.extend(to.uses(false));
        if outside.is_empty() {
            return Err(unsupported("a grown sphere has no rim"));
        }
    } else {
        let (Some(start), Some(end)) = (from.at(0), to.at(0)) else {
            return Err(unsupported("a band has no seam vertex"));
        };
        let seam = seam_edge(topo, axis, piece, start, end)?;
        outside.push(OrientedEdge::new(seam, true));
        outside.extend(to.uses(false));
        outside.push(OrientedEdge::new(seam, false));
    }
    Ok(vec![add_face(topo, outside, surface, outward)?])
}

fn seam_edge(
    topo: &mut Topology,
    axis: &Axis,
    piece: &Piece,
    start: VertexId,
    end: VertexId,
) -> Result<EdgeId, OperationsError> {
    match *piece {
        Piece::Line { .. } => Ok(topo.add_edge(Edge::new(start, end, EdgeCurve::Line))),
        Piece::Arc {
            center,
            radius,
            from,
            sweep,
            ..
        } => arc_edge(
            topo,
            axis.point(center.x(), 0.0, center.y()),
            radius,
            (axis.e1, axis.e3),
            from,
            sweep,
            start,
            end,
        ),
    }
}

/// Poles of a meridian arc with their weights.
type Poles = Vec<(Point2, f64)>;

/// An arc as quadratic spans of at most a quarter turn, on `[0, spans]`: its
/// knots and poles.
fn arc_poles(piece: &Piece) -> Option<(Vec<f64>, Poles)> {
    let Piece::Arc {
        center,
        radius,
        from,
        sweep,
        a,
        b,
    } = *piece
    else {
        return None;
    };
    // A full turn takes four; a whole number of quarters takes no extra one.
    let spans = (1..=4_u32).find(|&n| f64::from(n) * FRAC_PI_2 >= sweep.abs() * (1.0 - 1e-12))?;
    let step = sweep / f64::from(spans);
    let weight = (0.5 * step).cos();
    let on = |r: f64, angle: f64| {
        let (sin, cos) = angle.sin_cos();
        Point2::new(center.x() + r * cos, center.y() + r * sin)
    };
    let mut knots = vec![0.0; 3];
    let mut poles = vec![(a, 1.0)];
    for i in 1..=spans {
        let end = from + step * f64::from(i);
        poles.push((on(radius / weight, end - 0.5 * step), weight));
        let last = i == spans;
        poles.push((if last { b } else { on(radius, end) }, 1.0));
        knots.extend(vec![f64::from(i); if last { 3 } else { 2 }]);
    }
    Some((knots, poles))
}

/// Four rational biquadratic patches of a band that closes on the axis.
fn quarter_patches(
    topo: &mut Topology,
    axis: &Axis,
    piece: &Piece,
    from: &Rim,
    to: &Rim,
) -> Result<Vec<FaceId>, OperationsError> {
    let uncut = || unsupported("a band that closes on the axis is not in quarters");
    let (knots, poles) = arc_poles(piece).ok_or_else(uncut)?;
    let rows: Vec<Vec<Point3>> = RING
        .iter()
        .map(|&at| poles.iter().map(|&(p, _)| turned(axis, p, at)).collect())
        .collect();
    let weights: Vec<f64> = poles.iter().map(|&(_, w)| w).collect();
    let between: Vec<f64> = weights.iter().map(|w| w * FRAC_1_SQRT_2).collect();
    let mut rails = Vec::with_capacity(4);
    for i in 0..4 {
        let curve = NurbsCurve::new(2, knots.clone(), rows[2 * i].clone(), weights.clone())?;
        let domain = curve.domain();
        let ends = (from.at(i).ok_or_else(uncut)?, to.at(i).ok_or_else(uncut)?);
        let mut edge = Edge::new(ends.0, ends.1, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some(domain));
        rails.push(topo.add_edge(edge));
    }
    let side = |rim: &Rim, i: usize, forward: bool| match rim {
        Rim::Circle { edges, .. } => edges.get(i).map(|&e| OrientedEdge::new(e, forward)),
        Rim::Pole(_) => None,
    };
    let mut faces = Vec::with_capacity(4);
    for i in 0..4 {
        let surface = NurbsSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            knots.clone(),
            vec![
                rows[2 * i].clone(),
                rows[2 * i + 1].clone(),
                rows[(2 * i + 2) % 8].clone(),
            ],
            vec![weights.clone(), between.clone(), weights.clone()],
        )?;
        let mut outside = Vec::with_capacity(4);
        outside.extend(side(from, i, true));
        outside.push(OrientedEdge::new(rails[(i + 1) % 4], true));
        outside.extend(side(to, i, false));
        outside.push(OrientedEdge::new(rails[i], false));
        // Round the axis crossed with the direction of travel points to the
        // right of it: outward.
        faces.push(add_face(topo, outside, FaceSurface::Nurbs(surface), true)?);
    }
    Ok(faces)
}
