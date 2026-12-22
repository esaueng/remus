//! A planar face moved until it is flush with the face it reaches: the
//! lower top of a step raised to the upper one (or the upper lowered to the
//! lower), or a slot's wall pushed across to the wall facing it.
//!
//! The faces between the two planes disappear and the ones the move joins
//! become one, so the topology-preserving rebuild refuses `unproven`
//! ("swept face reaches nonadjacent face … before completing the move"),
//! though the result is an ordinary body.
//!
//! **Flush.** A move is flush when it leaves the moved plane within the
//! kernel's linear tolerance (`1e-7`) of the plane of a face beside the
//! swept region. The moved face is then put on that plane exactly, never a
//! step or gap under the tolerance from it: a caller computes the distance
//! as a difference of two levels, which far from the origin carries their
//! rounding. A move that ends farther from the plane, short of it or past
//! it, is not flush and is left to the other routes. The band is that
//! tolerance wherever the part stands: the rounding of the two levels
//! ([`rounding_at`]) counts against it, so a distance rounding cannot
//! tell from flush is not flush either, and where rounding passes half the
//! tolerance (from about `1e7` out) no move is.
//!
//! **The reading.** One face `F` moves, with no inner loop and only
//! straight edges, and every face across an edge of it is a plane along the
//! move (off square by at most a tenth of the tolerance over the swept
//! region) with all of `F` on one side. `F` is then convex, and the move
//! sweeps the prism `P` of `F` between the two planes. Every other source
//! face is shown to stay out of `P`'s interior by a separating plane (one
//! of `P`'s own, or the face's), between `P`'s corners and points whose
//! hull holds the face ([`FaceHull`]). So no part of the
//! source's boundary is inside `P`: it is wholly air when `F` moves out and
//! wholly material when `F` moves in, and the result is
//!
//! `E = S ∪ P`, or `E = S ∖ P`,
//!
//! of volume `V(S) ± A·d`. A boss, hole, pocket or sealed cavity in the way
//! has a face in `P` and declines, as does a face reached before the move
//! ends (a move past the closing).
//!
//! A face that touches `P` without entering it must be a plane: along the
//! move, or on the plane the move ends on. There it faces as `F` does (the
//! two become one face) or, when `F` moves out, back at `F` (the gap
//! between them closes). A face moved in until it lands on the back of its
//! own wall would leave nothing between them and declines, as does any
//! other face touching `P`: a chamfer or round ending at the riser, a
//! coplanar partition of `F`. A blend among the faces touching `P`
//! declines too.
//!
//! **The candidate** is the source fused with, or cut by, `P` with the
//! exact boolean, then unified. Faces are joined only across `P`: a group
//! holding two source faces that already met along an edge in the source
//! (a partition the caller placed) is left as it is, and a result left
//! with a coplanar edge on `P` declines. Straight edges are joined at
//! vertices on `P` alone, so a split elsewhere survives.
//!
//! **Acceptance** is the outward and inward rungs' own ([`super`]): sound,
//! connected as the source is, matching `E` at every sampled point, and
//! agreeing with a witness built another way; and its volume is
//! `V(S) ± A·d` to `1e-9`.

use super::{
    Descent, LEAN_TOLERANCE, Slab, Way, construct, construct_swapped, descent, gap, inward,
    join_split_lines, rounding_at, section_corners, unified,
};
use crate::push_pull::hull_sweep::FaceHull;
use crate::push_pull::wall_boolean::connected_like_source;
use crate::verify_after::{
    DEFLECTION_REL, Disagreement, SURFACE_ABS, SURFACE_REL, bodies_agree, diagonal, disagree,
};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_edges, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use std::collections::BTreeSet;

/// The result's volume is `V(S) ± A·d` within this fraction of the larger
/// of the two bodies.
const VOLUME_REL: f64 = 1e-9;
/// No edge of the result on the swept prism is shorter than this many
/// tolerances: a step or sliver that thin is not a result.
const SHORTEST_EDGE: f64 = 10.0;
/// The witness's prism starts at most this far past the moved face, as a
/// fraction of the move, and is halved while a face stands in it.
const OVERLAPS: [f64; 5] = [0.5, 0.25, 0.125, 0.0625, 0.03125];

/// The edit as read from the source.
struct Flush {
    way: Way,
    /// The swept prism, `0 ≤ w ≤ distance`. The moved face stands at
    /// `w = 0` when it moves out and at `w = distance` when it moves in.
    slab: Slab,
    /// Pairs of source faces, by index, that share an edge.
    met: BTreeSet<(usize, usize)>,
    /// Source vertices off the prism, which the result keeps.
    fixed: Vec<Point3>,
    /// How far past the moved face the source is still wholly material
    /// (moving out) or wholly air (moving in), if read.
    overlap: Option<f64>,
}

/// The flush move of the one planar face in `faces`. See the module docs.
pub(super) fn rung(
    source: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    seed: u64,
) -> Result<(Topology, SolidId), Disagreement> {
    let flush = Flush::read(source, solid, faces, distance)?;
    let (topo, candidate) = flush.finished(
        source,
        solid,
        flush.build(source, solid, Construction::Whole)?,
    )?;
    connected_like_source(source, solid, &topo, candidate)?;
    flush.is_settled(&topo, candidate)?;
    flush.has_the_volume(source, solid, &topo, candidate)?;
    match flush.way {
        Way::Outward => {
            super::matches_reading(source, solid, &topo, candidate, &flush.slab, seed)?;
        }
        Way::Inward => inward::matches_reading(
            source,
            solid,
            &topo,
            candidate,
            &flush.slab,
            &flush.slab,
            &[],
            seed,
        )?,
    }
    let mut disagreements = Vec::new();
    for witness in Construction::WITNESSES {
        let agreed = flush
            .build(source, solid, witness)
            .and_then(|built| flush.finished(source, solid, built))
            .and_then(|(witness_topo, body)| {
                bodies_agree(&topo, candidate, &witness_topo, body, seed)
            });
        match agreed {
            Ok(()) => return Ok((topo, candidate)),
            Err(Disagreement(reason)) => {
                disagreements.push(format!("witness {witness:?}: {reason}"));
            }
        }
    }
    disagree(disagreements.join("; "))
}

/// A way of building the edit from the source alone.
#[derive(Debug, Clone, Copy)]
enum Construction {
    /// The prism as read: the candidate's.
    Whole,
    /// The prism carried past the moved face, so the operands overlap where
    /// the candidate's touch.
    Overlapping,
    /// Two layers one after the other, split at this fraction of the prism.
    Layers(f64),
    /// The prism as the first operand of the fuse.
    Swapped,
}

impl Construction {
    const WITNESSES: [Self; 4] = [
        Self::Overlapping,
        Self::Layers(0.5),
        Self::Layers(0.381_966_011_250_105_1),
        Self::Swapped,
    ];
}

impl Flush {
    /// The edit's prism, after every check of the module docs that the
    /// source alone decides.
    #[allow(clippy::too_many_lines)]
    fn read(
        topo: &Topology,
        solid: SolidId,
        faces: &[FaceId],
        distance: f64,
    ) -> Result<Self, Disagreement> {
        let tolerance = Tolerance::new();
        let &[moved] = faces else {
            return disagree("a flush move takes one face");
        };
        if !distance.is_finite() || distance.abs() <= tolerance.linear {
            return disagree("the move has no distance");
        }
        let way = if distance > 0.0 {
            Way::Outward
        } else {
            Way::Inward
        };
        let adjacency = AdjacencyIndex::build(topo, solid)?;
        let (mut slab, sides) = prism_of(topo, &adjacency, moved, distance.abs())?;
        let on = slab.on;
        // The prism's levels from the moved plane.
        let levels = |reach: f64| match way {
            Way::Outward => (0.0, reach),
            Way::Inward => (-reach, 0.0),
        };
        let (lo, hi) = levels(slab.distance);
        let end = if way == Way::Outward { hi } else { lo };

        let mut hulls = Vec::new();
        for face in solid_faces(topo, solid)? {
            if face != moved {
                let Some(hull) = FaceHull::read(topo, face) else {
                    return disagree("a face has no certified bounds");
                };
                hulls.push((face, hull));
            }
        }
        let mut touching = vec![moved];
        let mut landing: Option<f64> = None;
        let scale = extent(&slab);
        for (face, hull) in &hulls {
            let gap = gap(hull, &slab, lo, hi);
            if gap > on + hull.stated {
                continue;
            }
            if gap < -on {
                return disagree("a face stands in the region the move sweeps");
            }
            let Some(normal) = hull.normal() else {
                return disagree("a curved face touches the region the move sweeps");
            };
            if hull.stated > on {
                return disagree("a face beside the move states a loose tolerance");
            }
            touching.push(*face);
            let along = normal.dot(slab.n);
            if along.abs() <= tolerance.angular {
                continue;
            }
            // Across the move: only on the plane it ends on.
            let level = across_level(topo, *face, &slab, scale)?;
            // Flush to the linear tolerance, rounding included: never to a
            // band that grows with the coordinates.
            if (level - end).abs() + rounding_at(slab.origin, scale) > tolerance.linear {
                return disagree("a face across the move touches it off its end");
            }
            if along < 0.0 && way == Way::Inward {
                return disagree("the move would leave nothing behind the moved face");
            }
            if landing.is_some_and(|known| (known - level).abs() > LEAN_TOLERANCE * on) {
                return disagree("the faces the move ends on are not on one plane");
            }
            landing.get_or_insert(level);
        }
        let Some(landing) = landing else {
            return disagree("the move does not end flush with a face");
        };
        for &face in touching.iter().chain(&sides) {
            if crate::push_pull::blend_support::is_blend_support(topo, solid, &adjacency, face) {
                return disagree("a face beside the move is a blend");
            }
        }

        // The moved face lands on the plane it reaches, exactly.
        slab.distance = landing.abs();
        if slab.distance <= on {
            return disagree("the move has no distance");
        }
        // Past the moved face, away from the move, nothing stands in the
        // prism either as far as its overlap: the witness's prism starts
        // there.
        let overlap = OVERLAPS
            .iter()
            .map(|fraction| fraction * slab.distance)
            .find(|&past| {
                let (lo, hi) = match way {
                    Way::Outward => (-past, 0.0),
                    Way::Inward => (0.0, past),
                };
                hulls
                    .iter()
                    .all(|(_, hull)| gap(hull, &slab, lo, hi) >= -on)
            });
        if way == Way::Inward {
            slab.origin = slab.origin - slab.n * slab.distance;
        }

        let mut met = BTreeSet::new();
        for edge in solid_edges(topo, solid)? {
            let around = adjacency.faces_for_edge(edge);
            for one in around {
                for two in around {
                    met.insert((one.index(), two.index()));
                }
            }
        }
        let mut fixed = Vec::new();
        for vertex in solid_vertices(topo, solid)? {
            let point = topo.vertex(vertex)?.point();
            if slab.signed(slab.local(point)) > on {
                fixed.push(point);
            }
        }
        Ok(Self {
            way,
            slab,
            met,
            fixed,
            overlap,
        })
    }

    /// The edit built `how`, not yet unified, on a private arena.
    fn build(
        &self,
        source: &Topology,
        solid: SolidId,
        how: Construction,
    ) -> Result<(Topology, SolidId), Disagreement> {
        let d = self.slab.distance;
        match (self.way, how) {
            (Way::Outward, Construction::Whole) => {
                construct(source, solid, &self.slab, &[(0.0, d)])
            }
            (Way::Inward, Construction::Whole) => {
                inward::cut(source, solid, &self.slab, &[], &[(0.0, d)])
            }
            (way, Construction::Overlapping) => {
                let Some(past) = self.overlap else {
                    return disagree("the prism has no room past the moved face");
                };
                match way {
                    Way::Outward => construct(source, solid, &self.slab, &[(-past, d)]),
                    Way::Inward => inward::cut(source, solid, &self.slab, &[], &[(0.0, d + past)]),
                }
            }
            (Way::Outward, Construction::Layers(split)) => construct(
                source,
                solid,
                &self.slab,
                &[(0.0, split * d), (split * d, d)],
            ),
            (Way::Inward, Construction::Layers(split)) => inward::cut(
                source,
                solid,
                &self.slab,
                &[],
                &[(split * d, d), (0.0, split * d)],
            ),
            (Way::Outward, Construction::Swapped) => construct_swapped(source, solid, &self.slab),
            (Way::Inward, Construction::Swapped) => disagree("a cut's operands do not swap"),
        }
    }

    /// `built` unified across the prism, with the straight edges it split
    /// there joined.
    fn finished(
        &self,
        source: &Topology,
        solid: SolidId,
        (built_topo, built): (Topology, SolidId),
    ) -> Result<(Topology, SolidId), Disagreement> {
        let part = diagonal(source, solid)?.max(diagonal(&built_topo, built)?);
        let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
        let descents = descent(
            source,
            solid,
            &built_topo,
            built,
            band,
            part * DEFLECTION_REL,
        )?;
        let (mut topo, body) = unified(&built_topo, built, &descents, true, &|group| {
            let mut sources: Vec<usize> = Vec::new();
            for descent in group {
                match *descent {
                    Descent::Slab => {}
                    Descent::Source(from) => {
                        if !sources.contains(&from) {
                            sources.push(from);
                        }
                    }
                    Descent::Unknown => return false,
                }
            }
            // Faces the prism joins, none of which met before.
            (sources.len() < 2 || group.contains(&Descent::Slab))
                && sources.iter().enumerate().all(|(index, &one)| {
                    sources[..index]
                        .iter()
                        .all(|&two| !self.met.contains(&(one, two)))
                })
        })?;
        join_split_lines(&mut topo, body, &self.fixed)?;
        Ok((topo, body))
    }

    /// No edge on the prism is left between two pieces of one plane, or is
    /// too short to be anything but a step or sliver under the tolerance.
    fn is_settled(&self, topo: &Topology, body: SolidId) -> Result<(), Disagreement> {
        let adjacency = AdjacencyIndex::build(topo, body)?;
        for edge in solid_edges(topo, body)? {
            let data = topo.edge(edge)?;
            let start = topo.vertex(data.start())?.point();
            let end = topo.vertex(data.end())?.point();
            let on_prism = [start, end]
                .iter()
                .all(|&point| self.slab.signed(self.slab.local(point)) <= self.slab.on);
            if !on_prism {
                continue;
            }
            if (end - start).length() <= SHORTEST_EDGE * self.slab.on {
                return disagree("the result keeps an edge on the move too short to be real");
            }
            if let &[one, two] = adjacency.faces_for_edge(edge) {
                let normals = (
                    topo.face(one)?.effective_plane_normal(),
                    topo.face(two)?.effective_plane_normal(),
                );
                if let (Some(a), Some(b)) = normals
                    && a.normalize()
                        .and_then(|a| b.normalize().map(|b| a.dot(b)))
                        .is_ok_and(|cosine| cosine >= 1.0 - Tolerance::new().angular)
                {
                    return disagree("faces the move joins stay in pieces");
                }
            }
        }
        Ok(())
    }

    /// The result's volume is the source's plus or less the prism's.
    fn has_the_volume(
        &self,
        source: &Topology,
        solid: SolidId,
        topo: &Topology,
        body: SolidId,
    ) -> Result<(), Disagreement> {
        let swept = area(&self.slab.section) * self.slab.distance;
        let measure = |topo: &Topology, solid: SolidId| -> Result<f64, Disagreement> {
            let deflection = diagonal(topo, solid)? * DEFLECTION_REL;
            Ok(crate::measure::solid_volume(topo, solid, deflection)?)
        };
        let before = measure(source, solid)?;
        let after = measure(topo, body)?;
        let expected = match self.way {
            Way::Outward => before + swept,
            Way::Inward => before - swept,
        };
        if (after - expected).abs() <= VOLUME_REL * before.max(expected) {
            Ok(())
        } else {
            disagree(format!("the volume is {after}, not {expected}"))
        }
    }
}

/// The prism of `moved` over `distance`, its near plane the face's own, and
/// the faces across the face's edges. Every one of them must be a plane
/// along the move that holds the whole face on one side.
fn prism_of(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    moved: FaceId,
    distance: f64,
) -> Result<(Slab, Vec<FaceId>), Disagreement> {
    let tolerance = Tolerance::new();
    let data = topo.face(moved)?;
    let (FaceSurface::Plane { .. }, Some(normal)) = (data.surface(), data.effective_plane_normal())
    else {
        return disagree("the moved face is not planar");
    };
    if !data.inner_wires().is_empty() {
        return disagree("the moved face has an inner loop");
    }
    let n = crate::push_pull::unit(normal)?;
    let mut points = Vec::new();
    for edge in face_edges(topo, moved)? {
        let edge = topo.edge(edge)?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return disagree("the moved face has an edge that is not a line");
        }
        points.push(topo.vertex(edge.start())?.point());
        points.push(topo.vertex(edge.end())?.point());
    }
    let Some(&origin) = points.first() else {
        return disagree("the moved face has no edge");
    };
    let scale = points
        .iter()
        .map(|point| (*point - origin).length())
        .fold(distance, f64::max);
    let rounding = rounding_at(origin, scale);
    if rounding > 0.5 * tolerance.linear {
        return disagree("the part stands too far out to tell a flush move from another");
    }
    let on = tolerance.linear + rounding;
    if points
        .iter()
        .any(|point| (*point - origin).dot(n).abs() > on)
    {
        return disagree("the moved face's vertices are off its plane");
    }
    let seed = if n.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = crate::push_pull::unit(seed - n * seed.dot(n))?;
    let v = n.cross(u);

    let mut side_faces: Vec<FaceId> = Vec::new();
    let mut sides: Vec<[f64; 3]> = Vec::new();
    for edge in face_edges(topo, moved)? {
        let around = adjacency.faces_for_edge(edge);
        let &[one, two] = around else {
            return disagree("an edge of the moved face does not join two faces");
        };
        let across = if one == moved { two } else { one };
        if across == moved {
            return disagree("the moved face meets itself");
        }
        if side_faces.contains(&across) {
            continue;
        }
        let FaceSurface::Plane { normal, d } = topo.face(across)?.surface() else {
            return disagree("a face across the moved face's edge is not planar");
        };
        let length = normal.length();
        let m = crate::push_pull::unit(*normal)?;
        let lean = m.dot(n).abs();
        if lean > tolerance.angular || lean * (distance + scale) > LEAN_TOLERANCE * tolerance.linear
        {
            return disagree("a face across the moved face's edge leans on the move");
        }
        let (a, b) = (m.dot(u), m.dot(v));
        let c = d / length - m.dot(origin - Point3::new(0.0, 0.0, 0.0));
        let across_length = a.hypot(b);
        let plane = [a / across_length, b / across_length, c / across_length];
        // The side of it the moved face is on: the face's own normal says
        // nothing about it (a step's riser faces the tread).
        let holds = |[a, b, c]: [f64; 3]| {
            points.iter().all(|point| {
                let d = *point - origin;
                a.mul_add(d.dot(u), b * d.dot(v)) - c <= on
            })
        };
        let plane = if holds(plane) {
            plane
        } else {
            let flipped = plane.map(|value| -value);
            if !holds(flipped) {
                return disagree("the moved face is on both sides of a face across its edge");
            }
            flipped
        };
        side_faces.push(across);
        sides.push(plane);
    }
    let section = section_corners(&sides, 4.0 * scale, on)?;
    let slab = Slab {
        origin,
        n,
        u,
        v,
        sides,
        section,
        distance,
        side_faces: side_faces.iter().map(|face| face.index()).collect(),
        on,
    };
    // The face's edges all lie on the sides and it is on the inner side of
    // each, so it fills the section; its area says so again.
    let filled = crate::measure::face_area(topo, moved, scale * DEFLECTION_REL)?;
    if (filled - area(&slab.section)).abs() > 8.0 * on * scale {
        return disagree("the moved face does not fill the section its neighbours bound");
    }
    Ok((slab, side_faces))
}

/// The largest coordinate of the slab in its own frame.
fn extent(slab: &Slab) -> f64 {
    slab.section.iter().fold(slab.distance, |most, &[s, t]| {
        most.max(s.abs()).max(t.abs())
    })
}

/// The level of the planar `face` across the move, from the moved plane.
fn across_level(
    topo: &Topology,
    face: FaceId,
    slab: &Slab,
    scale: f64,
) -> Result<f64, Disagreement> {
    let FaceSurface::Plane { normal, d } = topo.face(face)?.surface() else {
        return disagree("a face across the move is not planar");
    };
    let length = normal.length();
    let m = crate::push_pull::unit(*normal)?;
    // Off parallel to the moved plane by at most a tenth of the tolerance
    // over the section.
    if m.cross(slab.n).length() * scale > LEAN_TOLERANCE * Tolerance::new().linear {
        return disagree("a face touching the move leans on it");
    }
    Ok((d / length - m.dot(slab.origin - Point3::new(0.0, 0.0, 0.0))) / m.dot(slab.n))
}

/// The area of a counter-clockwise polygon.
fn area(polygon: &[[f64; 2]]) -> f64 {
    let Some(&[s0, t0]) = polygon.first() else {
        return 0.0;
    };
    let count = polygon.len();
    (0..count)
        .map(|index| {
            let [s1, t1] = polygon[index];
            let [s2, t2] = polygon[(index + 1) % count];
            (s1 - s0).mul_add(t2 - t0, -((s2 - s0) * (t1 - t0)))
        })
        .sum::<f64>()
        / 2.0
}
