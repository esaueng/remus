//! Whether a closed body's face normals point out of its material.
//!
//! A face states its material side twice: by its normal, and by its loops,
//! which run counter-clockwise about that normal. A body built by the kernel
//! agrees with itself. A file states the two independently (`same_sense` and
//! the loop orientations of a STEP `ADVANCED_FACE`), and when they
//! contradict each other nothing downstream notices: every edge is still
//! used once each way, so the shell is closed, 2-manifold and consistently
//! wound, while the volume counts the face with the wrong sign.
//!
//! [`face_loop_sense`] reads the two against each other on one face.
//! [`inward_faces`] decides which normals are wrong: the normals of
//! neighbouring faces are related across their shared edge, and one point
//! just behind one face of each group so related is classified against the
//! body by ray parity, which reads no orientation at all. It costs one trim
//! test per face and a few rays per group, not an integral over the surface.
//! A body of very many groups is placed until the work one body may cost is
//! spent, and the rest of its faces are left undecided.
//! [`sides_by_triangles`] completes what is left from a mesh of the body.
//! Nothing here moves or repairs anything.

use std::collections::VecDeque;

use remus_check::classify::{
    ClassifyOptions, PointClassification, PreparedFaceTrim, PreparedSolid,
};
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::OperationsError;

mod regions;
mod triangles;

pub use regions::{chooses_region, faces_folding_back, inward_by_few_faces, separate_parts};
pub use triangles::{
    FaceTriangles, Hold, TriangleSides, look_out_of_their_own, run_through_others,
    sides_by_triangles,
};

/// What a face's loops say about its normal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LoopSense {
    /// The face lies on the left of its loops, seen from the tip of its
    /// normal: the two agree.
    Agrees,
    /// The face lies on the right of its loops: normal and loops contradict
    /// each other.
    Contradicts,
    /// Neither could be established, or the loops alone choose the region (a
    /// sphere's, whose two sides are both bounded), so they cannot
    /// contradict it.
    Undecided,
}

/// Boundary edges tried on a curved face before it is left undecided.
const MAX_PROBED_EDGES: usize = 8;

/// Boundary edges that must agree before a curved face is judged; every one
/// of them where it has fewer.
const PROBES_WANTED: usize = 2;

/// Distances stepped off a boundary edge, as fractions of the edge's own
/// extent, tried in turn until one lands inside the face on one side only.
/// The largest clears the chordal error of the sampled trim; the smaller
/// ones serve faces narrower than their edges are long.
const PROBE_STEPS: [f64; 3] = [0.05, 0.01, 0.002];

/// Compare the normal of `face_id` with the direction its loops run.
///
/// Planar faces are judged by the turning of the outer loop. Curved ones by
/// stepping off boundary edges to both sides within the surface: the face's
/// trim must contain exactly one of the two points, and two edges (or the only
/// one) must decide alike with none dissenting. Seam edges, which have the face on both
/// sides, are not probed. The face's reversal flag plays no part, because it
/// turns the normal and the loops together.
///
/// # Errors
///
/// Returns an error if an entity the face refers to is missing.
pub fn face_loop_sense(topo: &Topology, face_id: FaceId) -> Result<LoopSense, OperationsError> {
    match topo.face(face_id)?.surface() {
        FaceSurface::Plane { normal, .. } => planar_loop_sense(topo, face_id, *normal),
        // Both sides of a loop on a sphere are bounded, so the loops choose
        // the region and can contradict nothing.
        FaceSurface::Sphere(_) => Ok(LoopSense::Undecided),
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Torus(_) => curved_loop_sense(topo, face_id),
    }
}

fn planar_loop_sense(
    topo: &Topology,
    face_id: FaceId,
    normal: Vec3,
) -> Result<LoopSense, OperationsError> {
    /// Below this fraction of the squared perimeter the enclosed area is
    /// rounding, not turning.
    const MIN_AREA_FRACTION: f64 = 1e-9;

    let polygon = remus_check::util::face_trim_outer_polygon(topo, face_id)?;
    let (twice_area, perimeter) = turning(&polygon, normal);
    let floor = perimeter * perimeter * MIN_AREA_FRACTION;
    if !twice_area.is_finite() || twice_area.abs() <= floor {
        return Ok(LoopSense::Undecided);
    }
    // A hole at least as large as the outer loop is the outer loop: the face
    // calls the wrong one its boundary, and that one's turning says nothing.
    for hole in remus_check::util::face_trim_hole_polygons(topo, face_id)? {
        let enclosed = turning(&hole, normal).0.abs();
        if enclosed.is_nan() || enclosed >= twice_area.abs() {
            return Ok(LoopSense::Undecided);
        }
    }
    Ok(if twice_area > 0.0 {
        LoopSense::Agrees
    } else {
        LoopSense::Contradicts
    })
}

/// Twice the area `polygon` encloses, counter-clockwise about `normal`, and
/// its perimeter.
fn turning(polygon: &[Point3], normal: Vec3) -> (f64, f64) {
    let Some(&origin) = polygon.first() else {
        return (0.0, 0.0);
    };
    let mut twice_area = 0.0;
    let mut perimeter = 0.0;
    for (index, &point) in polygon.iter().enumerate() {
        let next = polygon[(index + 1) % polygon.len()];
        twice_area += (point - origin).cross(next - origin).dot(normal);
        perimeter += (next - point).length();
    }
    (twice_area, perimeter)
}

fn curved_loop_sense(topo: &Topology, face_id: FaceId) -> Result<LoopSense, OperationsError> {
    let uses = face_edge_uses(topo, face_id)?;
    let mut counts: DetHashMap<EdgeId, usize> = DetHashMap::default();
    for &(edge, _) in &uses {
        *counts.entry(edge).or_default() += 1;
    }
    let mut trim = None;
    let mut verdict = LoopSense::Undecided;
    let mut decided = 0;
    // A seam bounds the face on neither side.
    let candidates: Vec<(EdgeId, bool)> = uses
        .iter()
        .filter(|(edge, _)| counts.get(edge) == Some(&1))
        .copied()
        .take(MAX_PROBED_EDGES)
        .collect();
    let wanted = PROBES_WANTED.min(candidates.len());
    for (edge, forward) in candidates {
        let trim = match &mut trim {
            Some(trim) => trim,
            // A trim that cannot be read decides nothing.
            slot @ None => match PreparedFaceTrim::new(topo, face_id) {
                Ok(prepared) => slot.insert(prepared),
                Err(_) => return Ok(LoopSense::Undecided),
            },
        };
        let probed = probe_edge(topo, face_id, trim, edge, forward)?;
        if probed == LoopSense::Undecided {
            continue;
        }
        if verdict != LoopSense::Undecided && verdict != probed {
            return Ok(LoopSense::Undecided);
        }
        verdict = probed;
        decided += 1;
        if decided == wanted {
            return Ok(verdict);
        }
    }
    Ok(LoopSense::Undecided)
}

/// The middle of a boundary edge, seen from the face.
struct EdgeProbe {
    /// The edge's middle point.
    middle: Point3,
    /// Unit direction in the surface, square to the edge, to the left of its
    /// traversal about the surface normal.
    left: Vec3,
    /// Largest distance from the middle to the edge's quarter points.
    extent: f64,
}

impl EdgeProbe {
    fn read(
        topo: &Topology,
        surface: &FaceSurface,
        edge: EdgeId,
        forward: bool,
    ) -> Result<Option<Self>, OperationsError> {
        let edge = topo.edge(edge)?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Ok((first, last)) = edge.strict_domain() else {
            return Ok(None);
        };
        let at = |fraction: f64| (last - first).mul_add(fraction, first);
        let evaluate = |t: f64| edge.curve().evaluate_with_endpoints(t, start, end);
        let middle = evaluate(at(0.5));
        let extent = (evaluate(at(0.25)) - middle)
            .length()
            .max((evaluate(at(0.75)) - middle).length());
        let direction = if (last > first) == forward { 1.0 } else { -1.0 };
        let tangent = edge.curve().tangent_with_endpoints(at(0.5), start, end) * direction;
        let Some((_, normal)) = foot_and_normal(surface, middle) else {
            return Ok(None);
        };
        let Ok(left) = normal.cross(tangent).normalize() else {
            return Ok(None);
        };
        Ok((extent.is_finite() && extent > 0.0).then_some(Self {
            middle,
            left,
            extent,
        }))
    }

    /// A point of the face beside the edge, and the surface's normal there.
    fn inside(&self, trim: &PreparedFaceTrim<'_>, surface: &FaceSurface) -> Option<(Point3, Vec3)> {
        let point = PROBE_STEPS.into_iter().find_map(|step| {
            let offset = self.left * (self.extent * step);
            [self.middle + offset, self.middle - offset]
                .into_iter()
                .find(|&point| holds(trim, surface, point) == Some(true))
        })?;
        foot_and_normal(surface, point)
    }
}

/// The surface point nearest `point`, and the surface's normal there.
fn foot_and_normal(surface: &FaceSurface, point: Point3) -> Option<(Point3, Vec3)> {
    if let FaceSurface::Plane { normal, d } = surface {
        let normal = normal.normalize().ok()?;
        let offset = (point - Point3::new(0.0, 0.0, 0.0)).dot(normal) - d;
        return Some((point - normal * offset, normal));
    }
    let (u, v) = surface.project_point(point)?;
    Some((surface.evaluate(u, v)?, surface.normal(u, v)))
}

/// Whether the face's trim holds the surface point nearest `point`.
fn holds(trim: &PreparedFaceTrim<'_>, surface: &FaceSurface, point: Point3) -> Option<bool> {
    trim.contains(foot_and_normal(surface, point)?.0).ok()
}

/// Which side of `edge`, traversed `forward` or not, the face lies on.
fn probe_edge(
    topo: &Topology,
    face_id: FaceId,
    trim: &PreparedFaceTrim<'_>,
    edge: EdgeId,
    forward: bool,
) -> Result<LoopSense, OperationsError> {
    let surface = topo.face(face_id)?.surface();
    let Some(probe) = EdgeProbe::read(topo, surface, edge, forward)? else {
        return Ok(LoopSense::Undecided);
    };
    for step in PROBE_STEPS {
        let offset = probe.left * (probe.extent * step);
        match (
            holds(trim, surface, probe.middle + offset),
            holds(trim, surface, probe.middle - offset),
        ) {
            (Some(true), Some(false)) => return Ok(LoopSense::Agrees),
            (Some(false), Some(true)) => return Ok(LoopSense::Contradicts),
            _ => {}
        }
    }
    Ok(LoopSense::Undecided)
}

/// Every edge use of the face's loops, with the direction as stored.
fn face_edge_uses(
    topo: &Topology,
    face_id: FaceId,
) -> Result<Vec<(EdgeId, bool)>, OperationsError> {
    let mut uses = Vec::new();
    for &loop_id in topo.face(face_id)?.boundary_loops() {
        for &coedge_id in topo.face_loop(loop_id)?.coedges() {
            let coedge = topo.coedge(coedge_id)?;
            uses.push((coedge.edge(), coedge.is_forward()));
        }
    }
    Ok(uses)
}

/// Faces tried, at most, to place one group of related faces.
const MAX_ANCHORS: usize = 4;

/// Faces of a body placed one by one, at most, where their neighbours relate
/// them inconsistently.
const MAX_SINGLE_ANCHORS: usize = 256;

/// What placing the faces of one body may still cost.
///
/// Every probe classifies two points, and each reads every face of the body
/// at least once, so a body of many unrelated groups would cost the square of
/// its faces. Bodies of real files hold a few groups: their lumps and voids.
#[derive(Debug, Clone, Copy)]
struct ProbeBudget {
    probes: usize,
    face_visits: usize,
}

impl ProbeBudget {
    const FULL: Self = Self {
        probes: 1 << 12,
        face_visits: 1 << 25,
    };

    /// Pay for one probe of a body of `faces` faces; `false` once spent.
    fn take(&mut self, faces: usize) -> bool {
        if let (Some(probes), Some(face_visits)) = (
            self.probes.checked_sub(1),
            self.face_visits.checked_sub(faces),
        ) {
            *self = Self {
                probes,
                face_visits,
            };
            return true;
        }
        self.probes = 0;
        false
    }

    const fn is_spent(self) -> bool {
        self.probes == 0
    }
}

/// Two edges, each bounding one face, that lie on each other over the same
/// stretch: the faces meet there as they would along one shared edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JoinedEdges {
    /// The two edges.
    pub edges: [EdgeId; 2],
    /// Whether both run the same way along that stretch.
    pub same_way: bool,
}

/// What [`inward_faces`] found.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct InwardFaces {
    /// Faces whose normal points into the material, in face order.
    pub inward: Vec<FaceId>,
    /// Faces whose normal could not be placed either way, or was not reached
    /// within the work one body may cost, in face order.
    pub undecided: Vec<FaceId>,
}

/// The faces of a closed solid whose normal points into its material.
///
/// Cavity walls count as every other face does: their normals point out of
/// the material, into the void.
///
/// The body must be closed. A ray leaves an open one through the gap, and
/// its parity then says nothing; callers check the edges first.
///
/// # Errors
///
/// Returns an error if an entity the solid refers to is missing.
pub fn inward_faces(topo: &Topology, solid: SolidId) -> Result<InwardFaces, OperationsError> {
    inward_faces_joined(topo, solid, &[])
}

/// [`inward_faces`] where some faces meet along edges of their own.
///
/// `joined` names the pairs of edges that stand for one shared edge. Faces it
/// leaves out are placed one group at a time, which costs far more.
///
/// # Errors
///
/// Returns an error if an entity the solid refers to is missing.
pub fn inward_faces_joined(
    topo: &Topology,
    solid: SolidId,
    joined: &[JoinedEdges],
) -> Result<InwardFaces, OperationsError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut senses = Vec::with_capacity(faces.len());
    // Each edge's uses by the faces: the face's index, and the direction the
    // face's NORMAL asks of the edge, whatever its loops say.
    let mut edge_uses: DetHashMap<EdgeId, Vec<(usize, bool)>> = DetHashMap::default();
    for (index, &face_id) in faces.iter().enumerate() {
        let sense = face_loop_sense(topo, face_id)?;
        let turned = topo.face(face_id)?.is_reversed() != (sense == LoopSense::Contradicts);
        for (edge, forward) in face_edge_uses(topo, face_id)? {
            edge_uses
                .entry(edge)
                .or_default()
                .push((index, forward != turned));
        }
        senses.push(sense);
    }
    // A sphere's loops choose its region, so its normal always fits them. Any
    // other undecided face relates to nothing.
    let mut related = Vec::with_capacity(faces.len());
    for (&face_id, &sense) in faces.iter().zip(&senses) {
        related.push(
            sense != LoopSense::Undecided
                || matches!(topo.face(face_id)?.surface(), FaceSurface::Sphere(_)),
        );
    }
    let mut neighbours: Vec<Vec<(usize, bool)>> = vec![Vec::new(); faces.len()];
    let mut relate = |(a, a_forward): (usize, bool), (b, b_forward): (usize, bool)| {
        if a != b && related[a] && related[b] {
            // Two outward (or two inward) normals ask opposite directions of
            // the edge between them.
            let alike = a_forward != b_forward;
            neighbours[a].push((b, alike));
            neighbours[b].push((a, alike));
        }
    };
    for uses in edge_uses.values() {
        if let [a, b] = uses[..] {
            relate(a, b);
        }
    }
    for pair in joined {
        let [a, b] = pair.edges.map(|edge| edge_uses.get(&edge));
        if let (Some(&[a]), Some(&[(b, b_forward)])) = (a.map(Vec::as_slice), b.map(Vec::as_slice))
        {
            relate(a, (b, b_forward == pair.same_way));
        }
    }

    let mut placer = NormalPlacer {
        topo,
        solid,
        classifier: None,
        budget: ProbeBudget::FULL,
    };
    let mut verdicts: Vec<Option<bool>> = vec![None; faces.len()];
    let mut group_of: Vec<Option<bool>> = vec![None; faces.len()];
    let mut singles = 0;
    for seed in 0..faces.len() {
        if group_of[seed].is_some() || !related[seed] {
            continue;
        }
        // Every face reached, with whether its normal faces as the seed's.
        group_of[seed] = Some(true);
        let mut group = vec![seed];
        let mut queue = VecDeque::from([seed]);
        let mut consistent = true;
        while let Some(face) = queue.pop_front() {
            let own = group_of[face] == Some(true);
            for &(next, alike) in &neighbours[face] {
                match group_of[next] {
                    None => {
                        group_of[next] = Some(own == alike);
                        group.push(next);
                        queue.push_back(next);
                    }
                    Some(side) => consistent &= side == (own == alike),
                }
            }
        }
        // The edges were visited in no fixed order; the faces are, from here.
        group.compact_sort_unstable();
        if consistent {
            // Planar faces first: their probe points are exact.
            let planar = |face: &&usize| {
                topo.face(faces[**face])
                    .is_ok_and(|face| face.surface().is_planar())
            };
            let anchors = group
                .iter()
                .filter(planar)
                .chain(group.iter().filter(|face| !planar(face)));
            for &anchor in anchors.take(MAX_ANCHORS) {
                if let Some(outward) = placer.points_outward(faces[anchor])? {
                    let seed_outward = outward == (group_of[anchor] == Some(true));
                    for &face in &group {
                        verdicts[face] = Some((group_of[face] == Some(true)) == seed_outward);
                    }
                    break;
                }
            }
        } else {
            for &face in &group {
                if singles == MAX_SINGLE_ANCHORS {
                    break;
                }
                singles += 1;
                verdicts[face] = placer.points_outward(faces[face])?;
            }
        }
    }
    let mut found = InwardFaces::default();
    for (&face_id, verdict) in faces.iter().zip(verdicts) {
        match verdict {
            Some(true) => {}
            Some(false) => found.inward.push(face_id),
            None => found.undecided.push(face_id),
        }
    }
    Ok(found)
}

/// Classifies points beside faces, preparing the body on first use.
struct NormalPlacer<'a> {
    topo: &'a Topology,
    solid: SolidId,
    classifier: Option<PreparedSolid<'a>>,
    budget: ProbeBudget,
}

impl NormalPlacer<'_> {
    /// Whether the face's normal points out of the material: the point just
    /// before the face is outside and the one just behind it inside. `None`
    /// where no pair of points says so either way.
    ///
    /// Only a pair with this face alone between its points can tell. Beside a
    /// thin wall or gap a step may pass the next face too, and the two points
    /// then say the opposite; a shorter step is tried instead.
    fn points_outward(&mut self, face_id: FaceId) -> Result<Option<bool>, OperationsError> {
        /// Distances stepped off the face, as fractions of the probed edge's
        /// extent. The step into the face is ten times the largest.
        const OFFSETS: [f64; 4] = [5e-3, 5e-4, 5e-5, 5e-6];
        /// Interior points tried on one face.
        const MAX_POINTS: usize = 3;

        if self.budget.is_spent() {
            return Ok(None);
        }
        let topo = self.topo;
        let face = topo.face(face_id)?;
        let surface = face.surface();
        let Ok(trim) = PreparedFaceTrim::new(topo, face_id) else {
            return Ok(None);
        };
        if self.classifier.is_none() {
            let Ok(prepared) = PreparedSolid::prepare(topo, self.solid) else {
                return Ok(None);
            };
            self.classifier = Some(prepared);
        }
        let Some(classifier) = &self.classifier else {
            return Ok(None);
        };
        let options = ClassifyOptions::default();
        let mut points = 0;
        for (edge, forward) in face_edge_uses(topo, face_id)?
            .into_iter()
            .take(MAX_PROBED_EDGES)
        {
            let Some(probe) = EdgeProbe::read(topo, surface, edge, forward)? else {
                continue;
            };
            let Some((foot, normal)) = probe.inside(&trim, surface) else {
                continue;
            };
            let outward = if face.is_reversed() { -normal } else { normal };
            for offset in OFFSETS {
                if !self.budget.take(classifier.face_count()) {
                    return Ok(None);
                }
                let step = outward * (probe.extent * offset);
                let (front, back) = (foot + step, foot - step);
                if faces_between(classifier, front, back, -outward) != Some(1) {
                    continue;
                }
                let sides = (
                    classifier.classify_point(front, &options),
                    classifier.classify_point(back, &options),
                );
                match sides {
                    (Ok(PointClassification::Outside), Ok(PointClassification::Inside)) => {
                        return Ok(Some(true));
                    }
                    (Ok(PointClassification::Inside), Ok(PointClassification::Outside)) => {
                        return Ok(Some(false));
                    }
                    _ => {}
                }
            }
            points += 1;
            if points == MAX_POINTS {
                break;
            }
        }
        Ok(None)
    }
}

/// Faces crossed on the way from `from` to `to`, which lies `along` it: those
/// a ray from the first point crosses and the same ray from the second does
/// not. `None` where a contact on the ray cannot be counted.
fn faces_between(solid: &PreparedSolid<'_>, from: Point3, to: Point3, along: Vec3) -> Option<u32> {
    let all = solid.count_ray_crossings(from, along).ok()?;
    all.checked_sub(solid.count_ray_crossings(to, along).ok()?)
}

#[cfg(test)]
mod tests {
    use super::ProbeBudget;

    #[test]
    fn a_budget_is_spent_by_probes_or_by_faces_read() {
        let mut budget = ProbeBudget::FULL;
        let probes = (0..10_000).take_while(|_| budget.take(6)).count();
        assert_eq!((probes, budget.is_spent()), (1 << 12, true));

        let mut budget = ProbeBudget::FULL;
        let probes = (0..10_000).take_while(|_| budget.take(1 << 20)).count();
        assert_eq!((probes, budget.is_spent()), (32, true));
        assert!(!budget.take(1));
    }
}
