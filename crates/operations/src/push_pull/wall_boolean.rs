//! The second verify-after rung of a partial boss-wall resize: the boolean
//! construction of the resized wall, for edits whose result does not have
//! the source's topology, accepted only when it matches the edit's reading
//! point by point.
//!
//! The first rung ([`super::wall_witness`]) rebuilds the wall keeping every
//! face, edge and vertex, so it cannot express a resize that changes the
//! topology: a boss wall tangent to a block side, which pinches the block's
//! top into two faces and pokes through or leaves the side as it grows or
//! shrinks; a growing wall that swallows an exposed block corner; a boss
//! centred on a side plane that grows past a second one. Those edits have a
//! result (a part built fresh at the new radius has one), so the refusal is
//! a capability gap, not a limit.
//!
//! This rung takes the witness's boolean construction as the candidate:
//! strip the old boss, fuse the cylinder at the new radius, unify. It
//! states the edit's reading as a set, `E = (S \ X) ∪ N`: the source `S`,
//! less the old boss `X` (the cylinder of the old radius over the wall's
//! levels, outside the prism behind the wall's side planes), with the
//! cylinder `N` of the new radius over the same levels. The candidate is
//! accepted only when it agrees with `E` on every sampled point, read
//! without the boolean engine: membership in `S` by the source's exact
//! classifier and point-to-solid distance, membership in `X` and `N` in
//! closed form. The checks:
//!
//! - **Soundness.** The candidate is strictly valid, meshes closed and
//!   manifold, and has as many shells as the source, each connected (a
//!   shrink that leaves the boss detached from its block has two lumps).
//! - **Its surface lies on `E`'s.** Every surface point of the candidate
//!   (B-rep vertices, three points per edge, strided mesh vertices) lies
//!   within the band of the boundary of `S`, `X` or `N`, and is not
//!   decidedly inside or outside `E`.
//! - **`E`'s surface lies on it.** Every source surface point decidedly
//!   clear of `X` and `N`, and points sampled on `N`'s wall and caps and on
//!   the prism's planes and caps inside the old boss wherever those bound
//!   `E`, lie within the band of the candidate's boundary.
//! - **Material.** Points offset to either side of both bodies' meshes and
//!   of `N`'s wall are in the candidate exactly when they are in `E`,
//!   wherever both readings are decided.
//!
//! The reading is the witness's own (the first rung's argument): material
//! behind the side planes stays, the rest within the old wall is the boss.
//! It holds for a boss whose wall meets only sharp planes along or across
//! its axis. A wall neighbour that is any other surface, or a blend (a seam
//! chamfer, the end cap of a chamfer run into the wall), would be re-solved
//! by a fresh part where the boolean keeps it, so the rung declines it. Any
//! source material the strip's slightly wider reach takes that is not the
//! boss leaves source points off the candidate.
//!
//! The rung runs only on the plain resize: the journaled one reports a
//! one-to-one face map, which a topology change does not have.

use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::explorer::face_edges;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::wall_witness::{Reading, build_witness};
use crate::tessellate::{TriangleMesh, tessellate_solid};
use crate::verify_after::{
    BoundaryGauge, DEFLECTION_REL, Disagreement, SURFACE_ABS, SURFACE_REL, diagonal, disagree,
    sound, surface_points,
};

/// A point is decidedly inside or outside a region only when it stands this
/// many bands from its boundary.
const DECIDE_BANDS: f64 = 16.0;
/// Probes stand this many mesh deflections off a surface.
const PROBE_DEFLECTIONS: f64 = 10.0;
/// At most this many mesh vertices of each body are probed.
const PROBES_PER_BODY: usize = 300;
/// Every this many samples of the new cylinder's wall is probed.
const PROBE_WALL_STRIDE: usize = 4;
/// Samples of the new cylinder's wall: angles and levels.
const WALL_ANGLES: usize = 64;
const WALL_LEVELS: usize = 9;
/// Samples of each of the new cylinder's caps, and of the prism's caps
/// inside the old wall: rings and angles.
const CAP_RINGS: usize = 6;
const CAP_ANGLES: usize = 32;
/// Samples of each prism plane inside the old wall: along it, and levels.
const PLANE_STEPS: usize = 24;
const PLANE_LEVELS: usize = 8;

/// Build the resize of the outward partial wall `face` of `solid` to
/// `new_radius` with the boolean engine, on a private arena, and accept it
/// only when it matches the edit's reading. See the module docs.
pub(super) fn boolean_rung(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
    seed: u64,
) -> Result<(Topology, SolidId), Disagreement> {
    sharp_sides_and_caps(source, solid, face, cylinder)?;
    let (topo, result, reading) = build_witness(source, solid, face, cylinder, new_radius)?;
    connected_like_source(source, solid, &topo, result)?;
    matches_reading(source, solid, &topo, result, &reading, seed)?;
    Ok((topo, result))
}

/// Every face across an edge of the wall is a sharp plane along the axis (a
/// side) or across it (a cap).
fn sharp_sides_and_caps(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
) -> Result<(), Disagreement> {
    let angular = Tolerance::new().angular;
    let axis = super::unit(cylinder.axis())?;
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let mut checked = std::collections::BTreeSet::new();
    for edge in face_edges(topo, face)? {
        for &neighbour in adjacency.faces_for_edge(edge) {
            if neighbour == face || !checked.insert(neighbour.index()) {
                continue;
            }
            let data = topo.face(neighbour)?;
            let (FaceSurface::Plane { .. }, Some(normal)) =
                (data.surface(), data.effective_plane_normal())
            else {
                return disagree("a wall neighbour is not planar");
            };
            let along = super::unit(normal)?.dot(axis).abs();
            if along > angular && along < 1.0 - angular {
                return disagree("a wall neighbour plane is neither along nor across the axis");
            }
            if super::blend_support::is_blend_support(topo, solid, &adjacency, neighbour) {
                return disagree("a wall neighbour is a blend");
            }
        }
    }
    Ok(())
}

/// The candidate has as many shells as the source, and each is one
/// edge-connected piece.
fn connected_like_source(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    result: SolidId,
) -> Result<(), Disagreement> {
    let shells = |topo: &Topology, solid: SolidId| -> Result<Vec<_>, Disagreement> {
        let data = topo.solid(solid)?;
        Ok(std::iter::once(data.outer_shell())
            .chain(data.inner_shells().iter().copied())
            .collect())
    };
    let result_shells = shells(topo, result)?;
    if result_shells.len() != shells(source, solid)?.len() {
        return disagree("the result has a different number of shells");
    }
    for shell in result_shells {
        let faces = topo.shell(shell)?.faces().to_vec();
        if faces.is_empty() {
            return disagree("the result has an empty shell");
        }
        // Union-find over faces sharing an edge.
        let mut parent: Vec<usize> = (0..faces.len()).collect();
        let mut owner = std::collections::BTreeMap::<usize, usize>::new();
        for (index, &face) in faces.iter().enumerate() {
            for edge in face_edges(topo, face)? {
                if let Some(&other) = owner.get(&edge.index()) {
                    let (a, b) = (root(&mut parent, index), root(&mut parent, other));
                    parent[a] = b;
                } else {
                    owner.insert(edge.index(), index);
                }
            }
        }
        let first = root(&mut parent, 0);
        if (1..faces.len()).any(|index| root(&mut parent, index) != first) {
            return disagree("a shell of the result is in pieces");
        }
    }
    Ok(())
}

/// The root of `index` in a union-find forest, halving paths on the way.
fn root(parent: &mut [usize], mut index: usize) -> usize {
    while parent[index] != index {
        parent[index] = parent[parent[index]];
        index = parent[index];
    }
    index
}

/// Which side of a region a point is on, when that is decided.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Side {
    In,
    Out,
    Near,
}

/// The side of a region from a signed-distance bound (negative inside) whose
/// magnitude never exceeds the true distance to the region's boundary.
fn side(signed: f64, decide: f64) -> Side {
    if signed < -decide {
        Side::In
    } else if signed > decide {
        Side::Out
    } else {
        Side::Near
    }
}

/// The side of `E = (S \ X) ∪ N` from the sides of `S`, `X` and `N`.
const fn reading_side(s: Side, x: Side, n: Side) -> Side {
    match (s, x, n) {
        (_, _, Side::In) | (Side::In, Side::Out, _) => Side::In,
        (Side::Out, _, Side::Out) | (_, Side::In, Side::Out) => Side::Out,
        _ => Side::Near,
    }
}

/// The reading's closed-form regions.
struct Regions<'a> {
    reading: &'a Reading,
}

impl Regions<'_> {
    /// `(x, y, w)` in the wall's frame.
    fn local(&self, point: Point3) -> [f64; 3] {
        let d = point - self.reading.origin;
        [
            d.dot(self.reading.u),
            d.dot(self.reading.v),
            d.dot(self.reading.axis),
        ]
    }

    fn world(&self, [x, y, w]: [f64; 3]) -> Point3 {
        self.reading.origin + self.reading.u * x + self.reading.v * y + self.reading.axis * w
    }

    /// Signed distance to a capped cylinder about the axis, exact.
    fn capped(&self, [x, y, w]: [f64; 3], radius: f64) -> f64 {
        let [lo, hi] = self.reading.levels;
        let radial = x.hypot(y) - radius;
        let axial = (lo - w).max(w - hi);
        if radial <= 0.0 && axial <= 0.0 {
            radial.max(axial)
        } else {
            radial.max(0.0).hypot(axial.max(0.0))
        }
    }

    /// `N`: exact.
    fn new_cylinder(&self, local: [f64; 3]) -> f64 {
        self.capped(local, self.reading.new_radius)
    }

    /// The prism: exact inside, at most the distance outside. `None` when
    /// the wall has no sides.
    fn prism(&self, [x, y, w]: [f64; 3]) -> Option<f64> {
        let prism = self.reading.prism.as_ref()?;
        let [lo, hi] = prism.levels;
        Some(
            prism
                .planes
                .iter()
                .map(|&[nu, nv, offset]| nu.mul_add(x, nv * y) - offset)
                .fold((lo - w).max(w - hi), f64::max),
        )
    }

    /// `X`, the old boss less the prism: a signed bound whose magnitude is at
    /// most the distance to its boundary.
    fn old_boss(&self, local: [f64; 3]) -> f64 {
        let cylinder = self.capped(local, self.reading.radius);
        self.prism(local)
            .map_or(cylinder, |prism| cylinder.max(-prism))
    }
}

/// Reads of the source: an upper bound on the distance to its boundary, and
/// its side where decided.
struct SourceReader<'a> {
    gauge: BoundaryGauge<'a>,
    classifier: PreparedSolid<'a>,
    options: ClassifyOptions,
    band: f64,
    decide: f64,
}

impl SourceReader<'_> {
    fn side(&mut self, point: Point3) -> Result<Side, Disagreement> {
        let distance = self.gauge.distance(point)?;
        self.side_at(point, distance)
    }

    /// [`Self::side`], with the gauge's `distance` for `point` already read.
    fn side_at(&self, point: Point3, distance: f64) -> Result<Side, Disagreement> {
        // The gauge's reading may stand a nudge (a tenth of the band) above
        // the distance; take it off twice over before deciding.
        if distance - 0.2 * self.band <= self.decide {
            return Ok(Side::Near);
        }
        Ok(
            match self
                .classifier
                .classify_point(point, &self.options)
                .map_err(|error| Disagreement(format!("classification failed: {error}")))?
            {
                PointClassification::Inside => Side::In,
                PointClassification::Outside => Side::Out,
                PointClassification::OnBoundary => Side::Near,
            },
        )
    }
}

/// The candidate's surface is the boundary of `E`, and its material is
/// `E`'s, at every sampled point. See the module docs.
#[allow(clippy::too_many_lines)]
fn matches_reading(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    result: SolidId,
    reading: &Reading,
    seed: u64,
) -> Result<(), Disagreement> {
    let part = diagonal(topo, result)?.max(diagonal(source, solid)?);
    let deflection = part * DEFLECTION_REL;
    let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
    let decide = DECIDE_BANDS * band;
    let result_mesh = sound(topo, result, deflection, "the result")?;
    let source_mesh = tessellate_solid(source, solid, deflection)?;
    let regions = Regions { reading };
    let options = ClassifyOptions {
        tolerance: band,
        ..ClassifyOptions::default()
    };
    let mut source_reader = SourceReader {
        gauge: BoundaryGauge::new(source, solid, band)?,
        classifier: PreparedSolid::prepare(source, solid)
            .map_err(|error| Disagreement(format!("classifier preparation failed: {error}")))?,
        options: options.clone(),
        band,
        decide,
    };
    let mut result_reader = SourceReader {
        gauge: BoundaryGauge::new(topo, result, band)?,
        classifier: PreparedSolid::prepare(topo, result)
            .map_err(|error| Disagreement(format!("classifier preparation failed: {error}")))?,
        options,
        band,
        decide,
    };

    // The candidate's surface lies on E's.
    for point in surface_points(topo, result, &result_mesh, seed)? {
        let local = regions.local(point);
        let (n, x) = (regions.new_cylinder(local), regions.old_boss(local));
        let to_source = source_reader.gauge.distance(point)?;
        if to_source > band && n.abs() > band && x.abs() > band {
            return disagree(format!(
                "a result surface point lies off the edit's boundary ({:e})",
                to_source.min(n.abs()).min(x.abs())
            ));
        }
        let s = source_reader.side_at(point, to_source)?;
        match reading_side(s, side(x, decide), side(n, decide)) {
            Side::In => return disagree("a result surface point lies inside the edit's body"),
            Side::Out => return disagree("a result surface point lies outside the edit's body"),
            Side::Near => {}
        }
    }

    // E's surface lies on the candidate's.
    let mut covered = |point: Point3, what: &str| -> Result<(), Disagreement> {
        let distance = result_reader.gauge.distance(point)?;
        if distance > band {
            return disagree(format!(
                "a point of the edit's boundary on {what} lies off the result ({distance:e})"
            ));
        }
        Ok(())
    };
    for point in surface_points(source, solid, &source_mesh, seed ^ 0x5EED)? {
        let local = regions.local(point);
        if regions.old_boss(local) > decide && regions.new_cylinder(local) > decide {
            covered(point, "the source")?;
        }
    }
    let [lo, hi] = reading.levels;
    #[allow(clippy::cast_precision_loss)]
    let phase = (seed % 997) as f64 / 997.0;
    #[allow(clippy::cast_precision_loss)]
    let fraction = |index: usize, count: usize| (index as f64 + 0.5) / count as f64;
    let at_angle = |radius: f64, angle: f64, w: f64| {
        let (sin, cos) = angle.sin_cos();
        [radius * cos, radius * sin, w]
    };
    let mut new_boundary: Vec<[f64; 3]> = Vec::new();
    for angle in 0..WALL_ANGLES {
        #[allow(clippy::cast_precision_loss)]
        let theta = std::f64::consts::TAU * (angle as f64 + phase) / WALL_ANGLES as f64;
        for level in 0..WALL_LEVELS {
            let w = (hi - lo).mul_add(fraction(level, WALL_LEVELS), lo);
            new_boundary.push(at_angle(reading.new_radius, theta, w));
        }
    }
    let disc = |radius: f64, w: f64, out: &mut Vec<[f64; 3]>| {
        for ring in 0..CAP_RINGS {
            for angle in 0..CAP_ANGLES {
                #[allow(clippy::cast_precision_loss)]
                let theta = std::f64::consts::TAU * (angle as f64 + phase) / CAP_ANGLES as f64;
                out.push(at_angle(radius * fraction(ring, CAP_RINGS), theta, w));
            }
        }
    };
    disc(reading.new_radius, lo, &mut new_boundary);
    disc(reading.new_radius, hi, &mut new_boundary);
    for &local in &new_boundary {
        // On N's boundary; on E's unless S \ X fills the other side.
        let point = regions.world(local);
        let s = source_reader.side(point)?;
        let x = side(regions.old_boss(local), decide);
        if s == Side::Out || x == Side::In {
            covered(point, "the new wall")?;
        }
    }
    if let Some(prism) = &reading.prism {
        let mut prism_boundary: Vec<[f64; 3]> = Vec::new();
        let [p_lo, p_hi] = prism.levels;
        let (w0, w1) = (p_lo.max(lo), p_hi.min(hi));
        for &[nu, nv, offset] in &prism.planes {
            if offset.abs() >= reading.radius || w1 <= w0 {
                continue;
            }
            let half = reading
                .radius
                .mul_add(reading.radius, -offset * offset)
                .sqrt();
            for step in 0..PLANE_STEPS {
                let t = half * fraction(step, PLANE_STEPS).mul_add(2.0, -1.0);
                for level in 0..PLANE_LEVELS {
                    let w = (w1 - w0).mul_add(fraction(level, PLANE_LEVELS), w0);
                    prism_boundary.push([
                        nu.mul_add(offset, -nv * t),
                        nv.mul_add(offset, nu * t),
                        w,
                    ]);
                }
            }
        }
        for level in [p_lo, p_hi] {
            if level > lo + decide && level < hi - decide {
                disc(reading.radius, level, &mut prism_boundary);
            }
        }
        for &local in &prism_boundary {
            // On the prism's boundary inside the old wall: on X's, and on
            // E's where the source fills the prism's side and N does not
            // reach.
            let Some(inside) = regions.prism(local) else {
                continue;
            };
            if inside.abs() > band
                || regions.capped(local, reading.radius) > -decide
                || side(regions.new_cylinder(local), decide) != Side::Out
            {
                continue;
            }
            let point = regions.world(local);
            if source_reader.side(point)? == Side::In {
                covered(point, "the old boss's sides")?;
            }
        }
    }

    // Material agrees on both sides of both surfaces.
    let step = PROBE_DEFLECTIONS * deflection;
    let mut probes: Vec<Point3> = Vec::new();
    let mut offsets = |mesh: &TriangleMesh, seed: u64| {
        let stride = mesh.positions.len().div_ceil(PROBES_PER_BODY).max(1);
        #[allow(clippy::cast_possible_truncation)]
        let first = (seed % stride as u64) as usize;
        for (point, normal) in mesh
            .positions
            .iter()
            .zip(&mesh.normals)
            .skip(first)
            .step_by(stride)
        {
            if let Ok(normal) = normal.normalize() {
                probes.push(*point + normal * step);
                probes.push(*point - normal * step);
            }
        }
    };
    offsets(&result_mesh, seed);
    offsets(&source_mesh, seed.rotate_left(17));
    for &[x, y, w] in new_boundary
        .iter()
        .take(WALL_ANGLES * WALL_LEVELS)
        .step_by(PROBE_WALL_STRIDE)
    {
        let radial = Vec3::new(x, y, 0.0)
            .normalize()
            .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
        for sign in [1.0, -1.0] {
            let [dx, dy, _] = [radial.x() * step * sign, radial.y() * step * sign, 0.0];
            probes.push(regions.world([x + dx, y + dy, w]));
        }
    }
    for point in probes {
        let local = regions.local(point);
        let x = side(regions.old_boss(local), decide);
        let n = side(regions.new_cylinder(local), decide);
        // The source is read only where X and N leave the side open.
        let expected = match reading_side(Side::Near, x, n) {
            Side::Near => reading_side(source_reader.side(point)?, x, n),
            decided => decided,
        };
        if expected == Side::Near {
            continue;
        }
        let actual = result_reader.side(point)?;
        if actual != Side::Near && actual != expected {
            return disagree(format!(
                "the result has {} material at a probe where the edit's reading has {}",
                if actual == Side::In { "" } else { "no" },
                if expected == Side::In { "some" } else { "none" },
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::{Side, build_witness, matches_reading, reading_side, side};
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cylinder};
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;
    use remus_topology::Topology;
    use remus_topology::explorer::solid_faces;
    use remus_topology::face::{FaceId, FaceSurface};
    use remus_topology::solid::SolidId;

    /// The generator's seed 77: a block at (−37, 25) of 66.5 × 42 × 30 and a
    /// boss of r5.25 at (−37.5, 30.25), just outside the block's corner.
    fn seed_77(topo: &mut Topology) -> (SolidId, FaceId) {
        let block = make_box(topo, 66.5, 42.0, 30.0).unwrap();
        transform_solid(topo, block, &Mat4::translation(-37.0, 25.0, 0.0)).unwrap();
        let boss = make_cylinder(topo, 5.25, 30.0).unwrap();
        transform_solid(topo, boss, &Mat4::translation(-37.5, 30.25, 0.0)).unwrap();
        let body = crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
        crate::heal::unify_faces_checked(topo, body).unwrap();
        let wall = solid_faces(topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        (body, wall)
    }

    /// The check accepts the boolean construction of the edit it reads, and
    /// declines a candidate that differs from the reading: the construction
    /// at a radius 0.05 off, the unchanged source, and the construction less
    /// a 1 × 1 × 1 block corner far from the boss.
    #[test]
    fn the_check_declines_candidates_off_the_reading() {
        let mut source = Topology::new();
        let (body, wall) = seed_77(&mut source);
        let FaceSurface::Cylinder(cylinder) = source.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let (topo, built, reading) = build_witness(&source, body, wall, &cylinder, 5.5).unwrap();
        matches_reading(&source, body, &topo, built, &reading, 7).unwrap();

        let (off, off_built, _) = build_witness(&source, body, wall, &cylinder, 5.55).unwrap();
        // A decline names the check that failed, never a reading that could
        // not run.
        let declined = |error: super::Disagreement| {
            assert!(
                error.0.contains("point") || error.0.contains("probe"),
                "{error:?}"
            );
        };
        declined(matches_reading(&source, body, &off, off_built, &reading, 7).unwrap_err());
        declined(matches_reading(&source, body, &source, body, &reading, 7).unwrap_err());

        let mut notched = Topology::new();
        let copy = crate::copy::copy_solid_between(&topo, &mut notched, built).unwrap();
        let corner = make_box(&mut notched, 1.0, 1.0, 1.0).unwrap();
        transform_solid(&mut notched, corner, &Mat4::translation(28.5, 66.0, 29.0)).unwrap();
        let notched_body = boolean(&mut notched, BooleanOp::Cut, copy, corner).unwrap();
        declined(matches_reading(&source, body, &notched, notched_body, &reading, 7).unwrap_err());
    }

    /// The sides of `E = (S \ X) ∪ N` follow the set algebra, and stay
    /// undecided when a deciding part is.
    #[test]
    fn reading_side_follows_the_set_algebra() {
        use Side::{In, Near, Out};
        assert_eq!(reading_side(Near, Near, In), In);
        assert_eq!(reading_side(In, Out, Out), In);
        assert_eq!(reading_side(In, In, Out), Out);
        assert_eq!(reading_side(Out, Near, Out), Out);
        assert_eq!(reading_side(In, Near, Out), Near);
        assert_eq!(reading_side(Near, Out, Out), Near);
        assert_eq!(reading_side(Out, Out, Near), Near);
        assert_eq!(side(-2.0, 1.0), In);
        assert_eq!(side(2.0, 1.0), Out);
        assert_eq!(side(0.5, 1.0), Near);
    }
}
