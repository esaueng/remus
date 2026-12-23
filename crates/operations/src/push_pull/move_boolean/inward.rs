//! The inward reading of the move rung: a planar face moved into the body
//! past a boss it used to bury, built with the boolean engine and accepted
//! only when it matches the reading point by point.
//!
//! The topology-preserving rebuild keeps every face, so it cannot move a
//! face into the body past a boss whose hidden part the move uncovers: the
//! boss's cap or wall then bounds the moved face, which it did not before,
//! and the rebuild refuses `unproven` ("swept face reaches nonadjacent face
//! … before completing the move", or "moved source vertex … does not lie on
//! every rebuilt incident edge" when the wall was tangent to the face). A
//! part built fresh with the face at its new place keeps the whole boss
//! (the boss pokes out of the moved face), so the refusal is a gap.
//!
//! **The reading.** Let the selected faces `F` lie on the plane `n·x = h₀`
//! (`n` their common outward normal) and move by `−d`, `d > 0`. The faces
//! across `F` are read as the outward move reads them
//! ([`super::read_section`]): sides (planes along `n` holding `F`), boss
//! walls (outward cylinders across `n`, not blends) and planes along `n`
//! notching `F`. The sides bound the prism `Q`, and the move empties the
//! slab `P = Q ∩ {h₀ − d ≤ n·x ≤ h₀}` but for the bosses it keeps:
//!
//! `E = S ∖ (P ∖ C)`,
//!
//! where `C` is the union of the *bosses* whose solid reaches into `P`. A
//! boss is read from a run of outward cylinder faces of the source on one
//! carrier whose levels along the axis overlap or meet: the solid cylinder
//! of that carrier between the lowest and highest levels the run reaches.
//! Coaxial walls apart along the axis are separate bosses, and the levels
//! between them are no boss's (the source shows no wall there). It is read
//! only when its
//! faces are bounded by rulings and by circles about its axis, and every
//! face across them is a plane along its axis (a block side cutting it) or
//! square to it (its cap, its foot, a block face it stands through), none
//! of them a blend: so the boss is a straight cylinder between two planes,
//! and its hidden part continues its visible one. `E ⊂ S` whatever `C` is,
//! so the move never adds material.
//!
//! The reading also requires:
//!
//! - **The slab is material.** No source face but `F` and the sides
//!   enters the open slab (decided from conservative face boxes; a face may
//!   touch it). So the interior of `P` is wholly inside the source (`F` has
//!   material behind it), and `C ∩ P` lies in the source.
//! - **The part of the section `F` leaves out lies in a boss.** On the
//!   moved plane the section is `F` and a part `L` (a boss's chord where its
//!   wall crosses `F`). Each trapezoid of `L` ([`super::left_out_trapezoids`])
//!   has its four corners in one boss's section, a convex set.
//! - **Notches are caps.** Every plane notching `F` is square to a boss's
//!   axis at one of its end levels.
//! - Every boss wall across `F` belongs to a boss read here.
//! - **Every boss reaching the slab is whole.** At both end levels every
//!   plane across its rim faces away from it (its cap, or the face its foot
//!   stands on). A boss whose rim meets a plane facing back along it (a boss
//!   rising out of the block's top) runs on hidden inside the source past
//!   that rim, where the source does not say how far: a fresh part keeps the
//!   whole boss, so the rung declines rather than guess its hidden end.
//!
//! **The candidate.** The source cut by the slab's prism less every boss, on
//! a private arena, finished as the outward rung finishes (unified, planes
//! unified, as cut), with split straight edges joined. A boss wall tangent
//! to a side or to the selection's plane would meet the tool along a line,
//! which the boolean engine does not resolve exactly; when the plain prism
//! fails, the prism is tried again with every such plane carried outward by
//! half its clearance to the source's other faces (`Reach`): past those
//! planes the source holds nothing but the bosses, so the cut is the same
//! set.
//!
//! **Acceptance.** As for the outward move: soundness (every edge on the
//! faces it bounds included), connectivity like the source, the
//! candidate's surface on `E`'s and `E`'s on the candidate's
//! (the moved floor of the slab outside every boss, the bosses' surfaces
//! inside the slab), material probes either side of both meshes and of
//! those surfaces, read with the source's exact classifier and distance and
//! `P` and `C` in closed form; and agreement under
//! [`crate::verify_after::bodies_agree`] with a witness built another way:
//! the prism raised past the selection's plane (the operands overlap where
//! the candidate's touch), the slab removed whole and each boss's part of
//! it fused back, or the slab cut in two layers.
//!
//! Where a face beside the slab stands nearer the plane the move ends on
//! than those probes can tell, the candidate also has to show the step
//! between the two ([`Steps`]): the exact boolean can run such planes
//! together, and it is the result that says whether it did.

use remus_math::compact_sort::{CollectBTreeSet, CompactSort};
use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::super::hull_sweep::FaceHull;
use super::{
    DECIDE_BANDS, DEFLECTION_REL, Descent, Disagreement, FACE_STEPS, Finish, PROBE_DEFLECTIONS,
    PROBE_FACE_STRIDE, PROBES_PER_BODY, SURFACE_ABS, SURFACE_REL, Side, Slab, SourceReader, Way,
    bodies_agree, cap_samples, connected_like_source, descent, diagonal, disagree, edges_on_faces,
    face_interior_points, face_triangles, fixed_vertices, gap, left_out_trapezoids, local_box,
    on_carrier, prepare, prism, read_section, rounding_at, section_corners, side, slab_boundary,
    slab_boundary_normals, sound, surface_points, touches_only, widest_triangle,
};
use crate::boolean::{BooleanOp, boolean};
use crate::tessellate::{TriangleMesh, tessellate_solid};
use crate::verify_after::BoundaryGauge;
use remus_check::classify::ClassifyOptions;

/// Samples around each boss's wall and down its axis.
const WALL_ANGLES: usize = 32;
/// Rings of samples on each end disc of a boss.
const CAP_RINGS: usize = 8;
/// A boss wall within this fraction of its radius of a plane of the slab is
/// read as tangent to it ([`Boss::tangent_to`]).
const TANGENT_BAND: f64 = 1e-3;
/// Directions about a boss's axis tried for its tool's seam.
const SEAM_CANDIDATES: usize = 16;

/// A boss the move keeps: the solid cylinder about `axis` through `origin`
/// of `radius`, between the levels `lo ≤ (x − origin)·axis ≤ hi`.
#[derive(Debug, Clone)]
pub(super) struct Boss {
    origin: Point3,
    axis: Vec3,
    /// A unit direction square to the axis: the source wall's own frame.
    x_axis: Vec3,
    radius: f64,
    lo: f64,
    hi: f64,
    /// The source faces on the boss's carrier.
    walls: Vec<usize>,
    /// The planes square to its axis across its walls' edges.
    caps: Vec<usize>,
}

impl Boss {
    /// Signed distance bound to the capped cylinder: exact inside, at most
    /// the distance outside (the largest of its radial and axial gaps).
    fn signed(&self, point: Point3) -> f64 {
        let d = point - self.origin;
        let along = d.dot(self.axis);
        let radial = (d - self.axis * along).length() - self.radius;
        radial.max(self.lo - along).max(along - self.hi)
    }

    /// The capped cylinder's box corners in the slab's frame, padded by the
    /// slab's band.
    fn corners(&self, slab: &Slab) -> Vec<[f64; 3]> {
        let ends = [
            self.origin + self.axis * self.lo,
            self.origin + self.axis * self.hi,
        ];
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for axis in 0..3 {
            let a = self.axis.0[axis];
            let reach = self.radius * (1.0 - a * a).max(0.0).sqrt() + slab.on;
            for end in ends {
                low[axis] = low[axis].min(end.0[axis] - reach);
                high[axis] = high[axis].max(end.0[axis] + reach);
            }
        }
        (0..8)
            .map(|corner| {
                let pick = |bit: usize, axis: usize| {
                    if corner & bit == 0 {
                        low[axis]
                    } else {
                        high[axis]
                    }
                };
                slab.local(Point3::new(pick(1, 0), pick(2, 1), pick(4, 2)))
            })
            .collect()
    }

    /// The boss's wall touches the plane with unit `normal` square to its
    /// axis whose signed distance from the axis is `signed`, to within
    /// [`TANGENT_BAND`] of its radius.
    fn tangent_to(&self, normal: Vec3, signed: f64, on: f64) -> bool {
        normal.dot(self.axis).abs() <= Tolerance::new().angular
            && (signed.abs() - self.radius).abs() <= TANGENT_BAND.mul_add(self.radius, on)
    }

    /// The slab's extent along the boss's axis, in its levels.
    fn axial_extent(&self, slab: &Slab) -> (f64, f64) {
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for &[s, t] in &slab.section {
            for w in [0.0, slab.distance] {
                let along = (slab.world([s, t, w]) - self.origin).dot(self.axis);
                low = low.min(along);
                high = high.max(along);
            }
        }
        (low, high)
    }

    /// The levels a tool for the boss spans inside the slab's prism: an end
    /// level at or past the prism's extent along the axis is carried past it
    /// by a quarter of that extent, so the tool's end disc never lies on a
    /// face of the prism (the cut is the same inside the prism, where alone
    /// it acts).
    fn tool_levels(&self, slab: &Slab) -> (f64, f64) {
        let (low, high) = self.axial_extent(slab);
        let margin = 0.25 * (high - low);
        let lo = if self.lo <= low + slab.on {
            low - margin
        } else {
            self.lo
        };
        let hi = if self.hi >= high - slab.on {
            high + margin
        } else {
            self.hi
        };
        (lo, hi)
    }

    /// The direction about the axis, of [`SEAM_CANDIDATES`], whose ruling
    /// between `lo` and `hi` stands farthest outside the slab (a seam inside
    /// the slab would meet its faces at a point of the seam); the source
    /// wall's own frame when none stands outside.
    fn seam(&self, slab: &Slab, (lo, hi): (f64, f64)) -> Vec3 {
        let y_axis = self.axis.cross(self.x_axis);
        let mut best = (0.0, self.x_axis);
        for step in 0..SEAM_CANDIDATES {
            #[allow(clippy::cast_precision_loss)]
            let angle = std::f64::consts::TAU * step as f64 / SEAM_CANDIDATES as f64;
            let (sin, cos) = angle.sin_cos();
            let radial = self.x_axis * cos + y_axis * sin;
            let ends = [lo, hi]
                .map(|level| slab.local(self.origin + self.axis * level + radial * self.radius));
            // The ruling is outside the slab by the most both its ends stand
            // past one of the slab's half-spaces.
            let past = |f: &dyn Fn([f64; 3]) -> f64| f(ends[0]).min(f(ends[1]));
            let mut clearance = past(&|[_, _, w]| -w).max(past(&|[_, _, w]| w - slab.distance));
            for &[a, b, c] in &slab.sides {
                clearance = clearance.max(past(&|[s, t, _]| a.mul_add(s, b * t) - c));
            }
            if clearance > best.0 {
                best = (clearance, radial);
            }
        }
        best.1
    }

    /// The cylinder between `lo` and `hi` as a solid in `topo`, its seam
    /// clear of the slab ([`Self::seam`]).
    fn solid(&self, topo: &mut Topology, slab: &Slab) -> Result<SolidId, Disagreement> {
        let (lo, hi) = self.tool_levels(slab);
        let solid = crate::primitives::make_cylinder(topo, self.radius, hi - lo)?;
        let base = self.origin + self.axis * lo;
        let (x, a) = (self.seam(slab, (lo, hi)), self.axis);
        let y = a.cross(x);
        let matrix = Mat4([
            [x.x(), y.x(), a.x(), base.x()],
            [x.y(), y.y(), a.y(), base.y()],
            [x.z(), y.z(), a.z(), base.z()],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        crate::transform::transform_solid(topo, solid, &matrix)?;
        Ok(solid)
    }

    /// Samples of the boss's surface with their outward normals: its wall
    /// and its two end discs.
    fn samples(&self, seed: u64) -> Vec<(Point3, Vec3)> {
        #[allow(clippy::cast_precision_loss)]
        let phase = (seed % 991) as f64 / 991.0;
        let y_axis = self.axis.cross(self.x_axis);
        let around = |index: usize| {
            #[allow(clippy::cast_precision_loss)]
            let angle = std::f64::consts::TAU * (index as f64 + phase) / WALL_ANGLES as f64;
            self.x_axis * angle.cos() + y_axis * angle.sin()
        };
        let mut samples = Vec::new();
        for i in 0..WALL_ANGLES {
            let radial = around(i);
            for j in 0..FACE_STEPS {
                #[allow(clippy::cast_precision_loss)]
                let fraction = (j as f64 + 0.25 + 0.5 * phase) / FACE_STEPS as f64;
                let level = (self.hi - self.lo).mul_add(fraction, self.lo);
                samples.push((
                    self.origin + self.axis * level + radial * self.radius,
                    radial,
                ));
            }
        }
        for (level, normal) in [(self.lo, -self.axis), (self.hi, self.axis)] {
            for ring in 0..CAP_RINGS {
                #[allow(clippy::cast_precision_loss)]
                let reach = self.radius * (ring as f64 + 0.5 + 0.25 * phase) / CAP_RINGS as f64;
                for i in 0..WALL_ANGLES {
                    samples.push((self.origin + self.axis * level + around(i) * reach, normal));
                }
            }
        }
        samples
    }
}

/// The inward move of the coplanar planar `faces` of `solid` by `depth`,
/// built with the boolean engine on a private arena and accepted only when
/// it matches the reading and a witness. See the module docs.
pub(super) fn rung(
    source: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    depth: f64,
    seed: u64,
) -> Result<(Topology, SolidId), Disagreement> {
    let section = read_section(source, solid, faces, depth, Way::Inward)?;
    // The slab's frame stands on the moved plane: `w` runs from the face's
    // new place (0) to its old one (`depth`).
    let mut slab = section.slab;
    slab.origin = slab.origin - slab.n * depth;
    let bosses = read_bosses(source, solid, faces, &slab, &section.notches)?;
    left_out_in_bosses(&slab, &section.edges, &bosses)?;
    let steps = Steps::read(source, solid, faces, &slab)?;

    let reach = Reach::read(source, solid, faces, &slab, &bosses)?;
    let fixed = fixed_vertices(source, solid, faces)?;
    // The witnesses are built only as far as one is needed, and once.
    let mut witnesses: std::collections::BTreeMap<(usize, u64), Result<Built, Disagreement>> =
        std::collections::BTreeMap::new();
    let mut declines = Vec::new();
    // The prism as the slab stands, then grown past it where the source
    // leaves room ([`Reach`]): the second where a boss wall tangent to a
    // plane of the slab defeats the first.
    let fractions: &[f64] = if reach.is_none() { &[0.0] } else { &[0.0, 1.0] };
    for &fraction in fractions {
        let mut candidate = || -> Result<(Topology, SolidId), Disagreement> {
            let grown = reach.grown(&slab, fraction)?;
            let (cut_topo, cut) = cut(source, solid, &grown, &bosses, &[(0.0, grown.distance)])?;
            let part = diagonal(source, solid)?.max(diagonal(&cut_topo, cut)?);
            let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
            let deflection = part * DEFLECTION_REL;
            let cut_descents = descent(source, solid, &cut_topo, cut, band, deflection)?;
            let mut finishes = Vec::new();
            for finish in [Finish::Unified, Finish::PlanesUnified, Finish::Fused] {
                let mut attempt = || -> Result<(Topology, SolidId), Disagreement> {
                    let (topo, body) = finish.finished(&cut_topo, cut, &cut_descents, &fixed)?;
                    connected_like_source(source, solid, &topo, body)?;
                    steps.kept(&topo, body, &slab)?;
                    matches_reading(source, solid, &topo, body, &slab, &grown, &bosses, seed)?;
                    let mut disagreements = Vec::new();
                    for (index, &witness) in WITNESSES.iter().enumerate() {
                        if !witness.differs(fraction, &reach) {
                            continue;
                        }
                        let key = (index, witness.keyed(fraction));
                        let built = witnesses.entry(key).or_insert_with(|| {
                            let (topo, body) =
                                witness.build(source, solid, &slab, &reach, fraction, &bosses)?;
                            let descents = descent(source, solid, &topo, body, band, deflection)?;
                            Ok((topo, body, descents))
                        });
                        let agreed = match built {
                            Ok((witness_topo, witness_body, descents)) => finish
                                .finished(witness_topo, *witness_body, descents, &fixed)
                                .and_then(|(witness_topo, witness_body)| {
                                    bodies_agree(&topo, body, &witness_topo, witness_body, seed)
                                }),
                            Err(Disagreement(reason)) => Err(Disagreement(reason.clone())),
                        };
                        match agreed {
                            Ok(()) => return Ok((topo, body)),
                            Err(Disagreement(reason)) => {
                                disagreements.push(format!("witness {witness:?}: {reason}"));
                            }
                        }
                    }
                    disagree(disagreements.join("; "))
                };
                match attempt() {
                    Ok(accepted) => return Ok(accepted),
                    Err(Disagreement(reason)) => {
                        finishes.push(format!("{}: {reason}", finish.name()));
                    }
                }
            }
            disagree(finishes.join("; "))
        };
        match candidate() {
            Ok(accepted) => return Ok(accepted),
            Err(Disagreement(reason)) => declines.push(format!("prism grown {fraction}: {reason}")),
        }
    }
    disagree(declines.join(" | "))
}

/// A plane across the slab's direction: `normal · p = d`, the normal along
/// that direction, carried `shift` farther along it.
///
/// The gap between two of them is read from the difference of the stored
/// offsets, which far from the origin has none of the rounding that a point
/// of either plane or the sum `d + shift` has.
#[derive(Debug, Clone, Copy)]
struct Level {
    normal: Vec3,
    d: f64,
    shift: f64,
}

impl Level {
    /// The plane of `face`; `None` for a face that is not a plane across `n`.
    fn of(topo: &Topology, face: FaceId, n: Vec3) -> Result<Option<Self>, Disagreement> {
        let FaceSurface::Plane { normal, d } = *topo.face(face)?.surface() else {
            return Ok(None);
        };
        let along = normal.dot(n);
        if along.abs() < (1.0 - Tolerance::new().angular) * normal.length() {
            return Ok(None);
        }
        // A unit normal is only turned round, which rounds nothing.
        let scale = if (along.abs() - 1.0).abs() <= 1e-9 {
            along.signum()
        } else {
            along.recip()
        };
        Ok(Some(Self {
            normal: normal * scale,
            d: d * scale,
            shift: 0.0,
        }))
    }

    /// How far `other` stands past this plane at `p`, a point near both.
    fn gap(&self, other: &Self, p: Point3) -> f64 {
        let lean = (other.normal - self.normal).dot(p - Point3::new(0.0, 0.0, 0.0));
        (other.d - self.d) + (other.shift - self.shift) - lean
    }

    /// The farthest `other` stands from this plane over `points`.
    fn farthest(&self, other: &Self, points: &[Point3]) -> f64 {
        let gaps = points.iter().map(|&p| self.gap(other, p).abs());
        gaps.fold(0.0, f64::max)
    }
}

/// The plane the move ends on and the planes of the faces beside the slab
/// that are nearly the same one: apart by more than the linear tolerance
/// somewhere, but by less than the reading's probes can tell
/// ([`DECIDE_BANDS`] bands). The exact boolean can run two planes that near
/// together, and no probe would see the step between them gone, so the
/// result is asked for it ([`Self::kept`]).
struct Steps {
    /// The plane the move ends on, and the points of the slab's section on it.
    moved: (Level, Vec<Point3>),
    /// The near faces beside the slab.
    treads: Vec<Tread>,
    /// Every point the planes are known at: the section's and the treads'.
    points: Vec<Point3>,
    /// The band read: planes farther off are the probes' business.
    near: f64,
    /// How far the result's own plane may stand from the one it is.
    exact: f64,
}

/// A face beside the slab that the move's end comes near ([`Steps`]).
struct Tread {
    plane: Level,
    /// The ends of its edges.
    corners: Vec<Point3>,
    /// A point well inside it. The move empties the slab beside the face and
    /// nothing else, so the result still has a face of this plane there.
    inside: Point3,
}

impl Steps {
    fn read(
        topo: &Topology,
        solid: SolidId,
        faces: &[FaceId],
        slab: &Slab,
    ) -> Result<Self, Disagreement> {
        let linear = Tolerance::new().linear;
        let part = diagonal(topo, solid)?;
        let moved = match faces.first() {
            Some(&moved) => Level::of(topo, moved, slab.n)?,
            None => None,
        };
        let Some(moved) = moved else {
            return disagree("the moved face is no plane across the move");
        };
        let ends = Level {
            shift: -slab.distance,
            ..moved
        };
        let section: Vec<Point3> = slab
            .section
            .iter()
            .map(|&[s, t]| slab.world([s, t, 0.0]))
            .collect();
        let mut steps = Self {
            points: section.clone(),
            moved: (ends, section),
            treads: Vec::new(),
            near: DECIDE_BANDS * SURFACE_REL.mul_add(part, SURFACE_ABS),
            exact: linear + rounding_at(slab.origin, part),
        };
        let mut triangles = None;
        for (face, plane) in steps.beside(topo, solid, slab)? {
            if faces.contains(&face) {
                continue;
            }
            let mut corners = Vec::new();
            for edge in face_edges(topo, face)? {
                let edge = topo.edge(edge)?;
                for end in [edge.start(), edge.end()] {
                    corners.push(topo.vertex(end)?.point());
                }
            }
            if ends.farthest(&plane, &steps.moved.1) <= linear
                && ends.farthest(&plane, &corners) <= linear
            {
                continue;
            }
            if triangles.is_none() {
                triangles = Some(face_triangles(topo, solid, part * DEFLECTION_REL)?);
            }
            let own = triangles.iter().flatten().find(|(id, _)| *id == face);
            let Some(inside) = own
                .and_then(|(_, triangles)| widest_triangle(triangles))
                .and_then(|(_, centre)| on_carrier(topo.face(face).ok()?.surface(), centre))
            else {
                return disagree("a face beside the moved one has no point inside it");
            };
            steps.points.extend(&corners);
            steps.treads.push(Tread {
                plane,
                corners,
                inside,
            });
        }
        Ok(steps)
    }

    /// The planar faces of `solid` parallel to the slab's floor, within the
    /// band of it and not beside its section, with their planes.
    fn beside(
        &self,
        topo: &Topology,
        solid: SolidId,
        slab: &Slab,
    ) -> Result<Vec<(FaceId, Level)>, Disagreement> {
        let mut beside = Vec::new();
        for face in solid_faces(topo, solid)? {
            let Some(plane) = Level::of(topo, face, slab.n)? else {
                continue;
            };
            let level = plane.d - plane.normal.dot(slab.origin - Point3::new(0.0, 0.0, 0.0));
            if level.abs() <= self.near
                && FaceHull::read(topo, face)
                    .is_none_or(|hull| gap(&hull, slab, -self.near, self.near) <= slab.on)
            {
                beside.push((face, plane));
            }
        }
        Ok(beside)
    }

    /// Whether `face` holds `point`, a point of its plane; one whose trim
    /// cannot be read does not.
    fn holds(&self, topo: &Topology, face: FaceId, point: Point3) -> bool {
        match remus_check::distance::point_to_face(topo, point, face) {
            Ok(Some((distance, _))) => distance <= self.exact,
            // A trim the exact reading does not know, read on its samples.
            Ok(None) | Err(_) => {
                remus_check::classify::surface_point_in_face(topo, face, point).unwrap_or(false)
            }
        }
    }

    /// `body` has a face on the plane the move ends on, and each tread's face
    /// still at its place on its own plane; and where an edge joins faces of
    /// two of the planes, the two meet there to within the linear tolerance.
    /// Otherwise the riser between them is missing.
    ///
    /// Treads can share a plane, one either side of the moved face, so a
    /// face on a tread's plane does not say whose it is: its place does.
    fn kept(&self, topo: &Topology, body: SolidId, slab: &Slab) -> Result<(), Disagreement> {
        if self.treads.is_empty() {
            return Ok(());
        }
        let mut moved = false;
        let mut found = vec![false; self.treads.len()];
        let mut plane_at: std::collections::BTreeMap<usize, Level> =
            std::collections::BTreeMap::new();
        for (face, own) in self.beside(topo, body, slab)? {
            // The plane a face is on is the nearest one, over every point
            // the planes are known at.
            let off = |plane: &Level| plane.farthest(&own, &self.points);
            let tread = self
                .treads
                .iter()
                .min_by(|a, b| off(&a.plane).total_cmp(&off(&b.plane)))
                .filter(|tread| off(&tread.plane) < off(&self.moved.0));
            let (plane, points) = tread.map_or((self.moved.0, &self.moved.1), |tread| {
                (tread.plane, &tread.corners)
            });
            if plane.farthest(&own, points) > self.exact {
                continue;
            }
            if tread.is_none() {
                moved = true;
            } else {
                for (tread, found) in self.treads.iter().zip(&mut found) {
                    if !*found && tread.plane.farthest(&own, &tread.corners) <= self.exact {
                        *found = self.holds(topo, face, tread.inside);
                    }
                }
            }
            for edge in face_edges(topo, face)? {
                let first = *plane_at.entry(edge.index()).or_insert(plane);
                let data = topo.edge(edge)?;
                let ends = [
                    topo.vertex(data.start())?.point(),
                    topo.vertex(data.end())?.point(),
                ];
                if first.farthest(&plane, &ends) > Tolerance::new().linear {
                    return disagree("the result joins two planes without the step between them");
                }
            }
        }
        if moved && found.iter().all(|&found| found) {
            Ok(())
        } else {
            disagree("the result loses the step between the moved face and one beside it")
        }
    }
}

/// A witness's body with the [`Descent`] of its faces.
type Built = (
    Topology,
    SolidId,
    std::collections::BTreeMap<usize, Descent>,
);

/// The witnesses' constructions of the edit, each from the source alone and
/// another way than the candidate's (the source cut by the prism, as it
/// stands or grown, less the bosses).
const WITNESSES: [Witness; 5] = [
    Witness::Grown(1.0),
    Witness::Grown(0.5),
    Witness::Refilled,
    Witness::Layers(0.5),
    Witness::Layers(0.381_966_011_250_105_1),
];

#[derive(Debug, Clone, Copy)]
enum Witness {
    /// The candidate's construction with the prism grown by this fraction
    /// of its [`Reach`], so its faces past the slab stand elsewhere.
    Grown(f64),
    /// The candidate's prism cut whole, then each boss's part of it fused
    /// back.
    Refilled,
    /// The candidate's prism in two layers, split at this fraction of the
    /// slab's depth.
    Layers(f64),
}

impl Witness {
    /// Whether the witness is another construction than the candidate whose
    /// prism is grown by `fraction`.
    fn differs(self, fraction: f64, reach: &Reach) -> bool {
        match self {
            #[allow(clippy::float_cmp)]
            Self::Grown(own) => !reach.is_none() && own != fraction,
            Self::Refilled | Self::Layers(_) => true,
        }
    }

    /// The part of a cache key the candidate's `fraction` sets.
    fn keyed(self, fraction: f64) -> u64 {
        match self {
            Self::Grown(_) => 0,
            Self::Refilled | Self::Layers(_) => fraction.to_bits(),
        }
    }

    fn build(
        self,
        source: &Topology,
        solid: SolidId,
        slab: &Slab,
        reach: &Reach,
        fraction: f64,
        bosses: &[Boss],
    ) -> Result<(Topology, SolidId), Disagreement> {
        let d = slab.distance;
        match self {
            Self::Grown(own) => {
                let grown = reach.grown(slab, own)?;
                cut(source, solid, &grown, bosses, &[(0.0, grown.distance)])
            }
            Self::Refilled => refilled(source, solid, &reach.grown(slab, fraction)?, bosses),
            Self::Layers(split) => {
                let grown = reach.grown(slab, fraction)?;
                cut(
                    source,
                    solid,
                    &grown,
                    bosses,
                    &[(split * d, grown.distance), (0.0, split * d)],
                )
            }
        }
    }
}

/// How far each plane bounding the slab may be carried outward: each side,
/// and the selection's old plane (`top`). The source holds nothing past
/// them there but the kept bosses, so the prism grown that far less the
/// bosses removes from the source exactly what `P ∖ C` does; and its faces
/// past the slab stand clear of every source face, so a boss wall tangent to
/// a side or to the selection's plane (the generator makes many) never
/// meets the tool along a line.
///
/// A plane is carried by half the clearance to every source face whose box
/// may reach the region it sweeps (past it, within the others as carried,
/// above the moved plane), but the selection's and the bosses' faces, and
/// not at all when that clearance is under a thousand bands. The margins
/// only shrink as they are read, so the reading settles.
#[derive(Debug, Clone)]
struct Reach {
    sides: Vec<f64>,
    top: f64,
}

impl Reach {
    fn read(
        topo: &Topology,
        solid: SolidId,
        faces: &[FaceId],
        slab: &Slab,
        bosses: &[Boss],
    ) -> Result<Self, Disagreement> {
        let on = slab.on;
        let least = 2e3 * on;
        let mut skip: std::collections::BTreeSet<usize> =
            faces.iter().map(|face| face.index()).collect_btree_set();
        for boss in bosses {
            skip.extend(boss.walls.iter().copied());
            for &cap in &boss.caps {
                if let Some(face) = topo.face_id_from_index(cap)
                    && cap_in_disc(topo, face, boss, on)?
                {
                    skip.insert(cap);
                }
            }
        }
        let mut boxes = Vec::new();
        for face in solid_faces(topo, solid)? {
            if !skip.contains(&face.index()) {
                let [low, high] = local_box(topo, face, slab)?;
                boxes.push((box_corners(low, high), low[2], high[2]));
            }
        }
        // Only a plane some kept boss's wall is tangent to is carried: past
        // any other the tool's boss surface would lie on the source's own
        // boss walls, which the exact pipeline does not take.
        let start = 0.5 * slab.distance;
        let count = slab.sides.len();
        let tangent = |normal: Vec3, signed: &dyn Fn(&Boss) -> f64| {
            bosses
                .iter()
                .any(|boss| boss.tangent_to(normal, signed(boss), on))
        };
        let mut reach = Self {
            sides: (0..count)
                .map(|k| {
                    let [a, b, c] = slab.sides[k];
                    let normal = slab.u * a + slab.v * b;
                    let signed = |boss: &Boss| {
                        let [s, t, _] = slab.local(boss.origin);
                        a.mul_add(s, b * t) - c
                    };
                    if tangent(normal, &signed) { start } else { 0.0 }
                })
                .collect(),
            top: if tangent(slab.n, &|boss: &Boss| {
                slab.local(boss.origin)[2] - slab.distance
            }) {
                start
            } else {
                0.0
            },
        };
        let side = |k: usize, [s, t, _]: [f64; 3]| {
            let [a, b, c] = slab.sides[k];
            a.mul_add(s, b * t) - c
        };
        for _ in 0..=count + 1 {
            let mut changed = false;
            for plane in 0..=count {
                let margin = if plane < count {
                    reach.sides[plane]
                } else {
                    reach.top
                };
                if margin <= 0.0 {
                    continue;
                }
                let mut clearance = f64::INFINITY;
                for (corners, low, high) in &boxes {
                    // Clear of the region the plane sweeps: within it or on
                    // it, past the margin, past another plane as carried, or
                    // wholly below or above the region's levels.
                    let past = |k: usize| {
                        corners
                            .iter()
                            .map(|&c| side(k, c))
                            .fold(f64::INFINITY, f64::min)
                    };
                    let within = |k: usize| {
                        corners
                            .iter()
                            .map(|&c| side(k, c))
                            .fold(f64::NEG_INFINITY, f64::max)
                    };
                    let (beyond_low, beyond_high) = if plane < count {
                        (past(plane), within(plane))
                    } else {
                        (low - slab.distance, high - slab.distance)
                    };
                    let floor = if plane < count { 0.0 } else { slab.distance };
                    let clear = beyond_high <= on
                        || beyond_low > margin + on
                        || (0..count).any(|k| k != plane && past(k) > reach.sides[k] + on)
                        || *high <= floor + on
                        || *low > slab.distance + reach.top + on;
                    if !clear {
                        clearance = clearance.min(beyond_low.max(0.0));
                    }
                }
                let allowed = if clearance.is_finite() {
                    let half = 0.5 * clearance;
                    if half > least { half.min(margin) } else { 0.0 }
                } else {
                    margin
                };
                if allowed < margin {
                    if plane < count {
                        reach.sides[plane] = allowed;
                    } else {
                        reach.top = allowed;
                    }
                    changed = true;
                }
            }
            if !changed {
                return Ok(reach);
            }
        }
        // Not settled within the rounds: carry nothing.
        Ok(Self {
            sides: vec![0.0; count],
            top: 0.0,
        })
    }

    /// Whether no plane is carried.
    fn is_none(&self) -> bool {
        self.top <= 0.0 && self.sides.iter().all(|&m| m <= 0.0)
    }

    /// The slab with every plane carried by `fraction` of its margin.
    fn grown(&self, slab: &Slab, fraction: f64) -> Result<Slab, Disagreement> {
        let mut grown = slab.clone();
        grown.sides = slab
            .sides
            .iter()
            .zip(&self.sides)
            .map(|(&[a, b, c], &margin)| [a, b, fraction.mul_add(margin, c)])
            .collect();
        grown.distance = fraction.mul_add(self.top, slab.distance);
        let extent = slab
            .section
            .iter()
            .fold(0.0_f64, |most, &[s, t]| most.max(s.abs()).max(t.abs()));
        let most = self.sides.iter().copied().fold(0.0, f64::max);
        grown.section = section_corners(&grown.sides, 4.0 * (extent + most), slab.on)?;
        if grown.section.len() != slab.section.len() {
            return disagree("the grown prism's section has other corners than the slab's");
        }
        Ok(grown)
    }
}

/// Read the bosses the move keeps, after checking that no source face but
/// the selection and the sides enters the slab, and that every wall and
/// notch across the selection belongs to a kept boss.
#[allow(clippy::too_many_lines)]
fn read_bosses(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    slab: &Slab,
    notches: &[usize],
) -> Result<Vec<Boss>, Disagreement> {
    let tolerance = Tolerance::new();
    let on = slab.on;
    let selected: std::collections::BTreeSet<usize> =
        faces.iter().map(|face| face.index()).collect_btree_set();
    let sides: std::collections::BTreeSet<usize> =
        slab.side_faces.iter().copied().collect_btree_set();
    let all = solid_faces(topo, solid)?;
    // The outward cylinders of the source, grouped by carrier.
    let adjacency = AdjacencyIndex::build(topo, solid)?;
    let mut bosses: Vec<Boss> = Vec::new();
    for &face in &all {
        let data = topo.face(face)?;
        let FaceSurface::Cylinder(cylinder) = data.surface() else {
            continue;
        };
        if data.is_reversed() {
            continue;
        }
        let axis = super::super::unit(cylinder.axis())?;
        let found = bosses.iter_mut().find(|boss| {
            let offset = cylinder.origin() - boss.origin;
            axis.cross(boss.axis).length() <= tolerance.angular
                && (cylinder.radius() - boss.radius).abs() <= on
                && (offset - boss.axis * offset.dot(boss.axis)).length() <= on
        });
        if let Some(boss) = found {
            boss.walls.push(face.index());
        } else {
            let x_axis = super::super::unit(cylinder.x_axis())?;
            bosses.push(Boss {
                origin: cylinder.origin(),
                axis,
                x_axis,
                radius: cylinder.radius(),
                lo: f64::INFINITY,
                hi: f64::NEG_INFINITY,
                walls: vec![face.index()],
                caps: Vec::new(),
            });
        }
    }

    let bosses = split_into_runs(topo, bosses, on)?;

    // Each boss's levels from its faces' edges, which must be rulings or
    // circles about its axis, and the faces across them planes along or
    // square to it, none a blend.
    let mut kept = Vec::new();
    for mut boss in bosses {
        let mut readable = true;
        let mut caps: Vec<usize> = Vec::new();
        // The planes square to the axis across the walls' circles: their
        // level and outward normal along the axis.
        let mut ends: Vec<(f64, f64)> = Vec::new();
        for &index in &boss.walls {
            let Some(face) = topo.face_id_from_index(index) else {
                return disagree("a boss wall is not in the arena");
            };
            if super::super::blend_support::is_blend_support(topo, solid, &adjacency, face) {
                readable = false;
            }
            for edge in face_edges(topo, face)? {
                let data = topo.edge(edge)?;
                match data.curve() {
                    EdgeCurve::Line => {
                        let start = topo.vertex(data.start())?.point();
                        let end = topo.vertex(data.end())?.point();
                        let along = end - start;
                        if along.cross(boss.axis).length() > tolerance.angular * along.length() {
                            readable = false;
                        }
                    }
                    EdgeCurve::Circle(circle) => {
                        let offset = circle.center() - boss.origin;
                        if circle.normal().cross(boss.axis).length() > tolerance.angular
                            || (circle.radius() - boss.radius).abs() > on
                            || (offset - boss.axis * offset.dot(boss.axis)).length() > on
                        {
                            readable = false;
                        }
                    }
                    EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::NurbsCurve(_) => readable = false,
                }
                for vertex in [data.start(), data.end()] {
                    let level = (topo.vertex(vertex)?.point() - boss.origin).dot(boss.axis);
                    boss.lo = boss.lo.min(level);
                    boss.hi = boss.hi.max(level);
                }
                for &across in adjacency.faces_for_edge(edge) {
                    if across == face || boss.walls.contains(&across.index()) {
                        continue;
                    }
                    let other = topo.face(across)?;
                    let normal = if let (FaceSurface::Plane { .. }, Some(normal)) =
                        (other.surface(), other.effective_plane_normal())
                    {
                        normal.normalize().ok()
                    } else {
                        None
                    };
                    let Some(normal) = normal else {
                        readable = false;
                        continue;
                    };
                    let cosine = normal.dot(boss.axis).abs();
                    if cosine >= 1.0 - tolerance.angular {
                        caps.push(across.index());
                        if matches!(data.curve(), EdgeCurve::Circle(_)) {
                            let level =
                                (topo.vertex(data.start())?.point() - boss.origin).dot(boss.axis);
                            ends.push((level, normal.dot(boss.axis)));
                        }
                    } else if cosine > tolerance.angular {
                        readable = false;
                    }
                    if super::super::blend_support::is_blend_support(
                        topo, solid, &adjacency, across,
                    ) {
                        readable = false;
                    }
                }
            }
        }
        if !boss.lo.is_finite() || !boss.hi.is_finite() || boss.hi - boss.lo <= on {
            readable = false;
        }
        // An end is the boss's own only where every plane across its rim
        // there faces away from it (its cap, or the face its foot stands
        // on). Otherwise the boss runs on hidden inside the source past that
        // rim (it rises out of the block's top), where the source does not
        // say how far, and the move must not uncover it.
        let closed = |level: f64, sign: f64| {
            let at: Vec<f64> = ends
                .iter()
                .filter(|(end, _)| (end - level).abs() <= on)
                .map(|&(_, along)| along * sign)
                .collect();
            !at.is_empty() && at.iter().all(|&along| along > 0.0)
        };
        let (open_low, open_high) = (!closed(boss.lo, -1.0), !closed(boss.hi, 1.0));
        if readable && (open_low || open_high) {
            let (low, high) = boss.axial_extent(slab);
            let mut hidden = boss.clone();
            if open_low {
                hidden.lo = hidden.lo.min(low - (high - low));
            }
            if open_high {
                hidden.hi = hidden.hi.max(high + (high - low));
            }
            if !touches_only(&hidden.corners(slab), slab) {
                return disagree("a boss runs on hidden past a rim the slab reaches");
            }
        }
        // A boss whose solid stays clear of the slab is not read.
        if touches_only(&boss.corners(slab), slab) {
            continue;
        }
        if !readable {
            return disagree("a cylinder reaching the slab is not a boss the reading keeps");
        }
        caps.dedup();
        boss.caps = caps;
        kept.push(boss);
    }

    // The slab is material but for the kept bosses: no face but the
    // selection, the sides, the bosses' walls and caps lying in a boss's
    // end disc enters its interior.
    for &face in &all {
        let index = face.index();
        if selected.contains(&index) || sides.contains(&index) {
            continue;
        }
        if kept.iter().any(|boss| boss.walls.contains(&index)) {
            continue;
        }
        let mut in_disc = false;
        for boss in kept.iter().filter(|boss| boss.caps.contains(&index)) {
            if cap_in_disc(topo, face, boss, on)? {
                in_disc = true;
                break;
            }
        }
        if in_disc {
            continue;
        }
        let [low, high] = local_box(topo, face, slab)?;
        if !touches_only(&box_corners(low, high), slab) {
            return disagree("a face enters the slab the move empties");
        }
    }

    // Every wall across the selection belongs to a kept boss, and every
    // notch is a kept boss's cap: square to its axis at one of its ends.
    for &face in faces {
        for edge in face_edges(topo, face)? {
            for &across in adjacency.faces_for_edge(edge) {
                if across == face || selected.contains(&across.index()) {
                    continue;
                }
                if matches!(topo.face(across)?.surface(), FaceSurface::Cylinder(_))
                    && !kept.iter().any(|boss| boss.walls.contains(&across.index()))
                {
                    return disagree("a wall across the selection is not a kept boss");
                }
            }
        }
    }
    for &notch in notches {
        let Some(face) = topo.face_id_from_index(notch) else {
            return disagree("a notch is not in the arena");
        };
        let normal = topo
            .face(face)?
            .effective_plane_normal()
            .and_then(|normal| normal.normalize().ok());
        let mut levels = Vec::new();
        for edge in face_edges(topo, face)? {
            let data = topo.edge(edge)?;
            levels.push(topo.vertex(data.start())?.point());
            levels.push(topo.vertex(data.end())?.point());
        }
        let capped = normal.is_some_and(|normal| {
            kept.iter().any(|boss| {
                normal.dot(boss.axis).abs() >= 1.0 - tolerance.angular
                    && [boss.lo, boss.hi].iter().any(|&end| {
                        levels
                            .iter()
                            .all(|&point| ((point - boss.origin).dot(boss.axis) - end).abs() <= on)
                    })
            })
        });
        if !capped {
            return disagree("the selection is notched by a face that is not a boss's end");
        }
    }
    Ok(kept)
}

/// Each carrier's walls split into runs whose levels along the axis
/// overlap or meet (within `on`): a boss is one run. Coaxial bosses apart
/// along their axis (one over `z ∈ [0, 4.5]`, one over `[8, 11.5]`) share a
/// carrier, but the levels between them are not a boss: the source shows
/// no wall there, and the material the move empties between them is the
/// block's. Each run's levels come from its walls' vertices; a wall with no
/// vertex is not read.
fn split_into_runs(topo: &Topology, bosses: Vec<Boss>, on: f64) -> Result<Vec<Boss>, Disagreement> {
    let mut runs = Vec::new();
    for boss in bosses {
        let mut spans: Vec<(f64, f64, usize)> = Vec::new();
        for &index in &boss.walls {
            let Some(face) = topo.face_id_from_index(index) else {
                return disagree("a boss wall is not in the arena");
            };
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for edge in face_edges(topo, face)? {
                let data = topo.edge(edge)?;
                for vertex in [data.start(), data.end()] {
                    let level = (topo.vertex(vertex)?.point() - boss.origin).dot(boss.axis);
                    lo = lo.min(level);
                    hi = hi.max(level);
                }
            }
            if !(lo.is_finite() && hi.is_finite()) {
                return disagree("a boss wall has no levels");
            }
            spans.push((lo, hi, index));
        }
        spans.compact_sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        let mut current: Option<(f64, Boss)> = None;
        for (lo, hi, index) in spans {
            match current.as_mut() {
                Some((reach, run)) if lo <= *reach + on => {
                    run.walls.push(index);
                    *reach = reach.max(hi);
                }
                _ => {
                    if let Some((_, run)) = current.take() {
                        runs.push(run);
                    }
                    let mut run = boss.clone();
                    run.walls = vec![index];
                    current = Some((hi, run));
                }
            }
        }
        if let Some((_, run)) = current {
            runs.push(run);
        }
    }
    Ok(runs)
}

/// The eight corners of the box between `low` and `high`.
fn box_corners(low: [f64; 3], high: [f64; 3]) -> Vec<[f64; 3]> {
    (0..8)
        .map(|corner| {
            let pick = |bit: usize, axis: usize| {
                if corner & bit == 0 {
                    low[axis]
                } else {
                    high[axis]
                }
            };
            [pick(1, 0), pick(2, 1), pick(4, 2)]
        })
        .collect()
}

/// The plane `face` lies in `boss`'s closed end disc at one of its end
/// levels: every edge is a line or a circle of the boss's radius about its
/// axis, and every vertex lies at that level within the radius of the axis
/// (a line between two points of the disc stays in it, the disc being
/// convex).
fn cap_in_disc(topo: &Topology, face: FaceId, boss: &Boss, on: f64) -> Result<bool, Disagreement> {
    let angular = Tolerance::new().angular;
    let mut level: Option<f64> = None;
    for edge in face_edges(topo, face)? {
        let data = topo.edge(edge)?;
        match data.curve() {
            EdgeCurve::Line => {}
            EdgeCurve::Circle(circle) => {
                let offset = circle.center() - boss.origin;
                if circle.normal().cross(boss.axis).length() > angular
                    || (circle.radius() - boss.radius).abs() > on
                    || (offset - boss.axis * offset.dot(boss.axis)).length() > on
                {
                    return Ok(false);
                }
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => return Ok(false),
        }
        for vertex in [data.start(), data.end()] {
            let offset = topo.vertex(vertex)?.point() - boss.origin;
            let along = offset.dot(boss.axis);
            if (offset - boss.axis * along).length() > boss.radius + on
                || level.is_some_and(|level| (along - level).abs() > on)
            {
                return Ok(false);
            }
            level.get_or_insert(along);
        }
    }
    Ok(level.is_some_and(|level| (level - boss.lo).abs() <= on || (level - boss.hi).abs() <= on))
}

/// Each trapezoid of the part `L` of the section the selection leaves out
/// lies in one boss's section on the moved plane: its corners do, and the
/// section is convex.
fn left_out_in_bosses(
    slab: &Slab,
    edges: &[[[f64; 2]; 2]],
    bosses: &[Boss],
) -> Result<(), Disagreement> {
    for trapezoid in left_out_trapezoids(slab, edges)? {
        let held = bosses.iter().any(|boss| {
            trapezoid
                .corners
                .iter()
                .all(|&[s, t]| boss.signed(slab.world([s, t, slab.distance])) <= slab.on)
        });
        if !held {
            return disagree("the part of the section the selection leaves out is not a boss's");
        }
    }
    Ok(())
}

/// The source cut, in turn, by the prisms of the slab's section between the
/// levels of each of `layers`, each less every boss, on a private arena.
pub(super) fn cut(
    source: &Topology,
    solid: SolidId,
    slab: &Slab,
    bosses: &[Boss],
    layers: &[(f64, f64)],
) -> Result<(Topology, SolidId), Disagreement> {
    let mut scratch = Topology::new();
    let mut result =
        crate::copy::copy_solid_between_with_entity_map(source, &mut scratch, solid)?.solid;
    for (index, &layer) in layers.iter().enumerate() {
        if index > 0 {
            // A layer is cut from the last one unified, so the next cut
            // meets whole faces rather than the pieces the last one left.
            let part = diagonal(source, solid)?.max(diagonal(&scratch, result)?);
            let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
            let descents = descent(source, solid, &scratch, result, band, part * DEFLECTION_REL)?;
            (scratch, result) = Finish::Unified.apply(&scratch, result, &descents)?;
        }
        let mut tool = prism(&mut scratch, slab, layer)?;
        for boss in bosses {
            let cylinder = boss.solid(&mut scratch, slab)?;
            tool = boolean(&mut scratch, BooleanOp::Cut, tool, cylinder)
                .map_err(|error| Disagreement(format!("move boolean boss cut: {error}")))?;
        }
        result = boolean(&mut scratch, BooleanOp::Cut, result, tool)
            .map_err(|error| Disagreement(format!("move boolean cut: {error}")))?;
    }
    Ok((scratch, result))
}

/// The source with the slab's prism cut whole, then each boss's part of the
/// prism fused back, on a private arena.
fn refilled(
    source: &Topology,
    solid: SolidId,
    slab: &Slab,
    bosses: &[Boss],
) -> Result<(Topology, SolidId), Disagreement> {
    let mut scratch = Topology::new();
    let mut result =
        crate::copy::copy_solid_between_with_entity_map(source, &mut scratch, solid)?.solid;
    let whole = prism(&mut scratch, slab, (0.0, slab.distance))?;
    result = boolean(&mut scratch, BooleanOp::Cut, result, whole)
        .map_err(|error| Disagreement(format!("move boolean cut: {error}")))?;
    for boss in bosses {
        let cylinder = boss.solid(&mut scratch, slab)?;
        let part = prism(&mut scratch, slab, (0.0, slab.distance))?;
        let kept = boolean(&mut scratch, BooleanOp::Intersect, cylinder, part)
            .map_err(|error| Disagreement(format!("move boolean boss part: {error}")))?;
        result = boolean(&mut scratch, BooleanOp::Fuse, result, kept)
            .map_err(|error| Disagreement(format!("move boolean refill: {error}")))?;
    }
    Ok((scratch, result))
}

/// The side of `E = S ∖ (P ∖ C)` from the sides of `S`, `P` and `C`.
const fn reading_side(s: Side, p: Side, c: Side) -> Side {
    // `X = P ∖ C`.
    let x = match (p, c) {
        (Side::In, Side::Out) => Side::In,
        (Side::Out, _) | (_, Side::In) => Side::Out,
        _ => Side::Near,
    };
    match (s, x) {
        (Side::In, Side::Out) => Side::In,
        (Side::Out, _) | (_, Side::In) => Side::Out,
        _ => Side::Near,
    }
}

/// The signed bound to the union of the bosses (`+∞` when there is none).
fn kept_signed(bosses: &[Boss], point: Point3) -> f64 {
    bosses
        .iter()
        .map(|boss| boss.signed(point))
        .fold(f64::INFINITY, f64::min)
}

/// The candidate's surface is the boundary of `E`, and its material is
/// `E`'s, at every sampled point. See the module docs.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn matches_reading(
    source: &Topology,
    solid: SolidId,
    topo: &Topology,
    result: SolidId,
    slab: &Slab,
    grown: &Slab,
    bosses: &[Boss],
    seed: u64,
) -> Result<(), Disagreement> {
    let part = diagonal(topo, result)?.max(diagonal(source, solid)?);
    let deflection = part * DEFLECTION_REL;
    let band = SURFACE_REL.mul_add(part, SURFACE_ABS);
    let decide = DECIDE_BANDS * band;
    let result_mesh = sound(topo, result, deflection, "the result")?;
    edges_on_faces(source, solid, topo, result, band)?;
    let source_mesh = tessellate_solid(source, solid, deflection)?;
    let options = ClassifyOptions {
        tolerance: band,
        ..ClassifyOptions::default()
    };
    let mut source_reader = SourceReader::new(
        BoundaryGauge::new(source, solid, band)?,
        prepare(source, solid)?,
        options.clone(),
        band,
        decide,
    );
    let mut result_reader = SourceReader::new(
        BoundaryGauge::new(topo, result, band)?,
        prepare(topo, result)?,
        options,
        band,
        decide,
    );
    let sides = |point: Point3| {
        (
            side(slab.signed(slab.local(point)), decide),
            side(kept_signed(bosses, point), decide),
        )
    };

    // The candidate's surface lies on E's.
    let mut result_points = surface_points(topo, result, &result_mesh, seed)?;
    result_points.extend(face_interior_points(topo, result, deflection)?);
    for point in result_points {
        let p = slab.signed(slab.local(point));
        let c = kept_signed(bosses, point);
        let to_source = source_reader.gauge_distance(point)?;
        if to_source > band && p.abs() > band && c.abs() > band {
            return disagree(format!(
                "a result surface point lies off the edit's boundary ({:e})",
                to_source.min(p.abs()).min(c.abs())
            ));
        }
        let s = source_reader.side_at(point, to_source)?;
        match reading_side(s, side(p, decide), side(c, decide)) {
            Side::In => {
                return disagree(format!(
                    "a result surface point {point:?} lies inside the edit's body"
                ));
            }
            Side::Out => {
                return disagree(format!(
                    "a result surface point {point:?} lies outside the edit's body"
                ));
            }
            Side::Near => {}
        }
    }

    // E's surface lies on the candidate's: the source's outside the slab,
    // the slab's new floor outside the bosses, the bosses' inside the slab.
    let mut covered = |point: Point3, what: &str| -> Result<(), Disagreement> {
        let distance = result_reader.gauge_distance(point)?;
        if distance > band {
            return disagree(format!(
                "a point of the edit's boundary on {what} lies off the result ({distance:e})"
            ));
        }
        Ok(())
    };
    for point in surface_points(source, solid, &source_mesh, seed ^ 0x5EED)? {
        if slab.signed(slab.local(point)) > decide {
            covered(point, "the source")?;
        }
    }
    let floor: Vec<Point3> = cap_samples(slab, seed, 0.0)
        .into_iter()
        .map(|local| slab.world(local))
        .collect();
    for &point in &floor {
        if sides(point).1 == Side::Out && source_reader.side(point)? == Side::In {
            covered(point, "the slab's floor")?;
        }
    }
    let surfaces: Vec<(Point3, Vec3)> = bosses.iter().flat_map(|boss| boss.samples(seed)).collect();
    for &(point, _) in &surfaces {
        if sides(point).0 == Side::In && source_reader.side(point)? == Side::In {
            covered(point, "a kept boss")?;
        }
    }

    // Material agrees on both sides of both meshes, the floor and the
    // bosses' surfaces.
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
    for &point in floor.iter().step_by(PROBE_FACE_STRIDE) {
        probes.push(point + slab.n * step);
        probes.push(point - slab.n * step);
    }
    for &(point, normal) in surfaces.iter().step_by(PROBE_FACE_STRIDE) {
        probes.push(point + normal * step);
        probes.push(point - normal * step);
    }
    // Either side of the grown prism's faces: past the slab the source must
    // keep all it has there (the bosses).
    let boundary = slab_boundary(grown, seed.rotate_left(29));
    for (local, normal) in slab_boundary_normals(grown, &boundary)
        .into_iter()
        .step_by(PROBE_FACE_STRIDE)
    {
        let point = grown.world(local);
        probes.push(point + normal * step);
        probes.push(point - normal * step);
    }
    for point in probes {
        let (p, c) = sides(point);
        // The source is read only where the slab and bosses leave it open.
        let expected = if p == Side::In && c == Side::Out {
            Side::Out
        } else {
            reading_side(source_reader.side(point)?, p, c)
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
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// The values a decided or undecided side allows.
    fn values(side: Side) -> &'static [bool] {
        match side {
            Side::In => &[true],
            Side::Out => &[false],
            Side::Near => &[false, true],
        }
    }

    /// `reading_side` decides `E = S ∖ (P ∖ C)` exactly when every value the
    /// three sides allow gives the same membership, and never otherwise.
    #[test]
    fn reading_side_decides_exactly_what_the_sides_force() {
        let sides = [Side::In, Side::Out, Side::Near];
        for s in sides {
            for p in sides {
                for c in sides {
                    let mut seen = std::collections::BTreeSet::new();
                    for &sv in values(s) {
                        for &pv in values(p) {
                            for &cv in values(c) {
                                // In `P ∖ C`, then in `S` but not there.
                                let removed = pv && !cv;
                                seen.insert(sv && !removed);
                            }
                        }
                    }
                    let want = match seen.iter().copied().collect::<Vec<_>>()[..] {
                        [true] => Side::In,
                        [false] => Side::Out,
                        _ => Side::Near,
                    };
                    assert_eq!(reading_side(s, p, c), want, "{s:?} {p:?} {c:?}");
                }
            }
        }
    }

    /// Two treads on one plane are two faces: a body that runs one of them
    /// together with the moved face has lost a step, though the other still
    /// has a face on the plane.
    #[test]
    fn a_tread_is_looked_for_at_its_own_place() {
        let body = |tops: [f64; 3]| {
            let [left, middle, right] = tops;
            let mut outline = vec![[0.0, 0.0], [12.0, 0.0]];
            for (top, [from, to]) in [
                (right, [12.0, 8.0]),
                (middle, [8.0, 4.0]),
                (left, [4.0, 0.0]),
            ] {
                if outline.last() != Some(&[from, top]) {
                    outline.push([from, top]);
                }
                outline.push([to, top]);
            }
            let mut topo = Topology::new();
            let points: Vec<Point3> = outline
                .iter()
                .map(|&[x, y]| Point3::new(x, y, 0.0))
                .collect();
            let wire =
                remus_topology::builder::make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
            let face =
                remus_topology::builder::make_planar_face_from_wire(&mut topo, wire).unwrap();
            let up = Vec3::new(0.0, 0.0, 5.0);
            let solid = crate::extrude::extrude(&mut topo, face, up, 5.0).unwrap();
            (topo, solid)
        };
        let (source, solid) = body([2.0, 6.0, 2.0]);
        let top = solid_faces(&source, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(source.face(face).unwrap().surface(), FaceSurface::Plane { normal, d }
                    if normal.y() > 0.5 && *d > 5.0)
            })
            .unwrap();
        let depth = 4.0 + 2e-5;
        let mut slab = read_section(&source, solid, &[top], depth, Way::Inward)
            .unwrap()
            .slab;
        slab.origin = slab.origin - slab.n * depth;
        let steps = Steps::read(&source, solid, &[top], &slab).unwrap();
        assert_eq!(steps.treads.len(), 2);
        let low = 2.0 - 2e-5;
        for (tops, kept) in [
            ([2.0, low, 2.0], true),
            ([low, low, 2.0], false),
            ([2.0, low, low], false),
            ([low, low, low], false),
            ([2.0, 2.0, 2.0], false),
        ] {
            let (topo, result) = body(tops);
            assert_eq!(steps.kept(&topo, result, &slab).is_ok(), kept, "{tops:?}");
        }
    }
}
