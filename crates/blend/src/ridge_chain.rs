//! One blend band along a tangent chain whose faces change on both sides.
//!
//! After a boss's seam with a block has been filleted, the block's sharp top
//! edge no longer ends at the boss. It runs into the seam's torus band and
//! carries on tangentially as the band's end section on the front wall, then
//! up the mitre between the band and the wall's own seam cylinder, until it
//! fades out where those two meet the boss tangentially. That is one smooth
//! ridgeline, but its faces change on both sides along the way: the wall
//! hands over to the seam cylinder on one side, the top to the torus on the
//! other. A stripe is computed against one face pair, so the walking builder
//! refuses it ([`BlendError::UnsupportedSeamCrossing`]), and
//! [`crate::rail_chain`] only covers a chain that keeps one face throughout.
//!
//! The ball rolls against one face on each side at a time and leaves a face
//! where its contact crosses the tangent seam onto the next one: a station of
//! its own, not a chain vertex (the ball reaches the torus before the chain
//! does). Each side's switches are found by bisection, so at each the ball
//! touches both faces at one seam point and the two runs share that section.
//! Where the chain ends on a vertex at which its last two faces are tangent,
//! the band runs out there: the ball's contacts close onto that vertex and the
//! band ends in a point instead of a section.
//!
//! The walked band is a NURBS surface through its sections, linear between
//! stations, so its long boundaries are exactly the contact polylines the
//! faces are trimmed along; like every walked band it is an approximation.
//! A fillet is exact wherever the band has a closed form, though: while the
//! ball touches two planes and the spine is on their common straight edge,
//! the band is the planes' fillet cylinder, and while it touches a plane and
//! a cylinder square to it and the spine is on their circle, it is the torus
//! the ball sweeps round the cylinder's axis. Each such run, wherever it
//! falls along the march, is stored as that exact face, trimmed along lines
//! or arcs on its supports, and the walked stretches meet it on the circle
//! it starts or ends on (`exact_runs`). A walked stretch beside a run gains
//! one station next to that circle, the circle carried a short way along
//! the run, so it leaves the circle tangent to the exact face (G1) instead
//! of along the chord to its next station (`walked_band`).
//!
//! A chamfer is the ruled surface between the contacts of the ball whose
//! chord it is, which sets back the requested distance from a right-angled
//! edge and runs out with the fillet's contacts.
//!
//! A chain that keeps one face on each side may run out at both ends: each
//! half of an equal-diameter pipe tee's seam, whose walls are tangent where
//! the two half-ellipses cross. There is no section to start from, so the
//! march starts in the middle and walks out to both vertices, and the band
//! is a lune between its two contacts, convex or concave. Where a face's own
//! periodic seam (the branch wall's ruling) stands on the chain, the contact
//! crosses it: the seam is split there and the face is cut in two pieces
//! either side of it. Several such chains meet only at their run-out
//! vertices, so they need no vertex blend. A fillet along such a chain is
//! walked as a true rolling ball ([`RollingBallBlend`]: both contacts one
//! radius along their faces' unit normals from one centre), since the
//! section-plane form of the other walks drifts off the ball as the faces
//! turn tangent toward the run-out ends.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::analytic::edge_material_frames_at;
use crate::blend_func::{
    BallChordChamferBlend, BlendContext, BlendFunction, BlendParams, ConstRadBlend,
    RollingBallBlend,
};
use crate::body_edit::EditScope;
use crate::builder_utils::{
    FlippedNormalSurface, PlaneAdapter, add_certified_curve_edge, recurve_certified_edge,
    surface_ref_or_adapter,
};
use crate::fillet_builder::{
    ball_side, live_boundary_wires, make_end_arc, sections_to_contact_curve, stitch_end,
};
use crate::rail_chain::{
    SupportSeam, chain_ends, effective_use, reversed_loop, seam_offset, shared_vertex,
    support_seam, turn,
};
use crate::section::CircSection;
use crate::spine::Spine;
use crate::trimmer::{self, CutPiece};
use crate::walker::{Walker, WalkerConfig, approximate_blend_surface_linear_v, section_arc};
use crate::{BlendError, BlendFaceOrigins, BlendResult};

mod crossed_crease;
mod exact_runs;
mod join_certificate;

use exact_runs::{Piece, band_pieces};
use join_certificate::Join;

/// The blend to put along the ridge.
#[derive(Debug, Clone, Copy)]
pub enum RidgeBlend {
    /// A rolling-ball fillet of this radius.
    Fillet(f64),
    /// A chamfer setting back this far along both faces of a right-angled
    /// edge: the chord of the ball of that radius.
    Chamfer(f64),
}

impl RidgeBlend {
    fn size(self) -> f64 {
        match self {
            Self::Fillet(size) | Self::Chamfer(size) => size,
        }
    }
}

/// Largest station step, as a fraction of the chain's length (the walker's).
const MAX_STEP_FRACTION: f64 = 0.05;
/// Largest turn of either contact direction between consecutive stations
/// (2°): it bounds how far the band's linear spans sag off the true blend.
const MAX_TURN: f64 = 0.035;
/// Largest distance, relative to the blend's size, between a section solved
/// halfway between two stations and the straight interpolation of theirs:
/// it bounds how far the band's linear spans sag off the true blend where its
/// sections move and twist rather than turn (up a mitre).
const MAX_SAG: f64 = 1e-4;
/// Bisection steps for a face switch.
const BISECTIONS: usize = 80;
/// Normals closer than this (as `1 − cos`) make the faces tangent at a chain
/// end, so the band runs out there.
const TANGENT_END: f64 = 1e-9;
/// The run-out march stops once the band is this narrow, relative to its
/// size, and closes onto the end vertex.
const RUNOUT_WIDTH: f64 = 1e-4;

/// The faces along one side of the chain, in march order.
struct Side {
    faces: Vec<FaceId>,
    /// `seams[i]` is where `faces[i]` hands over to `faces[i + 1]`.
    seams: Vec<SupportSeam>,
}

/// The chain's two sides, oriented in march order.
struct Ridge {
    sides: [Side; 2],
    concave: bool,
    /// The march runs from the spine's end to its start.
    reversed: bool,
    /// Where the band runs out.
    run_out: RunOut,
}

/// Which chain ends are run-out vertices, where the chain's two faces are
/// tangent and the band narrows to a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RunOut {
    /// Neither: the band ends in a section at both ends.
    Neither,
    /// The end the march stops at.
    AtEnd,
    /// Both (one face on each side throughout): the march starts in the
    /// middle and walks out to both vertices, and the band is a lune between
    /// its two contacts.
    AtBothEnds,
}

impl Ridge {
    /// The chain end the march stops at is a run-out vertex.
    fn runs_out(&self) -> bool {
        self.run_out != RunOut::Neither
    }

    /// Both chain ends are run-out vertices.
    fn runs_out_at_both_ends(&self) -> bool {
        self.run_out == RunOut::AtBothEnds
    }
}

/// The sections of the march.
struct March {
    sections: Vec<CircSection>,
    /// For each side, the index of the section where it hands over to its
    /// next face; the next run starts there.
    switches: [Vec<usize>; 2],
}

/// Blend each chain in `chains` as one band, in turn, when every one of them
/// is a ridge whose faces change along the way; `None` when one is not.
///
/// Each chain is blended on the result of the one before, so chains that do
/// not share a face (the block's two top edges into a seam band) come off
/// independently.
///
/// # Errors
///
/// Returns [`BlendError`] when a chain qualifies but its march, a trim or the
/// assembly fails.
#[allow(clippy::too_many_arguments)]
pub fn blend_all(
    topo: &mut Topology,
    solid: SolidId,
    chains: &[Vec<EdgeId>],
    blend: RidgeBlend,
    original_faces: &[FaceId],
    inner_shells: &[ShellId],
    requested: &[EdgeId],
) -> Result<Option<BlendResult>, BlendError> {
    if chains.is_empty() {
        return Ok(None);
    }
    // Every chain must qualify on the input before any is built.
    {
        let adjacency = topo.build_adjacency(solid)?;
        for chain in chains {
            let spine = Spine::from_chain(topo, chain.clone())?;
            let Some(ridge) = detect(topo, &adjacency, &spine)? else {
                return Ok(None);
            };
            // Only the fillet's lune is qualified for a band that runs out at
            // both ends; a chamfer there keeps the routes it had before.
            if matches!(blend, RidgeBlend::Chamfer(_))
                && (ridge.runs_out_at_both_ends() || ridge.concave)
            {
                return Ok(None);
            }
        }
    }
    let mut current = solid;
    let mut current_faces = original_faces.to_vec();
    let mut origins: Option<BlendFaceOrigins> = None;
    for chain in chains {
        let adjacency = topo.build_adjacency(current)?;
        let spine = Spine::from_chain(topo, chain.clone())?;
        let mut scope = EditScope::new(topo, current_faces.iter().copied())?;
        let Some(result) = blend_one(
            topo,
            current,
            &adjacency,
            &spine,
            blend,
            &mut scope,
            &current_faces,
            inner_shells,
        )?
        else {
            return Ok(None);
        };
        let Some(step) = result.face_origins else {
            return Ok(None);
        };
        origins = Some(match origins {
            None => step,
            Some(before) => compose(&before, &step),
        });
        current = result.solid;
        // The next chain rebuilds the outer shell from these faces and keeps
        // the inner shells as they stand, so only the outer shell's faces go
        // here: a cavity face listed too would land in both shells.
        let outer = topo.solid(current)?.outer_shell();
        current_faces = topo.shell(outer)?.faces().to_vec();
    }
    Ok(Some(BlendResult {
        solid: current,
        succeeded: requested.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: origins,
        engine: crate::BlendEngine::Walking,
    }))
}

/// Whether every chain in `chains` runs out at both ends: it keeps one face
/// on each side, and those faces are tangent at both of its end vertices, so
/// the band narrows to nothing there (each half of an equal-diameter pipe
/// tee's seam). Such a chain needs no stripe end or vertex blend, even where
/// several of them meet at one vertex, and [`blend_all`] builds it.
///
/// # Errors
///
/// Returns [`BlendError`] when a chain's spine or a topology lookup fails.
pub fn all_run_out_at_both_ends(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    chains: &[Vec<EdgeId>],
) -> Result<bool, BlendError> {
    if chains.is_empty() {
        return Ok(false);
    }
    for chain in chains {
        let spine = Spine::from_chain(topo, chain.clone())?;
        if !detect(topo, adjacency, &spine)?.is_some_and(|ridge| ridge.runs_out_at_both_ends()) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The face lineage of two blends applied one after the other.
fn compose(first: &BlendFaceOrigins, second: &BlendFaceOrigins) -> BlendFaceOrigins {
    let through = |face: FaceId| -> FaceId {
        second
            .survived
            .iter()
            .find(|(from, _)| *from == face)
            .map_or(face, |&(_, to)| to)
    };
    let mut created: Vec<(FaceId, Vec<FaceId>)> = first
        .created
        .iter()
        .map(|(face, sources)| (through(*face), sources.clone()))
        .collect();
    // A face the second blend made from one the first blend made traces back
    // to the first blend's sources; one made from an input face, to it.
    for (face, sources) in &second.created {
        let mut traced = Vec::new();
        for &source in sources {
            match first
                .survived
                .iter()
                .find(|(_, to)| *to == source)
                .map(|&(from, _)| from)
            {
                Some(original) => traced.push(original),
                None => {
                    if let Some((_, earlier)) =
                        first.created.iter().find(|(made, _)| *made == source)
                    {
                        traced.extend(earlier.iter().copied());
                    }
                }
            }
        }
        created.push((*face, traced));
    }
    BlendFaceOrigins {
        survived: first
            .survived
            .iter()
            .map(|&(from, to)| (from, through(to)))
            .collect(),
        deleted: first
            .deleted
            .iter()
            .chain(&second.deleted)
            .copied()
            .collect(),
        created,
        created_unattributed: first
            .created_unattributed
            .iter()
            .chain(&second.created_unattributed)
            .copied()
            .collect(),
    }
}

/// Blend `spine` as one band when it is a ridge whose faces change along the
/// way, or `None` when it is not one.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn blend_one(
    topo: &mut Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    spine: &Spine,
    blend: RidgeBlend,
    scope: &mut EditScope,
    original_faces: &[FaceId],
    inner_shells: &[ShellId],
) -> Result<Option<BlendResult>, BlendError> {
    let Some(ridge) = detect(topo, adjacency, spine)? else {
        return Ok(None);
    };
    if let RidgeBlend::Fillet(radius) = blend
        && !ridge.concave
        && ridge.runs_out()
        && !ridge.runs_out_at_both_ends()
        && let Some(result) =
            crate::equal_radius_boss_corner::blend(topo, solid, adjacency, spine, radius)?
    {
        return Ok(Some(result));
    }
    let spine_edges = spine.edges();
    let length = spine.length();
    let size = blend.size();
    // A fillet that runs up onto the crease between two earlier rounds of
    // one radius whose axes cross has its sections there in closed form.
    let crease = match blend {
        RidgeBlend::Fillet(radius) => {
            let crease = crossed_crease::locate(topo, adjacency, &ridge, spine)?;
            if let Some(crease) = &crease {
                crease.admit(radius, spine_edges[0])?;
            }
            crease
        }
        RidgeBlend::Chamfer(_) => None,
    };
    let (spine_start, spine_end) = chain_ends(topo, spine_edges)?;
    let (v_start, v_end) = if ridge.reversed {
        (spine_end, spine_start)
    } else {
        (spine_start, spine_end)
    };
    let s_of = |d: f64| if ridge.reversed { length - d } else { d };
    // A concave upright that leans and runs down onto a crease one side
    // reaches early (a room's leaning end wall) starts under a cap that is
    // not square to it. Only that family starts on an exact cylinder run cut
    // by its cap (below); every other ridge keeps the start it had.
    let oblique_cap = if ridge.concave && crease.as_ref().is_some_and(crossed_crease::Crease::leans)
    {
        let tangent = spine.tangent(topo, s_of(0.0))?;
        start_cap(topo, adjacency, &ridge, v_start, original_faces)?.filter(|cap| {
            let along = cap.plane.0.dot(tangent).abs();
            1.0 - along > exact_runs::SQUARE && along >= exact_runs::MIN_ALONG
        })
    } else {
        None
    };

    let (march, crossings) = {
        let mut surfaces: [Vec<(FaceSurface, bool)>; 2] = [Vec::new(), Vec::new()];
        for (side, list) in ridge.sides.iter().zip(surfaces.iter_mut()) {
            for &face in &side.faces {
                let face = topo.face(face)?;
                list.push((face.surface().clone(), face.is_reversed()));
            }
        }
        let mut adapters: [Vec<Option<PlaneAdapter>>; 2] = [
            surfaces[0].iter().map(|_| None).collect(),
            surfaces[1].iter().map(|_| None).collect(),
        ];
        let [adapters_a, adapters_b] = &mut adapters;
        let bases: [Vec<&dyn ParametricSurface>; 2] = [
            surfaces[0]
                .iter()
                .zip(adapters_a.iter_mut())
                .map(|((surface, _), adapter)| surface_ref_or_adapter(surface, adapter))
                .collect(),
            surfaces[1]
                .iter()
                .zip(adapters_b.iter_mut())
                .map(|((surface, _), adapter)| surface_ref_or_adapter(surface, adapter))
                .collect(),
        ];
        let flipped: [Vec<FlippedNormalSurface<'_>>; 2] = [
            bases[0]
                .iter()
                .map(|&base| FlippedNormalSurface::new(base))
                .collect(),
            bases[1]
                .iter()
                .map(|&base| FlippedNormalSurface::new(base))
                .collect(),
        ];
        let side_surfaces = |k: usize| -> Vec<&dyn ParametricSurface> {
            bases[k]
                .iter()
                .zip(&flipped[k])
                .zip(&surfaces[k])
                .map(|((&base, flipped), (_, reversed))| {
                    ball_side(base, flipped, *reversed, ridge.concave)
                })
                .collect()
        };
        let sides = [side_surfaces(0), side_surfaces(1)];
        let config = WalkerConfig {
            // Quadric supports; see `compute_stripe_for_spine`.
            tol_3d: 5.0 * remus_math::tolerance::Tolerance::new().linear,
            ..WalkerConfig::default()
        };
        let context = MarchContext {
            topo,
            ridge: &ridge,
            spine,
            sides: &sides,
            config,
            s_of: &s_of,
            span: length,
        };
        // A band that runs out at both ends rolls on curved supports away
        // from its spine (the tee's two walls), where only the true rolling
        // ball keeps the band on the ball's surface: the projected-normal
        // section stands off it by an error growing as `R³`.
        let run = |context: &MarchContext<'_>| match blend {
            RidgeBlend::Fillet(radius) if ridge.runs_out_at_both_ends() => {
                march(context, &RollingBallBlend { radius }, size)
            }
            RidgeBlend::Fillet(radius) => march(context, &ConstRadBlend { radius }, size),
            RidgeBlend::Chamfer(distance) => {
                march(context, &BallChordChamferBlend { distance }, size)
            }
        };
        if ridge.runs_out_at_both_ends() {
            // From the middle, where the band is widest, out to each end;
            // the backward half reversed, then the forward half after the
            // section they share.
            let middle = 0.5 * length;
            let backward_s = |d: f64| middle - d;
            let forward_s = |d: f64| middle + d;
            let backward = run(&MarchContext {
                s_of: &backward_s,
                span: middle,
                ..context
            })?;
            let forward = run(&MarchContext {
                s_of: &forward_s,
                span: length - middle,
                ..context
            })?;
            let mut sections = backward.sections;
            sections.reverse();
            sections.extend(forward.sections.into_iter().skip(1));
            let crossings = match blend {
                RidgeBlend::Fillet(radius) => {
                    seam_crossings(&context, &RollingBallBlend { radius }, &mut sections)?
                }
                RidgeBlend::Chamfer(distance) => {
                    seam_crossings(&context, &BallChordChamferBlend { distance }, &mut sections)?
                }
            };
            (
                March {
                    sections,
                    switches: [Vec::new(), Vec::new()],
                },
                crossings,
            )
        } else {
            let march = if let (Some(crease), RidgeBlend::Fillet(radius)) = (&crease, blend) {
                crease.march(&context, radius, size, run)?
            } else {
                run(&context)?
            };
            (march, [Vec::new(), Vec::new()])
        }
    };
    let mut sections = march.sections;
    let mut switches = march.switches;
    let count = sections.len();
    // The ball's contacts close onto each run-out vertex: the end one, and
    // the start one too when the chain runs out at both ends.
    let mut closures = Vec::with_capacity(2);
    if ridge.runs_out() {
        closures.push((count - 1, v_end));
    }
    if ridge.runs_out_at_both_ends() {
        closures.push((0, v_start));
    }
    for (at, vertex) in closures {
        let point = topo.vertex(vertex)?.point();
        let last = &sections[at];
        let chord_mid = Point3::new(
            f64::midpoint(last.p1.x(), last.p2.x()),
            f64::midpoint(last.p1.y(), last.p2.y()),
            f64::midpoint(last.p1.z(), last.p2.z()),
        );
        let center = point + (last.center - chord_mid);
        sections[at] = CircSection {
            p1: point,
            p2: point,
            center,
            radius: last.radius,
            uv1: last.uv1,
            uv2: last.uv2,
            t: last.t,
        };
    }

    // While the ball touches two planes along their common edge, or a plane
    // and a cylinder square to it along their circle, the band is exactly
    // their fillet cylinder or torus: put those sections on it.
    let touch = 1e-5 * size.max(1.0);
    let linear = remus_math::tolerance::Tolerance::new().linear;
    // The march as walked, for the band built with only a run that starts
    // it when the runs found anywhere leave a sliver of a piece (below).
    let mut walked = Some((sections.clone(), switches.clone()));
    let runs = loop {
        let from_start_only = walked.is_none();
        let runs = match blend {
            // A band that runs out at both ends is walked throughout.
            _ if ridge.runs_out_at_both_ends() => Vec::new(),
            RidgeBlend::Fillet(radius) => exact_runs::find(
                topo,
                &ridge,
                spine_edges,
                &mut switches,
                &mut sections,
                radius,
                touch,
                from_start_only,
                oblique_cap.is_some(),
            )?,
            RidgeBlend::Chamfer(_) => Vec::new(),
        };
        for run in &runs {
            for section in &mut sections[run.start..=run.end] {
                run.form.place(section);
            }
        }
        // A run may have gained a section where the spine leaves its edge.
        let count = sections.len();

        // Every run starts and ends on its face's boundary: an end edge, or
        // the seam it hands over at. The walker leaves the contact within
        // its own tolerance of that edge; put it on the edge, so the vertex
        // the trims split it at is certified.
        for k in 0..2 {
            let faces = &ridge.sides[k].faces;
            let mut stops = vec![(0, faces[0])];
            for (run, &at) in switches[k].iter().enumerate() {
                stops.push((at, faces[run]));
            }
            if !ridge.runs_out() {
                stops.push((count - 1, faces[faces.len() - 1]));
            }
            for (at, face) in stops {
                let section = &mut sections[at];
                let contact = if k == 0 {
                    &mut section.p1
                } else {
                    &mut section.p2
                };
                if let Some(foot) = boundary_foot(topo, face, *contact, touch)? {
                    *contact = foot;
                }
            }
        }
        // Where a run starts or ends on a side's handover, centre that
        // section on the contact, which now lies on its seam, so the circle
        // the run and its neighbour share passes through both of its
        // vertices. A run that starts where the one before it ends takes
        // that run's circle, and is walked instead when the circle is not
        // one of its own.
        let mut settled: Vec<exact_runs::ExactRun> = Vec::with_capacity(runs.len());
        for run in runs {
            let handing = |at: usize| -> Vec<usize> {
                (0..2).filter(|&k| switches[k].contains(&at)).collect()
            };
            let holds = if settled.last().is_some_and(|last| last.end == run.start) {
                run.form.holds(&sections[run.start], linear)
            } else {
                run.form
                    .settle(&mut sections[run.start], &handing(run.start))
            } && run.form.settle(&mut sections[run.end], &handing(run.end));
            if holds {
                settled.push(run);
            }
        }
        // Two runs a sliver of the band apart (a band wrapping a round
        // barely larger than itself) leave a piece, exact or walked, whose
        // contact is far shorter than the band is wide, and its contact
        // edges and section arcs too short to mesh. The band is then built
        // as it was before runs could sit past the march's start: from the
        // march as walked, with a run that starts it, if any, and one walked
        // surface on. The sections the dropped runs placed or inserted go
        // with them.
        let sliver = settled.iter().any(|run| run.start > 0)
            && exact_runs::leaves_short_piece(&settled, &sections, exact_runs::SHORT_PIECE * size);
        match walked.take() {
            Some((as_walked, walked_switches)) if sliver => {
                log::debug!(
                    "ridge chain: exact runs leave a piece shorter than {} of the band's size; one walked surface on from the march's start",
                    exact_runs::SHORT_PIECE
                );
                sections = as_walked;
                switches = walked_switches;
            }
            _ => break settled,
        }
    };
    let count = sections.len();
    let pieces = band_pieces(&runs, count);
    // A band that starts on two planes against a planar cap not square to
    // it (a leaning upright under a level top) runs on and is cut by the
    // cap's plane: its contacts slide along their rulings onto the cap, and
    // its start edge is the ellipse the cap cuts from the band's cylinder.
    // The cut must stay on the faces it trims; otherwise the ridge is left
    // to the routes it had before this family was recognised.
    let oblique_start = match &oblique_cap {
        None => None,
        Some(cap) => {
            let cut = match pieces.first() {
                Some(piece) if piece.start == 0 && piece.end > 0 => piece
                    .form
                    .as_ref()
                    .and_then(|form| form.oblique_cut(cap.plane, &sections[0]))
                    .map(|cut| (piece.end, cut)),
                _ => None,
            };
            let Some((end, (contacts, ellipse))) = cut else {
                return Ok(None);
            };
            let ends = [sections[end].p1, sections[end].p2];
            let walls = [ridge.sides[0].faces[0], ridge.sides[1].faces[0]];
            if !cap.holds_cut(
                topo,
                v_start,
                walls,
                contacts,
                ends,
                sections[0].center,
                [linear, touch],
            )? {
                return Ok(None);
            }
            Some((cap.plane, contacts, ellipse))
        }
    };
    if let Some((_, [p1, p2], _)) = &oblique_start {
        sections[0].p1 = *p1;
        sections[0].p2 = *p2;
    }
    // A walked piece beside an exact run leaves their shared circle along
    // the run's own tangent (`walked_band`), with contacts of its own; one
    // with no exact neighbour is built as before, on the band's contact
    // polylines.
    //
    // Its column beside each run is certified against the faces its contact
    // edges trim there: the face each side is on for the segment leaving the
    // shared circle, which at a handover is the next face, not the run's
    // support. The faces are read as the trims below assign them.
    let trimmed = |k: usize, segment: usize| -> Result<&FaceSurface, BlendError> {
        let face = switches[k].iter().filter(|&&at| at <= segment).count();
        let face = *ridge.sides[k]
            .faces
            .get(face)
            .ok_or(BlendError::TrimmingFailure {
                face: ridge.sides[k].faces[0],
            })?;
        Ok(topo.face(face)?.surface())
    };
    // The neighbouring runs of each walked piece, start then end, and owned
    // copies of the faces its joins trim, which outlive the trims below.
    let neighbours = |index: usize| -> [Option<&exact_runs::RunForm>; 2] {
        if pieces[index].form.is_some() {
            return [None, None];
        }
        [
            index.checked_sub(1).and_then(|i| pieces[i].form.as_ref()),
            pieces.get(index + 1).and_then(|next| next.form.as_ref()),
        ]
    };
    let join_faces = pieces
        .iter()
        .enumerate()
        .map(|(index, piece)| {
            let mut faces = [None, None];
            for (end, segment) in [(0, piece.start), (1, piece.end - 1)] {
                if neighbours(index)[end].is_some() {
                    faces[end] = Some([trimmed(0, segment)?.clone(), trimmed(1, segment)?.clone()]);
                }
            }
            Ok(faces)
        })
        .collect::<Result<Vec<_>, BlendError>>()?;
    let joins: Vec<[Option<Join<'_>>; 2]> = join_faces
        .iter()
        .enumerate()
        .map(|(index, faces)| {
            let forms = neighbours(index);
            [0, 1].map(|end| {
                let (form, faces) = (forms[end]?, faces[end].as_ref()?);
                Some(Join {
                    form,
                    supports: [&faces[0], &faces[1]],
                })
            })
        })
        .collect();
    let mut meeting = pieces
        .iter()
        .zip(&joins)
        .map(|(piece, &meets)| walked_band(&sections[piece.start..=piece.end], meets, linear))
        .collect::<Result<Vec<_>, BlendError>>()?;

    #[allow(clippy::cast_precision_loss)]
    let station = |index: usize| index as f64 / (count - 1) as f64;
    log::debug!(
        target: "remus_approx",
        "blend: ridge chain over {}+{} faces — {} walked sections ({} exact runs over {} sections), approximate NURBS blend surface",
        ridge.sides[0].faces.len(),
        ridge.sides[1].faces.len(),
        pieces
            .iter()
            .filter(|piece| piece.form.is_none())
            .map(|piece| piece.end - piece.start + 1)
            .sum::<usize>(),
        runs.len(),
        runs.iter().map(|run| run.end - run.start + 1).sum::<usize>(),
    );
    let contacts = [
        sections_to_contact_curve(&sections, |section| section.p1)?,
        sections_to_contact_curve(&sections, |section| section.p2)?,
    ];
    let mut replacements = remus_math::det_hash::DetHashMap::default();
    let current = |replacements: &remus_math::det_hash::DetHashMap<FaceId, FaceId>,
                   face: FaceId| replacements.get(&face).copied().unwrap_or(face);
    let pick = |section: &CircSection, k: usize| if k == 0 { section.p1 } else { section.p2 };
    let piece_of = |from: usize| -> Option<(usize, &Piece)> {
        pieces
            .iter()
            .enumerate()
            .find(|(_, piece)| piece.start <= from && from < piece.end)
    };

    // Each side's faces, in march order: each run ends where the next one
    // starts, on the vertex the earlier trim made. A face's contact splits
    // where the band changes between pieces, at a vertex of its own.
    // `segments[k]` holds side `k`'s contact edges in march order, each with
    // the sections it spans and the face it bounds.
    let mut segments: [Vec<(usize, usize, EdgeId, FaceId)>; 2] = [Vec::new(), Vec::new()];
    let mut vertices: [remus_math::det_hash::DetHashMap<usize, VertexId>; 2] = [
        remus_math::det_hash::DetHashMap::default(),
        remus_math::det_hash::DetHashMap::default(),
    ];
    let mut side_ends: [(VertexId, VertexId); 2] = [(v_start, v_start), (v_start, v_start)];
    for k in 0..2 {
        let side = &ridge.sides[k];
        let face_count = side.faces.len();
        let mut first_vertex = None;
        let mut last_vertex = None;
        for (index, &original) in side.faces.iter().enumerate() {
            let first = if index == 0 {
                0
            } else {
                switches[k][index - 1]
            };
            let last = if index + 1 == face_count {
                count - 1
            } else {
                switches[k][index]
            };
            let face = current(&replacements, original);
            let mut wire = topo.wire(topo.face(face)?.outer_wire())?.edges().to_vec();
            let failure = BlendError::TrimmingFailure { face: original };
            let (from_vertex, to_vertex) = {
                let mut edit = scope.edit(&mut replacements);
                let from = trimmer::boundary_vertex_at(
                    topo,
                    &mut edit,
                    face,
                    &mut wire,
                    pick(&sections[first], k),
                    touch,
                    spine_edges,
                )?;
                let to = trimmer::boundary_vertex_at(
                    topo,
                    &mut edit,
                    face,
                    &mut wire,
                    pick(&sections[last], k),
                    touch,
                    spine_edges,
                )?;
                let (Some(from), Some(to)) = (from, to) else {
                    return Err(failure);
                };
                // Where the contact crosses the face's own periodic seam,
                // the seam is split and the contact meets it there.
                for &at in &crossings[k] {
                    if first < at && at < last {
                        let Some(vertex) = trimmer::boundary_vertex_at(
                            topo,
                            &mut edit,
                            face,
                            &mut wire,
                            pick(&sections[at], k),
                            touch,
                            spine_edges,
                        )?
                        else {
                            return Err(failure);
                        };
                        vertices[k].insert(at, vertex);
                    }
                }
                (from, to)
            };
            // A handover's vertex is the one both faces' trims meet at.
            for (at, vertex) in [(first, from_vertex), (last, to_vertex)] {
                if vertices[k]
                    .insert(at, vertex)
                    .is_some_and(|known| known != vertex)
                {
                    return Err(failure);
                }
            }
            // The contact from `first` to `last`, split where the band
            // changes piece.
            let mut stops = vec![first];
            stops.extend(
                pieces
                    .iter()
                    .map(|piece| piece.start)
                    .chain(crossings[k].iter().copied())
                    .filter(|&at| first < at && at < last),
            );
            stops.compact_sort_unstable();
            stops.dedup();
            stops.push(last);
            let mut run_edges: Vec<(usize, usize, EdgeId)> = Vec::with_capacity(stops.len() - 1);
            for pair in stops.windows(2) {
                let (from, to) = (pair[0], pair[1]);
                let from_v = vertices[k][&from];
                let to_v = if to == last {
                    to_vertex
                } else if let Some(&known) = vertices[k].get(&to) {
                    known
                } else {
                    let split = topo.add_vertex(Vertex::new(pick(&sections[to], k), linear));
                    vertices[k].insert(to, split);
                    split
                };
                let (index, piece) =
                    piece_of(from).ok_or(BlendError::TrimmingFailure { face: original })?;
                let edge = match &piece.form {
                    Some(form) => form.contact_edge(
                        topo,
                        k,
                        from_v,
                        to_v,
                        pick(&sections[usize::midpoint(from, to)], k),
                    )?,
                    None => match &meeting[index] {
                        Some(band) => add_certified_curve_edge(
                            topo,
                            from_v,
                            to_v,
                            EdgeCurve::NurbsCurve(band.contacts[k].clone()),
                            (
                                band.station(from - piece.start),
                                band.station(to - piece.start),
                            ),
                        )?,
                        None => add_certified_curve_edge(
                            topo,
                            from_v,
                            to_v,
                            EdgeCurve::NurbsCurve(contacts[k].clone()),
                            (station(from), station(to)),
                        )?,
                    },
                };
                run_edges.push((from, to, edge));
                segments[k].push((from, to, edge, original));
            }
            // One cut piece from each boundary vertex the contact meets to
            // the next: the run's ends, and the seam crossings between them.
            let mut bounds = vec![first];
            bounds.extend(
                crossings[k]
                    .iter()
                    .copied()
                    .filter(|&at| first < at && at < last),
            );
            bounds.push(last);
            let mut cut_pieces = Vec::with_capacity(bounds.len() - 1);
            for pair in bounds.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                let (Some(from), Some(to)) = (
                    trimmer::vertex_occurrence(
                        topo,
                        face,
                        &wire,
                        vertices[k][&a],
                        pick(&sections[a + 1], k),
                    )?,
                    trimmer::vertex_occurrence(
                        topo,
                        face,
                        &wire,
                        vertices[k][&b],
                        pick(&sections[b - 1], k),
                    )?,
                ) else {
                    return Err(failure);
                };
                cut_pieces.push(CutPiece {
                    from,
                    to,
                    edges: run_edges
                        .iter()
                        .filter(|&&(from, to, _)| a <= from && to <= b)
                        .map(|&(_, _, edge)| OrientedEdge::new(edge, true))
                        .collect(),
                });
            }
            let trimmed = trimmer::cut_face(topo, face, &wire, &cut_pieces, spine_edges)?;
            replacements.insert(original, trimmed);
            first_vertex.get_or_insert(from_vertex);
            last_vertex = Some(to_vertex);
        }
        let (Some(first), Some(last)) = (first_vertex, last_vertex) else {
            return Err(BlendError::TrimmingFailure {
                face: side.faces[0],
            });
        };
        side_ends[k] = (first, last);
    }
    if (ridge.runs_out() && side_ends[0].1 != side_ends[1].1)
        || (ridge.runs_out_at_both_ends() && side_ends[0].0 != side_ends[1].0)
    {
        return Err(BlendError::TrimmingFailure {
            face: ridge.sides[0].faces[ridge.sides[0].faces.len() - 1],
        });
    }

    // The band: along side 0, across the end section (none at a run-out),
    // back along side 1 and across the start section.
    let (first_section, last_section) = (&sections[0], &sections[count - 1]);
    let start_tangent = spine.tangent(topo, s_of(0.0))?;
    let end_tangent = spine.tangent(topo, s_of(length))?;
    let start_edge = if ridge.runs_out_at_both_ends() {
        None
    } else if let Some((_, _, ellipse)) = &oblique_start {
        Some(oblique_end_edge(
            topo,
            side_ends[1].0,
            side_ends[0].0,
            ellipse,
            spine.evaluate(topo, s_of(0.0))?,
        )?)
    } else {
        Some(
            end_edge(
                topo,
                blend,
                side_ends[1].0,
                side_ends[0].0,
                first_section,
                start_tangent,
                spine.evaluate(topo, s_of(0.0))?,
            )?
            .ok_or(BlendError::TrimmingFailure {
                face: ridge.sides[0].faces[0],
            })?,
        )
    };
    let end = if ridge.runs_out() {
        None
    } else {
        Some(
            end_edge(
                topo,
                blend,
                side_ends[0].1,
                side_ends[1].1,
                last_section,
                end_tangent,
                spine.evaluate(topo, s_of(length))?,
            )?
            .ok_or(BlendError::TrimmingFailure {
                face: ridge.sides[0].faces[0],
            })?,
        )
    };
    let trim_failure = || BlendError::TrimmingFailure {
        face: ridge.sides[0].faces[0],
    };
    // The circle where each piece meets the next, from side 0's vertex on it
    // to side 1's, in the plane of an exact neighbour's section there.
    let mut circles: remus_math::det_hash::DetHashMap<usize, EdgeId> =
        remus_math::det_hash::DetHashMap::default();
    for pair in pieces.windows(2) {
        let at = pair[0].end;
        let Some(form) = pair[0].form.as_ref().or(pair[1].form.as_ref()) else {
            return Err(trim_failure());
        };
        let center = sections[at].center;
        let (Some(normal), Some(corner)) = (form.section_normal(center), form.corner(center))
        else {
            return Err(trim_failure());
        };
        let (Some(&a), Some(&b)) = (vertices[0].get(&at), vertices[1].get(&at)) else {
            return Err(trim_failure());
        };
        let arc = make_end_arc(topo, a, b, center, normal, sections[at].radius, corner)?
            .ok_or_else(trim_failure)?;
        circles.insert(at, arc);
    }

    // Each kept column was certified on the section's own contacts; the
    // circle it meets is now assembled, between the vertices the trims gave
    // it (`settle_assembled_joins`).
    let contact_edges = segments.each_ref().map(|side| {
        side.iter()
            .map(|&(from, to, edge, _)| (from, to, edge))
            .collect::<Vec<_>>()
    });
    settle_assembled_joins(
        topo,
        &pieces,
        &joins,
        &mut meeting,
        &circles,
        &contact_edges,
        &sections,
        &contacts,
        linear,
    )?;

    // Each piece's loop: along side 0, across the circle it ends on (the end
    // section, none at a run-out), back along side 1, and across the circle
    // it starts from (the start section).
    let start_forward = match start_edge {
        Some(edge) => topo.edge(edge)?.start() == side_ends[1].0,
        None => false,
    };
    let mut loops: Vec<Vec<OrientedEdge>> = Vec::with_capacity(pieces.len());
    for piece in &pieces {
        let within = |&&(from, to, ..): &&(usize, usize, EdgeId, FaceId)| {
            piece.start <= from && to <= piece.end
        };
        let mut edges: Vec<OrientedEdge> = segments[0]
            .iter()
            .filter(within)
            .map(|&(_, _, edge, _)| OrientedEdge::new(edge, true))
            .collect();
        if piece.end == count - 1 {
            if let Some(end) = end {
                edges.push(OrientedEdge::new(
                    end,
                    topo.edge(end)?.start() == side_ends[0].1,
                ));
            }
        } else {
            let arc = circles[&piece.end];
            edges.push(OrientedEdge::new(
                arc,
                topo.edge(arc)?.start() == vertices[0][&piece.end],
            ));
        }
        edges.extend(
            segments[1]
                .iter()
                .filter(within)
                .rev()
                .map(|&(_, _, edge, _)| OrientedEdge::new(edge, false)),
        );
        if piece.start == 0 {
            if let Some(start_edge) = start_edge {
                edges.push(OrientedEdge::new(start_edge, start_forward));
            }
        } else {
            let arc = circles[&piece.start];
            edges.push(OrientedEdge::new(
                arc,
                topo.edge(arc)?.start() == vertices[1][&piece.start],
            ));
        }
        loops.push(edges);
    }
    // Every contact edge must run against its trimmed face's use of it; the
    // trims fix which way that is.
    let first_face = current(&replacements, ridge.sides[0].faces[0]);
    match effective_use(topo, first_face, segments[0][0].2)? {
        Some(true) => {
            for edges in &mut loops {
                *edges = reversed_loop(edges);
            }
        }
        Some(false) => {}
        None => return Err(trim_failure()),
    }
    for side in &segments {
        for &(_, _, edge, original) in side {
            let along_band = loops
                .iter()
                .flatten()
                .find(|oe| oe.edge() == edge)
                .map(OrientedEdge::is_forward);
            let along_face = effective_use(topo, current(&replacements, original), edge)?;
            if along_face.is_none() || along_band == along_face {
                return Err(BlendError::TrimmingFailure { face: original });
            }
        }
    }
    let effective_from = |topo: &Topology,
                          loop_edges: &[OrientedEdge],
                          reversed: bool,
                          edge: EdgeId|
     -> Result<VertexId, BlendError> {
        let forward = loop_edges
            .iter()
            .find(|oe| oe.edge() == edge)
            .is_some_and(|oe| oe.is_forward() != reversed);
        let edge = topo.edge(edge)?;
        Ok(if forward { edge.start() } else { edge.end() })
    };

    // The band faces the ridge it replaces on a convex chain (the corner it
    // cuts away) and away from it on a concave one (the corner it fills). A
    // chamfer section has no ball centre to judge by, so both go by the
    // spine. Walked pieces are added first, then the exact ones.
    let mut start_from = None;
    let mut end_from = None;
    let mut created = Vec::with_capacity(pieces.len());
    let mut order: Vec<usize> = (0..pieces.len())
        .filter(|&i| pieces[i].form.is_none())
        .collect();
    order.extend((0..pieces.len()).filter(|&i| pieces[i].form.is_some()));
    for index in order {
        let piece = &pieces[index];
        let mut edges = loops[index].clone();
        let (surface, reversed) = match &piece.form {
            None => {
                let span = &sections[piece.start..=piece.end];
                let band = match (blend, &meeting[index]) {
                    (RidgeBlend::Fillet(_), Some(band)) => FaceSurface::Nurbs(band.surface.clone()),
                    (RidgeBlend::Fillet(_), None) => {
                        FaceSurface::Nurbs(approximate_blend_surface_linear_v(span)?)
                    }
                    (RidgeBlend::Chamfer(_), _) => FaceSurface::Nurbs(ruled_band(span)?),
                };
                let walked = span.len();
                let middle = &span[walked / 2];
                #[allow(clippy::cast_precision_loss)]
                let (u, v) = (
                    0.5,
                    meeting[index]
                        .as_ref()
                        .map_or((walked / 2) as f64 / (walked - 1) as f64, |band| {
                            band.station(walked / 2)
                        }),
                );
                let point = band.evaluate(u, v).ok_or_else(trim_failure)?;
                let ridge_point = spine.evaluate(topo, middle.t * length)?;
                let toward_ridge = band.normal(u, v).dot(ridge_point - point) > 0.0;
                (band, toward_ridge == ridge.concave)
            }
            Some(form) => {
                // Its natural normal points away from the ball's centre: out
                // of the corner on a convex ridge, like the band.
                let section = &sections[usize::midpoint(piece.start, piece.end)];
                let mid_chord = section.p1 + (section.p2 - section.p1) * 0.5;
                let outward = (mid_chord - section.center)
                    .normalize()
                    .map_err(|_| trim_failure())?;
                let point = section.center + outward * section.radius;
                let corner = form.corner(section.center).ok_or_else(trim_failure)?;
                let toward_ridge = outward.dot(corner - point) > 0.0;
                (form.surface()?, toward_ridge == ridge.concave)
            }
        };
        if reversed {
            edges = reversed_loop(&edges);
        }
        if piece.start == 0
            && let Some(start_edge) = start_edge
        {
            start_from = Some(effective_from(topo, &edges, reversed, start_edge)?);
        }
        if piece.end == count - 1
            && let Some(end) = end
        {
            end_from = Some(effective_from(topo, &edges, reversed, end)?);
        }
        // The supports the piece rolls on.
        let mut supports = Vec::new();
        for side in &segments {
            for &(from, to, _, original) in side {
                if piece.start <= from && to <= piece.end && !supports.contains(&original) {
                    supports.push(original);
                }
            }
        }
        let wire = topo.add_wire(Wire::new(edges, true)?);
        let mut face = Face::new(wire, Vec::new(), surface);
        face.set_reversed(reversed);
        created.push((topo.add_face(face), supports));
    }
    let mut ends = Vec::with_capacity(2);
    if let Some(start_edge) = start_edge {
        ends.push((
            v_start,
            start_edge,
            start_from.ok_or_else(trim_failure)?,
            side_ends[0].0,
            side_ends[1].0,
            oblique_start.map_or(start_tangent, |((normal, _), ..)| normal),
            [ridge.sides[0].faces[0], ridge.sides[1].faces[0]],
        ));
    }
    if let (Some(end), Some(end_from)) = (end, end_from) {
        ends.push((
            v_end,
            end,
            end_from,
            side_ends[0].1,
            side_ends[1].1,
            end_tangent,
            [
                ridge.sides[0].faces[ridge.sides[0].faces.len() - 1],
                ridge.sides[1].faces[ridge.sides[1].faces.len() - 1],
            ],
        ));
    }
    for (vertex, edge, edge_from, vertex_a, vertex_b, normal, faces) in ends {
        let mut edit = scope.edit(&mut replacements);
        let live = live_boundary_wires(topo, solid, edit.replacements());
        if let Some(patch) = stitch_end(
            topo,
            spine_edges,
            vertex,
            edge,
            edge_from,
            vertex_a,
            vertex_b,
            normal,
            &live,
            &mut edit,
        )? {
            created.push((patch, faces.to_vec()));
        }
    }

    let mut result_faces: Vec<FaceId> = original_faces
        .iter()
        .map(|&face| current(&replacements, face))
        .collect();
    result_faces.extend(created.iter().map(|(face, _)| *face));
    let shell = topo.add_shell(Shell::new(result_faces)?);
    let result = topo.add_solid(Solid::new(shell, inner_shells.to_vec()));
    Ok(Some(BlendResult {
        solid: result,
        succeeded: spine_edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: Some(BlendFaceOrigins {
            survived: original_faces
                .iter()
                .map(|&face| (face, current(&replacements, face)))
                .collect(),
            deleted: Vec::new(),
            created,
            created_unattributed: Vec::new(),
        }),
        engine: crate::BlendEngine::Walking,
    }))
}

/// The edge across one end section, from `from` to `to`: the ball's arc for
/// a fillet, the chord for a chamfer.
fn end_edge(
    topo: &mut Topology,
    blend: RidgeBlend,
    from: VertexId,
    to: VertexId,
    section: &CircSection,
    tangent: Vec3,
    on_spine: Point3,
) -> Result<Option<EdgeId>, BlendError> {
    match blend {
        RidgeBlend::Fillet(radius) => {
            make_end_arc(topo, from, to, section.center, tangent, radius, on_spine)
        }
        RidgeBlend::Chamfer(_) => Ok(Some(topo.add_edge(Edge::new(from, to, EdgeCurve::Line)))),
    }
}

/// Keep each walked piece's tangent column only where the public G1 query
/// takes its join for smooth on the circle edge as assembled.
///
/// A column is certified ([`walked_band`]) on the section's own contacts,
/// but the circle is assembled between the vertices the trims gave it,
/// which at a handover may be a boundary vertex the trimmer reused a short
/// way off (4e-8 has been seen); the query samples that edge, and its
/// projection onto the band can then settle elsewhere. So the query's own
/// test is run again on each assembled circle (`circles`, by the section it
/// lies on) a column meets ([`join_certificate::assembled_join_is_g1`]), and
/// a column that fails it is dropped: the piece is built again without it
/// (its other column certified afresh), and its contact edges (`segments`,
/// each side's, with the sections they span), already trimmed into their
/// faces, take the new band's contacts, or the band's own contact polylines
/// (`contacts`) when no column is left. Either runs through the same section
/// contacts, so every face using an edge stays bounded by it.
///
/// # Errors
///
/// A topology lookup or NURBS construction failure, or a new contact curve
/// that misses its edge's vertices.
#[allow(clippy::too_many_arguments)]
fn settle_assembled_joins(
    topo: &mut Topology,
    pieces: &[Piece],
    joins: &[[Option<Join<'_>>; 2]],
    meeting: &mut [Option<MeetingBand>],
    circles: &remus_math::det_hash::DetHashMap<usize, EdgeId>,
    segments: &[Vec<(usize, usize, EdgeId)>; 2],
    sections: &[CircSection],
    contacts: &[NurbsCurve; 2],
    linear: f64,
) -> Result<(), BlendError> {
    #[allow(clippy::cast_precision_loss)]
    let station = |index: usize| index as f64 / (sections.len() - 1) as f64;
    for (index, piece) in pieces.iter().enumerate() {
        let mut meets = joins[index];
        while let Some(band) = &meeting[index] {
            let surface = FaceSurface::Nurbs(band.surface.clone());
            let mut refused = false;
            for (end, at) in [(0, piece.start), (1, piece.end)] {
                let Some(join) = meets[end] else {
                    continue;
                };
                if !band.carries(end) {
                    continue;
                }
                let circle = *circles.get(&at).ok_or_else(|| BlendError::InvalidInput {
                    reason: format!("ridge chain: no circle assembled at section {at}"),
                })?;
                if !join_certificate::assembled_join_is_g1(
                    topo,
                    circle,
                    &join.form.surface()?,
                    &surface,
                )? {
                    log::debug!(
                        "ridge chain: the tangent column at end {end} of a walked piece fails the G1 query on its assembled circle; that join keeps its chord"
                    );
                    meets[end] = None;
                    refused = true;
                }
            }
            if !refused {
                break;
            }
            meeting[index] = walked_band(&sections[piece.start..=piece.end], meets, linear)?;
            for (k, side) in segments.iter().enumerate() {
                for &(from, to, edge) in side {
                    if !(piece.start <= from && to <= piece.end) {
                        continue;
                    }
                    let (curve, domain) = match &meeting[index] {
                        Some(band) => (
                            band.contacts[k].clone(),
                            (
                                band.station(from - piece.start),
                                band.station(to - piece.start),
                            ),
                        ),
                        None => (contacts[k].clone(), (station(from), station(to))),
                    };
                    recurve_certified_edge(topo, edge, EdgeCurve::NurbsCurve(curve), domain)?;
                }
            }
        }
    }
    Ok(())
}

/// A walked piece of a fillet band beside an exact run, with a column
/// inserted next to each circle it shares with one ([`walked_band`]).
struct MeetingBand {
    surface: NurbsSurface,
    /// Side 0's and side 1's contact curves, the surface's boundary rows.
    contacts: [NurbsCurve; 2],
    /// Columns inserted after the piece's first section: 0 or 1.
    lead: usize,
    /// The piece's sections.
    sections: usize,
    /// The surface's columns in all: the sections and those inserted.
    columns: usize,
}

impl MeetingBand {
    /// Whether the band has a column inserted beside its start (`end` 0)
    /// or its end (`end` 1).
    fn carries(&self, end: usize) -> bool {
        if end == 0 {
            self.lead == 1
        } else {
            self.columns - self.sections - self.lead == 1
        }
    }

    /// The parameter, on the surface and its contacts, of the piece's
    /// section `local` (counted from the piece's start).
    #[allow(clippy::cast_precision_loss)]
    fn station(&self, local: usize) -> f64 {
        let column = if local == 0 {
            0
        } else if local + 1 == self.sections {
            self.columns - 1
        } else {
            local + self.lead
        };
        column as f64 / (self.columns - 1) as f64
    }
}

/// The walked surface of a fillet band's piece `span` that meets an exact
/// run where it starts (`meets[0]`), where it ends (`meets[1]`), or both;
/// `None` when no end keeps a column.
///
/// A walked surface linear between stations leaves the circle it shares
/// with a run along the chord to the next station, a crease of about half a
/// station's turn against the run's exact face, which the public G1 query
/// reads as a sharp edge. Next to each such circle this one has one more
/// column: the circle's own control column moved a short step along the
/// run's [`exact_runs::RunForm::march_field`], with the same weights
/// ([`exact_runs::RunForm::tangent_column`]). The field is affine, so the
/// moved column is the circle carried along it, and the span between them
/// leaves every point of the circle along the field there: a tangent of the
/// exact face across the circle, so the two meet G1. The surface stays
/// linear in V and its contact rows are polylines (side rows weigh 1), the
/// contacts the supports are trimmed along. The crease the chord made moves
/// to the inserted station, inside the walked face.
///
/// `tangent_column` sizes the column and turns down what it can judge
/// cheaply; the authority is [`join_certificate::certify`], run on the band
/// actually built. A column is kept only when its contact rows are simple
/// and run on along the run, its new trims lie on the faces they trim, and
/// the public G1 query's test passes at the shared circle. Where any of
/// those fails, that join keeps its chord, the crease the band had before
/// the column, and is not G1: G1 is guaranteed only where certified.
///
/// # Errors
///
/// Fewer than two sections, or a NURBS construction failure.
fn walked_band(
    span: &[CircSection],
    meets: [Option<Join<'_>>; 2],
    linear: f64,
) -> Result<Option<MeetingBand>, BlendError> {
    let n = span.len();
    if n < 2 {
        return Err(BlendError::Math(remus_math::MathError::EmptyInput));
    }
    // Each section's control column, start / apex / end, with weights.
    let columns: Vec<[(Point3, f64); 3]> = span
        .iter()
        .map(|section| {
            let (start, apex, end, weight) = section_arc(section);
            [(start, 1.0), (apex, weight), (end, 1.0)]
        })
        .collect();
    // The columns carried along each end's run, from the end section toward
    // its neighbour.
    let mut carried = [
        meets[0].and_then(|join| {
            join.form.tangent_column(
                &columns[0],
                span[0].center,
                &columns[1],
                span[1].center,
                linear,
            )
        }),
        meets[1].and_then(|join| {
            join.form.tangent_column(
                &columns[n - 1],
                span[n - 1].center,
                &columns[n - 2],
                span[n - 2].center,
                linear,
            )
        }),
    ];
    // Build with the columns left, certify each on the band built, and
    // drop the ones that fail; the band changes with each one dropped, so
    // the rest are certified again on the new one.
    loop {
        let Some(band) = meeting_band(&columns, carried, n)? else {
            return Ok(None);
        };
        let count = band.columns;
        let inserted: Vec<usize> = [
            (band.lead == 1).then_some(1),
            carried[1].is_some().then_some(count - 2),
        ]
        .into_iter()
        .flatten()
        .collect();
        let ends = [
            join_certificate::End {
                join: 0,
                carried: 1,
                next: 2,
                away: 1.0,
                v: 0.0,
            },
            join_certificate::End {
                join: count - 1,
                carried: count - 2,
                next: count - 3,
                away: -1.0,
                v: 1.0,
            },
        ];
        let sections = [(&span[0], &span[1]), (&span[n - 1], &span[n - 2])];
        let mut dropped = false;
        for end in 0..2 {
            let (Some(join), Some(_)) = (meets[end], carried[end]) else {
                continue;
            };
            let (section, neighbour) = sections[end];
            if let Err(failure) = join_certificate::certify(
                join,
                ends[end],
                &band.surface,
                &inserted,
                section,
                neighbour,
                linear,
            ) {
                log::debug!(
                    "ridge chain: the tangent column at end {end} of a walked piece fails its {failure:?} certificate; that join keeps its chord"
                );
                carried[end] = None;
                dropped = true;
            }
        }
        if !dropped {
            return Ok(Some(band));
        }
    }
}

/// The band of a walked piece's section `columns` (`sections` of them) with
/// the `carried` columns inserted beside its ends; `None` when neither end
/// has one.
fn meeting_band(
    columns: &[[(Point3, f64); 3]],
    carried: [Option<[(Point3, f64); 3]>; 2],
    sections: usize,
) -> Result<Option<MeetingBand>, BlendError> {
    if carried.iter().all(Option::is_none) {
        return Ok(None);
    }
    let mut columns = columns.to_vec();
    let lead = usize::from(carried[0].is_some());
    if let Some(column) = carried[0] {
        columns.insert(1, column);
    }
    if let Some(column) = carried[1] {
        let last = columns.len() - 1;
        columns.insert(last, column);
    }
    let count = columns.len();
    let mut knots = vec![0.0; 2];
    for i in 1..count - 1 {
        #[allow(clippy::cast_precision_loss)]
        knots.push(i as f64 / (count - 1) as f64);
    }
    knots.extend([1.0; 2]);
    let rows: Vec<Vec<Point3>> = (0..3)
        .map(|row| columns.iter().map(|column| column[row].0).collect())
        .collect();
    let weights: Vec<Vec<f64>> = (0..3)
        .map(|row| columns.iter().map(|column| column[row].1).collect())
        .collect();
    let contacts = [
        NurbsCurve::new(1, knots.clone(), rows[0].clone(), vec![1.0; count])?,
        NurbsCurve::new(1, knots.clone(), rows[2].clone(), vec![1.0; count])?,
    ];
    let surface = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots,
        rows,
        weights,
    )?;
    Ok(Some(MeetingBand {
        surface,
        contacts,
        lead,
        sections,
        columns: count,
    }))
}

/// The ruled surface between the two contacts of every section, linear
/// between stations.
fn ruled_band(sections: &[CircSection]) -> Result<NurbsSurface, BlendError> {
    let n = sections.len();
    if n < 2 {
        return Err(BlendError::Math(remus_math::MathError::EmptyInput));
    }
    let mut knots_v = vec![0.0, 0.0];
    for i in 1..n - 1 {
        #[allow(clippy::cast_precision_loss)]
        knots_v.push(i as f64 / (n - 1) as f64);
    }
    knots_v.extend([1.0, 1.0]);
    Ok(NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        knots_v,
        vec![
            sections.iter().map(|section| section.p1).collect(),
            sections.iter().map(|section| section.p2).collect(),
        ],
        vec![vec![1.0; n], vec![1.0; n]],
    )?)
}

/// The two sides of `spine` when it is an open convex chain whose faces
/// change on both sides across tangent seams and which runs out at one end, or `None`
/// when it is not one.
fn detect(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    spine: &Spine,
) -> Result<Option<Ridge>, BlendError> {
    let edges = spine.edges();
    if edges.is_empty() || spine.is_closed() {
        return Ok(None);
    }
    let mut pairs: Vec<[FaceId; 2]> = Vec::with_capacity(edges.len());
    for (index, &edge) in edges.iter().enumerate() {
        let &[a, b] = adjacency.faces_for_edge(edge) else {
            return Ok(None);
        };
        if a == b {
            return Ok(None);
        }
        let Some(&previous) = pairs.last() else {
            pairs.push([a, b]);
            continue;
        };
        let pair = if a == previous[0] || b == previous[1] {
            [a, b]
        } else if b == previous[0] || a == previous[1] {
            [b, a]
        } else {
            // Both faces change at one vertex: pair them by their normals
            // there.
            let joint = topo
                .vertex(shared_vertex(topo, edges[index - 1], edge)?)?
                .point();
            let normal = |face: FaceId| outward_normal(topo, face, joint);
            let (Some(p0), Some(na), Some(nb)) = (normal(previous[0]), normal(a), normal(b)) else {
                return Ok(None);
            };
            if p0.dot(na) >= p0.dot(nb) {
                [a, b]
            } else {
                [b, a]
            }
        };
        pairs.push(pair);
    }

    // Each side's faces, in spine order, with the chain vertex where each
    // hands over to the next.
    let mut faces: [Vec<FaceId>; 2] = [Vec::new(), Vec::new()];
    let mut joints: [Vec<VertexId>; 2] = [Vec::new(), Vec::new()];
    for (index, pair) in pairs.iter().enumerate() {
        for k in 0..2 {
            match faces[k].last() {
                Some(&last) if last == pair[k] => {}
                Some(_) => {
                    if faces[k].contains(&pair[k]) {
                        return Ok(None);
                    }
                    faces[k].push(pair[k]);
                    joints[k].push(shared_vertex(topo, edges[index - 1], edges[index])?);
                }
                None => faces[k].push(pair[k]),
            }
        }
    }
    // A run-out end: the chain's end faces are tangent there.
    let (v_start, v_end) = chain_ends(topo, edges)?;
    let tangent_at = |vertex: VertexId, a: FaceId, b: FaceId| -> Result<bool, BlendError> {
        let point = topo.vertex(vertex)?.point();
        Ok(
            match (
                outward_normal(topo, a, point),
                outward_normal(topo, b, point),
            ) {
                (Some(na), Some(nb)) => 1.0 - na.dot(nb) < TANGENT_END,
                _ => false,
            },
        )
    };
    let start_runs_out = tangent_at(v_start, faces[0][0], faces[1][0])?;
    let end_runs_out = tangent_at(
        v_end,
        faces[0][faces[0].len() - 1],
        faces[1][faces[1].len() - 1],
    )?;
    // Both ends run out (the outer seam of an equal-diameter pipe tee, whose
    // walls are tangent where the two half-ellipses cross): the band
    // narrows to nothing at both vertices, so no stripe end, corner or vertex
    // blend is needed. Only a chain that keeps one face on each side.
    let both_ends = start_runs_out && end_runs_out;
    if both_ends {
        if faces[0].len() != 1 || faces[1].len() != 1 {
            return Ok(None);
        }
    } else {
        // Faces change on both sides. A chain that keeps one face is a rail
        // chain, or a box edge running over an earlier band, which the
        // cascade rebuilds exactly.
        if edges.len() < 2 || faces[0].len() < 2 || faces[1].len() < 2 {
            return Ok(None);
        }
    }
    if !faces[0].iter().all(|face| !faces[1].contains(face)) {
        return Ok(None);
    }
    for face in faces.iter().flatten() {
        if !matches!(
            topo.face(*face)?.surface(),
            FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
        ) {
            return Ok(None);
        }
    }

    // One convexity throughout, read where each edge's dihedral is decided.
    let mut concave = None;
    for (&edge, pair) in edges.iter().zip(&pairs) {
        match edge_material_frames_at(topo, edge, pair[0], pair[1])?
            .and_then(|frames| frames.concave())
        {
            Some(value) if concave.is_none_or(|c| c == value) => concave = Some(value),
            Some(_) => return Ok(None),
            None => {}
        }
    }
    // A concave chain over earlier bands (a notch edge into a mitred convex
    // pair) is rebuilt exactly by the cascade; only a convex one is a ridge,
    // but for the one below. A chain that runs out at both ends has no exact
    // rebuild, either way.
    let Some(concave) = concave else {
        return Ok(None);
    };
    // The one concave ridge that runs out at one end is the room around a
    // box's rounded corner: a concave upright running onto the crease of two
    // rounds that hold the air, checked once the sides are known.
    let concave_crease = concave && !both_ends;

    // Otherwise it runs out at one end, so it has nowhere else to stop; the
    // march starts from the other end.
    if !both_ends && start_runs_out == end_runs_out {
        return Ok(None);
    }
    let reversed = start_runs_out && !both_ends;
    let run_out = if both_ends {
        RunOut::AtBothEnds
    } else if start_runs_out || end_runs_out {
        RunOut::AtEnd
    } else {
        RunOut::Neither
    };
    if reversed {
        for k in 0..2 {
            faces[k].reverse();
            joints[k].reverse();
        }
    }

    let mut sides = Vec::with_capacity(2);
    for k in 0..2 {
        let mut seams = Vec::with_capacity(faces[k].len().saturating_sub(1));
        for (pair, &joint) in faces[k].windows(2).zip(&joints[k]) {
            let near = topo.vertex(joint)?.point();
            let Some(seam) = support_seam(topo, pair[0], pair[1], near)? else {
                return Ok(None);
            };
            seams.push(seam);
        }
        sides.push(Side {
            faces: faces[k].clone(),
            seams,
        });
    }
    let [side_a, side_b]: [Side; 2] = sides
        .try_into()
        .map_err(|_| BlendError::TrimmingFailure { face: faces[0][0] })?;
    let ridge = Ridge {
        sides: [side_a, side_b],
        concave,
        reversed,
        run_out,
    };
    if concave_crease && crossed_crease::locate(topo, adjacency, &ridge, spine)?.is_none() {
        return Ok(None);
    }
    Ok(Some(ridge))
}

/// The cap a leaning upright's band starts under: a planar face, other
/// than the sides' first faces, with a straight edge from the march's start
/// vertex along each side's first face.
struct StartCap {
    /// Unit normal and offset of its plane.
    plane: (Vec3, f64),
    /// Its straight edge along side 0's first face, then side 1's, each as
    /// the far end from the start vertex.
    far: [Point3; 2],
    /// Its other edges.
    others: Vec<EdgeId>,
}

/// The one face, other than the sides' first faces, whose boundary passes
/// through the march's start vertex `vertex`, when it is a [`StartCap`];
/// `None` when there is not exactly one such face or it is no cap.
///
/// # Errors
///
/// Returns a topology lookup's error.
fn start_cap(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    ridge: &Ridge,
    vertex: VertexId,
    faces: &[FaceId],
) -> Result<Option<StartCap>, BlendError> {
    let mut found = None;
    for &face in faces {
        if ridge.sides.iter().any(|side| side.faces[0] == face) {
            continue;
        }
        let data = topo.face(face)?;
        let mut touches = false;
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                touches |= edge.start() == vertex || edge.end() == vertex;
            }
        }
        if touches && found.replace(face).is_some() {
            return Ok(None);
        }
    }
    let Some(face) = found else {
        return Ok(None);
    };
    let data = topo.face(face)?;
    let FaceSurface::Plane { normal, d } = data.surface() else {
        return Ok(None);
    };
    let Ok(unit) = normal.normalize() else {
        return Ok(None);
    };
    let mut far = [None; 2];
    let mut others = Vec::new();
    for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
        for oriented in topo.wire(wire)?.edges() {
            let id = oriented.edge();
            let edge = topo.edge(id)?;
            let other = if edge.start() == vertex {
                edge.end()
            } else if edge.end() == vertex {
                edge.start()
            } else {
                others.push(id);
                continue;
            };
            let along: Vec<usize> = (0..2)
                .filter(|&k| {
                    adjacency
                        .faces_for_edge(id)
                        .contains(&ridge.sides[k].faces[0])
                })
                .collect();
            let &[k] = along.as_slice() else {
                return Ok(None);
            };
            if !matches!(edge.curve(), EdgeCurve::Line)
                || far[k].replace(topo.vertex(other)?.point()).is_some()
            {
                return Ok(None);
            }
        }
    }
    let [Some(far0), Some(far1)] = far else {
        return Ok(None);
    };
    Ok(Some(StartCap {
        plane: (unit, d / normal.length()),
        far: [far0, far1],
        others,
    }))
}

impl StartCap {
    /// Whether a band cut by this cap stays on the faces it trims: each
    /// contact `contacts[k]` lies strictly inside the cap's straight edge
    /// along side `k` (from `vertex`), and before the run's end contact
    /// `ends[k]` along the march (from the start section's centre `centre`
    /// toward theirs); the straight contact between them crosses no edge of
    /// side `k`'s wall `walls[k]` (it is read `margin` in from both ends,
    /// where it meets the cap's edge and its handover); and no other edge of
    /// the cap comes near the triangle of `vertex` and the two contacts,
    /// which holds the cut's arc. Every clearance must pass `linear`; a
    /// curved edge is read by a certified box.
    ///
    /// # Errors
    ///
    /// Returns a topology lookup's error.
    #[allow(clippy::too_many_arguments)]
    fn holds_cut(
        &self,
        topo: &Topology,
        vertex: VertexId,
        walls: [FaceId; 2],
        contacts: [Point3; 2],
        ends: [Point3; 2],
        centre: Point3,
        [linear, margin]: [f64; 2],
    ) -> Result<bool, BlendError> {
        let corner = topo.vertex(vertex)?.point();
        let ends_centre = Point3::new(
            f64::midpoint(ends[0].x(), ends[1].x()),
            f64::midpoint(ends[0].y(), ends[1].y()),
            f64::midpoint(ends[0].z(), ends[1].z()),
        );
        let Ok(onward) = (ends_centre - centre).normalize() else {
            return Ok(false);
        };
        for k in 0..2 {
            let run = self.far[k] - corner;
            let length = run.length();
            let offset = contacts[k] - corner;
            let along = offset.dot(run) / length;
            let off_line = (offset - run * (along / length)).length();
            if off_line > linear
                || along <= linear
                || along >= length - linear
                || (ends[k] - contacts[k]).dot(onward) <= linear
            {
                return Ok(false);
            }
        }
        // The contacts run straight down each wall to the run's end.
        for k in 0..2 {
            let run = ends[k] - contacts[k];
            let length = run.length();
            if length <= 2.0 * margin {
                return Ok(false);
            }
            let inset = run * (margin / length);
            let (from, to) = (contacts[k] + inset, ends[k] - inset);
            let data = topo.face(walls[k])?;
            for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
                for oriented in topo.wire(wire)?.edges() {
                    if !Self::clear_of(topo, oriented.edge(), &[from, to], linear)? {
                        return Ok(false);
                    }
                }
            }
        }
        for &edge in &self.others {
            if !Self::clear_of(topo, edge, &[corner, contacts[0], contacts[1]], linear)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether `edge` stays more than `linear` from the segment or triangle
    /// with corners `points`: a straight edge from a segment by their exact
    /// distance, anything else by a certified box.
    ///
    /// # Errors
    ///
    /// Returns a topology lookup's error.
    fn clear_of(
        topo: &Topology,
        edge: EdgeId,
        points: &[Point3],
        linear: f64,
    ) -> Result<bool, BlendError> {
        let data = topo.edge(edge)?;
        if let (EdgeCurve::Line, &[a, b]) = (data.curve(), points) {
            let (distance, _, _) = remus_geometry::extrema::segment_segment_distance(
                a,
                b,
                topo.vertex(data.start())?.point(),
                topo.vertex(data.end())?.point(),
            );
            return Ok(distance > linear);
        }
        let region = remus_math::aabb::Aabb3::from_points(points.iter().copied()).expanded(linear);
        let bound = crate::chamfer_clearance::edge_bound(topo, edge)?;
        Ok(bound.is_prunable() && !bound.aabb().expanded(linear).intersects(region))
    }
}

/// The start edge of a band cut by an oblique cap: the arc of `ellipse`
/// from `from` to `to` that passes nearer `corner`, the sharp edge's end.
///
/// # Errors
///
/// Returns a topology lookup's error, or a curve edge that misses its
/// vertices.
fn oblique_end_edge(
    topo: &mut Topology,
    from: VertexId,
    to: VertexId,
    ellipse: &remus_math::curves::Ellipse3D,
    corner: Point3,
) -> Result<EdgeId, BlendError> {
    use std::f64::consts::TAU;
    let start = ellipse.project(topo.vertex(from)?.point());
    let turn = (ellipse.project(topo.vertex(to)?.point()) - start).rem_euclid(TAU);
    let miss = |delta: f64| (ellipse.evaluate(start + 0.5 * delta) - corner).length();
    if miss(turn) <= miss(turn - TAU) {
        return add_certified_curve_edge(
            topo,
            from,
            to,
            EdgeCurve::Ellipse(ellipse.clone()),
            (start, start + turn),
        );
    }
    // The arc runs against the ellipse's sense: trace the ellipse the other
    // way round, so the trim ascends.
    let reversed = ellipse.reversed();
    add_certified_curve_edge(
        topo,
        from,
        to,
        EdgeCurve::Ellipse(reversed),
        (-start, TAU - turn - start),
    )
}

/// The nearest point of `face`'s outer boundary to `point`, when it lies
/// within `tolerance`.
fn boundary_foot(
    topo: &Topology,
    face: FaceId,
    point: Point3,
    tolerance: f64,
) -> Result<Option<Point3>, BlendError> {
    let mut best: Option<(Point3, f64)> = None;
    for oriented in topo.wire(topo.face(face)?.outer_wire())?.edges() {
        let (_, foot, distance) = trimmer::closest_on_oriented_edge(topo, *oriented, point)?;
        if distance <= tolerance && best.is_none_or(|(_, closest)| distance < closest) {
            best = Some((foot, distance));
        }
    }
    Ok(best.map(|(foot, _)| foot))
}

/// Outward unit normal of `face` at `point`.
fn outward_normal(topo: &Topology, face: FaceId, point: Point3) -> Option<Vec3> {
    let face = topo.face(face).ok()?;
    let raw = match face.surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        surface => {
            let (u, v) = surface.project_point(point)?;
            surface.normal(u, v)
        }
    };
    (if face.is_reversed() { -raw } else { raw })
        .normalize()
        .ok()
}

/// Where each side's contact crosses a periodic seam of its face that comes
/// down to a vertex inside the chain (a cylinder wall's seam ruling standing
/// on the seam it blends), for a band that runs out at both ends: a section
/// is solved on each such seam and put in `sections`, its contact on the
/// seam, and the indices of those sections are returned per side.
///
/// The face is then cut in two pieces either side of the seam, which the
/// contact meets at the vertex the seam is split at.
///
/// # Errors
///
/// [`BlendError::TrimmingFailure`] when such a seam is not crossed exactly
/// once, a walking failure when its section does not solve, or a topology
/// lookup failure.
fn seam_crossings(
    context: &MarchContext<'_>,
    func: &dyn BlendFunction,
    sections: &mut Vec<CircSection>,
) -> Result<[Vec<usize>; 2], BlendError> {
    let func = &DynBlend(func);
    let MarchContext {
        topo,
        spine,
        sides,
        config,
        ..
    } = *context;
    let walker = Walker::new(func, sides[0][0], sides[1][0], spine, topo, config);
    seam_crossings_with(
        context,
        &|s, guess| walker.solve_section(s, guess),
        sections,
    )
}

/// [`seam_crossings`] with a section at a spine station solved by `solve`
/// from an optional seed, built once for every blend function.
fn seam_crossings_with(
    context: &MarchContext<'_>,
    solve: &dyn Fn(f64, Option<BlendParams>) -> Option<(BlendParams, CircSection)>,
    sections: &mut Vec<CircSection>,
) -> Result<[Vec<usize>; 2], BlendError> {
    let MarchContext {
        topo,
        ridge,
        spine,
        config,
        ..
    } = *context;
    let edges = spine.edges();
    let length = spine.length();
    let mut interior = Vec::with_capacity(edges.len().saturating_sub(1));
    for pair in edges.windows(2) {
        interior.push(shared_vertex(topo, pair[0], pair[1])?);
    }
    let pick = |section: &CircSection, k: usize| if k == 0 { section.p1 } else { section.p2 };
    let params_of = |section: &CircSection| BlendParams {
        u1: section.uv1.0,
        v1: section.uv1.1,
        u2: section.uv2.0,
        v2: section.uv2.1,
    };
    let resolution = 1e-13 * length.max(1.0);
    let mut crossings: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
    for k in 0..2 {
        let face = ridge.sides[k].faces[0];
        let failure = || BlendError::TrimmingFailure { face };
        let uses = topo.wire(topo.face(face)?.outer_wire())?.edges().to_vec();
        let mut seams: Vec<OrientedEdge> = Vec::new();
        for oriented in &uses {
            let edge = oriented.edge();
            if edges.contains(&edge)
                || seams.iter().any(|seam| seam.edge() == edge)
                || uses.iter().filter(|other| other.edge() == edge).count() != 2
            {
                continue;
            }
            let data = topo.edge(edge)?;
            if interior.contains(&data.start()) || interior.contains(&data.end()) {
                seams.push(*oriented);
            }
        }
        for seam in seams {
            let seam = SupportSeam {
                next: face,
                edge: seam,
            };
            let offset = |section: &CircSection| -> Result<f64, BlendError> {
                seam_offset(topo, &seam, pick(section, k))?
                    .ok_or(BlendError::TrimmingFailure { face })
            };
            let distance = |section: &CircSection| -> Result<f64, BlendError> {
                Ok(trimmer::closest_on_oriented_edge(topo, seam.edge, pick(section, k))?.2)
            };
            // The bracket the contact crosses the seam in: the sign change
            // nearest the seam (away from it the seam's frame says nothing).
            let mut bracket: Option<(usize, f64)> = None;
            for i in 0..sections.len() - 1 {
                let (a, b) = (offset(&sections[i])?, offset(&sections[i + 1])?);
                if (a < 0.0) == (b < 0.0) {
                    continue;
                }
                let near = distance(&sections[i])? + distance(&sections[i + 1])?;
                if bracket.is_none_or(|(_, best)| near < best) {
                    bracket = Some((i, near));
                }
            }
            let Some((i, _)) = bracket else {
                return Err(failure());
            };
            // A walked section whose contact already lies on the seam (within
            // the walk's own tolerance) is the crossing: the contact is split
            // there. Bisecting would only find that section again, and a copy
            // inserted beside it is a zero-length span of the contacts and a
            // zero-width strip of the band, whose duplicated samples fold the
            // face's mesh. A symmetric part's middle section lies on a seam
            // through its plane of symmetry (an equal tee's branch ruling).
            let inner = 1..sections.len() - 1;
            let mut on_seam: Option<(usize, f64)> = None;
            for j in [i, i + 1] {
                if !inner.contains(&j) {
                    continue;
                }
                let gap = distance(&sections[j])?;
                if gap <= config.tol_3d && on_seam.is_none_or(|(_, best)| gap < best) {
                    on_seam = Some((j, gap));
                }
            }
            if let Some((at, _)) = on_seam {
                let (_, foot, _) =
                    trimmer::closest_on_oriented_edge(topo, seam.edge, pick(&sections[at], k))?;
                if k == 0 {
                    sections[at].p1 = foot;
                } else {
                    sections[at].p2 = foot;
                }
                if !crossings[k].contains(&at) {
                    crossings[k].push(at);
                }
                continue;
            }
            let mut low = (sections[i].t * length, sections[i].clone());
            let mut high = sections[i + 1].t * length;
            let below = offset(&low.1)? < 0.0;
            let mut found = None;
            for _ in 0..BISECTIONS {
                let mid = f64::midpoint(low.0, high);
                let (_, section) = solve(mid, Some(params_of(&low.1)))
                    .or_else(|| solve(mid, None))
                    .ok_or(BlendError::WalkingFailure {
                        edge: edges[0],
                        t: mid / length,
                        residual: f64::NAN,
                    })?;
                let value = offset(&section)?;
                let done = value == 0.0 || high - low.0 <= resolution;
                if (value < 0.0) == below {
                    low = (mid, section.clone());
                } else {
                    high = mid;
                }
                found = Some(section);
                if done {
                    break;
                }
            }
            let mut section = found.ok_or_else(failure)?;
            // On the seam itself, so the vertex the seam is split at is the
            // contact's.
            let (_, foot, _) =
                trimmer::closest_on_oriented_edge(topo, seam.edge, pick(&section, k))?;
            if k == 0 {
                section.p1 = foot;
            } else {
                section.p2 = foot;
            }
            let at = i + 1;
            sections.insert(at, section);
            for list in &mut crossings {
                for index in list.iter_mut() {
                    if *index >= at {
                        *index += 1;
                    }
                }
            }
            crossings[k].push(at);
        }
    }
    for list in &mut crossings {
        list.compact_sort_unstable();
    }
    Ok(crossings)
}

/// A blend function behind a pointer, which the march and the seam search
/// hand their walkers.
///
/// Both are large and walk three blend kinds (the section-plane and rolling
/// ball fillets and the ball-chord chamfer); through this one type they, and
/// the walker they drive, are compiled once for all of them instead of once
/// per kind, which keeps the browser kernel's code small. The functions'
/// arithmetic is unchanged: each call is forwarded as is, and every one of
/// them already reaches its supports through `dyn` surfaces.
struct DynBlend<'a>(&'a dyn BlendFunction);

impl BlendFunction for DynBlend<'_> {
    fn validate_context(&self, ctx: &BlendContext) -> Result<(), BlendError> {
        self.0.validate_context(ctx)
    }

    fn value(
        &self,
        surf1: &dyn ParametricSurface,
        surf2: &dyn ParametricSurface,
        params: &BlendParams,
        ctx: &BlendContext,
    ) -> [f64; 4] {
        self.0.value(surf1, surf2, params, ctx)
    }

    fn jacobian(
        &self,
        surf1: &dyn ParametricSurface,
        surf2: &dyn ParametricSurface,
        params: &BlendParams,
        ctx: &BlendContext,
    ) -> [[f64; 4]; 4] {
        self.0.jacobian(surf1, surf2, params, ctx)
    }

    fn section(
        &self,
        surf1: &dyn ParametricSurface,
        surf2: &dyn ParametricSurface,
        params: &BlendParams,
        ctx: &BlendContext,
    ) -> CircSection {
        self.0.section(surf1, surf2, params, ctx)
    }
}

/// What the march needs besides the blend function.
#[derive(Clone, Copy)]
struct MarchContext<'a> {
    topo: &'a Topology,
    ridge: &'a Ridge,
    spine: &'a Spine,
    /// Each side's surfaces, as the ball sees them, in march order.
    sides: &'a [Vec<&'a dyn ParametricSurface>; 2],
    config: WalkerConfig,
    /// Spine parameter of a distance along the march.
    s_of: &'a dyn Fn(f64) -> f64,
    /// Distance the march covers: the spine's length, or the part of it on
    /// one side of the middle for a chain that runs out at both ends.
    span: f64,
}

/// Walk the ball from the march's start to its end, handing each side over
/// to its next face where the contact crosses onto it.
#[allow(clippy::too_many_lines)]
fn march(
    context: &MarchContext<'_>,
    func: &dyn BlendFunction,
    size: f64,
) -> Result<March, BlendError> {
    let func = &DynBlend(func);
    let MarchContext {
        topo,
        ridge,
        spine,
        sides,
        config,
        s_of,
        span,
    } = *context;
    let length = spine.length();
    let report_edge = spine.edges()[0];
    let failure = |d: f64| BlendError::WalkingFailure {
        edge: report_edge,
        t: s_of(d) / length,
        residual: f64::NAN,
    };
    let walker = |index: [usize; 2]| {
        Walker::new(
            func,
            sides[0][index[0]],
            sides[1][index[1]],
            spine,
            topo,
            config,
        )
    };
    let solve = |index: [usize; 2], d: f64, guess: BlendParams| {
        let walker = walker(index);
        walker
            .solve_section(s_of(d), Some(guess))
            .or_else(|| walker.solve_section(s_of(d), None))
    };
    let pick = |section: &CircSection, k: usize| if k == 0 { section.p1 } else { section.p2 };
    // How far a section's contact on side `k` lies past that side's next
    // seam; negative while it is still on the current face.
    let past = |index: [usize; 2], k: usize, section: &CircSection| -> Result<f64, BlendError> {
        seam_offset(topo, &ridge.sides[k].seams[index[k]], pick(section, k))?
            .ok_or_else(|| failure(0.0))
    };
    let has_next = |index: [usize; 2], k: usize| index[k] + 1 < ridge.sides[k].faces.len();
    let width = |section: &CircSection| (section.p1 - section.p2).length();
    let resolution = 1e-13 * length.max(1.0);
    let min_step = 1e-9 * length.max(1.0);
    let max_step = MAX_STEP_FRACTION * length;
    let runout_width = RUNOUT_WIDTH * size;
    let max_sag = MAX_SAG * size;

    let mut index = [0, 0];
    let (mut params, first) = walker(index)
        .solve_section(s_of(0.0), None)
        .ok_or_else(|| BlendError::StartSolutionFailure {
            edge: report_edge,
            t: s_of(0.0) / length,
        })?;
    for k in 0..2 {
        if has_next(index, k) && past(index, k, &first)? > 0.0 {
            return Err(failure(0.0));
        }
    }
    let mut march = March {
        sections: vec![first.clone()],
        switches: [Vec::new(), Vec::new()],
    };
    let mut d = 0.0;
    let mut current = first;
    let mut previous: Option<(f64, BlendParams)> = None;
    let mut step = max_step;
    let mut ran_out = false;

    #[allow(clippy::while_float)]
    while span - d > min_step {
        let next_d = (d + step).min(span);
        let guess = previous.map_or(params, |(previous_d, previous_params)| {
            let ratio = (next_d - d) / (d - previous_d);
            BlendParams {
                u1: ratio.mul_add(params.u1 - previous_params.u1, params.u1),
                v1: ratio.mul_add(params.v1 - previous_params.v1, params.v1),
                u2: ratio.mul_add(params.u2 - previous_params.u2, params.u2),
                v2: ratio.mul_add(params.v2 - previous_params.v2, params.v2),
            }
        });
        let solved = solve(index, next_d, guess).filter(|(_, next)| {
            // Past the run-out the system has no ball on the right side.
            !ridge.runs_out() || width(next) <= 2.0 * width(&current) + runout_width
        });
        let Some((next_params, next)) = solved else {
            step *= 0.5;
            if step < min_step {
                if ridge.runs_out() && width(&current) <= runout_width {
                    ran_out = true;
                    break;
                }
                return Err(failure(next_d));
            }
            continue;
        };
        if turn(&current, &next) > MAX_TURN && step > 64.0 * min_step {
            step *= 0.5;
            continue;
        }
        if step > 64.0 * min_step {
            let mid_d = f64::midpoint(d, next_d);
            let halfway = |a: Point3, b: Point3| {
                Point3::new(
                    f64::midpoint(a.x(), b.x()),
                    f64::midpoint(a.y(), b.y()),
                    f64::midpoint(a.z(), b.z()),
                )
            };
            let sags = solve(index, mid_d, params).is_none_or(|(_, mid)| {
                (mid.p1 - halfway(current.p1, next.p1)).length() > max_sag
                    || (mid.p2 - halfway(current.p2, next.p2)).length() > max_sag
            });
            if sags {
                step *= 0.5;
                continue;
            }
        }

        let crossing: Vec<usize> = (0..2)
            .filter(|&k| has_next(index, k))
            .map(|k| past(index, k, &next).map(|offset| (k, offset)))
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .filter(|&(_, offset)| offset > 0.0)
            .map(|(k, _)| k)
            .collect();
        if !crossing.is_empty() {
            // A contact left its face between `d` and `next_d`: find where
            // each reaches its seam, and hand the earliest over there. The
            // handover is the last station still on the face. Where the
            // chain is only nearly tangent at a vertex the contact jumps
            // across the seam instead of reaching it; the station before the
            // jump is the one on the seam.
            let mut joints = Vec::with_capacity(crossing.len());
            for &k in &crossing {
                let mut high = next_d;
                let mut joint = (d, params, current.clone());
                if past(index, k, &current)? < 0.0 {
                    for _ in 0..BISECTIONS {
                        let mid = f64::midpoint(joint.0, high);
                        let (mid_params, section) =
                            solve(index, mid, joint.1).ok_or_else(|| failure(mid))?;
                        let offset = past(index, k, &section)?;
                        if offset <= 0.0 {
                            joint = (mid, mid_params, section);
                        } else {
                            high = mid;
                        }
                        if offset == 0.0 || high - joint.0 <= resolution {
                            break;
                        }
                    }
                }
                joints.push((k, joint));
            }
            let (joint_d, joint_params, joint_section) = joints
                .iter()
                .map(|(_, joint)| joint)
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .cloned()
                .ok_or_else(|| failure(next_d))?;
            let earliest = joint_d;
            // Sides whose seams the ball reaches together switch together.
            let switching: Vec<usize> = joints
                .iter()
                .filter(|(_, joint)| joint.0 - earliest <= 64.0 * resolution)
                .map(|&(k, _)| k)
                .collect();
            if joint_d - d > min_step {
                march.sections.push(joint_section.clone());
            }
            let at = march.sections.len() - 1;
            let mut handover = joint_params;
            for &k in &switching {
                march.switches[k].push(at);
                index[k] += 1;
                let (u, v) = sides[k][index[k]].project_point(pick(&joint_section, k));
                if k == 0 {
                    handover.u1 = u;
                    handover.v1 = v;
                } else {
                    handover.u2 = u;
                    handover.v2 = v;
                }
            }
            let (handed_params, handed) =
                solve(index, joint_d, handover).ok_or_else(|| failure(joint_d))?;
            let join = 1e-5 * handed.radius.max(1.0);
            if (handed.p1 - joint_section.p1).length() > join
                || (handed.p2 - joint_section.p2).length() > join
            {
                return Err(failure(joint_d));
            }
            params = handed_params;
            d = joint_d;
            current = joint_section;
            previous = None;
            step = max_step;
            continue;
        }

        march.sections.push(next.clone());
        previous = Some((d, params));
        params = next_params;
        d = next_d;
        current = next;
        step = (step * 1.5).min(max_step);
        if ridge.runs_out() && width(&current) <= runout_width {
            ran_out = true;
            break;
        }
    }
    if ridge.runs_out() {
        if !ran_out && width(&current) > runout_width {
            return Err(failure(span));
        }
        // The run-out section, which the caller closes onto the end vertex:
        // the last walked one when the march reached the vertex, else one
        // more beyond it (a repeated section would leave the band a span of
        // zero length).
        if span - d > min_step {
            march.sections.push(current);
        }
    }
    for k in 0..2 {
        let switches = &march.switches[k];
        if switches.len() + 1 != ridge.sides[k].faces.len()
            || switches.first().is_some_and(|&at| at < 1)
            || switches.windows(2).any(|pair| pair[1] <= pair[0])
            || switches
                .last()
                .is_some_and(|&at| at + 1 >= march.sections.len())
        {
            // A run too short to carry a contact of its own.
            return Err(failure(length));
        }
    }
    Ok(march)
}

#[cfg(test)]
mod start_cap_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// A unit-normal cap in `z = 0` with straight edges from the origin
    /// along x (side 0) and y (side 1), `length` long, two walls through
    /// those edges (`y = 0` and `x = 0`, each a quad from the cap down to
    /// `z = −10`), and an extra cap edge from `extra` when given.
    fn cap(
        topo: &mut Topology,
        length: f64,
        extra: Option<[Point3; 2]>,
    ) -> (StartCap, VertexId, [FaceId; 2]) {
        let point = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let corner = topo.add_vertex(Vertex::new(point(0.0, 0.0, 0.0), 1e-7));
        let mut others = Vec::new();
        if let Some([a, b]) = extra {
            let a = topo.add_vertex(Vertex::new(a, 1e-7));
            let b = topo.add_vertex(Vertex::new(b, 1e-7));
            others.push(topo.add_edge(Edge::new(a, b, EdgeCurve::Line)));
        }
        let mut walls = Vec::new();
        for along in [point(length, 0.0, 0.0), point(0.0, length, 0.0)] {
            let below = |p: Point3| point(p.x(), p.y(), -10.0);
            let quad = [
                corner,
                topo.add_vertex(Vertex::new(along, 1e-7)),
                topo.add_vertex(Vertex::new(below(along), 1e-7)),
                topo.add_vertex(Vertex::new(below(point(0.0, 0.0, 0.0)), 1e-7)),
            ];
            let edges = (0..4)
                .map(|i| {
                    let edge = Edge::new(quad[i], quad[(i + 1) % 4], EdgeCurve::Line);
                    OrientedEdge::new(topo.add_edge(edge), true)
                })
                .collect();
            let wire = topo.add_wire(Wire::new(edges, true).unwrap());
            let normal = if along.x() > 0.0 {
                Vec3::new(0.0, 1.0, 0.0)
            } else {
                Vec3::new(1.0, 0.0, 0.0)
            };
            let surface = FaceSurface::Plane { normal, d: 0.0 };
            walls.push(topo.add_face(Face::new(wire, Vec::new(), surface)));
        }
        let start = StartCap {
            plane: (Vec3::new(0.0, 0.0, 1.0), 0.0),
            far: [point(length, 0.0, 0.0), point(0.0, length, 0.0)],
            others,
        };
        (start, corner, [walls[0], walls[1]])
    }

    /// Whether the cut whose contacts lie at `a` along x and `b` along y
    /// holds, the run ending 5 down from each contact.
    fn holds(topo: &Topology, cap: &(StartCap, VertexId, [FaceId; 2]), a: f64, b: f64) -> bool {
        holds_to(topo, cap, [a, b], [5.0, 0.0])
    }

    /// [`holds`] with the run ending `drop` down from each contact, and the
    /// march starting from a section centred `rise` over the cap.
    fn holds_to(
        topo: &Topology,
        (start, corner, walls): &(StartCap, VertexId, [FaceId; 2]),
        [a, b]: [f64; 2],
        [drop, rise]: [f64; 2],
    ) -> bool {
        let contacts = [Point3::new(a, 0.0, 0.0), Point3::new(0.0, b, 0.0)];
        let ends = contacts.map(|c| Point3::new(c.x(), c.y(), -drop));
        let centre = Point3::new(a, b, rise);
        start
            .holds_cut(topo, *corner, *walls, contacts, ends, centre, [1e-7, 1e-5])
            .unwrap()
    }

    #[test]
    fn a_cut_holds_only_inside_the_caps_finite_edges() {
        let mut topo = Topology::new();
        let short = cap(&mut topo, 3.0, None);
        assert!(holds(&topo, &short, 1.0, 1.2));
        // A steep cap slides a contact ten past its three-unit edge, or back
        // past the corner: the cut would leave the cap.
        assert!(!holds(&topo, &short, 10.0, 1.2));
        assert!(!holds(&topo, &short, 1.0, 3.0));
        assert!(!holds(&topo, &short, -0.1, 1.2));
        // A contact off the edge's line is off the cap.
        let (start, corner, walls) = &short;
        let contacts = [Point3::new(1.0, 0.0, 1e-3), Point3::new(0.0, 1.0, 0.0)];
        let ends = contacts.map(|c| Point3::new(c.x(), c.y(), -5.0));
        let centre = Point3::new(1.0, 1.0, 0.0);
        assert!(
            !start
                .holds_cut(&topo, *corner, *walls, contacts, ends, centre, [1e-7, 1e-5])
                .unwrap()
        );
    }

    #[test]
    fn a_cut_holds_only_before_the_runs_end() {
        let mut topo = Topology::new();
        let short = cap(&mut topo, 3.0, None);
        assert!(holds_to(&topo, &short, [1.0, 1.0], [5.0, 0.0]));
        // The march runs down from a section above the cap, which its
        // contacts slide down onto, past where the run ends: the contacts
        // would turn back.
        assert!(!holds_to(&topo, &short, [1.0, 1.0], [-5.0, 10.0]));
        // Or ends past its wall's lower edge, which its contact would cross.
        assert!(!holds_to(&topo, &short, [1.0, 1.0], [12.0, 0.0]));
    }

    #[test]
    fn a_cut_holds_only_clear_of_the_caps_other_edges() {
        let mut topo = Topology::new();
        // An edge of the cap (a hole's) crossing the corner's triangle.
        let crossing = [Point3::new(0.2, 0.2, 0.0), Point3::new(0.4, 0.2, 0.0)];
        let holed = cap(&mut topo, 3.0, Some(crossing));
        assert!(!holds(&topo, &holed, 1.0, 1.0));
        // One clear of it.
        let clear = [Point3::new(2.0, 2.0, 0.0), Point3::new(2.5, 2.0, 0.0)];
        let holed = cap(&mut topo, 3.0, Some(clear));
        assert!(holds(&topo, &holed, 1.0, 1.0));
    }
}
