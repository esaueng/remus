//! Resizing the exterior wall of a pipe tee as a whole.
//!
//! A pipe tee's exterior is two cylindrical walls crossing on perpendicular
//! axes ([`super::connected_wall::pipe_tee`]), each possibly stored as
//! several faces. Resizing one face resizes the wall of the pipe it belongs
//! to: the result is the tee rebuilt with that pipe's exterior radius changed
//! and everything else as it was. The run keeps its end caps and the branch
//! its top cap (only their outer circles move), the bore and every face
//! inside the exterior stay as they are, and the walls are rebuilt on exact
//! carriers: new cylinders, their cap circles, and the curves where they
//! cross.
//!
//! Equal radii give two ellipses. Unequal radii give signed quartic
//! sections. Either way the original axis lines are qualified exactly
//! (exactly square, exactly crossing) and everything is built about their
//! exact crossing. The branch's end is
//! known when the source represents it ([`BranchFoot::Plane`]
//! or [`BranchFoot::Junctions`], both on the plane through the run's axis); a
//! buried end is anywhere the run hides it, and a result that would uncover
//! some such end is ambiguous.
//!
//! Everything inside the exterior must be the tee's bore, recognized as a
//! pipe tee of its own on the same axes, its caps on the exterior's caps.
//! Each pipe's bore stays below that pipe's new exterior radius by more than
//! the linear tolerance, and the branch's bore below the run's as well: it
//! reaches the run's wall, and at an exposed foot would open through the
//! foot's underside. Anything else is declined.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, SQRT_2, TAU};

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, exact_perpendicular_cylinder_sections,
};
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::Concavity;
use super::connected_wall::{BranchFoot, PipeTee, TeePipe, pipe_tee};
use history::Ends;

/// The faces of a tee's exterior and its bore, read from the source and
/// checked to make up the whole solid.
#[derive(Debug)]
struct TeeFaces {
    /// The run's two end caps with their levels along the run's unit axis
    /// from the centre, the lower first.
    run_caps: [(FaceId, f64); 2],
    /// The branch's top cap and its level along the branch from the centre.
    top: (FaceId, f64),
    /// Faces on the plane through the run's axis where a larger branch ends.
    feet: Vec<FaceId>,
}

/// The edges of `contacts`, grouped by the face across each.
fn contacts_by_face(
    contacts: &[super::connected_wall::WallContact],
) -> BTreeMap<FaceId, BTreeSet<EdgeId>> {
    let mut grouped: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    for contact in contacts {
        grouped
            .entry(contact.neighbour)
            .or_default()
            .insert(contact.edge);
    }
    grouped
}

/// The edges of `wire`.
fn wire_edges(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
) -> Result<BTreeSet<EdgeId>, crate::OperationsError> {
    Ok(topo
        .wire(wire)?
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .collect())
}

/// The level along unit `axis` from `centre` where the plane of `face` meets
/// the axis line, when `face` is a plane whose outward normal points along
/// `outward` (a unit vector parallel to `axis`, either way).
fn cap_level(
    topo: &Topology,
    face: FaceId,
    centre: Point3,
    axis: Vec3,
    outward: Vec3,
) -> Result<Option<f64>, crate::OperationsError> {
    let data = topo.face(face)?;
    let FaceSurface::Plane { normal, d } = data.surface() else {
        return Ok(None);
    };
    let Some(effective) = data.effective_plane_normal() else {
        return Ok(None);
    };
    // The recognition held the plane square to the axis; only its facing is
    // read here.
    let along = normal.dot(axis);
    if effective.dot(outward) <= 0.0 || along == 0.0 {
        return Ok(None);
    }
    let origin = centre - Point3::new(0.0, 0.0, 0.0);
    Ok(Some((d - normal.dot(origin)) / along))
}

/// The greatest distance from the axis line through `centre` along unit
/// `axis` that any point of `edge` can reach, or `None` for a carrier this
/// bound does not read.
fn edge_reach(topo: &Topology, edge: EdgeId, centre: Point3, axis: Vec3) -> Option<f64> {
    let radial = |point: Point3| {
        let offset = point - centre;
        (offset - axis * offset.dot(axis)).length()
    };
    let data = topo.edge(edge).ok()?;
    match data.curve() {
        EdgeCurve::Line => {
            let start = topo.vertex(data.start()).ok()?.point();
            let end = topo.vertex(data.end()).ok()?.point();
            Some(radial(start).max(radial(end)))
        }
        EdgeCurve::Circle(circle) => Some(radial(circle.center()) + circle.radius()),
        EdgeCurve::Ellipse(ellipse) => Some(radial(ellipse.center()) + ellipse.semi_major()),
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => None,
    }
}

/// Whether every edge of `face`'s inner wires stays within `limit` of the axis
/// line through `centre` along unit `axis`.
fn inner_wires_within(
    topo: &Topology,
    face: FaceId,
    centre: Point3,
    axis: Vec3,
    limit: f64,
) -> Result<bool, crate::OperationsError> {
    for &wire in topo.face(face)?.inner_wires() {
        for edge in wire_edges(topo, wire)? {
            match edge_reach(topo, edge, centre, axis) {
                Some(reach) if reach < limit => {}
                _ => return Ok(false),
            }
        }
    }
    Ok(true)
}

/// Read the exterior's caps and feet from `tee`, whose unit axes are
/// `run_axis` and `branch_axis` (the branch's from the run into it), and check
/// that they, its walls and its bore are the whole of `solid`, with the bore
/// clear of a new exterior of radii `radii` (run, branch), and the run's caps
/// and the branch's top beyond the larger of each pipe's radii, source or new
/// (`reach`: run, branch).
///
/// The clearances are per pipe: the run's bore and the holes of the run's
/// caps clear the run's wall, the holes of the top cap the branch's wall,
/// and the branch's bore both walls.
#[allow(clippy::too_many_lines)]
fn tee_faces(
    topo: &Topology,
    solid: SolidId,
    tee: &PipeTee,
    (run_axis, branch_axis): (Vec3, Vec3),
    radii: (f64, f64),
    reach: (f64, f64),
    tol: Tolerance,
) -> Result<Option<TeeFaces>, crate::OperationsError> {
    if !topo.solid(solid)?.inner_shells().is_empty() {
        return Ok(None);
    }
    let centre = tee.centre;
    let feet: BTreeSet<FaceId> = match &tee.foot {
        BranchFoot::Plane(faces) => faces.iter().copied().collect(),
        BranchFoot::Junctions | BranchFoot::Buried => BTreeSet::new(),
    };

    // The run's caps: two planes square to its axis, one each way, each
    // bounded outside by the run's cap edges alone.
    let run_groups = contacts_by_face(&tee.run.caps);
    let mut run_caps = Vec::new();
    for (&face, edges) in &run_groups {
        if wire_edges(topo, topo.face(face)?.outer_wire())? != *edges {
            return Ok(None);
        }
        let mut found = None;
        for outward in [run_axis, -run_axis] {
            if let Some(level) = cap_level(topo, face, centre, run_axis, outward)? {
                found = Some((face, level, outward.dot(run_axis)));
            }
        }
        let Some(found) = found else {
            return Ok(None);
        };
        run_caps.push(found);
    }
    let [low, high] = run_caps[..] else {
        return Ok(None);
    };
    let (low, high) = if low.1 <= high.1 {
        (low, high)
    } else {
        (high, low)
    };
    // The lower cap faces down the axis, the upper up it, and both lie
    // beyond the branch's wall, as it is and as it will be.
    let beyond = reach.1 + tol.linear;
    if low.2 > 0.0 || high.2 < 0.0 || low.1 > -beyond || high.1 < beyond {
        return Ok(None);
    }

    // The branch's caps: its feet, and one top cap square to its axis beyond
    // the run's wall, as it is and as it will be, bounded outside by the
    // branch's cap edges alone.
    let mut top = None;
    for (&face, edges) in &contacts_by_face(&tee.branch.caps) {
        if feet.contains(&face) {
            continue;
        }
        if top.is_some() || wire_edges(topo, topo.face(face)?.outer_wire())? != *edges {
            return Ok(None);
        }
        let Some(level) = cap_level(topo, face, centre, branch_axis, branch_axis)? else {
            return Ok(None);
        };
        if level < reach.0 + tol.linear {
            return Ok(None);
        }
        top = Some((face, level));
    }
    let Some(top) = top else {
        return Ok(None);
    };

    // Each foot is bounded by the walls alone and has no holes.
    let wall_edges: BTreeSet<EdgeId> = tee
        .run
        .sides
        .iter()
        .chain(&tee.branch.caps)
        .map(|contact| contact.edge)
        .collect();
    for &foot in &feet {
        let data = topo.face(foot)?;
        if !data.inner_wires().is_empty()
            || !wire_edges(topo, data.outer_wire())?.is_subset(&wall_edges)
        {
            return Ok(None);
        }
    }

    // What lies inside the exterior: each cap's holes reach no farther than
    // its own pipe's new wall, and the faces are the bore's. The run's bore
    // stays inside the run, so only the run's wall bounds it. The branch's
    // bore runs down into the run: reaching the run radius, it opens
    // through (or touches) the run's wall and the underside of an exposed
    // foot, even when each pipe has positive thickness.
    let run_limit = radii.0 - tol.linear;
    let branch_limit = radii.1 - tol.linear;
    let limits = (run_limit, run_limit.min(branch_limit));
    for (face, axis, limit) in [
        (low.0, run_axis, run_limit),
        (high.0, run_axis, run_limit),
        (top.0, branch_axis, branch_limit),
    ] {
        if !inner_wires_within(topo, face, centre, axis, limit)? {
            return Ok(None);
        }
    }
    let exterior: BTreeSet<FaceId> = tee
        .run
        .faces
        .iter()
        .chain(&tee.branch.faces)
        .chain(&feet)
        .copied()
        .chain([low.0, high.0, top.0])
        .collect();
    let interior: BTreeSet<FaceId> = solid_faces(topo, solid)?
        .into_iter()
        .filter(|face| !exterior.contains(face))
        .collect();
    if !interior.is_empty()
        && !bore_is_inside(
            topo,
            solid,
            tee,
            &interior,
            [low.0, high.0, top.0],
            limits,
            tol,
        )?
    {
        return Ok(None);
    }

    Ok(Some(TeeFaces {
        run_caps: [(low.0, low.1), (high.0, high.1)],
        top,
        feet: feet.into_iter().collect(),
    }))
}

/// Whether `interior`, every face of the solid inside `tee`'s exterior, is a
/// bore: one pipe tee of holes on the exterior's axes, its caps on the
/// exterior's `caps`, its run's radius below `limits.0` and its branch's
/// below `limits.1`.
fn bore_is_inside(
    topo: &Topology,
    solid: SolidId,
    tee: &PipeTee,
    interior: &BTreeSet<FaceId>,
    caps: [FaceId; 3],
    limits: (f64, f64),
    tol: Tolerance,
) -> Result<bool, crate::OperationsError> {
    let mut seed = None;
    for &face in interior {
        if matches!(topo.face(face)?.surface(), FaceSurface::Cylinder(_)) {
            seed = Some(face);
            break;
        }
    }
    let Some(seed) = seed else {
        return Ok(false);
    };
    let Some(bore) = pipe_tee(topo, solid, seed)? else {
        return Ok(false);
    };
    let (Ok(run_axis), Ok(bore_axis)) = (
        tee.run.cylinder.axis().normalize(),
        bore.run.cylinder.axis().normalize(),
    ) else {
        return Ok(false);
    };
    let same_axes = (bore.centre - tee.centre).length() <= tol.linear
        && run_axis.cross(bore_axis).length() <= tol.angular.max(1e-12)
        && bore.branch_direction.dot(tee.branch_direction) >= 1.0 - tol.angular.max(1e-12);
    if bore.concavity != Concavity::Hole
        || !same_axes
        || bore.run.cylinder.radius() >= limits.0
        || bore.branch.cylinder.radius() >= limits.1
    {
        return Ok(false);
    }
    let feet: &[FaceId] = match &bore.foot {
        BranchFoot::Plane(faces) => faces,
        BranchFoot::Junctions | BranchFoot::Buried => &[],
    };
    let faces: BTreeSet<FaceId> = bore
        .run
        .faces
        .iter()
        .chain(&bore.branch.faces)
        .chain(feet)
        .copied()
        .collect();
    let capped = bore
        .run
        .caps
        .iter()
        .chain(&bore.branch.caps)
        .all(|contact| caps.contains(&contact.neighbour) || feet.contains(&contact.neighbour));
    Ok(faces == *interior && capped)
}

/// The volume of `{y² + z² ≤ run², x² + y² ≤ branch², z ≥ 0}`: the part of
/// the branch above the run's axis plane that lies inside the run, for
/// perpendicular axes meeting at the origin (x along the run, z along the
/// branch). With `m` the smaller radius and `M` the larger, substituting
/// `y = m sin θ` gives `∫ 2 m² cos² θ √(M² − m² sin² θ) dθ` over `|θ| ≤ π/2`,
/// smooth and integrated here by a composite Gauss–Legendre rule (equal radii
/// give the Steinmetz half `8 r³ / 3`).
fn branch_in_run(run: f64, branch: f64) -> f64 {
    let (small, large) = if run <= branch {
        (run, branch)
    } else {
        (branch, run)
    };
    let points = gauss_legendre_points(20);
    let pieces = 16;
    let width = std::f64::consts::PI / f64::from(pieces);
    let mut sum = 0.0;
    for piece in 0..pieces {
        let from = -FRAC_PI_2 + width * f64::from(piece);
        for point in points {
            let theta = (point.x + 1.0).mul_add(0.5 * width, from);
            let (sine, cosine) = theta.sin_cos();
            let root = (large * large - small * small * sine * sine).sqrt();
            sum += point.w * 0.5 * width * 2.0 * small * small * cosine * cosine * root;
        }
    }
    sum
}

/// The exterior volume of a tee of radii (run, branch) whose run spans
/// `run_span` along its axis and whose branch rises `rise` above the run's
/// axis: the run's cylinder plus the branch's above the run's axis plane,
/// less their overlap.
fn exterior_volume(radii: (f64, f64), run_span: f64, rise: f64) -> f64 {
    let (run, branch) = radii;
    std::f64::consts::PI * (run * run * run_span + branch * branch * rise)
        - branch_in_run(run, branch)
}

/// The two boundary walks meet at the same edges with opposite uses.
/// The branch starts at its +run seam and increases in azimuth.
struct Junction {
    // In order along ±(run × branch), independent of wire orientation.
    ends: [Ends; 2],
    apex: VertexId,
    run_hole: Vec<(EdgeId, bool)>,
    branch_base: Vec<(EdgeId, bool)>,
    feet: Vec<FaceId>,
}

fn vertex(topo: &mut Topology, point: Point3) -> VertexId {
    topo.add_vertex(Vertex::new(point, Tolerance::new().linear))
}

fn trimmed(
    topo: &mut Topology,
    from: VertexId,
    to: VertexId,
    curve: EdgeCurve,
    trim: (f64, f64),
) -> EdgeId {
    let mut edge = Edge::new(from, to, curve);
    edge.set_trim(Some(trim));
    topo.add_edge(edge)
}

fn wire(topo: &mut Topology, uses: &[(EdgeId, bool)]) -> Result<WireId, crate::OperationsError> {
    let edges = uses
        .iter()
        .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
        .collect();
    Ok(topo.add_wire(Wire::new(edges, true)?))
}

/// Only the positive loop of the smaller branch lies above the run.
/// Split at the seam, its opposite and the two closest approaches.
/// Each arc is monotone in run position and branch height, even as
/// the radii approach equality and the waist becomes sharp.
fn smaller_branch(
    topo: &mut Topology,
    curve: PerpendicularCylinderSectionCurve,
    (start, end): (f64, f64),
) -> Junction {
    let cuts = [start, FRAC_PI_2, PI, 3.0 * FRAC_PI_2, end];
    let apex = vertex(topo, curve.evaluate(start));
    let mut from = apex;
    let mut quarters = [apex; 4];
    let mut branch_base = Vec::new();
    for (i, span) in cuts.windows(2).enumerate() {
        let to = if i == 3 {
            apex
        } else {
            vertex(topo, curve.evaluate(span[1]))
        };
        quarters[i] = from;
        let section = EdgeCurve::PerpendicularCylinderSection(Box::new(curve.clone()));
        let edge = trimmed(topo, from, to, section, (span[0], span[1]));
        branch_base.push((edge, true));
        from = to;
    }
    Junction {
        // The small axis is the branch, so its quarter-turn points
        // along branch × run, the negative side.
        ends: [Ends::single(quarters[3]), Ends::single(quarters[1])],
        apex,
        run_hole: branch_base
            .iter()
            .rev()
            .map(|&(edge, _)| (edge, false))
            .collect(),
        branch_base,
        feet: Vec::new(),
    }
}

/// Both signed sections of the smaller run contribute their front halves.
/// At each side of the run the branch traces a circular segment on the
/// axis plane. The run meets its chord and the branch meets its arc.
fn larger_branch(
    topo: &mut Topology,
    positive: PerpendicularCylinderSectionCurve,
    negative: PerpendicularCylinderSectionCurve,
    (start, end): (f64, f64),
) -> Result<Junction, crate::OperationsError> {
    let data = *positive.data();
    let apex = vertex(topo, positive.evaluate(0.0));
    let p0 = vertex(topo, positive.evaluate(start));
    let p1 = vertex(topo, positive.evaluate(end));
    let opposite = vertex(topo, negative.evaluate(0.0));
    let n0 = vertex(topo, negative.evaluate(start));
    let n1 = vertex(topo, negative.evaluate(end));
    let pos = EdgeCurve::PerpendicularCylinderSection(Box::new(positive));
    let neg = EdgeCurve::PerpendicularCylinderSection(Box::new(negative));
    let before = trimmed(topo, p0, apex, pos.clone(), (start, 0.0));
    let after = trimmed(topo, apex, p1, pos, (0.0, end));
    let back_low = trimmed(topo, n0, opposite, neg.clone(), (start, 0.0));
    let back_high = trimmed(topo, opposite, n1, neg, (0.0, end));

    // In the branch frame (+run, branch × run), the first arc goes
    // from p0 to n0 and the second from n1 to p1. Traversing the chord
    // forward and the arc backward gives each foot a downward normal.
    let circle = Circle3D::new_with_ref(
        data.center,
        data.large_axis,
        data.large_radius,
        data.small_axis,
    )?;
    let alpha = (data.small_radius / data.large_radius).asin();
    let normal = -data.large_axis;
    let d = normal.dot(data.center - Point3::new(0.0, 0.0, 0.0));
    let mut foot = |from, to, domain| -> Result<_, crate::OperationsError> {
        let chord = trimmed(topo, from, to, EdgeCurve::Line, (0.0, 1.0));
        let arc = trimmed(topo, from, to, EdgeCurve::Circle(circle.clone()), domain);
        let boundary = wire(topo, &[(chord, true), (arc, false)])?;
        let face = topo.add_face(Face::new(
            boundary,
            Vec::new(),
            FaceSurface::Plane { normal, d },
        ));
        Ok((chord, arc, face))
    };
    let (chord0, arc0, foot0) = foot(p0, n0, (alpha, PI - alpha))?;
    let (chord1, arc1, foot1) = foot(n1, p1, (PI + alpha, TAU - alpha))?;
    Ok(Junction {
        ends: [Ends::split(p1, n1, foot1), Ends::split(p0, n0, foot0)],
        apex,
        run_hole: vec![
            (before, true),
            (after, true),
            (chord1, false),
            (back_high, false),
            (back_low, false),
            (chord0, false),
        ],
        branch_base: vec![
            (before, false),
            (arc0, true),
            (back_low, true),
            (back_high, true),
            (arc1, true),
            (after, false),
        ],
        feet: vec![foot0, foot1],
    })
}

/// Qualify the original axis lines, including their origins. Recentring
/// both cylinders first could hide a skew pair accepted by recognition.
fn unequal_junction(
    topo: &mut Topology,
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
) -> Result<Option<Junction>, crate::OperationsError> {
    let Some([positive, negative]) = exact_perpendicular_cylinder_sections(run, branch)? else {
        return Ok(None);
    };
    let convert = |section| {
        PerpendicularCylinderSectionCurve::from_section(run, branch, section)
            .ok()
            .flatten()
    };
    let (Some(pos), Some(domain)) = (convert(&positive), positive.upper_domain()) else {
        return Ok(None);
    };
    if run.radius() > branch.radius() {
        return Ok(Some(smaller_branch(topo, pos, domain)));
    }
    let Some(neg) = convert(&negative) else {
        return Ok(None);
    };
    Ok(Some(larger_branch(topo, pos, neg, domain)?))
}

fn equal_junction(
    topo: &mut Topology,
    centre: Point3,
    a: Vec3,
    b: Vec3,
    r: f64,
) -> Result<Junction, crate::OperationsError> {
    let w = a.cross(b);
    let minus = vertex(topo, centre - w * r);
    let plus = vertex(topo, centre + w * r);
    let apex = vertex(topo, centre + (a + b) * r);
    // The ellipses: the upper (on the branch side of the run, `(p − c)·a =
    // (p − c)·b`) from `minus` through `apex` to `plus`, and the lower
    // (`(p − c)·a = −(p − c)·b`) from `minus` to `plus`, both on
    // `t ∈ [−π/2, π/2]` with semi-major `r√2` along the bisector and
    // semi-minor `r` along `w`.
    let upper = Ellipse3D::new_with_ref(
        centre,
        (a - b) * FRAC_1_SQRT_2,
        r * SQRT_2,
        r,
        (a + b) * FRAC_1_SQRT_2,
    )?;
    let lower = Ellipse3D::new_with_ref(
        centre,
        (a + b) * FRAC_1_SQRT_2,
        r * SQRT_2,
        r,
        (b - a) * FRAC_1_SQRT_2,
    )?;
    let upper_low = trimmed(
        topo,
        minus,
        apex,
        EdgeCurve::Ellipse(upper.clone()),
        (-FRAC_PI_2, 0.0),
    );
    let upper_high = trimmed(
        topo,
        apex,
        plus,
        EdgeCurve::Ellipse(upper),
        (0.0, FRAC_PI_2),
    );
    let lower = trimmed(
        topo,
        minus,
        plus,
        EdgeCurve::Ellipse(lower),
        (-FRAC_PI_2, FRAC_PI_2),
    );

    Ok(Junction {
        ends: [Ends::single(plus), Ends::single(minus)],
        apex,
        run_hole: vec![(upper_low, true), (upper_high, true), (lower, false)],
        branch_base: vec![(upper_low, false), (lower, true), (upper_high, false)],
        feet: Vec::new(),
    })
}

struct Exterior {
    ends: [Ends; 2],
    run_face: FaceId,
    branch_face: FaceId,
    feet: Vec<FaceId>,
    run_circles: [EdgeId; 2],
    top_circle: EdgeId,
}

/// The new walls' carriers on the source's original axis lines, and the
/// point where those lines cross.
struct Carriers {
    run: CylindricalSurface,
    branch: CylindricalSurface,
    centre: Point3,
}

/// The carriers of radii `radii` (run, branch) on `tee`'s stored axis lines,
/// origins included, qualified exactly whatever the radii: the stored
/// directions exactly square and the lines exactly coplanar. Their exact
/// crossing is the centre every new curve is built about. Recognition's
/// centre is only the projection of one origin onto the other axis, within
/// the tolerance of a skew pair, and recentring either cylinder first would
/// hide the skew.
fn qualified_carriers(
    tee: &PipeTee,
    radii: (f64, f64),
) -> Result<Option<Carriers>, crate::OperationsError> {
    let (a, b) = (tee.run.cylinder.axis(), tee.branch_direction);
    let run = CylindricalSurface::with_ref_dir(tee.run.cylinder.origin(), a, radii.0, -b)?;
    let branch = CylindricalSurface::with_ref_dir(tee.branch.cylinder.origin(), b, radii.1, a)?;
    // Changing the radial reference must not perturb either axis.
    let branch_axis = tee.branch.cylinder.axis();
    if run.axis() != a || (branch.axis() != branch_axis && branch.axis() != -branch_axis) {
        return Ok(None);
    }
    let Some([section, _]) = exact_perpendicular_cylinder_sections(&run, &branch)? else {
        return Ok(None);
    };
    let centre = if let Some(ellipse) = section.ellipse() {
        ellipse.center()
    } else {
        let Some(curve) = PerpendicularCylinderSectionCurve::from_section(&run, &branch, &section)
            .ok()
            .flatten()
        else {
            return Ok(None);
        };
        curve.data().center
    };
    Ok(Some(Carriers {
        run,
        branch,
        centre,
    }))
}

/// Frame the run seam opposite the branch and the branch seam along
/// the run. The cap circles and both seam rulings are common to all
/// three junctions, all about the qualified centre.
fn build_exterior(
    topo: &mut Topology,
    tee: &PipeTee,
    carriers: Carriers,
    levels: [f64; 2],
    top: f64,
) -> Result<Option<Exterior>, crate::OperationsError> {
    let (a, b) = (tee.run.cylinder.axis(), tee.branch_direction);
    let Carriers {
        run: run_carrier,
        branch: branch_carrier,
        centre,
    } = carriers;
    let (r, branch_radius) = (run_carrier.radius(), branch_carrier.radius());
    let mut junction = if r.to_bits() == branch_radius.to_bits() {
        equal_junction(topo, centre, a, b, r)?
    } else {
        let Some(junction) = unequal_junction(topo, &run_carrier, &branch_carrier)? else {
            return Ok(None);
        };
        junction
    };
    let run_seam = levels.map(|level| vertex(topo, centre + a * level - b * r));
    let top_seam = vertex(topo, centre + b * top + a * branch_radius);
    let mut run_circles = Vec::with_capacity(2);
    for (&level, &start) in levels.iter().zip(&run_seam) {
        let circle = Circle3D::new_with_ref(centre + a * level, a, r, -b)?;
        run_circles.push(trimmed(
            topo,
            start,
            start,
            EdgeCurve::Circle(circle),
            (0.0, TAU),
        ));
    }
    let top_circle = Circle3D::new_with_ref(centre + b * top, b, branch_radius, a)?;
    let top_circle = trimmed(
        topo,
        top_seam,
        top_seam,
        EdgeCurve::Circle(top_circle),
        (0.0, TAU),
    );
    let run_ruling = trimmed(topo, run_seam[0], run_seam[1], EdgeCurve::Line, (0.0, 1.0));
    let branch_ruling = trimmed(topo, junction.apex, top_seam, EdgeCurve::Line, (0.0, 1.0));
    let run_outer = wire(
        topo,
        &[
            (run_circles[0], true),
            (run_ruling, true),
            (run_circles[1], false),
            (run_ruling, false),
        ],
    )?;
    let run_hole = wire(topo, &junction.run_hole)?;
    let run_face = topo.add_face(Face::new(
        run_outer,
        vec![run_hole],
        FaceSurface::Cylinder(run_carrier),
    ));
    junction.branch_base.extend([
        (branch_ruling, true),
        (top_circle, false),
        (branch_ruling, false),
    ]);
    let branch_outer = wire(topo, &junction.branch_base)?;
    let branch_face = topo.add_face(Face::new(
        branch_outer,
        Vec::new(),
        FaceSurface::Cylinder(branch_carrier),
    ));
    Ok(Some(Exterior {
        ends: junction.ends,
        feet: junction.feet,
        run_face,
        branch_face,
        run_circles: [run_circles[0], run_circles[1]],
        top_circle,
    }))
}

/// Each old wall patch maps to
/// its whole new wall. Kept faces map to their copies. Foot regions
/// may disappear or be generated, so record those two sets separately.
struct Construction {
    tee: PipeTee,
    copied: crate::copy::CopiedSolidEntities,
    ends: [Ends; 2],
    rims: [(FaceId, EdgeId); 3],
    solid: SolidId,
    face_map: BTreeMap<FaceId, FaceId>,
    old_feet: Vec<FaceId>,
    new_feet: Vec<FaceId>,
    volume_delta: f64,
}

/// Rebuild and validate a whole exterior wall, leaving the source intact.
pub(super) fn resize_tee_exterior(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<Option<SolidId>, crate::OperationsError> {
    rebuild(topo, solid, face, new_radius, |_, built| {
        Ok(Some(built.solid))
    })
}

pub(super) fn resize_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<Option<super::DirectEditEvolution>, crate::OperationsError> {
    rebuild(topo, solid, face, new_radius, |topo, built| {
        built.evolution(topo, solid).map(Some)
    })
}

#[cfg(test)]
fn resize_tee_exterior_with_map(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<Option<Construction>, crate::OperationsError> {
    rebuild(topo, solid, face, new_radius, |_, built| Ok(Some(built)))
}

fn rebuild<T>(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
    finish: impl FnOnce(&Topology, Construction) -> Result<Option<T>, crate::OperationsError>,
) -> Result<Option<T>, crate::OperationsError> {
    let Some(tee) = candidate(topo, solid, face, new_radius)? else {
        return Ok(None);
    };
    // Only a completed edit commits. A declined attempt must roll back
    // even when the caller goes on to succeed through a legacy route.
    match remus_topology::transaction::run_transacted(topo, |topo| {
        let built = construct_tee_exterior(topo, solid, tee, new_radius)
            .map_err(Some)?
            .ok_or(None)?;
        validate_exterior(topo, solid, face, &built).map_err(Some)?;
        finish(topo, built).map_err(Some)?.ok_or(None)
    }) {
        Ok(edit) => Ok(Some(edit)),
        Err(None) => Ok(None),
        Err(Some(error)) => Err(error),
    }
}

fn candidate(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<Option<PipeTee>, crate::OperationsError> {
    let tol = Tolerance::new();
    if !new_radius.is_finite() || new_radius <= tol.linear || topo.face(face)?.is_reversed() {
        return Ok(None);
    }
    // Avoid building adjacency on ordinary bores, bosses and strips. Even a
    // patch with only lines and arcs can belong to a split run, so look for
    // the other exterior cylinder on the shell, not just across its edges.
    let FaceSurface::Cylinder(seed) = topo.face(face)?.surface() else {
        return Ok(None);
    };
    let shell = topo.shell(topo.solid(solid)?.outer_shell())?;
    if !shell.faces().iter().any(|&id| {
        topo.face(id).is_ok_and(|other| {
            !other.is_reversed()
                && matches!(other.surface(), FaceSurface::Cylinder(c)
                if seed.axis().cross(c.axis()).length_squared() > 0.25)
        })
    }) {
        return Ok(None);
    }
    Ok(pipe_tee(topo, solid, face)?.filter(|tee| tee.concavity == Concavity::Boss))
}

fn validate_exterior(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    built: &Construction,
) -> Result<(), crate::OperationsError> {
    let expected = super::oracle_volume(topo, solid)?.map(|before| before + built.volume_delta);
    super::validate_moved_solid(topo, &[face], built.solid)?;
    super::ensure_closed_shell(topo, built.solid, "pipe-tee exterior resize")?;
    super::ensure_volume(topo, built.solid, expected, "pipe-tee exterior resize")
}

fn construct_tee_exterior(
    topo: &mut Topology,
    solid: SolidId,
    tee: PipeTee,
    new_radius: f64,
) -> Result<Option<Construction>, crate::OperationsError> {
    let tol = Tolerance::new();
    let source = (tee.run.cylinder.radius(), tee.branch.cylinder.radius());
    let target = match tee.selected {
        TeePipe::Run => (new_radius, source.1),
        TeePipe::Branch => (source.0, new_radius),
    };
    // The branch's end must be known wherever the result needs it: anywhere
    // when the source represents it, else only where every end the source's
    // run could hide stays hidden (`run² − branch²` does not drop).
    let known = match tee.foot {
        BranchFoot::Plane(_) => true,
        BranchFoot::Junctions => source.0.to_bits() == source.1.to_bits(),
        // Only one radius changes. Compare it directly to avoid cancellation.
        BranchFoot::Buried => target.0 >= source.0 && target.1 <= source.1,
    };
    let equal = target.0.to_bits() == target.1.to_bits();
    if !known || (!equal && (target.0 - target.1).abs() <= tol.linear) {
        return Ok(None);
    }
    // Equal targets too: their ellipses are only exact about the exact
    // crossing of exactly square stored lines. Every level and curve below
    // is read and built about that crossing.
    let Some(carriers) = qualified_carriers(&tee, target)? else {
        return Ok(None);
    };
    let tee = PipeTee {
        centre: carriers.centre,
        ..tee
    };
    let axes = (tee.run.cylinder.axis(), tee.branch_direction);
    let reach = (source.0.max(target.0), source.1.max(target.1));
    let Some(faces) = tee_faces(topo, solid, &tee, axes, target, reach, tol)? else {
        return Ok(None);
    };

    let levels = [faces.run_caps[0].1, faces.run_caps[1].1];
    let span = levels[1] - levels[0];
    let volume_delta =
        exterior_volume(target, span, faces.top.1) - exterior_volume(source, span, faces.top.1);
    let Some(walls) = build_exterior(topo, &tee, carriers, levels, faces.top.1)? else {
        return Ok(None);
    };
    let copied = crate::copy::copy_solid_with_entity_map(topo, solid)?;
    let map = |face: FaceId| {
        copied.face_map.get(&face.index()).copied().ok_or_else(|| {
            crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: format!("tee resize copy lost face {}", face.index()),
            }
        })
    };
    let removed: BTreeSet<FaceId> = tee
        .run
        .faces
        .iter()
        .chain(&tee.branch.faces)
        .chain(&faces.feet)
        .map(|&face| map(face))
        .collect::<Result<_, _>>()?;
    // The caps keep their holes; their outer wires become the new circles,
    // run the other way from the walls'.
    for (cap, circle, forward) in [
        (faces.run_caps[0].0, walls.run_circles[0], false),
        (faces.run_caps[1].0, walls.run_circles[1], true),
        (faces.top.0, walls.top_circle, true),
    ] {
        let cap = map(cap)?;
        let forward = forward != topo.face(cap)?.is_reversed();
        let outer = wire(topo, &[(circle, forward)])?;
        let inner = topo.face(cap)?.inner_wires().to_vec();
        topo.set_face_boundary_wires(cap, outer, inner)?;
    }
    let shell = topo.solid(copied.solid)?.outer_shell();
    let mut kept: Vec<FaceId> = topo
        .shell(shell)?
        .faces()
        .iter()
        .copied()
        .filter(|face| !removed.contains(face))
        .collect();
    kept.extend([walls.run_face, walls.branch_face]);
    kept.extend(&walls.feet);
    let shell = topo.add_shell(Shell::new(kept)?);
    topo.solid_mut(copied.solid)?.set_outer_shell(shell);

    let mut face_map = BTreeMap::new();
    for source in solid_faces(topo, solid)? {
        let copy = map(source)?;
        if !removed.contains(&copy) {
            face_map.insert(source, copy);
        }
    }
    for (patches, wall) in [
        (&tee.run.faces, walls.run_face),
        (&tee.branch.faces, walls.branch_face),
    ] {
        face_map.extend(patches.iter().map(|&patch| (patch, wall)));
    }
    Ok(Some(Construction {
        solid: copied.solid,
        tee,
        copied,
        ends: walls.ends,
        rims: [
            (faces.run_caps[0].0, walls.run_circles[0]),
            (faces.run_caps[1].0, walls.run_circles[1]),
            (faces.top.0, walls.top_circle),
        ],
        face_map,
        old_feet: faces.feet,
        new_feet: walls.feet,
        volume_delta,
    }))
}

mod history {
    //! Construction history of an exterior rebuild. Only the bore survives in
    //! the copy. The caps keep their holes and acquire one rim apiece. All the
    //! old patch seams and crossing curves retire, even if a new chart happens
    //! to place a cut on an old one.

    use remus_topology::explorer::{face_edges, face_vertices};
    use remus_topology::journal::{EntityKey, EntityKind, EventDraft};

    use super::super::connected_wall::{ConnectedWall, RadiusOrder};
    use super::super::{BoundaryClaims, DirectEditEvolution, EvolutionMap, MoveFacesResult};
    use super::{
        BTreeMap, BTreeSet, BranchFoot, Construction, EdgeCurve, FRAC_PI_2, FaceId,
        ParametricCurve, PerpendicularCylinderSectionCurve, PipeTee, SolidId, TeePipe, Tolerance,
        Topology, VertexId, exact_perpendicular_cylinder_sections, wire_edges,
    };
    use crate::OperationsError;
    use crate::evolution::solid_entity_keys;

    /// The two crossing chains terminate on each side in run-positive and
    /// run-negative order. At tangency (or at the quarter cut on a smaller
    /// branch), both slots name the same vertex.
    #[derive(Clone, Copy)]
    pub(super) struct Ends {
        vertices: [VertexId; 2],
        foot: Option<FaceId>,
    }

    impl Ends {
        pub(super) const fn single(vertex: VertexId) -> Self {
            Self {
                vertices: [vertex; 2],
                foot: None,
            }
        }

        pub(super) const fn split(positive: VertexId, negative: VertexId, foot: FaceId) -> Self {
            Self {
                vertices: [positive, negative],
                foot: Some(foot),
            }
        }

        #[cfg(test)]
        pub(super) const fn vertices(&self) -> [VertexId; 2] {
            self.vertices
        }
    }

    fn ambiguous() -> OperationsError {
        OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: "cannot establish pipe tee junction history".into(),
        }
    }

    /// A smaller branch's two closest approaches to the run's sides, in
    /// ±(run × branch) order: the vertices where a crossing edge on this
    /// tee's exact upper section, rebuilt from the source's own carriers
    /// and equal to the edge's bit for bit, has its trim end at a quarter
    /// turn. The side is the sign of that quarter turn in the carrier's
    /// frame, never a vertex's position. A side no such edge ends on (an
    /// import on other carriers or cuts) carries nothing; no end is
    /// invented. A vertex away from the trim end it is claimed at, read at
    /// two quarters, or one quarter read at two vertices is a refusal.
    pub(super) fn closest_approaches(
        topo: &Topology,
        tee: &PipeTee,
    ) -> Result<[Option<Ends>; 2], OperationsError> {
        let mut found = [None; 2];
        let (run, branch) = (&tee.run.cylinder, &tee.branch.cylinder);
        let Some([upper, _]) = exact_perpendicular_cylinder_sections(run, branch)? else {
            return Ok([None; 2]);
        };
        let Some(expected) = PerpendicularCylinderSectionCurve::from_section(run, branch, &upper)
            .ok()
            .flatten()
        else {
            return Ok([None; 2]);
        };
        let data = expected.data();
        // At t = π/2 the loop is displaced by r (small × large).
        let quarter = data
            .small_axis
            .cross(data.large_axis)
            .dot(run.axis().cross(tee.branch_direction));
        if quarter.abs() < 0.5 {
            return Err(ambiguous());
        }
        let mut read: BTreeMap<VertexId, usize> = BTreeMap::new();
        for oriented in tee.chains.iter().flat_map(|chain| &chain.edges) {
            let edge = topo.edge(oriented.edge())?;
            let EdgeCurve::PerpendicularCylinderSection(curve) = edge.curve() else {
                continue;
            };
            let Some((from, to)) = edge.trim() else {
                continue;
            };
            if !curve.data().bits_eq(data) {
                continue;
            }
            for (vertex, t) in [(edge.start(), from), (edge.end(), to)] {
                let sine = if t.to_bits() == FRAC_PI_2.to_bits() {
                    1.0
                } else if t.to_bits() == (3.0 * FRAC_PI_2).to_bits() {
                    -1.0
                } else {
                    continue;
                };
                let side = usize::from(sine * quarter < 0.0);
                let stored = topo.vertex(vertex)?;
                let within = stored.tolerance().max(Tolerance::new().linear);
                if (stored.point() - curve.evaluate(t)).length() > within
                    || read.insert(vertex, side).is_some_and(|other| other != side)
                    || found[side]
                        .replace(vertex)
                        .is_some_and(|other| other != vertex)
                {
                    return Err(ambiguous());
                }
            }
        }
        Ok(found.map(|vertex| vertex.map(Ends::single)))
    }

    /// In the same ±(run × branch) order as the builder. A buried end has no
    /// physical corner to carry, but a smaller branch's closest approaches
    /// do (see [`closest_approaches`]). At an exposed foot use the incidence
    /// of the two chain ends with that cap, never the nearest vertex to a
    /// new cut.
    fn source_ends(topo: &Topology, tee: &PipeTee) -> Result<[Option<Ends>; 2], OperationsError> {
        match tee.order {
            RadiusOrder::RunLarger => return closest_approaches(topo, tee),
            RadiusOrder::Equal => {
                let [plus, minus] = tee.junctions[..] else {
                    return Err(ambiguous());
                };
                return Ok([Some(Ends::single(plus)), Some(Ends::single(minus))]);
            }
            RadiusOrder::BranchLarger => {}
        }
        let BranchFoot::Plane(feet) = &tee.foot else {
            return Err(ambiguous());
        };
        let axis = tee.run.cylinder.axis();
        let across = axis.cross(tee.branch_direction);
        let mut sides = [None; 2];
        let mut ends = BTreeSet::new();
        for chain in &tee.chains {
            let (first, last) = chain.ends.ok_or_else(ambiguous)?;
            ends.extend([first, last]);
        }
        for &foot in feet {
            let mut pair = [None; 2];
            let mut side = None;
            for vertex in face_vertices(topo, foot)? {
                if !ends.remove(&vertex) {
                    continue;
                }
                let delta = topo.vertex(vertex)?.point() - tee.centre;
                let along = delta.dot(axis);
                let transverse = delta.dot(across);
                let index = usize::from(transverse < 0.);
                if !(along.abs() > Tolerance::new().linear
                    && transverse.abs() > Tolerance::new().linear)
                    || side
                        .replace(index)
                        .is_some_and(|previous| previous != index)
                    || pair[usize::from(along < 0.)].replace(vertex).is_some()
                {
                    return Err(ambiguous());
                }
            }
            let [Some(p), Some(n)] = pair else {
                return Err(ambiguous());
            };
            if sides[side.ok_or_else(ambiguous)?]
                .replace(Ends::split(p, n, foot))
                .is_some()
            {
                return Err(ambiguous());
            }
        }
        let [Some(plus), Some(minus)] = sides else {
            return Err(ambiguous());
        };
        if !ends.is_empty() {
            return Err(ambiguous());
        }
        Ok([Some(plus), Some(minus)])
    }

    impl Construction {
        fn junction_history(
            &self,
            topo: &Topology,
            map: &mut EvolutionMap,
            claims: &mut BoundaryClaims,
        ) -> Result<(), OperationsError> {
            let old = source_ends(topo, &self.tee)?;
            for (before, after) in old.into_iter().zip(self.ends) {
                let Some(before) = before else {
                    continue;
                };
                // The journal groups many inputs to one output as Merged. A
                // repeated input going to two outputs is a split. A single
                // end to a single end states its one pair once.
                let mut pairs = BTreeSet::new();
                for (from, to) in before.vertices.into_iter().zip(after.vertices) {
                    pairs.insert((
                        EntityKey::vertex(from.index()),
                        EntityKey::vertex(to.index()),
                    ));
                }
                claims.pairs.extend(pairs);
                if let (Some(input), Some(output)) = (before.foot, after.foot) {
                    map.add_modified(input.index(), output.index());
                    // The chord and arc continue separately. A source may
                    // subdivide either of them at patch seams.
                    for edge in face_edges(topo, output)? {
                        let chord = matches!(topo.edge(edge)?.curve(), EdgeCurve::Line);
                        let contacts = if chord {
                            &self.tee.run.sides
                        } else {
                            &self.tee.branch.caps
                        };
                        for contact in contacts.iter().filter(|c| c.neighbour == input) {
                            claims.pairs.push((
                                EntityKey::edge(contact.edge.index()),
                                EntityKey::edge(edge.index()),
                            ));
                        }
                    }
                }
            }
            Ok(())
        }

        pub(super) fn evolution(
            &self,
            topo: &Topology,
            source: SolidId,
        ) -> Result<DirectEditEvolution, OperationsError> {
            let mut map = EvolutionMap::exact();
            for (&old, &new) in &self.face_map {
                map.add_modified(old.index(), new.index());
            }
            let mut claims = BoundaryClaims::default();
            self.junction_history(topo, &mut map, &mut claims)?;
            if self.new_feet.is_empty() {
                for foot in &self.old_feet {
                    map.add_deleted(foot.index());
                }
            } else if self.old_feet.is_empty() {
                for foot in &self.new_feet {
                    for wall in self.tee.run.faces.iter().chain(&self.tee.branch.faces) {
                        map.add_generated(wall.index(), foot.index());
                    }
                }
            }
            for (cap, rim) in self.rims {
                for edge in wire_edges(topo, topo.face(cap)?.outer_wire())? {
                    claims
                        .pairs
                        .push((EntityKey::edge(edge.index()), EntityKey::edge(rim.index())));
                }
            }

            let outputs: BTreeSet<_> = solid_entity_keys(topo, self.solid)?.into_iter().collect();
            self.copy_and_retire(topo, source, &outputs, &mut claims)?;
            self.generate_boundaries(topo, &outputs, &mut claims)?;
            Ok((
                MoveFacesResult {
                    solid: self.solid,
                    evolution: map,
                },
                claims,
            ))
        }

        fn copy_and_retire(
            &self,
            topo: &Topology,
            source: SolidId,
            outputs: &BTreeSet<EntityKey>,
            claims: &mut BoundaryClaims,
        ) -> Result<(), OperationsError> {
            // A copy of a removed face or wire can still have live arena
            // handles. Only copies actually retained by this solid carry identity.
            let inputs = solid_entity_keys(topo, source)?;
            for &key in &inputs {
                let image = match key.kind {
                    EntityKind::Face => continue,
                    EntityKind::Edge => self
                        .copied
                        .edge_map
                        .get(&key.index)
                        .map(|id| EntityKey::edge(id.index())),
                    EntityKind::Vertex => self
                        .copied
                        .vertex_map
                        .get(&key.index)
                        .map(|id| EntityKey::vertex(id.index())),
                }
                .ok_or_else(ambiguous)?;
                if outputs.contains(&image) {
                    claims.pairs.push((key, image));
                }
            }
            let carried = claims.claimed_sources();
            // No other source edge may disappear. In particular a missed
            // bore copy or cap identity is a refusal, not a deletion.
            let retired: BTreeSet<_> = self
                .tee
                .run
                .seams
                .iter()
                .chain(&self.tee.branch.seams)
                .map(|edge| edge.index())
                .chain(
                    self.tee
                        .chains
                        .iter()
                        .flat_map(|chain| chain.edges.iter().map(|e| e.edge().index())),
                )
                .chain(
                    self.tee
                        .run
                        .sides
                        .iter()
                        .chain(&self.tee.branch.caps)
                        .filter(|c| self.old_feet.contains(&c.neighbour))
                        .map(|c| c.edge.index()),
                )
                .collect();
            for key in inputs {
                if key.kind != EntityKind::Face && !carried.contains(&key) {
                    if key.kind == EntityKind::Edge && !retired.contains(&key.index) {
                        return Err(ambiguous());
                    }
                    claims.events.push((key, EventDraft::Deleted));
                }
            }

            Ok(())
        }

        fn generate_boundaries(
            &self,
            topo: &Topology,
            outputs: &BTreeSet<EntityKey>,
            claims: &mut BoundaryClaims,
        ) -> Result<(), OperationsError> {
            // Remaining entities belong to the two newly built charts. A
            // ruling names its own wall, a section and the foot connectors
            // depend on both. Give new vertices their own claims as well.
            let known = claims.claimed_targets();
            let mut generated: BTreeMap<EntityKey, BTreeSet<EntityKey>> = BTreeMap::new();
            let mut add_chart = |face, wall: &ConnectedWall| -> Result<(), OperationsError> {
                let edges = face_edges(topo, face)?
                    .into_iter()
                    .map(|id| EntityKey::edge(id.index()));
                let vertices = face_vertices(topo, face)?
                    .into_iter()
                    .map(|id| EntityKey::vertex(id.index()));
                for key in edges.chain(vertices).filter(|k| !known.contains(k)) {
                    generated
                        .entry(key)
                        .or_default()
                        .extend(wall.faces.iter().map(|id| EntityKey::face(id.index())));
                }
                Ok(())
            };
            for pipe in [TeePipe::Run, TeePipe::Branch] {
                let wall = self.tee.wall(pipe);
                let face = self
                    .face_map
                    .get(wall.faces.first().ok_or_else(ambiguous)?)
                    .ok_or_else(ambiguous)?;
                add_chart(*face, wall)?;
                for &foot in &self.new_feet {
                    add_chart(foot, wall)?;
                }
            }
            for (key, sources) in generated {
                claims.events.push((
                    key,
                    EventDraft::Generated {
                        sources: sources.into_iter().collect(),
                    },
                ));
            }
            let named = claims.claimed_targets();
            if outputs
                .iter()
                .any(|k| k.kind != EntityKind::Face && !named.contains(k))
            {
                return Err(ambiguous());
            }
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests;
