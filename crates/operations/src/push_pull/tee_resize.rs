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
//! The resize is taken only when every curve of the result has an exact
//! carrier the topology stores and the branch's end at the run is known.
//! Two perpendicular cylinders of one radius cross in two ellipses
//! (Steinmetz), which edges store exactly; unequal radii cross in a quartic
//! that no edge carrier holds yet, so those resizes are declined. The
//! branch's end is known when the source represents it ([`BranchFoot::Plane`]
//! or [`BranchFoot::Junctions`], both on the plane through the run's axis); a
//! buried end is anywhere the run hides it, and a result that would uncover
//! some such end is ambiguous.
//!
//! Everything inside the exterior must be the tee's bore, recognized as a
//! pipe tee of its own on the same axes, its caps on the exterior's caps and
//! its radii below the new exterior's by more than the linear tolerance.
//! Anything else is declined.
//!
//! Not yet called by `resize_cylindrical_face`: wiring it in adds about
//! 21.6 kB gzip to the browser kernel, past its size headroom, and every
//! exterior resize of the #2456 fixtures needs the unequal-radius carrier.
//! A declined resize returns `None`, so the caller's other routes keep their
//! answers.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, SQRT_2, TAU};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::Concavity;
use super::connected_wall::{BranchFoot, PipeTee, TeePipe, pipe_tee};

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
        _ => None,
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

    // What lies inside the exterior: its caps' holes reach no farther than
    // the new walls, and the faces are the bore's.
    let limit = radii.0.min(radii.1) - tol.linear;
    for (face, axis) in [(low.0, run_axis), (high.0, run_axis), (top.0, branch_axis)] {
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
            limit,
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
/// exterior's `caps`, every radius below `limit`.
fn bore_is_inside(
    topo: &Topology,
    solid: SolidId,
    tee: &PipeTee,
    interior: &BTreeSet<FaceId>,
    caps: [FaceId; 3],
    limit: f64,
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
        || bore.run.cylinder.radius() >= limit
        || bore.branch.cylinder.radius() >= limit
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

/// The edge and vertex handles of a rebuilt exterior of equal radii.
struct EqualExterior {
    run_face: FaceId,
    branch_face: FaceId,
    /// The run's cap circles, lower first.
    run_circles: [EdgeId; 2],
    top_circle: EdgeId,
}

/// Build the exterior walls of a tee of radius `radius` on both pipes: the
/// run's wall on `run_axis` between `levels` and the branch's on
/// `branch_axis` up to `top`, crossing in the two Steinmetz half-ellipses.
///
/// The run's wall is one face whose outer wire is its two cap circles and a
/// seam ruling opposite the branch, with the ellipses as its one hole; the
/// branch's wall is one face whose outer wire runs round the ellipses (one
/// split at its apex), up a seam ruling from that apex, round the top circle
/// and back down. Both carriers are framed so their seams lie at `u = 0`.
#[allow(clippy::too_many_lines, clippy::many_single_char_names)]
fn build_equal_exterior(
    topo: &mut Topology,
    centre: Point3,
    run_axis: Vec3,
    branch_axis: Vec3,
    radius: f64,
    levels: [f64; 2],
    top: f64,
) -> Result<EqualExterior, crate::OperationsError> {
    let tol = Tolerance::new();
    let (a, b, r) = (run_axis, branch_axis, radius);
    let w = a.cross(b);
    let vertex =
        |topo: &mut Topology, point: Point3| topo.add_vertex(Vertex::new(point, tol.linear));

    // Junctions across both axes, the upper ellipse's apex, the run's seam
    // feet opposite the branch and the branch's seam top above the apex.
    let minus = vertex(topo, centre - w * r);
    let plus = vertex(topo, centre + w * r);
    let apex = vertex(topo, centre + (a + b) * r);
    let run_seam: Vec<_> = levels
        .iter()
        .map(|&level| vertex(topo, centre + a * level - b * r))
        .collect();
    let top_seam = vertex(topo, centre + b * top + a * r);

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
    let trimmed = |topo: &mut Topology, from, to, curve: EdgeCurve, trim: (f64, f64)| {
        let mut edge = Edge::new(from, to, curve);
        edge.set_trim(Some(trim));
        topo.add_edge(edge)
    };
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

    // Full circles starting at their seam vertex.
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
    let top_circle = Circle3D::new_with_ref(centre + b * top, b, r, a)?;
    let top_circle = trimmed(
        topo,
        top_seam,
        top_seam,
        EdgeCurve::Circle(top_circle),
        (0.0, TAU),
    );
    let run_ruling = topo.add_edge(Edge::new(run_seam[0], run_seam[1], EdgeCurve::Line));
    let branch_ruling = topo.add_edge(Edge::new(apex, top_seam, EdgeCurve::Line));

    let wire = |topo: &mut Topology, uses: &[(EdgeId, bool)]| {
        Wire::new(
            uses.iter()
                .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
                .collect(),
            true,
        )
        .map(|wire| topo.add_wire(wire))
    };
    // Run: `u` from the seam at `−b` round `a`, so the outer wire runs the
    // lower circle forward and the hole runs clockwise in `(u, v)`.
    let run_outer = wire(
        topo,
        &[
            (run_circles[0], true),
            (run_ruling, true),
            (run_circles[1], false),
            (run_ruling, false),
        ],
    )?;
    let run_hole = wire(
        topo,
        &[(upper_low, true), (upper_high, true), (lower, false)],
    )?;
    let run_carrier = CylindricalSurface::with_ref_dir(centre, a, r, -b)?;
    let run_face = topo.add_face(Face::new(
        run_outer,
        vec![run_hole],
        FaceSurface::Cylinder(run_carrier),
    ));
    // Branch: `u` from the seam at `a` round `b`, so the foot runs from the
    // apex through `minus` and `plus` back to the apex.
    let branch_outer = wire(
        topo,
        &[
            (upper_low, false),
            (lower, true),
            (upper_high, false),
            (branch_ruling, true),
            (top_circle, false),
            (branch_ruling, false),
        ],
    )?;
    let branch_carrier = CylindricalSurface::with_ref_dir(centre, b, r, a)?;
    let branch_face = topo.add_face(Face::new(
        branch_outer,
        Vec::new(),
        FaceSurface::Cylinder(branch_carrier),
    ));
    Ok(EqualExterior {
        run_face,
        branch_face,
        run_circles: [run_circles[0], run_circles[1]],
        top_circle,
    })
}

/// Resize the exterior wall of the pipe tee `face` belongs to (see the module
/// documentation), or `None` when the resize is declined. The source is left
/// as it is; the result is a new solid.
///
/// # Errors
///
/// Returns an error when the topology cannot be read or written, or when the
/// rebuilt solid fails its postconditions (validation, a closed shell, the
/// volume the radii and the source's volume call for).
pub(super) fn resize_tee_exterior(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let tol = Tolerance::new();
    let Some(tee) = pipe_tee(topo, solid, face)? else {
        return Ok(None);
    };
    if tee.concavity != Concavity::Boss {
        return Ok(None);
    }
    let source = (tee.run.cylinder.radius(), tee.branch.cylinder.radius());
    let target = match tee.selected {
        TeePipe::Run => (new_radius, source.1),
        TeePipe::Branch => (source.0, new_radius),
    };
    // The branch's end must be known wherever the result needs it: anywhere
    // when the source represents it, else only where every end the source's
    // run could hide stays hidden (`run² − branch²` does not drop).
    let known = match tee.foot {
        BranchFoot::Plane(_) | BranchFoot::Junctions => true,
        BranchFoot::Buried => {
            target.0.mul_add(target.0, -target.1 * target.1)
                >= source.0.mul_add(source.0, -source.1 * source.1)
        }
    };
    // Only equal radii cross in curves an edge stores exactly; the other
    // wall's radius is taken bit for bit so both carriers share them.
    let other = match tee.selected {
        TeePipe::Run => source.1,
        TeePipe::Branch => source.0,
    };
    if !known || (new_radius - other).abs() > tol.linear {
        return Ok(None);
    }
    let radius = other;
    let Ok(run_axis) = tee.run.cylinder.axis().normalize() else {
        return Ok(None);
    };
    // The branch's axis squared to the run's: R3a held them square within
    // the tolerance over both walls' spans.
    let Ok(branch_axis) =
        (tee.branch_direction - run_axis * tee.branch_direction.dot(run_axis)).normalize()
    else {
        return Ok(None);
    };
    let reach = (source.0.max(radius), source.1.max(radius));
    let axes = (run_axis, branch_axis);
    let Some(faces) = tee_faces(topo, solid, &tee, axes, (radius, radius), reach, tol)? else {
        return Ok(None);
    };

    let levels = [faces.run_caps[0].1, faces.run_caps[1].1];
    let expected = super::oracle_volume(topo, solid)?.map(|before| {
        let span = levels[1] - levels[0];
        before + exterior_volume((radius, radius), span, faces.top.1)
            - exterior_volume(source, span, faces.top.1)
    });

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
    let walls = build_equal_exterior(
        topo,
        tee.centre,
        run_axis,
        branch_axis,
        radius,
        levels,
        faces.top.1,
    )?;
    // The caps keep their holes; their outer wires become the new circles,
    // run the other way from the walls'.
    for (cap, circle, forward) in [
        (faces.run_caps[0].0, walls.run_circles[0], false),
        (faces.run_caps[1].0, walls.run_circles[1], true),
        (faces.top.0, walls.top_circle, true),
    ] {
        let cap = map(cap)?;
        let outer = topo.add_wire(Wire::new(vec![OrientedEdge::new(circle, forward)], true)?);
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
    let shell = topo.add_shell(Shell::new(kept)?);
    topo.solid_mut(copied.solid)?.set_outer_shell(shell);

    super::validate_moved_solid(topo, &[face], copied.solid)?;
    super::ensure_closed_shell(topo, copied.solid, "pipe-tee exterior resize")?;
    super::ensure_volume(topo, copied.solid, expected, "pipe-tee exterior resize")?;
    Ok(Some(copied.solid))
}

#[cfg(test)]
mod tests;
