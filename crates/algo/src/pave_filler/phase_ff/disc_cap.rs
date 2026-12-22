//! A planar face bounded by one whole circle and nothing else (a disc cap),
//! read in closed form against a circle lying in its plane, to prove spans
//! of that circle off the cap. For a plane against a sphere, first exclude
//! a disc strictly inside the ball, even if the section has no split points.
//!
//! The split-circle writer keeps a span when its midpoint lies in both
//! faces' boxes. A disc's box holds its corners, so a span from the cap's
//! rim to a split point just past it (the partner wall's seam) reads as on
//! the cap: a sliver arc off both faces. This module decides such spans
//! exactly for a disc cap only. Every other outline (polygonal, composite,
//! holed, mixed) is not read, and the writer keeps its box decision.
//!
//! For a section circle `S(t) = c + r (cos t · u + sin t · v)` and a rim of
//! radius `R` about `o` in the same plane, with `D = c − o`,
//!
//! ```text
//! |S(t) − o|² = K + M cos(t − φ),  K = |D|² + r²,  M = 2 r |D|,
//! φ = atan2(D·v, D·u).
//! ```
//!
//! The distance is greatest at `φ` and least at `φ + π`. Over a span that
//! does not hold `φ + π` it is least at one of the span's ends; over one
//! that does, it is least there, at `|D| − r` in magnitude. Every
//! comparison is made with the rounding of the squared distance allowed for
//! against the decision, so a span is dropped only when it is provably off.

use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::surfaces::{CylindricalSurface, SphericalSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use crate::section_tolerance::SectionTolerance;

/// A sphere can cut the plane through a disc without touching the disc.
/// The section circle may still run through the corners of the disc's box.
/// By convexity the farthest point is on the rim. Maximise the squared
/// distance there directly, without constructing the section near a pole.
fn inside_ball(disc: &Circle3D, sphere: &SphericalSurface, tol: Tolerance) -> bool {
    let origin = Point3::new(0., 0., 0.);
    let scale = (disc.center() - origin).length()
        + (sphere.center() - origin).length()
        + disc.radius()
        + sphere.radius();
    // closed_disc allows the rim to sit up to tol.linear off the plane.
    let band = SectionTolerance::at(tol.linear, scale).band;
    farthest_distance(disc, sphere) + tol.linear + band < sphere.radius()
}

fn farthest_distance(disc: &Circle3D, sphere: &SphericalSurface) -> f64 {
    let d = disc.center() - sphere.center();
    let r = disc.radius();
    let (u, v) = (disc.u_axis(), disc.v_axis());
    let radial = d.dot(u).hypot(d.dot(v));
    // The qualified disc frame is orthonormal up to rounding. Bound
    // |u cos t + v sin t|² using |2 cos t sin t| <= 1.
    let stretch = u.dot(u).max(v.dot(v)) + u.dot(v).abs();
    (d.dot(d) + r * r * stretch + 2.0 * r * radial).sqrt()
}

/// Along each ruling of a finite cylinder, distance from the ball
/// centre is greatest at a boundary. The same holds along a chord of
/// a planar cap. Whole supporting circles bound their arcs too, so a
/// hole in the cap or a subdivision of a rim needs no special case.
fn boundary_inside_ball(
    topo: &Topology,
    tool: &[FaceId],
    sphere: &SphericalSurface,
    tol: Tolerance,
) -> Result<bool, super::AlgoError> {
    for &id in tool {
        let face = topo.face(id)?;
        let lateral = matches!(face.surface(), FaceSurface::Cylinder(_));
        if !lateral && !matches!(face.surface(), FaceSurface::Plane { .. }) {
            return Ok(false);
        }
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let boundary = topo.wire(wire)?;
            if !boundary.is_closed() || boundary.edges().is_empty() {
                return Ok(false);
            }
            for usage in boundary.edges() {
                let edge = topo.edge(usage.edge())?;
                if let EdgeCurve::Circle(circle) = edge.curve() {
                    if !inside_ball(circle, sphere, tol) {
                        return Ok(false);
                    }
                } else if lateral && matches!(edge.curve(), EdgeCurve::Line) {
                    // A straight seam lies in the convex hull of its ends.
                    for end in [edge.start(), edge.end()] {
                        let point = topo.vertex(end)?.point();
                        let origin = Point3::new(0., 0., 0.);
                        let scale = (point - origin).length()
                            + (sphere.center() - origin).length()
                            + sphere.radius();
                        let band = SectionTolerance::at(tol.linear, scale).band;
                        if (point - sphere.center()).length() + tol.linear + band >= sphere.radius()
                        {
                            return Ok(false);
                        }
                    }
                } else {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// For a disc-plane section, apply the same finite-wall test as for
/// its adjacent cylinder. Ownership of both discs is checked below.
fn disc_wall<'a>(
    topo: &'a Topology,
    cap: FaceId,
    tool: &[FaceId],
    tol: Tolerance,
) -> Option<(FaceId, &'a CylindricalSurface)> {
    super::circular_cap_clip::closed_disc(topo, cap, tol)?;
    let rim = topo.wire(topo.face(cap).ok()?.outer_wire()).ok()?.edges()[0].edge();
    tool.iter().find_map(|&id| {
        let face = topo.face(id).ok()?;
        let FaceSurface::Cylinder(cyl) = face.surface() else {
            return None;
        };
        topo.wire(face.outer_wire())
            .ok()?
            .edges()
            .iter()
            .any(|u| u.edge() == rim)
            .then_some((id, cyl))
    })
}

/// Which of the two parallels belong to this face pair. An empty
/// assignment also excludes a disc-plane section at a contacting rim.
/// Decide before filtering either circle. Removing the lower branch
/// alone would offer a crossing upper parallel whole to both hemispheres.
pub(super) fn finite_wall_section(
    topo: &Topology,
    a: (FaceId, &FaceSurface, &[FaceId]),
    b: (FaceId, &FaceSurface, &[FaceId]),
    raw: &[super::RawCurve],
    context: &super::OperationContext,
) -> Result<Option<[bool; 2]>, super::AlgoError> {
    let ((fid, FaceSurface::Sphere(sphere), faces), (other, surface, tool)) =
        (if matches!(a.1, FaceSurface::Sphere(_)) {
            (a, b)
        } else {
            (b, a)
        })
    else {
        return Ok(None);
    };
    if raw.is_empty()
        || raw.len() > 2
        || !matches!(
            surface,
            FaceSurface::Cylinder(_) | FaceSurface::Plane { .. }
        )
    {
        return Ok(None);
    }
    let tol = context.tolerance;
    let mut patches = Vec::new();
    let mut perforated = false;
    let mut equatorial = true;
    for &id in faces {
        let face = topo.face(id)?;
        if let FaceSurface::Sphere(other) = face.surface()
            && other.center() == sphere.center()
            && other.radius().to_bits() == sphere.radius().to_bits()
        {
            patches.push(id);
            perforated |= !face.inner_wires().is_empty();
            equatorial &= remus_topology::sphere_trim::circular_sphere_equator_partition(
                topo,
                other,
                topo.wire(face.outer_wire())?.edges(),
                tol.linear,
            );
        }
    }
    // Prove the entire tool contained before dropping sections of
    // annular or subdivided faces. A single such face may be part
    // of a longer tool which still cuts the pocket.
    if boundary_inside_ball(topo, tool, sphere, tol)? {
        // Keep the intact ball's ordinary cavity construction. Its
        // shell classifier can need the disc-plane subdivisions.
        return Ok((patches.len() != faces.len()).then_some([false; 2]));
    }
    if matches!(surface, FaceSurface::Plane { .. })
        && let Some(disc) = super::circular_cap_clip::closed_disc(topo, other, tol)
        && inside_ball(&disc, sphere, tol)
    {
        return Ok(Some([false; 2]));
    }
    let (wall, cyl, parallels) = if let (FaceSurface::Cylinder(cyl), [a, b]) = (surface, raw) {
        let (EdgeCurve::Circle(a), EdgeCurve::Circle(b)) = (&a.curve, &b.curve) else {
            return Ok(None);
        };
        (other, cyl, Some([a, b]))
    } else if let (FaceSurface::Plane { .. }, [section]) = (surface, raw)
        && matches!(section.curve, EdgeCurve::Circle(_))
        && let Some((wall, cyl)) = disc_wall(topo, other, tool, tol)
    {
        (wall, cyl, None)
    } else {
        return Ok(None);
    };
    let Some(limits) = super::circular_cap_clip::cylinder_limits(topo, wall, cyl, tol) else {
        return Ok(None);
    };
    let caps =
        super::circular_cap_clip::owned_caps_in(topo, || tool.iter().copied(), wall, context)?;
    let mut opening = None;
    if patches.len() != faces.len() {
        // An annular end can itself hold a section inside the pocket
        // opening. The full-disc exclusion does not cover that section.
        let Some(ids) = &caps else { return Ok(None) };
        if wall == other || ids.contains(&other) {
            match drill_contact(topo, &patches, sphere, cyl, ids, limits, tol)? {
                Contact::Clear => return Ok(Some([false; 2])),
                Contact::Opening(direction) => {
                    if wall != other {
                        return Ok(Some([false; 2]));
                    }
                    opening = Some(direction);
                }
                Contact::Ordinary => {}
            }
        }
    }
    let Some(pair) = parallels else {
        return Ok(None);
    };
    let index = match pair.map(|c| {
        past_cylinder_rim(c, sphere, cyl, limits, tol)
            || opening.is_some_and(|direction| (c.center() - sphere.center()).dot(direction) > 0.0)
    }) {
        [true, false] => 1,
        [false, true] => 0,
        [true, true] => return Ok(Some([false; 2])),
        [false, false] => return Ok(None),
    };
    let live = pair[index];
    let Some(reach) = interior_reach(sphere, cyl, limits, live, tol) else {
        return Ok(None);
    };
    let owner = match zone_owner(
        topo,
        &patches,
        live.center(),
        cyl.axis(),
        reach,
        live.evaluate(0.0),
    )? {
        Zone::Opening => return Ok(Some([false; 2])),
        Zone::AcrossTrims => return Ok(None),
        Zone::Face(owner) => owner,
    };
    // The periodic splitter can assign a whole unsplit parallel to
    // an equatorial partition. Leave other partitions to ordinary
    // clipping, even if the point query identified just one owner.
    if !equatorial {
        return Ok(None);
    }
    if let Some(caps) = caps {
        if perforated
            && opening.is_none()
            && !caps.iter().any(|&cap| {
                super::circular_cap_clip::closed_disc(topo, cap, tol)
                    .is_some_and(|disc| inside_ball(&disc, sphere, tol))
            })
        {
            return Ok(None);
        }
        let super::ShellWinding::Measured(wall_left) =
            crate::classifier::sphere_patch::shell_winding(topo, &caps)?
        else {
            return Ok(None);
        };
        // The spherical loop follows its parent equator. The periodic
        // splitter fixes the band direction in the cylinder chart,
        // independently of either shell. A right-wound parent would
        // repeat a traversal on the new parallel or on a retained rim.
        if !wall_left
            || super::scoped_sphere_winding(owner) == Some(super::ShellWinding::Measured(false))
        {
            return Err(super::AlgoError::FaceSplitFailed(
                "incompatible boundary traversals in sphere and cylinder split".into(),
            ));
        }
    }
    let mut keep = [false; 2];
    keep[index] = owner == fid;
    Ok(Some(keep))
}

enum Contact {
    Ordinary,
    Clear,
    /// No section at this end. The opposite end extends past the pole.
    Opening(Vec3),
}

/// A closed cylinder can stop inside the ball at both ends, or exit
/// through an opening. The wall and its end planes must agree: a plane
/// section at a coincident rim is not another split of the disc.
fn drill_contact(
    topo: &Topology,
    patches: &[FaceId],
    sphere: &SphericalSurface,
    cyl: &CylindricalSurface,
    caps: &[FaceId],
    (lo, hi): (f64, f64),
    tol: Tolerance,
) -> Result<Contact, super::AlgoError> {
    let axis = cyl.axis();
    let delta = sphere.center() - cyl.origin();
    let centre = delta.dot(axis);
    let r = sphere.radius();
    let origin = Point3::new(0., 0., 0.);
    let scale = (cyl.origin() - origin).length()
        + (sphere.center() - origin).length()
        + r
        + lo.abs()
        + hi.abs();
    let band = SectionTolerance::at(tol.linear, scale).band;
    let rounding = 32.0 * f64::EPSILON * scale;
    // Only a coaxial drill spanning the centre.
    if !(lo + band < centre
        && centre + band < hi
        && cyl.radius() + band < r
        && delta.cross(axis).length() <= rounding
        && rounding < tol.linear)
    {
        return Ok(Contact::Ordinary);
    }
    let far = (hi - centre).max(centre - lo);
    let through = far > r + band;
    if !through && far + band >= r {
        return Ok(Contact::Ordinary);
    }
    for &id in caps {
        let Some(disc) = super::circular_cap_clip::closed_disc(topo, id, tol) else {
            return Ok(Contact::Ordinary);
        };
        // At an end contact the entire rim must lie inside the ball
        // or on its boundary to linear precision. Also bound the
        // cap's radial excess in the section plane: near a pole,
        // small sphere residuals alone do not bound that excess.
        let d = disc.center() - sphere.center();
        let end = d.dot(axis).abs()
            + disc.radius() * axis.dot(disc.u_axis()).hypot(axis.dot(disc.v_axis()));
        if through && end + band >= r {
            continue;
        }
        let reach = (disc.radius() + d.cross(axis).length())
            .max(cyl.radius() + delta.cross(axis).length())
            + rounding;
        let slice = (r * r - (end + rounding).powi(2)).sqrt();
        if !through
            && farthest_distance(&disc, sphere) + rounding <= r + tol.linear
            && reach <= slice + tol.linear
        {
            continue;
        }
        // Potential contact is confined to the spherical zone between
        // the first possible wall intersection and the end plane. Prove
        // that the entire zone lies in an opening, including its rims.
        let direction = axis * d.dot(axis).signum();
        let outer = cyl.radius() + delta.cross(axis).length() + band;
        let start = (r * r - outer * outer).sqrt() - band;
        let inner = (cyl.radius() - delta.cross(axis).length() - band).max(0.0);
        let stop = (end + tol.linear).max((r * r - inner * inner).sqrt()) + band;
        if !(start > 0.0 && start < stop && stop < r) {
            return Ok(Contact::Ordinary);
        }
        let mid = (start + stop) * 0.5;
        let centre = sphere.center() + direction * mid;
        let point = centre + cyl.x_axis() * (r * r - mid * mid).sqrt();
        match zone_owner(
            topo,
            patches,
            centre,
            direction,
            (stop - start) * 0.5,
            point,
        )? {
            Zone::AcrossTrims => return Ok(Contact::Ordinary),
            Zone::Opening if through => return Ok(Contact::Opening(direction)),
            Zone::Opening => {}
            Zone::Face(_) if through => return Ok(Contact::Ordinary),
            Zone::Face(_) => {
                // Wall and end would cut nested rings out of this
                // patch. Independent closed loops cannot assign them.
                return Err(unresolved_wall());
            }
        }
    }
    Ok(if through {
        Contact::Ordinary
    } else {
        Contact::Clear
    })
}

fn unresolved_wall() -> super::AlgoError {
    super::AlgoError::FaceSplitFailed("undecided finite sphere and cylinder section".into())
}

/// Axial extent of a parallel proved wholly inside the wall.
fn interior_reach(
    sphere: &SphericalSurface,
    cyl: &CylindricalSurface,
    (lo, hi): (f64, f64),
    live: &Circle3D,
    tol: Tolerance,
) -> Option<f64> {
    let axis = cyl.axis();
    let origin = Point3::new(0., 0., 0.);
    let scale = (cyl.origin() - origin).length()
        + (sphere.center() - origin).length()
        + sphere.radius()
        + lo.abs()
        + hi.abs();
    let band = SectionTolerance::at(tol.linear, scale).band;
    let spread = |c: &Circle3D| c.radius() * axis.dot(c.u_axis()).hypot(axis.dot(c.v_axis()));
    // For a lateral axis offset d admitted by the coaxial solver,
    // |z_actual² - z²| <= 2rd + d². Divide by a lower bound for
    // |z_actual| + |z|, allowing for axial coordinate rounding.
    let d = (sphere.center() - cyl.origin()).cross(axis).length() + band;
    let z = (live.center() - sphere.center()).dot(axis).abs() - band;
    let shift = d * (2.0 * cyl.radius() + d);
    let reach = spread(live) + tol.linear + band + shift / z;
    let height = (live.center() - cyl.origin()).dot(axis);
    if !(z > 0.0 && shift < z * z && height - reach > lo && height + reach < hi) {
        return None;
    }
    Some(reach)
}

enum Zone {
    Opening,
    Face(FaceId),
    AcrossTrims,
}

/// A connected spherical zone clear of every trim stays on one side
/// of each. Compare entire axial ranges, including the inner wires.
/// One witness then identifies its owner, or proves it in an opening.
fn zone_owner(
    topo: &Topology,
    patches: &[FaceId],
    centre: Point3,
    axis: Vec3,
    reach: f64,
    witness: Point3,
) -> Result<Zone, super::AlgoError> {
    let spread = |c: &Circle3D| c.radius() * axis.dot(c.u_axis()).hypot(axis.dot(c.v_axis()));
    let mut owner = None;
    for &id in patches {
        let face = topo.face(id)?;
        let FaceSurface::Sphere(other) = face.surface() else {
            return Ok(Zone::AcrossTrims);
        };
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let boundary = topo.wire(wire)?;
            if !boundary.is_closed() {
                return Ok(Zone::AcrossTrims);
            }
            for usage in boundary.edges() {
                let EdgeCurve::Circle(c) = topo.edge(usage.edge())?.curve() else {
                    return Ok(Zone::AcrossTrims);
                };
                let separation = (centre - c.center()).dot(axis).abs() - spread(c);
                if !separation.is_finite() || separation <= reach {
                    return Ok(Zone::AcrossTrims);
                }
            }
        }
        let Some(left) = super::sphere_face_left(id) else {
            return Ok(Zone::AcrossTrims);
        };
        let Some(trim) = super::SphereTrim::build(topo, face, other, left)? else {
            return Ok(Zone::AcrossTrims);
        };
        let Some(inside) = trim.contains(witness) else {
            return Ok(Zone::AcrossTrims);
        };
        if inside && owner.replace(id).is_some() {
            return Ok(Zone::AcrossTrims);
        }
    }
    Ok(owner.map_or(Zone::Opening, Zone::Face))
}

/// The coaxial solver returns both circles on the infinite cylinder.
/// If a rim lies strictly inside the ball, the branch beyond it cannot
/// cut the finite wall. Check the entire parallel, since the solver can
/// also return circles for an axis slightly off the sphere centre.
fn past_cylinder_rim(
    section: &Circle3D,
    sphere: &SphericalSurface,
    cyl: &CylindricalSurface,
    (lo, hi): (f64, f64),
    tol: Tolerance,
) -> bool {
    let axis = cyl.axis();
    let height = |p: Point3| (p - cyl.origin()).dot(axis);
    let v = height(section.center());
    let spread = section.radius() * axis.dot(section.u_axis()).hypot(axis.dot(section.v_axis()));
    // Include the full height uncertainty of a qualified rim and the
    // rounding of axial coordinates, even for a distant stored origin.
    let origin = Point3::new(0., 0., 0.);
    let scale = (cyl.origin() - origin).length()
        + (sphere.center() - origin).length()
        + sphere.radius()
        + lo.abs()
        + hi.abs();
    let band = SectionTolerance::at(tol.linear, scale).band;
    let reach = spread + tol.linear + band;
    let centre = height(sphere.center());
    let end = if v + reach < lo && lo + band < centre {
        lo
    } else if v - reach > hi && hi - band > centre {
        hi
    } else {
        return false;
    };
    // cylinder_limits qualifies two full rims and bounds their axial
    // excursion by tol.linear. Use the actual cylinder radius, not the
    // distance inferred from the nominal section circle.
    let Ok(rim) = Circle3D::with_axes(
        cyl.origin() + axis * end,
        axis,
        cyl.radius(),
        cyl.x_axis(),
        cyl.y_axis(),
    ) else {
        return false;
    };
    farthest_distance(&rim, sphere) + tol.linear + band < sphere.radius()
}

/// A disc cap against a section circle in its plane, where the circle
/// crosses the rim transversally or misses the disc by more than the band.
#[derive(Clone, Debug)]
pub(super) struct DiscCap {
    section: Circle3D,
    /// The disc's centre.
    centre: Point3,
    /// `|S(t) − o|² = k + m cos(t − phase)`.
    k: f64,
    m: f64,
    phase: f64,
    /// `(|D| − r)²`, the least squared distance.
    nearest: f64,
    /// The rim's radius less the band, and plus it.
    inner: f64,
    outer: f64,
    /// A bound on the error of every squared distance read here, from the
    /// sinusoid or from an evaluated point, against the section and the
    /// disc's projection into its plane.
    error: f64,
    /// A bound on the error of `phase`, and of reducing a span's ends
    /// against it, per unit of their magnitude.
    turn: f64,
}

impl DiscCap {
    /// Read `face` against `section`: `None` unless the face has no holes
    /// and its outer loop is one edge, a whole circle, lying in the
    /// section's plane, and the section neither runs concentric with the rim
    /// nor comes within the band of tangency to it (inside or out), and the
    /// rounding of its squared distances is well under the band's margin.
    /// `None` means "not decided here": the caller keeps its own decision.
    pub(super) fn read(
        topo: &Topology,
        face: FaceId,
        section: &Circle3D,
        tol: Tolerance,
    ) -> Option<Self> {
        let face = topo.face(face).ok()?;
        if !face.inner_wires().is_empty() {
            return None;
        }
        let [oriented] = topo.wire(face.outer_wire()).ok()?.edges() else {
            return None;
        };
        let edge = topo.edge(oriented.edge()).ok()?;
        let EdgeCurve::Circle(rim) = edge.curve() else {
            return None;
        };
        if !edge.is_closed()
            || edge
                .trim()
                .is_some_and(|(a, b)| (b - a).abs() < TAU - tol.angular)
        {
            return None;
        }
        let r = section.radius();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let coord = (section.center() - origin).length() + r;
        let band = SectionTolerance::at(tol.linear, coord).band;
        // The rim lies in the section's plane: parallel normals, and its
        // centre on the plane. What is left of either is allowed for below.
        let normal = section.normal();
        let tilt = normal.cross(rim.normal()).length();
        let lift = normal.dot(rim.center() - section.center()).abs();
        if !(tilt <= tol.angular && lift <= band) {
            return None;
        }
        let rim_radius = rim.radius();
        let (inner, outer) = (rim_radius - band, rim_radius + band);
        let d = section.center() - rim.center();
        let (du, dv) = (d.dot(section.u_axis()), d.dot(section.v_axis()));
        let apart = du.hypot(dv);
        // Concentric, or within the band of it: the distance is constant to
        // within the band and no span is told from another. A rim within
        // the band of its centre bounds no disc to read.
        if !(apart.is_finite() && apart > band && inner > 0.0) {
            return None;
        }
        let (nearest, farthest) = ((apart - r).abs(), apart + r);
        // Within the band of tangency to the rim (either side), the two
        // crossings cannot be told from one touch. (A decline only; the
        // decisions below carry their own allowance.)
        if !((nearest - rim_radius).abs() > band && (farthest - rim_radius).abs() > band) {
            return None;
        }
        let (k, m) = (apart.mul_add(apart, r * r), 2.0 * r * apart);
        // Every squared distance read here is off the true one by at most:
        // - ulps of `k + m` from the sinusoid (its terms, the cosine, the
        //   reduction of its argument; `t` stays within a few turns);
        // - `(apart + r)` times ulps of the coordinates, from the centres'
        //   offset and from evaluating a point;
        // - the disc's centre off the section's plane (`lift²`, in the
        //   evaluated point) and its rim tilted out of it (`(R · tilt)²`).
        let extent = (section.center() - origin).length() + (rim.center() - origin).length();
        let error = 64.0 * f64::EPSILON * (k + m + (apart + r) * (extent + r))
            + lift * lift
            + (rim_radius * tilt) * (rim_radius * tilt);
        // Unless that is well under the band's own margin in squared
        // distance, `R² − (R − band)²`, nothing can be decided: a section
        // circle vastly larger than the disc, or far from the origin against
        // a small one, keeps the writer's own decision.
        let margin = band * (2.0 * rim_radius - band);
        if !(error.is_finite() && error <= 0.25 * margin) {
            return None;
        }
        Some(Self {
            section: section.clone(),
            centre: rim.center(),
            k,
            m,
            phase: dv.atan2(du),
            nearest: (apart - r) * (apart - r),
            inner,
            outer,
            error,
            turn: 64.0 * f64::EPSILON * (1.0 + extent / apart),
        })
    }

    /// The squared distance from the disc centre to the section at `t`,
    /// read from the sinusoid and from the evaluated point: the smaller.
    fn squared(&self, t: f64) -> f64 {
        let point = self.section.evaluate(t) - self.centre;
        self.m
            .mul_add((t - self.phase).cos(), self.k)
            .min(point.dot(point))
    }

    /// Whether the span `(t0, t1)` of the section (its parameters, at most
    /// a turn apart) is proved off the disc: the section is farther than
    /// `R − band` from the disc's centre everywhere on it, and farther than
    /// `R + band` at its middle, each by more than the rounding bound.
    ///
    /// - The least distance over the span is at an end, or at the section's
    ///   nearest point `phase + π` when the span holds it. Whether it does is
    ///   read with the rounding of `phase` and of the ends allowed for, and
    ///   in doubt the nearest point counts. No arc end is computed, so no
    ///   `acos` is read near its edge.
    /// - An end on the rim (a split at a crossing) is at distance `R`, a
    ///   margin of `R² − (R − band)²` (four times the rounding bound or
    ///   more) clear of the floor: it ends the span there.
    /// - A span reaching into the disc deeper than the band is never proved
    ///   off, whichever split points bound it.
    /// - The middle's clearance keeps a span lying within the band of the
    ///   rim throughout (a hair beside a crossing); both its readings must
    ///   clear `(R + band)²` by the bound.
    pub(super) fn span_off(&self, (t0, t1): (f64, f64)) -> bool {
        let length = t1 - t0;
        // The writer validates its spans as at most a turn; a whole turn
        // may round a hair past `τ`.
        if !(length > 0.0 && length.is_finite()) {
            return false;
        }
        let slack = self.turn * (1.0 + t0.abs() + t1.abs());
        let nearest_at = self.phase + PI;
        let holds_nearest = length + 2.0 * slack >= TAU
            || (nearest_at - (t0 - slack)).rem_euclid(TAU) <= length + 2.0 * slack;
        let mut least = self.squared(t0).min(self.squared(t1));
        if holds_nearest {
            least = least.min(self.nearest);
        }
        // The sinusoid's argument rounds with the ends' magnitude too.
        let error = (4.0 * f64::EPSILON * self.m).mul_add(t0.abs() + t1.abs(), self.error);
        let floor = self.inner.mul_add(self.inner, error);
        let ceiling = self.outer.mul_add(self.outer, error);
        least > floor && self.squared(0.5 * (t0 + t1)) > ceiling
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use std::f64::consts::TAU;

    use remus_math::curves::Circle3D;
    use remus_math::tolerance::Tolerance;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::super::plane_hole_tests::{circle_wire, plane_at, polygon_wire, vertex};
    use super::DiscCap;

    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// A circle of radius `r` about `(x, y)` in the plane `z = 0`.
    fn circle((x, y): (f64, f64), r: f64) -> Circle3D {
        Circle3D::new(Point3::new(x, y, 0.0), Z, r).unwrap()
    }

    /// The parameter of `section` at `degrees` about its own centre.
    fn at(section: &Circle3D, degrees: f64) -> f64 {
        let (s, c) = degrees.to_radians().sin_cos();
        let p = section.center() + Vec3::new(c, s, 0.0) * section.radius();
        section.project(p)
    }

    /// The span of `section` from `from` to `to` degrees, counterclockwise.
    fn span(section: &Circle3D, from: f64, to: f64) -> (f64, f64) {
        let t0 = at(section, from);
        let mut t1 = t0 + (at(section, to) - t0).rem_euclid(TAU);
        if to - from >= 360.0 {
            t1 += TAU;
        }
        (t0, t1)
    }

    /// A ⌀16 disc cap about the origin, its rim run either way.
    fn cap(topo: &mut Topology, forward: bool) -> remus_topology::face::FaceId {
        let wire = circle_wire(topo, &circle((0.0, 0.0), 8.0), forward);
        topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)))
    }

    #[test]
    fn disc_must_clear_the_sphere_even_at_its_farthest_point() {
        use remus_math::surfaces::SphericalSurface;

        let tol = Tolerance::new();
        // With the sphere centre four above the plane, its section has
        // radius three. The farthest rim point lies along the offset.
        for x in [0.0, 1e6] {
            let sphere = SphericalSurface::new(Point3::new(x, 0.0, 4.0), 5.0).unwrap();
            for (radius, inside) in [
                (1.99, true),
                (2.0 - tol.linear, false),
                (2.0, false),
                (2.0 + tol.linear, false),
                (2.5, false),
            ] {
                let rim = circle((x + 0.6, 0.8), radius);
                assert_eq!(super::inside_ball(&rim, &sphere, tol), inside);
            }
            // The section fits entirely inside the disc.
            assert!(!super::inside_ball(&circle((x, 0.0), 4.0), &sphere, tol));
        }
    }

    #[test]
    fn a_sphere_section_must_clear_the_finite_wall_and_the_whole_rim() {
        use remus_math::surfaces::{CylindricalSurface, SphericalSurface};

        // Radius three meets a radius-five ball at heights ±4. A
        // slight axis offset can bring a real branch back onto a rim
        // even when the nominal circle alone appears clear.
        let origin = Point3::new(0., 0., 0.);
        let cyl = CylindricalSurface::new(origin, Z, 3.).unwrap();
        let tol = Tolerance::new();
        for sign in [-1., 1.] {
            let section = Circle3D::new(Point3::new(0., 0., sign * 4.), Z, 3.).unwrap();
            let misses = |gap: f64, offset| {
                let ball = SphericalSurface::new(Point3::new(offset, 0., 0.), 5.).unwrap();
                let end = 4. - gap;
                super::past_cylinder_rim(&section, &ball, &cyl, (-end, end), tol)
            };
            assert!(misses(3e-7, 0.));
            assert!(!misses(3e-7, 1e-7));
            assert!(!misses(0., 0.));
            assert!(!misses(tol.linear, 0.));
            assert!(!misses(-1e-6, 0.));
        }

        // Near the equator the same offset brings part of the actual
        // branch onto the wall despite an apparent axial clearance.
        let radius = 24_f64.sqrt();
        let cyl = CylindricalSurface::new(origin, Z, radius).unwrap();
        let section = Circle3D::new(Point3::new(0., 0., 1.), Z, radius).unwrap();
        let ball = SphericalSurface::new(Point3::new(1e-7, 0., 0.), 5.).unwrap();
        let end = 1. - 3e-7;
        assert!((radius + 1e-7).hypot(end) > 5.);
        assert!(!super::past_cylinder_rim(
            &section,
            &ball,
            &cyl,
            (-end, end),
            tol
        ));
    }

    /// A ⌀6 hole centred on the ⌀16 cap's rim. It crosses the rim at
    /// `±acos(3/16)` about its own centre; its seam side, past `90°`, lies
    /// off the disc though inside its box. The spans between those
    /// crossings and the seam are off the cap, the one through the cap's
    /// inside is not, nor is any span holding a crossing inside it or
    /// reaching past one deeper than the band.
    #[test]
    fn a_sliver_past_the_rim_is_proved_off_the_disc() {
        let tol = Tolerance::new();
        let hole = circle((-8.0, 0.0), 3.0);
        let crossing = 0.1875_f64.acos().to_degrees();
        for forward in [true, false] {
            let mut topo = Topology::new();
            let face = cap(&mut topo, forward);
            let disc = DiscCap::read(&topo, face, &hole, tol).expect("a disc cap");
            let case = format!("forward {forward}");
            for (from, to, off) in [
                (crossing, 90.0, true),
                (90.0, 360.0 - crossing, true),
                (crossing, 360.0 - crossing, true),
                (-crossing, crossing, false),
                (90.0, 420.0, false),
                (0.0, 90.0, false),
                // Past the crossing into the disc by about 1e-5: deeper
                // than the band.
                (crossing - 2e-4, 90.0, false),
                (90.0, 360.0 - crossing + 2e-4, false),
            ] {
                assert_eq!(
                    disc.span_off(span(&hole, from, to)),
                    off,
                    "{case}: span {from}° .. {to}°"
                );
            }
        }
    }

    /// A circle wholly past the disc by more than the band is off it
    /// everywhere; one wholly inside is off it nowhere.
    #[test]
    fn a_circle_clear_of_the_rim_is_decided_whole() {
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let face = cap(&mut topo, true);
        let past = circle((12.0, 0.0), 3.0);
        let disc = DiscCap::read(&topo, face, &past, tol).expect("clear of the disc");
        for (from, to) in [(0.0, 90.0), (10.0, 370.0), (200.0, 300.0)] {
            assert!(disc.span_off(span(&past, from, to)), "{from}..{to}");
        }
        let within = circle((1.0, 0.0), 3.0);
        let disc = DiscCap::read(&topo, face, &within, tol).expect("inside the disc");
        for (from, to) in [(0.0, 90.0), (10.0, 370.0), (200.0, 300.0)] {
            assert!(!disc.span_off(span(&within, from, to)), "{from}..{to}");
        }
    }

    /// Nothing is read within the band of tangency to the rim, outside or
    /// inside, nor concentric with it: those spans keep the writer's own
    /// decision.
    #[test]
    fn a_near_tangent_or_concentric_circle_is_not_read() {
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let face = cap(&mut topo, true);
        for (centre, r) in [
            ((-11.0 + 5e-8, 0.0), 3.0),
            ((-11.0 - 5e-8, 0.0), 3.0),
            ((-5.0 - 5e-8, 0.0), 3.0),
            ((-5.0 + 5e-8, 0.0), 3.0),
            ((0.0, 0.0), 3.0),
            ((5e-8, 0.0), 9.0),
        ] {
            assert!(
                DiscCap::read(&topo, face, &circle(centre, r), tol).is_none(),
                "{centre:?} r {r}"
            );
        }
        // Just past the band either way, the crossings are read.
        assert!(DiscCap::read(&topo, face, &circle((-11.0 + 1e-6, 0.0), 3.0), tol).is_some());
    }

    /// A section circle a billion times the disc's size, centred
    /// `1e9 + 0.125` from the disc's centre: the span `π ± 4.84e-10` runs
    /// through the disc, its middle 0.125 from the centre of a disc of
    /// radius 0.5, yet `k + m cos` cancels its two `4e18` terms there to
    /// nothing like that accuracy. The disc either declines to read such a
    /// circle or keeps the span; it never drops it.
    #[test]
    fn a_span_through_the_disc_is_never_dropped_by_cancellation() {
        let tol = Tolerance::new();
        let mut topo = Topology::new();
        let wire = circle_wire(&mut topo, &circle((0.0, 0.0), 0.5), true);
        let face = topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)));
        let huge = Circle3D::new_with_ref(
            Point3::new(1e9 + 0.125, 0.0, 0.0),
            Z,
            1e9,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let half = 4.841_229_18e-10;
        let through = (std::f64::consts::PI - half, std::f64::consts::PI + half);
        let middle = huge.evaluate(std::f64::consts::PI) - Point3::new(0.0, 0.0, 0.0);
        assert!(middle.length() < 0.25, "the span's middle is in the disc");
        let disc = DiscCap::read(&topo, face, &huge, tol);
        assert!(
            disc.as_ref().is_none_or(|disc| !disc.span_off(through)),
            "a span through the disc dropped: {disc:?}"
        );
    }

    /// A section circle about `(x, 0, 0)` of radius `r`, its parameter zero
    /// along `+x`, against the ⌀16 cap.
    fn against_cap(x: f64, r: f64) -> (Topology, remus_topology::face::FaceId, Circle3D) {
        let mut topo = Topology::new();
        let face = cap(&mut topo, true);
        let section =
            Circle3D::new_with_ref(Point3::new(x, 0.0, 0.0), Z, r, Vec3::new(1.0, 0.0, 0.0))
                .unwrap();
        (topo, face, section)
    }

    /// A long, nearly straight section, radius 3700 about `(−3703.26, 0)`,
    /// enters the ⌀16 cap. The span ending a hair past where it lies
    /// `R − band` from the centre reaches 8.93e-11 inside that, where the
    /// rounded arc end `φ ± acos(…)` put it on the arc. Its least distance,
    /// read at its ends with the rounding allowed for, does not clear the
    /// floor, and it is kept.
    #[test]
    fn a_span_past_the_floor_by_less_than_rounding_is_kept() {
        let tol = Tolerance::new();
        let (topo, face, section) = against_cap(-3703.26, 3700.0);
        let span = (0.001_973_628_763_536, 0.002_000_655_790_553_164);
        let inside = section.evaluate(0.001_973_628_763_546) - Point3::new(0.0, 0.0, 0.0);
        assert!(inside.length() < 8.0 - 1e-7, "{}", inside.length());
        let disc = DiscCap::read(&topo, face, &section, tol);
        assert!(
            disc.as_ref().is_none_or(|disc| !disc.span_off(span)),
            "a span reaching inside the floor dropped: {disc:?}"
        );
    }

    /// The same arc-end rounding on a section the cap does read: radius
    /// 1115.67… about `(−1120.92…, 0)`, whose span starts about 8.93e-12
    /// inside `R − band`. The rounded `φ ± acos(…)` test dropped it; the
    /// floor read at the span's ends keeps it.
    #[test]
    fn a_read_span_past_the_floor_by_less_than_rounding_is_kept() {
        let tol = Tolerance::new();
        let (topo, face, section) = against_cap(-1_120.920_407_021_449_4, 1_115.673_726_214_499_8);
        let span = (0.005_400_405_170_253_198, 0.005_500_405_170_253_199);
        let start = section.evaluate(span.0) - Point3::new(0.0, 0.0, 0.0);
        assert!(start.length() < 8.0 - 1e-7, "{}", start.length());
        let disc = DiscCap::read(&topo, face, &section, tol).expect("read");
        assert!(
            !disc.span_off(span),
            "a read span reaching inside the floor dropped: {disc:?}"
        );
    }

    /// A ⌀6 section about `(−10, 0)` against the ⌀16 cap, read: a span
    /// starting a hair inside the floor `R − band` (less than the rounding
    /// bound in squared distance) is kept, and one starting 1e-6 outside it
    /// is dropped.
    #[test]
    fn the_floor_is_read_with_its_rounding_allowed_for() {
        let tol = Tolerance::new();
        let (topo, face, section) = against_cap(-10.0, 3.0);
        let disc = DiscCap::read(&topo, face, &section, tol).expect("read");
        // |S(t)|² = 109 − 60 cos t.
        let floor = 8.0 - 1e-7;
        let at_floor = ((109.0 - floor * floor) / 60.0_f64).acos();
        let depth = |t: f64| (section.evaluate(t) - Point3::new(0.0, 0.0, 0.0)).length();
        assert!(depth(at_floor - 1e-14) < floor + 1e-12);
        assert!(!disc.span_off((at_floor - 1e-14, std::f64::consts::PI)));
        assert!(!disc.span_off((at_floor, std::f64::consts::PI)));
        assert!(disc.span_off((at_floor + 1e-6, std::f64::consts::PI)));
    }

    /// A ⌀6 section about `(−10.999999867, 0)`, its nearest point
    /// `1.33e-7` inside the ⌀16 cap's rim: the span about `t = 3.36e-4` has
    /// its middle within rounding of `R + band`, read just over it both
    /// ways. It is kept.
    #[test]
    fn a_middle_within_rounding_of_the_band_is_kept() {
        let tol = Tolerance::new();
        let (topo, face, section) = against_cap(-10.999_999_867, 3.0);
        let span = (0.000_332_776_319_920_366_04, 0.000_339_442_986_587_032_7);
        let disc = DiscCap::read(&topo, face, &section, tol);
        assert!(
            disc.as_ref().is_none_or(|disc| !disc.span_off(span)),
            "a span within rounding of the band dropped: {disc:?}"
        );
    }

    /// Only a disc is read: a polygon, a disc with a hole, a rim of two
    /// arcs, a circle in another plane, and an arc that is not a whole
    /// turn all keep the writer's own decision.
    #[test]
    fn only_a_whole_disc_in_the_plane_is_read() {
        let tol = Tolerance::new();
        let hole = circle((-8.0, 0.0), 3.0);
        let mut topo = Topology::new();
        let square = polygon_wire(
            &mut topo,
            &[(-8.0, -8.0), (8.0, -8.0), (8.0, 8.0), (-8.0, 8.0)],
            0.0,
        );
        let face = topo.add_face(Face::new(square, Vec::new(), plane_at(0.0)));
        assert!(DiscCap::read(&topo, face, &hole, tol).is_none(), "a square");

        let outer = circle_wire(&mut topo, &circle((0.0, 0.0), 8.0), true);
        let inner = circle_wire(&mut topo, &circle((0.0, 0.0), 1.0), false);
        let face = topo.add_face(Face::new(outer, vec![inner], plane_at(0.0)));
        assert!(
            DiscCap::read(&topo, face, &hole, tol).is_none(),
            "a holed disc"
        );

        let rim = circle((0.0, 0.0), 8.0);
        let (a, b) = (
            vertex(&mut topo, rim.evaluate(0.0)),
            vertex(&mut topo, rim.evaluate(3.0)),
        );
        let mut halves = Vec::new();
        for (from, to, range) in [(a, b, (0.0, 3.0)), (b, a, (3.0, TAU))] {
            let mut edge = Edge::new(from, to, EdgeCurve::Circle(rim.clone()));
            edge.set_trim(Some(range));
            halves.push(OrientedEdge::new(topo.add_edge(edge), true));
        }
        let wire = topo.add_wire(Wire::new(halves, true).unwrap());
        let face = topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)));
        assert!(DiscCap::read(&topo, face, &hole, tol).is_none(), "two arcs");

        let face = cap(&mut topo, true);
        let lifted = Circle3D::new(Point3::new(-8.0, 0.0, 1.0), Z, 3.0).unwrap();
        assert!(
            DiscCap::read(&topo, face, &lifted, tol).is_none(),
            "another plane"
        );

        let v = vertex(&mut topo, rim.evaluate(0.0));
        let mut edge = Edge::new(v, v, EdgeCurve::Circle(rim));
        edge.set_trim(Some((0.0, 3.0)));
        let edge = topo.add_edge(edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let face = topo.add_face(Face::new(wire, Vec::new(), plane_at(0.0)));
        assert!(
            DiscCap::read(&topo, face, &hole, tol).is_none(),
            "a part turn"
        );
    }
}
