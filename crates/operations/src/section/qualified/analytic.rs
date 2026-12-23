//! Intersections of analytic carriers with qualified trims.

pub(super) mod half_torus;
mod sphere_trim;

use remus_geometry::convert::circle_to_nurbs;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_topology::edge::EdgeId;
use remus_topology::sphere_trim::circular_sphere_equator_partition;
use remus_topology::wire::{OrientedEdge, WireId};

use super::{
    BOTH, Circle3D, CompactSort, Conic, Cut, EdgeCurve, Ellipse3D, Face, FaceId, FaceSurface,
    HashMap, Limits, LoopOutline, OutlineArc, Point3, Result, Span, TAU, Tolerance, Topology, Vec3,
    curved, cylinder, dot_normal_point, side, torus_circles, unsupported,
};

impl Span {
    // The conics built below all turn about the cut normal.
    fn conic(curve: &Conic, from: f64, to: f64) -> Self {
        let (center, u, v, a, b) = match curve {
            Conic::Circle(c) => (c.center(), c.u_axis(), c.v_axis(), c.radius(), c.radius()),
            Conic::Ellipse(e) => (
                e.center(),
                e.u_axis(),
                e.v_axis(),
                e.semi_major(),
                e.semi_minor(),
            ),
        };
        let arc = OutlineArc {
            center,
            major: u * a,
            minor: v * b,
            u: u * (1.0 / a),
            v: v * (1.0 / b),
            from,
            to,
            turn: 1.0,
        };
        let start = arc.at(from);
        let end = if to - from >= TAU { start } else { arc.at(to) };
        Self {
            a: start,
            b: end,
            arc: Some(arc),
        }
    }
}

// A planar neighbour may meet several spherical patches along a single
// rim. Cancel internal seams by edge identity, including equators split
// into many arcs. Only the surviving uses clip the section circle.
struct SphereBoundary<'a> {
    rims: Vec<Rim<'a>>,
    // A wire with both arcs and lines clips only a part of its circle.
    // Membership then comes from the actual spherical face loops.
    partial: bool,
    arcs: Vec<SphereArc<'a>>,
    corners: Vec<(Point3, Vec3, Vec3)>,
    center: Point3,
}

struct SphereArc<'a> {
    rim: usize,
    circle: &'a Circle3D,
    lo: f64,
    hi: f64,
    inward: Vec3,
}

struct Rim<'a> {
    circle: &'a Circle3D,
    inward: Vec3,
}

type SphereUses = std::collections::BTreeMap<EdgeId, Vec<(bool, bool)>>;

fn sphere_uses(topo: &Topology, faces: &[FaceId], sphere: &SphericalSurface) -> Result<SphereUses> {
    let refuse = || unsupported("unqualified sphere boundary");
    let mut uses = SphereUses::new();
    let tol = Tolerance::new();
    for &id in faces {
        remus_topology::validation::validate_face_loops(topo, id)?;
        let face = topo.face(id)?;
        let FaceSurface::Sphere(s) = face.surface() else {
            if !matches!(face.surface(), FaceSurface::Plane { .. }) {
                return Err(refuse());
            }
            continue;
        };
        if s.center() != sphere.center() || s.radius().to_bits() != sphere.radius().to_bits() {
            return Err(refuse());
        }
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            if !wire.is_closed() || wire.edges().is_empty() {
                return Err(refuse());
            }
            for (i, oe) in wire.edges().iter().enumerate() {
                let edge = topo.edge(oe.edge())?;
                let next = wire.edges()[(i + 1) % wire.edges().len()];
                let EdgeCurve::Circle(c) = edge.curve() else {
                    return Err(refuse());
                };
                let (a, b) = crate::authoritative_edge_domain(edge, "sphere section trim")?;
                let delta = c.center() - sphere.center();
                if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?)
                    || !c.radius().is_finite()
                    || !delta.length().is_finite()
                    || !c.normal().length().is_finite()
                    || (b - a).abs() > TAU + tol.angular
                    || (b - a).abs() * c.radius() <= tol.linear
                    || (c.evaluate(a) - topo.vertex(edge.start())?.point()).length() > tol.linear
                    || (c.evaluate(b) - topo.vertex(edge.end())?.point()).length() > tol.linear
                    || delta.cross(c.normal()).length() > tol.linear
                    || (delta.length().hypot(c.radius()) - sphere.radius()).abs() > tol.linear
                {
                    return Err(refuse());
                }
                uses.entry(oe.edge())
                    .or_default()
                    .push((oe.is_forward(), face.is_reversed()));
            }
        }
    }
    Ok(uses)
}

fn sphere_rims<'a>(
    topo: &'a Topology,
    faces: &[FaceId],
    sphere: &SphericalSurface,
) -> Result<SphereBoundary<'a>> {
    let refuse = || unsupported("unqualified sphere boundary");
    let mut uses = sphere_uses(topo, faces, sphere)?;
    let tol = Tolerance::new();
    let mut rims = Vec::new();
    let mut partial = false;
    let mut shell_left = None;
    let mut arcs = Vec::new();
    let mut incoming = std::collections::BTreeMap::new();
    let mut outgoing = HashMap::new();
    for &id in faces {
        let face = topo.face(id)?;
        let FaceSurface::Plane { normal, d } = face.surface() else {
            continue;
        };
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            if !wire.edges().iter().any(|oe| uses.contains_key(&oe.edge())) {
                // In this shell every circular boundary has to be shared
                // with the sphere. Other planar loops are polygons.
                for oe in wire.edges() {
                    if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line) {
                        return Err(refuse());
                    }
                }
                continue;
            }
            let area = super::LoopOutline::of(topo, wid, *normal).signed_area(*normal);
            let left = (area > 0.) == (wid == face.outer_wire());
            if !area.is_finite() || area == 0. || *shell_left.get_or_insert(left) != left {
                return Err(refuse());
            }
            if !d.is_finite()
                || !normal.length().is_finite()
                || (normal.length() - 1.).abs() > tol.angular
            {
                return Err(refuse());
            }
            let mut complete = true;
            let mut rim: Option<Rim<'_>> = None;
            let mut turn = 0.;
            for (i, oe) in wire.edges().iter().enumerate() {
                let next = wire.edges()[(i + 1) % wire.edges().len()];
                if oe.oriented_end(topo.edge(oe.edge())?)
                    != next.oriented_start(topo.edge(next.edge())?)
                {
                    return Err(refuse());
                }
                let Some(incident) = uses.remove(&oe.edge()) else {
                    if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line) {
                        return Err(refuse());
                    }
                    complete = false;
                    continue;
                };
                let [(forward, reversed)] = incident.as_slice() else {
                    return Err(refuse());
                };
                let edge = topo.edge(oe.edge())?;
                let EdgeCurve::Circle(c) = edge.curve() else {
                    return Err(refuse());
                };
                let (a, b) = crate::authoritative_edge_domain(edge, "sphere section rim")?;
                // Orient the physical boundary with the patch on the left
                // looking down the sphere normal. A reversed face flips
                // both its normal and its loop, leaving this test unchanged.
                let along = *forward == left;
                let (start, end) = if along {
                    (edge.start(), edge.end())
                } else {
                    (edge.end(), edge.start())
                };
                let positive = (a < b) == along;
                let axis = if positive { c.normal() } else { -c.normal() };
                if incoming.insert(end, axis).is_some() || outgoing.insert(start, axis).is_some() {
                    return Err(refuse());
                }
                arcs.push(SphereArc {
                    rim: rims.len(),
                    circle: c,
                    lo: a.min(b),
                    hi: a.max(b),
                    inward: axis,
                });
                let inward = if axis.dot(*normal) > 0. {
                    *normal
                } else {
                    -*normal
                };
                let first = rim.get_or_insert(Rim { circle: c, inward });
                if (oe.is_forward() ^ face.is_reversed()) == (forward ^ reversed)
                    || first.inward != inward
                    || first.circle.center() != c.center()
                    || first.circle.radius().to_bits() != c.radius().to_bits()
                    || c.normal().cross(*normal).length() > tol.angular
                    || (dot_normal_point(*normal, c.center()) - d).abs() > tol.linear
                {
                    return Err(refuse());
                }
                let angle =
                    if oe.is_forward() { b - a } else { a - b } * c.normal().dot(*normal).signum();
                if turn * angle < 0. {
                    return Err(refuse());
                }
                turn += angle;
            }
            if !wire.is_closed() || (complete && (turn.abs() - TAU).abs() > tol.angular) {
                return Err(refuse());
            }
            partial |= !complete;
            rims.push(rim.ok_or_else(refuse)?);
        }
    }
    if rims.is_empty()
        || uses
            .values()
            .any(|v| !matches!(v.as_slice(), [(a, r), (b, s)] if a != b && r == s))
    {
        return Err(refuse());
    }
    let mut corners = Vec::new();
    for (vertex, prev) in incoming {
        let next = outgoing.remove(&vertex).ok_or_else(refuse)?;
        corners.push((topo.vertex(vertex)?.point(), prev, next));
    }
    let boundary = SphereBoundary {
        rims,
        partial,
        arcs,
        corners,
        center: sphere.center(),
    };
    if partial {
        return Ok(boundary);
    }
    let rims = &boundary.rims;
    // Complete, disjoint clipping circles bound a single patch exactly
    // when every other rim lies on the retained side of each plane.
    for (i, a) in rims.iter().enumerate() {
        for (j, b) in rims.iter().enumerate() {
            let reach = b.circle.radius() * b.circle.normal().cross(a.inward).length();
            if i != j && (b.circle.center() - a.circle.center()).dot(a.inward) <= reach + tol.linear
            {
                return Err(refuse());
            }
        }
    }
    Ok(boundary)
}

impl SphereBoundary<'_> {
    // A shortest great-circle path to the nearest boundary cannot cross
    // another trim first. Chord distance has the same minimizer. A foot
    // in an open arc uses its oriented plane side. At a vertex, the two
    // tangent half-planes intersect on a left turn and unite on a right.
    fn contains(&self, p: Point3) -> Result<bool> {
        let refuse = || unsupported("unresolved spherical trim");
        let mut nearest = f64::INFINITY;
        let mut verdict = None;
        for arc in &self.arcs {
            let c = arc.circle;
            let d = p - c.center();
            let t = d.dot(c.v_axis()).atan2(d.dot(c.u_axis()));
            if (t - arc.lo).rem_euclid(TAU) >= arc.hi - arc.lo {
                continue;
            }
            let dist = (p - c.evaluate(t)).length();
            if dist < nearest {
                nearest = dist;
                let side = d.dot(arc.inward);
                verdict = (side != 0.).then_some(side > 0.);
            }
        }
        for &(q, prev, next) in &self.corners {
            let d = p - q;
            if d.length() >= nearest {
                continue;
            }
            nearest = d.length();
            let radial = (q - self.center).normalize()?;
            let a = prev.cross(radial).normalize()?;
            let b = next.cross(radial).normalize()?;
            let turn = a.cross(b).dot(radial);
            let l = radial.cross(a).dot(d);
            let r = radial.cross(b).dot(d);
            verdict = if turn.abs() <= Tolerance::new().angular {
                (a.dot(b) > 0. && l * r > 0.).then_some(l > 0.)
            } else if turn > 0. {
                Some(l > 0. && r > 0.)
            } else {
                Some(l > 0. || r > 0.)
            };
        }
        if !nearest.is_finite() || nearest <= 64. * f64::EPSILON * (p - self.center).length() {
            return Err(refuse());
        }
        verdict.ok_or_else(refuse)
    }

    // Every physical boundary lies on one of the rim planes. Their roots
    // partition the section into intervals of constant membership, even
    // when the planes extend past their finite arcs. Merge across those
    // extra roots before sending the arcs to the endpoint matcher.
    fn cut_patches(
        &self,
        circle: &Circle3D,
        mut angles: Vec<f64>,
        coincident: &[&SphereArc<'_>],
        limits: &mut Limits,
    ) -> Result<()> {
        angles.compact_sort_by(f64::total_cmp);
        angles.dedup_by(|a, b| a.to_bits() == b.to_bits());
        if angles.is_empty() {
            angles.push(0.);
        }
        let mut masks = Vec::new();
        for (i, &a) in angles.iter().enumerate() {
            let b = angles.get(i + 1).copied().unwrap_or(angles[0] + TAU);
            let p = circle.evaluate(f64::midpoint(a, b));
            // An arc shared with a coplanar face belongs only to the
            // limit on the spherical side. Outside its finite domain the
            // cut can still cross the patch, or miss it altogether.
            let mut owner = None;
            for arc in coincident {
                let t = arc.circle.project(p);
                if (t - arc.lo).rem_euclid(TAU) < arc.hi - arc.lo {
                    if owner.is_some() {
                        return Err(unsupported("overlapping spherical rim arcs"));
                    }
                    owner = Some(side(arc.inward.dot(circle.normal())));
                }
            }
            masks.push(match owner {
                Some(mask) => mask,
                None if self.contains(p)? => BOTH,
                None => 0,
            });
        }
        let curve = Conic::Circle(circle.clone());
        let Some(start) = masks.iter().position(|&mask| mask != masks[0]) else {
            limits.push(Span::conic(&curve, 0., TAU), masks[0]);
            return Ok(());
        };
        let mut from = angles[start];
        for i in start + 1..=start + angles.len() {
            let j = i % angles.len();
            let mask = masks[(i - 1) % masks.len()];
            if mask != masks[j] {
                let t = angles[j] + if i >= angles.len() { TAU } else { 0. };
                if mask != 0 {
                    limits.push(Span::conic(&curve, from, t), mask);
                }
                from = t;
            }
        }
        Ok(())
    }
}

impl Cut {
    // A closed rim may be split at the equator and at arbitrary
    // parameter seams. Intersect its disc once, so an exact vertex and
    // the analytic circle root at that vertex are never counted twice.
    // sphere_rims has already checked the entire partition.
    pub(super) fn sphere_disk(
        &self,
        topo: &Topology,
        face: &Face,
        limits: &mut Limits,
    ) -> Result<bool> {
        let wire = topo.wire(face.outer_wire())?;
        if !face.inner_wires().is_empty() || wire.edges().is_empty() {
            return Ok(false);
        }
        for oe in wire.edges() {
            if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Circle(_)) {
                return Ok(false);
            }
        }
        let EdgeCurve::Circle(c) = topo.edge(wire.edges()[0].edge())?.curve() else {
            return Ok(false);
        };
        let across = c.normal().cross(self.normal);
        let sine = across.length();
        if sine <= 32. * f64::EPSILON {
            return Ok(true);
        }
        if sine <= Tolerance::new().angular {
            // A near-parallel plane can miss the entire disc. Bound the
            // height variation over its radius before dividing by sine.
            let reach = c.radius() * (sine + 32. * f64::EPSILON);
            if self.height(c.center()).abs() > self.height_roundoff(c.center()) + reach {
                return Ok(true);
            }
            return Err(unsupported("unresolved near-parallel sphere disc"));
        }
        let offset = -self.planar_height(c.center())? / sine;
        let r = c.radius();
        if offset.abs() < r {
            let dir = across.normalize()?;
            let center = c.center() + dir.cross(c.normal()) * offset;
            let half = dir * ((r - offset.abs()) * (r + offset.abs())).sqrt();
            limits.push(Span::line(center - half, center + half), BOTH);
        }
        Ok(true)
    }

    fn clipped_sphere(
        &self,
        topo: &Topology,
        faces: &[FaceId],
        sphere: &SphericalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let boundary = sphere_rims(topo, faces, sphere)?;
        let h = self.planar_height(sphere.center())?;
        let radius = sphere.radius();
        if h.abs() >= radius {
            return Ok(());
        }
        let circle = Circle3D::new(
            sphere.center() - self.normal * h,
            self.normal,
            ((radius - h.abs()) * (radius + h.abs())).sqrt(),
        )?;
        let mut intervals = Vec::new();
        let mut sides = BOTH;
        let partial = boundary.partial;
        let mut angles = Vec::new();
        let mut shared = Vec::new();
        for (i, rim) in boundary.rims.iter().enumerate() {
            let axis = rim.inward;
            let tilt = axis.cross(self.normal).length();
            let z = self.planar_height(rim.circle.center())?;
            if tilt <= 32. * f64::EPSILON {
                if partial {
                    if z == 0. && self.exactly_parallel(axis) {
                        for arc in boundary.arcs.iter().filter(|arc| arc.rim == i) {
                            if !self.exactly_parallel(arc.circle.normal()) {
                                return Err(unsupported("unresolved partial spherical rim"));
                            }
                            shared.push(arc);
                        }
                    } else if z.abs() <= tilt * rim.circle.radius() {
                        return Err(unsupported("unresolved partial spherical rim"));
                    }
                    continue;
                }
                // Do not snap a nearby parallel section to the cap. Its
                // footprint (particularly in a cavity) can be different.
                // Independently transformed directions can differ in
                // length. Accept the same normalized direction at the
                // identical stored centre, never just a small cross product.
                let parallel = Self::new(rim.circle.center(), axis)?.normal;
                let through_center = self.origin == rim.circle.center()
                    && (parallel == self.normal || parallel == -self.normal);
                let coincident = through_center || (z == 0. && self.exactly_parallel(axis));
                if !coincident && z.abs() <= tilt * rim.circle.radius() {
                    return Err(unsupported("unresolved sphere rim side"));
                }
                if coincident {
                    sides = side(axis.dot(self.normal));
                } else if z * axis.dot(self.normal) > 0. {
                    return Ok(());
                }
                continue;
            }
            let x = circle.u_axis().dot(axis);
            let y = circle.v_axis().dot(axis);
            let ratio =
                (rim.circle.center() - circle.center()).dot(axis) / (circle.radius() * x.hypot(y));
            if !ratio.is_finite() {
                return Err(unsupported("unresolved spherical section"));
            }
            if partial {
                if ratio.abs() <= 1. {
                    let phase = y.atan2(x);
                    let half = ratio.acos();
                    angles.extend([
                        (phase - half).rem_euclid(TAU),
                        (phase + half).rem_euclid(TAU),
                    ]);
                }
                continue;
            }
            if ratio >= 1. {
                return Ok(());
            }
            if ratio <= -1. {
                continue;
            }
            // Each rim excludes an open interval. Their disjointness
            // follows from the whole-rim containment check above.
            let phase = (-y).atan2(-x);
            let half = (-ratio).acos();
            let from = (phase - half).rem_euclid(TAU);
            intervals.push((from, from + 2. * half));
        }
        if partial {
            return boundary.cut_patches(&circle, angles, &shared, limits);
        }
        let curve = Conic::Circle(circle);
        if intervals.is_empty() {
            limits.push(Span::conic(&curve, 0., TAU), sides);
        } else {
            intervals.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
            for (i, &(_, from)) in intervals.iter().enumerate() {
                let to = intervals
                    .get(i + 1)
                    .map_or(intervals[0].0 + TAU, |next| next.0);
                if to <= from {
                    return Err(unsupported("overlapping spherical trims"));
                }
                limits.push(Span::conic(&curve, from, to), sides);
            }
        }
        Ok(())
    }
}

// Across a seam the same carrier uses an edge in opposite directions.
// What remains on each carrier must be one and the same oriented circle,
// traversed once. Stored loops run with the patch on the left looking down
// the surface normal. Face reversal changes the material normal and the
// effective traversal together, not which part of the sphere survives.
fn shared_sphere_rim<'a>(
    topo: &'a Topology,
    groups: [&[FaceId]; 2],
    spheres: [&SphericalSurface; 2],
) -> Result<(&'a Circle3D, [Vec3; 2])> {
    let refuse = || unsupported("unqualified shared spherical rim");
    let left = sphere_uses(topo, groups[0], spheres[0])?;
    let mut right = sphere_uses(topo, groups[1], spheres[1])?;
    let seam = |v: &[(bool, bool)]| matches!(v, [(a, r), (b, s)] if a != b && r == s);
    let tol = Tolerance::new();
    let mut shared = None;
    let mut next = HashMap::new();
    let mut turn = 0.;
    for (id, uses) in left {
        if seam(&uses) && !right.contains_key(&id) {
            continue;
        }
        let [(a, ra)] = uses.as_slice() else {
            return Err(refuse());
        };
        let other = right.remove(&id);
        let Some([(b, rb)]) = other.as_deref() else {
            return Err(refuse());
        };
        let edge = topo.edge(id)?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return Err(refuse());
        };
        let (lo, hi) = crate::authoritative_edge_domain(edge, "shared spherical rim")?;
        let inward = [*a, *b].map(|forward| {
            if forward == (hi > lo) {
                c.normal()
            } else {
                -c.normal()
            }
        });
        let (circle, axes) = shared.get_or_insert((c, inward));
        let oe = OrientedEdge::new(id, *a);
        if (a ^ ra) == (b ^ rb)
            || c.center() != circle.center()
            || c.radius().to_bits() != circle.radius().to_bits()
            || inward != *axes
            || next
                .insert(oe.oriented_start(edge), oe.oriented_end(edge))
                .is_some()
        {
            return Err(refuse());
        }
        turn += (hi - lo).abs();
    }
    let (circle, axes) = shared.ok_or_else(refuse)?;
    let start = *next.keys().next().ok_or_else(refuse)?;
    let mut at = start;
    while let Some(end) = next.remove(&at) {
        at = end;
    }
    let separation = (spheres[1].center() - spheres[0].center())
        .dot(circle.normal())
        .abs();
    if !next.is_empty()
        || at != start
        || !right.values().all(|uses| seam(uses))
        || (turn - TAU).abs() > tol.angular
        || !separation.is_finite()
        || separation <= tol.linear
        || circle.radius() <= tol.linear
    {
        return Err(refuse());
    }
    Ok((circle, axes))
}

impl Cut {
    fn sphere_pair(
        &self,
        topo: &Topology,
        faces: &[FaceId],
        spheres: [&SphericalSurface; 2],
        limits: &mut Limits,
    ) -> Result<()> {
        let refuse = || unsupported("unresolved shared spherical section");
        let mut groups = [Vec::new(), Vec::new()];
        for &id in faces {
            let FaceSurface::Sphere(s) = topo.face(id)?.surface() else {
                return Err(refuse());
            };
            groups[usize::from(s.center() != spheres[0].center())].push(id);
        }
        let (rim, axes) = shared_sphere_rim(topo, [&groups[0], &groups[1]], spheres)?;
        let z = self.planar_height(rim.center())?;
        let tilt = rim.normal().cross(self.normal).length();
        let parallel = tilt <= 32. * f64::EPSILON && self.exactly_parallel(rim.normal());
        let sine = if parallel { 0. } else { tilt };
        if z == 0. && parallel {
            // Opposite patches meet at the same disk. Two patches on the
            // same side (a difference) close down to just the rim here.
            if axes[0] != axes[1] {
                let circle = Circle3D::new(rim.center(), self.normal, rim.radius())?;
                limits.push(Span::conic(&Conic::Circle(circle), 0., TAU), BOTH);
            }
            return Ok(());
        }

        // Both arcs must terminate on the same chord. Compute its half
        // length once on the trim circle, even for a very shallow lens.
        let reach = sine * rim.radius();
        let gap = reach - z.abs();
        let guard = self.height_roundoff(rim.center()) + 32. * f64::EPSILON * rim.radius();
        if !gap.is_finite()
            || (!parallel && gap.abs() <= guard)
            || (gap > 0. && sine <= Tolerance::new().angular)
        {
            return Err(refuse());
        }
        let crossing = gap > 0.;
        // Keep both lengths passed to atan2 scaled by sine.
        let half_scaled = (gap.max(0.) * (reach + z.abs())).sqrt();
        for (sphere, axis) in spheres.into_iter().zip(axes) {
            let h = self.planar_height(sphere.center())?;
            let r = sphere.radius();
            if !h.is_finite() || !r.is_finite() {
                return Err(refuse());
            }
            if h.abs() >= r {
                if crossing {
                    return Err(refuse());
                }
                continue;
            }
            let radius = ((r - h.abs()) * (r + h.abs())).sqrt();
            let center = sphere.center() - self.normal * h;
            let circle = Circle3D::new(center, self.normal, radius)?;
            // Signed distance of the section centre into the patch,
            // avoiding subtraction of nearly equal axial distances
            // when the cut is almost parallel to the rim.
            let d = (sphere.center() - rim.center()).dot(axis);
            let inside = d * sine * sine - z * axis.dot(self.normal);
            if !inside.is_finite() || (inside.abs() < radius * sine) != crossing {
                return Err(refuse());
            }
            if crossing {
                let phase = circle.v_axis().dot(axis).atan2(circle.u_axis().dot(axis));
                let angle = half_scaled.atan2(-inside);
                if !angle.is_finite() || angle <= 0. || angle >= TAU * 0.5 {
                    return Err(refuse());
                }
                limits.push(
                    Span::conic(&Conic::Circle(circle), phase - angle, phase + angle),
                    BOTH,
                );
            } else if inside > 0. {
                limits.push(Span::conic(&Conic::Circle(circle), 0., TAU), BOTH);
            }
        }
        Ok(())
    }
}

impl Cut {
    // Cuts the sphere patches of a shell. Returns whether its planar faces
    // bounded by one circle may be read as sphere discs (`sphere_disk`),
    // which only the single-sphere rim partition below has checked.
    pub(super) fn sphere(
        &self,
        topo: &Topology,
        faces: &[FaceId],
        sphere: &SphericalSurface,
        limits: &mut Limits,
    ) -> Result<bool> {
        let refuse = || unsupported("expected complementary spherical hemispheres");
        // Each route below reads one layout whole. The rim routes need one
        // sphere with planes, or two spheres alone; anything else, such as
        // several spheres or spheres beside both planes and cylinder walls
        // after chained booleans, is cut patch by patch on its own carrier.
        let mut carriers: Vec<&SphericalSurface> = Vec::new();
        let (mut planes, mut others) = (false, false);
        for &id in faces {
            match topo.face(id)?.surface() {
                FaceSurface::Sphere(s) => {
                    if !carriers.iter().any(|c| {
                        c.center() == s.center() && c.radius().to_bits() == s.radius().to_bits()
                    }) {
                        carriers.push(s);
                    }
                }
                FaceSurface::Plane { .. } => planes = true,
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_) => others = true,
            }
        }
        if others || carriers.len() > 2 {
            return self.trimmed_spheres(topo, faces, limits).map(|()| false);
        }
        if planes {
            if carriers.len() == 1 {
                self.clipped_sphere(topo, faces, sphere, limits)?;
                return Ok(true);
            }
            return self.trimmed_spheres(topo, faces, limits).map(|()| false);
        }
        if let [first, second] = carriers[..] {
            if first.center() == second.center() {
                return self.trimmed_spheres(topo, faces, limits).map(|()| false);
            }
            return self
                .sphere_pair(topo, faces, [first, second], limits)
                .map(|()| false);
        }
        if faces.len() != 2 {
            return Err(refuse());
        }
        let mut shared = HashMap::new();
        for (i, &id) in faces.iter().enumerate() {
            let face = topo.face(id)?;
            let FaceSurface::Sphere(s) = face.surface() else {
                return Err(refuse());
            };
            let wire = topo.wire(face.outer_wire())?;
            if !face.inner_wires().is_empty()
                || !wire.is_closed()
                || s.center() != sphere.center()
                || s.radius().to_bits() != sphere.radius().to_bits()
                || !circular_sphere_equator_partition(
                    topo,
                    s,
                    wire.edges(),
                    Tolerance::new().linear,
                )
            {
                return Err(refuse());
            }
            for oe in wire.edges() {
                if i == 0 {
                    shared.insert(oe.edge(), oe.is_forward());
                } else if shared.remove(&oe.edge()) != Some(!oe.is_forward()) {
                    return Err(refuse());
                }
            }
        }
        if !shared.is_empty() {
            return Err(refuse());
        }
        let h = self.height(sphere.center());
        let r = sphere.radius();
        if h.abs() < r {
            let circle = Circle3D::new(
                sphere.center() - self.normal * h,
                self.normal,
                ((r - h.abs()) * (r + h.abs())).sqrt(),
            )?;
            limits.push(Span::conic(&Conic::Circle(circle), 0.0, TAU), BOTH);
        }
        Ok(false)
    }

    pub(super) fn torus(
        &self,
        topo: &Topology,
        face: &Face,
        torus: &ToroidalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let wire = topo.wire(face.outer_wire())?;
        let refuse = || unsupported("expected a complete ring torus on a symmetry plane");
        let [a, b, c, d] = wire.edges() else {
            return Err(refuse());
        };
        if !face.inner_wires().is_empty()
            || !wire.is_closed()
            || a.edge() == b.edge()
            || a.edge() != c.edge()
            || b.edge() != d.edge()
            || a.is_forward() == c.is_forward()
            || b.is_forward() == d.is_forward()
            || torus.major_radius() <= torus.minor_radius()
        {
            return Err(refuse());
        }
        let h = self.height(torus.center());
        let axis = torus.z_axis();
        let round = 32.0 * f64::EPSILON;
        if self.normal.cross(axis).length() <= round {
            if h.abs() >= torus.minor_radius() {
                return Ok(());
            }
        } else if self.normal.dot(axis).abs() > round || h.abs() > round * torus.major_radius() {
            return Err(refuse());
        }
        let circles = torus_circles(
            torus,
            self.normal,
            dot_normal_point(self.normal, self.origin),
        );
        if circles.len() != 2 {
            return Err(refuse());
        }
        for circle in &circles {
            limits.push(Span::conic(circle, 0.0, TAU), BOTH);
        }
        Ok(())
    }

    pub(super) fn cylinder(
        &self,
        topo: &Topology,
        face: &Face,
        cylinder: &CylindricalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let tol = Tolerance::new();
        let band = match cylinder::axial_band(topo, face, cylinder, tol) {
            Ok(band) => band,
            Err(crate::OperationsError::Unsupported { .. }) => {
                let trim = CarrierTrim::read(topo, face, Carrier::Cylinder(cylinder))?;
                if self.partial_cap(topo, face, cylinder, limits)? {
                    return Ok(());
                }
                return trim.clip(self, limits);
            }
            Err(error) => return Err(error),
        };
        let (low, high) = (band.low, band.high);
        let axis = cylinder.axis();
        let base = cylinder.origin();
        let radius = cylinder.radius();
        let axial = self.normal.dot(axis);
        let offset = -self.height(base);
        if axial.abs() <= 32.0 * f64::EPSILON {
            // Resolve the two parallel rulings on the finite band only.
            if axial.abs() * low.abs().max(high.abs()) > tol.linear {
                return Err(unsupported("ill-conditioned near-axial cut"));
            }
            if offset.abs() < radius {
                let half = ((radius - offset.abs()) * (radius + offset.abs())).sqrt();
                let chord = axis.cross(self.normal).normalize()? * half;
                let center = base + self.normal * offset;
                for point in [center - chord, center + chord] {
                    limits.push(Span::line(point + axis * low, point + axis * high), BOTH);
                }
            }
            return Ok(());
        }
        let curve = self.cylinder_conic(cylinder, axial)?;
        self.clip_band(&curve, base, axis, (low, high), (topo, face), limits)
    }

    // For a wall bounded by aligned circular arcs and generators, the
    // signs at the rim centres and line endpoints bound the entire wall.
    // On a supporting plane only the incident arcs contribute, on the
    // side occupied by the wall. A straddling wall needs ordinary clipping.
    fn partial_cap(
        &self,
        topo: &Topology,
        face: &Face,
        wall: &CylindricalSurface,
        limits: &mut Limits,
    ) -> Result<bool> {
        let aligned = |n: Vec3| n == self.normal || n == -self.normal;
        if !aligned(wall.axis()) || !face.inner_wires().is_empty() {
            return Ok(false);
        }
        let mut sides = 0;
        let mut rims = Vec::new();
        for oe in topo.wire(face.outer_wire())?.edges() {
            let edge = topo.edge(oe.edge())?;
            match edge.curve() {
                EdgeCurve::Circle(c) if aligned(c.normal()) => {
                    let h = self.planar_height(c.center())?;
                    if h == 0. {
                        let (lo, hi) = crate::authoritative_edge_domain(edge, "cylindrical trim")?;
                        rims.push((c, lo.min(hi), lo.max(hi)));
                    } else {
                        sides |= side(h);
                    }
                }
                EdgeCurve::Line => {
                    for id in [edge.start(), edge.end()] {
                        let h = self.planar_height(topo.vertex(id)?.point())?;
                        if h != 0. {
                            sides |= side(h);
                        }
                    }
                }
                EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::NurbsCurve(_) => return Ok(false),
            }
        }
        if rims.is_empty() || sides == BOTH || sides == 0 {
            return Ok(false);
        }
        for (c, from, to) in rims {
            // A seam or an extra trim vertex may split one cap arc
            // between several incident walls. Join only consecutive
            // intervals in the very same circle chart and limit.
            let curve = Conic::Circle(c.clone());
            let mut span = Span::conic(&curve, from, to);
            let mut i = 0;
            while i < limits.spans.len() {
                let (prev, mask) = &limits.spans[i];
                let arc = span.arc.as_ref().ok_or_else(unresolved)?;
                let Some(old) = &prev.arc else {
                    i += 1;
                    continue;
                };
                if *mask != sides
                    || old.center != arc.center
                    || old.major != arc.major
                    || old.minor != arc.minor
                {
                    i += 1;
                    continue;
                }
                let round = (32. * f64::EPSILON * c.radius()).min(Tolerance::new().linear);
                let length = old.to - old.from;
                if (prev.b - span.a).length() <= round {
                    span = Span::conic(&curve, arc.from - length, arc.to);
                } else if (span.b - prev.a).length() <= round {
                    span = Span::conic(&curve, arc.from, arc.to + length);
                } else {
                    i += 1;
                    continue;
                }
                limits.spans.swap_remove(i);
                i = 0;
            }
            span.arc.as_mut().ok_or_else(unresolved)?.turn = c.normal().dot(self.normal).signum();
            limits.push(span, sides);
        }
        Ok(true)
    }

    fn cylinder_conic(&self, cylinder: &CylindricalSurface, axial: f64) -> Result<Conic> {
        let axis = cylinder.axis();
        let base = cylinder.origin();
        let radius = cylinder.radius();
        let offset = -self.height(base);
        let center = base + axis * (offset / axial);
        let major = axis - self.normal * axial;
        let curve = if major.length() <= 32.0 * f64::EPSILON {
            Conic::Circle(Circle3D::new(center, self.normal, radius)?)
        } else {
            Conic::Ellipse(Ellipse3D::new_with_ref(
                center,
                self.normal,
                radius / axial.abs(),
                radius,
                major,
            )?)
        };
        Ok(curve)
    }

    pub(super) fn cone(
        &self,
        topo: &Topology,
        face: &Face,
        cone: &ConicalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        // Keep the complete band's cap and apex rules. A split rim,
        // oblique trim or inner wire needs the full trim arrangement.
        if !face.inner_wires().is_empty() {
            return self.trimmed_cone(topo, face, cone, limits);
        }
        for oe in topo.wire(face.outer_wire())?.edges() {
            let edge = topo.edge(oe.edge())?;
            if matches!(edge.curve(), EdgeCurve::Ellipse(_))
                || (matches!(edge.curve(), EdgeCurve::Circle(_)) && !edge.is_closed())
            {
                return self.trimmed_cone(topo, face, cone, limits);
            }
        }
        let (low, high) = cone_band(topo, face, cone)?;
        let apex = cone.apex();
        let axis = cone.axis();
        let h = self.height(apex);
        let axial = self.normal.dot(axis);
        if h.abs() <= 32.0 * f64::EPSILON * high {
            // Each generator is axis + radial / tan(angle) per axial unit.
            let x = self.normal.dot(cone.x_axis());
            let y = self.normal.dot(cone.y_axis());
            let c = -axial * cone.half_angle().tan();
            if c.abs() < x.hypot(y) {
                let half = (c / x.hypot(y)).acos();
                let phase = y.atan2(x);
                for t in [phase - half, phase + half] {
                    let (s, c) = t.sin_cos();
                    let generator = axis
                        + (cone.x_axis() * c + cone.y_axis() * s) * (1.0 / cone.half_angle().tan());
                    limits.push(
                        Span::line(apex + generator * low, apex + generator * high),
                        BOTH,
                    );
                }
            }
            return Ok(());
        }
        let Some(curve) = curved::cone_conic(
            cone,
            self.normal,
            dot_normal_point(self.normal, self.origin),
        ) else {
            // An open section of the infinite cone can miss the entire
            // finite wall. Its convex hull lies between the apex and the
            // larger rim. Project both radial axes onto the cut normal.
            // Bound the resulting sinusoid by its amplitude, including roundoff
            // at the virtual apex, and require strict separation at both.
            let radius = high / cone.half_angle().tan();
            let extent = radius
                * self
                    .normal
                    .dot(cone.x_axis())
                    .hypot(self.normal.dot(cone.y_axis()));
            let margin = Tolerance::new().linear
                + self.height_roundoff(apex)
                + 64. * f64::EPSILON * (h.abs() + high + radius);
            if h.abs() > margin && h.signum() * axial.mul_add(high, h) > extent + margin {
                return Ok(());
            }
            return Err(unsupported("unresolved or open conic section"));
        };
        self.clip_band(&curve, apex, axis, (low, high), (topo, face), limits)
    }

    fn cone_trim(
        &self,
        topo: &Topology,
        wid: WireId,
        cone: &ConicalSurface,
    ) -> Result<LoopOutline> {
        let refuse = || unsupported("unqualified conical trim");
        let tol = Tolerance::new().linear;
        let axis = cone.axis();
        let wire = topo.wire(wid)?;
        if !wire.is_closed() || wire.edges().is_empty() {
            return Err(refuse());
        }
        let mut lines = HashMap::new();
        for (i, oe) in wire.edges().iter().enumerate() {
            let edge = topo.edge(oe.edge())?;
            let next = wire.edges()[(i + 1) % wire.edges().len()];
            if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
                return Err(refuse());
            }
            let (lo, hi) = crate::authoritative_edge_domain(edge, "conical section trim")?;
            let a = topo.vertex(edge.start())?.point();
            let b = topo.vertex(edge.end())?.point();
            match edge.curve() {
                EdgeCurve::Line => {
                    // The whole segment must follow one positive generator.
                    let d = (b - a).normalize()?;
                    for p in [a, b] {
                        let w = p - cone.apex();
                        if !w.length().is_finite()
                            || w.cross(d).length() > tol
                            || (w.cross(axis).length() - w.dot(axis) / cone.half_angle().tan())
                                .abs()
                                > tol
                        {
                            return Err(refuse());
                        }
                    }
                    if let Some((forward, _, _)) = lines.remove(&oe.edge()) {
                        if forward == oe.is_forward() {
                            return Err(refuse());
                        }
                    } else {
                        lines.insert(oe.edge(), (oe.is_forward(), a, b));
                    }
                }
                EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                    if !a.0.into_iter().chain(b.0).all(f64::is_finite)
                        || (edge.curve().evaluate_with_endpoints(lo, a, b) - a).length() > tol
                        || (edge.curve().evaluate_with_endpoints(hi, a, b) - b).length() > tol
                        || (!edge.is_closed()
                            && ((hi - lo).abs() >= TAU - 1e-9
                                || self.height(a).abs().min(self.height(b).abs()) <= tol))
                    {
                        return Err(refuse());
                    }
                }
                EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                    return Err(refuse());
                }
            }
        }
        let mut trim = LoopOutline::of(topo, wid, axis);
        if trim.arcs.is_empty() {
            return Err(refuse());
        }
        // Opposite uses of one seam cancel. Single generators bound
        // actual patches and must partition the section.
        trim.lines = lines.into_values().map(|(_, a, b)| (a, b)).collect();
        Ok(trim)
    }

    // On a trimmed wall the rim heights no longer delimit the face.
    // Partition a closed section at all transverse trim crossings and
    // classify its open intervals in the axial projection.
    fn trimmed_cone(
        &self,
        topo: &Topology,
        face: &Face,
        cone: &ConicalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let refuse = || unsupported("unresolved conical trim");
        let tol = Tolerance::new().linear;
        let axis = cone.axis();
        // The quadratic represents both nappes. If the apex is clear and
        // every positive generator heads strictly farther from the plane,
        // no point on the trimmed wall can lie on the computed ellipse.
        let h = self.height(cone.apex());
        let slope = 1. / cone.half_angle().tan();
        let radial = self
            .normal
            .dot(cone.x_axis())
            .hypot(self.normal.dot(cone.y_axis()));
        if h.is_finite()
            && h.abs() > tol + self.height_roundoff(cone.apex())
            && h.signum() * self.normal.dot(axis)
                > radial * slope.abs() + 64. * f64::EPSILON * (1. + slope.abs())
        {
            return Ok(());
        }
        let curve = curved::cone_conic(
            cone,
            self.normal,
            dot_normal_point(self.normal, self.origin),
        )
        .ok_or_else(refuse)?;
        let full = Span::conic(&curve, 0., TAU);
        cone_arc(cone, full.arc.as_ref().ok_or_else(refuse)?)?;
        let mut events = Vec::new();
        let mut crossing = |p| {
            let angle = curve.project(p);
            if !angle.is_finite() || (curve.evaluate(angle) - p).length() > tol {
                return Err(refuse());
            }
            events.push(angle);
            Ok(())
        };
        let mut trims = Vec::new();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let mut trim = self.cone_trim(topo, wid, cone)?;
            for &(a, b) in &trim.lines {
                let (ha, hb) = (self.height(a), self.height(b));
                if !ha.is_finite() || !hb.is_finite() || ha.abs().min(hb.abs()) <= tol {
                    return Err(refuse());
                }
                if side(ha) != side(hb) {
                    crossing(a + (b - a) * (ha / (ha - hb)))?;
                }
            }
            for arc in &mut trim.arcs {
                cone_arc(cone, arc)?;
                let x = arc.major.dot(self.normal);
                let y = arc.minor.dot(self.normal);
                let amplitude = x.hypot(y);
                let height = self.height(arc.center);
                if !height.is_finite()
                    || !amplitude.is_finite()
                    || (height.abs() - amplitude).abs() <= tol + self.height_roundoff(arc.center)
                {
                    return Err(unsupported("tangent or coincident conical trim"));
                }
                if height.abs() < amplitude {
                    let phase = y.atan2(x);
                    let half = (-height / amplitude).acos();
                    for t in [phase - half, phase + half] {
                        if arc.holds(t) {
                            crossing(arc.at(t))?;
                        }
                    }
                }
                // Dual basis of the projected axes. LoopOutline's angular
                // and crossing tests already ignore the axial component
                // of points and tangents when given the cone axis.
                let n = arc.major.cross(arc.minor);
                let det = n.dot(axis);
                if det.abs() <= Tolerance::new().angular * n.length() {
                    return Err(refuse());
                }
                arc.u = arc.minor.cross(axis) * (1. / det);
                arc.v = axis.cross(arc.major) * (1. / det);
            }
            trims.push(trim);
        }
        let inside = |p| trims.iter().filter(|trim| trim.contains(p, axis)).count() % 2 == 1;
        if events.is_empty() {
            if inside(full.middle()) {
                limits.push(full, BOTH);
            }
            return Ok(());
        }
        if !events.len().is_multiple_of(2) {
            return Err(refuse());
        }
        events.compact_sort_by(f64::total_cmp);
        events.push(events[0] + TAU);
        let mut previous = None;
        for pair in events.windows(2) {
            let span = Span::conic(&curve, pair[0], pair[1]);
            let keep = inside(span.middle());
            if (span.b - span.a).length() <= tol || previous == Some(keep) {
                return Err(refuse());
            }
            previous = Some(keep);
            if keep {
                limits.push(span, BOTH);
            }
        }
        Ok(())
    }

    // A parallel cut sees two circular rims, or one rim and the apex.
    // Opposite signs cut the interior. A zero leaves the side of the
    // other rim, and equal strict signs miss the band altogether.
    fn rim_sides(&self, topo: &Topology, face: &Face, base: Point3, axis: Vec3) -> Result<u8> {
        // The difference of aligned unit normals bounds the sine of
        // their angle. A tiny tilt can still split a rim near a cap.
        let tilt = |n: Vec3| (self.normal - n).length().min((self.normal + n).length());
        let mut ends = [(base, 0.0); 2];
        let mut rims = ends.iter_mut();
        for oe in topo.wire(face.outer_wire())?.edges() {
            if let EdgeCurve::Circle(circle) = topo.edge(oe.edge())?.curve() {
                let reach = circle.radius() * tilt(axis).max(tilt(circle.normal()));
                *rims
                    .next()
                    .ok_or_else(|| unsupported("unexpected third rim"))? = (circle.center(), reach);
            }
        }
        let classify = |(center, reach): (Point3, f64)| {
            let h = self.height(center);
            if h.is_finite() && h.abs() > self.height_roundoff(center) + reach {
                return Ok(side(h));
            }
            // Cancellation in the dot product cannot certify coincidence.
            let delta = center - self.origin;
            if reach == 0.0
                && delta
                    .0
                    .into_iter()
                    .zip(self.normal.0)
                    .all(|(d, n)| d == 0.0 || n == 0.0)
            {
                Ok(0)
            } else {
                Err(unsupported("unresolved rim side"))
            }
        };
        match (classify(ends[0])?, classify(ends[1])?) {
            (0, 0) => Err(unsupported("unresolved band height")),
            (0, s) | (s, 0) => Ok(s),
            (a, b) if a == b => Ok(0),
            _ => Ok(BOTH),
        }
    }

    // Axial height on a conic is z + r cos(t-phase). Invert the two
    // rim inequalities on each monotone half-turn.
    fn clip_band(
        &self,
        curve: &Conic,
        base: Point3,
        axis: Vec3,
        (low, high): (f64, f64),
        (topo, face): (&Topology, &Face),
        limits: &mut Limits,
    ) -> Result<()> {
        let full = Span::conic(curve, 0.0, TAU);
        let arc = full
            .arc
            .as_ref()
            .ok_or_else(|| unsupported("missing conic"))?;
        let z = (arc.center - base).dot(axis);
        let (x, y) = (arc.major.dot(axis), arc.minor.dot(axis));
        let r = x.hypot(y);
        if !z.is_finite() || !r.is_finite() {
            return Err(unsupported("nonfinite band section"));
        }
        if r <= 32.0 * f64::EPSILON * arc.major.length() {
            // Projecting a fitted centre back onto the axis can erase
            // the last bit separating a section from a cap. Classify the
            // actual rim centres against the original cutting plane.
            let sides = self.rim_sides(topo, face, base, axis)?;
            limits.push(full, sides);
            return Ok(());
        }
        if z + r <= low || z - r >= high {
            return Ok(());
        }
        if z - r >= low && z + r <= high {
            limits.push(full, BOTH);
            return Ok(());
        }
        let phase = y.atan2(x);
        let a = ((high - z) / r).clamp(-1.0, 1.0).acos();
        let b = ((low - z) / r).clamp(-1.0, 1.0).acos();
        if a >= b {
            return Err(unsupported("unresolved band interval"));
        }
        // Merge adjacent intervals across an extremum, so the seam
        // cannot create a spurious short piece.
        if a == 0.0 {
            limits.push(Span::conic(curve, phase - b, phase + b), BOTH);
        } else if z - r >= low {
            limits.push(Span::conic(curve, phase + a, phase + TAU - a), BOTH);
        } else {
            limits.push(Span::conic(curve, phase + a, phase + b), BOTH);
            limits.push(Span::conic(curve, phase - b, phase - a), BOTH);
        }
        Ok(())
    }
}

// A cone's positive nappe projects one-to-one along its axis. First
// check the entire trim carrier, not just its ends. For w = c + u cos t
// + v sin t, bound each harmonic of F(w) = z² - sin²(a) |w|². Dividing
// by sin(a) cos(a) z bounds the radial error at the same height.
fn cone_arc(cone: &ConicalSurface, arc: &OutlineArc) -> Result<()> {
    let axis = cone.axis();
    let (s, c) = cone.half_angle().sin_cos();
    let (w, u, v) = (arc.center - cone.apex(), arc.major, arc.minor);
    let form = |x: Vec3, y: Vec3| x.dot(axis).mul_add(y.dot(axis), -s * s * x.dot(y));
    let (uu, vv) = (form(u, u), form(v, v));
    let low = w.dot(axis) - u.dot(axis).hypot(v.dot(axis));
    let bound = (form(w, w) + 0.5 * (uu + vv)).abs()
        + 2. * form(w, u).hypot(form(w, v))
        + (0.5 * (uu - vv)).hypot(form(u, v))
        + 64. * f64::EPSILON * (w.length_squared() + u.length_squared() + v.length_squared());
    let tol = Tolerance::new().linear;
    if !bound.is_finite() || !low.is_finite() || low <= tol || bound > tol * s * c * low {
        return Err(unsupported("unqualified conical arc"));
    }
    Ok(())
}

// A pointed cone has one full circular rim and a doubled seam ending
// at the apex. A frustum has a second full rim at that seam's other end.
fn cone_band(topo: &Topology, face: &Face, cone: &ConicalSurface) -> Result<(f64, f64)> {
    let refuse = || unsupported("expected a complete conical band");
    let tol = Tolerance::new();
    let wire = topo.wire(face.outer_wire())?;
    if !face.inner_wires().is_empty() || !wire.is_closed() || !(3..=4).contains(&wire.edges().len())
    {
        return Err(refuse());
    }
    let mut rims = HashMap::new();
    let mut seams = Vec::new();
    for (i, oe) in wire.edges().iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        let next = wire.edges()[(i + 1) % wire.edges().len()];
        if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
            return Err(refuse());
        }
        let (a, b) = crate::authoritative_edge_domain(edge, "conical section trim")?;
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let p = topo.vertex(edge.start())?.point();
                let z = (circle.center() - cone.apex()).dot(cone.axis());
                if edge.start() != edge.end()
                    || ((b - a).abs() - TAU).abs() > tol.angular
                    || (circle.evaluate(a) - p).length() > tol.linear
                    || (circle.evaluate(b) - p).length() > tol.linear
                    || circle.normal().cross(cone.axis()).length() > tol.angular
                    || (circle.center() - (cone.apex() + cone.axis() * z)).length() > tol.linear
                    || (circle.radius() * cone.half_angle().tan() - z).abs() > tol.linear
                    || !z.is_finite()
                    || z <= 0.0
                    || rims.insert(edge.start(), z).is_some()
                {
                    return Err(refuse());
                }
            }
            EdgeCurve::Line => seams.push(oe),
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Err(refuse()),
        }
    }
    let [first, second] = seams.as_slice() else {
        return Err(refuse());
    };
    if first.edge() != second.edge() || first.is_forward() == second.is_forward() {
        return Err(refuse());
    }
    let seam = topo.edge(first.edge())?;
    let level = |v| -> Result<f64> {
        if let Some(&z) = rims.get(&v) {
            Ok(z)
        } else if rims.len() == 1 && (topo.vertex(v)?.point() - cone.apex()).length() <= tol.linear
        {
            Ok(0.0)
        } else {
            Err(refuse())
        }
    };
    let (a, b) = (level(seam.start())?, level(seam.end())?);
    if (a - b).abs() <= tol.linear {
        return Err(refuse());
    }
    Ok((a.min(b), a.max(b)))
}

// A complete loft shell owns the plane caps and every wall incident on a
// station. Handle them together: a shared rim belongs to both one-sided
// limits, but must occur just once in the section.
impl Cut {
    pub(super) fn loft_sections(&self, topo: &Topology, faces: &[FaceId]) -> Result<Limits> {
        let refuse = || unsupported("expected a complete circular loft");
        let mut caps = Vec::new();
        let mut walls = Vec::new();
        for &id in faces {
            remus_topology::validation::validate_face_loops(topo, id)?;
            let face = topo.face(id)?;
            match face.surface() {
                FaceSurface::Plane { normal, d } => caps.push((face, *normal, *d)),
                FaceSurface::Nurbs(surface) => walls.push((face, surface)),
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => return Err(refuse()),
            }
        }
        let [(_, axis, _), (_, opposite, _)] = caps.as_slice() else {
            return Err(refuse());
        };
        // Compare the supplied plane against the stored cap directions
        // before any normalization. A slight tilt can cut a cap in half.
        let axis = *axis;
        if axis != -*opposite
            || !axis.0.into_iter().all(f64::is_finite)
            || !self.exactly_parallel(axis)
        {
            return Err(unsupported("expected a cut parallel to both loft caps"));
        }

        // Record each use by edge identity. A cap contributes no transverse
        // trace; adjacent walls must leave the rim on opposite sides.
        let mut uses = std::collections::BTreeMap::<_, Vec<_>>::new();
        let mut cap_stations = HashMap::new();
        for (face, normal, d) in caps {
            // loft_through defines the cap by its outer circle. The projected
            // hole centres round independently but share that same station.
            let mut station = None;
            for id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
                let wire = topo.wire(id)?;
                let [rim] = wire.edges() else {
                    return Err(refuse());
                };
                let c = loft_circle(topo, rim.edge())?;
                let center = c.center();
                let gap = dot_normal_point(normal, center) - d;
                if !wire.is_closed() || !gap.is_finite() || gap.abs() > Tolerance::new().linear {
                    return Err(refuse());
                }
                cap_stations.insert(rim.edge(), *station.get_or_insert(center));
                uses.entry(rim.edge())
                    .or_default()
                    .push((rim.is_forward(), 0));
            }
        }
        let height = |id, c: &Circle3D| {
            self.loft_height(cap_stations.get(&id).copied().unwrap_or_else(|| c.center()))
        };
        // Older lofts used the stored cap normal for all projections.
        // A loft that kept the original unit frame on its caps used the
        // normalized vector for its control rows. Require one convention
        // to reproduce every wall, including both rims and the seam.
        let replay = |direction| {
            walls
                .iter()
                .map(|&(face, surface)| loft_band(topo, face, surface, direction))
                .collect::<Result<Vec<_>>>()
        };
        let bands = replay(axis).or_else(|err| {
            if (axis.length() - 1.).abs() <= 2. * f64::EPSILON {
                let unit = axis.normalize()?;
                if unit != axis {
                    return replay(unit);
                }
            }
            Err(err)
        })?;
        let mut limits = Limits::default();
        for [start, end] in bands {
            let a = loft_circle(topo, start.edge())?;
            let b = loft_circle(topo, end.edge())?;
            let delta = b.center() - a.center();
            let rise = delta.dot(self.normal);
            if !rise.is_finite() || rise.abs() <= Tolerance::new().linear {
                return Err(refuse());
            }
            for (rim, h) in [(start, rise), (end, -rise)] {
                uses.entry(rim.edge())
                    .or_default()
                    .push((rim.is_forward(), side(h)));
            }
            let ha = height(start.edge(), a)?;
            let hb = height(end.edge(), b)?;
            if ha == 0.0 || hb == 0.0 || side(ha) == side(hb) {
                continue;
            }
            // The common angular weights cancel from the axial coordinate.
            // The other coordinates and radius have Bernstein coefficients
            // (a,a,b,b), hence interpolate with the same cubic smoothstep.
            // Measure from the nearer end so a short remaining distance
            // cannot vanish in the subtraction from one.
            let (a, b, t) = if ha.abs() <= hb.abs() {
                (a, b, ha / (ha - hb))
            } else {
                (b, a, hb / (hb - ha))
            };
            let s = t * t * (3.0 - 2.0 * t);
            let blended = a.center() + (b.center() - a.center()) * s;
            let center = blended - self.normal * self.height(blended);
            let radius = a.radius() * (1.0 - s) + b.radius() * s;
            let circle = Circle3D::new(center, self.normal, radius)?;
            limits.push(Span::conic(&Conic::Circle(circle), 0.0, TAU), BOTH);
        }
        for (id, incident) in uses {
            let [(forward, first), (other, second)] = incident.as_slice() else {
                return Err(refuse());
            };
            if forward == other || first == second {
                return Err(refuse());
            }
            let c = loft_circle(topo, id)?;
            if height(id, c)? == 0.0 {
                let circle = Circle3D::new(c.center(), self.normal, c.radius())?;
                limits.push(
                    Span::conic(&Conic::Circle(circle), 0.0, TAU),
                    first | second,
                );
            }
        }
        Ok(limits)
    }

    // Even reversible floating-point scaling can hide a tilt through
    // a cap. Test collinearity before normalizing the supplied direction.
    pub(super) fn exactly_parallel(&self, axis: Vec3) -> bool {
        let n = self.supplied_normal;
        remus_math::analytic_intersection::certified_on_axis(
            Point3::new(n.x(), n.y(), n.z()),
            Point3::new(0., 0., 0.),
            axis,
        )
    }

    // Only height ratios and signs are used. Keep the supplied normal's
    // scale throughout, including at the two ends of each band.
    fn loft_height(&self, center: Point3) -> Result<f64> {
        let round = center
            .0
            .into_iter()
            .zip(self.origin.0)
            .zip(self.normal.0)
            .map(|((c, o), n)| (c.abs() + o.abs()) * n.abs())
            .sum::<f64>()
            * (4.0 * f64::EPSILON);
        let refuse = || unsupported("unresolved loft station");
        if !round.is_finite() {
            return Err(refuse());
        }
        let residual = self.plane_residual(center)?;
        if round > Tolerance::new().linear {
            // An axial cut has just one subtraction and a scaling. An
            // exact difference and product contribute no rounding even
            // on a very tall band. Keep the model resolution check on
            // the stored coordinates as well as on the displacement.
            let mut axes = self
                .supplied_normal
                .0
                .into_iter()
                .enumerate()
                .filter(|&(_, n)| n != 0.);
            let (i, n) = axes.next().ok_or_else(refuse)?;
            let (c, o) = (center.0[i], self.origin.0[i]);
            let h = c - o;
            let tail = if c.abs() >= o.abs() {
                (c - h) - o
            } else {
                c - (h + o)
            };
            if axes.next().is_some()
                || [c, o, h]
                    .into_iter()
                    .any(|x| x.abs().next_up() - x.abs() > Tolerance::new().linear)
                || tail != 0.
                || h.mul_add(n, -residual) != 0.
            {
                return Err(refuse());
            }
        }
        Ok(residual)
    }
}

fn loft_circle(topo: &Topology, rim: EdgeId) -> Result<&Circle3D> {
    let edge = topo.edge(rim)?;
    let refuse = || unsupported("expected a complete circular loft rim");
    let EdgeCurve::Circle(c) = edge.curve() else {
        return Err(refuse());
    };
    if !edge.is_closed()
        || edge.trim() != Some((0.0, TAU))
        || !c.radius().is_finite()
        || c.radius() <= Tolerance::new().linear
        || topo.vertex(edge.start())?.point() != c.evaluate(0.0)
    {
        return Err(refuse());
    }
    Ok(c)
}

// Reconstruct the entire tensor product from its boundary authority.
// Matching just the two rim rows would also accept a bulge or twist.
fn loft_band(
    topo: &Topology,
    face: &Face,
    surface: &NurbsSurface,
    axis: Vec3,
) -> Result<[OrientedEdge; 2]> {
    let refuse = || unsupported("unqualified cubic loft band");
    let wire = topo.wire(face.outer_wire())?;
    let [end, down, start, up] = wire.edges() else {
        return Err(refuse());
    };
    if !face.inner_wires().is_empty()
        || !wire.is_closed()
        || down.edge() != up.edge()
        || !up.is_forward()
        || down.is_forward()
        || !end.is_forward()
        || start.is_forward()
    {
        return Err(refuse());
    }
    let seam = topo.edge(up.edge())?;
    let EdgeCurve::NurbsCurve(rail) = seam.curve() else {
        return Err(refuse());
    };
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    if seam.start() != topo.edge(start.edge())?.start()
        || seam.end() != topo.edge(end.edge())?.start()
        || seam.is_closed()
        || seam.trim() != Some((0.0, 1.0))
        || rail.degree() != 3
        || rail.knots() != knots
        || rail.weights() != [1.0; 4]
        || surface.degree_u() != 3
        || surface.knots_u() != knots
        || surface.degree_v() != 2
        || surface.weights().len() != 4
    {
        return Err(refuse());
    }
    let a = loft_circle(topo, start.edge())?;
    let b = loft_circle(topo, end.edge())?;
    let normal = if a.normal().dot(axis) < 0.0 {
        -axis
    } else {
        axis
    };
    let frame = Circle3D::new(a.center(), normal, a.radius())?;
    for c in [a, b] {
        if c.normal() != frame.normal()
            || c.u_axis() != frame.u_axis()
            || c.v_axis() != frame.v_axis()
        {
            return Err(refuse());
        }
    }
    let first = circle_to_nurbs(a, 0.0, TAU)?;
    let last = circle_to_nurbs(b, 0.0, TAU)?;
    let [p, q, r, s] = surface.control_points() else {
        return Err(refuse());
    };
    if surface.knots_v() != first.knots()
        || surface.weights().iter().any(|row| row != first.weights())
        || p != first.control_points()
        || s != last.control_points()
        || q.len() != p.len()
        || r.len() != p.len()
    {
        return Err(refuse());
    }
    let step = axis * ((s[0] - p[0]).dot(axis) / 3.0);
    if !step.length().is_finite()
        || step.length() <= Tolerance::new().linear / 3.0
        || rail.control_points() != [p[0], q[0], r[0], s[0]]
        || (0..p.len()).any(|j| q[j] != p[j] + step || r[j] != s[j] - step)
    {
        return Err(refuse());
    }
    Ok([*start, *end])
}

// A cylinder has no distinguished meridian. Work in space, cutting the
// physical trim twice: once with the section plane, and, to locate the
// inside of a closed section, with a plane through the cylinder axis.
// In either case a bounded face starts outside at the bottom of a ruling.
// As in analytic_intersection::CYL_CYL_FIT_TARGET. This bounds the search
// for the exact crossing. It never increases the section join tolerance.
// The marcher fits sphere-cylinder sections ten thousand times tighter.
const CYLINDER_FIT: f64 = 1e-6;

// A carrier whose implicit F = (|radial|² - r²)/2 has the radial vector as
// its gradient and a Hessian of norm one: an orthogonal projection for a
// cylinder, the identity for a sphere. The fitted-trim bounds rely on both.
#[derive(Clone, Copy)]
enum Carrier<'a> {
    Cylinder(&'a CylindricalSurface),
    Sphere(&'a SphericalSurface),
}

impl Carrier<'_> {
    fn origin(self) -> Point3 {
        match self {
            Self::Cylinder(c) => c.origin(),
            Self::Sphere(s) => s.center(),
        }
    }

    fn radius(self) -> f64 {
        match self {
            Self::Cylinder(c) => c.radius(),
            Self::Sphere(s) => s.radius(),
        }
    }

    // The gradient of F at a vector from the origin.
    fn radial(self, v: Vec3) -> Vec3 {
        match self {
            Self::Cylinder(c) => v - c.axis() * v.dot(c.axis()),
            Self::Sphere(_) => v,
        }
    }

    // A vector with the radial vector's dot products, for the Bernstein
    // bound. A cylinder keeps its rotated radial vector.
    fn rotated_radial(self, v: Vec3) -> Vec3 {
        match self {
            Self::Cylinder(c) => v.cross(c.axis()),
            Self::Sphere(_) => v,
        }
    }
}

// The trim of a cylinder or sphere face, cut by planes in space.
struct CarrierTrim<'a> {
    wall: Carrier<'a>,
    pieces: Vec<TrimPiece<'a>>,
    extent: f64,
    gap: f64,
}

// Positive-weight Bezier controls in homogeneous coordinates relative to
// the carrier origin. The only fitted trims admitted are intersections
// shared with a second cylinder or sphere. Their points are never section
// endpoints.
#[derive(Clone, Copy)]
struct Control {
    v: Vec3,
    w: f64,
}

impl Control {
    fn unit(v: Vec3) -> Self {
        Self { v, w: 1. }
    }

    fn mix(self, other: Self, t: f64) -> Self {
        Self {
            v: self.v + (other.v - self.v) * t,
            w: self.w + (other.w - self.w) * t,
        }
    }

    fn point(self) -> Vec3 {
        self.v * (1. / self.w)
    }
}

struct TrimPiece<'a> {
    edge_end: bool,
    // Whether the net runs the way the face's stored wire uses its edge.
    along: bool,
    uncertainty: Option<f64>,
    net: Vec<Control>,
    other: Option<Carrier<'a>>,
}

fn unresolved() -> crate::OperationsError {
    unsupported("unresolved section trim crossing")
}

impl<'a> CarrierTrim<'a> {
    fn read(topo: &'a Topology, face: &Face, wall: Carrier<'a>) -> Result<Self> {
        let mut uses = HashMap::new();
        for id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(id)?;
            if !wire.is_closed() || wire.edges().is_empty() {
                return Err(unresolved());
            }
            for (i, oe) in wire.edges().iter().enumerate() {
                let next = wire.edges()[(i + 1) % wire.edges().len()];
                if oe.oriented_end(topo.edge(oe.edge())?)
                    != next.oriented_start(topo.edge(next.edge())?)
                {
                    return Err(unresolved());
                }
                let (wire_id, bits) = uses.entry(oe.edge()).or_insert((id, 0_u8));
                let bit = if oe.is_forward() { 1 } else { 2 };
                if *wire_id != id || *bits & bit != 0 {
                    return Err(unresolved());
                }
                *bits |= bit;
            }
        }
        let mut trim = Self {
            wall,
            pieces: Vec::new(),
            extent: 0.,
            gap: 0.,
        };
        // Never reinterpret a rejected complete two-rim band (for
        // example two full rims wound alike) as a partial wall.
        let mut full_rims = 0;
        let mut neighbours = None;
        for (id, (_, bits)) in uses {
            let edge = topo.edge(id)?;
            let a = topo.vertex(edge.start())?.point();
            let b = topo.vertex(edge.end())?.point();
            let (lo, hi) = crate::authoritative_edge_domain(edge, "section trim")?;
            let curve = edge.curve();
            let tol = Tolerance::new().linear;
            for (t, p) in [(lo, a), (hi, b)] {
                let gap = (curve.evaluate_with_endpoints(t, a, b) - p).length();
                trim.gap = trim.gap.max(gap);
                if !gap.is_finite() || gap > tol {
                    return Err(unresolved());
                }
            }
            let base = wall.origin();
            let start = trim.pieces.len();
            // Circles and lines run from the start vertex to the end vertex.
            let mut forward = true;
            match curve {
                EdgeCurve::Line => {
                    let Carrier::Cylinder(cylinder) = wall else {
                        return Err(unresolved());
                    };
                    if (a - b).cross(cylinder.axis()).length() > tol || (a - b).length() <= tol {
                        return Err(unresolved());
                    }
                    trim.add(vec![Control::unit(a - base), Control::unit(b - base)], None)?;
                }
                EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                    if bits != 3
                        && edge.is_closed()
                        && matches!(curve, EdgeCurve::Circle(_))
                        && matches!(wall, Carrier::Cylinder(_))
                    {
                        full_rims += 1;
                    }
                    if (hi - lo).abs() > TAU + Tolerance::new().angular {
                        return Err(unresolved());
                    }
                    // Exact rational quadratic arcs of at most a quarter
                    // turn. Use the initial tangent, even for a tiny arc.
                    let count = ((hi - lo).abs() / (TAU / 4.)).ceil() as u32;
                    let mut from = lo;
                    for i in 1..=count {
                        let to = if i == count {
                            hi
                        } else {
                            lo + (hi - lo) * f64::from(i) / f64::from(count)
                        };
                        let (s, w) = ((to - from) * 0.5).sin_cos();
                        let tangent = match curve {
                            EdgeCurve::Circle(c) => c.tangent(from) * c.radius(),
                            EdgeCurve::Ellipse(e) => e.tangent(from),
                            EdgeCurve::Line
                            | EdgeCurve::NurbsCurve(_)
                            | EdgeCurve::Hyperbola(_)
                            | EdgeCurve::Parabola(_) => return Err(unresolved()),
                        };
                        let p = curve.evaluate_with_endpoints(from, a, b) - base;
                        let q = curve.evaluate_with_endpoints(to, a, b) - base;
                        trim.add(
                            vec![
                                Control::unit(p),
                                Control {
                                    v: p * w + tangent * s,
                                    w,
                                },
                                Control::unit(q),
                            ],
                            None,
                        )?;
                        from = to;
                    }
                }
                EdgeCurve::NurbsCurve(c) => {
                    if neighbours.is_none() {
                        neighbours = Some(carrier_neighbours(topo, face)?);
                    }
                    let other = neighbours
                        .as_ref()
                        .and_then(|edges| edges.get(&id))
                        .and_then(|c| *c)
                        .ok_or_else(unresolved)?;
                    trim.spline(c, lo.min(hi), lo.max(hi), other)?;
                    forward = lo < hi;
                }
                EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return Err(unresolved()),
            }
            // Opposite traversals glue the periodic chart. Validate both
            // endpoints and the carrier above, but do not count a seam.
            if bits == 3 {
                trim.pieces.truncate(start);
            } else {
                for piece in &mut trim.pieces[start..] {
                    piece.along = (bits == 1) == forward;
                }
                trim.pieces[start..]
                    .last_mut()
                    .ok_or_else(unresolved)?
                    .edge_end = true;
            }
        }
        if trim.pieces.is_empty()
            || wall.radius() <= Tolerance::new().linear
            || (full_rims == 2
                && face.inner_wires().is_empty()
                && topo.wire(face.outer_wire())?.edges().len() == 4)
        {
            return Err(unresolved());
        }
        Ok(trim)
    }

    // The fitted intersection engine writes polynomial cubics. Extract
    // each clipped span by blossoming its four active poles at a,a,a,
    // a,a,b, a,b,b and b,b,b, with no global knot-insertion pass.
    fn spline(
        &mut self,
        c: &remus_math::nurbs::NurbsCurve,
        lo: f64,
        hi: f64,
        other: Carrier<'a>,
    ) -> Result<()> {
        c.validate()?;
        let knots = c.knots();
        if c.degree() != 3
            || c.weights().iter().any(|&w| w.to_bits() != 1_f64.to_bits())
            || knots.windows(2).any(|k| k[0] > k[1])
        {
            return Err(unresolved());
        }
        let mut joint = c.evaluate(lo) - self.wall.origin();
        for k in 3..c.control_points().len() {
            let a = knots[k].max(lo);
            let b = knots[k + 1].min(hi);
            if a >= b {
                continue;
            }
            let mut net = Vec::with_capacity(4);
            for i in 0..4 {
                let mut work: [Vec3; 4] =
                    std::array::from_fn(|j| c.control_points()[k - 3 + j] - self.wall.origin());
                for level in 1..=3 {
                    let t = if level <= 3 - i { a } else { b };
                    for j in (level..=3).rev() {
                        let g = k - 3 + j;
                        // A shared knot must use exactly the same pole on
                        // both spans. Even at a unit factor the subtraction
                        // in a + (b - a) can erase low bits of b.
                        let right = knots[g + 4 - level];
                        if t.partial_cmp(&right) == Some(std::cmp::Ordering::Equal)
                            && knots[g] < right
                        {
                            continue;
                        }
                        let alpha = (t - knots[g]) / (right - knots[g]);
                        if !(0.0..=1.0).contains(&alpha) {
                            return Err(unresolved());
                        }
                        work[j] = work[j - 1] + (work[j] - work[j - 1]) * alpha;
                    }
                }
                net.push(Control::unit(work[3]));
            }
            self.gap = self.gap.max((joint - net[0].v).length());
            if self.gap > Tolerance::new().linear {
                return Err(unresolved());
            }
            joint = net[3].v;
            self.add(net, Some(other))?;
        }
        Ok(())
    }

    fn add(&mut self, net: Vec<Control>, other: Option<Carrier<'a>>) -> Result<()> {
        for c in &net {
            let extent = c.point().length();
            if !extent.is_finite() || c.w <= 0. {
                return Err(unresolved());
            }
            self.extent = self.extent.max(extent);
        }
        // CYL_CYL_FIT_TARGET in the intersection engine. Only its paired
        // spline uses the fit band. The section joins still use linear.
        let band = if other.is_some() {
            CYLINDER_FIT
        } else {
            Tolerance::new().linear
        };
        let residual = |wall: Carrier<'_>| {
            carrier_residual(&net, self.wall.origin() - wall.origin(), wall, band, 0)
                .ok_or_else(|| unsupported("trim leaves its carrier"))
        };
        let first = residual(self.wall)?;
        let uncertainty = match other {
            Some(b) => fit_reach(&net, self.wall, b, first, residual(b)?),
            None => Some(0.),
        };
        self.pieces.push(TrimPiece {
            net,
            other,
            uncertainty,
            edge_end: false,
            along: true,
        });
        Ok(())
    }

    // Each crossing carries the sign of the plane normal's component along
    // the stored wire there. Bracketing proves that sign at the root.
    fn crossings(&self, cut: &Cut) -> Result<Vec<(Point3, f64)>> {
        let base = self.wall.origin();
        let h = cut.planar_height(base)?;
        let guard = cut.height_roundoff(base) + 128. * f64::EPSILON * self.extent;
        let tol = Tolerance::new().linear;
        if !h.is_finite() || !guard.is_finite() || guard > tol {
            return Err(unresolved());
        }
        let mut hits = Vec::new();
        let mut joint = None;
        for piece in &self.pieces {
            let mut roots = Vec::new();
            let Some(uncertainty) = piece.uncertainty else {
                let (Carrier::Cylinder(wall), Some(Carrier::Cylinder(other))) =
                    (self.wall, piece.other)
                else {
                    return Err(unresolved());
                };
                let reach = node_reach(wall, other)?;
                let bound = guard + self.gap + reach;
                let away = |sign: f64| {
                    piece
                        .net
                        .iter()
                        .all(|c| sign * (cut.normal.dot(c.point()) + h) > bound)
                };
                if joint.is_some() || !(away(1.) || away(-1.)) {
                    return Err(unresolved());
                }
                continue;
            };
            // If independently rounded ends can straddle the plane,
            // neither side may claim the shared vertex on its own.
            trim_roots(
                &piece.net,
                cut.normal,
                h,
                guard + self.gap + uncertainty,
                0,
                &mut joint,
                &mut roots,
            )?;
            if piece.edge_end && joint.is_some() {
                return Err(unresolved());
            }
            for (v, direction) in roots {
                let p = if let Some(other) = piece.other {
                    common_root(self.wall, other, cut.normal, v, h)?
                } else {
                    base + v
                };
                if hits
                    .iter()
                    .any(|&(q, _): &(Point3, f64)| (q - p).length() <= tol)
                {
                    return Err(unresolved());
                }
                hits.push((p, if piece.along { direction } else { -direction }));
            }
        }
        if !hits.len().is_multiple_of(2) {
            return Err(unresolved());
        }
        Ok(hits)
    }

    // Cast from the interval into +infinity along its generator. The
    // auxiliary plane also sees the antipodal generator, excluded by dot.
    // A different interior point is equally decisive if this ray meets a
    // knot or a vertex. No probes are used to discover section intervals.
    fn contains(&self, p: Point3) -> Result<bool> {
        let wall = self.cylinder()?;
        let base = wall.origin();
        let axis = wall.axis();
        let tangent = axis.cross(p - base);
        let plane = Cut::new(base, tangent)?;
        let mut above = 0;
        let mut total = 0;
        for (hit, _) in self.crossings(&plane)? {
            if axis.cross(hit - base).dot(tangent) > 0. {
                let h = (hit - p).dot(axis);
                if h.abs() <= Tolerance::new().linear {
                    return Err(unresolved());
                }
                total += 1;
                if h > 0. {
                    above += 1;
                }
            }
        }
        if total % 2 != 0 {
            return Err(unresolved());
        }
        Ok(above % 2 == 1)
    }

    fn cylinder(&self) -> Result<&'a CylindricalSurface> {
        match self.wall {
            Carrier::Cylinder(c) => Ok(c),
            Carrier::Sphere(_) => Err(unresolved()),
        }
    }

    fn clip(&self, cut: &Cut, limits: &mut Limits) -> Result<()> {
        let wall = self.cylinder()?;
        let axis = wall.axis();
        let base = wall.origin();
        let axial = cut.normal.dot(axis);
        let tol = Tolerance::new().linear;
        let hits: Vec<_> = self.crossings(cut)?.into_iter().map(|(p, _)| p).collect();
        if axial.abs() <= 32. * f64::EPSILON {
            let offset = -cut.planar_height(base)?;
            let r = wall.radius();
            let round = cut.height_roundoff(base) + 32. * f64::EPSILON * self.extent;
            if (offset.abs() - r).abs() <= round {
                return Err(unresolved());
            }
            if offset.abs() > r {
                return if hits.is_empty() {
                    Ok(())
                } else {
                    Err(unresolved())
                };
            }
            let chord = axis.cross(cut.normal).normalize()?;
            let half = ((r - offset.abs()) * (r + offset.abs())).sqrt();
            if half <= tol || round * r / half > tol {
                return Err(unresolved());
            }
            for sign in [-1., 1.] {
                let foot = base + cut.normal * offset + chord * (sign * half);
                let mut levels = Vec::new();
                for &hit in &hits {
                    let side = (hit - base).dot(chord);
                    if side.abs() <= tol {
                        return Err(unresolved());
                    }
                    if side * sign > 0. {
                        let t = (hit - foot).dot(axis);
                        if (foot + axis * t - hit).length() > tol {
                            return Err(unresolved());
                        }
                        levels.push(t);
                    }
                }
                if !levels.len().is_multiple_of(2) {
                    return Err(unresolved());
                }
                levels.compact_sort_by(f64::total_cmp);
                for pair in levels.chunks_exact(2) {
                    limits.push(
                        Span::line(foot + axis * pair[0], foot + axis * pair[1]),
                        BOTH,
                    );
                }
            }
            return Ok(());
        }
        if (cut.height_roundoff(base) + 32. * f64::EPSILON * self.extent) / axial.abs() > tol {
            return Err(unresolved());
        }
        let curve = cut.cylinder_conic(wall, axial)?;
        let full = Span::conic(&curve, 0., TAU);
        let arc = full.arc.as_ref().ok_or_else(unresolved)?;
        let mut angles = Vec::new();
        for hit in hits {
            let (u, v) = arc.chart(hit);
            let t = v.atan2(u);
            if (arc.at(t) - hit).length() > tol {
                return Err(unresolved());
            }
            angles.push(t);
        }
        angles.compact_sort_by(f64::total_cmp);
        if angles.is_empty() {
            angles.push(0.);
        }
        angles.push(angles[0] + TAU);
        // Every certified crossing changes parity. Determine which arcs
        // survive with one axial query on the widest interval.
        let i = angles
            .windows(2)
            .enumerate()
            .max_by(|(_, a), (_, b)| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))
            .map(|(i, _)| i)
            .ok_or_else(unresolved)?;
        let inside = [0.5, 0.375, 0.625, 0.25, 0.75]
            .into_iter()
            .find_map(|f| {
                self.contains(arc.at(angles[i] + (angles[i + 1] - angles[i]) * f))
                    .ok()
            })
            .ok_or_else(unresolved)?;
        for (j, w) in angles.windows(2).enumerate() {
            if inside == (i % 2 == j % 2) {
                limits.push(Span::conic(&curve, w[0], w[1]), BOTH);
            }
        }
        Ok(())
    }
}

// Only another use in this shell can supply the second equation of a
// fitted intersection. Unrelated bodies can coexist in the same arena.
fn carrier_neighbours<'a>(
    topo: &'a Topology,
    face: &Face,
) -> Result<HashMap<EdgeId, Option<Carrier<'a>>>> {
    let mut shells = topo.shells().iter().filter(|(_, shell)| {
        shell
            .faces()
            .iter()
            .any(|&id| topo.face(id).is_ok_and(|f| std::ptr::eq(f, face)))
    });
    let (_, shell) = shells.next().ok_or_else(unresolved)?;
    if shells.next().is_some() {
        return Err(unresolved());
    }
    let mut edges = HashMap::new();
    for &id in shell.faces() {
        let neighbour = topo.face(id)?;
        if std::ptr::eq(neighbour, face) {
            continue;
        }
        let wall = match neighbour.surface() {
            FaceSurface::Cylinder(c) => Some(Carrier::Cylinder(c)),
            FaceSurface::Sphere(s) => Some(Carrier::Sphere(s)),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_) => None,
        };
        for oe in topo.face_oriented_edges(id)? {
            edges
                .entry(oe.edge())
                .and_modify(|c| *c = None)
                .or_insert(wall);
        }
    }
    Ok(edges)
}

fn split_net(net: &[Control]) -> (Vec<Control>, Vec<Control>) {
    let mut left = net.to_vec();
    let mut right = net.to_vec();
    let n = net.len() - 1;
    for level in 1..=n {
        for i in (level..=n).rev() {
            left[i] = left[i - 1].mix(left[i], 0.5);
        }
        right[n - level] = left[n];
    }
    (left, right)
}

// The radial implicit is a Bernstein product of degree 2n. Its coefficient
// at k divided by that of w² is a weighted mean over i+j=k. Bounding all
// these ratios bounds squared radius over the entire rational span.
fn carrier_residual(
    net: &[Control],
    delta: Vec3,
    wall: Carrier<'_>,
    band: f64,
    depth: u32,
) -> Option<f64> {
    let n = net.len() - 1;
    let row = match n {
        1 => [1., 1., 0., 0.],
        2 => [1., 2., 1., 0.],
        3 => [1., 3., 3., 1.],
        _ => return None,
    };
    let r = wall.radius();
    let mut radial = [Vec3::new(0., 0., 0.); 4];
    let mut extent = r + delta.length();
    for (i, c) in net.iter().enumerate() {
        radial[i] = wall.rotated_radial(delta + c.point());
        extent = extent.max(c.point().length());
    }
    let round = 128. * f64::EPSILON * extent;
    let remaining = band - round;
    let mut bound = 0_f64;
    if remaining <= 0. || r <= band {
        return None;
    }
    for k in 0..=2 * n {
        let mut err = 0.;
        let mut weight = 0.;
        for i in k.saturating_sub(n)..=n.min(k) {
            let j = k - i;
            let w = row[i] * row[j] * net[i].w * net[j].w;
            err += w * (radial[i].dot(radial[j]) - r * r);
            weight += w;
        }
        if !err.is_finite() || err.abs() > weight * remaining * (2. * r - remaining) {
            if k == 0 || k == 2 * n || depth >= 8 {
                return None;
            }
            let (a, b) = split_net(net);
            let left = carrier_residual(&a, delta, wall, band, depth + 1)?;
            let right = carrier_residual(&b, delta, wall, band, depth + 1)?;
            return Some(left.max(right));
        }
        bound = bound.max(err.abs() / weight);
    }
    // Bound the residual of (|radial|² - r²)/2 including rounding.
    Some(0.5 * bound + round * (r + band))
}

// A radial error on each wall is not a distance to their intersection.
// Freeze the two squared-radius equations in the plane of their gradients
// at any spline point. The inverse columns have lengths |y|/|x × y| and
// |x|/|x × y|. Lower-bound the denominator throughout the span by projecting
// all pairs of radial controls onto one direction (positive convex weights).
// Each Hessian has norm one. If the inverse norm times twice the initial
// correction bound is below one, the frozen Newton map contracts that ball
// into itself. Its radius also bounds the change in any unit plane height.
fn fit_reach(
    net: &[Control],
    a: Carrier<'_>,
    b: Carrier<'_>,
    first: f64,
    second: f64,
) -> Option<f64> {
    let delta = a.origin() - b.origin();
    let x = |c: Control| a.radial(c.point());
    let y = |c: Control| b.radial(c.point() + delta);
    let direction = x(net[0]).cross(y(net[0])).normalize().ok()?;
    let mut lower = f64::INFINITY;
    let mut extent = delta.length();
    for &i in net {
        extent = extent.max(i.point().length());
        for &j in net {
            lower = lower.min(direction.dot(x(i).cross(y(j))));
        }
    }
    let r = a.radius() + CYLINDER_FIT;
    let s = b.radius() + CYLINDER_FIT;
    lower -= 128. * f64::EPSILON * (extent + r + s) * (r + s);
    let reach = 2. * (s * first + r * second) / lower;
    if lower <= 0. || !reach.is_finite() || reach * (r + s) >= lower {
        return None;
    }
    Some(reach)
}

// At a node the two gradients can be parallel. We only need to discard
// such a span if it is far from the plane. Use the common normal of the
// axes as one coordinate q in both radial disks. Clamping q to the
// overlap of the two diameter intervals costs at most the radial band.
// On either wall the other radial coordinate x then satisfies
// |x² - x_exact²| <= 4 (r + band) band. Keep its sign. Inverting the
// two remaining coordinates costs at most 1/sin(angle) per coordinate.
// This coarser enclosure cannot qualify a crossing.
fn node_reach(a: &CylindricalSurface, b: &CylindricalSurface) -> Result<f64> {
    let axis = a.axis().cross(b.axis());
    let delta = a.origin() - b.origin();
    let round = 128. * f64::EPSILON;
    let sine = axis.length() - round;
    if sine <= 0.
        || axis.dot(delta).abs() + round * delta.length() >= sine * (a.radius() + b.radius())
    {
        return Err(unresolved());
    }
    let width = |r: f64| 2. * ((r + CYLINDER_FIT) * CYLINDER_FIT).sqrt();
    Ok(CYLINDER_FIT + (width(a.radius()) + width(b.radius())) / sine)
}

// Signed plane heights are Bernstein coefficients after multiplication
// by the positive weights. A strict hull miss proves absence. A bracket
// with strictly monotone numerator proves one transverse root. Subdivide
// all other cases, refusing tangencies or unresolved endpoints.
fn trim_roots(
    net: &[Control],
    normal: Vec3,
    h: f64,
    guard: f64,
    depth: u32,
    joint: &mut Option<(Vec3, f64)>,
    hits: &mut Vec<(Vec3, f64)>,
) -> Result<()> {
    let height = |c: Control| c.v.dot(normal) + c.w * h;
    let n = net.len() - 1;
    let first = height(net[0]);
    let last = height(net[n]);
    let start = first.abs() <= guard;
    let end = last.abs() <= guard;
    if start != joint.is_some() {
        return Err(unresolved());
    }
    if net.iter().all(|&c| height(c) > guard) || net.iter().all(|&c| height(c) < -guard) {
        return Ok(());
    }
    if depth >= 36 || net.iter().all(|&c| height(c).abs() <= guard) {
        return Err(unresolved());
    }
    let direction = (last - first).signum();
    if net
        .windows(2)
        .all(|w| (height(w[1]) - height(w[0])) * direction > 2. * guard)
    {
        // Across an artificial split require a continuous bracket with
        // the same strict slope on both sides. Assign a zero to the
        // nonnegative half so that only one side emits the root.
        if let Some((v, slope)) = joint.take()
            && (v != net[0].point() || slope * direction < 0.)
        {
            return Err(unresolved());
        }
        if end {
            *joint = Some((net[n].point(), direction));
        }
        if (first < 0.) == (last < 0.) {
            return Ok(());
        }
        let mut low = 0.;
        let mut high = 1.;
        let mut p = net[0];
        for _ in 0..56 {
            let t = f64::midpoint(low, high);
            let mut work = [net[0]; 4];
            work[..=n].copy_from_slice(net);
            for k in (1..=n).rev() {
                for j in 0..k {
                    work[j] = work[j].mix(work[j + 1], t);
                }
            }
            p = work[0];
            if (height(p) < 0.) == (first < 0.) {
                low = t;
            } else {
                high = t;
            }
        }
        hits.push((p.point(), direction));
        return Ok(());
    }
    let (left, right) = split_net(net);
    trim_roots(&left, normal, h, guard, depth + 1, joint, hits)?;
    trim_roots(&right, normal, h, guard, depth + 1, joint, hits)
}

// Refine the isolated spline crossing on the actual two walls, in the
// cutting plane. For F=(|radial|²-r²)/2 each Hessian has norm one.
// The inverse rows below map the two residuals back into the plane.
// On the fit ball, the frozen Newton map must be a contraction into
// itself, proving existence and uniqueness before accepting a correction.
fn common_root(a: Carrier<'_>, b: Carrier<'_>, n: Vec3, v: Vec3, h: f64) -> Result<Point3> {
    let delta = a.origin() - b.origin();
    let radial = |v: Vec3, c: Carrier<'_>| c.radial(v);
    let mut p = v - n * (h + n.dot(v));
    let x = radial(p, a);
    let y = radial(p + delta, b);
    let det = n.dot(x.cross(y));
    if !det.is_finite() || det == 0. {
        return Err(unresolved());
    }
    let u = y.cross(n) * (1. / det);
    let w = n.cross(x) * (1. / det);
    let inv = u.length() + w.length();
    let correction = |p: Vec3| {
        let residual = |r: Vec3, radius: f64| (r.dot(r) - radius * radius) * 0.5;
        u * residual(radial(p, a), a.radius()) + w * residual(radial(p + delta, b), b.radius())
    };
    let reach = CYLINDER_FIT;
    let round = 64. * f64::EPSILON * (p.length() + delta.length() + a.radius() + b.radius());
    if !round.is_finite()
        || round > Tolerance::new().linear
        || !inv.is_finite()
        || inv * reach >= 0.5
        || correction(p).length()
            + round * (1. + inv * (a.radius() + b.radius()))
            + inv * reach * reach * 0.5
            >= reach
    {
        return Err(unresolved());
    }
    for _ in 0..8 {
        let step = correction(p);
        p -= step;
        if step.length() <= round {
            return Ok(a.origin() + p);
        }
    }
    Err(unresolved())
}

#[cfg(test)]
#[test]
#[allow(clippy::unwrap_used)]
fn exact_axial_arithmetic_still_requires_resolved_coordinates() {
    let z = Vec3::new(0., 0., 1.);
    let cut = Cut::new(Point3::new(0., 0., 0.), z).unwrap();
    assert!(matches!(
        cut.loft_height(Point3::new(0., 0., 2.0_f64.powi(30))),
        Err(crate::OperationsError::Unsupported { .. })
    ));
}

#[cfg(test)]
#[test]
#[allow(clippy::unwrap_used)]
fn transverse_root_at_fitted_knot_with_cancelling_poles() {
    // Near x=2, z=1.5 both walls have a common tangent along y.
    // A triple knot stores the shared point directly. Interpolating
    // to it from -1e-4 can erase its last significant bit.
    let o = Point3::new(0., 0., 0.);
    let y = Vec3::new(0., 1., 0.);
    let wall = CylindricalSurface::new(o, Vec3::new(0., 0., 1.), 2.).unwrap();
    let other = CylindricalSurface::new(o, Vec3::new(1., 0., 0.), 1.5).unwrap();
    let mut trim = CarrierTrim {
        wall: Carrier::Cylinder(&wall),
        pieces: Vec::new(),
        extent: 0.,
        gap: 0.,
    };
    let h = 1e-4_f64.next_up() - 1e-4;
    let h = h * 0.75;
    for x in [-2., 2.] {
        let controls = [-0.0003, -0.0002, -0.0001, h, 0.0001, 0.0002, 0.0003]
            .into_iter()
            .map(|v| Point3::new(x, v, 1.5))
            .collect();
        let c = remus_math::nurbs::NurbsCurve::new(
            3,
            vec![0., 0., 0., 0., 0.5, 0.5, 0.5, 1., 1., 1., 1.],
            controls,
            vec![1.; 7],
        )
        .unwrap();
        trim.spline(&c, 0., 1., Carrier::Cylinder(&other)).unwrap();
        trim.pieces.last_mut().unwrap().edge_end = true;
    }
    for n in [y, -y] {
        let hits = trim.crossings(&Cut::new(o + y * h, n).unwrap()).unwrap();
        assert_eq!(hits.len(), 2);
        for ((p, _), x) in hits.into_iter().zip([-2., 2.]) {
            assert!((p - Point3::new(x, h, 1.5)).length() < 1e-12);
        }
    }
}

// A plane cuts the affine image of a unit sphere in the image of a
// circle. Its two radius vectors need not be perpendicular. Keep them
// as vectors for the Jacobian and bound chord error by their joint norm.
pub(super) struct EllipsoidCut {
    center: Point3,
    a: Vec3,
    b: Vec3,
    uncertainty: f64,
}

impl EllipsoidCut {
    pub(super) fn area(&self) -> f64 {
        std::f64::consts::PI * self.a.cross(self.b).length()
    }

    pub(super) fn sample(&self, tolerance: f64) -> Result<Vec<Vec<Point3>>> {
        if self.a == Vec3::new(0., 0., 0.) {
            return Ok(Vec::new());
        }
        // The second derivative is -a cos(t) - b sin(t). Subtract the
        // model and evaluation bounds before spending the chord budget.
        let budget = tolerance - self.uncertainty;
        let radius = self.a.length().hypot(self.b.length());
        let count = (TAU * (radius / (8. * budget)).sqrt()).ceil().max(4.);
        if budget <= 0. || count > super::MAX_CHORD_SEGMENTS as f64 {
            return Err(unsupported(
                "ellipsoid section exceeds chord or precision budget",
            ));
        }
        let mut points = Vec::with_capacity(count as usize + 1);
        for i in 0..count as usize {
            let (sin, cos) = (TAU * (i as f64 / count)).sin_cos();
            points.push(self.center + self.a * cos + self.b * sin);
        }
        points.push(points[0]);
        Ok(vec![points])
    }
}

// A 3D rail cannot certify a conflicting trim in parameter space.
// For a clamped spline with positive weights, monotone ordinates give
// a monotone trace. Reject internal breaks, folds and shortened domains.
#[allow(clippy::float_cmp)] // Clamped knots and isoparametric poles require exact identity.
fn whole_meridian(pc: &remus_topology::pcurve::PCurve, u: f64, (v0, v1): (f64, f64)) -> bool {
    use remus_math::{curves2d::Curve2D, vec::Point2};
    let (p, q) = (Point2::new(u, v0), Point2::new(u, v1));
    let (a, b) = (pc.t_start(), pc.t_end());
    let complete = |r, s| (r, s) == (p, q) || (r, s) == (q, p);
    match pc.curve() {
        Curve2D::Line(line) => {
            line.tangent(a).x() == 0. && complete(pc.evaluate(a), pc.evaluate(b))
        }
        Curve2D::Nurbs(n) => {
            let poles = n.control_points();
            let k = n.knots();
            let d = n.degree();
            let (lo, hi) = n.domain();
            let last = poles.len() - 1;
            let rising = poles[0] == p;
            // NurbsCurve2D returns its first pole when the weight sum
            // falls below EPSILON. Keep the entire positive-weight
            // convex combination clear of this cutoff and overflow.
            let scale = u.abs().max(v0.abs()).max(v1.abs()).max(1.);
            // Allow for rounding at every basis recursion level and
            // in the final positive sum, relative to the cutoff.
            let levels = f64::from(u32::try_from(d + 1).unwrap_or(u32::MAX));
            let roundoff = 64. * levels * f64::EPSILON;
            let safe_weights = (f64::EPSILON / (1. - roundoff))..=(f64::MAX / 2. / scale);
            d > 0
                && ((a, b) == (lo, hi) || (b, a) == (lo, hi))
                && k[..=d].iter().all(|&v| v == lo)
                && k[poles.len()..].iter().all(|&v| v == hi)
                && k[1..k.len() - 1]
                    .windows(d + 1)
                    .all(|span| span[0] < span[d])
                && k.windows(2)
                    .all(|w| w[0] == w[1] || (w[1] - w[0]).is_normal())
                && n.weights().iter().all(|w| safe_weights.contains(w))
                && complete(poles[0], poles[last])
                && poles.iter().all(|pt| pt.x() == u)
                && poles.windows(2).all(|w| {
                    if rising {
                        w[0].y() < w[1].y()
                    } else {
                        w[0].y() > w[1].y()
                    }
                })
        }
        Curve2D::Circle(_) | Curve2D::Ellipse(_) => false,
    }
}

// Each quadrant must use the two complete meridians of its carrier.
// Edge identity then gives a single cycle, independent of shell order.
fn polar_quadrant(topo: &Topology, id: FaceId) -> Option<(EdgeId, EdgeId, &NurbsSurface)> {
    let f = topo.face(id).ok()?;
    let FaceSurface::Nurbs(s) = f.surface() else {
        return None;
    };
    let w = topo.wire(f.outer_wire()).ok()?;
    let [a, b] = w.edges() else { return None };
    if !w.is_closed()
        || f.is_reversed()
        || !f.inner_wires().is_empty()
        || a.is_forward() == b.is_forward()
        || a.edge() == b.edge()
        || s.degree_u() != 2
        || s.degree_v() != 2
        || s.control_points().len() != 3
        || s.control_points()[0].len() != 5
    {
        return None;
    }
    let (left, right) = if a.is_forward() {
        (b.edge(), a.edge())
    } else {
        (a.edge(), b.edge())
    };
    for (i, rail) in [(0, left), (2, right)] {
        let e = topo.edge(rail).ok()?;
        let EdgeCurve::NurbsCurve(c) = e.curve() else {
            return None;
        };
        if let Some(pc) = topo.pcurve_oriented(rail, id, rail == right) {
            let (u0, u1) = s.domain_u();
            if !whole_meridian(pc, if rail == left { u0 } else { u1 }, s.domain_v()) {
                return None;
            }
        }
        if e.strict_domain().ok()? != s.domain_v()
            || c.degree() != 2
            || c.knots() != s.knots_v()
            || c.weights() != s.weights()[i]
            || c.control_points() != s.control_points()[i]
        {
            return None;
        }
    }
    // The two v quarters may have different speeds. Require complete
    // Bezier spans with a double internal knot and clamped ends.
    let ku = s.knots_u();
    let kv = s.knots_v();
    // Basis evaluation divides by each nonempty span. Require finite
    // reciprocals and a representable interior before using the net.
    let usable = |a: f64, b: f64| {
        let span = b - a;
        let mid = a.midpoint(b);
        span.is_finite() && span.recip().is_finite() && a < mid && mid < b
    };
    if !usable(ku[0], ku[5])
        || !usable(kv[0], kv[3])
        || !usable(kv[3], kv[7])
        || ku != [ku[0], ku[0], ku[0], ku[5], ku[5], ku[5]]
        || kv != [kv[0], kv[0], kv[0], kv[3], kv[3], kv[7], kv[7], kv[7]]
    {
        return None;
    }
    Some((left, right, s))
}

impl Cut {
    /// Recognize the tensor product by its entire control net. A matching
    /// equator, two poles or a set of sampled points alone cannot qualify it.
    pub(super) fn ellipsoid(
        &self,
        topo: &Topology,
        solid: super::SolidId,
    ) -> Result<Option<EllipsoidCut>> {
        let body = topo.solid(solid)?;
        if !body.inner_shells().is_empty() {
            return Ok(None);
        }
        let shell = topo.shell(body.outer_shell())?;
        let [f0, f1, f2, f3] = shell.faces() else {
            return Ok(None);
        };
        if shell.body_class() != super::BodyClass::Solid {
            return Ok(None);
        }
        let Some(first) = polar_quadrant(topo, *f0) else {
            return Ok(None);
        };
        let [Some(second), Some(third), Some(fourth)] =
            [*f1, *f2, *f3].map(|id| polar_quadrant(topo, id))
        else {
            return Ok(None);
        };
        let mut pieces = [first, second, third, fourth];
        for i in 1..4 {
            let Some(j) = (i..4).find(|&j| pieces[j].0 == pieces[i - 1].1) else {
                return Ok(None);
            };
            pieces.swap(i, j);
        }
        let initial = topo.edge(first.0)?;
        if pieces[3].1 != first.0 || initial.start() == initial.end() {
            return Ok(None);
        }
        let net = first.2.control_points();
        let bottom = net[0][0];
        let top = net[0][4];
        let z = (top - bottom) * 0.5;
        let center = bottom + z;
        let x = net[0][2] - center;
        let y = net[2][2] - center;
        let scale = (x.length_squared() + y.length_squared() + z.length_squared()).sqrt();
        let det = x.cross(y).dot(z);
        let linear = Tolerance::new().linear;
        // Poorly conditioned maps magnify small trim and evaluation errors.
        if !(scale.is_finite() && scale > linear && det > 1e-3 * scale.powi(3)) {
            return Ok(None);
        }
        let placement = center.0.into_iter().map(f64::abs).fold(scale, f64::max);
        let rounding = 64. * f64::EPSILON * placement;
        if rounding > linear {
            return Ok(None);
        }
        for (id, pole) in [(initial.start(), bottom), (initial.end(), top)] {
            let v = topo.vertex(id)?;
            if (v.point() - pole).length() > v.tolerance().min(linear) {
                return Ok(None);
            }
        }
        let mut error = 0.0_f64;
        let equator = [x, y, -x, -y];
        let weight = std::f64::consts::FRAC_1_SQRT_2;
        for (i, (left, _, s)) in pieces.iter().enumerate() {
            let rail = topo.edge(*left)?;
            if rail.start() != initial.start()
                || rail.end() != initial.end()
                || pieces[..i].iter().any(|p| p.0 == *left)
            {
                return Ok(None);
            }
            let a = equator[i];
            let b = equator[(i + 1) % 4];
            for (j, vec) in [a, a + b, b].into_iter().enumerate() {
                let row = [bottom, bottom + vec, center + vec, top + vec, top];
                for (k, p) in row.into_iter().enumerate() {
                    let expected = match (j % 2, k % 2) {
                        (0, 0) => 1.,
                        (1, 1) => weight * weight,
                        _ => weight,
                    };
                    let dw = (s.weights()[j][k] - expected).abs();
                    let residual = (s.control_points()[j][k] - p).length();
                    if !(dw <= 4. * f64::EPSILON && residual <= rounding) {
                        return Ok(None);
                    }
                    // Positive weights >= 1/2. Bound the change in the
                    // weighted average by pole error and weight perturbation.
                    error = error.max(residual + 8. * scale * dw);
                }
            }
        }
        crate::preflight_face_edge_domains(topo, shell.faces(), "solid section")?;
        let map = |v: Vec3| x * v.x() + y * v.y() + z * v.z();
        let normal = Vec3::new(x.dot(self.normal), y.dot(self.normal), z.dot(self.normal));
        let extent = normal.length();
        let height = -self.planar_height(center)?;
        let gap = extent - height.abs();
        let uncertainty = error + rounding + self.height_roundoff(center);
        if !height.is_finite() || !uncertainty.is_finite() {
            return Err(unsupported("unresolved ellipsoid displacement"));
        }
        if gap < -uncertainty {
            return Ok(Some(EllipsoidCut {
                center,
                a: Vec3::new(0., 0., 0.),
                b: Vec3::new(0., 0., 0.),
                uncertainty,
            }));
        }
        if gap <= uncertainty {
            return Err(unsupported("unresolved ellipsoid section at tangency"));
        }
        // Pull the plane back to the unit sphere, then map the circular
        // section to world space. Use the smaller gap to avoid 1-h² loss.
        let n = normal.normalize()?;
        let basis = Circle3D::new(center, n, 1.)?;
        let radius = (gap / extent * (1. + height.abs() / extent)).sqrt();
        let propagated = uncertainty * (1. + 2. * scale / (extent * radius));
        if !propagated.is_finite() || propagated > linear {
            return Err(unsupported("unresolved ellipsoid section placement"));
        }
        Ok(Some(EllipsoidCut {
            center: center + map(n) * (height / extent),
            a: map(basis.u_axis()) * radius,
            b: map(basis.v_axis()) * radius,
            uncertainty: propagated,
        }))
    }
}
