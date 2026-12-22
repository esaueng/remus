//! Material relations and assembly witnesses for caps of one ball.
//! Caps with crossing rims must meet along the chord of
//! their two base discs. The lens can be too thin to classify its pieces:
//! keeping the whole blank, or selecting a disc from only one of the two
//! operands, then passes closure but loses the cut.

use remus_math::aabb::Aabb3;
use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::det_hash::DetHashSet;
use remus_math::surfaces::SphericalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::error::AlgoError;

struct Cap<'a> {
    rim: &'a Circle3D,
    axis: Vec3,
    plane_offset: f64,
    plane: &'a FaceSurface,
    sphere: &'a SphericalSurface,
}

/// One planar disc (possibly split at seams), closed by patches of one sphere.
fn cap(topo: &Topology, solid: SolidId, tol: Tolerance) -> Option<Cap<'_>> {
    let solid = topo.solid(solid).ok()?;
    if !solid.inner_shells().is_empty() {
        return None;
    }
    cap_faces(topo, topo.shell(solid.outer_shell()).ok()?.faces(), tol)
}

/// Geometry of a complete spherical cap, using the same rim and patch
/// checks as [`cap_relation`]. The axis points into the retained half-ball.
#[must_use]
pub fn cap_geometry(
    topo: &Topology,
    solid: SolidId,
    tol: Tolerance,
) -> Option<(&SphericalSurface, &Circle3D, Vec3)> {
    let c = cap(topo, solid, tol)?;
    Some((c.sphere, c.rim, c.axis))
}

fn cap_faces<'a>(topo: &'a Topology, faces: &[FaceId], tol: Tolerance) -> Option<Cap<'a>> {
    // A spherical seam may split a patch, but an edge cannot be an
    // interior loop of *both* patches. Such a pair punches out material
    // even when its uses have opposite orientations and the disc matches.
    let mut holes = DetHashSet::default();
    let mut disc = None;
    let mut sphere: Option<&SphericalSurface> = None;
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        match face.surface() {
            FaceSurface::Plane { .. } if disc.is_none() => disc = Some(fid),
            FaceSurface::Sphere(s) => {
                if face.is_reversed() || sphere.is_some_and(|other| !same_ball(s, other, tol)) {
                    return None;
                }
                for &wire in face.inner_wires() {
                    for edge in topo.wire(wire).ok()?.edges() {
                        if !holes.insert(edge.edge()) {
                            return None;
                        }
                    }
                }
                sphere = Some(s);
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_) => return None,
        }
    }
    let sphere = sphere?;
    let disc = disc?;
    let face = topo.face(disc).ok()?;
    if !face.inner_wires().is_empty() {
        return None;
    }
    let rim = disc_circle(topo, face, sphere, tol)?;
    let FaceSurface::Plane { d, .. } = *face.surface() else {
        return None;
    };
    let axis = -face.effective_plane_normal()?;
    let plane_offset = if face.is_reversed() { d } else { -d };
    if axis.cross(rim.normal()).length() > tol.angular {
        return None;
    }
    Some(Cap {
        rim,
        axis,
        plane_offset,
        plane: face.surface(),
        sphere,
    })
}

fn disc_circle<'a>(
    topo: &'a Topology,
    face: &remus_topology::face::Face,
    sphere: &SphericalSurface,
    tol: Tolerance,
) -> Option<&'a Circle3D> {
    let mut rim: Option<&Circle3D> = None;
    let mut turn = 0.0;
    for oe in topo.wire(face.outer_wire()).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        if rim.is_some_and(|r| {
            (r.center() - c.center()).length() > tol.linear
                || (r.radius() - c.radius()).abs() > tol.linear
                || r.normal().cross(c.normal()).length() > tol.angular
        }) {
            return None;
        }
        let (a, b) = edge.strict_domain().ok()?;
        turn += (b - a).abs();
        rim = Some(c);
    }
    let rim = rim?;
    let lift = rim.center() - sphere.center();
    // This is a closure test in model units. At a far placement the
    // independently projected arc ends can differ by ulps of position.
    if (turn - std::f64::consts::TAU).abs() * rim.radius() > tol.linear
        || lift.cross(rim.normal()).length() > tol.linear
        || (lift.length().hypot(rim.radius()) - sphere.radius()).abs() > tol.linear
    {
        return None;
    }
    Some(rim)
}

fn same_ball(a: &SphericalSurface, b: &SphericalSurface, tol: Tolerance) -> bool {
    (a.center() - b.center()).length() <= tol.linear
        && (a.radius() - b.radius()).abs() <= tol.linear
}

impl Cap<'_> {
    fn angle(&self) -> f64 {
        let height = self.height(self.axis);
        self.rim.radius().atan2(height)
    }

    // A translated plane and a separately translated rim can disagree
    // even if the reconstructed angular radius looks exactly tangent.
    // Recover the stored plane height with product and sum residuals.
    fn plane_height(&self, c: Point3) -> f64 {
        let n = self.axis;
        let (mut h, mut residual) = (self.plane_offset, 0.0);
        for (x, y) in [(n.x(), c.x()), (n.y(), c.y()), (n.z(), c.z())] {
            let product = -x * y;
            let sum = h + product;
            let part = sum - h;
            residual += (-x).mul_add(y, -product) + ((h - (sum - part)) + (product - part));
            h = sum;
        }
        h + residual
    }

    fn contact_height_agrees(&self, round: f64) -> bool {
        let c = self.sphere.center();
        let n = self.axis;
        let height = self.height(n);
        let budget = round * self.sphere.radius();
        (self.plane_height(c) - height).abs() <= budget
            && ((self.rim.center() - c).dot(n) - height).abs() <= budget
    }

    fn height(&self, axis: Vec3) -> f64 {
        let radius = self.sphere.radius();
        let h = (self.rim.center() - self.sphere.center()).dot(axis);
        let r = self.rim.radius();
        if h.abs() > 0.5 * radius && r < radius {
            ((radius - r) * (radius + r)).sqrt().copysign(h)
        } else {
            h
        }
    }
}

/// Relative material regions of two caps cut from the same ball.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CapRelation {
    /// A clear gap between the caps.
    Separate,
    /// Two caps of one ball meet at a single external point.
    ExternalContact,
    /// A near contact that cannot be distinguished from an overlap.
    UnresolvedContact,
    /// A is strictly inside B, sharing only the spherical carrier.
    AInsideB,
    /// B is strictly inside A, sharing only the spherical carrier.
    BInsideA,
}

/// Classify full caps independently of the number and frames of the patches.
///
/// Angular radii and axis separation determine the relation of full
/// spherical caps.
/// Never infer a material relation just from the absence of a crossing on
/// one such patch.
#[must_use]
pub fn cap_relation(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    tol: Tolerance,
) -> Option<CapRelation> {
    let left = parts(topo, a, tol, false)?;
    let right = parts(topo, b, tol, false)?;
    component_relation(&left, &right, tol)
}

struct Parts<'a> {
    caps: Vec<Cap<'a>>,
    others: Vec<Option<Aabb3>>,
}

// On a bounded plane or cylinder every point lies on a line segment
// between boundary points (use a ruling on a cylinder). Bound the whole
// boundary curve, including the interior of a closed rim. A sphere or
// torus can bulge beyond every boundary point, so use the full carrier.
fn component_bounds(topo: &Topology, component: &[FaceId]) -> Option<Aabb3> {
    use crate::pave_filler::helpers::{conservative_curve_aabb, coordinate_slack};
    let mut bounds = None;
    let mut include = |b: Aabb3| bounds = Some(bounds.map_or(b, |a: Aabb3| a.union(b)));
    for &id in component {
        match topo.face(id).ok()?.surface() {
            FaceSurface::Sphere(s) => include(s.aabb()),
            FaceSurface::Torus(t) => include(t.aabb()),
            FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) => {
                for eid in remus_topology::explorer::face_edges(topo, id).ok()? {
                    let e = topo.edge(eid).ok()?;
                    include(conservative_curve_aabb(
                        e.curve(),
                        topo.vertex(e.start()).ok()?.point(),
                        topo.vertex(e.end()).ok()?.point(),
                    )?);
                }
            }
            FaceSurface::Cone(_) | FaceSurface::Nurbs(_) => return None,
        }
    }
    let b = bounds?;
    let slack = coordinate_slack(b);
    slack.is_finite().then(|| b.expanded(slack))
}

// A component inside the carrier ball can still be behind the base.
// The corner with greatest inward projection must clear both the stored
// plane and every point of the rim, even at a translated placement.
fn behind_base(bb: Aabb3, cap: &Cap<'_>, tol: Tolerance) -> bool {
    let n = cap.axis;
    let support = Point3::new(
        if n.x() > 0.0 { bb.max.x() } else { bb.min.x() },
        if n.y() > 0.0 { bb.max.y() } else { bb.min.y() },
        if n.z() > 0.0 { bb.max.z() } else { bb.min.z() },
    );
    let rim =
        (cap.rim.center() - support).dot(n) - cap.rim.radius() * n.cross(cap.rim.normal()).length();
    let round = crate::pave_filler::helpers::coordinate_slack(cap.sphere.aabb());
    rim > tol.linear + round && cap.plane_height(support) > tol.linear + round
}

fn component_relation(left: &Parts<'_>, right: &Parts<'_>, tol: Tolerance) -> Option<CapRelation> {
    let mixed = !left.others.is_empty() || !right.others.is_empty();
    let (a_caps, b_caps) = (&left.caps, &right.caps);
    if !mixed && let ([a], [b]) = (a_caps.as_slice(), b_caps.as_slice()) {
        return relation(a, b, tol);
    }
    // No representative component suffices. Even after finding a pair
    // needing ordinary selection, check the rest for unresolved lenses.
    let mut contact = false;
    let mut ordinary = false;
    let mut nested = None;
    let mut remote = false;
    for a in a_caps {
        for b in b_caps {
            match relation(a, b, tol) {
                Some(CapRelation::UnresolvedContact) => {
                    return Some(CapRelation::UnresolvedContact);
                }
                Some(CapRelation::ExternalContact) => contact = true,
                Some(CapRelation::Separate) => {}
                // A crossing needs a chord AND the correct surviving
                // pieces. The single-pair chord check cannot certify the
                // partition of a union of caps.
                None if same_ball(a.sphere, b.sphere, tol)
                    && (!coincident(a.sphere, b.sphere, tol) || rim_chord(a, b, tol).is_some()) =>
                {
                    return Some(CapRelation::UnresolvedContact);
                }
                Some(pair @ (CapRelation::AInsideB | CapRelation::BInsideA)) => {
                    // A pairwise containment licenses a whole-operand copy
                    // only if the contained operand is exactly this cap.
                    // In particular, remote pieces on both sides need a
                    // partition, even if every other pair is separated.
                    let inside = if pair == CapRelation::AInsideB {
                        left
                    } else {
                        right
                    };
                    if nested.is_some() || inside.caps.len() != 1 || !inside.others.is_empty() {
                        return Some(CapRelation::UnresolvedContact);
                    }
                    nested = Some(pair);
                }
                // Distinct carriers need no common-sphere partition if
                // even their complete balls are separated.
                None if !a
                    .sphere
                    .aabb()
                    .expanded(tol.linear)
                    .intersects(b.sphere.aabb()) =>
                {
                    remote = true;
                }
                None => ordinary = true,
            }
        }
    }
    // An additional carrier can lie inside the shared ball while
    // missing every trimmed cap. Keep that candidate on the checked
    // component path instead of treating it as an unrelated boolean.
    let shared = a_caps
        .iter()
        .any(|a| b_caps.iter().any(|b| same_ball(a.sphere, b.sphere, tol)));
    if ordinary && shared {
        return Some(CapRelation::UnresolvedContact);
    }
    ordinary |= remote && !shared;
    if mixed && !ordinary {
        for (x, y) in [(left, right), (right, left)] {
            for bounds in &x.others {
                let Some(bb) = bounds else {
                    return Some(CapRelation::UnresolvedContact);
                };
                if y.caps.iter().any(|cap| {
                    bb.distance_squared_to_point(cap.sphere.center())
                        <= (cap.sphere.radius() + tol.linear).powi(2)
                        && !(nested.is_some() && behind_base(*bb, cap, tol))
                }) || y.others.iter().any(|other| {
                    other.is_none_or(|other| bb.expanded(tol.linear).intersects(other))
                }) {
                    return Some(CapRelation::UnresolvedContact);
                }
            }
        }
    }
    if let Some(pair) = nested {
        return Some(if contact || ordinary {
            CapRelation::UnresolvedContact
        } else {
            pair
        });
    }
    match (contact, ordinary) {
        (true, true) => Some(CapRelation::UnresolvedContact),
        (true, false) => Some(CapRelation::ExternalContact),
        (false, true) => None,
        (false, false) => Some(CapRelation::Separate),
    }
}

fn components(topo: &Topology, id: SolidId, tol: Tolerance) -> Option<Vec<Cap<'_>>> {
    let parts = parts(topo, id, tol, true)?;
    parts.others.is_empty().then_some(parts.caps)
}

// A complete, oriented base disc does not certify its spherical wall.
// A foreign rim can also close against a second spherical face, adding
// no disc at all. Every arc of every returned patch must stay in the
// cap's material half-space. The axial projection is a sinusoid; its
// minimum is at an endpoint or the first minimum inside the trim.
fn within_cap(topo: &Topology, faces: &[FaceId], cap: &Cap<'_>, tol: Tolerance) -> Option<()> {
    for &fid in faces {
        for eid in remus_topology::explorer::face_edges(topo, fid).ok()? {
            let edge = topo.edge(eid).ok()?;
            let EdgeCurve::Circle(c) = edge.curve() else {
                return None;
            };
            let (a, b) = edge.strict_domain().ok()?;
            let (lo, hi) = (a.min(b), a.max(b));
            let h = (c.center() - cap.rim.center()).dot(cap.axis);
            let u = c.radius() * c.u_axis().dot(cap.axis);
            let v = c.radius() * c.v_axis().dot(cap.axis);
            let first = lo + ((-v).atan2(-u) - lo).rem_euclid(std::f64::consts::TAU);
            let height = |t: f64| h + u * t.cos() + v * t.sin();
            let min = if first <= hi {
                h - u.hypot(v)
            } else {
                height(lo).min(height(hi))
            };
            if !min.is_finite() || min < -tol.linear {
                return None;
            }
        }
    }
    Some(())
}

fn parts(topo: &Topology, id: SolidId, tol: Tolerance, check_trims: bool) -> Option<Parts<'_>> {
    let solid = topo.solid(id).ok()?;
    let faces = topo.shell(solid.outer_shell()).ok()?.faces();
    if !solid.inner_shells().is_empty() {
        return None;
    }
    let mut has_sphere = false;
    let mut has_plane = false;
    for &face in faces {
        match topo.face(face).ok()?.surface() {
            FaceSurface::Sphere(_) => has_sphere = true,
            FaceSurface::Plane { .. } => has_plane = true,
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => {}
        }
    }
    if !has_sphere || !has_plane {
        return None;
    }
    let index = AdjacencyIndex::build_from_faces(topo, faces).ok()?;
    if !index.is_manifold() || !super::builder_solid::shell_orientation_is_consistent(topo, faces) {
        return None;
    }
    let mut seen = DetHashSet::default();
    let mut caps = Vec::new();
    let mut others = Vec::new();
    for &seed in faces {
        if !seen.insert(seed) {
            continue;
        }
        let mut component = vec![seed];
        let mut i = 0;
        while i < component.len() {
            for neighbor in index.neighbors_of_face(component[i]) {
                if seen.insert(*neighbor) {
                    component.push(*neighbor);
                }
            }
            i += 1;
        }
        if let Some(cap) = cap_faces(topo, &component, tol) {
            if check_trims {
                within_cap(topo, &component, &cap, tol)?;
            }
            caps.push(cap);
        } else {
            others.push(component_bounds(topo, &component));
        }
    }
    (!caps.is_empty()).then_some(Parts { caps, others })
}

/// A rigid placement can round the centre differently in the two
/// frames. Bound the affine dot products and translation by their
/// coordinate scale, never by modelling tolerance alone.
fn coincident(a: &SphericalSurface, b: &SphericalSurface, tol: Tolerance) -> bool {
    let r = a.radius().min(b.radius());
    let origin = Point3::new(0.0, 0.0, 0.0);
    let scale = (a.center() - origin)
        .length()
        .max((b.center() - origin).length())
        .max(r);
    let linear = (8.0 * f64::EPSILON * scale)
        .min(tol.angular * r)
        .min(tol.linear);
    let radial = (16.0 * f64::EPSILON * r).min(tol.linear);
    (a.center() - b.center()).length() <= linear && (a.radius() - b.radius()).abs() <= radial
}

/// A point in both caps must satisfy both inward disc inequalities.
/// Add them with positive weights proportional to the opposite rim
/// radius. At tangency this normal points at the contact. If the
/// resulting plane misses either ball, there is no shared point.
///
/// Use the weaker of the stored plane and the entire rim in each
/// inequality. Charge the world-coordinate dot products, differences,
/// weighted sum and support norm for rounding, including cancellation
/// near a remote pivot. No assumption of equal centres is needed.
fn strict_gap(a: &Cap<'_>, b: &Cap<'_>) -> bool {
    let (wa, wb) = (b.rim.radius(), a.rim.radius());
    let normal = a.axis * wa + b.axis * wb;
    let origin = Point3::new(0.0, 0.0, 0.0);
    let world = |cap: &Cap<'_>| (cap.sphere.center() - origin).length();
    // Plane heights are compensated and rim offsets are subtracted
    // before projection. The remaining products and sums are local.
    // Retain a spacing at placement scale for rounding the stored
    // coordinates, which the compensated read cannot recover.
    let local =
        a.sphere.radius().max(b.sphere.radius()) + (a.sphere.center() - b.sphere.center()).length();
    let round = f64::EPSILON * (32.0 * local + world(a).max(world(b))) * (wa + wb);
    [a, b].iter().any(|cap| {
        let c = cap.sphere.center();
        let lower = |disc: &Cap<'_>| {
            let rim = (disc.rim.center() - c).dot(disc.axis)
                - disc.rim.radius() * disc.axis.cross(disc.rim.normal()).length();
            rim.min(disc.plane_height(c))
        };
        wa * lower(a) + wb * lower(b) > cap.sphere.radius() * normal.length() + round
    })
}

// Admit a candidate interface to the ordinary same-domain builder. It
// must still resolve the wires and construct the shared edges. Parallel
// planes alone say nothing about the two circular trims. Bound the full
// rim displacement by its axial and radial changes, lateral translation
// and the rotation needed to align the two circle planes.
fn facing_discs(a: &Cap<'_>, b: &Cap<'_>, tol: Tolerance) -> bool {
    if !coincident(a.sphere, b.sphere, tol)
        || (a.axis + b.axis).length() > tol.angular
        || super::same_domain::surfaces_same_domain(a.plane, b.plane, tol).is_none()
    {
        return false;
    }
    let delta = a.rim.center() - b.rim.center();
    let n = a.rim.normal();
    let tilt = n.cross(b.rim.normal()).length();
    let radial = (a.rim.radius() - b.rim.radius()).abs();
    delta.dot(n).hypot(radial)
        + delta.cross(n).length()
        + 2.0 * tilt * a.rim.radius().max(b.rim.radius())
        < tol.linear
}

fn relation(a: &Cap<'_>, b: &Cap<'_>, tol: Tolerance) -> Option<CapRelation> {
    if !same_ball(a.sphere, b.sphere, tol) {
        return None;
    }
    let radius = a.sphere.radius().min(b.sphere.radius());
    let sine = a.axis.cross(b.axis).length();
    let theta = sine.atan2(a.axis.dot(b.axis));
    let (alpha, beta) = (a.angle(), b.angle());
    let gap = theta - (alpha + beta);
    let margin = tol.angular.max(tol.linear / radius);
    let round = (16.0 * f64::EPSILON)
        .min(tol.angular)
        .min(tol.linear / radius);
    if gap > round && strict_gap(a, b) {
        return Some(CapRelation::Separate);
    }
    if gap >= -margin {
        // Complementary caps share an entire disc and must be assembled
        // along it. They do not have an isolated point of contact.
        if facing_discs(a, b, tol) {
            return None;
        }
        if gap.abs() <= round
            && a.sphere.center() == b.sphere.center()
            && coincident(a.sphere, b.sphere, tol)
            && a.contact_height_agrees(round)
            && b.contact_height_agrees(round)
        {
            return Some(CapRelation::ExternalContact);
        }
        return Some(CapRelation::UnresolvedContact);
    }
    if !coincident(a.sphere, b.sphere, tol) {
        None
    } else if theta + alpha + margin < beta {
        Some(CapRelation::AInsideB)
    } else if theta + beta + margin < alpha {
        Some(CapRelation::BInsideA)
    } else {
        None
    }
}

/// A nested difference needs both complete discs, one reversed. A
/// spherical patch trimmed by a partial equator with an extra inner
/// circle is not a supported collar: its integration domain is ambiguous.
/// Keep a single annulus about the native pole, or two hemispheres with
/// their shared equator intact, each carrying exactly one disc as a hole.
fn nested_cut(
    topo: &Topology,
    solid: SolidId,
    outer: &Cap<'_>,
    inner: &Cap<'_>,
    tol: Tolerance,
) -> Option<()> {
    let faces = remus_topology::explorer::solid_faces(topo, solid).ok()?;
    if !AdjacencyIndex::build_from_faces(topo, &faces)
        .ok()?
        .is_manifold()
        || !super::builder_solid::shell_orientation_is_consistent(topo, &faces)
    {
        return None;
    }
    let mut patches = Vec::new();
    let mut bases = [false; 2];
    for id in faces {
        let face = topo.face(id).ok()?;
        match face.surface() {
            FaceSurface::Sphere(s)
                if !face.is_reversed()
                    && same_ball(s, outer.sphere, tol)
                    && face.inner_wires().len() == 1 =>
            {
                patches.push((face, s));
            }
            FaceSurface::Plane { .. } if face.inner_wires().is_empty() => {
                let n = face.effective_plane_normal()?;
                let rim = disc_circle(topo, face, outer.sphere, tol)?;
                let idx = [(outer, -outer.axis), (inner, inner.axis)]
                    .iter()
                    .position(|(cap, normal)| {
                        (n - *normal).length() <= tol.angular
                            && (rim.center() - cap.rim.center()).length() <= tol.linear
                            && (rim.radius() - cap.rim.radius()).abs() <= tol.linear
                    })?;
                if bases[idx] {
                    return None;
                }
                bases[idx] = true;
            }
            FaceSurface::Sphere(_)
            | FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }
    if bases != [true, true] {
        return None;
    }
    match patches.as_slice() {
        [(_, s)]
            if outer.axis.cross(s.z_axis()).length() <= tol.angular
                && outer.angle() <= std::f64::consts::FRAC_PI_2 =>
        {
            Some(())
        }
        [_, _]
            if patches.iter().all(|(face, s)| {
                topo.wire(face.outer_wire()).is_ok_and(|w| {
                    remus_topology::sphere_trim::circular_sphere_equator_partition(
                        topo,
                        s,
                        w.edges(),
                        tol.linear,
                    )
                })
            }) =>
        {
            Some(())
        }
        _ => None,
    }
}

fn same_cap(got: &Cap<'_>, expected: &Cap<'_>, tol: Tolerance) -> bool {
    same_ball(got.sphere, expected.sphere, tol)
        && (got.axis - expected.axis).length() <= tol.angular
        && (got.rim.center() - expected.rim.center()).length() <= tol.linear
        && (got.rim.radius() - expected.rim.radius()).abs() <= tol.linear
}

/// A disconnected candidate need not have the particular chart used by
/// the direct collar constructor. Check all its oriented discs together.
/// Each cap contributes its original disc, no disc, or a reversed tool
/// disc. A crossing instead needs a resolved chord and split discs.
fn verify_disconnected(
    topo: &Topology,
    left: &Parts<'_>,
    right: &Parts<'_>,
    solids: &[SolidId],
    op: crate::bop::BooleanOp,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    use crate::bop::BooleanOp;
    let fail = || {
        AlgoError::FaceSplitFailed("disconnected cap selection contradicts the input rims".into())
    };
    let mut faces = Vec::new();
    for &s in solids {
        faces.extend(remus_topology::explorer::solid_faces(topo, s)?);
    }
    if !super::builder_solid::shell_orientation_is_consistent(topo, &faces) {
        return Err(fail());
    }
    for (source, tools, blank) in [(left, right, true), (right, left, false)] {
        for cap in &source.caps {
            let mut inside = false;
            let mut split = false;
            for other in &tools.caps {
                match relation(cap, other, tol) {
                    Some(CapRelation::AInsideB) => inside = true,
                    Some(CapRelation::UnresolvedContact) => return Err(fail()),
                    Some(CapRelation::ExternalContact) if op == BooleanOp::Fuse => {
                        return Err(fail());
                    }
                    None if same_ball(cap.sphere, other.sphere, tol) => {
                        // Missing a lens can leave a completely valid closed
                        // shell with the volume of the uncut operand. Require
                        // the chord on the actual selected material.
                        if !coincident(cap.sphere, other.sphere, tol) {
                            return Err(fail());
                        }
                        if let Some(chord) = rim_chord(cap, other, tol) {
                            verify(topo, solids, Some(chord), tol)?;
                        }
                        split = true;
                    }
                    _ => {}
                }
            }
            if split {
                // Neither input disc has to survive in its entirety.
                continue;
            }
            let keep = match op {
                BooleanOp::Fuse => !inside,
                BooleanOp::Intersect => inside,
                BooleanOp::Cut => blank != inside,
            };
            let normal = if op == BooleanOp::Cut && !blank {
                cap.axis
            } else {
                -cap.axis
            };
            let mut found = false;
            for &id in &faces {
                let f = topo.face(id)?;
                let Some(n) = f.effective_plane_normal() else {
                    continue;
                };
                let Some(c) = disc_circle(topo, f, cap.sphere, tol) else {
                    continue;
                };
                if (c.center() - cap.rim.center()).length() <= tol.linear
                    && (c.radius() - cap.rim.radius()).abs() <= tol.linear
                    && n.cross(normal).length() <= tol.angular
                {
                    if found || n.dot(normal) < 0. || !f.inner_wires().is_empty() {
                        return Err(fail());
                    }
                    found = true;
                }
            }
            if keep != found {
                return Err(fail());
            }
        }
    }
    Ok(())
}

/// The caller is going to check the selected material after export.
/// A disc split across coplanar faces can first become complete during
/// healing. Check the oriented rims there, together with volume and
/// membership, never on the intermediate split.
pub fn disconnected(topo: &Topology, a: SolidId, b: SolidId, tol: Tolerance) -> bool {
    let (Some(left), Some(right)) = (parts(topo, a, tol, false), parts(topo, b, tol, false)) else {
        return false;
    };
    (!left.others.is_empty()
        || !right.others.is_empty()
        || left.caps.len() > 1
        || right.caps.len() > 1)
        && component_relation(&left, &right, tol).is_some()
}

pub fn verify_selection(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    solids: &[SolidId],
    op: crate::bop::BooleanOp,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    let (Some(left), Some(right)) = (parts(topo, a, tol, false), parts(topo, b, tol, false)) else {
        return Err(AlgoError::FaceSplitFailed(
            "missing spherical cap operands".into(),
        ));
    };
    verify_disconnected(topo, &left, &right, solids, op, tol)
}

/// The raw and provenance builders cannot copy operands as the operations
/// path can. Check the entire set of selected components, including when
/// the region builder put each in a different solid.
pub(super) fn verify_assembly(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    solids: &[SolidId],
    op: crate::bop::BooleanOp,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    use crate::bop::BooleanOp;
    let (Some(left), Some(right)) = (parts(topo, a, tol, false), parts(topo, b, tol, false)) else {
        return Ok(());
    };
    let pair = component_relation(&left, &right, tol);
    if !left.others.is_empty() || !right.others.is_empty() {
        // This path constructs provenance and cannot use the operations
        // layer's whole-operand copy. A cap count cannot certify extras.
        if pair.is_some() {
            return Err(AlgoError::FaceSplitFailed(
                "unverified mixed cap assembly".into(),
            ));
        }
        return Ok(());
    }
    let (left, right) = (left.caps, right.caps);
    if let Some(nesting @ (CapRelation::AInsideB | CapRelation::BInsideA)) = pair {
        let (inner, outer) = if nesting == CapRelation::AInsideB {
            (left, right)
        } else {
            (right, left)
        };
        let expected = match op {
            BooleanOp::Fuse => outer,
            BooleanOp::Intersect => inner,
            BooleanOp::Cut if nesting == CapRelation::AInsideB => Vec::new(),
            BooleanOp::Cut => {
                // Only a single, certified collar can be built directly.
                // The operations layer cuts a disconnected blank in parts.
                if let ([cap], [solid]) = (outer.as_slice(), solids)
                    && nested_cut(topo, *solid, cap, &inner[0], tol).is_some()
                {
                    return Ok(());
                }
                return Err(AlgoError::FaceSplitFailed(
                    "nested spherical caps lost a complete oriented disc or its supporting patch"
                        .into(),
                ));
            }
        };
        return verify_components(topo, solids, expected, tol);
    }
    if let ([a], [b]) = (left.as_slice(), right.as_slice())
        && pair.is_none()
        && same_ball(a.sphere, b.sphere, tol)
        && !coincident(a.sphere, b.sphere, tol)
    {
        return Err(AlgoError::FaceSplitFailed(
            "spherical cap carriers differ within modelling tolerance".into(),
        ));
    }
    let facing = matches!((left.as_slice(), right.as_slice()),
        ([a], [b]) if facing_discs(a, b, tol));
    if op == BooleanOp::Fuse && facing {
        // Neither interface disc may survive. Keep the actual assembled
        // sphere patches, with the builder's edge and face provenance.
        if let [solid] = solids {
            let faces = remus_topology::explorer::solid_faces(topo, *solid)?;
            let on_ball = |&id| {
                topo.face(id).is_ok_and(|face| {
                    !face.is_reversed()
                        && matches!(face.surface(), FaceSurface::Sphere(s)
                        if same_ball(s, left[0].sphere, tol))
                })
            };
            if !faces.is_empty()
                && faces.iter().all(on_ball)
                && AdjacencyIndex::build_from_faces(topo, &faces)?.is_manifold()
                && super::builder_solid::shell_orientation_is_consistent(topo, &faces)
            {
                return Ok(());
            }
        }
        return Err(AlgoError::FaceSplitFailed(
            "incomplete complementary cap union".into(),
        ));
    }
    match pair {
        // Shared-disc contact has no regularized intersection. A cut
        // must retain the complete blank, just as for a point contact.
        None if facing => {}
        Some(CapRelation::UnresolvedContact) => {
            return Err(AlgoError::FaceSplitFailed(
                "unresolved spherical cap contact".into(),
            ));
        }
        Some(CapRelation::ExternalContact) if op == BooleanOp::Fuse => {
            return Err(AlgoError::FaceSplitFailed(
                "spherical caps meet at one point".into(),
            ));
        }
        Some(CapRelation::Separate | CapRelation::ExternalContact) => {}
        _ => return Ok(()),
    }
    let expected = match op {
        BooleanOp::Intersect => Vec::new(),
        BooleanOp::Cut => left,
        BooleanOp::Fuse => left.into_iter().chain(right).collect(),
    };
    verify_components(topo, solids, expected, tol)
}

fn verify_components(
    topo: &Topology,
    solids: &[SolidId],
    mut expected: Vec<Cap<'_>>,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    for &solid in solids {
        if topo.is_empty_solid(solid) {
            continue;
        }
        let pieces = components(topo, solid, tol).ok_or_else(|| {
            AlgoError::FaceSplitFailed("spherical cap assembly lost its closed components".into())
        })?;
        for piece in pieces {
            if let Some(i) = expected.iter().position(|cap| same_cap(&piece, cap, tol)) {
                expected.swap_remove(i);
            } else {
                return Err(AlgoError::FaceSplitFailed(
                    "unexpected spherical cap component".into(),
                ));
            }
        }
    }
    if !expected.is_empty() {
        return Err(AlgoError::FaceSplitFailed(
            "missing spherical cap component".into(),
        ));
    }
    Ok(())
}

#[derive(Clone, Copy)]
pub struct Chord {
    ends: [Point3; 2],
    normals: [Vec3; 2],
    pub(crate) minor_caps: bool,
}

/// All four booleans need both sides of the same chord whenever the two
/// rims cross. A coincident rim, a touch or a nested cap needs no chord.
pub fn chord(topo: &Topology, a: SolidId, b: SolidId, tol: Tolerance) -> Option<Chord> {
    let (a, b) = (cap(topo, a, tol)?, cap(topo, b, tol)?);
    if !coincident(a.sphere, b.sphere, tol) {
        return None;
    }
    rim_chord(&a, &b, tol)
}

fn rim_chord(a: &Cap<'_>, b: &Cap<'_>, tol: Tolerance) -> Option<Chord> {
    // Test the rims in the ball's own coordinates. Subtracting the two
    // rounded world centres can turn a far, thin lens into a contact. Away
    // from the equator the radius gives a well-conditioned signed height.
    // At the equator use the stored offset directly.
    let radius = a.sphere.radius();
    let c = a.rim;
    let n = b.rim.normal();
    let x = n.dot(c.u_axis());
    let y = n.dot(c.v_axis());
    let amplitude = c.radius() * x.hypot(y);
    let offset = b.height(n) - a.height(c.normal()) * n.dot(c.normal());
    let round = (16.0 * f64::EPSILON * radius)
        .min(tol.angular * radius)
        .min(tol.linear);
    if amplitude - offset.abs() <= round {
        return None;
    }
    // Use the actual plane for the endpoints when it resolves the chord.
    let world = (b.rim.center() - c.center()).dot(n);
    let distance = if world.abs() < amplitude {
        world
    } else {
        offset
    };
    let phase = y.atan2(x);
    let turn = (distance / amplitude).acos();
    Some(Chord {
        ends: [c.evaluate(phase - turn), c.evaluate(phase + turn)],
        normals: [c.normal(), n],
        minor_caps: a.height(a.axis) > tol.linear && b.height(b.axis) > tol.linear,
    })
}

/// Check the assembled faces: cleanup can still remove a selected sliver.
pub fn verify(
    topo: &Topology,
    solids: &[SolidId],
    chord: Option<Chord>,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    let Some(Chord {
        ends: [start, end],
        normals: [na, nb],
        ..
    }) = chord
    else {
        return Ok(());
    };
    let axis = (end - start).normalize()?;
    let length = (end - start).length();
    let mut spans = Vec::new();
    for &solid in solids {
        // A shell can carry the entire chord but the complementary
        // sphere patch. Its rim uses then agree with the disc uses.
        let faces = remus_topology::explorer::solid_faces(topo, solid)?;
        let index = AdjacencyIndex::build_from_faces(topo, &faces)?;
        if !super::builder_solid::shell_orientation_is_consistent(topo, &faces) {
            return Err(AlgoError::FaceSplitFailed(
                "crossing spherical caps have inconsistent rim orientations".into(),
            ));
        }
        // Healing can join two sphere patches but leave the common
        // seam in both the outer and an inner loop of the same face.
        // That is not an annulus, even when every edge use balances.
        for &id in &faces {
            let face = topo.face(id)?;
            if matches!(face.surface(), FaceSurface::Sphere(_)) && !face.inner_wires().is_empty() {
                let outer = topo.wire(face.outer_wire())?.edges();
                for &hole in face.inner_wires() {
                    if topo
                        .wire(hole)?
                        .edges()
                        .iter()
                        .any(|e| outer.iter().any(|o| e.edge() == o.edge()))
                    {
                        return Err(AlgoError::FaceSplitFailed(
                            "crossing cap trims share an edge between outer and inner loops".into(),
                        ));
                    }
                }
            }
        }
        for (id, faces) in index.edge_faces_iter() {
            let [fa, fb] = faces else { continue };
            let e = topo.edge(id)?;
            if !matches!(e.curve(), EdgeCurve::Line) {
                continue;
            }
            // A spurious split of a single disc also has a line of the
            // right length. It must join portions of *different* discs.
            let (Some(u), Some(v)) = (
                topo.face(*fa)?.effective_plane_normal(),
                topo.face(*fb)?.effective_plane_normal(),
            ) else {
                continue;
            };
            let parallel = |p: Vec3, q: Vec3| p.cross(q).length() <= tol.angular;
            if parallel(u, v)
                || !((parallel(u, na) && parallel(v, nb)) || (parallel(u, nb) && parallel(v, na)))
            {
                continue;
            }
            let a = topo.vertex(e.start())?.point() - start;
            let b = topo.vertex(e.end())?.point() - start;
            if a.cross(axis).length() <= tol.linear && b.cross(axis).length() <= tol.linear {
                let (u, v) = (a.dot(axis), b.dot(axis));
                spans.push((u.min(v), u.max(v)));
            }
        }
    }
    spans.compact_sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut through: f64 = 0.0;
    for (u, v) in spans {
        if u > through + tol.linear {
            break;
        }
        through = through.max(v);
        if through >= length - tol.linear {
            return Ok(());
        }
    }
    Err(AlgoError::FaceSplitFailed(
        "crossing spherical caps lost the chord between their base discs".into(),
    ))
}
