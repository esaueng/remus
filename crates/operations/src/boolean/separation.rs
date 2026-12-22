//! Bound the displacement between a stored boundary and its carriers.
//! The planar contact check uses these bounds on every target. The native
//! material search also proves separation using whole support functions.

#[cfg(not(target_arch = "wasm32"))]
mod cap;
#[cfg(not(target_arch = "wasm32"))]
pub(super) use cap::{oblique_upper, upper as cap_upper};
#[cfg(not(target_arch = "wasm32"))]
mod contact;
#[cfg(not(target_arch = "wasm32"))]
pub(super) use contact::{fills_a_gap, inside_convex_tool};
#[cfg(not(target_arch = "wasm32"))]
mod facets;
#[cfg(not(target_arch = "wasm32"))]
pub(super) mod junction;
#[cfg(not(target_arch = "wasm32"))]
pub(super) use junction::corners_stay_within;
#[cfg(not(target_arch = "wasm32"))]
mod material;
#[cfg(not(target_arch = "wasm32"))]
pub(super) use material::{
    cone_face_reaches_apex, inside_within_rounding, interiors_disjoint,
    interiors_meet_within_rounding,
};

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Whether `value` exceeds `bound`; false when either is NaN.
fn above(value: f64, bound: f64) -> bool {
    value > bound
}

/// Rounding bound per unit of extent, subtracted from every computed gap.
///
/// A support value `n · (p − o) + r |n × k| / |k|` rounds the differences to
/// the local origin, the dot and cross products, the square roots and the
/// sum each a few times on values within the extent `E` from `o`: at most
/// `6 ε E |n|` for any atom. The gap sums two supports and divides by `|n|`
/// (kept in `[0.5, 2]`), so its error is at most about `12 ε (E_A + E_B)`;
/// the torus, ball and carrier distances below round fewer times on values
/// within their own extents. `32 ε` leaves a margin of more than two.
pub(super) const ROUNDING: f64 = 32.0 * f64::EPSILON;

/// Length of the part of `v` square to the (near-)unit vector `k`, read
/// through the cross product so a point near the axis keeps its accuracy.
pub(super) fn across(v: Vec3, k: Vec3) -> f64 {
    let k_len = k.length();
    if k_len > 0.0 {
        v.cross(k).length() / k_len
    } else {
        v.length()
    }
}

/// Raise `bound` to `value`; `None` (read nothing) for a value that is not a
/// finite non-negative length, which `f64::max` would silently drop.
fn widen(bound: &mut f64, value: f64) -> Option<()> {
    if !(value.is_finite() && value >= 0.0) {
        return None;
    }
    *bound = bound.max(value);
    Some(())
}

pub(super) fn magnitude(p: Point3) -> f64 {
    p.x().abs() + p.y().abs() + p.z().abs()
}

/// The size of the numbers a carrier distance about the world origin
/// handles besides the point's own: its rounding is `ROUNDING` times this
/// plus the point's magnitude.
fn carrier_scale(surface: &FaceSurface) -> Option<f64> {
    let scale = match surface {
        FaceSurface::Plane { normal, d } => d.abs() / normal.length(),
        FaceSurface::Cylinder(cylinder) => magnitude(cylinder.origin()) + cylinder.radius(),
        FaceSurface::Cone(cone) => magnitude(cone.apex()),
        FaceSurface::Sphere(sphere) => magnitude(sphere.center()) + sphere.radius(),
        FaceSurface::Torus(torus) => {
            magnitude(torus.center()) + torus.major_radius() + torus.minor_radius()
        }
        FaceSurface::Nurbs(_) => return None,
    };
    scale.is_finite().then_some(scale)
}

// At a plane junction the intersection of the supports can travel
// farther than any one plane's signed residual at the stored vertex.
// For unit normals a,b,c, Cramer's rule bounds that displacement by
// (ra + rb + rc) / |a . (b x c)|, since each cofactor has norm at
// most one. Two planes similarly bound the distance to their line.
// Charge the worst pair and triple. Unresolved rank skips the shortcut.
pub(super) type PlaneUse = (remus_topology::vertex::VertexId, Vec3, f64);

pub(super) fn plane_junctions(uses: &mut [PlaneUse], bound: &mut f64) -> Option<()> {
    uses.compact_sort_by(|a, b| a.0.cmp(&b.0));
    let same = |a: Vec3, b: Vec3| a == b || a == -b;
    for group in uses.chunk_by(|a, b| a.0 == b.0) {
        // Two incident edges per face in a manifold wire.
        if group.len() > 48 {
            return None;
        }
        for (i, &(_, a, ra)) in group.iter().enumerate() {
            for (j, &(_, b, rb)) in group[..i].iter().enumerate() {
                if same(a, b) {
                    continue;
                }
                let cross = a.cross(b);
                let charge = |scale: f64, residual: f64, bound: &mut f64| {
                    // Pay for normalizing the normals, cross, dot and norm.
                    let lower = scale - 128. * f64::EPSILON;
                    if !above(lower, 0.) {
                        return None;
                    }
                    widen(bound, residual * (1. + ROUNDING) / lower)
                };
                charge(cross.length(), ra + rb, bound)?;
                for &(_, c, rc) in &group[..j] {
                    if !same(a, c) && !same(b, c) {
                        charge(cross.dot(c).abs(), ra + rb + rc, bound)?;
                    }
                }
            }
        }
    }
    Some(())
}

/// Bound |n.p - d| / |n| even when the dot product nearly cancels d.
/// Keep the low products and each addition's TwoSum remainder. The
/// remainders are O(eps * terms), so rounding their sum costs only
/// O(eps² * terms). The last addition and division are relative to the
/// residual itself. Guard underflow explicitly and decline extreme normals.
fn plane_offset(n: Vec3, d: f64, p: Point3) -> Option<f64> {
    let length = n.length();
    if !(0.5..=2.).contains(&length) {
        return None;
    }
    let (residual, terms) = plane_residual(n, d, p);
    let distance = residual.abs() / length;
    // Six low parts, four local additions per coordinate at most. Include
    // normal length, division and the final rounding of the bound.
    let error = 64. * f64::EPSILON * f64::EPSILON * terms / length;
    let bound = distance * (1. + ROUNDING) + error + f64::MIN_POSITIVE;
    bound.is_finite().then_some(bound)
}

/// `n.p - d` with its terms' low parts, and the sum of the terms' sizes.
fn plane_residual(n: Vec3, d: f64, p: Point3) -> (f64, f64) {
    let mut sum = -d;
    let mut correction = 0.;
    let mut terms = d.abs();
    for (a, b) in n.0.into_iter().zip(p.0) {
        let product = a * b;
        terms += product.abs();
        let next = sum + product;
        let high = next - sum;
        let low = (sum - (next - high)) + (product - high);
        correction += low + remus_math::fma::fma(a, b, -product);
        sum = next;
    }
    (sum + correction, terms)
}

/// How far the face's stored boundary lies from its carrier, as an upper
/// bound for its vertices and circular rims, and on a plane for entire
/// ellipses and spline control hulls too. Sphere and torus faces are bounded
/// by their whole carriers, so their boundary is not read.
pub(super) fn face_deviation(
    topo: &Topology,
    face: remus_topology::face::FaceId,
    surface: &FaceSurface,
    uses: &mut Vec<PlaneUse>,
) -> Option<f64> {
    if matches!(surface, FaceSurface::Sphere(_) | FaceSurface::Torus(_)) {
        return Some(0.0);
    }
    let edges = remus_topology::explorer::face_edges(topo, face).ok()?;
    edges_deviation(topo, &edges, surface, uses)
}

/// How far a straight edge between two points of a wall about an axis may
/// sink into it: nothing along a ruling. Seen along the axis from the
/// farther end the edge reaches at least as far out as its chord does.
fn sagitta(o: Point3, k: Vec3, [p, q]: [Point3; 2]) -> Option<f64> {
    let k = k.normalize().ok()?;
    let out = |p: Point3| k.cross((p - o).cross(k));
    let (a, b) = (out(p), out(q));
    let (near, far) = (a.length().min(b.length()), a.length().max(b.length()));
    let turned = a
        .normalize()
        .and_then(|a| Ok((a - b.normalize()?).length_squared()))
        .unwrap_or(f64::INFINITY);
    let sunk = (2.0 * near).min(0.25 * far * turned);
    sunk.is_finite().then_some(sunk)
}

/// [`face_deviation`] of some of a face's edges, on a plane, cylinder or
/// cone.
pub(super) fn edges_deviation(
    topo: &Topology,
    edges: &[remus_topology::edge::EdgeId],
    surface: &FaceSurface,
    uses: &mut Vec<PlaneUse>,
) -> Option<f64> {
    let scale = carrier_scale(surface)?;
    // A plane's unit normal and offset, for its signed distances.
    let plane = match surface {
        FaceSurface::Plane { normal, d } => {
            let length = normal.length();
            if !above(length, 0.0) {
                return None;
            }
            Some((*normal * (1.0 / length), d / length))
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    };
    // The axis a cylinder or cone wall runs about.
    let about = match surface {
        FaceSurface::Cylinder(c) => Some((c.origin(), c.axis())),
        FaceSurface::Cone(c) => Some((c.apex(), c.axis())),
        FaceSurface::Plane { .. }
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    };
    let mut deviation = 0.0_f64;
    for &eid in edges {
        let edge = topo.edge(eid).ok()?;
        for vid in [edge.start(), edge.end()] {
            let vertex = topo.vertex(vid).ok()?;
            let p = vertex.point();
            let bound = if let FaceSurface::Plane { normal, d } = surface {
                // Charge the actual plane displacement at every incident
                // face. Do not charge world-coordinate rounding a second
                // time after evaluating the compensated plane equation.
                let residual = plane_offset(*normal, *d, p)?;
                uses.push((vid, plane?.0, residual));
                residual
            } else {
                distance_to_carrier(surface, p)? + ROUNDING * (magnitude(p) + scale)
            };
            widen(&mut deviation, bound)?;
        }
        let Some((n, offset)) = plane else {
            if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)) {
                // Vertices alone cannot bound a curved rim's departure
                // from its wall between anchors.
                return None;
            }
            if let (EdgeCurve::Line, Some((o, k))) = (edge.curve(), about) {
                let ends = [
                    topo.vertex(edge.start()).ok()?.point(),
                    topo.vertex(edge.end()).ok()?.point(),
                ];
                let off = distance_to_carrier(surface, ends[0])?
                    .max(distance_to_carrier(surface, ends[1])?);
                let size = magnitude(ends[0]).max(magnitude(ends[1]));
                widen(
                    &mut deviation,
                    sagitta(o, k, ends)? + off + ROUNDING * (size + scale),
                )?;
            }
            if let EdgeCurve::Circle(c) = edge.curve() {
                // A seam vertex can agree exactly even if the opposite
                // extremum of the rim is off the wall. Move the centre to
                // the axis, rotate the rim square to it, then measure the
                // resulting coaxial circle against the wall meridian.
                let r = c.radius();
                let (d, k, gap) = match surface {
                    FaceSurface::Cylinder(cyl) => (
                        c.center() - cyl.origin(),
                        cyl.axis(),
                        (r - cyl.radius()).abs(),
                    ),
                    FaceSurface::Cone(cone) => {
                        let k = cone.axis().normalize().ok()?;
                        let d = c.center() - cone.apex();
                        let (sin, cos) = cone.half_angle().sin_cos();
                        (d, k, (r * sin - d.dot(k).abs() * cos).abs())
                    }
                    FaceSurface::Plane { .. }
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_) => return None,
                };
                // Choose the equivalent normal at angle theta <= pi/2.
                // The rotation chord is at most 2 r sin(theta).
                let off = across(d, k) + 2.0 * r * across(c.normal(), k) + gap;
                widen(
                    &mut deviation,
                    off + ROUNDING * (scale + magnitude(c.center()) + r),
                )?;
            }
            continue;
        };
        let signed = |p: Point3| n.dot(p - Point3::new(0.0, 0.0, 0.0)) - offset;
        let (off, size) = match edge.curve() {
            EdgeCurve::Circle(circle) => (
                signed(circle.center()).abs() + circle.radius() * across(n, circle.normal()),
                magnitude(circle.center()) + circle.radius(),
            ),
            EdgeCurve::Ellipse(ellipse) => {
                let (major, minor) = (
                    ellipse.u_axis() * ellipse.semi_major(),
                    ellipse.v_axis() * ellipse.semi_minor(),
                );
                (
                    signed(ellipse.center()).abs() + n.dot(major).hypot(n.dot(minor)),
                    magnitude(ellipse.center()) + major.length() + minor.length(),
                )
            }
            EdgeCurve::NurbsCurve(curve) => {
                let mut off = 0.0_f64;
                let mut size = 0.0_f64;
                for &p in curve.control_points() {
                    off = off.max(signed(p).abs());
                    size = size.max(magnitude(p));
                }
                (off, size)
            }
            // A line lies between its vertices, read above; other conics
            // are not read at all.
            EdgeCurve::Line => continue,
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
        };
        widen(&mut deviation, off + ROUNDING * (size + scale))?;
    }
    Some(deviation)
}

/// Maximum measured trim departure for the planar contact shortcut.
/// An understated tolerance cannot make an off-plane vertex exact.
pub(super) fn planar_deviation(topo: &Topology, solid: SolidId) -> Option<f64> {
    Some(planar_junctions(topo, solid)?.0)
}

fn planar_junctions(topo: &Topology, solid: SolidId) -> Option<(f64, Vec<PlaneUse>)> {
    let mut uses = Vec::new();
    let mut bound = 0.;
    for id in remus_topology::explorer::solid_faces(topo, solid).ok()? {
        let surface = topo.face(id).ok()?.surface();
        let FaceSurface::Plane { .. } = surface else {
            return None;
        };
        widen(&mut bound, face_deviation(topo, id, surface, &mut uses)?)?;
    }
    plane_junctions(&mut uses, &mut bound)?;
    Some((bound, uses))
}

/// Upper support relative to the apex along a signed coordinate axis.
/// On a closed all-line polyhedron the extrema of each planar polygon
/// occur at corners. At a trihedral corner incident on a plane normal
/// to n, the carrier junction q satisfies n.(q - vertex) = d - n.vertex.
/// Side-plane errors can move q within that plane but contribute nothing
/// to this projection. Bound both the stored and carrier corner by charging
/// that plane's measured residual. Keep the full pair/triple bound at
/// every other corner and always check rank and overall trim displacement.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn planar_upper(
    topo: &Topology,
    solid: SolidId,
    apex: Point3,
    n: Vec3,
    envelope: f64,
) -> Option<f64> {
    let Some((bound, uses)) = planar_junctions(topo, solid) else {
        return facets::upper(topo, solid, apex, n, envelope);
    };
    if bound > envelope {
        return None;
    }
    let mut upper = f64::NEG_INFINITY;
    for group in uses.chunk_by(|a, b| a.0 == b.0) {
        let p = topo.vertex(group[0].0).ok()?.point();
        // Each incident plane occurs twice, once for each wire edge.
        // Rank has already been checked by plane_junctions.
        let mut charge = bound;
        if group.len() == 6 {
            let mut sides = group.iter().map(|u| u.1).filter(|&a| a != n);
            if let Some(a) = sides.next()
                && sides.any(|b| n.dot(a.cross(b)).abs() > 128. * f64::EPSILON)
                && let Some(&(_, _, residual)) = group.iter().find(|u| u.1 == n)
            {
                charge = residual;
            }
        }
        let projected = n.dot(p - apex) + charge;
        if !projected.is_finite() {
            return None;
        }
        upper = upper.max(projected);
    }
    upper.is_finite().then_some(upper)
}

/// A lower bound of the distance from `s` to a face's carrier surface.
pub(super) fn distance_to_carrier(surface: &FaceSurface, s: Point3) -> Option<f64> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let distance = match surface {
        FaceSurface::Plane { normal, d } => {
            let length = normal.length();
            if length <= 0.0 {
                return None;
            }
            ((s - origin).dot(*normal) - d).abs() / length
        }
        FaceSurface::Cylinder(cylinder) => {
            (across(s - cylinder.origin(), cylinder.axis()) - cylinder.radius()).abs()
        }
        FaceSurface::Cone(cone) => {
            // Rotating a cone point about the axis into the meridian plane of
            // `s` brings it no farther, so the distance is to the two lines
            // the cone cuts in that plane.
            let k = cone.axis().normalize().ok()?;
            let d = s - cone.apex();
            let height = d.dot(k);
            let radial = across(d, k);
            let (sin, cos) = cone.half_angle().sin_cos();
            (radial * sin - height * cos)
                .abs()
                .min((radial * sin + height * cos).abs())
        }
        FaceSurface::Sphere(sphere) => ((s - sphere.center()).length() - sphere.radius()).abs(),
        FaceSurface::Torus(torus) => {
            let k = torus.z_axis();
            let k_len = k.length();
            if k_len <= 0.0 {
                return None;
            }
            let d = s - torus.center();
            let to_core = (across(d, k) - torus.major_radius()).hypot(d.dot(k) / k_len);
            (to_core - torus.minor_radius()).abs()
        }
        FaceSurface::Nurbs(_) => return None,
    };
    distance.is_finite().then_some(distance)
}

/// The first product rounds to one, losing the entire plane residual.
/// Its exact value before subtracting one is 1 − 2⁻⁵⁴.
#[test]
fn compensated_plane_offset_keeps_the_low_product() {
    let step = 2_f64.powi(-27);
    for scale in [1., 2_f64.powi(20)] {
        let p = Point3::new((1. - step) * scale, 0., 0.);
        let n = Vec3::new(1. + step, 0., 0.);
        let expected = step * step * scale / (1. + step);
        for sign in [-1., 1.] {
            let bound = plane_offset(n * sign, scale * sign, p);
            assert!(bound.is_some_and(|x| x >= expected && x <= expected * (1. + 1e-12)));
        }
    }
}
