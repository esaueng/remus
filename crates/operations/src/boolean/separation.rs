//! Bound the displacement between a stored boundary and its carriers.
//! The planar contact check uses these bounds on every target. The native
//! material search also proves separation using whole support functions.

#[cfg(not(target_arch = "wasm32"))]
mod material;
#[cfg(not(target_arch = "wasm32"))]
pub(super) use material::interiors_disjoint;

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
const ROUNDING: f64 = 32.0 * f64::EPSILON;

/// Length of the part of `v` square to the (near-)unit vector `k`, read
/// through the cross product so a point near the axis keeps its accuracy.
fn across(v: Vec3, k: Vec3) -> f64 {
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

fn magnitude(p: Point3) -> f64 {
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
type PlaneUse = (remus_topology::vertex::VertexId, Vec3, f64);

fn plane_junctions(uses: &mut [PlaneUse], bound: &mut f64) -> Option<()> {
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

/// How far the face's stored boundary lies from its carrier, as an upper
/// bound for its vertices and circular rims, and on a plane for entire
/// ellipses and spline control hulls too. Sphere and torus faces are bounded
/// by their whole carriers, so their boundary is not read.
fn face_deviation(
    topo: &Topology,
    face: remus_topology::face::FaceId,
    surface: &FaceSurface,
    uses: &mut Vec<PlaneUse>,
) -> Option<f64> {
    if matches!(surface, FaceSurface::Sphere(_) | FaceSurface::Torus(_)) {
        return Some(0.0);
    }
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
    let mut deviation = 0.0_f64;
    for eid in remus_topology::explorer::face_edges(topo, face).ok()? {
        let edge = topo.edge(eid).ok()?;
        for vid in [edge.start(), edge.end()] {
            let vertex = topo.vertex(vid).ok()?;
            let p = vertex.point();
            let off = distance_to_carrier(surface, p)?;
            let bound = off + ROUNDING * (magnitude(p) + scale);
            // Measure the displacement independently of the stated ball.
            // Even when a trim understates its tolerance, plane_junctions
            // bounds the common corner using all incident residuals.
            if let FaceSurface::Plane { normal, d } = surface {
                // For this comparison bound the plane equation itself.
                // The hull padding also charges unrelated coordinates
                // (e.g. a long bar along the face), which need not enter
                // the dot product at all.
                let terms = (normal.x() * p.x()).abs()
                    + (normal.y() * p.y()).abs()
                    + (normal.z() * p.z()).abs()
                    + d.abs();
                let error = 6. * f64::EPSILON * (terms / normal.length() + off);
                if !error.is_finite() {
                    return None;
                }
                uses.push((vid, plane?.0, off + error));
            }
            widen(&mut deviation, bound)?;
        }
        let Some((n, offset)) = plane else {
            if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)) {
                // Vertices alone cannot bound a curved rim's departure
                // from its wall between anchors.
                return None;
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
            EdgeCurve::Line => (0.0, 0.0),
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
        };
        widen(&mut deviation, off + ROUNDING * (size + scale))?;
    }
    Some(deviation)
}

/// Maximum measured trim departure for the planar contact shortcut.
/// An understated tolerance cannot make an off-plane vertex exact.
pub(super) fn planar_deviation(topo: &Topology, solid: SolidId) -> Option<f64> {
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
    Some(bound)
}

/// A lower bound of the distance from `s` to a face's carrier surface.
fn distance_to_carrier(surface: &FaceSurface, s: Point3) -> Option<f64> {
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
