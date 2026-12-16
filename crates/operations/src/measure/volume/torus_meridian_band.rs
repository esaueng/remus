//! The `u` window of a torus face that is a whole-tube band between two
//! meridians (#2033).
//!
//! A circle swept about an axis in its plane — an exact sweep of a disc or a
//! tube round an arc, or round a whole circle in two half turns — leaves one
//! torus face per profile circle per path arc, bounded by:
//!
//! - two closed edges, each a whole meridian of the torus (the profile circle
//!   at either end of the turn), and
//! - one rail: an arc of a circle about the torus axis, from the meridians'
//!   one vertex at the first to it at the second, used once each way as the
//!   band's seam.
//!
//! Every vertex of that wire lies on one parallel, so the window read off
//! vertex angles has no `v` extent and the band measured nothing: a ring swept
//! round a whole circle read a volume of zero, and a hollow section swept round
//! an arc lost its tube walls. The band is exactly the window
//! `[u₀, u₀ + Δu] × [0, 2π]`, its `u` span the rail's own trim, and is read
//! here only when every edge of the wire is one of those two kinds.

use std::f64::consts::TAU;

use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::Face;

/// Directions closer than this (as a sine or cosine) count as parallel or
/// square.
const ANGULAR: f64 = 1e-9;

/// The band's `u` window, or `None` when the face is not such a band.
///
/// `u` runs about the torus's own axis, as its [`ToroidalSurface::evaluate`]
/// does; the window's ends are the rail's two ends.
pub(super) fn meridian_band_window(
    topo: &Topology,
    face: &Face,
    tor: &ToroidalSurface,
) -> Option<(f64, f64)> {
    if !face.inner_wires().is_empty() {
        return None;
    }
    let wire = topo.wire(face.outer_wire()).ok()?;
    let z = tor.z_axis().normalize().ok()?;
    let centre = tor.center();
    let (big_r, small_r) = (tor.major_radius(), tor.minor_radius());
    // Lengths are compared within the kernel's linear tolerance, or the
    // rounding of coordinates this far from the origin when that is larger.
    let reach = (centre - remus_math::vec::Point3::new(0.0, 0.0, 0.0)).length() + big_r + small_r;
    let tol = remus_math::tolerance::Tolerance::default()
        .linear
        .max(1e-12 * reach);
    // A meridian's plane is read against the direction of its centre from
    // the axis, and that centre is rounded at the part's placement: 2e8 out
    // the direction of a radius-20 torus's meridian is `1.07e-9` off, so a
    // fixed angular test dropped the band and read half a hollow arc's
    // volume (review of #2423). The lean is judged as a length instead: a
    // meridian tilted by `lean` moves none of its points past `tol`.
    let lean = ANGULAR.max(tol / small_r.max(tol));

    let mut meridians: Vec<(EdgeId, bool)> = Vec::new();
    let mut rails: Vec<(EdgeId, bool)> = Vec::new();
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        let normal = c.normal().normalize().ok()?;
        let d = c.center() - centre;
        let height = d.dot(z);
        let radial = d - z * height;
        if edge.is_closed() {
            // A whole meridian: radius r, centred on the core circle, in the
            // half-plane through the axis.
            let Ok(out) = radial.normalize() else {
                return None;
            };
            let meridian = (c.radius() - small_r).abs() <= tol
                && height.abs() <= tol
                && (radial.length() - big_r).abs() <= tol
                && normal.dot(z).abs() <= lean
                && normal.dot(out).abs() <= lean;
            if !meridian {
                return None;
            }
            meridians.push((oe.edge(), oe.is_forward()));
        } else {
            // A rail: a circle about the torus axis, on the torus.
            let about_axis = normal.cross(z).length() <= ANGULAR && radial.length() <= tol;
            if !about_axis {
                return None;
            }
            let start = topo.vertex(edge.start()).ok()?.point();
            let (u, v) = tor.project_point(start);
            if (tor.evaluate(u, v) - start).length() > tol {
                return None;
            }
            rails.push((oe.edge(), oe.is_forward()));
        }
    }
    // Two distinct meridians, each run once; every rail run once each way.
    if meridians.len() != 2 || meridians[0].0 == meridians[1].0 || rails.is_empty() {
        return None;
    }
    for &(rail, _) in &rails {
        let mut uses = rails.iter().filter(|&&(e, _)| e == rail).map(|&(_, f)| f);
        let (Some(a), Some(b), None) = (uses.next(), uses.next(), uses.next()) else {
            return None;
        };
        if a == b {
            return None;
        }
    }

    // The window from one rail's trim, in the torus's own `u`.
    let window_of = |rail: EdgeId| -> Option<(f64, f64)> {
        let edge = topo.edge(rail).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        let (a, b) = edge.strict_domain().ok()?;
        let span = b - a;
        // A band is no band only when its rail is too short to measure: a
        // length, not a turn (review of #2423: 9e-10 of a turn of a
        // radius-1e7 torus is 0.009 long).
        if !span.is_finite() || span.abs() * c.radius() <= tol || span.abs() > TAU + ANGULAR {
            return None;
        }
        let (u0, _) = tor.project_point(c.evaluate(a));
        let sense = c.normal().dot(z).signum() * span.signum();
        let du = span.abs().min(TAU);
        Some(if sense > 0.0 {
            (u0, u0 + du)
        } else {
            (u0 - du, u0)
        })
    };
    let window = window_of(rails[0].0)?;
    // Every rail spans the same window, and each meridian stands at one of
    // its ends.
    let angle_tol = tol / big_r.max(tol);
    let same_angle = |a: f64, b: f64| {
        let d = (a - b).rem_euclid(TAU);
        d.min(TAU - d) <= angle_tol
    };
    for &(rail, _) in &rails {
        let other = window_of(rail)?;
        if !(same_angle(other.0, window.0)
            && ((other.1 - other.0) - (window.1 - window.0)).abs() <= angle_tol)
        {
            return None;
        }
    }
    let mut ends = [false; 2];
    for &(meridian, _) in &meridians {
        let edge = topo.edge(meridian).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        let out: Vec3 = (c.center() - centre) - z * (c.center() - centre).dot(z);
        let (u, _) = tor.project_point(centre + out);
        let at = [same_angle(u, window.0), same_angle(u, window.1)];
        match at {
            [true, false] => ends[0] = true,
            [false, true] => ends[1] = true,
            // A whole-turn window has both ends on one meridian line.
            [true, true] if window.1 - window.0 > TAU - angle_tol => {
                if ends[0] {
                    ends[1] = true;
                } else {
                    ends[0] = true;
                }
            }
            _ => return None,
        }
    }
    (ends == [true, true]).then_some(window)
}
