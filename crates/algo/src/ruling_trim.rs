//! Cylinder faces bounded only by rulings and by circles across the axis,
//! read exactly along a ruling.
//!
//! A cylinder face whose every boundary edge is a straight ruling (a line
//! along the axis on the cylinder) or an arc of a circle across the axis on
//! the cylinder has, in its `(u, v)` chart, a boundary of vertical and
//! horizontal segments. Along any ruling `u` clear of the vertical ones, the
//! face is therefore exactly the set of levels `v` with an odd number of arc
//! crossings below them: below the lowest crossing the ruling is off the
//! face, and every crossing of a horizontal boundary segment toggles it. That
//! needs no wire to close in the chart. A boss wall unified across a block's
//! top, a band whose bottom rim steps round the block along two rulings and
//! an arc on the block's top while its top rim is a whole circle, is read as
//! exactly as a rectangle.
//!
//! Each use of an edge in a wire counts once, so a slit (an arc run once in
//! each direction) toggles twice and leaves material on both sides, as it
//! is. Points within the caller's band of a ruling edge, an arc level or an
//! arc end are left undecided.

use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{Face, FaceSurface};

/// One arc of a circle across the axis on the cylinder, in the cylinder's
/// chart: it covers `u` from `start` through `start + sweep` (`sweep > 0`)
/// at level `v`.
#[derive(Debug, Clone, Copy)]
struct Arc {
    start: f64,
    sweep: f64,
    v: f64,
}

/// A cylinder face's boundary read as rulings and arcs. See the module docs.
#[derive(Debug, Clone)]
pub struct RulingTrim {
    radius: f64,
    arcs: Vec<Arc>,
    /// The chart `u` of every ruling edge, in `[0, 2π)`.
    rulings: Vec<f64>,
}

/// The angle `u` brought into `[0, 2π)`.
fn wrap(u: f64) -> f64 {
    let wrapped = u.rem_euclid(TAU);
    if wrapped >= TAU { 0.0 } else { wrapped }
}

/// The angular distance between two chart angles, at most `π`.
fn angular_gap(a: f64, b: f64) -> f64 {
    let d = wrap(a - b);
    d.min(TAU - d)
}

impl RulingTrim {
    /// Read `face` on `surface`, when every edge of every wire is a ruling or
    /// an arc of a circle across the axis on the cylinder (each within ten
    /// linear tolerances, scaled by the cylinder's size and position).
    /// `None` otherwise, or when the face has no arc.
    #[must_use]
    pub fn read(topo: &Topology, face: &Face, tol: Tolerance) -> Option<Self> {
        let FaceSurface::Cylinder(surface) = face.surface() else {
            return None;
        };
        let radius = surface.radius();
        let axis = surface.axis();
        let scale = surface
            .origin()
            .0
            .iter()
            .fold(radius, |acc, value| acc.max(value.abs()));
        let near = 10.0 * tol.linear + 16.0 * f64::EPSILON * scale;
        let turns_with_u = surface.x_axis().cross(surface.y_axis()).dot(axis) > 0.0;
        let on_cylinder = |point: Point3| {
            let offset = point - surface.origin();
            let radial = offset - axis * offset.dot(axis);
            (radial.length() - radius).abs() <= near
        };
        let mut arcs = Vec::new();
        let mut rulings = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).ok()?.edges() {
                let edge = topo.edge(oriented.edge()).ok()?;
                let start = topo.vertex(edge.start()).ok()?.point();
                let end = topo.vertex(edge.end()).ok()?.point();
                if !(on_cylinder(start) && on_cylinder(end)) {
                    return None;
                }
                match edge.curve() {
                    EdgeCurve::Line => {
                        let run = end - start;
                        let along = run.dot(axis);
                        if (run - axis * along).length() > near {
                            return None;
                        }
                        rulings.push(wrap(surface.project_point(start).0));
                    }
                    EdgeCurve::Circle(circle) => {
                        let offset = circle.center() - surface.origin();
                        let off_axis = (offset - axis * offset.dot(axis)).length();
                        let normal = circle.normal();
                        if off_axis > near
                            || (circle.radius() - radius).abs() > near
                            || normal.cross(axis).length() > tol.angular.max(1e-12)
                        {
                            return None;
                        }
                        let (t0, t1) = edge.strict_domain().ok()?;
                        let sweep = t1 - t0;
                        if !(sweep > 0.0 && sweep <= TAU + 1e-12) {
                            return None;
                        }
                        let sweep = sweep.min(TAU);
                        let from = surface.project_point(start).0;
                        // The arc runs from its start vertex with the circle's
                        // parameter; the chart's `u` turns the same way when
                        // the two normals agree.
                        let with_u = (normal.dot(axis) > 0.0) == turns_with_u;
                        let low = if with_u { from } else { from - sweep };
                        arcs.push(Arc {
                            start: wrap(low),
                            sweep,
                            v: offset.dot(axis),
                        });
                    }
                    EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => return None,
                }
            }
        }
        if arcs.is_empty() {
            return None;
        }
        Some(Self {
            radius,
            arcs,
            rulings,
        })
    }

    /// Whether the arc covers chart angle `u` strictly inside, clear of its
    /// ends by `slack` radians.
    fn covers(arc: &Arc, u: f64, slack: f64) -> Option<bool> {
        if arc.sweep >= TAU {
            return Some(true);
        }
        let from_start = wrap(u - arc.start);
        if from_start <= slack
            || TAU - from_start <= slack
            || (from_start - arc.sweep).abs() <= slack
        {
            return None;
        }
        Some(from_start < arc.sweep)
    }

    /// The levels where the ruling at chart angle `u` crosses the boundary,
    /// in order, or `None` when `u` is within `band` (a length on the
    /// cylinder) of a ruling edge or an arc end.
    fn crossings(&self, u: f64, band: f64) -> Option<Vec<f64>> {
        let slack = band / self.radius;
        let u = wrap(u);
        if self
            .rulings
            .iter()
            .any(|&ruling| angular_gap(u, ruling) <= slack)
        {
            return None;
        }
        let mut levels = Vec::new();
        for arc in &self.arcs {
            if Self::covers(arc, u, slack)? {
                levels.push(arc.v);
            }
        }
        levels.compact_sort_unstable_by(f64::total_cmp);
        Some(levels)
    }

    /// Whether the chart point `(u, v)` lies on the face: `None` within
    /// `band` of the boundary.
    #[must_use]
    pub fn contains(&self, (u, v): (f64, f64), band: f64) -> Option<bool> {
        let levels = self.crossings(u, band)?;
        if levels.iter().any(|&level| (level - v).abs() <= band) {
            return None;
        }
        Some(levels.iter().filter(|&&level| level < v).count() % 2 == 1)
    }

    /// A point well inside the face: on the ruling midway across the widest
    /// angular gap between ruling edges and arc ends, at the middle of the
    /// longest stretch of the face along it. `None` when the reading leaves
    /// no such stretch (an inconsistent boundary).
    #[must_use]
    pub fn interior(&self, surface: &CylindricalSurface) -> Option<Point3> {
        let mut stops: Vec<f64> = self.rulings.clone();
        for arc in self.arcs.iter().filter(|arc| arc.sweep < TAU) {
            stops.push(arc.start);
            stops.push(wrap(arc.start + arc.sweep));
        }
        let u = if stops.is_empty() {
            0.0
        } else {
            stops.compact_sort_unstable_by(f64::total_cmp);
            let mut best = (
                stops[0] + TAU - stops[stops.len() - 1],
                stops[stops.len() - 1],
            );
            for pair in stops.windows(2) {
                let gap = pair[1] - pair[0];
                if gap > best.0 {
                    best = (gap, pair[0]);
                }
            }
            if best.0 <= 0.0 {
                return None;
            }
            wrap(best.1 + 0.5 * best.0)
        };
        let levels = self.crossings(u, 0.0)?;
        if levels.len() % 2 != 0 {
            return None;
        }
        let (length, low) = levels
            .chunks_exact(2)
            .map(|pair| (pair[1] - pair[0], pair[0]))
            .fold((0.0, 0.0), |best, candidate| {
                if candidate.0 > best.0 {
                    candidate
                } else {
                    best
                }
            });
        (length > 0.0).then(|| surface.evaluate(u, 0.5f64.mul_add(length, low)))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::vec::Vec3;

    fn trim(arcs: &[(f64, f64, f64)], rulings: &[f64]) -> RulingTrim {
        RulingTrim {
            radius: 2.0,
            arcs: arcs
                .iter()
                .map(|&(start, sweep, v)| Arc { start, sweep, v })
                .collect(),
            rulings: rulings.to_vec(),
        }
    }

    /// A band whose bottom rim steps up between `1` and `2` radians (a boss
    /// wall unified over a block's top) and whose top rim is a whole circle.
    #[test]
    fn a_stepped_band_reads_by_parity() {
        let band = trim(
            &[(2.0, TAU - 1.0, 0.0), (1.0, 1.0, 5.0), (0.0, TAU, 10.0)],
            &[1.0, 2.0],
        );
        assert_eq!(band.contains((0.0, 3.0), 1e-9), Some(true));
        assert_eq!(band.contains((1.5, 3.0), 1e-9), Some(false));
        assert_eq!(band.contains((1.5, 7.0), 1e-9), Some(true));
        assert_eq!(band.contains((0.0, 11.0), 1e-9), Some(false));
        assert_eq!(band.contains((0.0, -1.0), 1e-9), Some(false));
        assert_eq!(band.contains((1.0, 3.0), 1e-9), None);
        assert_eq!(band.contains((0.0, 5.0 + 1e-12), 1e-9), Some(true));
        assert_eq!(band.contains((1.5, 5.0 + 1e-12), 1e-9), None);
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap();
        let inside = band.interior(&surface).unwrap();
        let (u, v) = surface.project_point(inside);
        assert_eq!(band.contains((u, v), 1e-6), Some(true));
        // Midway across the widest gap between the step's rulings, where the
        // band runs from 0 to 10.
        assert!((wrap(u) - (2.0 + 0.5 * (TAU - 1.0))).abs() < 1e-9, "{u}");
        assert!((v - 5.0).abs() < 1e-9, "{v}");
    }

    /// An arc run once each way (a slit) leaves material on both sides.
    #[test]
    fn a_slit_keeps_material_on_both_sides() {
        let slit = trim(
            &[
                (0.0, TAU, 0.0),
                (0.5, 1.0, 4.0),
                (0.5, 1.0, 4.0),
                (0.0, TAU, 10.0),
            ],
            &[],
        );
        assert_eq!(slit.contains((1.0, 3.0), 1e-9), Some(true));
        assert_eq!(slit.contains((1.0, 6.0), 1e-9), Some(true));
        assert_eq!(slit.contains((1.0, 4.0), 1e-9), None);
        assert_eq!(slit.contains((0.5, 6.0), 1e-9), None);
    }
}
