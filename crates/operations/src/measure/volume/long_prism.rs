//! Volume of a straight run of parallel edges with local features at one end.
//!
//! At a distance L from the origin a rotated unit cross-section loses O(ε L)
//! in its stored vertices. Multiplying that section by L loses O(ε L²) in
//! volume, even with an exact determinant. Neither moving the tetrahedron
//! reference nor compensating the final sum recovers the missing digits.
//!
//! Two families of parallel planes give the long edges a common direction.
//! In a frame along it, the two transverse coordinates are constant on each
//! such edge. Read them at the better-resolved end, retaining each vertex's
//! own axial coordinate. Only one coordinate of any determinant is now large.
//! Integrate each wire separately so a small hole never shares a triangle
//! with the remote end. For a simple oblique prism, integrate the near cap
//! against the measured translation directly, including any component
//! tangential to an oblique end. No geometry or topology is changed.

use std::collections::BTreeMap;

use remus_math::frame::Frame3;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{edge_to_face_map_for_faces, solid_edges};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::WireId;

use super::planar_face_area_is_consistent;

/// Require a gain of at least eight bits of coordinate resolution. This
/// selects a summation method, never a tolerance on the model.
const GAIN: f64 = 256.0;

fn radius(p: Point3) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

/// Require a whole outline near the origin. A single vertex there (as on
/// an ordinary cube) says nothing about the resolution of a section.
fn seed(topo: &Topology, faces: &[FaceId]) -> Option<(Point3, f64)> {
    let mut closest = f64::INFINITY;
    let mut farthest = 0.0_f64;
    let mut origin = None;
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        if !matches!(face.surface(), FaceSurface::Plane { .. }) {
            return None;
        }
        let mut extent = 0.0_f64;
        let mut anchor = None;
        for oe in topo.wire(face.outer_wire()).ok()?.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            let p = topo.vertex(oe.oriented_start(edge)).ok()?.point();
            extent = extent.max(radius(p));
            anchor = Some(p);
        }
        farthest = farthest.max(extent);
        if extent < closest {
            closest = extent;
            origin = anchor;
        }
    }
    (closest * GAIN < farthest).then_some((origin?, farthest / GAIN))
}

fn normal(topo: &Topology, fid: FaceId) -> Option<Vec3> {
    let FaceSurface::Plane { normal, .. } = topo.face(fid).ok()?.surface() else {
        return None;
    };
    Some(*normal)
}

/// A single straight extrusion sweeps its oriented cap area through
/// the full translation. Projecting the shift onto the wall direction
/// first would change the determinant for an oblique cap. Verify the
/// correspondence around both ends before using this formula. The
/// ordinary per-ruling, shell and area checks below still apply.
fn cap_sweep(
    topo: &Topology,
    faces: &[FaceId],
    feet: &BTreeMap<VertexId, Point3>,
    near: f64,
) -> Option<f64> {
    if faces.len() != 6 || feet.len() != 4 {
        return None;
    }
    let mut base = None;
    let mut end = None;
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        if !face.inner_wires().is_empty() {
            return None;
        }
        let edges = topo.wire(face.outer_wire()).ok()?.edges();
        if edges.len() != 4 {
            return None;
        }
        let mut points = [Point3::new(0.0, 0.0, 0.0); 4];
        let mut remote = 0;
        for (i, oe) in edges.iter().enumerate() {
            let id = oe.oriented_start(topo.edge(oe.edge()).ok()?);
            let p = topo.vertex(id).ok()?.point();
            points[i] = if radius(p) > near {
                remote += 1;
                *feet.get(&id)?
            } else {
                p
            };
        }
        match remote {
            0 if base.is_none() => base = Some(points),
            4 if end.is_none() => end = Some(points),
            2 => (),
            _ => return None,
        }
    }
    let a = base?;
    let b = end?;
    let start = b.iter().position(|p| *p == a[0])?;
    if !(0..4).all(|i| a[i] == b[(start + 4 - i) % 4]) {
        return None;
    }
    // The diagonal cross is twice the oriented cap area. Keep the
    // entire scalar triple product expanded: cancellation can happen
    // both within the cross and between components in the final dot.
    let u = difference(a[2], a[0]);
    let v = difference(a[3], a[1]);
    let mut sum = Expansion::default();
    let mut first = None;
    for (&tip, &foot) in feet {
        let point = topo.vertex(tip).ok()?.point();
        let span = point - foot;
        let reference = *first.get_or_insert(span);
        if (span - reference).length() > 8.0 * f64::EPSILON * reference.length() {
            return None;
        }
        let w = difference(point, foot);
        for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
            sum.add_product(u[i], v[j], w[k]);
            sum.add_product(u[j], v[i], w[k].map(|x| -x));
        }
    }
    let volume = sum.0.iter().sum::<f64>().abs() * 0.125;
    (volume.is_finite() && volume > 0.0).then_some(volume)
}

// Error-free sum, least significant component first.
fn two_sum(a: f64, b: f64) -> [f64; 2] {
    let high = a + b;
    let part = high - a;
    [(a - (high - part)) + (b - part), high]
}

fn difference(a: Point3, b: Point3) -> [[f64; 2]; 3] {
    std::array::from_fn(|i| two_sum(a.0[i], -b.0[i]))
}

#[derive(Default)]
struct Expansion(Vec<f64>);

impl Expansion {
    // Grow a non-overlapping expansion in place, discarding zero terms.
    fn add(&mut self, mut value: f64) {
        let mut written = 0;
        for i in 0..self.0.len() {
            let [low, high] = two_sum(value, self.0[i]);
            if low != 0.0 {
                self.0[written] = low;
                written += 1;
            }
            value = high;
        }
        self.0.truncate(written);
        if value != 0.0 {
            self.0.push(value);
        }
    }

    fn add_product(&mut self, a: [f64; 2], b: [f64; 2], c: [f64; 2]) {
        use remus_math::fma::fma;
        for x in a.into_iter().filter(|x| *x != 0.0) {
            for y in b.into_iter().filter(|y| *y != 0.0) {
                let xy = x * y;
                for part in [fma(x, y, -xy), xy] {
                    if part == 0.0 {
                        continue;
                    }
                    for z in c.into_iter().filter(|z| *z != 0.0) {
                        let product = part * z;
                        self.add(fma(part, z, -product));
                        self.add(product);
                    }
                }
            }
        }
    }
}

struct Run {
    frame: Frame3,
    near: f64,
    // A distant vertex must have one unambiguous ruling back to a near one.
    feet: BTreeMap<VertexId, Point3>,
    constant: [bool; 3],
    common_shift: [bool; 3],
    prism_volume: Option<f64>,
    oblique: bool,
}

impl Run {
    fn read(topo: &Topology, solid: SolidId, faces: &[FaceId]) -> Option<Self> {
        let (origin, near) = seed(topo, faces)?;
        let uses = edge_to_face_map_for_faces(topo, faces).ok()?;
        let mut feet = BTreeMap::new();
        let mut walls = None;
        let mut constant = [true; 3];
        let mut common_shift = [true; 3];
        let mut reference = None;
        for eid in solid_edges(topo, solid).ok()? {
            let edge = topo.edge(eid).ok()?;
            let [a, b] = uses.get(&eid.index())?.as_slice() else {
                return None;
            };
            if a == b || !matches!(edge.curve(), EdgeCurve::Line) {
                return None;
            }
            let p = topo.vertex(edge.start()).ok()?.point();
            let q = topo.vertex(edge.end()).ok()?.point();
            let (foot, tip) = match (radius(p) <= near, radius(q) <= near) {
                (true, false) => (p, edge.end()),
                (false, true) => (q, edge.start()),
                _ => continue,
            };
            // Compare all rulings in near-to-far order. A common shift of
            // equal-length rulings translates the end without tapering it.
            let span = topo.vertex(tip).ok()?.point() - foot;
            let first = *reference.get_or_insert(span);
            let same_length =
                (span.length() - first.length()).abs() <= 8.0 * f64::EPSILON * first.length();
            for (i, fixed) in constant.iter_mut().enumerate() {
                common_shift[i] &= same_length && (span.0[i] - first.0[i]) == 0.0;
                *fixed &= (p.0[i] - q.0[i]) == 0.0;
            }
            // Exact equality up to sign and order. A taper, even one
            // within angular tolerance, must not become an extrusion.
            let (n, m) = (normal(topo, *a)?, normal(topo, *b)?);
            let (u, v) = *walls.get_or_insert((n, m));
            let parallel = |x: Vec3, y: Vec3| x == y || x == -y;
            if !(parallel(n, u) && parallel(m, v) || parallel(n, v) && parallel(m, u))
                || feet.insert(tip, foot).is_some()
            {
                return None;
            }
        }
        let (u, v) = walls?;
        let axis = u.normalize().ok()?.cross(v.normalize().ok()?);
        // Keep the amplification from normalising the cross product below two.
        if axis.length() < 0.5 {
            return None;
        }
        let frame = Frame3::from_normal(origin, axis).ok()?;
        let mut oblique = false;
        let mut tangent = [true; 3];
        // A common transverse shift leaves the volume unchanged only
        // when it slides the far end within its own plane. Keep the
        // ordinary rounding gate for oblique caps, including stepped
        // ends where just one of the remote faces is oblique.
        for &fid in faces {
            let n = normal(topo, fid)?;
            if [u, -u, v, -v].contains(&n)
                || n.normalize().ok()?.cross(frame.z).length() <= 8.0 * f64::EPSILON
            {
                continue;
            }
            let face = topo.face(fid).ok()?;
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wid).ok()?.edges() {
                    let e = topo.edge(oe.edge()).ok()?;
                    if feet.contains_key(&e.start()) || feet.contains_key(&e.end()) {
                        oblique = true;
                        // First require tangency of the world shift. The
                        // axial part retained by point() is checked there.
                        for (i, shared) in tangent.iter_mut().enumerate() {
                            *shared &= n.0[i] == 0.0;
                        }
                    }
                }
            }
        }
        // Only the projected reconstruction discards transverse motion.
        // A direct cap sweep retains the full measured displacement.
        let prism_volume = if oblique {
            cap_sweep(topo, faces, &feet, near)
        } else {
            None
        };
        if prism_volume.is_none() {
            for (shared, allowed) in common_shift.iter_mut().zip(tangent) {
                *shared &= allowed;
            }
        }
        Some(Self {
            frame,
            near,
            feet,
            constant,
            common_shift,
            prism_volume,
            oblique: oblique && prism_volume.is_none(),
        })
    }

    fn point(&self, topo: &Topology, id: VertexId) -> Option<Vec3> {
        let p = topo.vertex(id).ok()?.point();
        let f = self.frame;
        let q = if radius(p) <= self.near {
            p
        } else {
            let foot = *self.feet.get(&id)?;
            let span = p - foot;
            // Verify that the actual edge follows the two carriers to
            // floating-point roundoff, even for loose input tolerances.
            // Compare component by component: a large x cannot justify
            // losing a small, precisely represented change in y.
            let residual = span - f.z * span.dot(f.z);
            if radius(p) < GAIN * radius(foot)
                || (0..3).any(|i| {
                    // Cancellation in the wall-normal cross product can tilt
                    // an axis out of a coordinate plane. Allow that error only
                    // if every ruling preserves this coordinate. A single
                    // level edge opposite a sloping one can be a taper.
                    let allowance = if self.constant[i] {
                        8.0 * f64::EPSILON * span.length()
                    } else if f.z.0[i] == 0.0 {
                        0.0
                    } else {
                        // When endpoint rounding dominates, require the
                        // projected span strictly inside the open interval
                        // of possible differences. At its boundary a full
                        // spacing of taper is indistinguishable from two
                        // opposite rounding ties. Reserve projection error
                        // inside that interval instead of extending it.
                        let spacing = |x: f64| x.abs().next_up() - x.abs();
                        let endpoints = 0.5 * (spacing(p.0[i]) + spacing(foot.0[i]));
                        let projection = 8.0 * f64::EPSILON * span.0[i].abs();
                        // For a world shift d along a tangent axis i, we
                        // discard d*(e_i - z_i*z), not d*e_i. The retained
                        // axial term d*z_i changes the cap separation along
                        // the ruling. Only allow a shared endpoint tie if
                        // even its upper bound is below half a spacing of
                        // the run length. Otherwise use the ordinary gate.
                        let compatible = !self.oblique || {
                            let length = span.length();
                            (endpoints + projection) * f.z.0[i].abs()
                                < 0.5 * (length - length.next_down())
                        };
                        if self.common_shift[i] && compatible {
                            endpoints + projection
                        } else {
                            projection.max((endpoints - projection).next_down())
                        }
                    };
                    !allowance.is_finite()
                        || !residual.0[i].is_finite()
                        || residual.0[i].abs() > allowance
                })
            {
                return None;
            }
            foot
        };
        let local = q - f.origin;
        Some(Vec3::new(
            local.dot(f.x),
            local.dot(f.y),
            (p - f.origin).dot(f.z),
        ))
    }

    /// Twice the vector area and six times the signed tetrahedron sum.
    fn wire(&self, topo: &Topology, wid: WireId) -> Option<(Vec3, f64)> {
        let wire = topo.wire(wid).ok()?;
        if !wire.is_closed() || wire.edges().len() < 3 {
            return None;
        }
        let last = wire.edges().last()?;
        let mut end = last.oriented_end(topo.edge(last.edge()).ok()?);
        let mut points = wire.edges().iter().map(|oe| {
            let edge = topo.edge(oe.edge()).ok()?;
            let start = oe.oriented_start(edge);
            if start != end {
                return None;
            }
            end = oe.oriented_end(edge);
            self.point(topo, start)
        });
        let a = points.next()??;
        let mut b = points.next()??;
        let mut area = Vec3::new(0.0, 0.0, 0.0);
        for c in points {
            let c = c?;
            area += (b - a).cross(c - a);
            b = c;
        }
        // det(a,b,c) = a · ((b−a) × (c−a)) in the common run frame.
        Some((area, a.dot(area)))
    }
}

pub(super) fn volume(topo: &Topology, solid: SolidId, deflection: f64) -> Option<f64> {
    let body = topo.solid(solid).ok()?;
    if !body.inner_shells().is_empty() {
        return None;
    }
    let shell = body.outer_shell();
    let faces = topo.shell(shell).ok()?.faces();
    let run = Run::read(topo, solid, faces)?;
    if !remus_check::validate::shell::check_shell_orientation(topo, shell)
        .ok()?
        .is_empty()
    {
        return None;
    }
    let mut total = 0.0;
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        let (mut area, mut six) = run.wire(topo, face.outer_wire())?;
        for &wid in face.inner_wires() {
            let (inner, v) = run.wire(topo, wid)?;
            area += inner;
            six += v;
        }
        let n = normal(topo, fid)?;
        let f = run.frame;
        let signed_area = area.dot(
            Vec3::new(n.dot(f.x), n.dot(f.y), n.dot(f.z))
                .normalize()
                .ok()?,
        ) / 2.0;
        if !signed_area.is_finite()
            || signed_area <= 0.0
            || !planar_face_area_is_consistent(topo, fid, signed_area, 0.0, deflection)
        {
            return None;
        }
        total += if face.is_reversed() { -six } else { six };
    }
    total
        .is_finite()
        .then_some(run.prism_volume.unwrap_or_else(|| total.abs() / 6.0))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::primitives::make_box;
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;
    use remus_topology::explorer::{solid_faces, solid_vertices};

    #[test]
    fn decline_even_a_shallow_taper_and_an_unexplained_vertex_shift() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 1e6, 1.0, 1.0).unwrap();
        assert!(volume(&topo, solid, 0.001).is_some());
        // A 1e-16 slope, below angular tolerance, changes volume by 5e-5.
        // First leave the carrier alone. The 1e-10 change in y is well
        // resolved even though x is a million units long.
        for vid in solid_vertices(&topo, solid).unwrap() {
            let v = topo.vertex_mut(vid).unwrap();
            let p = v.point();
            if p.x() > 0.0 && p.y() > 0.0 {
                v.set_point(p + Vec3::new(0.0, 1e-10, 0.0));
            }
        }
        assert!(volume(&topo, solid, 0.001).is_none());
        let faces = solid_faces(&topo, solid).unwrap();
        let back = faces
            .iter()
            .copied()
            .find(|&fid| normal(&topo, fid).unwrap().y() > 0.0)
            .unwrap();
        topo.face_mut(back)
            .unwrap()
            .set_surface(FaceSurface::Plane {
                normal: Vec3::new(-1e-16, 1.0, 0.0),
                d: 1.0,
            });
        assert!(Run::read(&topo, solid, &faces).is_none());
        let actual = crate::measure::solid_volume(&topo, solid, 0.001).unwrap();
        assert!((actual - 1_000_000.000_05).abs() < 1e-9, "{actual}");
    }

    #[test]
    fn the_last_end_can_be_the_better_resolved_one() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 1e6, 1.0, 1.0).unwrap();
        transform_solid(&mut topo, solid, &Mat4::translation(-1e6, 0.0, 0.0)).unwrap();
        transform_solid(&mut topo, solid, &Mat4::rotation_z(-0.43)).unwrap();
        let actual = volume(&topo, solid, 0.001).unwrap();
        assert!((actual - 1e6).abs() <= 4e-9, "{actual}");
    }

    #[test]
    fn require_an_oriented_closed_shell_and_a_better_resolved_end() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 1e6, 1.0, 1.0).unwrap();
        let faces = solid_faces(&topo, solid).unwrap();
        let open = topo.add_shell(remus_topology::shell::Shell::new(faces[1..].to_vec()).unwrap());
        let sheet = topo.add_solid(remus_topology::solid::Solid::new(open, vec![]));
        assert!(volume(&topo, sheet, 0.001).is_none());
        topo.face_mut(faces[0]).unwrap().set_reversed(true);
        assert!(volume(&topo, solid, 0.001).is_none());
        for &fid in &faces {
            topo.face_mut(fid).unwrap().set_reversed(true);
        }
        let inverted = volume(&topo, solid, 0.001).unwrap();
        assert!((inverted - 1e6).abs() < 1e-9);
        transform_solid(&mut topo, solid, &Mat4::translation(-5e5, 0.0, 0.0)).unwrap();
        assert!(volume(&topo, solid, 0.001).is_none());
    }
}
