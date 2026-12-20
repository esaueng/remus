//! Sphere faces trimmed by circles and by fitted sections shared with
//! cylinders, cut through the same certified crossings as a cylinder trim.
//! A shell may hold patches of several spheres beside planes and walls, as
//! chained booleans leave it; each patch is cut on its own carrier.
//!
//! A stored sphere loop runs with its patch on the left looking down the
//! carrier's outward normal, whether or not the face is reversed (see
//! `shared_sphere_rim`). Let a section circle run counterclockwise about
//! the cut normal `n`. Where it meets the trim transversally, the trim's
//! tangent `T` has a component along `n` of proven sign, and the circle's
//! tangent `C'` lies in the cut plane. In the sphere's tangent plane the
//! patch side `N x T` then meets `C'` with the opposite sign to `T . n`:
//! the circle enters the patch exactly where the stored trim descends
//! through the plane. Membership of every arc follows from its first
//! crossing, so no arc is ever classified by a sampled probe.
//!
//! That reading holds only on a shell whose faces agree about the sphere
//! patches' sides: every edge of a patch is used by exactly two faces of
//! the shell, once each way relative to the shell's outward normal. A
//! shell that breaks this is refused before any patch is read.

use super::{
    BOTH, CarrierTrim, Circle3D, Conic, Cut, FaceId, FaceSurface, Limits, Point3, Result, Span,
    TAU, Tolerance, Topology, unsupported,
};
use super::{Carrier, CompactSort, EdgeId};

#[cfg(test)]
mod tests;

#[cfg(test)]
mod chain_tests;

fn unresolved() -> crate::OperationsError {
    unsupported("unresolved spherical trim crossing")
}

impl Cut {
    /// Sections of a shell whose faces are patches of one or more spheres,
    /// planes and cylinder walls. Only the sphere patches are cut here,
    /// each on its own carrier's section circle; the planes and walls are
    /// cut by their own readers.
    pub(super) fn trimmed_spheres(
        &self,
        topo: &Topology,
        faces: &[FaceId],
        limits: &mut Limits,
    ) -> Result<()> {
        if !rims_agree(topo, faces)? {
            return Err(unsupported("inconsistent spherical trim orientation"));
        }
        let mut trims = Vec::new();
        for &id in faces {
            let face = topo.face(id)?;
            match face.surface() {
                FaceSurface::Sphere(s) => {
                    trims.push((s, CarrierTrim::read(topo, face, Carrier::Sphere(s))?));
                }
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) => {}
                FaceSurface::Cone(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => {
                    return Err(unresolved());
                }
            }
        }
        for (sphere, trim) in &trims {
            let h = self.planar_height(sphere.center())?;
            let r = sphere.radius();
            if !h.is_finite() || !r.is_finite() {
                return Err(unresolved());
            }
            if h.abs() >= r {
                continue;
            }
            let circle = Circle3D::new(
                sphere.center() - self.normal * h,
                self.normal,
                ((r - h.abs()) * (r + h.abs())).sqrt(),
            )?;
            trim.clip_sphere(self, &circle, limits)?;
        }
        Ok(())
    }
}

// Whether every edge of a sphere face is used twice in the shell, once
// each way relative to the shell's outward normal.
fn rims_agree(topo: &Topology, faces: &[FaceId]) -> Result<bool> {
    let mut uses = std::collections::BTreeMap::<EdgeId, Vec<bool>>::new();
    let mut rims = Vec::new();
    for &id in faces {
        let face = topo.face(id)?;
        let sphere = matches!(face.surface(), FaceSurface::Sphere(_));
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for edge in topo.wire(wire)?.edges() {
                uses.entry(edge.edge())
                    .or_default()
                    .push(edge.is_forward() != face.is_reversed());
                if sphere {
                    rims.push(edge.edge());
                }
            }
        }
    }
    Ok(rims
        .iter()
        .all(|edge| matches!(uses.get(edge).map(Vec::as_slice), Some([a, b]) if a != b)))
}

// Crossings of a circle in the cut plane, counterclockwise about its
// normal, as (angle, enters) sorted by angle. Enter and leave alternate.
fn events(circle: &Circle3D, hits: Vec<(Point3, f64)>) -> Result<Vec<(f64, bool)>> {
    let tol = Tolerance::new().linear;
    let mut events = Vec::with_capacity(hits.len());
    for (p, direction) in hits {
        let t = circle.project(p);
        if !t.is_finite() || direction == 0. || (circle.evaluate(t) - p).length() > tol {
            return Err(unresolved());
        }
        events.push((t, direction < 0.));
    }
    events.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    for (i, &(t, enters)) in events.iter().enumerate() {
        let next = events[(i + 1) % events.len()];
        let gap = (next.0 - t).rem_euclid(TAU);
        if next.1 == enters || (events.len() > 1 && gap * circle.radius() <= tol) {
            return Err(unresolved());
        }
    }
    Ok(events)
}

impl CarrierTrim<'_> {
    fn clip_sphere(&self, cut: &Cut, circle: &Circle3D, limits: &mut Limits) -> Result<()> {
        let curve = Conic::Circle(circle.clone());
        let events = events(circle, self.crossings(cut)?)?;
        if events.is_empty() {
            if self.sphere_contains(circle.evaluate(0.))? {
                limits.push(Span::conic(&curve, 0., TAU), BOTH);
            }
            return Ok(());
        }
        for (i, &(from, enters)) in events.iter().enumerate() {
            if enters {
                let to = events[(i + 1) % events.len()].0;
                let to = if to <= from { to + TAU } else { to };
                limits.push(Span::conic(&curve, from, to), BOTH);
            }
        }
        Ok(())
    }

    // Walk a great circle from the point to the trim. It passes through a
    // point of some piece, so it meets the trim. The first crossing ahead
    // decides: entering means the point was outside.
    fn sphere_contains(&self, p: Point3) -> Result<bool> {
        let Carrier::Sphere(sphere) = self.wall else {
            return Err(unresolved());
        };
        let o = sphere.center();
        let tol = Tolerance::new().linear;
        let step = self.pieces.len().div_ceil(8).max(1);
        for piece in self.pieces.iter().step_by(step) {
            let mut work = piece.net.clone();
            for k in (1..work.len()).rev() {
                for j in 0..k {
                    work[j] = work[j].mix(work[j + 1], 0.5);
                }
            }
            let q = o + work[0].point();
            let normal = (p - o).cross(q - o);
            if !normal.length().is_finite() || normal.length() <= tol * sphere.radius() {
                continue;
            }
            let Ok(aux) = Cut::new(o, normal) else {
                continue;
            };
            let Ok(great) = Circle3D::new(o, aux.normal, sphere.radius()) else {
                continue;
            };
            let Ok(hits) = self.crossings(&aux) else {
                continue;
            };
            let Ok(events) = events(&great, hits) else {
                continue;
            };
            let start = great.project(p);
            let Some(&(t, enters)) = events.iter().min_by(|a, b| {
                (a.0 - start)
                    .rem_euclid(TAU)
                    .total_cmp(&(b.0 - start).rem_euclid(TAU))
            }) else {
                continue;
            };
            let ahead = (t - start).rem_euclid(TAU) * sphere.radius();
            if ahead <= tol || (TAU * sphere.radius() - ahead) <= tol {
                return Err(unresolved());
            }
            return Ok(!enters);
        }
        Err(unresolved())
    }
}
