//! Cone faces on both nappes of their carrier, against an independent
//! quadrature of the physical surface.
//!
//! A `ConicalSurface` is the double cone `P(u, v) = A + v (cos a ρ(u) +
//! sin a â)`: at `v < 0` the point at longitude `u` lies at `−ρ(u)`, half a
//! turn round the axis from where `project_point` (which answers the point's
//! own longitude) says. A face whose boundary lies below the apex therefore
//! reads its own mirror image across the axis unless the integrator charts it
//! on the reversed-axis carrier, where it lies at `v > 0`.
//!
//! The oracle never touches the carrier: it walks the band
//! `Q(φ, s) = A + s (cos a (cos φ x̂ + sin φ ŷ) + σ sin a â)` (`σ = ±1` the
//! nappe) on a Gauss–Legendre product grid, with the outward normal
//! `±∂Q/∂φ × ∂Q/∂s` (radial component positive), and sums exactly the
//! integrands the accumulator documents.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::curves::Circle3D;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::{
    FaceContribution, analytic_face_area, boundary_face_area, integrate_face_area,
    integrate_face_fixed_about, integrate_face_fixed_flux_about,
    integrate_face_fixed_volume_flux_about,
};

/// A band of the cone with apex `apex`, axis `ẑ`, half-angle `a`, between
/// generator distances `s0 < s1` and longitudes `φ0 < φ1`, on the nappe
/// `sigma` (`+1` above the apex, `−1` below).
pub(super) struct Band {
    pub(super) apex: Point3,
    pub(super) a: f64,
    pub(super) s: (f64, f64),
    pub(super) phi: (f64, f64),
    pub(super) sigma: f64,
}

impl Band {
    pub(super) fn point(&self, phi: f64, s: f64) -> Point3 {
        let (sin_a, cos_a) = self.a.sin_cos();
        self.apex
            + Vec3::new(
                s * cos_a * phi.cos(),
                s * cos_a * phi.sin(),
                self.sigma * s * sin_a,
            )
    }

    /// The independent reading of the band about `reference`.
    pub(super) fn oracle(&self, reference: Point3) -> FaceContribution {
        let (sin_a, cos_a) = self.a.sin_cos();
        let mut c = zero();
        let gauss = gauss_legendre_points(20);
        let (half_phi, mid_phi) = (
            (self.phi.1 - self.phi.0) / 2.0,
            f64::midpoint(self.phi.0, self.phi.1),
        );
        let (half_s, mid_s) = (
            (self.s.1 - self.s.0) / 2.0,
            f64::midpoint(self.s.0, self.s.1),
        );
        for gp in gauss {
            let phi = half_phi.mul_add(gp.x, mid_phi);
            for gs in gauss {
                let s = half_s.mul_add(gs.x, mid_s);
                let w = gp.w * half_phi * gs.w * half_s;
                let d_phi = Vec3::new(-s * cos_a * phi.sin(), s * cos_a * phi.cos(), 0.0);
                let d_s = Vec3::new(cos_a * phi.cos(), cos_a * phi.sin(), self.sigma * sin_a);
                let mut n = d_phi.cross(d_s);
                // Outward: away from the axis.
                if n.x() * phi.cos() + n.y() * phi.sin() < 0.0 {
                    n = -n;
                }
                let n_len = n.length();
                let p = self.point(phi, s) - reference;
                c.area += w * n_len;
                c.volume += w * p.dot(n) / 3.0;
                c.volume_moment_x += w * 0.5 * p.x() * p.x() * n.x();
                c.volume_moment_y += w * 0.5 * p.y() * p.y() * n.y();
                c.volume_moment_z += w * 0.5 * p.z() * p.z() * n.z();
                c.volume_second_x += w * p.x().powi(3) * n.x() / 3.0;
                c.volume_second_y += w * p.y().powi(3) * n.y() / 3.0;
                c.volume_second_z += w * p.z().powi(3) * n.z() / 3.0;
                c.volume_product_xy += w * 0.5 * p.x() * p.x() * p.y() * n.x();
                c.volume_product_xz += w * 0.5 * p.x() * p.x() * p.z() * n.x();
                c.volume_product_yz += w * 0.5 * p.y() * p.y() * p.z() * n.y();
                c.centroid_x += w * p.x() * n_len;
                c.centroid_y += w * p.y() * n_len;
                c.centroid_z += w * p.z() * n_len;
            }
        }
        c
    }

    /// The band as a face on `carrier`, wound counter-clockwise about the
    /// outward normal. The near rim is a single vertex at the apex.
    fn face(&self, topo: &mut Topology, carrier: ConicalSurface) -> FaceId {
        self.face_with_tolerance(topo, carrier, 1e-9)
    }

    /// [`Self::face`] with vertices of tolerance `tolerance`.
    fn face_with_tolerance(
        &self,
        topo: &mut Topology,
        carrier: ConicalSurface,
        tolerance: f64,
    ) -> FaceId {
        let (sin_a, cos_a) = self.a.sin_cos();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let corners = [
            self.point(self.phi.0, self.s.0),
            self.point(self.phi.1, self.s.0),
            self.point(self.phi.1, self.s.1),
            self.point(self.phi.0, self.s.1),
        ];
        let apex = self.s.0 == 0.0;
        let first = topo.add_vertex(Vertex::new(corners[0], tolerance));
        let vertices = [
            first,
            if apex {
                first
            } else {
                topo.add_vertex(Vertex::new(corners[1], tolerance))
            },
            topo.add_vertex(Vertex::new(corners[2], tolerance)),
            topo.add_vertex(Vertex::new(corners[3], tolerance)),
        ];
        let rim =
            |s: f64| Circle3D::new(self.apex + z * (self.sigma * s * sin_a), z, s * cos_a).unwrap();
        let arc = |topo: &mut Topology, from: usize, to: usize, s: f64| {
            let circle = rim(s);
            let t0 = circle.project(corners[from]);
            let mut t1 = circle.project(corners[to]);
            if t1 <= t0 {
                t1 += std::f64::consts::TAU;
            }
            let mut edge = Edge::new(vertices[from], vertices[to], EdgeCurve::Circle(circle));
            edge.set_trim(Some((t0, t1)));
            topo.add_edge(edge)
        };
        let near = (!apex).then(|| arc(topo, 0, 1, self.s.0));
        let far = arc(topo, 3, 2, self.s.1);
        let right = topo.add_edge(Edge::new(vertices[1], vertices[2], EdgeCurve::Line));
        let left = topo.add_edge(Edge::new(vertices[3], vertices[0], EdgeCurve::Line));
        // Counter-clockwise about the outward normal: along +φ on the rim
        // nearer the apex above it, and against +φ below it (the outward
        // normal leans the other way along the axis).
        let mut edges = Vec::new();
        if let Some(near) = near {
            edges.push(OrientedEdge::new(near, true));
        }
        edges.extend([
            OrientedEdge::new(right, true),
            OrientedEdge::new(far, false),
            OrientedEdge::new(left, true),
        ]);
        if self.sigma < 0.0 {
            edges = edges
                .into_iter()
                .rev()
                .map(|e| OrientedEdge::new(e.edge(), !e.is_forward()))
                .collect();
        }
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(carrier)))
    }
}

fn zero() -> FaceContribution {
    FaceContribution {
        area: 0.0,
        volume: 0.0,
        volume_moment_x: 0.0,
        volume_moment_y: 0.0,
        volume_moment_z: 0.0,
        volume_second_x: 0.0,
        volume_second_y: 0.0,
        volume_second_z: 0.0,
        volume_product_xy: 0.0,
        volume_product_xz: 0.0,
        volume_product_yz: 0.0,
        centroid_x: 0.0,
        centroid_y: 0.0,
        centroid_z: 0.0,
    }
}

pub(super) fn terms(c: &FaceContribution) -> [(&'static str, f64); 14] {
    [
        ("area", c.area),
        ("volume", c.volume),
        ("mx", c.volume_moment_x),
        ("my", c.volume_moment_y),
        ("mz", c.volume_moment_z),
        ("qxx", c.volume_second_x),
        ("qyy", c.volume_second_y),
        ("qzz", c.volume_second_z),
        ("qxy", c.volume_product_xy),
        ("qxz", c.volume_product_xz),
        ("qyz", c.volume_product_yz),
        ("cx", c.centroid_x),
        ("cy", c.centroid_y),
        ("cz", c.centroid_z),
    ]
}

/// Compare every term, each at its own dimension of `scale`.
pub(super) fn assert_close(
    label: &str,
    got: &FaceContribution,
    want: &FaceContribution,
    scale: f64,
    tol: f64,
) {
    // Area ~ L², volume and centroid ~ L³, first moments ~ L⁴, second ~ L⁵.
    let dims = [2, 3, 4, 4, 4, 5, 5, 5, 5, 5, 5, 3, 3, 3];
    for ((name, g), ((_, w), dim)) in terms(got)
        .into_iter()
        .zip(terms(want).into_iter().zip(dims))
    {
        let bound = tol * scale.powi(dim);
        assert!(
            (g - w).abs() <= bound,
            "{label}: {name} reads {g}, oracle {w} (|Δ| {} > {bound})",
            (g - w).abs()
        );
    }
}

/// The carriers a face on nappe `sigma` can be written on: the one with its
/// axis along `ẑ` (the face at `v = sigma s`) and the one with its axis
/// reversed (at `v = −sigma s`).
pub(super) fn carriers(band: &Band) -> [(&'static str, ConicalSurface); 2] {
    let z = Vec3::new(0.0, 0.0, 1.0);
    [
        (
            "axis +z",
            ConicalSurface::new(band.apex, z, band.a).unwrap(),
        ),
        (
            "axis -z",
            ConicalSurface::new(band.apex, -z, band.a).unwrap(),
        ),
    ]
}

/// The two generators of a pointed sector reach the same vertex at
/// different longitudes, including when the rim crosses the chart seam.
#[test]
fn cone_sectors_keep_both_longitudes_at_the_apex() {
    for sigma in [1.0, -1.0] {
        for phi in [(0.3, 1.9), (5.8, 6.9), (2.9, 3.7), (1.7, 6.2)] {
            let band = Band {
                apex: Point3::new(2.0, -3.0, 1.0),
                a: 0.6,
                s: (0.0, 2.5),
                phi,
                sigma,
            };
            let reference = Point3::new(0.5, -2.0, 3.0);
            let want = band.oracle(reference);
            for (name, carrier) in carriers(&band) {
                let mut topo = Topology::new();
                let face = band.face(&mut topo, carrier);
                let got = integrate_face_fixed_about(&topo, face, 8, reference).unwrap();
                assert_close(name, &got, &want, 5.0, 1e-9);
            }
        }
    }
}

/// A quarter-turn band off the origin, on either nappe, written on either
/// carrier: every term against the oracle, about the origin and about a
/// reference off the axis, and its area through every area reader.
#[test]
fn a_band_reads_its_own_moments_on_either_nappe_and_carrier() {
    for scale in [1e-3, 1.0, 1e3] {
        for sigma in [1.0, -1.0] {
            let band = Band {
                apex: Point3::new(1.0 * scale, -2.0 * scale, 3.0 * scale),
                a: 0.6,
                s: (1.0 * scale, 2.5 * scale),
                phi: (0.3, 0.3 + std::f64::consts::FRAC_PI_2),
                sigma,
            };
            let length = 6.0 * scale;
            for (name, carrier) in carriers(&band) {
                let mut topo = Topology::new();
                let face = band.face(&mut topo, carrier);
                for reference in [
                    Point3::new(0.0, 0.0, 0.0),
                    band.apex + Vec3::new(-0.7, 1.9, 0.4) * scale,
                ] {
                    let label =
                        format!("scale {scale}, nappe {sigma}, {name}, about {reference:?}");
                    let want = band.oracle(reference);
                    let got = integrate_face_fixed_about(&topo, face, 8, reference).unwrap();
                    assert_close(
                        &label,
                        &got,
                        &want,
                        length + (reference - band.apex).length(),
                        1e-9,
                    );
                    let (flux_reading, _) =
                        integrate_face_fixed_flux_about(&topo, face, 8, reference).unwrap();
                    assert_close(
                        &format!("{label} (flux)"),
                        &flux_reading,
                        &want,
                        length + (reference - band.apex).length(),
                        1e-9,
                    );
                }
                let area = band.oracle(Point3::new(0.0, 0.0, 0.0)).area;
                for (reader, got) in [
                    (
                        "integrate_face_area",
                        integrate_face_area(&topo, face, 8).unwrap(),
                    ),
                    (
                        "analytic_face_area",
                        analytic_face_area(&topo, face, 8).unwrap(),
                    ),
                ] {
                    assert!(
                        (got.abs() - area).abs() <= 1e-9 * area,
                        "scale {scale}, nappe {sigma}, {name}: {reader} {got} vs {area}"
                    );
                }
                // The exact boundary reduction reads both nappes.
                let got = boundary_face_area(&topo, face).unwrap().unwrap();
                {
                    assert!(
                        (got - area).abs() <= 1e-9 * area,
                        "scale {scale}, nappe {sigma}, {name}: boundary area {got} vs {area}"
                    );
                }
            }
        }
    }
}

/// The face-integral cache on a band below its carrier's apex: a miss and
/// a hit of identical content read the uncached integrator bit for bit
/// (full contribution, volume term, area), a rigid translation of the band
/// is answered from the entry to rounding, and both agree with the oracle.
#[test]
fn the_face_cache_reads_a_band_below_the_apex_as_the_uncached_integrator() {
    use crate::properties::face_cache::FaceIntegralCache;

    let bits = |c: &FaceContribution| terms(c).map(|(_, value)| value.to_bits());
    let band = |shift: f64| Band {
        apex: Point3::new(1.0 + shift, -2.0, 3.0),
        a: 0.6,
        s: (1.0, 2.5),
        phi: (0.3, 0.3 + std::f64::consts::FRAC_PI_2),
        sigma: -1.0,
    };
    let reference = Point3::new(0.5, -1.0, 2.0);
    let (near, far) = (band(0.0), band(1e3));
    let mut topo = Topology::new();
    let near_face = near.face(&mut topo, carriers(&near)[0].1.clone());
    let far_face = far.face(&mut topo, carriers(&far)[0].1.clone());

    let uncached = integrate_face_fixed_about(&topo, near_face, 8, reference).unwrap();
    assert_close("uncached", &uncached, &near.oracle(reference), 8.0, 1e-9);
    let uncached_area = integrate_face_area(&topo, near_face, 8).unwrap();

    let mut cache = FaceIntegralCache::new();
    for pass in ["miss", "hit"] {
        let cached = cache
            .integrate_face_fixed_about(&topo, near_face, 8, reference)
            .unwrap();
        assert_eq!(bits(&cached), bits(&uncached), "{pass}: contribution");
        let term = cache
            .integrate_face_volume_about(&topo, near_face, 8, reference)
            .unwrap();
        let (fresh, _) = integrate_face_fixed_flux_about(&topo, near_face, 8, reference).unwrap();
        assert_eq!(
            term.volume.to_bits(),
            fresh.volume.to_bits(),
            "{pass}: volume term"
        );
        assert_eq!(
            term.area.to_bits(),
            fresh.area.to_bits(),
            "{pass}: volume-term area"
        );
        let area = cache.integrate_face_area(&topo, near_face, 8).unwrap();
        assert_eq!(area.to_bits(), uncached_area.to_bits(), "{pass}: area");
    }
    assert!(cache.stats().hits >= 3, "{:?}", cache.stats());

    // The translated band, about a reference translated with it.
    let moved = reference + Vec3::new(1e3, 0.0, 0.0);
    let translated = cache
        .integrate_face_volume_about(&topo, far_face, 8, moved)
        .unwrap();
    let (fresh, _) = integrate_face_fixed_flux_about(&topo, far_face, 8, moved).unwrap();
    let want = far.oracle(moved);
    for (what, got) in [
        ("translated hit", translated.volume),
        ("fresh", fresh.volume),
    ] {
        assert!(
            (got - want.volume).abs() <= 1e-9 * 8.0_f64.powi(3),
            "{what}: volume {got} vs oracle {}",
            want.volume
        );
    }
    assert!((translated.area - want.area).abs() <= 1e-9 * want.area);
}

/// A face whose boundary runs on both nappes has no single chart that reads
/// it (above the apex the carrier's own, below it the reversed one), so
/// every reading refuses it rather than mirror half of it.
#[test]
fn a_face_on_both_nappes_is_refused() {
    let above = Band {
        apex: Point3::new(1.0, -2.0, 3.0),
        a: 0.6,
        s: (1.0, 2.5),
        phi: (0.3, 1.8),
        sigma: 1.0,
    };
    let below = Band {
        sigma: -1.0,
        ..above
    };
    let mut topo = Topology::new();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let (sin_a, cos_a) = above.a.sin_cos();
    let corners = [
        above.point(above.phi.0, 2.0),
        above.point(above.phi.1, 2.0),
        below.point(below.phi.1, 2.0),
        below.point(below.phi.0, 2.0),
    ];
    let vertices: Vec<_> = corners
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-9)))
        .collect();
    let mut edges = Vec::new();
    for (from, to, sigma) in [(0, 1, 1.0), (2, 3, -1.0)] {
        let circle = Circle3D::new(above.apex + z * (sigma * 2.0 * sin_a), z, 2.0 * cos_a).unwrap();
        let t0 = circle.project(corners[from]);
        let mut t1 = circle.project(corners[to]);
        if t1 <= t0 {
            t1 += std::f64::consts::TAU;
        }
        let mut edge = Edge::new(vertices[from], vertices[to], EdgeCurve::Circle(circle));
        edge.set_trim(Some((t0, t1)));
        edges.push(topo.add_edge(edge));
    }
    let right = topo.add_edge(Edge::new(vertices[1], vertices[2], EdgeCurve::Line));
    let left = topo.add_edge(Edge::new(vertices[3], vertices[0], EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(edges[0], true),
                OrientedEdge::new(right, true),
                OrientedEdge::new(edges[1], true),
                OrientedEdge::new(left, true),
            ],
            true,
        )
        .unwrap(),
    );
    let carrier = ConicalSurface::new(above.apex, z, above.a).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(carrier)));
    let refusal = |error: crate::CheckError| {
        assert!(
            error.to_string().contains("both nappes"),
            "unexpected error: {error}"
        );
    };
    refusal(integrate_face_fixed_about(&topo, face, 8, above.apex).unwrap_err());
    refusal(integrate_face_area(&topo, face, 8).unwrap_err());
    assert!(boundary_face_area(&topo, face).unwrap().is_none());
}

/// The review's warm-cache repro: a 45° quarter band near `x = 1e6` whose
/// near rim stands `5e-10` above the apex (vertex tolerance `1e-10`) primes
/// the cache; the same band with only its carrier's apex raised `3e-9`
/// reaches both nappes and is refused uncached. The cache matches it to the
/// primed entry as a translation within rounding, and must refuse it too
/// rather than answer the primed term: a cone face is served only from an
/// identical entry.
#[test]
fn a_translated_cache_hit_rechecks_the_nappe() {
    use crate::properties::face_cache::FaceIntegralCache;

    let a = std::f64::consts::FRAC_PI_4;
    let band = Band {
        apex: Point3::new(1e6, 0.0, 0.0),
        a,
        s: (5e-10 / a.sin(), 1.25 / a.sin()),
        phi: (0.3, 0.3 + std::f64::consts::FRAC_PI_2),
        sigma: 1.0,
    };
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut topo = Topology::new();
    let primed = band.face_with_tolerance(
        &mut topo,
        ConicalSurface::new(band.apex, z, a).unwrap(),
        1e-10,
    );
    let raised = band.face_with_tolerance(
        &mut topo,
        ConicalSurface::new(band.apex + z * 3e-9, z, a).unwrap(),
        1e-10,
    );
    let reference = band.apex + Vec3::new(0.5, -0.25, 0.75);
    let refusal = integrate_face_fixed_volume_flux_about(&topo, raised, 8, reference).unwrap_err();
    assert!(refusal.to_string().contains("both nappes"), "{refusal}");

    let mut cache = FaceIntegralCache::new();
    let term = cache
        .integrate_face_volume_about(&topo, primed, 8, reference)
        .unwrap();
    let (fresh, _) = integrate_face_fixed_volume_flux_about(&topo, primed, 8, reference).unwrap();
    assert_eq!(term.volume.to_bits(), fresh.volume.to_bits());
    let warm = cache.integrate_face_volume_about(&topo, raised, 8, reference);
    assert!(
        warm.as_ref()
            .is_err_and(|e| e.to_string().contains("both nappes")),
        "the warm cache answered a face the integrator refuses: {warm:?}"
    );
}

/// A cone whose half-angle is so small that `sin a ≤ 1e-15` projects every
/// point to `v ≥ 0` (its `v` read off the radius), so its lower nappe cannot
/// be seen: every reading refuses it rather than chart a face blindly.
/// `ConicalSurface::new` accepts any angle in `(0, π/2)`.
#[test]
fn a_cone_too_flat_to_tell_its_nappes_apart_is_refused() {
    let band = Band {
        apex: Point3::new(1.0, -2.0, 3.0),
        a: 1e-16,
        s: (1.0, 2.5),
        phi: (0.3, 1.8),
        sigma: -1.0,
    };
    let carrier = ConicalSurface::new(band.apex, Vec3::new(0.0, 0.0, 1.0), band.a).unwrap();
    let mut topo = Topology::new();
    let face = band.face(&mut topo, carrier);
    for error in [
        integrate_face_fixed_about(&topo, face, 8, band.apex).unwrap_err(),
        integrate_face_area(&topo, face, 8).unwrap_err(),
    ] {
        assert!(
            error.to_string().contains("too flat"),
            "unexpected error: {error}"
        );
    }
}

/// The re-check's warm-cache repro: a 45° band on a cone with its apex at
/// `x = 1e6`, between a circular outer rim at `z = 1` and an inner rim cut
/// by the plane `z = 2e-9 + y / 2` (heights relative to the apex), vertex
/// tolerance `1e-8`, primes the cache; the same band with only its
/// carrier's apex raised `4e-9` is refused uncached by the wrapping-trim
/// reader (its inner rim now reaches below the apex) although its nappe
/// stamp still reads `Upper`. A cone face is served only from an identical
/// entry, so the cache refuses it too.
#[test]
fn a_translated_cache_hit_never_hides_a_wrapping_cone_refusal() {
    use crate::properties::face_cache::FaceIntegralCache;
    use remus_math::curves::Ellipse3D;

    let apex = Point3::new(1e6, 0.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let a = std::f64::consts::FRAC_PI_4;
    // The plane `z = c + k y` meets the cone `z = √(x² + y²)` in the ellipse
    // whose major axis joins `(0, y, y)` at `y = c / (1 − k)` and
    // `(0, −y, y)` at `y = c / (1 + k)`; its minor axis is the cone's
    // half-chord `√(z₀² − y₀²)` across its centre.
    let (c, k) = (2e-9, 0.5);
    let (y1, y2) = (c / (1.0 - k), -c / (1.0 + k));
    let (p1, p2) = (Vec3::new(0.0, y1, y1), Vec3::new(0.0, y2, -y2));
    let centre = (p1 + p2) * 0.5;
    let semi_major = (p1 - p2).length() / 2.0;
    let semi_minor = (centre.z() * centre.z() - centre.y() * centre.y()).sqrt();
    let ellipse = Ellipse3D::new_with_ref(
        apex + centre,
        Vec3::new(0.0, -k, 1.0),
        semi_major,
        semi_minor,
        p1 - p2,
    )
    .unwrap();
    let circle = Circle3D::new(apex + z, z, 1.0).unwrap();

    let mut topo = Topology::new();
    let mut band = |carrier: ConicalSurface| {
        let mut wire_of = |curve: EdgeCurve, start: Point3, forward: bool| {
            let vertex = topo.add_vertex(Vertex::new(start, 1e-8));
            let mut edge = Edge::new(vertex, vertex, curve);
            edge.set_trim(Some((0.0, std::f64::consts::TAU)));
            let edge = topo.add_edge(edge);
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap())
        };
        let outer = wire_of(
            EdgeCurve::Circle(circle.clone()),
            circle.evaluate(0.0),
            false,
        );
        let inner = wire_of(
            EdgeCurve::Ellipse(ellipse.clone()),
            ellipse.evaluate(0.0),
            true,
        );
        topo.add_face(Face::new(outer, vec![inner], FaceSurface::Cone(carrier)))
    };
    let primed = band(ConicalSurface::new(apex, z, a).unwrap());
    let raised = band(ConicalSurface::new(apex + z * 4e-9, z, a).unwrap());
    let reference = apex + Vec3::new(0.25, -0.5, 0.5);

    let fresh = integrate_face_fixed_volume_flux_about(&topo, primed, 8, reference);
    assert!(fresh.is_ok(), "the primed band reads: {fresh:?}");
    let refusal = integrate_face_fixed_volume_flux_about(&topo, raised, 8, reference).unwrap_err();
    assert!(refusal.to_string().contains("below its apex"), "{refusal}");
    // Its nappe decision still reads the upper nappe: only the wrapping
    // reader's own threshold at the apex refuses it.
    assert!(
        super::upper_nappe_cone(
            &topo,
            raised,
            &ConicalSurface::new(apex + z * 4e-9, z, a).unwrap()
        )
        .unwrap()
        .is_none()
    );

    let mut cache = FaceIntegralCache::new();
    cache
        .integrate_face_volume_about(&topo, primed, 8, reference)
        .unwrap();
    let warm = cache.integrate_face_volume_about(&topo, raised, 8, reference);
    assert!(
        warm.as_ref()
            .is_err_and(|e| e.to_string().contains("below its apex")),
        "the warm cache answered a face the integrator refuses: {warm:?}"
    );
    // Re-referenced: the primed band about another point integrates afresh,
    // bit for bit as the uncached reading.
    let other = reference + Vec3::new(1.0, 2.0, 3.0);
    let warm = cache
        .integrate_face_volume_about(&topo, primed, 8, other)
        .unwrap();
    let (cold, _) = integrate_face_fixed_volume_flux_about(&topo, primed, 8, other).unwrap();
    assert_eq!(warm.volume.to_bits(), cold.volume.to_bits());
}

/// A band below its carrier's apex with one vertex whose tolerance (10)
/// exceeds the band's whole reach from the apex is still charted on the
/// reversed-axis carrier: only a vertex at the apex lends its tolerance to
/// the nappe decision, and the nappe is the side the boundary reaches
/// farther into.
#[test]
fn a_sloppy_vertex_does_not_keep_a_band_on_its_carrier() {
    let band = Band {
        apex: Point3::new(1.0, -2.0, 3.0),
        a: 0.6,
        s: (1.0, 2.5),
        phi: (0.3, 0.3 + std::f64::consts::FRAC_PI_2),
        sigma: -1.0,
    };
    let carrier = ConicalSurface::new(band.apex, Vec3::new(0.0, 0.0, 1.0), band.a).unwrap();
    let mut topo = Topology::new();
    let face = band.face(&mut topo, carrier);
    let wire = topo.face(face).unwrap().outer_wire();
    let edge = topo.wire(wire).unwrap().edges()[0].edge();
    let vertex = topo.edge(edge).unwrap().start();
    topo.vertex_mut(vertex)
        .unwrap()
        .set_tolerance(10.0)
        .unwrap();
    let reference = band.apex + Vec3::new(-0.7, 1.9, 0.4);
    let got = integrate_face_fixed_about(&topo, face, 8, reference).unwrap();
    assert_close("sloppy vertex", &got, &band.oracle(reference), 8.0, 1e-9);
}
