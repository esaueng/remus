//! Closed-form oracles for cone faces trimmed by curved NURBS sections that
//! lie on the cone (see `cone_green`).
//!
//! A plane `n · (P − O) = d` tilted by `θ` from the cone's axis cuts the
//! cone (apex `O`, half-angle `a` from the radial plane) in an ellipse. The
//! section is carried as the exact rational quadratic image of the cone's
//! direction circle under central projection, so it lies on the cone to
//! rounding and is curved in `(u, v)`: the sampled trim chords it.
//!
//! The oracles come from elementary solid geometry, not from any integrator:
//!
//! * the solid between the apex and the plane is a cone over the elliptic
//!   section, so its volume is `π A B d / 3` and its centroid lies `3/4` of
//!   the way from the apex to the ellipse's centre;
//! * the section's semi-axes are read off the two generators in the tilt
//!   plane (major axis) and the horizontal circle through the ellipse's
//!   centre (minor axis: `B² = R_M² − e²`);
//! * the planar cap's own terms are the ellipse's area moments in closed
//!   form, so the lateral face's terms are the solid's minus the cap's.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::cell::Cell;
use std::f64::consts::{PI, TAU};

use remus_geometry::convert::curve_to_nurbs::circle_to_nurbs;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::NurbsCurve;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::properties::PropertiesOptions;

use super::{
    FaceContribution, IntegrationRule, MomentRequest, analytic_face_area, cone_green,
    integrate_face_about, integrate_face_area, integrate_face_fixed_about,
};

/// One oblique section of a cone, in a frame with the cone's axis `â` and
/// the tilt direction `t̂` (unit, perpendicular to `â`).
pub(super) struct Section {
    pub(super) apex: Point3,
    pub(super) axis: Vec3,
    pub(super) tilt_dir: Vec3,
    /// The cone's half-angle from its radial plane.
    pub(super) a: f64,
    /// The plane normal's angle from the axis.
    pub(super) theta: f64,
    /// The plane's distance from the apex.
    pub(super) d: f64,
}

impl Section {
    pub(super) fn normal(&self) -> Vec3 {
        self.tilt_dir * self.theta.sin() + self.axis * self.theta.cos()
    }

    /// Generator directions in the tilt plane, toward and away from `t̂`.
    fn generators(&self) -> [Vec3; 2] {
        let (sin_a, cos_a) = self.a.sin_cos();
        [
            self.tilt_dir * cos_a + self.axis * sin_a,
            -self.tilt_dir * cos_a + self.axis * sin_a,
        ]
    }

    /// The exact section: centre, unit major direction, semi-axes.
    pub(super) fn ellipse(&self) -> (Point3, Vec3, f64, f64) {
        let n = self.normal();
        let [g1, g2] = self.generators();
        let p1 = self.apex + g1 * (self.d / n.dot(g1));
        let p2 = self.apex + g2 * (self.d / n.dot(g2));
        let centre = p1 + (p2 - p1) * 0.5;
        let major = (p2 - p1).normalize().unwrap();
        let semi_major = (p2 - p1).length() / 2.0;
        let height = (centre - self.apex).dot(self.axis);
        let radius = height / self.a.tan();
        let eccentric = (centre - self.apex) - self.axis * height;
        let semi_minor = radius.mul_add(radius, -eccentric.dot(eccentric)).sqrt();
        (centre, major, semi_major, semi_minor)
    }

    /// The section as an exact rational quadratic NURBS on the cone, run in
    /// `−u` (clockwise seen from the axis tip), the way an outer rim above a
    /// pointed cone's material runs in `(u, v)`.
    pub(super) fn rim(&self) -> NurbsCurve {
        let (sin_a, cos_a) = self.a.sin_cos();
        // The direction circle `cos a ρ(u) + sin a â` about the apex.
        let circle = Circle3D::new(self.apex + self.axis * sin_a, -self.axis, cos_a).unwrap();
        let directions = circle_to_nurbs(&circle, 0.0, std::f64::consts::TAU).unwrap();
        let n = self.normal();
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (point, &weight) in directions.control_points().iter().zip(directions.weights()) {
            let g = *point - self.apex;
            let along = n.dot(g);
            assert!(along > 0.0, "control direction behind the plane");
            points.push(self.apex + g * (self.d / along));
            weights.push(weight * along);
        }
        NurbsCurve::new(2, directions.knots().to_vec(), points, weights).unwrap()
    }

    pub(super) fn cone(&self) -> ConicalSurface {
        ConicalSurface::new(self.apex, self.axis, self.a).unwrap()
    }

    /// The lateral face's exact `(volume, first volume moments)` about
    /// `reference`: the solid cone's minus the planar cap's.
    pub(super) fn lateral_terms(&self, reference: Point3) -> (f64, [f64; 3]) {
        let n = self.normal();
        let (centre, major, semi_major, semi_minor) = self.ellipse();
        let base = PI * semi_major * semi_minor;
        let solid = base * self.d / 3.0;
        // About `reference`, the cap's volume term is `(1/3)(P − R)·n A`.
        let cap_volume = (centre - reference).dot(n) * base / 3.0;
        let centroid = self.apex + (centre - self.apex) * 0.75;
        // `∫_V (x − R_x) dV` for the solid; `∫ ½ (x − R_x)² n_x dA` for the
        // cap, a point `M + s m̂ + t ŵ` of it with `∫ s² dA = π A³ B / 4`
        // along the major axis and `∫ t² dA = π A B³ / 4` along the minor.
        let minor = n.cross(major);
        let moment = |component: fn(Vec3) -> f64| {
            let c = component(centroid - reference);
            let m = component(centre - reference);
            let (k, w) = (component(major), component(minor));
            let spread = PI * semi_major * semi_minor / 4.0
                * (k * k).mul_add(semi_major * semi_major, w * w * semi_minor * semi_minor);
            let cap = 0.5 * component(n) * (m * m).mul_add(base, spread);
            c.mul_add(solid, -cap)
        };
        (
            solid - cap_volume,
            [moment(Vec3::x), moment(Vec3::y), moment(Vec3::z)],
        )
    }
}

pub(super) fn reversed(curve: &NurbsCurve) -> NurbsCurve {
    let points: Vec<_> = curve.control_points().iter().rev().copied().collect();
    let weights: Vec<_> = curve.weights().iter().rev().copied().collect();
    let (lo, hi) = curve.domain();
    let knots: Vec<_> = curve.knots().iter().rev().map(|k| lo + hi - k).collect();
    NurbsCurve::new(curve.degree(), knots, points, weights).unwrap()
}

pub(super) fn closed_nurbs_edge(topo: &mut Topology, curve: NurbsCurve) -> (EdgeId, VertexId) {
    let start = curve.evaluate(curve.domain().0);
    let vertex = topo.add_vertex(Vertex::new(start, 1e-9));
    let domain = curve.domain();
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some(domain));
    (topo.add_edge(edge), vertex)
}

/// The band between two sections in the kernel's frustum layout: the near
/// rim in `+u`, the seam up, the far rim in `−u`, the seam down.
fn band_face(topo: &mut Topology, near: &Section, far: &Section) -> FaceId {
    let (near_rim, near_vertex) = closed_nurbs_edge(topo, reversed(&near.rim()));
    let (far_rim, far_vertex) = closed_nurbs_edge(topo, far.rim());
    let seam = topo.add_edge(Edge::new(near_vertex, far_vertex, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(near_rim, true),
                OrientedEdge::new(seam, true),
                OrientedEdge::new(far_rim, true),
                OrientedEdge::new(seam, false),
            ],
            true,
        )
        .unwrap(),
    );
    topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(near.cone())))
}

/// The pointed face from the apex up to `section`'s rim, in the kernel's
/// cone layout: the rim in `−u`, then the seam to the apex and back.
fn pointed_face(topo: &mut Topology, section: &Section) -> FaceId {
    let (rim, rim_vertex) = closed_nurbs_edge(topo, section.rim());
    let apex = topo.add_vertex(Vertex::new(section.apex, 1e-9));
    let seam = topo.add_edge(Edge::new(rim_vertex, apex, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(rim, true),
                OrientedEdge::new(seam, true),
                OrientedEdge::new(seam, false),
            ],
            true,
        )
        .unwrap(),
    );
    topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(section.cone())))
}

/// Options that request refinement, which keeps the sampled trim.
pub(super) fn refined() -> PropertiesOptions {
    PropertiesOptions {
        adaptive_eps: 1e-8,
        ..PropertiesOptions::default()
    }
}

pub(super) fn rel(measured: f64, exact: f64, scale: f64) -> f64 {
    (measured - exact).abs() / scale
}

pub(super) fn sections(scale: f64) -> Vec<Section> {
    let tilt = |phi: f64, axis: Vec3| {
        let helper = if axis.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let t = helper.cross(axis).normalize().unwrap();
        let s = axis.cross(t);
        t * phi.cos() + s * phi.sin()
    };
    let axis = Vec3::new(0.2, -0.3, 1.0).normalize().unwrap();
    vec![
        Section {
            apex: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            tilt_dir: Vec3::new(1.0, 0.0, 0.0),
            a: 1.0,
            theta: 0.35,
            d: 2.0 * scale,
        },
        Section {
            apex: Point3::new(0.7 * scale, -1.1 * scale, 0.4 * scale),
            axis,
            tilt_dir: tilt(0.8, axis),
            a: 0.6,
            theta: 0.35,
            d: 3.0 * scale,
        },
        Section {
            apex: Point3::new(-2.0 * scale, 0.5 * scale, 1.5 * scale),
            axis: -axis,
            tilt_dir: tilt(2.3, -axis),
            a: 1.2,
            theta: 0.9,
            d: 1.5 * scale,
        },
    ]
}

/// The lateral face of an obliquely cut cone integrates to the closed-form
/// volume and first moments at every scale, about the plane and about a
/// point off it, while the sampled trim reads it a chord error off.
#[test]
fn an_oblique_section_integrates_to_the_closed_form_cone() {
    for scale in [1e-3, 1.0, 1e3] {
        for (index, section) in sections(scale).iter().enumerate() {
            let mut topo = Topology::new();
            let face = pointed_face(&mut topo, section);
            let on_plane = section.apex + section.normal() * section.d;
            let off_plane = on_plane + Vec3::new(0.3, 0.8, -0.5) * scale;
            for reference in [on_plane, off_plane] {
                let (volume, moments) = section.lateral_terms(reference);
                let contribution: FaceContribution =
                    integrate_face_about(&topo, face, &PropertiesOptions::default(), reference)
                        .unwrap();
                let label = format!("section {index} at scale {scale}");
                let v_scale = section.d.powi(3);
                assert!(
                    rel(contribution.volume, volume, v_scale) < 1e-12,
                    "{label}: volume {} vs {volume}",
                    contribution.volume
                );
                for (axis, (measured, exact)) in [
                    contribution.volume_moment_x,
                    contribution.volume_moment_y,
                    contribution.volume_moment_z,
                ]
                .into_iter()
                .zip(moments)
                .enumerate()
                {
                    let m_scale = v_scale * (section.d + (reference - section.apex).length());
                    assert!(
                        rel(measured, exact, m_scale) < 1e-11,
                        "{label}: moment {axis} {measured} vs {exact}"
                    );
                }
                // The face's area against the independent boundary
                // reduction of `analytic_face_area`.
                let area = analytic_face_area(&topo, face, 8).unwrap();
                assert!(
                    rel(contribution.area, area, area) < 1e-12,
                    "{label}: area {} vs {area}",
                    contribution.area
                );
                // The area-only rule reads the face with its moments, so on
                // the boundary too (it once kept the sampled trim).
                let area_only = integrate_face_area(&topo, face, 5).unwrap();
                assert!(
                    rel(area_only, area, area) < 1e-12,
                    "{label}: area-only {area_only} vs {area}"
                );
                // The sampled trim (explicit refinement keeps it) chords the
                // section: the oracle tells the two paths apart.
                let sampled = integrate_face_about(&topo, face, &refined(), reference)
                    .unwrap()
                    .area;
                assert!(
                    rel(sampled, area, area) > 1e-8,
                    "{label}: sampled area {sampled} already exact"
                );
            }
        }
    }
}

/// A pointed face whose rim is the section stored as the ellipse it is, whole
/// or in two arcs, with a seam to the apex or none.
fn elliptic_face(topo: &mut Topology, section: &Section, halves: bool, seam: bool) -> FaceId {
    let (center, major, long, short) = section.ellipse();
    // Clockwise seen from the axis tip, as `Section::rim` runs.
    let normal = -section.normal();
    let ellipse = Ellipse3D::new_with_ref(center, normal, long, short, major).unwrap();
    let ends: &[f64] = if halves { &[0.3, 0.3 + 2.1] } else { &[0.3] };
    let vertices: Vec<VertexId> = ends
        .iter()
        .map(|&t| topo.add_vertex(Vertex::new(ellipse.evaluate(t), 1e-9)))
        .collect();
    let mut uses = Vec::new();
    for (i, &from) in ends.iter().enumerate() {
        let to = ends.get(i + 1).copied().unwrap_or(ends[0] + TAU);
        let next = vertices[(i + 1) % vertices.len()];
        let mut edge = Edge::new(vertices[i], next, EdgeCurve::Ellipse(ellipse.clone()));
        edge.set_trim(Some((from, to)));
        uses.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    if seam {
        let apex = topo.add_vertex(Vertex::new(section.apex, 1e-9));
        let ruling = topo.add_edge(Edge::new(vertices[0], apex, EdgeCurve::Line));
        uses.push(OrientedEdge::new(ruling, true));
        uses.push(OrientedEdge::new(ruling, false));
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(section.cone())))
}

/// The same rims kept as ellipses measure the closed form too, where the
/// sampled trim is a chord error off.
#[test]
fn an_elliptic_section_integrates_to_the_closed_form_cone() {
    for scale in [1e-3, 1.0, 1e3] {
        for (index, section) in sections(scale).iter().enumerate() {
            for (halves, seam) in [(false, false), (false, true), (true, false), (true, true)] {
                let mut topo = Topology::new();
                let face = elliptic_face(&mut topo, section, halves, seam);
                let label = format!("section {index} at {scale}, in halves {halves}, seam {seam}");
                let reference = section.apex + Vec3::new(0.3, 0.8, -0.5) * scale;
                let (volume, moments) = section.lateral_terms(reference);
                let options = PropertiesOptions::default();
                let read = integrate_face_about(&topo, face, &options, reference).unwrap();
                let cubed = section.d.powi(3);
                assert!(
                    rel(read.volume, volume, cubed) < 1e-12,
                    "{label}: volume {} vs {volume}",
                    read.volume
                );
                let first = [
                    read.volume_moment_x,
                    read.volume_moment_y,
                    read.volume_moment_z,
                ];
                for (measured, exact) in first.into_iter().zip(moments) {
                    assert!(
                        rel(measured, exact, cubed * section.d) < 1e-11,
                        "{label}: moment {measured} vs {exact}"
                    );
                }
                for order in [3, 5, 8] {
                    let fixed = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
                    assert!(
                        rel(fixed.volume, volume, cubed) < 1e-12,
                        "{label}, order {order}: {} vs {volume}",
                        fixed.volume
                    );
                    let area = analytic_face_area(&topo, face, 8).unwrap();
                    let alone = integrate_face_area(&topo, face, order).unwrap();
                    assert!(
                        rel(alone, area, area) < 1e-12,
                        "{label}, order {order}: area {alone} vs {area}"
                    );
                }
                let sampled = integrate_face_about(&topo, face, &refined(), reference).unwrap();
                assert!(
                    rel(sampled.volume, volume, cubed) > 1e-9,
                    "{label}: sampled volume {} already exact",
                    sampled.volume
                );
            }
        }
    }
}

/// The patch of an upright cone between two parallel sections, over the
/// parameters `(from, to)` of both ellipses, and the angles it runs over.
fn sector_between(
    topo: &mut Topology,
    sections: [&Section; 2],
    (from, to): (f64, f64),
) -> (FaceId, (f64, f64)) {
    // The sections are alike from the apex: one parameter, one ruling.
    let rims = sections.map(|section| {
        let (centre, major, long, short) = section.ellipse();
        Ellipse3D::new_with_ref(centre, section.normal(), long, short, major).unwrap()
    });
    let ends = rims
        .each_ref()
        .map(|rim| [from, to].map(|t| topo.add_vertex(Vertex::new(rim.evaluate(t), 1e-9))));
    let [low, high] = [0, 1].map(|i| {
        let mut edge = Edge::new(ends[i][0], ends[i][1], EdgeCurve::Ellipse(rims[i].clone()));
        edge.set_trim(Some((from, to)));
        topo.add_edge(edge)
    });
    let [first, second] =
        [0, 1].map(|i| topo.add_edge(Edge::new(ends[0][i], ends[1][i], EdgeCurve::Line)));
    let uses = [(low, true), (second, true), (high, false), (first, false)];
    let uses = uses.map(|(edge, way)| OrientedEdge::new(edge, way));
    let wire = topo.add_wire(Wire::new(uses.to_vec(), true).unwrap());
    let cone = FaceSurface::Cone(sections[0].cone());
    let face = topo.add_face(Face::new(wire, vec![], cone));
    let round = |t: f64| {
        let out = rims[0].evaluate(t) - sections[0].apex;
        out.y().atan2(out.x())
    };
    (face, (round(from), round(to)))
}

/// Between two rims that all but meet, far from the apex and farther from the
/// origin, lies a sliver many orders smaller than either rim cuts off the cone.
#[test]
fn a_sliver_between_two_elliptic_sections_keeps_its_area() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let lower = Section {
        apex: Point3::new(32768.0, -65536.0, 16384.0),
        axis: up,
        tilt_dir: Vec3::new(1.0, 0.0, 0.0),
        a: 1.0,
        theta: 0.35,
        d: 2048.0,
    };
    // The stored centres round by up to 7e-12, 3.6e-6 of the thinnest band.
    for (thick, within) in [(2.048e-6, 4e-6), (1e-3, 1e-8), (1.0, 1e-10)] {
        let upper = Section {
            d: lower.d + thick,
            ..lower
        };
        let mut topo = Topology::new();
        let (face, (u0, u1)) = sector_between(&mut topo, [&lower, &upper], (1.2, 1.201));

        // Over the angle `u` a ruling reaches `d / (n · g(u))` from the apex.
        let (sin_a, cos_a) = lower.a.sin_cos();
        let reference = lower.apex + Vec3::new(900.0, 700.0, 2500.0);
        let (mut area, mut volume) = (0.0, 0.0);
        for node in gauss_legendre_points(20) {
            let half = 0.5 * (u1 - u0);
            let (sin, cos) = half.mul_add(node.x, u0 + half).sin_cos();
            let along = Vec3::new(cos_a * cos, cos_a * sin, sin_a);
            let share = 1.0 / lower.normal().dot(along).powi(2);
            let slice = node.w * half * 0.5 * cos_a * share * thick * (2.0 * lower.d + thick);
            let out = Vec3::new(sin_a * cos, sin_a * sin, -cos_a);
            area += slice;
            volume += slice * (lower.apex - reference).dot(out) / 3.0;
        }
        for order in [3, 5, 8] {
            let read = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
            for (got, exact) in [(read.area, area), (read.volume, volume)] {
                assert!(
                    (got / exact - 1.0).abs() < within,
                    "{thick} thick, order {order}: {got} vs {exact}, {:e} off",
                    got / exact - 1.0
                );
            }
        }
    }
}

/// A patch whose area a low order reads well and whose moments badly: the area
/// alone does not tell which reading to keep.
#[test]
fn a_patch_whose_areas_agree_keeps_its_own_moments() {
    let near = Section {
        apex: Point3::new(0.0, 0.0, 1024.0),
        axis: Vec3::new(0.0, 0.0, 1.0),
        tilt_dir: Vec3::new(1.0, 0.0, 0.0),
        a: 1.0,
        theta: 0.35,
        d: 2.0,
    };
    for far in [4.0, 2.05, 2.001] {
        let far = Section { d: far, ..near };
        let mut topo = Topology::new();
        let (face, (u0, u1)) = sector_between(&mut topo, [&near, &far], (1.2, 1.21));
        let (sin_a, cos_a) = near.a.sin_cos();
        // `∫ ½ x² n_x dA` about the apex: along a ruling `x` grows with `v`.
        let mut exact = [0.0; 3];
        for node in gauss_legendre_points(20) {
            let half = 0.5 * (u1 - u0);
            let (sin, cos) = half.mul_add(node.x, u0 + half).sin_cos();
            let along = [cos_a * cos, cos_a * sin, sin_a];
            let out = [sin_a * cos, sin_a * sin, -cos_a];
            let rate = near.normal().dot(Vec3::new(along[0], along[1], along[2]));
            let ends = (far.d / rate).powi(4) - (near.d / rate).powi(4);
            for i in 0..3 {
                exact[i] += node.w * half * cos_a * 0.125 * ends * along[i] * along[i] * out[i];
            }
        }
        for order in [1, 2, 3, 5, 8] {
            let read = integrate_face_fixed_about(&topo, face, order, near.apex).unwrap();
            let got = [
                read.volume_moment_x,
                read.volume_moment_y,
                read.volume_moment_z,
            ];
            for (got, exact) in got.into_iter().zip(exact) {
                assert!(
                    (got / exact - 1.0).abs() < 1e-9,
                    "up to {}, order {order}: {got} vs {exact}",
                    far.d
                );
            }
        }
    }
}

/// A thin band far out, read about a point beside it: what its places round by
/// is told from the band, not from the apex far behind it.
#[test]
fn a_thin_band_far_out_keeps_its_second_moments() {
    let near = Section {
        apex: Point3::new(0.0, 0.0, 1e7),
        axis: Vec3::new(0.0, 0.0, 1.0),
        tilt_dir: Vec3::new(1.0, 0.0, 0.0),
        a: std::f64::consts::FRAC_PI_2 - 0.3,
        theta: 0.35,
        d: 2000.0,
    };
    let reference = Point3::new(-210.634_157_387_3, -356.095_983_030_2, 10_002_129.081_431_3);
    for (thick, within) in [(2e-3, 2e-6), (0.5, 1e-8)] {
        let far = Section {
            d: near.d + thick,
            ..near
        };
        let mut topo = Topology::new();
        let (face, (u0, u1)) = sector_between(&mut topo, [&near, &far], (0.2, 2.0));
        let (sin_a, cos_a) = near.a.sin_cos();
        let from = near.apex - reference;
        // `∫ yz dV = ∫ ½ y² z n_y dA`, a ruling at a time.
        let mut exact = 0.0;
        for cell in 0..16 {
            let half = (u1 - u0) / 32.0;
            let middle = 2.0f64.mul_add(f64::from(cell), 1.0).mul_add(half, u0);
            for node in gauss_legendre_points(12) {
                let (sin, cos) = half.mul_add(node.x, middle).sin_cos();
                let along = Vec3::new(cos_a * cos, cos_a * sin, sin_a);
                let rate = near.normal().dot(along);
                let (start, run) = (near.d / rate, thick / rate);
                for step in gauss_legendre_points(4) {
                    let v = run.mul_add(0.5 * (step.x + 1.0), start);
                    let at = from + along * v;
                    let share = node.w * half * step.w * 0.5 * run * cos_a * v;
                    exact += share * 0.5 * at.y() * at.y() * at.z() * sin_a * sin;
                }
            }
        }
        for order in [3, 5, 8] {
            let read = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
            let got = read.volume_product_yz;
            assert!(
                (got / exact - 1.0).abs() < within,
                "{thick} thick, order {order}: {got} vs {exact}, {:e} off",
                got / exact - 1.0
            );
        }
    }
}

/// Horizontal cuts across a steep, tilted cone, far thinner than the way down
/// to the lowest corner of the band between them.
#[test]
fn a_thin_band_across_a_steep_cone_keeps_its_second_moments() {
    let (lean, above) = (0.35_f64, 8192.0);
    let (sin, cos) = lean.sin_cos();
    let near = Section {
        apex: Point3::new(0.0, 0.0, 1e7),
        axis: Vec3::new(-sin, 0.0, cos),
        // `t̂ sin θ + â cos θ` is the vertical.
        tilt_dir: Vec3::new(cos, 0.0, sin),
        a: std::f64::consts::FRAC_PI_2 - 0.3,
        theta: lean,
        d: above,
    };
    let reference = Point3::new(-above * lean.tan(), 0.0, 1e7 + above);
    let cone = near.cone();
    for (thick, within) in [(0.015_625, 1e-4), (0.5, 1e-5), (32.0, 1e-8)] {
        let far = Section {
            d: near.d + thick,
            ..near
        };
        let mut topo = Topology::new();
        let ends = (1.2, 1.25);
        let (face, _) = sector_between(&mut topo, [&near, &far], ends);
        let (centre, major, long, short) = near.ellipse();
        let rim = Ellipse3D::new_with_ref(centre, near.normal(), long, short, major).unwrap();
        let [u0, u1] = [ends.0, ends.1].map(|t| {
            let (u, _) = cone.project_point(rim.evaluate(t));
            u
        });
        // `∫ z² dV = ∫ ⅓ z³ n_z dA`, a ruling at a time.
        let from = near.apex - reference;
        let (sin_a, cos_a) = near.a.sin_cos();
        let mut exact = 0.0;
        for node in gauss_legendre_points(20) {
            let half = 0.5 * (u1 - u0);
            let along = cone.evaluate(half.mul_add(node.x, u0 + half), 1.0) - near.apex;
            let out = (along - near.axis * sin_a) * (sin_a / cos_a) - near.axis * cos_a;
            let rate = near.normal().dot(along);
            let (start, run) = (near.d / rate, thick / rate);
            for step in gauss_legendre_points(4) {
                let v = run.mul_add(0.5 * (step.x + 1.0), start);
                let z = (from + along * v).z();
                let share = node.w * half * step.w * 0.5 * run * cos_a * v;
                exact += share * z.powi(3) * out.z() / 3.0;
            }
        }
        for order in [3, 5, 8] {
            let read = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
            let got = read.volume_second_z;
            assert!(
                (got / exact - 1.0).abs() < within,
                "{thick} thick, order {order}: {got} vs {exact}, {:e} off",
                got / exact - 1.0
            );
        }
    }
}

/// A stretch of a cone between two plane sections, over the angles `turn` from
/// `t̂`, each section stored as so many arcs.
struct Window<'a> {
    sections: [&'a Section; 2],
    turn: (f64, f64),
    arcs: [usize; 2],
}

impl Window<'_> {
    /// The direction of the generator at `angle`.
    fn along(section: &Section, angle: f64) -> Vec3 {
        let (sin_a, cos_a) = section.a.sin_cos();
        let round =
            section.tilt_dir * angle.cos() + section.axis.cross(section.tilt_dir) * angle.sin();
        round * cos_a + section.axis * sin_a
    }

    /// How far from the apex the generator at `angle` meets `section`.
    fn reach(section: &Section, angle: f64) -> f64 {
        section.d / section.normal().dot(Self::along(section, angle))
    }

    /// The boundary, the stretch on its left.
    fn wire(&self, topo: &mut Topology) -> Vec<OrientedEdge> {
        let (from, to) = self.turn;
        let ends = [0, 1].map(|i| {
            let (section, arcs) = (self.sections[i], self.arcs[i]);
            let (centre, major, long, short) = section.ellipse();
            let normal = section.normal();
            let (curve, x, y) = if section.theta.abs() > 0.0 {
                let e = Ellipse3D::new_with_ref(centre, normal, long, short, major).unwrap();
                let axes = (e.u_axis(), e.v_axis());
                (EdgeCurve::Ellipse(e), axes.0, axes.1)
            } else {
                let c = Circle3D::new(centre, normal, long).unwrap();
                let axes = (c.u_axis(), c.v_axis());
                (EdgeCurve::Circle(c), axes.0, axes.1)
            };
            let stops: Vec<_> = (0..=arcs)
                .map(|k| {
                    let angle = (to - from).mul_add(k as f64 / arcs as f64, from);
                    let reach = Self::reach(section, angle);
                    let offset = Self::along(section, angle) * reach;
                    let out = offset - (centre - section.apex);
                    let t = (out.dot(y) / short).atan2(out.dot(x) / long);
                    (topo.add_vertex(Vertex::new(section.apex + offset, 1e-7)), t)
                })
                .collect();
            let edges: Vec<_> = stops
                .windows(2)
                .map(|pair| {
                    let (t0, t1) = (pair[0].1, pair[1].1);
                    let t1 = t0 + (t1 - t0).rem_euclid(std::f64::consts::TAU);
                    let mut edge = Edge::new(pair[0].0, pair[1].0, curve.clone());
                    edge.set_trim(Some((t0, t1)));
                    topo.add_edge(edge)
                })
                .collect();
            (edges, stops[0].0, stops[arcs].0)
        });
        let mut side = |a, b| topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        let (left, right) = (side(ends[0].1, ends[1].1), side(ends[0].2, ends[1].2));
        let low = ends[0].0.iter().map(|&edge| (edge, true));
        let high = ends[1].0.iter().rev().map(|&edge| (edge, false));
        low.chain([(right, true)])
            .chain(high)
            .chain([(left, false)])
            .map(|(edge, way)| OrientedEdge::new(edge, way))
            .collect()
    }

    /// The face of this stretch without `hole`.
    fn face(&self, topo: &mut Topology, hole: Option<&Self>) -> FaceId {
        let outer = self.wire(topo);
        let outer = topo.add_wire(Wire::new(outer, true).unwrap());
        let inner = hole.map(|hole| {
            let mut uses = hole.wire(topo);
            uses.reverse();
            let uses = uses
                .iter()
                .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()));
            topo.add_wire(Wire::new(uses.collect(), true).unwrap())
        });
        let cone = FaceSurface::Cone(self.sections[0].cone());
        topo.add_face(Face::new(outer, inner.into_iter().collect(), cone))
    }

    /// Its area and `∫ ⅓ p³ n dA` along each axis, a ruling at a time.
    fn terms(&self, reference: Point3) -> [f64; 4] {
        let section = self.sections[0];
        let (sin_a, cos_a) = section.a.sin_cos();
        let from = section.apex - reference;
        let mut terms = [0.0; 4];
        let cells = 16;
        let half = (self.turn.1 - self.turn.0) / f64::from(2 * cells);
        for cell in 0..cells {
            let middle = half.mul_add(f64::from(2 * cell + 1), self.turn.0);
            for node in gauss_legendre_points(16) {
                let along = Self::along(section, half.mul_add(node.x, middle));
                let out = (along - section.axis * sin_a) * (sin_a / cos_a) - section.axis * cos_a;
                let rates = self.sections.map(|s| s.normal().dot(along));
                let start = self.sections[0].d / rates[0];
                // Over parallel sections the difference is not one of two reaches.
                let run = (self.sections[1].d - self.sections[0].d) / rates[1]
                    + self.sections[0].d * (rates[0] - rates[1]) / (rates[0] * rates[1]);
                for step in gauss_legendre_points(4) {
                    let v = run.mul_add(0.5 * (step.x + 1.0), start);
                    let at = from + along * v;
                    let share = node.w * half * step.w * 0.5 * run * cos_a * v;
                    terms[0] += share;
                    for (term, (p, n)) in terms[1..].iter_mut().zip([
                        (at.x(), out.x()),
                        (at.y(), out.y()),
                        (at.z(), out.z()),
                    ]) {
                        *term += share * p.powi(3) * n / 3.0;
                    }
                }
            }
        }
        terms
    }
}

/// The slanted end of a window in a thin band: its plane runs away from the
/// band to either side, and the band's own arcs are each no longer than it is.
#[test]
fn a_slanted_window_in_a_thin_band_keeps_its_second_moments() {
    let apex = Point3::new(1e9, 3.31e8, 0.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let at = |theta: f64, v: f64| {
        let level = Section {
            apex,
            axis,
            tilt_dir: Vec3::new(1.0, 0.0, 0.0),
            a: 0.8,
            theta,
            d: 1.0,
        };
        // The distance that has the generator toward `t̂` meet it at `v`.
        let d = v * level.normal().dot(Window::along(&level, 0.0));
        Section { d, ..level }
    };
    let rims = [at(0.0, 100.0), at(0.0, 100.1)];
    let ends = [at(0.102_642_496_508, 100.01), at(0.0, 100.08)];
    let band = Window {
        sections: [&rims[0], &rims[1]],
        turn: (-1.0, 1.0),
        arcs: [10, 10],
    };
    let hole = Window {
        sections: [&ends[0], &ends[1]],
        turn: (-0.11, 0.11),
        arcs: [1, 2],
    };
    let mut topo = Topology::new();
    let face = band.face(&mut topo, Some(&hole));
    let reference = apex + axis * (100.0 * 0.8_f64.sin());
    let (whole, less) = (band.terms(reference), hole.terms(reference));
    for order in [3, 5, 8] {
        let read = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
        for (got, i) in [(read.area, 0), (read.volume_second_z, 3)] {
            let exact = whole[i] - less[i];
            // The band's corners round by 6e-8 of its 0.1.
            assert!(
                (got / exact - 1.0).abs() < 2e-6,
                "order {order}: {got} vs {exact}, {:e} off",
                got / exact - 1.0
            );
        }
    }
}

/// A thin band less a window nearly as large: what is left is a frame, and the
/// columns under its edges cover it many times over.
#[test]
fn a_frame_round_a_large_window_keeps_its_second_moments() {
    for (place, within) in [(0.0, 1e-10), (1e6, 1e-5)] {
        let apex = Point3::new(place, -0.4 * place, 0.7 * place);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let at = |d: f64| Section {
            apex,
            axis,
            tilt_dir: Vec3::new(1.0, 0.0, 0.0),
            a: 0.4,
            theta: 0.1,
            d,
        };
        let sections = [100.0, 100.003, 100.097, 100.1].map(at);
        let band = Window {
            sections: [&sections[0], &sections[3]],
            turn: (-0.2, 2.2),
            arcs: [3, 5],
        };
        let window = Window {
            sections: [&sections[1], &sections[2]],
            turn: (-0.128, 2.128),
            arcs: [2, 1],
        };
        let mut topo = Topology::new();
        let face = band.face(&mut topo, Some(&window));
        let reference = apex + axis * 100.0;
        let (whole, less) = (band.terms(reference), window.terms(reference));
        for order in [3, 5, 8] {
            let read = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
            let got = [
                read.area,
                read.volume_second_x,
                read.volume_second_y,
                read.volume_second_z,
            ];
            for (i, got) in got.into_iter().enumerate() {
                let exact = whole[i] - less[i];
                assert!(
                    (got / exact - 1.0).abs() < within,
                    "{place} out, order {order}, term {i}: {got} vs {exact}"
                );
            }
        }
    }
}

/// A frame a tenth wide round a window two hundred long: the columns under its
/// rims come to over four hundred times the frame, and adding them one after
/// another left it 3e-11 off.
#[test]
fn a_long_frame_loses_no_digits_to_its_columns() {
    let apex = Point3::new(0.0, 0.0, 0.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let at = |theta: f64, d: f64| Section {
        apex,
        axis,
        tilt_dir: Vec3::new(1.0, 0.0, 0.0),
        a: 0.5,
        theta,
        d,
    };
    let sections = [
        at(0.0, 100.0),
        at(1e-5, 100.1),
        at(0.0, 299.9),
        at(0.0, 300.0),
    ];
    let inset = 0.1 / 300.0;
    let band = Window {
        sections: [&sections[0], &sections[3]],
        turn: (0.2, 0.7),
        arcs: [6, 6],
    };
    let window = Window {
        sections: [&sections[1], &sections[2]],
        turn: (0.2 + inset, 0.7 - inset),
        arcs: [6, 6],
    };
    let mut topo = Topology::new();
    let face = band.face(&mut topo, Some(&window));
    let reference = apex + axis * 100.0;
    // Four strips: below and above the window, and beside it.
    let strip = |low: usize, high: usize, turn: (f64, f64)| {
        Window {
            sections: [&sections[low], &sections[high]],
            turn,
            arcs: [1, 1],
        }
        .terms(reference)
    };
    let parts = [
        strip(0, 1, window.turn),
        strip(2, 3, window.turn),
        strip(0, 3, (0.2, 0.2 + inset)),
        strip(0, 3, (0.7 - inset, 0.7)),
    ];
    let exact: Vec<f64> = (0..4).map(|i| parts.iter().map(|p| p[i]).sum()).collect();
    for order in [3, 5, 8] {
        let read = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
        let got = [
            read.area,
            read.volume_second_x,
            read.volume_second_y,
            read.volume_second_z,
        ];
        for (i, (got, exact)) in got.into_iter().zip(&exact).enumerate() {
            assert!(
                (got / exact - 1.0).abs() < 2e-12,
                "order {order}, term {i}: {got} vs {exact}, {:e} off",
                got / exact - 1.0
            );
        }
    }
}

/// An ellipse stored beside the cone is not read on it.
#[test]
fn an_ellipse_off_the_cone_keeps_the_sampled_reading() {
    let section = &sections(1.0)[0];
    let mut topo = Topology::new();
    let id = elliptic_face(&mut topo, section, false, false);
    let face = topo.face(id).unwrap().clone();
    let beside = Section {
        apex: section.apex + Vec3::new(0.0, 0.0, 0.05),
        ..*section
    };
    let read = |cone: &ConicalSurface| {
        cone_green::integrate::<false>(&topo, &face, cone, &rule(None), 1.0).unwrap()
    };
    assert!(read(&section.cone()).is_some());
    assert!(read(&beside.cone()).is_none());
}

/// Fixed-order readings (`integrate_face`, `solid_properties` at any order)
/// take the same boundary path.
#[test]
fn fixed_order_readings_agree_with_the_closed_form() {
    let section = &sections(1.0)[1];
    let mut topo = Topology::new();
    let face = pointed_face(&mut topo, section);
    let reference = section.apex + Vec3::new(0.5, 0.25, -1.0);
    let (volume, _) = section.lateral_terms(reference);
    for order in [3, 5, 8] {
        let c = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
        assert!(
            rel(c.volume, volume, section.d.powi(3)) < 1e-12,
            "order {order}: {} vs {volume}",
            c.volume
        );
    }
}

/// The face-integral cache answers a fitted cone face's full contribution
/// bit for bit as the uncached integrator does (review of #1856: its
/// flux-collecting miss path read the sampled trim), enabled or disabled,
/// cold or warm, and a volume request after it keeps its own reading.
#[test]
fn the_face_cache_matches_the_uncached_boundary_reading() {
    use crate::properties::face_cache::FaceIntegralCache;
    let section = &sections(1.0)[1];
    let mut topo = Topology::new();
    let face = pointed_face(&mut topo, section);
    let reference = section.apex + Vec3::new(0.5, 0.25, -1.0);
    let (volume, _) = section.lateral_terms(reference);
    let fresh_volume = {
        let mut cold = FaceIntegralCache::new();
        cold.integrate_face_volume_about(&topo, face, 5, reference)
            .unwrap()
    };
    let uncached = integrate_face_fixed_about(&topo, face, 5, reference).unwrap();
    assert!(rel(uncached.volume, volume, section.d.powi(3)) < 1e-12);
    for mut cache in [FaceIntegralCache::new(), FaceIntegralCache::disabled()] {
        for _ in 0..2 {
            let cached = cache
                .integrate_face_fixed_about(&topo, face, 5, reference)
                .unwrap();
            // `f64`'s Debug form round-trips, so equal text is equal bits.
            assert_eq!(format!("{cached:?}"), format!("{uncached:?}"));
        }
        let after = cache
            .integrate_face_volume_about(&topo, face, 5, reference)
            .unwrap();
        assert_eq!(after.volume.to_bits(), fresh_volume.volume.to_bits());
        // The area-only family reads the boundary too, cold and warm.
        let uncached_area = integrate_face_area(&topo, face, 5).unwrap();
        assert_eq!(uncached_area.to_bits(), uncached.area.to_bits());
        for _ in 0..2 {
            let cached = cache.integrate_face_area(&topo, face, 5).unwrap();
            assert_eq!(cached.to_bits(), uncached_area.to_bits());
        }
    }
}

/// The band between two oblique sections: the frustum's closed-form volume
/// less its two caps' terms.
#[test]
fn a_band_between_two_oblique_sections_integrates_exactly() {
    for scale in [1e-3, 1.0, 1e3] {
        let near = Section {
            apex: Point3::new(0.4 * scale, 0.1 * scale, -0.3 * scale),
            axis: Vec3::new(0.0, 0.0, 1.0),
            tilt_dir: Vec3::new(0.6, 0.8, 0.0),
            a: 0.9,
            theta: 0.3,
            d: 1.0 * scale,
        };
        let far = Section {
            tilt_dir: Vec3::new(-0.8, 0.6, 0.0),
            theta: 0.5,
            d: 2.5 * scale,
            ..near
        };
        let mut topo = Topology::new();
        let face = band_face(&mut topo, &near, &far);
        let reference = near.apex + Vec3::new(0.7, -0.2, 0.9) * scale;
        let (far_volume, far_moments) = far.lateral_terms(reference);
        let (near_volume, near_moments) = near.lateral_terms(reference);
        let c =
            integrate_face_about(&topo, face, &PropertiesOptions::default(), reference).unwrap();
        let v_scale = far.d.powi(3);
        assert!(
            rel(c.volume, far_volume - near_volume, v_scale) < 1e-12,
            "scale {scale}: {} vs {}",
            c.volume,
            far_volume - near_volume
        );
        for (axis, measured) in [c.volume_moment_x, c.volume_moment_y, c.volume_moment_z]
            .into_iter()
            .enumerate()
        {
            let exact = far_moments[axis] - near_moments[axis];
            assert!(
                rel(measured, exact, v_scale * 4.0 * far.d) < 1e-11,
                "scale {scale}: moment {axis} {measured} vs {exact}"
            );
        }
        let area = analytic_face_area(&topo, face, 8).unwrap();
        assert!(rel(c.area, area, area) < 1e-12, "{} vs {area}", c.area);
    }
}

fn rule(flux: Option<&Cell<Option<Vec3>>>) -> IntegrationRule<'_> {
    IntegrationRule {
        order: 5,
        adaptive: None,
        knots: None,
        reference: Point3::new(0.0, 0.0, 0.0),
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux,
        cone_apex: None,
        boundary: None,
    }
}

/// Faces with only straight trims and area-only readings never take the
/// boundary path, so their results stay bit for bit. (An area-only request
/// on a fitted face reaches it through the moments reading instead; see
/// `integrate_face_area`.) A reading that collects the vector area takes it
/// exactly as the moments reading does, and gets the certificate of its
/// fitted rim: an exact conic on the cone, so it converges to round-off and
/// is read where it lies.
#[test]
fn the_boundary_path_is_scoped_to_fitted_moment_readings() {
    let section = &sections(1.0)[0];
    let mut topo = Topology::new();
    let fitted = pointed_face(&mut topo, section);
    let cone = section.cone();
    let face = topo.face(fitted).unwrap().clone();
    let moments = cone_green::integrate::<false>(&topo, &face, &cone, &rule(None), 1.0)
        .unwrap()
        .unwrap();
    let sink = Cell::new(None);
    let collecting = cone_green::integrate::<false>(&topo, &face, &cone, &rule(Some(&sink)), 1.0)
        .unwrap()
        .unwrap();
    assert_eq!(
        collecting.contribution.volume.to_bits(),
        moments.contribution.volume.to_bits()
    );
    assert_eq!(
        collecting.contribution.area.to_bits(),
        moments.contribution.area.to_bits()
    );
    assert_eq!(
        collecting.flux.0.map(f64::to_bits),
        moments.flux.0.map(f64::to_bits)
    );
    let fitted_reading = collecting.fitted.unwrap();
    // About the apex the volume term vanishes: compare at the area's scale.
    let area = collecting.contribution.area;
    let volume = area * area.sqrt();
    assert!(
        fitted_reading.span_disagreement <= 1e-12 * volume,
        "{fitted_reading:?}"
    );
    assert!(
        fitted_reading.closure_allowance <= 1e-12 * area,
        "{fitted_reading:?}"
    );
    assert!(
        cone_green::integrate::<true>(&topo, &face, &cone, &rule(None), 1.0)
            .unwrap()
            .is_none()
    );
    // A coaxial circle rim runs straight in the chart: the sampled reading.
    let height = 2.0;
    let rim = Circle3D::new(
        Point3::new(0.0, 0.0, height),
        Vec3::new(0.0, 0.0, -1.0),
        height / section.a.tan(),
    )
    .unwrap();
    let vertex = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-9));
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(rim));
    edge.set_trim(Some((0.0, std::f64::consts::TAU)));
    let edge = topo.add_edge(edge);
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let exact = topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(cone.clone())));
    let face = topo.face(exact).unwrap().clone();
    assert!(
        cone_green::integrate::<false>(&topo, &face, &cone, &rule(None), 1.0)
            .unwrap()
            .is_none()
    );
}

/// A fitted rim pushed off the cone keeps the sampled reading.
#[test]
fn a_rim_off_the_cone_keeps_the_sampled_reading() {
    let section = &sections(1.0)[0];
    let rim = section.rim();
    let lifted: Vec<_> = rim
        .control_points()
        .iter()
        .map(|p| *p + Vec3::new(0.0, 0.0, 0.05))
        .collect();
    let lifted = NurbsCurve::new(2, rim.knots().to_vec(), lifted, rim.weights().to_vec()).unwrap();
    let mut topo = Topology::new();
    let (edge, _) = closed_nurbs_edge(&mut topo, lifted);
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let cone = section.cone();
    let face_id = topo.add_face(Face::new(wire, vec![], FaceSurface::Cone(cone.clone())));
    let face = topo.face(face_id).unwrap().clone();
    assert!(
        cone_green::integrate::<false>(&topo, &face, &cone, &rule(None), 1.0)
            .unwrap()
            .is_none()
    );
}
