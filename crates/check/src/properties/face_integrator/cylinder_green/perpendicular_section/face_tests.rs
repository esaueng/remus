//! Faces whose trims are stored exact perpendicular section edges, read
//! through the face integrator's own entry points (tests).
//!
//! The bicylinder of two crossing cylinders of radii `r < R` is built as
//! topology: the smaller cylinder's band between the two section loops (the
//! loops joined by a seam ruling, used once each way) and the larger one's
//! two caps, each bounded by one loop, every loop a closed
//! [`EdgeCurve::PerpendicularCylinderSection`] edge used once each way. Its
//! volume and both cylinders' areas inside it are held to complete elliptic
//! integrals (`tests::bicylinder`), which share nothing with the reading.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData, PerpendicularSectionSide,
};
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::tests::bicylinder;
use super::with_piece_budget;
use crate::properties::face_cache::FaceIntegralCache;
use crate::properties::face_integrator::{
    analytic_face_area, integrate_face_about, integrate_face_area,
    integrate_face_fixed_flux_with_boundary_about, integrate_face_volume_about,
};
use crate::properties::{PropertiesOptions, solid_properties, solid_volume};

const ORDER: usize = 5;

/// A chart of a cylinder: its origin `shift` along the axis from the
/// crossing, its axis reversed when `flip`, its seam `turn` round it.
#[derive(Debug, Clone, Copy)]
struct Chart {
    shift: f64,
    flip: bool,
    turn: f64,
}

const PLAIN: Chart = Chart {
    shift: 0.0,
    flip: false,
    turn: 0.0,
};

/// One bicylinder: where it lies, its radii, where its loops' shared seam
/// stands (`seam`, the section's parameter), whether the loops are stored
/// with descending trims, and each face's chart.
#[derive(Debug, Clone, Copy)]
struct Spec {
    center: Point3,
    small_axis: Vec3,
    large_axis: Vec3,
    small: f64,
    large: f64,
    seam: f64,
    descending: bool,
    small_chart: Chart,
    large_chart: Chart,
}

impl Spec {
    fn new(center: Point3, (small_axis, large_axis): (Vec3, Vec3), small: f64, large: f64) -> Self {
        Self {
            center,
            small_axis,
            large_axis,
            small,
            large,
            seam: 0.3,
            descending: false,
            small_chart: PLAIN,
            large_chart: PLAIN,
        }
    }

    fn carrier(&self, side: PerpendicularSectionSide) -> PerpendicularCylinderSectionCurve {
        PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
            center: self.center,
            small_axis: self.small_axis,
            large_axis: self.large_axis,
            small_radius: self.small,
            large_radius: self.large,
            side,
        })
        .unwrap()
    }

    /// The cylinder about `axis` of `radius` through the crossing, in
    /// `chart`; `seam_from` is square to `axis`.
    fn cylinder(
        &self,
        axis: Vec3,
        radius: f64,
        seam_from: Vec3,
        chart: Chart,
    ) -> CylindricalSurface {
        let other = axis.cross(seam_from);
        let ref_dir = seam_from * chart.turn.cos() + other * chart.turn.sin();
        CylindricalSurface::with_ref_dir(
            self.center + axis * chart.shift,
            if chart.flip { -axis } else { axis },
            radius,
            ref_dir,
        )
        .unwrap()
    }

    fn small_cylinder(&self) -> CylindricalSurface {
        self.cylinder(
            self.small_axis,
            self.small,
            self.large_axis,
            self.small_chart,
        )
    }

    fn large_cylinder(&self) -> CylindricalSurface {
        self.cylinder(
            self.large_axis,
            self.large,
            self.small_axis,
            self.large_chart,
        )
    }

    /// `(volume, band area, one cap's area)` by the closed forms.
    fn expected(&self) -> (f64, f64, f64) {
        let (volume, band, caps) = bicylinder(self.small, self.large);
        (volume, band, 0.5 * caps)
    }
}

struct Built {
    topo: Topology,
    solid: SolidId,
    band: FaceId,
    caps: [FaceId; 2],
}

impl Built {
    fn faces(&self) -> [FaceId; 3] {
        [self.band, self.caps[0], self.caps[1]]
    }
}

/// The bicylinder as topology. On the smaller cylinder's chart (`u` round
/// it, `v` along it, the kernel's counter-clockwise convention), the band
/// runs the loop below the crossing up its parameter, the seam up, the loop
/// above down its parameter and the seam down; each cap runs its loop the
/// other way from the band. A descending trim swaps every use's sense.
fn build(spec: &Spec) -> Built {
    let mut topo = Topology::new();
    let above = spec.carrier(PerpendicularSectionSide::Positive);
    let below = spec.carrier(PerpendicularSectionSide::Negative);
    let a = topo.add_vertex(Vertex::new(above.section().evaluate(spec.seam), 1e-7));
    let b = topo.add_vertex(Vertex::new(below.section().evaluate(spec.seam), 1e-7));
    let trim = if spec.descending {
        (spec.seam + TAU, spec.seam)
    } else {
        (spec.seam, spec.seam + TAU)
    };
    let mut add_loop = |vertex, carrier| {
        let mut edge = Edge::new(
            vertex,
            vertex,
            EdgeCurve::PerpendicularCylinderSection(Box::new(carrier)),
        );
        edge.set_trim(Some(trim));
        topo.add_edge(edge)
    };
    let (upper, lower) = (add_loop(a, above), add_loop(b, below));
    let seam = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let up = !spec.descending;
    let mut face = |edges: Vec<OrientedEdge>, surface: CylindricalSurface| {
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(surface)))
    };
    let band = face(
        vec![
            OrientedEdge::new(lower, up),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(upper, !up),
            OrientedEdge::new(seam, false),
        ],
        spec.small_cylinder(),
    );
    let caps = [
        face(vec![OrientedEdge::new(upper, up)], spec.large_cylinder()),
        face(vec![OrientedEdge::new(lower, !up)], spec.large_cylinder()),
    ];
    let shell = topo.add_shell(Shell::new(vec![band, caps[0], caps[1]]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    Built {
        topo,
        solid,
        band,
        caps,
    }
}

fn assert_close(label: &str, value: f64, target: f64, relative: f64) {
    assert!(
        (value - target).abs() <= relative * target.abs(),
        "{label}: {value} vs {target} ({:.2e} relative)",
        (value - target).abs() / target.abs()
    );
}

fn rotated_axes() -> (Vec3, Vec3) {
    (
        Vec3::new(2.0, 1.0, -2.0).normalize().unwrap(),
        Vec3::new(1.0, 2.0, 2.0).normalize().unwrap(),
    )
}

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The placements every reading is held at: aligned at the origin, along
/// other axes off it, rotated, and 3e4 out.
fn placements() -> [(Point3, (Vec3, Vec3)); 4] {
    [
        (Point3::new(0.0, 0.0, 0.0), (Z, X)),
        (Point3::new(-4.0, 6.0, 2.5), (-X, Y)),
        (Point3::new(11.0, -7.0, 9.0), rotated_axes()),
        (Point3::new(2e4, -3e4, 1e4), rotated_axes()),
    ]
}

/// Every face's area and the solid's volume, through the public face
/// entry points, against the closed forms; area-only and full readings,
/// volume-only and full ones, agree bit for bit.
fn check(spec: &Spec, relative: f64) {
    let label = format!("{spec:?}");
    let built = build(spec);
    let topo = &built.topo;
    let (volume, band_area, cap_area) = spec.expected();
    let options = PropertiesOptions::default();
    let origin = Point3::new(0.0, 0.0, 0.0);
    for (face, area) in [
        (built.band, band_area),
        (built.caps[0], cap_area),
        (built.caps[1], cap_area),
    ] {
        let read = integrate_face_area(topo, face, ORDER).unwrap();
        assert_close(
            &format!("{label}: face {face:?} area"),
            read,
            area,
            relative,
        );
        let full = integrate_face_about(topo, face, &options, origin).unwrap();
        assert_eq!(
            read.to_bits(),
            full.area.to_bits(),
            "{label}: area-only and full"
        );
        assert_eq!(
            read.to_bits(),
            analytic_face_area(topo, face, ORDER).unwrap().to_bits(),
            "{label}: analytic area falls back to the same reading"
        );
    }
    // About the crossing, a point off it and the world origin (3e4 off for
    // the far placement).
    for reference in [spec.center, spec.center + Vec3::new(3.0, -5.0, 7.0), origin] {
        let mut sum = 0.0;
        let mut moment = Vec3::new(0.0, 0.0, 0.0);
        for face in built.faces() {
            let full = integrate_face_about(topo, face, &options, reference).unwrap();
            let volume_only = integrate_face_volume_about(topo, face, &options, reference).unwrap();
            assert_eq!(
                full.volume.to_bits(),
                volume_only.to_bits(),
                "{label}: volume-only and full"
            );
            sum += full.volume;
            moment += Vec3::new(
                full.volume_moment_x,
                full.volume_moment_y,
                full.volume_moment_z,
            );
        }
        let far = (spec.center - reference).length();
        // A reference far off reads every face's terms that much larger,
        // which the closed solid then cancels.
        let tolerance = relative * (1.0 + far / spec.large).powi(3);
        assert_close(
            &format!("{label}: volume about {reference:?}"),
            sum,
            volume,
            tolerance,
        );
        // The centroid is the crossing: `∫ (P − ref)` over the solid.
        let centroid = (spec.center - reference) * volume;
        assert!(
            (moment - centroid).length() <= tolerance * volume * (spec.large + far),
            "{label}: first moments about {reference:?}: {moment:?} vs {centroid:?}"
        );
    }
}

#[test]
fn bicylinder_faces_hold_their_closed_forms_at_every_placement() {
    for (center, axes) in placements() {
        for (small, large) in [(12.0, 15.0), (7.3, 10.0), (1.0, 40.0)] {
            check(&Spec::new(center, axes, small, large), 1e-10);
        }
    }
}

/// The seam on and off a quarter turn of the section's parameter (where the
/// near-tangent corner lies), trims stored descending, and every face's
/// chart moved: origin slid along the axis, axis reversed, seam turned.
#[test]
fn seams_trim_senses_and_charts_read_alike() {
    let (center, axes) = placements()[2];
    let charts = [
        (PLAIN, PLAIN),
        (
            Chart {
                shift: 40.0,
                flip: true,
                turn: 2.2,
            },
            Chart {
                shift: -25.0,
                flip: false,
                turn: 3.0,
            },
        ),
        (
            Chart {
                shift: -7.5,
                flip: false,
                turn: -1.3,
            },
            Chart {
                shift: 3.0,
                flip: true,
                turn: 0.4,
            },
        ),
    ];
    for (small, large) in [(12.0, 15.0), (12.0, 12.0 * (1.0 + 1e-6))] {
        for seam in [0.0, 0.3, std::f64::consts::FRAC_PI_2, -2.9] {
            for descending in [false, true] {
                for (small_chart, large_chart) in charts {
                    let spec = Spec {
                        seam,
                        descending,
                        small_chart,
                        large_chart,
                        ..Spec::new(center, axes, small, large)
                    };
                    check(&spec, 1e-10);
                }
            }
        }
    }
}

/// Radii approaching each other: the section's corner narrows to `gap / r`
/// and the fixed conic rule would misread the caps; the faces still hold
/// the closed form.
#[test]
fn near_equal_radii_hold_the_closed_form() {
    let (center, axes) = placements()[2];
    for delta in [1e-3, 1e-6, 1e-9] {
        let spec = Spec {
            seam: 1.1,
            ..Spec::new(center, axes, 12.0, 12.0 * (1.0 + delta))
        };
        check(&spec, 1e-10);
    }
}

/// The face certificate a volume caller qualifies the reading with: the
/// section's quadrature disagreement as volume disagreement, nothing for
/// closure (the section is read where it is stored); the vector areas
/// close over the shell; volume-only and full readings agree.
#[test]
fn the_certificate_carries_the_numerical_disagreement() {
    for (center, axes) in placements() {
        let spec = Spec::new(center, axes, 12.0, 12.0 * (1.0 + 1e-6));
        let built = build(&spec);
        let (volume, _, _) = spec.expected();
        let mut closure = Vec3::new(0.0, 0.0, 0.0);
        let mut area = 0.0;
        for face in built.faces() {
            let full = integrate_face_fixed_flux_with_boundary_about(
                &built.topo,
                face,
                ORDER,
                center,
                false,
            )
            .unwrap();
            let volume_only = integrate_face_fixed_flux_with_boundary_about(
                &built.topo,
                face,
                ORDER,
                center,
                true,
            )
            .unwrap();
            let certificate = full.fitted_boundary.expect("a section face is certified");
            assert_eq!(volume_only.fitted_boundary, Some(certificate));
            assert_eq!(
                full.contribution.volume.to_bits(),
                volume_only.contribution.volume.to_bits()
            );
            assert_eq!(certificate.closure_allowance.to_bits(), 0.0_f64.to_bits());
            assert!(
                certificate.span_disagreement.is_finite()
                    && certificate.span_disagreement <= 1e-11 * volume,
                "{certificate:?}"
            );
            closure += full.vector_area.unwrap();
            area += full.contribution.area;
        }
        assert!(closure.length() <= 1e-11 * area, "{closure:?} of {area}");
    }
}

/// The face cache serves a section face's volume term with its certificate,
/// cold and warm, bit for bit as the uncached reading.
#[test]
fn the_face_cache_serves_the_certified_reading() {
    let spec = Spec::new(placements()[2].0, placements()[2].1, 12.0, 15.0);
    let built = build(&spec);
    let mut cache = FaceIntegralCache::new();
    for face in built.faces() {
        let fresh = integrate_face_fixed_flux_with_boundary_about(
            &built.topo,
            face,
            ORDER,
            spec.center,
            true,
        )
        .unwrap();
        for _ in 0..2 {
            let term = cache
                .integrate_face_volume_about(&built.topo, face, ORDER, spec.center)
                .unwrap();
            assert_eq!(term.volume.to_bits(), fresh.contribution.volume.to_bits());
            assert_eq!(term.fitted_boundary, fresh.fitted_boundary);
            assert!(term.fitted_boundary.is_some());
        }
        let area = cache.integrate_face_area(&built.topo, face, ORDER).unwrap();
        assert_eq!(
            area.to_bits(),
            integrate_face_area(&built.topo, face, ORDER)
                .unwrap()
                .to_bits()
        );
    }
}

/// The closed solid through the solid-level entry points.
#[test]
fn the_closed_bicylinder_measures_its_volume_and_centroid() {
    for (center, axes) in placements() {
        for (small, large) in [(12.0, 15.0), (10.0, 10.0 * (1.0 + 1e-8))] {
            let spec = Spec::new(center, axes, small, large);
            let built = build(&spec);
            let (volume, _, _) = spec.expected();
            let options = PropertiesOptions::default();
            let read = solid_volume(&built.topo, built.solid, &options).unwrap();
            assert_close("solid volume", read, volume, 1e-10);
            let props = solid_properties(&built.topo, built.solid, &options).unwrap();
            assert_close("mass", props.mass, volume, 1e-10);
            assert!(
                (props.center - center).length() <= 1e-9 * large,
                "{:?} vs {center:?}",
                props.center
            );
        }
    }
}

/// Where a section cannot be read on its boundary the face keeps the
/// sampled reading, uncertified: a face whose cylinder is a relative 1e-9
/// wider than the section's (every section point still within the sampled
/// path's reach), a trim that does not end at its vertex, and a section
/// whose quadrature runs out of pieces.
#[test]
fn a_section_that_is_not_read_leaves_the_sampled_reading() {
    let spec = Spec::new(placements()[2].0, placements()[2].1, 12.0, 15.0);
    let (_, band_area, cap_area) = spec.expected();
    let certified = |topo: &Topology, face| {
        integrate_face_fixed_flux_with_boundary_about(topo, face, ORDER, spec.center, false)
            .unwrap()
            .fitted_boundary
            .is_some()
    };

    // Another cylinder: refused from the defining numbers.
    let mut wider = build(&spec);
    let cylinder = spec.large_cylinder();
    let wider_cylinder = CylindricalSurface::with_ref_dir(
        cylinder.origin(),
        cylinder.axis(),
        cylinder.radius() * (1.0 + 1e-9),
        cylinder.x_axis(),
    )
    .unwrap();
    wider
        .topo
        .face_mut(wider.caps[0])
        .unwrap()
        .set_surface(FaceSurface::Cylinder(wider_cylinder));
    assert!(!certified(&wider.topo, wider.caps[0]));
    assert!(certified(&wider.topo, wider.caps[1]));
    let sampled = integrate_face_area(&wider.topo, wider.caps[0], ORDER).unwrap();
    assert_close("wider cap, sampled", sampled, cap_area, 1e-3);

    // A loose end: the upper loop's vertex moved off it, past its tolerance.
    let mut loose = build(&spec);
    let cap = loose.topo.face(loose.caps[0]).unwrap().outer_wire();
    let edge = loose.topo.wire(cap).unwrap().edges()[0].edge();
    let vertex = loose.topo.edge(edge).unwrap().start();
    let moved = loose.topo.vertex(vertex).unwrap().point() + Vec3::new(0.0, 0.0, 1e-6);
    loose.topo.vertex_mut(vertex).unwrap().set_point(moved);
    assert!(!certified(&loose.topo, loose.caps[0]));
    assert!(!certified(&loose.topo, loose.band));
    assert!(certified(&loose.topo, loose.caps[1]));

    // Non-convergence: the budget lowered below the seeds.
    let built = build(&spec);
    with_piece_budget(4, || {
        for (face, area) in [(built.band, band_area), (built.caps[0], cap_area)] {
            assert!(!certified(&built.topo, face));
            let sampled = integrate_face_area(&built.topo, face, ORDER).unwrap();
            assert_close("unconverged, sampled", sampled, area, 1e-3);
            assert_ne!(
                sampled.to_bits(),
                with_piece_budget(super::MAX_PIECES, || integrate_face_area(
                    &built.topo,
                    face,
                    ORDER
                )
                .unwrap()
                .to_bits())
            );
        }
    });
}

/// Loops stored on a full turn anchored at 1.8 (`[1.8, 1.8 + TAU]`, which
/// subtracts to an ulp over `TAU`): topology accepts the closed edges, and
/// every face keeps its converged, certified reading of them, ascending and
/// descending, at every placement, and the solid its volume. Faces are held
/// to their closed forms at every placement but the far one, where the
/// band's area falls back to the sampled reading for seams from 1.7 to 1.9
/// whatever their span (a guard outside this reading).
#[test]
fn a_full_turn_anchored_off_zero_keeps_its_reading() {
    let seam = 1.8;
    assert!(
        (seam + TAU) - seam > TAU,
        "the anchored turn rounds over TAU"
    );
    for (k, (center, axes)) in placements().into_iter().enumerate() {
        for descending in [false, true] {
            let spec = Spec {
                seam,
                descending,
                ..Spec::new(center, axes, 12.0, 15.0)
            };
            let built = build(&spec);
            for face in built.faces() {
                let wire = built.topo.face(face).unwrap().outer_wire();
                for oriented in built.topo.wire(wire).unwrap().edges() {
                    let edge = built.topo.edge(oriented.edge()).unwrap();
                    if edge.is_closed() {
                        assert!(edge.strict_domain().is_ok(), "{spec:?}");
                    }
                }
                let certificate = integrate_face_fixed_flux_with_boundary_about(
                    &built.topo,
                    face,
                    ORDER,
                    spec.center,
                    false,
                )
                .unwrap()
                .fitted_boundary;
                assert!(
                    certificate.is_some(),
                    "{spec:?}: face {face:?} not certified"
                );
            }
            let options = PropertiesOptions::default();
            let volume = solid_volume(&built.topo, built.solid, &options).unwrap();
            assert_close("solid volume", volume, spec.expected().0, 1e-10);
            if k < 3 {
                check(&spec, 1e-10);
            }
        }
    }
}
