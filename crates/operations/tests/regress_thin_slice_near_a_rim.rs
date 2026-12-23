//! A plane along a cylinder's axis, just inside its wall, takes a thin slice
//! off.
//!
//! The clip of a straight section to a round cap read the cap as a polygon of
//! 96 chords, which lies inside the rim by 3.2e-3 of a radius of 6. A chord
//! nearer the rim than that seemed to lie off the cap, so both caps stayed
//! whole and the slice, short of its two ends, was refused.
//!
//! Oracle: the slice's ends are circular segments, whose area and centroid
//! have closed forms.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

const R: f64 = 6.0;
const H: f64 = 8.0;
/// Side of the box that cuts.
const TOOL: f64 = 30.0;

/// Area of the segment `depth` deep, and how far its centroid lies from the
/// axis. The area is the integral of the chord `2 √(x (2R − x))` over the
/// depth, taken by Simpson in `√x`, which has no cancellation however thin
/// the segment.
fn segment(depth: f64) -> (f64, f64) {
    const N: u32 = 200;
    let (mut area, mut moment) = (0.0, 0.0);
    let end = depth.sqrt();
    for i in 0..=N {
        let w = end * f64::from(i) / f64::from(N);
        let weight = match i {
            0 | N => 1.0,
            i if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let strip = weight * 4.0 * w * w * (2.0 * R - w * w).sqrt();
        area += strip;
        moment += strip * w * w;
    }
    let step = end / f64::from(N) / 3.0;
    (area * step, R - moment / area)
}

/// How a cylinder is sized and placed.
struct Setup {
    scale: f64,
    place: Mat4,
}

impl Setup {
    fn map(&self) -> Mat4 {
        self.place * Mat4::scale(self.scale, self.scale, self.scale)
    }

    fn cylinder(&self, topo: &mut Topology) -> SolidId {
        let solid = make_cylinder(topo, R * self.scale, H * self.scale).unwrap();
        transform_solid(topo, solid, &self.place).unwrap();
        solid
    }

    /// A box whose side runs along the axis `depth` inside the wall, in the
    /// direction `turn`, and which is higher than the cylinder.
    fn tool(&self, topo: &mut Topology, depth: f64, turn: f64) -> SolidId {
        let size = TOOL * self.scale;
        let solid = make_box(topo, size, size, size).unwrap();
        let shrink = self.scale.recip();
        let place = self.map()
            * Mat4::rotation_z(turn)
            * Mat4::translation(R - depth, -TOOL / 2.0, -TOOL / 2.0)
            * Mat4::scale(shrink, shrink, shrink);
        transform_solid(topo, solid, &place).unwrap();
        solid
    }
}

fn setups() -> Vec<Setup> {
    let far = Mat4::translation(40.0, -70.0, 25.0)
        * Mat4::rotation_x(0.7)
        * Mat4::rotation_z(1.1)
        * Mat4::rotation_y(-0.4);
    [
        (1.0, Mat4::identity()),
        (0.01, far),
        (1.0, far),
        (100.0, far),
    ]
    .map(|(scale, place)| Setup { scale, place })
    .into()
}

#[test]
fn a_thin_slice_off_a_cylinder_has_both_its_ends() {
    for (at, setup) in setups().iter().enumerate() {
        let s = setup.scale;
        // The last is a hundred tolerances deep at the scale it is cut at.
        for depth in [1e-1, 1e-2, 2e-3, 1e-3, 1e-4, 1e-5] {
            if depth * s < 1e-5 {
                continue;
            }
            // The rim's own vertex lies in the slice, beside it and across.
            let turns: &[f64] = if at == 0 {
                &[0.0, 0.05, 0.7, 3.0]
            } else {
                &[0.05]
            };
            for &turn in turns {
                let (area, reach) = segment(depth);
                let slice = area * H;
                let whole = PI * R * R * H;
                for op in [BooleanOp::Intersect, BooleanOp::Cut] {
                    let label = format!("{op:?} {depth:e} deep at {turn}, setup {at}");
                    let mut topo = Topology::new();
                    let body = setup.cylinder(&mut topo);
                    let tool = setup.tool(&mut topo, depth, turn);
                    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
                    let part = boolean_with_context(&mut topo, op, body, tool, &context)
                        .unwrap_or_else(|error| panic!("{label}: {error}"))
                        .solid;
                    let report = validate_solid(&topo, part).unwrap();
                    assert!(report.is_valid(), "{label}: {:?}", report.issues);
                    // The slice is held to its own volume, and the rest to
                    // the rounding of the whole, placed 80 away.
                    let (volume, slack) = match op {
                        BooleanOp::Intersect => (slice, 1e-6 * slice),
                        BooleanOp::Cut | BooleanOp::Fuse => (whole - slice, 1e-11 * whole),
                    };
                    let (volume, slack) = (volume * s.powi(3), slack * s.powi(3));
                    let mass = mass_properties(&topo, part).unwrap();
                    let measured = solid_volume(&topo, part, 0.05 * s).unwrap();
                    for got in [mass.mass, measured] {
                        let off = (got - volume).abs();
                        assert!(off <= slack, "{label}: {got}, not {volume}, {off:e} off");
                    }
                    for face in solid_faces(&topo, part).unwrap() {
                        let surface = topo.face(face).unwrap().surface();
                        assert!(surface.is_planar() || surface.is_analytic(), "{label}");
                    }
                    let (mesh, _) =
                        tessellate_solid_grouped_with_tolerance(&topo, part, 0.02 * s, 0.5)
                            .unwrap();
                    let census = edge_census(&mesh);
                    let open = (census.boundary_edges, census.non_manifold_edges);
                    assert_eq!(open, (0, 0), "{label}: mesh");
                    let middle = setup.map().mul_point(Point3::new(
                        reach * turn.cos(),
                        reach * turn.sin(),
                        4.0,
                    ));
                    let class = classify_point(&topo, part, middle, 0.01 * s, 1e-7).unwrap();
                    let want = match op {
                        BooleanOp::Intersect => PointClassification::Inside,
                        BooleanOp::Cut | BooleanOp::Fuse => PointClassification::Outside,
                    };
                    assert_eq!(class, want, "{label}: the slice's middle");
                }
            }
        }
    }
}
