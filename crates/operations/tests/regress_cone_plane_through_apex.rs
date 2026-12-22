//! Cuts of a cone by planes through its apex.
//!
//! Such a plane meets the cone in two rulings, which no sampled section can
//! start from: the engine found none and kept the whole wall. A cone's chart
//! has no angle at the apex either, so the face splitters could not order
//! rulings that all leave it.
//!
//! Oracle: a cone over a base region of area `A` holds `A H / 3`, with its
//! centroid three quarters of the way from the apex to the region's. A cut
//! through the apex cuts the base disc along a chord, and a frustum loses the
//! share its missing tip has of the whole.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_box, make_cone};
use remus_operations::tessellate::{
    TriangleMesh, edge_census, tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::solid::SolidId;

/// Base radius and full height of every cone, before scaling.
const A: f64 = 6.0;
const H: f64 = 8.0;
/// Side of the box that cuts.
const TOOL: f64 = 24.0;
/// Placements each top is tried in, the first as built.
const PLACEMENTS: usize = 5;

/// A plane through the apex: its distance from the base's centre and the
/// direction it lies in.
type Chord = (f64, f64);

/// How a test's cone is made and placed.
#[derive(Clone, Copy)]
struct Setup {
    /// Radius of the flat end, 0 for a pointed cone.
    top: f64,
    /// Whether the narrow end points down.
    down: bool,
    scale: f64,
    place: Mat4,
}

impl Setup {
    const PLAIN: Self = Self {
        top: 0.0,
        down: false,
        scale: 1.0,
        place: Mat4::identity(),
    };

    /// The map from the unscaled cone, apex up, to the placed one.
    fn map(&self) -> Mat4 {
        let turned = if self.down {
            Mat4::rotation_x(PI)
        } else {
            Mat4::identity()
        };
        self.place * Mat4::scale(self.scale, self.scale, self.scale) * turned
    }

    fn cone(&self, topo: &mut Topology) -> SolidId {
        let (a, top) = (A * self.scale, self.top * self.scale);
        let height = (A - self.top) / A * H * self.scale;
        let (solid, lift) = if self.down {
            (make_cone(topo, top, a, height).unwrap(), -height)
        } else {
            (make_cone(topo, a, top, height).unwrap(), 0.0)
        };
        let place = self.place * Mat4::translation(0.0, 0.0, lift);
        transform_solid(topo, solid, &place).unwrap();
        solid
    }

    /// The box on the far side of the plane through the apex and `chord`.
    fn tool(&self, topo: &mut Topology, (d, turn): Chord) -> SolidId {
        let size = TOOL * self.scale;
        let tool = make_box(topo, size, size, size).unwrap();
        let place = self.map()
            * Mat4::rotation_z(turn)
            * Mat4::translation(0.0, 0.0, H)
            * Mat4::rotation_y(-(d / H).atan())
            * Mat4::translation(0.0, -TOOL / 2.0, -TOOL / 2.0)
            * Mat4::scale(self.scale.recip(), self.scale.recip(), self.scale.recip());
        transform_solid(topo, tool, &place).unwrap();
        tool
    }
}

/// Area and first moment of the disc of radius `A` on the centre's side of
/// every chord.
fn kept(chords: &[Chord]) -> [f64; 3] {
    // The region is star-shaped about the centre, so it is a sum over angles,
    // cut where the boundary changes from one curve to another.
    let mut cuts = vec![0.0, TAU];
    for (i, &(d, turn)) in chords.iter().enumerate() {
        if d < A {
            let half = (d / A).acos();
            cuts.extend([turn - half, turn + half]);
        }
        for &(e, other) in &chords[..i] {
            // The rays towards the point both chords pass.
            let (x, y) = (
                d.mul_add(other.sin(), -(e * turn.sin())),
                e.mul_add(turn.cos(), -(d * other.cos())),
            );
            let angle = y.atan2(x);
            cuts.extend([angle, angle + PI]);
        }
    }
    for cut in &mut cuts[2..] {
        *cut = cut.rem_euclid(TAU);
    }
    cuts.compact_sort_by(f64::total_cmp);
    let mut sum = [0.0; 3];
    for pair in cuts.windows(2) {
        let (from, to) = (pair[0], pair[1]);
        let middle = f64::midpoint(from, to);
        let nearest = chords
            .iter()
            .filter_map(|&(d, turn)| {
                let toward = (middle - turn).cos();
                (toward > 0.0 && d < A * toward).then(|| (d / toward, d, turn))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, d, turn)) = nearest {
            // A triangle from the centre to a stretch of the chord.
            let ends = [from, to].map(|t| {
                let along = d * (t - turn).tan();
                (
                    d.mul_add(turn.cos(), -(along * turn.sin())),
                    d.mul_add(turn.sin(), along * turn.cos()),
                )
            });
            let area = 0.5 * d * d * ((to - turn).tan() - (from - turn).tan());
            sum[0] += area;
            sum[1] += area * (ends[0].0 + ends[1].0) / 3.0;
            sum[2] += area * (ends[0].1 + ends[1].1) / 3.0;
        } else {
            sum[0] += 0.5 * A * A * (to - from);
            sum[1] += A.powi(3) / 3.0 * (to.sin() - from.sin());
            sum[2] += A.powi(3) / 3.0 * (from.cos() - to.cos());
        }
    }
    sum
}

/// Volume and centroid of the cone over a base region, less its missing tip.
fn over(setup: &Setup, [area, mx, my]: [f64; 3]) -> (f64, Point3) {
    // Each level is the base region shrunk towards the apex.
    let k = setup.top / A;
    let volume = area * H / 3.0 * (1.0 - k.powi(3));
    let first = |m: f64| m * H / 4.0 * (1.0 - k.powi(4)) / volume;
    let height = |k: f64| k.powi(3) / 3.0 - k.powi(4) / 4.0;
    let z = area * H * H * (height(1.0) - height(k)) / volume;
    let centroid = Point3::new(first(mx), first(my), z);
    (
        volume * setup.scale.powi(3),
        setup.map().mul_point(centroid),
    )
}

fn mesh_volume(mesh: &TriangleMesh) -> f64 {
    let origin = mesh.positions[0];
    let six: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|tri| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize] - origin);
            a.dot(b.cross(c))
        })
        .sum();
    six / 6.0
}

fn exact(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<SolidId, OperationsError> {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    Ok(boolean_with_context(topo, op, a, b, &context)?.solid)
}

/// The result against its closed form, with its faces, display mesh and the
/// material at its centroid.
fn check(label: &str, topo: &Topology, solid: SolidId, setup: &Setup, region: [f64; 3]) {
    let s = setup.scale;
    let (volume, centroid) = over(setup, region);
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let measured = solid_volume(topo, solid, 0.05 * s).unwrap();
    let mass = mass_properties(topo, solid).unwrap();
    for got in [measured, mass.mass] {
        assert!(
            (got - volume).abs() <= 1e-9 * volume,
            "{label}: volume {got}, not {volume}"
        );
    }
    let off = (mass.center - centroid).length();
    assert!(off <= 1e-8 * s, "{label}: centroid {off} off");
    for face in solid_faces(topo, solid).unwrap() {
        let surface = topo.face(face).unwrap().surface();
        assert!(surface.is_planar() || surface.is_analytic(), "{label}");
    }
    for edge in solid_edges(topo, solid).unwrap() {
        let edge = topo.edge(edge).unwrap();
        let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
        assert!(
            edge.start() == edge.end() || (ends[0] - ends[1]).length() > 1e-3 * s,
            "{label}: {ends:?}"
        );
    }
    let (mesh, _) = tessellate_solid_grouped_with_tolerance(topo, solid, 0.02 * s, 0.5).unwrap();
    let census = edge_census(&mesh);
    let open = (census.boundary_edges, census.non_manifold_edges);
    assert_eq!(open, (0, 0), "{label}: mesh");
    // The whole cone's boundary bounds each part's.
    let slab = 0.02 * PI * A * (A + (A * A + H * H).sqrt()) * 1.5 * s.powi(3);
    let meshed = mesh_volume(&mesh);
    assert!(
        (meshed - volume).abs() < slab,
        "{label}: mesh {meshed}, not {volume}"
    );
    let class = classify_point(topo, solid, centroid, 0.01 * s, 1e-7).unwrap();
    assert_eq!(class, PointClassification::Inside, "{label}: centroid");
}

/// The cone's setups: pointed and cut off, either way up, over four orders of
/// size and away from the origin.
fn setups() -> Vec<Setup> {
    let far = Mat4::translation(40.0, -70.0, 25.0)
        * Mat4::rotation_x(0.7)
        * Mat4::rotation_z(1.1)
        * Mat4::rotation_y(-0.4);
    let mut setups = Vec::new();
    for top in [0.0, 3.0] {
        for (down, scale, place) in [
            (false, 1.0, Mat4::identity()),
            (true, 1.0, Mat4::identity()),
            (false, 0.01, far),
            (true, 1.0, far),
            (false, 100.0, far),
        ] {
            setups.push(Setup {
                top,
                down,
                scale,
                place,
            });
        }
    }
    setups
}

/// Every plane that cuts the disc, turned so that its rulings fall on the
/// cone's own seam, beside it, or clear of it.
#[test]
fn a_plane_through_the_apex_cuts_a_cone() {
    let disc = kept(&[]);
    let seam = (3.0_f64 / A).acos();
    let chords = [
        (0.0, 0.0),
        (0.0, FRAC_PI_2),
        (0.0, 0.7),
        (3.0, seam),
        (3.0, -seam),
        (3.0, 1.0),
        (3.0, PI),
        (5.5, 0.05),
        (1.0, 4.0),
    ];
    for (at, setup) in setups().iter().enumerate() {
        for (by, &chord) in chords.iter().enumerate() {
            // Each setup takes a third of the planes, the plain ones all.
            if at % PLACEMENTS == 0 || (at + by) % 3 == 0 {
                let near = kept(&[chord]);
                let far = [0, 1, 2].map(|k| disc[k] - near[k]);
                for (op, region) in [(BooleanOp::Cut, near), (BooleanOp::Intersect, far)] {
                    let label = format!(
                        "{op:?} at {chord:?}, top {}, down {}, scale {}, {at}",
                        setup.top, setup.down, setup.scale
                    );
                    let mut topo = Topology::new();
                    let cone = setup.cone(&mut topo);
                    let tool = setup.tool(&mut topo, chord);
                    let part = exact(&mut topo, op, cone, tool)
                        .unwrap_or_else(|error| panic!("{label}: {error}"));
                    check(&label, &topo, part, setup, region);
                }
            }
        }
    }
}

/// The part a plane left is cut again: the wall that meets the apex along two
/// rulings, not a seam, is divided the same way.
#[test]
fn a_part_of_a_cone_is_cut_through_the_apex_again() {
    let pairs: [[Chord; 2]; 6] = [
        // The chords cross inside the disc, on its rim's far side, and not.
        [(0.0, 0.0), (0.0, FRAC_PI_2)],
        [(0.0, 0.4), (0.0, 2.2)],
        [(1.0, 0.3), (2.0, 1.4)],
        [(2.0, 0.3), (3.0, 3.0)],
        [(0.0, 1.0), (4.0, 1.0 + PI)],
        [(3.0, 1.0), (3.0, 1.0 + PI)],
    ];
    for (at, setup) in setups().iter().enumerate() {
        for (by, pair) in pairs.iter().enumerate() {
            if at % PLACEMENTS == 0 || (at + by) % 3 == 0 {
                let label = format!(
                    "{pair:?}, top {}, down {}, scale {}, {at}",
                    setup.top, setup.down, setup.scale
                );
                let mut topo = Topology::new();
                let mut part = setup.cone(&mut topo);
                for &chord in pair {
                    let tool = setup.tool(&mut topo, chord);
                    part = exact(&mut topo, BooleanOp::Cut, part, tool)
                        .unwrap_or_else(|error| panic!("{label}: {error}"));
                }
                check(&label, &topo, part, setup, kept(pair));
            }
        }
    }
}

/// A box with an edge on the cone's axis takes a quarter out, as a section
/// view does.
#[test]
fn a_quarter_is_cut_out_of_a_cone() {
    let disc = kept(&[]);
    for (at, setup) in setups().iter().enumerate() {
        for turn in [0.0, 0.6] {
            // The box covers the quarter from `turn` on.
            let quarter = kept(&[(0.0, turn + PI), (0.0, turn - FRAC_PI_2)]);
            let rest = [0, 1, 2].map(|k| disc[k] - quarter[k]);
            for (op, region) in [(BooleanOp::Cut, rest), (BooleanOp::Intersect, quarter)] {
                let label = format!("{op:?} of a quarter at {turn}, setup {at}");
                let mut topo = Topology::new();
                let cone = setup.cone(&mut topo);
                let size = TOOL * setup.scale;
                let tool = make_box(&mut topo, size, size, size).unwrap();
                let shrink = setup.scale.recip();
                let place = setup.map()
                    * Mat4::rotation_z(turn)
                    * Mat4::translation(0.0, 0.0, -TOOL / 4.0)
                    * Mat4::scale(shrink, shrink, shrink);
                transform_solid(&mut topo, tool, &place).unwrap();
                let part = exact(&mut topo, op, cone, tool)
                    .unwrap_or_else(|error| panic!("{label}: {error}"));
                check(&label, &topo, part, setup, region);
            }
        }
    }
}

/// The two parts of a cut fuse back into the whole cone.
#[test]
fn the_parts_of_a_cone_fuse_back() {
    let setup = Setup::PLAIN;
    for chord in [(0.0, 0.7), (3.0, 1.0)] {
        let mut topo = Topology::new();
        let parts = [BooleanOp::Cut, BooleanOp::Intersect].map(|op| {
            let cone = setup.cone(&mut topo);
            let tool = setup.tool(&mut topo, chord);
            exact(&mut topo, op, cone, tool).unwrap()
        });
        let whole = exact(&mut topo, BooleanOp::Fuse, parts[0], parts[1]).unwrap();
        check(&format!("{chord:?}"), &topo, whole, &setup, kept(&[]));
    }
}

/// A plane close to the rim takes a sliver off. Down to a hundredth deep both
/// parts are exact. A thinner sliver may be refused, but one that lost its thin
/// base must not come back: its wall ended on the base's chord, not its arc,
/// and it held half the material.
#[test]
fn a_plane_near_the_rim_cuts_right_or_not_at_all() {
    let disc = kept(&[]);
    for (at, setup) in setups().iter().enumerate() {
        for depth in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5] {
            let chord = (A - depth, 0.05);
            let near = kept(&[chord]);
            let far = [0, 1, 2].map(|k| disc[k] - near[k]);
            for (op, region) in [(BooleanOp::Cut, near), (BooleanOp::Intersect, far)] {
                let label = format!("{op:?} at {depth:e}, setup {at}");
                let mut topo = Topology::new();
                let cone = setup.cone(&mut topo);
                let tool = setup.tool(&mut topo, chord);
                let part = match exact(&mut topo, op, cone, tool) {
                    Ok(part) => part,
                    Err(error) => {
                        assert!(depth < 1e-2, "{label}: {error}");
                        continue;
                    }
                };
                let report = validate_solid(&topo, part).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let (volume, _) = over(setup, region);
                let measured = solid_volume(&topo, part, 0.05 * setup.scale).unwrap();
                let mass = mass_properties(&topo, part).unwrap().mass;
                // The section may stand off by the modelling tolerance.
                let section = 2.0 * (2.0 * A * depth).sqrt() * A.hypot(H) * setup.scale.powi(2);
                let slack = 1e-7 * section + 1e-12 * over(setup, disc).0;
                for got in [measured, mass] {
                    let off = (got - volume).abs();
                    assert!(off <= slack, "{label}: volume {got}, not {volume}");
                }
            }
        }
    }
}
