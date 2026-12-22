//! `grow_solid` on orthogonal blocks drilled through by circular holes.
//!
//! The grown solid is the set of points within `d` of the block less its
//! holes. Every check here is independent of the construction: the volume
//! is the closed form (rounded block less, per hole, the narrowed bore and
//! the two rim pits by Pappus), and membership is decided from the exact
//! distance to the drilled block, computed point by point.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod grow_support;

use std::f64::consts::PI;

use grow_support::assert_refused;
use remus_math::mat::Mat4;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::{OperationsError, measure, offset_v2, primitives, transform};
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_polygon_wire};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire};

/// A block `[0, w] × [0, depth] × [0, h]` less holes `(x, y, r)` along z.
#[derive(Clone)]
struct Drilled {
    size: [f64; 3],
    holes: Vec<(f64, f64, f64)>,
}

impl Drilled {
    fn by_cuts(&self, topo: &mut Topology) -> SolidId {
        let [w, depth, h] = self.size;
        let mut solid = primitives::make_box(topo, w, depth, h).unwrap();
        for &(x, y, r) in &self.holes {
            let tool = primitives::make_cylinder(topo, r, h + 2.0).unwrap();
            transform::transform_solid(topo, tool, &Mat4::translation(x, y, -1.0)).unwrap();
            solid = boolean(topo, BooleanOp::Cut, solid, tool).unwrap();
        }
        solid
    }

    /// The same block as one extruded holed profile.
    fn by_extrusion(&self, topo: &mut Topology) -> SolidId {
        let [w, depth, h] = self.size;
        let z = Vec3::new(0.0, 0.0, 1.0);
        let outer = make_polygon_wire(
            topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(w, 0.0, 0.0),
                Point3::new(w, depth, 0.0),
                Point3::new(0.0, depth, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let mut inner = Vec::new();
        for &(x, y, r) in &self.holes {
            let edge = make_circle_edge(topo, Point3::new(x, y, 0.0), z, r, 1e-7).unwrap();
            inner.push(
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, false)], true).unwrap()),
            );
        }
        let face = topo.add_face(Face::new(
            outer,
            inner,
            FaceSurface::Plane { normal: z, d: 0.0 },
        ));
        remus_operations::extrude::extrude(topo, face, z, h).unwrap()
    }

    fn grown_volume(&self, d: f64) -> f64 {
        let [w, depth, h] = self.size;
        let rounded = w * depth * h
            + 2.0 * d * (w * depth + w * h + depth * h)
            + PI * d * d * (w + depth + h)
            + 4.0 / 3.0 * PI * d.powi(3);
        let removed: f64 = self
            .holes
            .iter()
            .map(|&(_, _, r)| {
                // Per rim: the column over the cap less the quarter tube of
                // radius d about the rim, whose centroid sits 4d/3π inside it.
                let quarter_tube = PI * d * d / 4.0 * 2.0 * PI * (r - 4.0 * d / (3.0 * PI));
                PI * (r - d).powi(2) * h + 2.0 * (PI * r * r * d - quarter_tube)
            })
            .sum();
        rounded - removed
    }

    /// Exact distance from block-local `p` to the drilled block.
    fn distance(&self, p: Point3) -> f64 {
        let [w, depth, h] = self.size;
        let (x, y, z) = (p.x(), p.y(), p.z());
        let dz = (-z).max(z - h).max(0.0);
        for &(cx, cy, r) in &self.holes {
            let rho = (x - cx).hypot(y - cy);
            if rho < r {
                return (r - rho).hypot(dz);
            }
        }
        let dx = (-x).max(x - w).max(0.0);
        let dy = (-y).max(y - depth).max(0.0);
        (dx * dx + dy * dy + dz * dz).sqrt()
    }
}

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    measure::mass_properties(topo, solid).unwrap().mass
}

/// Probes across the grown block, its rims and bores, kept 1e-3 clear of
/// the boundary, classified against the exact distance.
fn assert_membership(topo: &Topology, grown: SolidId, part: &Drilled, d: f64, placement: &Mat4) {
    let [w, depth, h] = part.size;
    let mut local = Vec::new();
    let steps = 9;
    for i in 0..=steps {
        for j in 0..=steps {
            for k in 0..=steps {
                let f =
                    |n: usize, extent: f64| -1.3 * d + (extent + 2.6 * d) * n as f64 / steps as f64;
                local.push(Point3::new(f(i, w), f(j, depth), f(k, h)));
            }
        }
    }
    for &(x, y, r) in &part.holes {
        for t in 0..24 {
            let a = 2.0 * PI * f64::from(t) / 24.0;
            for s in [0.0, 0.3, 0.6, 0.85, 0.97, 1.05] {
                for z in [
                    -1.1 * d,
                    -0.9 * d,
                    -0.5 * d,
                    0.0,
                    0.5 * h,
                    h,
                    h + 0.5 * d,
                    h + 0.95 * d,
                ] {
                    local.push(Point3::new(x + s * r * a.cos(), y + s * r * a.sin(), z));
                }
            }
        }
    }
    local.retain(|&p| (part.distance(p) - d).abs() > 1e-3);
    let world: Vec<Point3> = local.iter().map(|&p| placement.mul_point(p)).collect();
    let got = classify_points(topo, grown, &world, 1e-4, 1e-7).unwrap();
    let mut inside = 0;
    for ((p, q), class) in local.iter().zip(&world).zip(&got) {
        let expected = if part.distance(*p) < d {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(
            *class,
            expected,
            "probe {p:?} (world {q:?}) at distance {}",
            part.distance(*p)
        );
        inside += usize::from(expected == PointClassification::Inside);
    }
    assert!(
        inside > 100 && local.len() - inside > 100,
        "{inside} of {}",
        local.len()
    );
}

/// Closed, consistently wound display mesh.
fn assert_watertight(topo: &Topology, solid: SolidId) {
    use std::collections::BTreeMap;
    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, 0.02).unwrap();
    let key = |i: u32| {
        let p = mesh.positions[i as usize];
        [p.x(), p.y(), p.z()].map(|c| (c * 1e7).round() as i64)
    };
    let mut directed: BTreeMap<([i64; 3], [i64; 3]), i32> = BTreeMap::new();
    for tri in mesh.indices.chunks_exact(3) {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            let (ka, kb) = (key(a), key(b));
            if ka == kb {
                continue;
            }
            *directed.entry((ka, kb)).or_default() += 1;
            *directed.entry((kb, ka)).or_default() -= 1;
        }
    }
    let open = directed.values().filter(|&&n| n != 0).count();
    assert_eq!(open, 0, "{open} unpaired directed mesh edges");
}

fn check(
    topo: &mut Topology,
    source: SolidId,
    part: &Drilled,
    d: f64,
    placement: &Mat4,
) -> SolidId {
    let before = volume(topo, source);
    let faces_before = solid_faces(topo, source).unwrap();
    let solids = topo.num_solids();
    let shells = topo.num_shells();
    let grown = offset_v2::grow_solid(topo, source, d).unwrap();
    assert_eq!(topo.num_solids(), solids + 1);
    assert_eq!(topo.num_shells(), shells + 1);
    let report = remus_operations::validate::validate_solid(topo, grown).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let expected = part.grown_volume(d);
    let measured = volume(topo, grown);
    assert!(
        (measured - expected).abs() < 1e-8 * expected,
        "{measured} vs {expected}"
    );
    assert_membership(topo, grown, part, d, placement);
    assert_watertight(topo, grown);
    // The source is untouched.
    assert_eq!(solid_faces(topo, source).unwrap(), faces_before);
    assert!((volume(topo, source) - before).abs() < 1e-12 * before);
    // Two rounds and a bore per hole beside the rounded block's 26 faces.
    let surfaces = solid_faces(topo, grown).unwrap();
    let tori = surfaces
        .iter()
        .filter(|&&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
        .count();
    assert_eq!(surfaces.len(), 26 + 3 * part.holes.len());
    assert_eq!(tori, 2 * part.holes.len());
    grown
}

#[test]
fn a_drilled_block_grows_with_rounded_rims_and_a_narrowed_bore() {
    let part = Drilled {
        size: [7.554_669, 7.978_351, 2.061_035],
        holes: vec![(3.777_335, 3.989_175, 1.592_654)],
    };
    for d in [1.280_088, 0.5, 0.05, 1.592_654 - 2e-4] {
        let mut topo = Topology::new();
        let source = part.by_cuts(&mut topo);
        check(&mut topo, source, &part, d, &Mat4::identity());
        let mut topo = Topology::new();
        let source = part.by_extrusion(&mut topo);
        check(&mut topo, source, &part, d, &Mat4::identity());
    }
}

#[test]
fn several_holes_and_a_placed_block() {
    let part = Drilled {
        size: [10.0, 6.0, 3.0],
        holes: vec![(2.5, 3.0, 1.5), (7.0, 2.0, 1.0), (7.5, 4.6, 0.9)],
    };
    let d = 0.6;
    let mut topo = Topology::new();
    let source = part.by_extrusion(&mut topo);
    check(&mut topo, source, &part, d, &Mat4::identity());

    // Turned about an oblique axis and moved: the result is the same body.
    let turn =
        transform::rotation_degrees(Vec3::new(1.0, 2.0, -0.5), 37.0, Point3::new(0.0, 0.0, 0.0))
            .unwrap();
    let placement = Mat4::translation(120.0, -40.0, 15.0) * turn;
    let mut topo = Topology::new();
    let source = part.by_cuts(&mut topo);
    transform::transform_solid(&mut topo, source, &placement).unwrap();
    check(&mut topo, source, &part, d, &placement);
}

#[test]
fn growth_at_the_holes_radius_or_on_other_parts_refuses() {
    let mut topo = Topology::new();
    // Reaching closure, or within the margin of it from either side. Past it
    // the hole closes: see `grow_prism.rs`.
    for (r, d) in [(1.0, 1.0 + 5e-5), (1.0, 1.0), (1.0, 1.0 - 5e-5)] {
        let part = Drilled {
            size: [5.0, 5.0, 4.0],
            holes: vec![(2.5, 2.5, r)],
        };
        let source = part.by_cuts(&mut topo);
        let before = volume(&topo, source);
        let counts = (topo.num_solids(), topo.num_shells(), topo.num_faces());
        assert!(offset_v2::grow_solid(&mut topo, source, d).is_err());
        assert_eq!(
            counts,
            (topo.num_solids(), topo.num_shells(), topo.num_faces())
        );
        assert!((volume(&topo, source) - before).abs() < 1e-12 * before);
    }
    // A blind hole and a counterbore are no through holes.
    let block = primitives::make_box(&mut topo, 5.0, 5.0, 4.0).unwrap();
    let tool = primitives::make_cylinder(&mut topo, 1.5, 3.0).unwrap();
    transform::transform_solid(&mut topo, tool, &Mat4::translation(2.5, 2.5, 2.0)).unwrap();
    let blind = boolean(&mut topo, BooleanOp::Cut, block, tool).unwrap();
    assert!(offset_v2::grow_solid(&mut topo, blind, 0.5).is_err());
    let part = Drilled {
        size: [5.0, 5.0, 4.0],
        holes: vec![(2.5, 2.5, 0.8)],
    };
    let drilled = part.by_cuts(&mut topo);
    let bore = primitives::make_cylinder(&mut topo, 1.5, 3.0).unwrap();
    transform::transform_solid(&mut topo, bore, &Mat4::translation(2.5, 2.5, 2.0)).unwrap();
    let counterbored = boolean(&mut topo, BooleanOp::Cut, drilled, bore).unwrap();
    assert!(offset_v2::grow_solid(&mut topo, counterbored, 0.5).is_err());
    // Invalid distances stay invalid input.
    let part = Drilled {
        size: [5.0, 5.0, 4.0],
        holes: vec![(2.5, 2.5, 1.0)],
    };
    let source = part.by_cuts(&mut topo);
    for bad in [0.0, -0.5, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            offset_v2::grow_solid(&mut topo, source, bad),
            Err(OperationsError::InvalidInput { .. })
        ));
    }
    // An undrilled block keeps the general engine's exact rounded box.
    let plain = primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let rounded = offset_v2::grow_solid(&mut topo, plain, 1.0).unwrap();
    let expected = 1600.0 + (30.0 + 4.0 / 3.0) * PI;
    assert!((volume(&topo, rounded) - expected).abs() < 1e-7);
}

/// One side leaning by 1e-5 about its middle keeps the volume and, centred
/// on the origin, its level; so does a hole that leans with the block's own
/// volume. Neither is an orthogonal block.
#[test]
fn a_side_or_a_hole_that_leans_refuses() {
    let (w, depth, h) = (8.0, 6.0, 4.0);
    let along = Vec3::new(0.0, 1.0, 0.0);
    let grow = |leans: [f64; 2], hole: f64| {
        let mut topo = Topology::new();
        let corner = |x: f64, z: f64| {
            let lean = if x < 0.0 { leans[0] } else { leans[1] };
            Point3::new(x + lean * z, -0.5 * depth, z)
        };
        let (x, z) = (0.5 * w, 0.5 * h);
        let outline = [corner(-x, -z), corner(-x, z), corner(x, z), corner(x, -z)];
        let wire = make_polygon_wire(&mut topo, &outline, 1e-7).unwrap();
        let face = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: along,
                d: -0.5 * depth,
            },
        ));
        let block = remus_operations::extrude::extrude(&mut topo, face, along, depth).unwrap();
        let tool = primitives::make_cylinder(&mut topo, 1.5, 3.0 * h).unwrap();
        let placement =
            transform::rotation_degrees(along, hole.to_degrees(), Point3::new(0.0, 0.0, 0.0))
                .unwrap()
                * Mat4::translation(0.0, 0.0, -1.5 * h);
        transform::transform_solid(&mut topo, tool, &placement).unwrap();
        let source = boolean(&mut topo, BooleanOp::Cut, block, tool).unwrap();
        let grown = offset_v2::grow_solid(&mut topo, source, 0.5);
        grown.map(|grown| volume(&topo, grown))
    };
    let part = Drilled {
        size: [w, depth, h],
        holes: vec![(0.5 * w, 0.5 * depth, 1.5)],
    };
    let expected = part.grown_volume(0.5);
    assert!((grow([0.0, 0.0], 0.0).unwrap() - expected).abs() < 1e-8 * expected);
    for (leans, hole) in [
        ([1e-5, 0.0], 0.0),
        ([0.0, 1e-5], 0.0),
        ([-1e-5, 1e-5], 0.0),
        ([0.0, 0.0], 1e-5),
    ] {
        assert!(grow(leans, hole).is_err(), "leans {leans:?}, hole {hole:e}");
    }
}

/// A bore is where its axis runs through the block, not where the axis's
/// stored point is: 20 000 along an axis that leans 2e-8, harmless over the
/// block, that point is 4e-4 aside. A lean that takes the axis 4e-7 aside
/// over the block refuses, although every rim vertex stands off it by the
/// radius.
#[test]
fn a_bore_is_read_where_the_block_is() {
    let part = Drilled {
        size: [8.0, 6.0, 4.0],
        holes: vec![(4.0, 3.0, 1.5)],
    };
    let bored = |lean: Vec3, along: f64| {
        let mut topo = Topology::new();
        let source = part.by_cuts(&mut topo);
        let axis = (Vec3::new(0.0, 0.0, 1.0) + lean).normalize().unwrap();
        let wall = solid_faces(&topo, source)
            .unwrap()
            .into_iter()
            .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let stored = Point3::new(4.0, 3.0, 2.0) + axis * along;
        let seam = Vec3::new(1.0, 0.0, -lean.x()).normalize().unwrap();
        let leaning = CylindricalSurface::with_ref_dir(stored, axis, 1.5, seam).unwrap();
        topo.face_mut(wall)
            .unwrap()
            .set_surface(FaceSurface::Cylinder(leaning));
        (topo, source)
    };
    for along in [0.0, 2e4, -2e4] {
        for lean in [Vec3::new(2e-8, 0.0, 0.0), Vec3::new(0.0, 2e-8, 0.0)] {
            let (mut topo, source) = bored(lean, along);
            let grown = offset_v2::grow_solid(&mut topo, source, 0.5).unwrap();
            let expected = part.grown_volume(0.5);
            assert!((volume(&topo, grown) - expected).abs() < 1e-8 * expected);
            let bores: Vec<CylindricalSurface> = solid_faces(&topo, grown)
                .unwrap()
                .into_iter()
                .filter_map(|f| {
                    let face = topo.face(f).unwrap();
                    match face.surface() {
                        FaceSurface::Cylinder(c) if face.is_reversed() => Some(c.clone()),
                        _ => None,
                    }
                })
                .collect();
            let [bore] = &bores[..] else {
                panic!("{} bores", bores.len());
            };
            let to = Point3::new(4.0, 3.0, 2.0) - bore.origin();
            let off = to.cross(bore.axis()).length();
            assert!(off < 1e-7, "{lean:?}, stored {along} along: {off:e} aside");
        }
        // Square to the seam, so the rims' vertices do not show it.
        let (mut topo, source) = bored(Vec3::new(0.0, 1e-7, 0.0), along);
        assert_refused(&mut topo, source, 0.5);
    }
}

/// Stepping back from an axis point stored 2^31 along a turned bore's axis
/// must not round the bore aside: a coordinate there has 2e-7 between two
/// numbers. Of the points that far out, one is taken whose stored line runs
/// through the bore's middle to 1e-9, so any other place is the reading's.
#[test]
fn a_bore_stored_far_along_a_turned_axis_stays_in_place() {
    // `a b - c d`, rounded once or twice.
    let minus = |a: f64, b: f64, c: f64, d: f64| {
        let cd = c * d;
        a.mul_add(b, -cd) + (-c).mul_add(d, cd)
    };
    let part = Drilled {
        size: [8.0, 6.0, 4.0],
        holes: vec![(4.0, 3.0, 1.5)],
    };
    let placement =
        transform::rotation_degrees(Vec3::new(0.0, 1.0, 0.0), 37.0, Point3::new(0.0, 0.0, 0.0))
            .unwrap();
    let middle = placement.mul_point(Point3::new(4.0, 3.0, 2.0));
    let mut topo = Topology::new();
    let source = part.by_cuts(&mut topo);
    transform::transform_solid(&mut topo, source, &placement).unwrap();
    let (wall, bore) = solid_faces(&topo, source)
        .unwrap()
        .into_iter()
        .find_map(|f| match topo.face(f).unwrap().surface() {
            FaceSurface::Cylinder(c) => Some((f, c.clone())),
            _ => None,
        })
        .unwrap();
    let axis = bore.axis();
    assert!(axis.y().abs() < 1e-15);
    // How far the stored line passes `middle` by, in the plane of the turn:
    // each point against the origin, as their difference is rounded too.
    let past = |on: Point3| minus(on.x(), axis.z(), on.z(), axis.x());
    let aside = |on: Point3| (past(on) - past(middle)).abs();
    let far = 2.0_f64.powi(31);
    let mut grew = 0;
    for i in 0..40_000 {
        let stored = middle + axis * (far + f64::from(i));
        if aside(stored) > 1e-9 {
            continue;
        }
        let surface = CylindricalSurface::with_ref_dir(stored, axis, 1.5, bore.x_axis()).unwrap();
        let mut topo = topo.clone();
        topo.face_mut(wall)
            .unwrap()
            .set_surface(FaceSurface::Cylinder(surface));
        let Ok(grown) = offset_v2::grow_solid(&mut topo, source, 0.5) else {
            continue;
        };
        for face in solid_faces(&topo, grown).unwrap() {
            let face = topo.face(face).unwrap();
            if let FaceSurface::Cylinder(c) = face.surface()
                && face.is_reversed()
            {
                let off = aside(c.origin());
                assert!(off < 1e-8, "{i}: the bore moved {off:e} aside");
            }
        }
        grew += 1;
        if grew == 8 {
            break;
        }
    }
    assert!(grew == 8, "{grew}");
}
