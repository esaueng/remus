//! The feature model on solids read back from STEP with no history
//! (imported feature editing, phase 5b).
//!
//! - `feature_at` on every case of the import-qualify feature matrix, each
//!   built natively and round-tripped through STEP: kind, dimensions,
//!   editable parameters, deletability and quality.
//! - `edit_feature` end to end: delete, blend radius and chamfer distance
//!   (the R10 pipe-tee fixture to R8 among them), axial radii, depths,
//!   heights and widths, each against the part built fresh at the new
//!   dimension.
//! - Moves of holes, a boss, a pocket, a pad and a slot, and copies and
//!   patterns that keep the original, against fresh twins with the feature
//!   at every place, with material probes at the old and new places.
//! - Refusals (a stale parameter, a move or pattern off the part or into
//!   another feature, a foreign face, moves of a blend and of a face set)
//!   typed, with the arena unchanged.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::unwrap_used
)]

use remus_check::validate::{ValidateOptions, validate_solid};
use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_face::BlendFaceTier;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::feature_model::{
    Editability, Feature, FeatureEdit, FeatureEditError, FeatureEditRoute, FeatureEditSpec,
    FeatureExpectation, FeatureKind, FeatureQuality, FeatureReading, MaterialSense, Parameter,
    edit_feature, feature_at,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder, make_sphere};
use remus_operations::query::filter_filletable_edges;
use remus_operations::tessellate::{tessellate_solid_with_tolerance, welded_mesh_quality};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const DEFLECTION: f64 = 0.01;
/// Relative volume difference an edit may have from its fresh twin.
const VOLUME_TOLERANCE: f64 = 1e-6;
/// The tee's outer radius.
const OUTER: f64 = 15.0;
const PI: f64 = std::f64::consts::PI;

// ── Construction ────────────────────────────────────────────────────────

fn bx(t: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let s = make_box(t, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(t, s, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    s
}

fn cyl(t: &mut Topology, x: f64, y: f64, z0: f64, z1: f64, r: f64) -> SolidId {
    let s = make_cylinder(t, r, z1 - z0).unwrap();
    transform_solid(t, s, &Mat4::translation(x, y, z0)).unwrap();
    s
}

fn block(t: &mut Topology) -> SolidId {
    bx(t, [0.0, 0.0, 0.0], [100.0, 60.0, 20.0])
}

fn cut(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(t, BooleanOp::Cut, a, b).unwrap()
}

fn fuse(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(t, BooleanOp::Fuse, a, b).unwrap()
}

/// An axis-aligned region points are tested against.
#[derive(Clone, Copy)]
struct Region([f64; 3], [f64; 3]);

impl Region {
    fn holds(self, p: Point3) -> bool {
        let q = [p.x(), p.y(), p.z()];
        (0..3).all(|i| q[i] >= self.0[i] && q[i] <= self.1[i])
    }
}

fn edge_points(t: &Topology, e: EdgeId) -> Vec<Point3> {
    let edge = t.edge(e).unwrap();
    let mut points = vec![
        t.vertex(edge.start()).unwrap().point(),
        t.vertex(edge.end()).unwrap().point(),
    ];
    if let EdgeCurve::Circle(c) = edge.curve() {
        points.push(c.center());
    }
    points
}

fn edges_in(t: &Topology, s: SolidId, region: Region) -> Vec<EdgeId> {
    solid_edges(t, s)
        .unwrap()
        .into_iter()
        .filter(|&e| edge_points(t, e).into_iter().all(|p| region.holds(p)))
        .collect()
}

fn fillet(t: &mut Topology, s: SolidId, region: Region, r: f64) -> SolidId {
    let edges = edges_in(t, s, region);
    let edges = filter_filletable_edges(t, s, &edges).unwrap();
    fillet_cascade(t, s, &edges, r).unwrap().solid
}

fn chamfer(t: &mut Topology, s: SolidId, region: Region, d: f64) -> SolidId {
    let edges = edges_in(t, s, region);
    remus_operations::chamfer::chamfer(t, s, &edges, d).unwrap_or_else(|_| {
        remus_operations::blend_ops::chamfer_v2(t, s, &edges, d, d)
            .unwrap()
            .solid
    })
}

const TOP_FRONT_EDGE: Region = Region([-1.0, -0.1, 19.9], [101.0, 0.1, 20.1]);
const HOLE_RIM: Region = Region([24.0, 24.0, 19.9], [36.0, 36.0, 20.1]);

/// A block with a hole of radius `r` at `(x, y)` from `z0` up.
fn holed(t: &mut Topology, x: f64, y: f64, z0: f64, r: f64) -> SolidId {
    let b = block(t);
    let c = cyl(t, x, y, z0, 21.0, r);
    cut(t, b, c)
}

/// Holes of radius `r` from `z0` up at every `(x, y)`.
fn holes(t: &mut Topology, at: &[(f64, f64)], z0: f64, r: f64) -> SolidId {
    let mut s = block(t);
    for &(x, y) in at {
        let c = cyl(t, x, y, z0, 21.0, r);
        s = cut(t, s, c);
    }
    s
}

fn counterbore(t: &mut Topology, r: f64, depth: f64) -> SolidId {
    let s = holed(t, 30.0, 30.0, -1.0, 4.0);
    let c = cyl(t, 30.0, 30.0, 20.0 - depth, 21.0, r);
    cut(t, s, c)
}

/// Bosses of radius `r` and height `h` at every `(x, y)`.
fn bosses(t: &mut Topology, at: &[(f64, f64)], r: f64, h: f64) -> SolidId {
    let mut s = block(t);
    for &(x, y) in at {
        let c = cyl(t, x, y, 20.0, 20.0 + h, r);
        s = fuse(t, s, c);
    }
    s
}

/// Pockets `[x0, x0 + 30] × [y0, y0 + 20]` of depth `d`.
fn pockets(t: &mut Topology, at: &[(f64, f64)], length: f64, width: f64, d: f64) -> SolidId {
    let mut s = block(t);
    for &(x, y) in at {
        let p = bx(t, [x, y, 20.0 - d], [x + length, y + width, 21.0]);
        s = cut(t, s, p);
    }
    s
}

/// Pads `[x0, x0 + 20] × [y0, y0 + 20]` of height `h`.
fn pads(t: &mut Topology, at: &[(f64, f64)], length: f64, width: f64, h: f64) -> SolidId {
    let mut s = block(t);
    for &(x, y) in at {
        let p = bx(t, [x, y, 20.0], [x + length, y + width, 20.0 + h]);
        s = fuse(t, s, p);
    }
    s
}

fn slot(t: &mut Topology, y0: f64, width: f64, floor: f64) -> SolidId {
    let b = block(t);
    let p = bx(t, [-1.0, y0, floor], [101.0, y0 + width, 21.0]);
    cut(t, b, p)
}

/// The sharp tee filleted along its outer seam at `r`.
fn fresh_tee(t: &mut Topology, r: f64) -> SolidId {
    let solid = read_step(include_str!("data/pipe-tee.step"), t).unwrap()[0];
    let edges: Vec<EdgeId> = solid_edges(t, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(t.edge(edge).unwrap().curve(),
                EdgeCurve::Ellipse(ellipse) if (ellipse.semi_minor() - OUTER).abs() < 1e-9)
        })
        .collect();
    let edges = filter_filletable_edges(t, solid, &edges).unwrap();
    fillet_cascade(t, solid, &edges, r).unwrap().solid
}

// ── Reading back ────────────────────────────────────────────────────────

/// `build`'s solid written to STEP and read back with no history.
fn imported(build: impl FnOnce(&mut Topology) -> SolidId) -> (Topology, SolidId) {
    let mut native = Topology::new();
    let solid = build(&mut native);
    let text = write_step(&native, &[solid]).unwrap();
    let mut reread = Topology::new();
    let solids = read_step(&text, &mut reread).unwrap();
    assert_eq!(solids.len(), 1);
    (reread, solids[0])
}

fn native_volume(build: impl FnOnce(&mut Topology) -> SolidId) -> f64 {
    let mut t = Topology::new();
    let s = build(&mut t);
    volume(&t, s)
}

fn volume(t: &Topology, s: SolidId) -> f64 {
    solid_volume(t, s, DEFLECTION).unwrap()
}

/// Strict validation and a closed manifold mesh.
fn assert_sound(t: &Topology, s: SolidId, what: &str) {
    let report = validate_solid(t, s, &ValidateOptions::default()).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);
    let mesh = tessellate_solid_with_tolerance(t, s, 0.05, 0.1).unwrap();
    let quality = welded_mesh_quality(&mesh);
    assert!(
        quality.is_watertight(),
        "{what}: {} boundary and {} non-manifold edges",
        quality.boundary_edges,
        quality.non_manifold_edges
    );
}

fn assert_matches_twin(t: &Topology, s: SolidId, twin: f64, what: &str) {
    assert_sound(t, s, what);
    let got = volume(t, s);
    let rel = (got - twin).abs() / twin.abs();
    println!("{what}: volume {got:.6}, twin {twin:.6}, rel {rel:.1e}");
    assert!(
        rel < VOLUME_TOLERANCE,
        "{what}: volume {got} against {twin} (rel {rel:.1e})"
    );
}

/// Everything a refusal must leave as it was.
fn arena_state(t: &Topology, s: SolidId) -> (usize, (usize, usize, usize), u64) {
    (
        t.allocated_slot_count(),
        solid_entity_counts(t, s).unwrap(),
        volume(t, s).to_bits(),
    )
}

fn classes(t: &Topology, s: SolidId, points: &[Point3]) -> Vec<PointClassification> {
    classify_points(t, s, points, DEFLECTION, 1e-7).unwrap()
}

fn point_of(p: Point3) -> Vec3 {
    p - Point3::new(0.0, 0.0, 0.0)
}

/// The cylinder face of radius `r` whose axis passes `(x, y)`.
fn cylinder_at(t: &Topology, s: SolidId, x: f64, y: f64, r: f64) -> FaceId {
    solid_faces(t, s)
        .unwrap()
        .into_iter()
        .find(|&f| {
            matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(c)
                if (c.radius() - r).abs() < 1e-7
                    && (c.origin().x() - x).abs() < 1e-6
                    && (c.origin().y() - y).abs() < 1e-6)
        })
        .unwrap_or_else(|| panic!("no cylinder of radius {r} at ({x}, {y})"))
}

/// The planar face with outward normal `n` whose vertices all lie in
/// `region`.
fn plane_in(t: &Topology, s: SolidId, n: Vec3, region: Region) -> FaceId {
    solid_faces(t, s)
        .unwrap()
        .into_iter()
        .find(|&f| {
            let face = t.face(f).unwrap();
            face.effective_plane_normal()
                .is_some_and(|normal| normal.dot(n) > 1.0 - 1e-9)
                && remus_topology::explorer::face_vertices(t, f)
                    .unwrap()
                    .into_iter()
                    .all(|v| region.holds(t.vertex(v).unwrap().point()))
        })
        .unwrap_or_else(|| panic!("no plane facing {n:?} in the region"))
}

/// The first face whose surface `keep` accepts.
fn face_where(t: &Topology, s: SolidId, keep: impl Fn(&FaceSurface) -> bool) -> FaceId {
    solid_faces(t, s)
        .unwrap()
        .into_iter()
        .find(|&f| keep(t.face(f).unwrap().surface()))
        .expect("face")
}

fn value(reading: &FeatureReading, name: Parameter) -> f64 {
    reading
        .parameter(name)
        .unwrap_or_else(|| panic!("{:?} has no {name}", reading.kind))
        .value
}

fn assert_near(got: f64, expected: f64, what: &str) {
    assert!(
        (got - expected).abs() < 1e-6,
        "{what}: {got} against {expected}"
    );
}

fn editable(reading: &FeatureReading, name: Parameter) -> bool {
    reading
        .parameter(name)
        .is_some_and(|p| p.editable.is_editable())
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const FLOOR_AT_12: Region = Region([24.0, 24.0, 11.9], [36.0, 36.0, 12.1]);

fn through_hole_part() -> (Topology, SolidId) {
    imported(|t| holed(t, 30.0, 30.0, -1.0, 5.0))
}

fn blind_hole_part() -> (Topology, SolidId) {
    imported(|t| holed(t, 30.0, 30.0, 12.0, 5.0))
}

fn boss_part() -> (Topology, SolidId) {
    imported(|t| bosses(t, &[(70.0, 30.0)], 8.0, 10.0))
}

fn pocket_part() -> (Topology, SolidId) {
    imported(|t| pockets(t, &[(35.0, 20.0)], 30.0, 20.0, 6.0))
}

fn pad_part() -> (Topology, SolidId) {
    imported(|t| pads(t, &[(40.0, 20.0)], 20.0, 20.0, 8.0))
}

fn slot_part() -> (Topology, SolidId) {
    imported(|t| slot(t, 25.0, 10.0, 10.0))
}

fn pocket_floor(t: &Topology, s: SolidId) -> FaceId {
    plane_in(t, s, UP, Region([34.0, 19.0, 13.9], [66.0, 41.0, 14.1]))
}

fn pad_cap(t: &Topology, s: SolidId) -> FaceId {
    plane_in(t, s, UP, Region([39.0, 19.0, 27.9], [61.0, 41.0, 28.1]))
}

fn slot_floor(t: &Topology, s: SolidId) -> FaceId {
    plane_in(t, s, UP, Region([-0.1, 24.9, 9.9], [100.1, 35.1, 10.1]))
}

// ── feature_at on the matrix ────────────────────────────────────────────

#[test]
fn reads_holes() {
    let (t, s) = through_hole_part();
    let reading = feature_at(&t, s, cylinder_at(&t, s, 30.0, 30.0, 5.0)).unwrap();
    assert_eq!(reading.kind, FeatureKind::ThroughHole);
    assert_near(value(&reading, Parameter::Radius), 5.0, "through radius");
    assert!(editable(&reading, Parameter::Radius));
    assert!(reading.parameter(Parameter::Depth).is_none());
    assert!(reading.deletable.is_editable());
    assert_eq!(reading.quality, FeatureQuality::Exact);
    assert_near(reading.volume.unwrap(), PI * 25.0 * 20.0, "through volume");
    let Feature::Axial(axial) = &reading.feature else {
        panic!("{:?}", reading.feature);
    };
    assert!(axial.through);
    assert_eq!(axial.sense, MaterialSense::Remove);
    assert!((axial.direction.z().abs() - 1.0).abs() < 1e-12);

    let (t, s) = blind_hole_part();
    let floor = plane_in(&t, s, UP, FLOOR_AT_12);
    for seed in [floor, cylinder_at(&t, s, 30.0, 30.0, 5.0)] {
        let reading = feature_at(&t, s, seed).unwrap();
        assert_eq!(reading.kind, FeatureKind::BlindHole);
        assert_near(value(&reading, Parameter::Radius), 5.0, "blind radius");
        assert_near(value(&reading, Parameter::Depth), 8.0, "blind depth");
        assert!(editable(&reading, Parameter::Depth));
        assert_eq!(reading.faces.len(), 2);
        let Feature::Axial(axial) = &reading.feature else {
            panic!("{:?}", reading.feature);
        };
        assert!(!axial.through);
        assert_eq!(axial.end_face, Some(floor));
        assert!((point_of(axial.origin) - Vec3::new(30.0, 30.0, 20.0)).length() < 1e-9);
        assert!((axial.direction - Vec3::new(0.0, 0.0, -1.0)).length() < 1e-12);
    }

    let (t, s) = imported(|t| counterbore(t, 7.0, 5.0));
    let reading = feature_at(&t, s, cylinder_at(&t, s, 30.0, 30.0, 7.0)).unwrap();
    assert_eq!(reading.kind, FeatureKind::Counterbore);
    assert_near(
        value(&reading, Parameter::StageRadius(0)),
        7.0,
        "bore radius",
    );
    assert_near(
        value(&reading, Parameter::StageRadius(1)),
        4.0,
        "hole radius",
    );
    assert_near(value(&reading, Parameter::StageDepth(0)), 5.0, "bore depth");
    assert!(editable(&reading, Parameter::StageRadius(0)));
    assert_near(
        reading.volume.unwrap(),
        PI * (49.0 * 5.0 + 16.0 * 15.0),
        "counterbore volume",
    );
}

#[test]
fn reads_boss_pocket_pad_and_slot() {
    let (t, s) = boss_part();
    let reading = feature_at(&t, s, cylinder_at(&t, s, 70.0, 30.0, 8.0)).unwrap();
    assert_eq!(reading.kind, FeatureKind::Boss);
    assert_near(value(&reading, Parameter::Radius), 8.0, "boss radius");
    assert_near(value(&reading, Parameter::Height), 10.0, "boss height");
    assert!(editable(&reading, Parameter::Height));
    assert!(reading.deletable.is_editable());
    let Feature::Axial(axial) = &reading.feature else {
        panic!("{:?}", reading.feature);
    };
    assert_eq!(axial.sense, MaterialSense::Add);

    let (t, s) = pocket_part();
    let reading = feature_at(&t, s, pocket_floor(&t, s)).unwrap();
    assert_eq!(reading.kind, FeatureKind::Pocket);
    assert_near(value(&reading, Parameter::Depth), 6.0, "pocket depth");
    assert_near(value(&reading, Parameter::Length), 30.0, "pocket length");
    assert_near(value(&reading, Parameter::Width), 20.0, "pocket width");
    assert_eq!(reading.faces.len(), 5);
    assert_near(reading.volume.unwrap(), 30.0 * 20.0 * 6.0, "pocket volume");

    let (t, s) = pad_part();
    let reading = feature_at(&t, s, pad_cap(&t, s)).unwrap();
    assert_eq!(reading.kind, FeatureKind::Pad);
    assert_near(value(&reading, Parameter::Height), 8.0, "pad height");
    assert_near(value(&reading, Parameter::Width), 20.0, "pad width");
    assert_eq!(reading.faces.len(), 5);

    let (t, s) = slot_part();
    let reading = feature_at(&t, s, slot_floor(&t, s)).unwrap();
    assert_eq!(reading.kind, FeatureKind::ThroughSlot);
    assert_near(value(&reading, Parameter::Width), 10.0, "slot width");
    assert_near(value(&reading, Parameter::Depth), 10.0, "slot depth");
    assert_eq!(reading.faces.len(), 3);
    let Feature::Prismatic(slot) = &reading.feature else {
        panic!("{:?}", reading.feature);
    };
    assert_eq!(slot.open_sides.len(), 2);
}

/// A blend reading: kind, radius or distance, editable and exact.
fn assert_blend(reading: &FeatureReading, kind: FeatureKind, size: f64, what: &str) {
    assert_eq!(reading.kind, kind, "{what}: {:?}", reading.feature);
    let name = if kind == FeatureKind::Chamfer {
        Parameter::Distance
    } else {
        Parameter::Radius
    };
    assert_near(value(reading, name), size, what);
    assert!(editable(reading, name), "{what}");
    assert!(reading.deletable.is_editable(), "{what}");
    assert_eq!(reading.quality, FeatureQuality::Exact, "{what}");
    assert!(matches!(reading.feature, Feature::Blend(_)), "{what}");
}

#[test]
fn reads_blends() {
    let (t, s) = imported(|t| {
        let b = block(t);
        chamfer(t, b, TOP_FRONT_EDGE, 2.0)
    });
    let band = plane_in(
        &t,
        s,
        Vec3::new(0.0, -1.0, 1.0).normalize().unwrap(),
        Region([-0.1, -0.1, 17.9], [100.1, 2.1, 20.1]),
    );
    assert_blend(
        &feature_at(&t, s, band).unwrap(),
        FeatureKind::Chamfer,
        2.0,
        "edge chamfer",
    );

    let (t, s) = imported(|t| {
        let b = block(t);
        fillet(t, b, TOP_FRONT_EDGE, 3.0)
    });
    let band = face_where(&t, s, |surface| matches!(surface, FaceSurface::Cylinder(_)));
    assert_blend(
        &feature_at(&t, s, band).unwrap(),
        FeatureKind::Fillet,
        3.0,
        "edge fillet",
    );

    let (t, s) = imported(|t| {
        let b = block(t);
        fillet(t, b, Region([-1.0, 59.9, -1.0], [100.1, 60.1, 21.0]), 4.0)
    });
    let corner = face_where(&t, s, |surface| matches!(surface, FaceSurface::Sphere(_)));
    let reading = feature_at(&t, s, corner).unwrap();
    assert_blend(&reading, FeatureKind::Fillet, 4.0, "sphere corner");
    assert!(reading.faces.len() > 1);

    let (t, s) = imported(|t| {
        let b = holed(t, 30.0, 30.0, -1.0, 5.0);
        fillet(t, b, HOLE_RIM, 1.0)
    });
    let rim = face_where(&t, s, |surface| matches!(surface, FaceSurface::Torus(_)));
    assert_blend(
        &feature_at(&t, s, rim).unwrap(),
        FeatureKind::Fillet,
        1.0,
        "hole rim fillet",
    );

    let (t, s) = imported(|t| {
        let b = bosses(t, &[(70.0, 30.0)], 8.0, 10.0);
        fillet(t, b, Region([61.0, 21.0, 19.9], [79.0, 39.0, 20.1]), 2.0)
    });
    let foot = face_where(&t, s, |surface| matches!(surface, FaceSurface::Torus(_)));
    let reading = feature_at(&t, s, foot).unwrap();
    assert_blend(&reading, FeatureKind::Fillet, 2.0, "boss foot");
    let Feature::Blend(blend) = &reading.feature else {
        unreachable!()
    };
    assert_eq!(
        blend.convexity,
        remus_operations::blend_cluster::Convexity::Concave
    );

    let (t, s) = imported(|t| {
        let b = holed(t, 30.0, 30.0, -1.0, 5.0);
        chamfer(t, b, HOLE_RIM, 1.0)
    });
    let rim = face_where(&t, s, |surface| matches!(surface, FaceSurface::Cone(_)));
    assert_blend(
        &feature_at(&t, s, rim).unwrap(),
        FeatureKind::Chamfer,
        1.0,
        "hole rim chamfer",
    );
}

#[test]
fn reads_a_dimple_as_faces() {
    let (t, s) = imported(|t| {
        let b = block(t);
        let ball = make_sphere(t, 8.0, 8).unwrap();
        transform_solid(t, ball, &Mat4::translation(50.0, 30.0, 20.0)).unwrap();
        cut(t, b, ball)
    });
    let dimple = face_where(&t, s, |surface| matches!(surface, FaceSurface::Sphere(_)));
    let reading = feature_at(&t, s, dimple).unwrap();
    assert_eq!(reading.kind, FeatureKind::Faces, "{:?}", reading.feature);
    assert!(reading.parameters.is_empty());
    assert!(reading.deletable.is_editable());
    let Feature::Faces(faces) = &reading.feature else {
        unreachable!()
    };
    assert_eq!(faces.declined.len(), 3);
    assert!(faces.declined.iter().all(|d| !d.reason.is_empty()));
}

fn nurbs_band(t: &Topology, s: SolidId) -> FaceId {
    face_where(t, s, |surface| matches!(surface, FaceSurface::Nurbs(_)))
}

fn assert_tee_band(reading: &FeatureReading, radius: f64, tier: BlendFaceTier, what: &str) {
    assert_eq!(
        reading.kind,
        FeatureKind::Fillet,
        "{what}: {:?}",
        reading.feature
    );
    let Feature::Blend(blend) = &reading.feature else {
        unreachable!()
    };
    assert!(blend.bounded, "{what}");
    let FeatureQuality::Approximate {
        max_deviation,
        tier: got,
        sources,
    } = &reading.quality
    else {
        panic!("{what}: {:?}", reading.quality);
    };
    println!(
        "{what}: R{:.6}, bound {max_deviation:.4}, {got:?}",
        blend.radius
    );
    assert_eq!(*got, tier, "{what}");
    assert_eq!(sources.len(), 2, "{what}: both bands");
    assert_eq!(reading.faces.len(), 2, "{what}");
    assert!((blend.radius - radius).abs() <= *max_deviation, "{what}");
    assert!(editable(reading, Parameter::Radius), "{what}");
    assert!(reading.deletable.is_editable(), "{what}");
}

#[test]
fn reads_a_fresh_r4_pipe_tee() {
    let (t, s) = imported(|t| fresh_tee(t, 4.0));
    let reading = feature_at(&t, s, nurbs_band(&t, s)).unwrap();
    assert_tee_band(&reading, 4.0, BlendFaceTier::Recognized, "R4 tee");
}

#[test]
fn reads_and_resizes_the_r10_pipe_tee_fixture() {
    let mut t = Topology::new();
    let s = read_step(include_str!("data/pipe-tee-10-mm-fillet.step"), &mut t).unwrap()[0];
    let band = nurbs_band(&t, s);
    let reading = feature_at(&t, s, band).unwrap();
    assert_tee_band(&reading, 10.0, BlendFaceTier::Approximate, "R10 fixture");
    let edited = edit_feature(
        &mut t,
        s,
        &FeatureEditSpec {
            face: band,
            expect: FeatureExpectation {
                kind: FeatureKind::Fillet,
                parameters: vec![(Parameter::Radius, 10.0)],
            },
            edit: FeatureEdit::SetParameter {
                parameter: Parameter::Radius,
                value: 8.0,
            },
        },
    )
    .unwrap();
    assert_eq!(edited.route, FeatureEditRoute::ResizeBlend);
    assert!(matches!(edited.quality, FeatureQuality::Approximate { .. }));
    assert_matches_twin(
        &t,
        edited.solid,
        native_volume(|t| fresh_tee(t, 8.0)),
        "R10 -> R8",
    );
}

// ── Parameter edits and deletes ─────────────────────────────────────────

fn set(
    t: &mut Topology,
    s: SolidId,
    face: FaceId,
    parameter: Parameter,
    value: f64,
) -> remus_operations::feature_model::FeatureEditResult {
    let reading = feature_at(t, s, face).unwrap();
    edit_feature(
        t,
        s,
        &FeatureEditSpec {
            face,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::SetParameter { parameter, value },
        },
    )
    .unwrap_or_else(|e| panic!("{:?} {parameter} -> {value}: {e}", reading.kind))
}

fn delete(t: &mut Topology, s: SolidId, face: FaceId) -> SolidId {
    let reading = feature_at(t, s, face).unwrap();
    let result = edit_feature(
        t,
        s,
        &FeatureEditSpec {
            face,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::Delete,
        },
    )
    .unwrap_or_else(|e| panic!("delete {:?}: {e}", reading.kind));
    assert!(matches!(result.route, FeatureEditRoute::DeleteFaces(_)));
    result.solid
}

#[test]
fn deletes_features() {
    let blank = native_volume(block);
    let (mut t, s) = through_hole_part();
    let face = cylinder_at(&t, s, 30.0, 30.0, 5.0);
    let r = delete(&mut t, s, face);
    assert_matches_twin(&t, r, blank, "delete through hole");

    let (mut t, s) = pocket_part();
    let face = pocket_floor(&t, s);
    let r = delete(&mut t, s, face);
    assert_matches_twin(&t, r, blank, "delete pocket");

    let (mut t, s) = boss_part();
    let face = cylinder_at(&t, s, 70.0, 30.0, 8.0);
    let r = delete(&mut t, s, face);
    assert_matches_twin(&t, r, blank, "delete boss");

    let (mut t, s) = imported(|t| {
        let b = block(t);
        fillet(t, b, TOP_FRONT_EDGE, 3.0)
    });
    let band = face_where(&t, s, |surface| matches!(surface, FaceSurface::Cylinder(_)));
    let r = delete(&mut t, s, band);
    assert_matches_twin(&t, r, blank, "delete fillet");
}

#[test]
fn edits_blend_sizes() {
    let (mut t, s) = imported(|t| {
        let b = block(t);
        chamfer(t, b, TOP_FRONT_EDGE, 2.0)
    });
    let band = plane_in(
        &t,
        s,
        Vec3::new(0.0, -1.0, 1.0).normalize().unwrap(),
        Region([-0.1, -0.1, 17.9], [100.1, 2.1, 20.1]),
    );
    let edited = set(&mut t, s, band, Parameter::Distance, 3.0);
    assert_eq!(edited.route, FeatureEditRoute::ResizeBlend);
    assert_eq!(edited.quality, FeatureQuality::Exact);
    let twin = native_volume(|t| {
        let b = block(t);
        chamfer(t, b, TOP_FRONT_EDGE, 3.0)
    });
    assert_matches_twin(&t, edited.solid, twin, "chamfer 2 -> 3");

    let (mut t, s) = imported(|t| {
        let b = block(t);
        fillet(t, b, TOP_FRONT_EDGE, 3.0)
    });
    let band = face_where(&t, s, |surface| matches!(surface, FaceSurface::Cylinder(_)));
    let edited = set(&mut t, s, band, Parameter::Radius, 5.0);
    let twin = native_volume(|t| {
        let b = block(t);
        fillet(t, b, TOP_FRONT_EDGE, 5.0)
    });
    assert_matches_twin(&t, edited.solid, twin, "fillet 3 -> 5");
}

#[test]
fn edits_axial_radii() {
    let (mut t, s) = through_hole_part();
    let face = cylinder_at(&t, s, 30.0, 30.0, 5.0);
    let edited = set(&mut t, s, face, Parameter::Radius, 7.0);
    assert_eq!(edited.route, FeatureEditRoute::ResizeCylindricalFace);
    let twin = native_volume(|t| holed(t, 30.0, 30.0, -1.0, 7.0));
    assert_matches_twin(&t, edited.solid, twin, "through hole 5 -> 7");

    let (mut t, s) = boss_part();
    let face = cylinder_at(&t, s, 70.0, 30.0, 8.0);
    let edited = set(&mut t, s, face, Parameter::Radius, 10.0);
    let twin = native_volume(|t| bosses(t, &[(70.0, 30.0)], 10.0, 10.0));
    assert_matches_twin(&t, edited.solid, twin, "boss 8 -> 10");

    let (mut t, s) = imported(|t| counterbore(t, 7.0, 5.0));
    let face = cylinder_at(&t, s, 30.0, 30.0, 7.0);
    let edited = set(&mut t, s, face, Parameter::StageRadius(0), 8.0);
    let twin = native_volume(|t| counterbore(t, 8.0, 5.0));
    assert_matches_twin(&t, edited.solid, twin, "counterbore 7 -> 8");
}

#[test]
fn edits_depths_heights_and_widths() {
    let (mut t, s) = blind_hole_part();
    let face = plane_in(&t, s, UP, FLOOR_AT_12);
    let edited = set(&mut t, s, face, Parameter::Depth, 11.0);
    assert_eq!(edited.route, FeatureEditRoute::MoveFaces);
    let twin = native_volume(|t| holed(t, 30.0, 30.0, 9.0, 5.0));
    assert_matches_twin(&t, edited.solid, twin, "blind depth 8 -> 11");

    let (mut t, s) = boss_part();
    let face = cylinder_at(&t, s, 70.0, 30.0, 8.0);
    let edited = set(&mut t, s, face, Parameter::Height, 15.0);
    let twin = native_volume(|t| bosses(t, &[(70.0, 30.0)], 8.0, 15.0));
    assert_matches_twin(&t, edited.solid, twin, "boss height 10 -> 15");

    let (mut t, s) = pocket_part();
    let face = pocket_floor(&t, s);
    let edited = set(&mut t, s, face, Parameter::Depth, 8.0);
    let twin = native_volume(|t| pockets(t, &[(35.0, 20.0)], 30.0, 20.0, 8.0));
    assert_matches_twin(&t, edited.solid, twin, "pocket depth 6 -> 8");

    let (mut t, s) = pocket_part();
    let face = pocket_floor(&t, s);
    let edited = set(&mut t, s, face, Parameter::Width, 24.0);
    let twin = native_volume(|t| pockets(t, &[(35.0, 20.0)], 30.0, 24.0, 6.0));
    assert_matches_twin(&t, edited.solid, twin, "pocket width 20 -> 24");

    let (mut t, s) = pad_part();
    let face = pad_cap(&t, s);
    let edited = set(&mut t, s, face, Parameter::Height, 12.0);
    let twin = native_volume(|t| pads(t, &[(40.0, 20.0)], 20.0, 20.0, 12.0));
    assert_matches_twin(&t, edited.solid, twin, "pad height 8 -> 12");

    let (mut t, s) = slot_part();
    let face = slot_floor(&t, s);
    let edited = set(&mut t, s, face, Parameter::Width, 12.0);
    let twin = native_volume(|t| slot(t, 25.0, 12.0, 10.0));
    assert_matches_twin(&t, edited.solid, twin, "slot width 10 -> 12");
}

// ── Move, copy, pattern ─────────────────────────────────────────────────

fn transfer(
    t: &mut Topology,
    s: SolidId,
    face: FaceId,
    edit: FeatureEdit,
) -> (SolidId, FeatureReading) {
    let reading = feature_at(t, s, face).unwrap();
    let result = edit_feature(
        t,
        s,
        &FeatureEditSpec {
            face,
            expect: FeatureExpectation::of(&reading),
            edit: edit.clone(),
        },
    )
    .unwrap_or_else(|e| panic!("{:?} {edit:?}: {e}", reading.kind));
    assert_eq!(result.route, FeatureEditRoute::Boolean);
    assert_eq!(result.quality, FeatureQuality::Exact);
    (result.solid, result.reading)
}

/// The feature's probe reads `inside` at each translation of it.
fn assert_probes(
    t: &Topology,
    s: SolidId,
    reading: &FeatureReading,
    at: &[Vec3],
    side: PointClassification,
    what: &str,
) {
    let probe = reading.probe.unwrap();
    let points: Vec<Point3> = at.iter().map(|&v| probe + v).collect();
    assert!(
        classes(t, s, &points).iter().all(|&c| c == side),
        "{what}: {points:?} not all {side:?}"
    );
}

fn feature_side(reading: &FeatureReading) -> (PointClassification, PointClassification) {
    match reading.kind {
        FeatureKind::Boss | FeatureKind::Pad => {
            (PointClassification::Inside, PointClassification::Outside)
        }
        _ => (PointClassification::Outside, PointClassification::Inside),
    }
}

fn assert_moved(
    (mut t, s): (Topology, SolidId),
    face: impl Fn(&Topology, SolidId) -> FaceId,
    translation: Vec3,
    twin: f64,
    what: &str,
) {
    let seed = face(&t, s);
    let (centre, tag) = (
        face_centre(&t, seed),
        t.face(seed).unwrap().surface().type_tag(),
    );
    let (moved, reading) = transfer(&mut t, s, seed, FeatureEdit::Move { translation });
    assert_matches_twin(&t, moved, twin, what);
    let (feature, material) = feature_side(&reading);
    assert_probes(&t, moved, &reading, &[translation], feature, what);
    assert_probes(
        &t,
        moved,
        &reading,
        &[Vec3::new(0.0, 0.0, 0.0)],
        material,
        what,
    );
    // The moved feature reads as the same feature at its new place.
    let again = feature_at(
        &t,
        moved,
        nearest_face(&t, moved, centre + translation, tag),
    )
    .unwrap();
    assert_eq!(again.kind, reading.kind, "{what}");
}

/// The centre of `face`'s vertices.
fn face_centre(t: &Topology, face: FaceId) -> Vec3 {
    let vertices = remus_topology::explorer::face_vertices(t, face).unwrap();
    let mut centre = Vec3::new(0.0, 0.0, 0.0);
    for &v in &vertices {
        centre += point_of(t.vertex(v).unwrap().point());
    }
    centre * (1.0 / vertices.len().max(1) as f64)
}

/// The face of `s` with surface type `tag` whose vertex centre lies nearest
/// `target`.
fn nearest_face(t: &Topology, s: SolidId, target: Vec3, tag: &str) -> FaceId {
    let mut best: Option<(FaceId, f64)> = None;
    for f in solid_faces(t, s).unwrap() {
        if t.face(f).unwrap().surface().type_tag() != tag {
            continue;
        }
        let distance = (face_centre(t, f) - target).length();
        if best.is_none_or(|(_, d)| distance < d) {
            best = Some((f, distance));
        }
    }
    best.expect("a face").0
}

#[test]
fn moves_holes_and_bosses() {
    assert_moved(
        through_hole_part(),
        |t, s| cylinder_at(t, s, 30.0, 30.0, 5.0),
        Vec3::new(25.0, 5.0, 0.0),
        native_volume(|t| holed(t, 55.0, 35.0, -1.0, 5.0)),
        "move through hole",
    );
    assert_moved(
        blind_hole_part(),
        |t, s| plane_in(t, s, UP, FLOOR_AT_12),
        Vec3::new(40.0, -10.0, 0.0),
        native_volume(|t| holed(t, 70.0, 20.0, 12.0, 5.0)),
        "move blind hole",
    );
    assert_moved(
        boss_part(),
        |t, s| cylinder_at(t, s, 70.0, 30.0, 8.0),
        Vec3::new(-40.0, 10.0, 0.0),
        native_volume(|t| bosses(t, &[(30.0, 40.0)], 8.0, 10.0)),
        "move boss",
    );
}

#[test]
fn moves_pockets_pads_and_slots() {
    assert_moved(
        pocket_part(),
        pocket_floor,
        Vec3::new(-25.0, 10.0, 0.0),
        native_volume(|t| pockets(t, &[(10.0, 30.0)], 30.0, 20.0, 6.0)),
        "move pocket",
    );
    assert_moved(
        pad_part(),
        pad_cap,
        Vec3::new(30.0, -15.0, 0.0),
        native_volume(|t| pads(t, &[(70.0, 5.0)], 20.0, 20.0, 8.0)),
        "move pad",
    );
    assert_moved(
        slot_part(),
        slot_floor,
        Vec3::new(0.0, 15.0, 0.0),
        native_volume(|t| slot(t, 40.0, 10.0, 10.0)),
        "move slot",
    );
}

fn assert_copied(
    (mut t, s): (Topology, SolidId),
    face: impl Fn(&Topology, SolidId) -> FaceId,
    translations: &[Vec3],
    twin: f64,
    what: &str,
) {
    let seed = face(&t, s);
    let (centre, tag) = (
        face_centre(&t, seed),
        t.face(seed).unwrap().surface().type_tag(),
    );
    let edit = if let [single] = translations {
        FeatureEdit::Copy {
            translation: *single,
        }
    } else {
        FeatureEdit::Pattern {
            translations: translations.to_vec(),
        }
    };
    let (copied, reading) = transfer(&mut t, s, seed, edit);
    assert_matches_twin(&t, copied, twin, what);
    let (feature, _) = feature_side(&reading);
    let mut at = vec![Vec3::new(0.0, 0.0, 0.0)];
    at.extend_from_slice(translations);
    assert_probes(&t, copied, &reading, &at, feature, what);
    // The original and every instance read as the same feature.
    for &offset in &at {
        let found = feature_at(&t, copied, nearest_face(&t, copied, centre + offset, tag)).unwrap();
        assert_eq!(found.kind, reading.kind, "{what}: instance at {offset:?}");
    }
}

#[test]
fn copies_and_patterns_holes_and_bosses() {
    let x = |dx: f64| Vec3::new(dx, 0.0, 0.0);
    assert_copied(
        through_hole_part(),
        |t, s| cylinder_at(t, s, 30.0, 30.0, 5.0),
        &[x(15.0), x(30.0), x(45.0)],
        native_volume(|t| {
            holes(
                t,
                &[(30.0, 30.0), (45.0, 30.0), (60.0, 30.0), (75.0, 30.0)],
                -1.0,
                5.0,
            )
        }),
        "pattern through hole",
    );
    assert_copied(
        through_hole_part(),
        |t, s| cylinder_at(t, s, 30.0, 30.0, 5.0),
        &[Vec3::new(40.0, 15.0, 0.0)],
        native_volume(|t| holes(t, &[(30.0, 30.0), (70.0, 45.0)], -1.0, 5.0)),
        "copy through hole",
    );
    assert_copied(
        blind_hole_part(),
        |t, s| plane_in(t, s, UP, FLOOR_AT_12),
        &[x(15.0), x(30.0), x(45.0)],
        native_volume(|t| {
            holes(
                t,
                &[(30.0, 30.0), (45.0, 30.0), (60.0, 30.0), (75.0, 30.0)],
                12.0,
                5.0,
            )
        }),
        "pattern blind hole",
    );
    assert_copied(
        blind_hole_part(),
        |t, s| plane_in(t, s, UP, FLOOR_AT_12),
        &[Vec3::new(0.0, -18.0, 0.0)],
        native_volume(|t| holes(t, &[(30.0, 30.0), (30.0, 12.0)], 12.0, 5.0)),
        "copy blind hole",
    );
    assert_copied(
        boss_part(),
        |t, s| cylinder_at(t, s, 70.0, 30.0, 8.0),
        &[x(-20.0), x(-40.0), x(-60.0)],
        native_volume(|t| {
            bosses(
                t,
                &[(70.0, 30.0), (50.0, 30.0), (30.0, 30.0), (10.0, 30.0)],
                8.0,
                10.0,
            )
        }),
        "pattern boss",
    );
    assert_copied(
        boss_part(),
        |t, s| cylinder_at(t, s, 70.0, 30.0, 8.0),
        &[Vec3::new(-50.0, 15.0, 0.0)],
        native_volume(|t| bosses(t, &[(70.0, 30.0), (20.0, 45.0)], 8.0, 10.0)),
        "copy boss",
    );
}

#[test]
fn copies_and_patterns_pockets_and_pads() {
    assert_copied(
        pocket_part(),
        pocket_floor,
        &[Vec3::new(-34.0, 0.0, 0.0)],
        native_volume(|t| pockets(t, &[(35.0, 20.0), (1.0, 20.0)], 30.0, 20.0, 6.0)),
        "copy pocket",
    );
    assert_copied(
        pad_part(),
        pad_cap,
        &[Vec3::new(-35.0, 0.0, 0.0), Vec3::new(35.0, 0.0, 0.0)],
        native_volume(|t| {
            pads(
                t,
                &[(40.0, 20.0), (5.0, 20.0), (75.0, 20.0)],
                20.0,
                20.0,
                8.0,
            )
        }),
        "pattern pad",
    );
    assert_copied(
        pad_part(),
        pad_cap,
        &[Vec3::new(35.0, 15.0, 0.0)],
        native_volume(|t| pads(t, &[(40.0, 20.0), (75.0, 35.0)], 20.0, 20.0, 8.0)),
        "copy pad",
    );
}

// ── Refusals ────────────────────────────────────────────────────────────

fn refused(
    t: &mut Topology,
    s: SolidId,
    face: FaceId,
    expect: FeatureExpectation,
    edit: FeatureEdit,
) -> FeatureEditError {
    let before = arena_state(t, s);
    let error = edit_feature(t, s, &FeatureEditSpec { face, expect, edit }).unwrap_err();
    assert_eq!(arena_state(t, s), before, "{error}");
    match error {
        OperationsError::FeatureEdit(error) => error,
        other => panic!("not a feature refusal: {other}"),
    }
}

#[test]
fn refuses_with_the_arena_unchanged() {
    let (mut t, s) = through_hole_part();
    let hole = cylinder_at(&t, s, 30.0, 30.0, 5.0);
    let reading = feature_at(&t, s, hole).unwrap();
    let expect = FeatureExpectation::of(&reading);

    // A stale radius, and a stale kind.
    let mut stale = expect.clone();
    stale.parameters[0].1 = 5.5;
    let error = refused(&mut t, s, hole, stale, FeatureEdit::Delete);
    assert!(matches!(error, FeatureEditError::Stale { .. }), "{error}");
    let error = refused(
        &mut t,
        s,
        hole,
        FeatureExpectation {
            kind: FeatureKind::BlindHole,
            parameters: Vec::new(),
        },
        FeatureEdit::Delete,
    );
    assert!(matches!(error, FeatureEditError::Stale { .. }), "{error}");

    // A move off the block, and a pattern instance onto the hole itself.
    let error = refused(
        &mut t,
        s,
        hole,
        expect.clone(),
        FeatureEdit::Move {
            translation: Vec3::new(68.0, 0.0, 0.0),
        },
    );
    assert!(
        matches!(error, FeatureEditError::Collision { .. }),
        "{error}"
    );
    let error = refused(
        &mut t,
        s,
        hole,
        expect.clone(),
        FeatureEdit::Pattern {
            translations: vec![Vec3::new(20.0, 0.0, 0.0), Vec3::new(24.0, 0.0, 0.0)],
        },
    );
    assert!(
        matches!(error, FeatureEditError::Collision { instance: 2, .. }),
        "{error}"
    );
    assert_eq!(error.refusal_kind(), remus_operations::RefusalKind::Limit);

    // A parameter the feature does not have, and a bad value.
    let error = refused(
        &mut t,
        s,
        hole,
        expect.clone(),
        FeatureEdit::SetParameter {
            parameter: Parameter::Height,
            value: 3.0,
        },
    );
    assert!(
        matches!(error, FeatureEditError::UnknownParameter { .. }),
        "{error}"
    );
    let error = refused(
        &mut t,
        s,
        hole,
        expect,
        FeatureEdit::SetParameter {
            parameter: Parameter::Radius,
            value: -1.0,
        },
    );
    assert!(
        matches!(error, FeatureEditError::InvalidValue { .. }),
        "{error}"
    );

    // A face of another solid.
    let other = block(&mut t);
    let foreign = plane_in(
        &t,
        other,
        UP,
        Region([-0.1, -0.1, 19.9], [100.1, 60.1, 20.1]),
    );
    let before = arena_state(&t, s);
    let error = edit_feature(
        &mut t,
        s,
        &FeatureEditSpec {
            face: foreign,
            expect: FeatureExpectation {
                kind: FeatureKind::Faces,
                parameters: Vec::new(),
            },
            edit: FeatureEdit::Delete,
        },
    )
    .unwrap_err();
    assert_eq!(arena_state(&t, s), before);
    assert!(
        matches!(
            error,
            OperationsError::FeatureEdit(FeatureEditError::ForeignFace { .. })
        ),
        "{error}"
    );
    assert!(matches!(
        feature_at(&t, s, foreign),
        Err(OperationsError::FeatureEdit(
            FeatureEditError::ForeignFace { .. }
        ))
    ));
}

#[test]
fn refuses_moves_of_blends_and_face_sets() {
    let (mut t, s) = imported(|t| {
        let b = block(t);
        fillet(t, b, TOP_FRONT_EDGE, 3.0)
    });
    let band = face_where(&t, s, |surface| matches!(surface, FaceSurface::Cylinder(_)));
    let expect = FeatureExpectation::of(&feature_at(&t, s, band).unwrap());
    let error = refused(
        &mut t,
        s,
        band,
        expect,
        FeatureEdit::Move {
            translation: Vec3::new(5.0, 0.0, 0.0),
        },
    );
    assert!(
        matches!(error, FeatureEditError::UnsupportedEdit { .. }),
        "{error}"
    );

    let (mut t, s) = imported(|t| {
        let b = block(t);
        let ball = make_sphere(t, 8.0, 8).unwrap();
        transform_solid(t, ball, &Mat4::translation(50.0, 30.0, 20.0)).unwrap();
        cut(t, b, ball)
    });
    let dimple = face_where(&t, s, |surface| matches!(surface, FaceSurface::Sphere(_)));
    let expect = FeatureExpectation::of(&feature_at(&t, s, dimple).unwrap());
    let error = refused(
        &mut t,
        s,
        dimple,
        expect.clone(),
        FeatureEdit::Copy {
            translation: Vec3::new(20.0, 0.0, 0.0),
        },
    );
    assert!(
        matches!(error, FeatureEditError::UnsupportedEdit { .. }),
        "{error}"
    );
    let error = refused(
        &mut t,
        s,
        dimple,
        expect,
        FeatureEdit::SetParameter {
            parameter: Parameter::Radius,
            value: 6.0,
        },
    );
    assert!(
        matches!(error, FeatureEditError::UnknownParameter { .. }),
        "{error}"
    );
}

#[test]
fn reports_not_editable_reasons() {
    // A countersink's cone stage is read but not resized.
    let (t, s) = imported(|t| {
        let b = holed(t, 30.0, 30.0, -1.0, 4.0);
        let cone = remus_operations::primitives::make_cone(t, 4.0, 9.0, 5.0).unwrap();
        transform_solid(t, cone, &Mat4::translation(30.0, 30.0, 16.0)).unwrap();
        cut(t, b, cone)
    });
    let reading = feature_at(&t, s, cylinder_at(&t, s, 30.0, 30.0, 4.0)).unwrap();
    assert_eq!(
        reading.kind,
        FeatureKind::Countersink,
        "{:?}",
        reading.feature
    );
    assert!(matches!(
        reading
            .parameter(Parameter::StageRadius(0))
            .unwrap()
            .editable,
        Editability::NotEditable(_)
    ));
    assert!(editable(&reading, Parameter::StageRadius(1)));
    assert_near(
        value(&reading, Parameter::StageDepth(0)),
        4.0,
        "countersink depth",
    );
    // Its cone stage refuses a resize with the arena unchanged.
    let mut t = t;
    let face = cylinder_at(&t, s, 30.0, 30.0, 4.0);
    let error = refused(
        &mut t,
        s,
        face,
        FeatureExpectation::of(&reading),
        FeatureEdit::SetParameter {
            parameter: Parameter::StageRadius(0),
            value: 9.0,
        },
    );
    assert!(
        matches!(error, FeatureEditError::NotEditable { .. }),
        "{error}"
    );
}
