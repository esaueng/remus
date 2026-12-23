//! Filleting the foot of a post standing on a plate: two concave foot edges
//! meeting under the post's sharp convex vertical edge.
//!
//! This is how an AI agent most often asks for a "rounded joint", and both
//! engines refused it:
//!
//! ```text
//! fillet_rolling_ball: PostconditionFailed: shell has 20 free (boundary) edges
//! fillet_v2:           UnsupportedVertexBlend { stripes: 2 }
//! ```
//!
//! With both walls square to the plate, the ball rolling along either foot
//! edge wraps round the post's vertical edge while it keeps touching the
//! plate, so the corner is a horn torus about that edge (major and minor
//! radius `r`), and each concave band runs all the way to the vertex. Every
//! case is held to:
//!
//! * the closed-form added volume: `(1 − π/4)·r²` per unit length of each
//!   rounded edge, and `β·r³·(5/6 − π/4)` per corner, `β` the post's
//!   exterior angle there (`2π` summed round a whole convex post);
//! * strict validation;
//! * a closed manifold display mesh, whose volume agrees with the B-rep's;
//! * material probes: inside the added material near each corner and along
//!   each band, outside just past the blend surfaces;
//! * the face census: one horn torus per qualified corner, one exact
//!   cylinder per rounded edge, planes otherwise.
//!
//! Corners outside the cell (a leaning wall, a radius the post or plate
//! cannot take) keep their refusal, with the arena left as it was.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::classify_point_robust;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::extrude::extrude;
use remus_operations::measure::{face_area, solid_volume};
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{TriangleMesh, tessellate_solid, welded_mesh_quality};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

/// Plate thickness and post height in part units (scaled with the part).
const PLATE: [f64; 3] = [60.0, 40.0, 5.0];
const POST_HEIGHT: f64 = 30.0;

/// A part: the body, its rigid placement, and its scale.
struct Part {
    topo: Topology,
    body: SolidId,
    scale: f64,
    place: Mat4,
}

impl Part {
    fn world(&self, local: Point3) -> Point3 {
        self.place.mul_point(local)
    }
}

/// A prism post on the outline `footprint` (counter-clockwise from above, in
/// part units at scale 1) standing on the plate, placed rigidly by `place`
/// after both are fused.
fn post_on_plate(footprint: &[(f64, f64)], scale: f64, place: Mat4) -> Part {
    let mut topo = Topology::new();
    let plate = make_box(
        &mut topo,
        PLATE[0] * scale,
        PLATE[1] * scale,
        PLATE[2] * scale,
    )
    .unwrap();
    let outline: Vec<Point3> = footprint
        .iter()
        .map(|&(x, y)| Point3::new(x * scale, y * scale, PLATE[2] * scale))
        .collect();
    let wire = make_polygon_wire(&mut topo, &outline, 1e-7 * scale).unwrap();
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: PLATE[2] * scale,
        },
    ));
    let post = extrude(
        &mut topo,
        face,
        Vec3::new(0.0, 0.0, 1.0),
        POST_HEIGHT * scale,
    )
    .unwrap();
    let body = fuse_solids(&mut topo, &[plate, post]).unwrap();
    transform_solid(&mut topo, body, &place).unwrap();
    Part {
        topo,
        body,
        scale,
        place,
    }
}

fn square_post() -> Vec<(f64, f64)> {
    vec![(25.0, 15.0), (35.0, 15.0), (35.0, 25.0), (25.0, 25.0)]
}

/// The plate-level edges of the post's footprint whose ends both satisfy
/// `keep` (read in the part's local frame at scale 1).
fn foot_edges(part: &Part, footprint: &[(f64, f64)], keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let unplace = part.place.inverse().unwrap();
    let local = |p: Point3| {
        let q = unplace.mul_point(p);
        Point3::new(q.x() / part.scale, q.y() / part.scale, q.z() / part.scale)
    };
    let on_outline = |p: Point3| {
        footprint.iter().enumerate().any(|(i, &a)| {
            let b = footprint[(i + 1) % footprint.len()];
            let (ax, ay, bx, by) = (a.0, a.1, b.0, b.1);
            let (dx, dy) = (bx - ax, by - ay);
            let t = ((p.x() - ax) * dx + (p.y() - ay) * dy) / (dx * dx + dy * dy);
            let (cx, cy) = (ax + dx * t, ay + dy * t);
            (-1e-9..=1.0 + 1e-9).contains(&t) && (p.x() - cx).hypot(p.y() - cy) < 1e-6
        })
    };
    solid_edges(&part.topo, part.body)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let edge = part.topo.edge(e).unwrap();
            let a = local(part.topo.vertex(edge.start()).unwrap().point());
            let b = local(part.topo.vertex(edge.end()).unwrap().point());
            [a, b]
                .iter()
                .all(|p| (p.z() - PLATE[2]).abs() < 1e-6 && on_outline(*p) && keep(*p))
        })
        .collect()
}

/// A foot corner in the part's local frame at scale 1: the vertex and the
/// outward normals of its two walls.
#[derive(Clone, Copy)]
struct Corner {
    vertex: (f64, f64),
    walls: [(f64, f64); 2],
}

impl Corner {
    /// The exterior angle `β` between the walls' outward normals.
    fn sweep(&self) -> f64 {
        let [a, b] = self.walls;
        (a.0 * b.1 - a.1 * b.0).abs().atan2(a.0 * b.0 + a.1 * b.1)
    }
}

/// The corners of a convex footprint with both foot edges selected.
fn corners(footprint: &[(f64, f64)], selected: impl Fn(usize) -> bool) -> Vec<Corner> {
    let n = footprint.len();
    let outward = |i: usize| {
        let (a, b) = (footprint[i], footprint[(i + 1) % n]);
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let len = dx.hypot(dy);
        (dy / len, -dx / len)
    };
    (0..n)
        .filter(|&i| selected((i + n - 1) % n) && selected(i))
        .map(|i| Corner {
            vertex: footprint[i],
            walls: [outward((i + n - 1) % n), outward(i)],
        })
        .collect()
}

/// The closed-form material a fillet of radius `r` (scale 1) adds: each
/// rounded edge over its whole length, and each foot corner.
fn added_volume(r: f64, rounded_length: f64, corners: &[Corner]) -> f64 {
    let sweeps: f64 = corners.iter().map(Corner::sweep).sum();
    (1.0 - PI / 4.0) * r * r * rounded_length + sweeps * r.powi(3) * (5.0 / 6.0 - PI / 4.0)
}

/// The volume a closed mesh encloses, summed about one of its own vertices
/// so a part far from the origin does not cancel away its digits.
fn mesh_volume(mesh: &TriangleMesh) -> f64 {
    let origin = mesh.positions[0];
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize] - origin);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn classify(part: &Part, solid: SolidId, local: Point3) -> PointClassification {
    let p = Point3::new(
        local.x() * part.scale,
        local.y() * part.scale,
        local.z() * part.scale,
    );
    classify_point(
        &part.topo,
        solid,
        part.world(p),
        &ClassifyOptions::default(),
    )
    .unwrap()
}

/// The same point through the robust classifier, which reads the display
/// mesh's winding number away from the boundary.
fn classify_robust(part: &Part, solid: SolidId, local: Point3) -> PointClassification {
    let s = part.scale;
    let p = part.world(Point3::new(local.x() * s, local.y() * s, local.z() * s));
    match classify_point_robust(&part.topo, solid, p, 1e-3 * s, 1e-7 * s).unwrap() {
        remus_operations::classify::PointClassification::Inside => PointClassification::Inside,
        remus_operations::classify::PointClassification::Outside => PointClassification::Outside,
        remus_operations::classify::PointClassification::OnBoundary => {
            PointClassification::OnBoundary
        }
    }
}

/// Every check of a built foot fillet. `edges` and `corners` say what was
/// rounded; `rounded_length` is the selected edges' total length (scale 1).
#[allow(clippy::too_many_arguments)]
fn assert_foot_fillet(
    part: &Part,
    result: SolidId,
    before: f64,
    r: f64,
    rounded_length: f64,
    edges: &[EdgeId],
    corners: &[Corner],
    what: &str,
) {
    let s = part.scale;
    let topo = &part.topo;

    // Closed-form added material.
    let expected = added_volume(r, rounded_length, corners) * s.powi(3);
    let after = solid_volume(topo, result, 1e-3 * s).unwrap();
    let added = after - before;
    eprintln!(
        "{what}: added volume {added:.12e}, closed form {expected:.12e}, \
         difference {:.3e}",
        added - expected
    );
    assert!(
        (added - expected).abs() <= 1e-9 * after.abs(),
        "{what}: added {added}, closed form {expected}"
    );

    // Strict validation.
    let report = validate_solid(topo, result).unwrap();
    assert!(report.is_valid(), "{what}: invalid: {:?}", report.issues);

    // Closed manifold display meshes enclosing the B-rep's volume.
    for deflection in [0.1 * s, 0.01 * s] {
        let mesh = tessellate_solid(topo, result, deflection).unwrap();
        let quality = welded_mesh_quality(&mesh);
        assert_eq!(
            quality.boundary_edges, 0,
            "{what}: open mesh at {deflection}"
        );
        assert_eq!(
            quality.non_manifold_edges, 0,
            "{what}: non-manifold mesh at {deflection}"
        );
        let enclosed = mesh_volume(&mesh);
        assert!(
            (enclosed - after).abs() <= 2e-3 * after,
            "{what}: mesh encloses {enclosed} at {deflection}, B-rep {after}"
        );
    }

    // Census: a horn torus per corner, an exact cylinder per rounded edge.
    let mut tori = 0;
    let mut cylinders = 0;
    for f in solid_faces(topo, result).unwrap() {
        let face = topo.face(f).unwrap();
        match face.surface() {
            FaceSurface::Plane { .. } => {}
            FaceSurface::Cylinder(c) => {
                assert!(
                    (c.radius() - r * s).abs() <= 1e-9 * s,
                    "{what}: band radius"
                );
                cylinders += 1;
            }
            FaceSurface::Torus(t) => {
                assert!(
                    (t.major_radius() - r * s).abs() <= 1e-9 * s,
                    "{what}: major"
                );
                assert!(
                    (t.minor_radius() - r * s).abs() <= 1e-9 * s,
                    "{what}: minor"
                );
                assert!(face.is_reversed(), "{what}: corner torus faces the ball");
                // Three arcs: two meridian quarters meeting at the apex, and
                // the base arc.
                let wire = topo.wire(face.outer_wire()).unwrap();
                assert_eq!(wire.edges().len(), 3, "{what}: corner boundary");
                for oe in wire.edges() {
                    assert!(
                        matches!(topo.edge(oe.edge()).unwrap().curve(), EdgeCurve::Circle(_)),
                        "{what}: corner boundary is not circular"
                    );
                }
                tori += 1;
            }
            other => panic!("{what}: unexpected {} face", other.type_tag()),
        }
    }
    assert_eq!(
        tori,
        corners.len(),
        "{what}: one horn torus per foot corner"
    );
    // Each corner patch is the window `[0, β] × [π, 3π/2]` of its horn
    // torus, of area `r² β (π/2 − 1)`.
    let sweeps: f64 = corners.iter().map(Corner::sweep).sum();
    let expected_area = r * r * s * s * sweeps * (PI / 2.0 - 1.0);
    let torus_area: f64 = solid_faces(topo, result)
        .unwrap()
        .into_iter()
        .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
        .map(|f| face_area(topo, f, 1e-3 * s).unwrap())
        .sum();
    eprintln!(
        "{what}: corner area {torus_area:.12e}, closed form {expected_area:.12e}, \
         difference {:.3e}",
        torus_area - expected_area
    );
    assert!(
        (torus_area - expected_area).abs() <= 1e-6 * expected_area,
        "{what}: corner area {torus_area}, closed form {expected_area}"
    );
    assert_eq!(cylinders, edges.len(), "{what}: one exact band per edge");

    // Material probes at every corner: in the added material near the
    // vertex, in the ball's air just past the torus, and both along each
    // wall's band one radius from the corner.
    let z0 = PLATE[2];
    for corner in corners {
        let (vx, vy) = corner.vertex;
        let [a, b] = corner.walls;
        let (bx, by) = (a.0 + b.0, a.1 + b.1);
        let bl = bx.hypot(by);
        let bisector = (bx / bl, by / bl);
        let at = |out: (f64, f64), reach: f64, up: f64| {
            Point3::new(vx + out.0 * reach, vy + out.1 * reach, z0 + up)
        };
        let probes = [
            (
                at(bisector, 0.15 * r, 0.15 * r),
                PointClassification::Inside,
            ),
            (at(bisector, 0.5 * r, 0.5 * r), PointClassification::Outside),
            (at(bisector, 0.3 * r, 0.05 * r), PointClassification::Inside),
            (at(bisector, 0.05 * r, 0.3 * r), PointClassification::Inside),
            (
                at(bisector, 1.1 * r, 0.05 * r),
                PointClassification::Outside,
            ),
        ];
        for (p, want) in probes {
            assert_eq!(
                classify(part, result, p),
                want,
                "{what}: corner probe {p:?}"
            );
            assert_eq!(
                classify_robust(part, result, p),
                want,
                "{what}: corner probe {p:?} (robust)"
            );
        }
    }
    // The post and plate interiors stay material, the air above the plate
    // far from the post stays air.
    assert_eq!(
        classify(part, result, Point3::new(5.0, 5.0, 2.5)),
        PointClassification::Inside,
        "{what}: plate"
    );
    assert_eq!(
        classify(part, result, Point3::new(5.0, 5.0, 10.0)),
        PointClassification::Outside,
        "{what}: air"
    );
}

/// Band probes at the middle of a foot edge from `a` to `b` whose wall's
/// outward normal is `out` (scale 1).
fn assert_band_probes(
    part: &Part,
    result: SolidId,
    a: (f64, f64),
    b: (f64, f64),
    out: (f64, f64),
    r: f64,
) {
    let mid = ((a.0 + b.0) * 0.5, (a.1 + b.1) * 0.5);
    let at = |reach: f64, up: f64| {
        Point3::new(mid.0 + out.0 * reach, mid.1 + out.1 * reach, PLATE[2] + up)
    };
    assert_eq!(
        classify(part, result, at(0.15 * r, 0.15 * r)),
        PointClassification::Inside
    );
    assert_eq!(
        classify(part, result, at(0.5 * r, 0.5 * r)),
        PointClassification::Outside
    );
}

fn edge_length_sum(part: &Part, edges: &[EdgeId]) -> f64 {
    edges
        .iter()
        .map(|&e| {
            let edge = part.topo.edge(e).unwrap();
            let a = part.topo.vertex(edge.start()).unwrap().point();
            let b = part.topo.vertex(edge.end()).unwrap().point();
            (b - a).length() / part.scale
        })
        .sum()
}

#[allow(deprecated)]
fn rolling_ball(part: &mut Part, edges: &[EdgeId], r: f64) -> SolidId {
    remus_operations::fillet::fillet_rolling_ball(&mut part.topo, part.body, edges, r * part.scale)
        .unwrap()
}

/// The whole square post, through the rolling-ball engine and the public
/// cascade, at a placement and scale.
fn whole_square_post(scale: f64, place: Mat4, what: &str) {
    let r = 2.0;
    let footprint = square_post();
    for through_cascade in [false, true] {
        let mut part = post_on_plate(&footprint, scale, place);
        let edges = foot_edges(&part, &footprint, |_| true);
        assert_eq!(edges.len(), 4, "{what}: foot edges");
        let before = solid_volume(&part.topo, part.body, 1e-3 * scale).unwrap();
        let result = if through_cascade {
            fillet_cascade(&mut part.topo, part.body, &edges, r * scale)
                .unwrap()
                .solid
        } else {
            rolling_ball(&mut part, &edges, r)
        };
        let what = format!("{what} (cascade: {through_cascade})");
        assert_foot_fillet(
            &part,
            result,
            before,
            r,
            40.0,
            &edges,
            &corners(&footprint, |_| true),
            &what,
        );
        let n = footprint.len();
        for i in 0..n {
            let (a, b) = (footprint[i], footprint[(i + 1) % n]);
            let len = (b.0 - a.0).hypot(b.1 - a.1);
            let out = ((b.1 - a.1) / len, -(b.0 - a.0) / len);
            assert_band_probes(&part, result, a, b, out, r);
        }
    }
}

/// Case 1: a post in the middle of a plate, all four foot edges, r = 2.
#[test]
fn square_post_all_four_foot_edges() {
    whole_square_post(1.0, Mat4::identity(), "square post");
}

/// The filleted part through the boolean engine, whose classifier reads the
/// corner tori: a pocket cut in the plate and the post's top cut off, each
/// removing its closed-form volume and leaving a valid, closed body.
#[test]
fn booleans_after_a_foot_fillet() {
    let footprint = square_post();
    let turned =
        Mat4::translation(1e4, -7e3, 2.5e3) * Mat4::rotation_z(0.7) * Mat4::rotation_x(0.3);
    for (place, what) in [(Mat4::identity(), "in place"), (turned, "moved and turned")] {
        let mut part = post_on_plate(&footprint, 1.0, place);
        let edges = foot_edges(&part, &footprint, |_| true);
        let filleted = fillet_cascade(&mut part.topo, part.body, &edges, 2.0)
            .unwrap()
            .solid;
        let mut volume = solid_volume(&part.topo, filleted, 1e-3).unwrap();
        let mut body = filleted;
        // A 4 × 4 × 2 pocket in the plate's corner, then the post above
        // z = 20 (the post rises to z = 35).
        for (lo, hi, removed) in [
            ([2.0, 2.0, 3.0], [6.0, 6.0, 6.0], 32.0),
            ([20.0, 10.0, 20.0], [40.0, 30.0, 40.0], 1500.0),
        ] {
            let tool =
                make_box(&mut part.topo, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
            transform_solid(
                &mut part.topo,
                tool,
                &(place * Mat4::translation(lo[0], lo[1], lo[2])),
            )
            .unwrap();
            body = boolean(&mut part.topo, BooleanOp::Cut, body, tool).unwrap();
            let after = solid_volume(&part.topo, body, 1e-3).unwrap();
            eprintln!(
                "boolean {what}: removed {:.12e}, closed form {removed:.12e}",
                volume - after
            );
            assert!(
                (volume - after - removed).abs() <= 1e-9 * volume,
                "boolean {what}: removed {}, closed form {removed}",
                volume - after
            );
            volume = after;
            let report = validate_solid(&part.topo, body).unwrap();
            assert!(report.is_valid(), "boolean {what}: {:?}", report.issues);
            let quality = welded_mesh_quality(&tessellate_solid(&part.topo, body, 0.05).unwrap());
            assert_eq!(quality.boundary_edges, 0, "boolean {what}: open mesh");
            assert_eq!(
                quality.non_manifold_edges, 0,
                "boolean {what}: non-manifold mesh"
            );
        }
        let tori = solid_faces(&part.topo, body)
            .unwrap()
            .into_iter()
            .filter(|&f| matches!(part.topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
            .count();
        assert_eq!(tori, 4, "boolean {what}: the corners survive the cuts");
        for corner in corners(&footprint, |_| true) {
            let (vx, vy) = corner.vertex;
            let [a, b] = corner.walls;
            let out = ((a.0 + b.0) * 0.5, (a.1 + b.1) * 0.5);
            let inside = Point3::new(vx + out.0 * 0.3, vy + out.1 * 0.3, PLATE[2] + 0.3);
            let air = Point3::new(vx + out.0, vy + out.1, PLATE[2] + 1.0);
            assert_eq!(
                classify(&part, body, inside),
                PointClassification::Inside,
                "{what}"
            );
            assert_eq!(
                classify(&part, body, air),
                PointClassification::Outside,
                "{what}"
            );
        }
    }
}

/// Case 2: two adjacent foot edges, one corner of the cell. The other two
/// ends of the bands run out against the post's other walls, each closed by
/// a planar facet in that wall's plane.
#[test]
fn square_post_two_adjacent_foot_edges() {
    let r = 2.0;
    let footprint = square_post();
    // The edges along y = 15 and x = 35, meeting at (35, 15).
    let keep = |p: Point3| (p.y() - 15.0).abs() < 1e-6 || (p.x() - 35.0).abs() < 1e-6;
    for through_cascade in [false, true] {
        let mut part = post_on_plate(&footprint, 1.0, Mat4::identity());
        let edges = foot_edges(&part, &footprint, keep);
        assert_eq!(edges.len(), 2);
        let before = solid_volume(&part.topo, part.body, 1e-3).unwrap();
        let result = if through_cascade {
            fillet_cascade(&mut part.topo, part.body, &edges, r)
                .unwrap()
                .solid
        } else {
            rolling_ball(&mut part, &edges, r)
        };
        let what = format!("two foot edges (cascade: {through_cascade})");
        assert_foot_fillet(
            &part,
            result,
            before,
            r,
            20.0,
            &edges,
            &corners(&footprint, |i| i == 0 || i == 1),
            &what,
        );
        assert_band_probes(&part, result, (25.0, 15.0), (35.0, 15.0), (0.0, -1.0), r);
        assert_band_probes(&part, result, (35.0, 15.0), (35.0, 25.0), (1.0, 0.0), r);
        // Over the two straight runs the bands replace two strips each.
        // At the corner a quarter horn torus replaces a quarter disk on
        // the plate. Each flush end adds one planar spandrel.
        let area = |s| {
            remus_operations::measure::solid_area_with_ruled_walls(&part.topo, s, 1e-4).unwrap()
        };
        let runs = 20.0 * r * (PI / 2.0 - 2.0);
        let corner = (PI / 2.0 * (PI / 2.0 - 1.0) - PI / 4.0) * r * r;
        let ends = 2.0 * (1.0 - PI / 4.0) * r * r;
        let change = area(result) - area(part.body);
        assert!((change - runs - corner - ends).abs() < 1e-8, "{what}");

        // Halfway up, the fill reaches (1 - √3/2)r radially. At 0.11r
        // along both axes a mitre would still be solid, the sweep is air.
        let probe = |d| Point3::new(35.0 + d * r, 15.0 - d * r, PLATE[2] + 0.5 * r);
        for (d, expected) in [
            (0.07, PointClassification::Inside),
            (0.11, PointClassification::Outside),
        ] {
            assert_eq!(classify(&part, result, probe(d)), expected, "{what}");
            assert_eq!(classify_robust(&part, result, probe(d)), expected, "{what}");
        }
        // Beyond each run-out end the plate stays sharp: no material is added
        // in front of the unselected walls.
        for p in [Point3::new(24.7, 20.0, 5.3), Point3::new(30.0, 25.3, 5.3)] {
            assert_eq!(
                classify(&part, result, p),
                PointClassification::Outside,
                "{what}"
            );
        }
    }
}

/// Case 3: a post flush with the plate's back edge, its three foot edges.
#[test]
fn post_at_plate_edge_three_foot_edges() {
    let r = 2.0;
    let footprint = vec![(25.0, 30.0), (35.0, 30.0), (35.0, 40.0), (25.0, 40.0)];
    let mut part = post_on_plate(&footprint, 1.0, Mat4::identity());
    // Every footprint edge but the one along the plate's back edge.
    let edges = foot_edges(&part, &footprint, |_| true)
        .into_iter()
        .filter(|&e| {
            let edge = part.topo.edge(e).unwrap();
            let a = part.topo.vertex(edge.start()).unwrap().point();
            let b = part.topo.vertex(edge.end()).unwrap().point();
            !((a.y() - 40.0).abs() < 1e-6 && (b.y() - 40.0).abs() < 1e-6)
        })
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), 3);
    let before = solid_volume(&part.topo, part.body, 1e-3).unwrap();
    let result = fillet_cascade(&mut part.topo, part.body, &edges, r)
        .unwrap()
        .solid;
    assert_foot_fillet(
        &part,
        result,
        before,
        r,
        30.0,
        &edges,
        &corners(&footprint, |i| i != 2),
        "post at the plate's edge",
    );
    assert_band_probes(&part, result, (25.0, 30.0), (35.0, 30.0), (0.0, -1.0), r);
    assert_band_probes(&part, result, (35.0, 30.0), (35.0, 40.0), (1.0, 0.0), r);
    assert_band_probes(&part, result, (25.0, 40.0), (25.0, 30.0), (-1.0, 0.0), r);
}

/// Case 4: posts whose corners are not square: an equilateral triangle
/// (exterior angle 120° at each corner) and a regular hexagon (60°).
#[test]
fn non_square_posts() {
    let r = 1.5;
    let triangle = vec![(24.0, 14.0), (36.0, 14.0), (30.0, 14.0 + 6.0 * 3f64.sqrt())];
    let hexagon: Vec<(f64, f64)> = (0..6)
        .map(|k| {
            let a = f64::from(k) * PI / 3.0;
            (30.0 + 6.0 * a.cos(), 20.0 + 6.0 * a.sin())
        })
        .collect();
    for (footprint, what) in [(triangle, "triangular post"), (hexagon, "hexagonal post")] {
        let mut part = post_on_plate(&footprint, 1.0, Mat4::identity());
        let edges = foot_edges(&part, &footprint, |_| true);
        assert_eq!(edges.len(), footprint.len(), "{what}");
        let length = edge_length_sum(&part, &edges);
        let before = solid_volume(&part.topo, part.body, 1e-3).unwrap();
        let result = fillet_cascade(&mut part.topo, part.body, &edges, r)
            .unwrap()
            .solid;
        let corners = corners(&footprint, |_| true);
        let total: f64 = corners.iter().map(Corner::sweep).sum();
        assert!(
            (total - 2.0 * PI).abs() < 1e-12,
            "{what}: sweeps sum to a turn"
        );
        assert_foot_fillet(&part, result, before, r, length, &edges, &corners, what);
    }
}

/// Case 5: the square post at scales 1e-2 and 1e2, and moved far from the
/// origin and turned.
#[test]
fn square_post_scale_and_placement() {
    whole_square_post(1e-2, Mat4::identity(), "scale 1e-2");
    whole_square_post(1e2, Mat4::identity(), "scale 1e2");
    let turned = Mat4::translation(1e4, -7e3, 2.5e3)
        * Mat4::rotation_z(0.7)
        * Mat4::rotation_x(0.3)
        * Mat4::rotation_y(-1.1);
    whole_square_post(1.0, turned, "moved 1e4 and turned");
    whole_square_post(1e-2, turned, "scale 1e-2, moved and turned");
}

/// The cascade refuses and leaves the arena as it was.
fn assert_refused(topo: &mut Topology, body: SolidId, edges: &[EdgeId], r: f64, what: &str) {
    let before = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    let slots = topo.faces().len();
    let Err(error) = fillet_cascade(topo, body, edges, r) else {
        panic!("{what}: built a fillet");
    };
    eprintln!("{what}: refused with {error}");
    let after = remus_io::arena_io::serialize_solid(topo, body).unwrap();
    assert_eq!(before, after, "{what}: the refusal changed the body");
    assert_eq!(
        slots,
        topo.faces().len(),
        "{what}: the refusal left faces behind"
    );
}

/// Case 6: a wall leaning off square keeps its corners out of the cell.
#[test]
fn leaning_wall_is_refused() {
    let r = 2.0;
    let footprint = square_post();
    let mut part = post_on_plate(&footprint, 1.0, Mat4::identity());
    // Shave the post's +x wall so it leans in by 3 degrees from the foot.
    let tool = make_box(&mut part.topo, 20.0, 30.0, 60.0).unwrap();
    let lean = 3f64.to_radians();
    transform_solid(
        &mut part.topo,
        tool,
        &(Mat4::translation(35.0, 0.0, 5.0) * Mat4::rotation_y(-lean)),
    )
    .unwrap();
    let body = boolean(&mut part.topo, BooleanOp::Cut, part.body, tool).unwrap();
    part.body = body;
    let edges = foot_edges(&part, &footprint, |_| true);
    assert_eq!(edges.len(), 4);
    assert_refused(&mut part.topo, part.body, &edges, r, "leaning wall");
}

/// Case 6: radii the post or the plate cannot take.
#[test]
fn oversized_radius_is_refused() {
    // A post 3 tall cannot carry a radius-4 round up its corner edge.
    let footprint = square_post();
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 60.0, 40.0, 5.0).unwrap();
    let post = make_box(&mut topo, 10.0, 10.0, 3.0).unwrap();
    transform_solid(&mut topo, post, &Mat4::translation(25.0, 15.0, 5.0)).unwrap();
    let body = fuse_solids(&mut topo, &[plate, post]).unwrap();
    let part = Part {
        topo,
        body,
        scale: 1.0,
        place: Mat4::identity(),
    };
    let edges = foot_edges(&part, &footprint, |_| true);
    assert_eq!(edges.len(), 4);
    let Part { mut topo, body, .. } = part;
    assert_refused(&mut topo, body, &edges, 4.0, "post shorter than the radius");

    // A post 1.5 from the plate's front edge cannot take a radius-2 band in
    // front of it.
    let near_edge = vec![(25.0, 1.5), (35.0, 1.5), (35.0, 11.5), (25.0, 11.5)];
    let mut part = post_on_plate(&near_edge, 1.0, Mat4::identity());
    let edges = foot_edges(&part, &near_edge, |_| true);
    assert_eq!(edges.len(), 4);
    assert_refused(
        &mut part.topo,
        part.body,
        &edges,
        2.0,
        "band past the plate",
    );
    // The same post takes a radius-1.4 band.
    let before = solid_volume(&part.topo, part.body, 1e-3).unwrap();
    let result = fillet_cascade(&mut part.topo, part.body, &edges, 1.4)
        .unwrap()
        .solid;
    assert_foot_fillet(
        &part,
        result,
        before,
        1.4,
        40.0,
        &edges,
        &corners(&near_edge, |_| true),
        "band just inside the plate",
    );
}
