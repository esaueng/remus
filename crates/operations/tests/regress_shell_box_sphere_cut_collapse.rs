//! Shell collapse refusal for a box cut by a sphere (mixed planar/quadric lump).
//!
//! Fuzz Smoke run 36309258004 (`modifier_ops`, crash-c74759d0, 2026-09-27):
//! a 1×1.5×1.5 box cut by an r=1.5 sphere (13 segments) placed at
//! (1.5, 2.5, −0.5) after a 45° rotation about Y, then hollowed at thickness
//! 0.6 with no open faces, tessellated open (11 boundary edges at the harness
//! deflection) while passing coarsely (0 at 0.1) and both volume routes.
//!
//! Root cause (shell topology, not tessellation): the thin planar walls cross
//! (1.0 − 2·0.6 < 0, inner x at 0.6 vs 0.4) exactly like the standalone box,
//! but the all-planar fold gate let the mixed plane-plus-sphere lump through
//! and the inverted cavity shipped through the ordinary gate. Per-face
//! attribution (grouped tessellation) puts all 11 directed boundary edges on
//! the inner cavity (planes 26/27/29/30 and spheres 28/31); the outer skin is
//! clean. Inner sphere vertices sit ~0.096 off their offset carrier (linear
//! miter vs radial offset) at this thickness, but the watertightness failure
//! is the planar inversion: the same miter at 0.4 (0.048 off) still meshes
//! closed.
//!
//! Fix (owning layer `shell_op.rs` only): hole-free planar faces are collected
//! from every lump for closed hollows, so the mixed lump's planar subset
//! reaches the fold remover and fails closed as unqualified instead of
//! shipping. Open shells keep the established all-planar gate (the rim joins
//! outer and inner, so the remover must not see open cups). No weld-tolerance
//! or coincident-triangle change; B71's wrong-side-blend refusal is untouched.
//!
//! The thin walls hollow exactly since the cavity is built as the body with
//! every face moved in (`shell_op/moved_skin.rs`), whose arcs lie on both of
//! their moved carriers: each is held to its volume by slices, to its
//! carriers, and to a closed mesh. The walls meet at 0.5, and from there on
//! the shell refuses as before. What follows is the state before that.
//!
//! Bounded exact domain, revised by the shell-correctness campaign (tolerance
//! contract, not wall fraction): the oblique plane–sphere cut carries an
//! off-carrier inner sphere at EVERY thickness (0.0009 at 0.05 through 0.096
//! at 0.6, all orders of magnitude beyond `Tolerance::linear` 1e-7), so no
//! wall hollows exactly — thin through thick refuse typed `Unsupported` with
//! rollback, naming the face, carrier, miss, and the missing exact
//! offset-surface intersection primitive (`intersect_plane_sphere` with shared
//! edge topology). PROMINENT NARROWING: thin walls (0.05–0.4) previously
//! hollowed `Exact` with indexed+welded closure despite 1.8–11.9% carrier miss;
//! they were mislabelled and now refuse like the thick collapse. The base body
//! stays valid/watertight/measured (pinned separately); the defect is in shell
//! construction, not the boolean. Open-thick (0.6, one face opened) previously
//! leaked 11 indexed edges hidden by the weld (0 welded); it now refuses via
//! the same carrier gate without breaking valid planar cups.
//!
//! Fails before the B76 fix (shell Ok with 11 boundary edges at the harness
//! deflection) and before the campaign (thin Ok labelled `Exact` despite
//! off-carrier); passes after (typed `Unsupported` with rollback at every
//! thickness).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{mass_properties, solid_bounding_box, solid_volume};
use remus_operations::shell_op::shell;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{validate_solid, validate_solid_relaxed};
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

mod dimpled_box;
use dimpled_box::{dimpled, dimpled_box as base_body};

/// The exact fuzz input body, before any shell: valid, watertight, and
/// measured consistently by both volume routes. Recorded separately from the
/// shell result per the assignment.
#[test]
fn base_body_is_valid_watertight_and_measured() {
    let mut topo = Topology::new();
    let body = base_body(&mut topo);
    let faces = explorer::solid_faces(&topo, body).unwrap();
    assert_eq!(faces.len(), 8, "6 planes + 2 sphere patches");
    let mut planes = 0;
    let mut spheres = 0;
    for fid in &faces {
        match topo.face(*fid).unwrap().surface().type_tag() {
            "plane" => planes += 1,
            "sphere" => spheres += 1,
            other => panic!("unexpected carrier {other}"),
        }
    }
    assert_eq!((planes, spheres), (6, 2));
    let map = explorer::edge_to_face_map(&topo, body).unwrap();
    assert_eq!(map.values().filter(|v| v.len() == 1).count(), 0);
    assert_eq!(map.values().filter(|v| v.len() > 2).count(), 0);
    let report = validate_solid_relaxed(&topo, body).unwrap();
    assert!(report.is_valid(), "base must be relaxed-valid");
    let aabb = solid_bounding_box(&topo, body).unwrap();
    let diag = (aabb.max - aabb.min).length();
    let defl = (diag * 4e-5).max(1e-7) * 4.0;
    let mesh = tessellate_solid(&topo, body, defl).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
    let v = solid_volume(&topo, body, (diag * 4e-5).max(1e-7)).unwrap();
    let m = mass_properties(&topo, body).unwrap().mass;
    eprintln!("base solid_volume={v:.9} mass_properties={m:.9}");
    assert!((v - 2.230_27).abs() / 2.230_27 < 1e-3);
    assert!((v - m).abs() / v.max(m) < 1e-3);
}

/// The minimized crash: closed shell at 0.6 must refuse (fail-closed) with
/// rollback, never return the 11-boundary-edge solid.
#[test]
fn closed_shell_at_0_6_refuses_with_rollback() {
    let mut topo = Topology::new();
    let body = base_body(&mut topo);
    let before = remus_io::arena_io::serialize_solid(&topo, body).unwrap();
    let err = shell(&mut topo, body, 0.6, &[]).expect_err("collapsed thin wall must refuse");
    assert!(
        matches!(err, remus_operations::OperationsError::Unsupported { .. }),
        "bounded typed refusal expected, got {err}"
    );
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, body).unwrap(),
        before,
        "failed shell must roll back"
    );
}

/// The degenerate half-thickness (1.0 − 2·0.5 == 0) also refuses.
#[test]
fn closed_shell_at_0_5_refuses_with_rollback() {
    let mut topo = Topology::new();
    let body = base_body(&mut topo);
    let before = remus_io::arena_io::serialize_solid(&topo, body).unwrap();
    let err = shell(&mut topo, body, 0.5, &[]).expect_err("degenerate wall must refuse");
    assert!(
        matches!(err, remus_operations::OperationsError::Unsupported { .. }),
        "typed refusal expected, got {err}"
    );
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, body).unwrap(),
        before
    );
}

/// A thin wall on a body `scale` times the size: valid, of the volume of the
/// body less its cavity, every edge on the faces it bounds, and closed at
/// three deflections.
fn assert_thin_wall_is_exact(
    topo: &mut Topology,
    body: SolidId,
    thickness: f64,
    open: &[FaceId],
    scale: f64,
) {
    let hollow = shell(topo, body, thickness * scale, open)
        .unwrap_or_else(|e| panic!("wall {thickness}, scale {scale}: {e}"));
    let report = validate_solid(topo, hollow).unwrap();
    assert!(report.is_valid(), "wall {thickness}: {:?}", report.issues);
    let volume = scale.powi(3) * (dimpled(0.0, false) - dimpled(thickness, !open.is_empty()));
    for read in [
        mass_properties(topo, hollow).unwrap().mass,
        solid_volume(topo, hollow, 1e-3 * scale).unwrap(),
    ] {
        assert!(
            (read / volume - 1.0).abs() < 1e-9,
            "wall {thickness}, scale {scale}: {read} for {volume}"
        );
    }
    let mut worst = 0.0_f64;
    for (edge, faces) in explorer::edge_to_face_map(topo, hollow).unwrap() {
        let edge = topo.edge(topo.edge_id_from_index(edge).unwrap()).unwrap();
        let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
        let (a, b) = edge.strict_domain().unwrap();
        for k in 0..=16 {
            let t = (b - a).mul_add(f64::from(k) / 16.0, a);
            let p = edge.curve().evaluate_with_endpoints(t, ends[0], ends[1]);
            for &face in &faces {
                worst = worst.max(match topo.face(face).unwrap().surface() {
                    FaceSurface::Plane { normal, d } => {
                        (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs()
                    }
                    FaceSurface::Sphere(s) => ((p - s.center()).length() - s.radius()).abs(),
                    other => panic!("unexpected carrier {}", other.type_tag()),
                });
            }
        }
    }
    assert!(worst < 1e-9 * scale.max(1.0), "wall {thickness}: {worst:e}");
    for deflection in [0.1, 0.01, 0.002] {
        let mesh = tessellate_solid(topo, hollow, deflection * scale).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "wall {thickness}");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "wall {thickness}");
    }
}

#[test]
fn thin_walls_are_exact() {
    for t in [0.05, 0.1, 0.2, 0.3, 0.4] {
        let mut topo = Topology::new();
        let body = base_body(&mut topo);
        assert_thin_wall_is_exact(&mut topo, body, t, &[], 1.0);
    }
}

/// Open on top, its rim one annulus.
#[test]
fn open_top_at_thin_wall_is_exact() {
    let mut topo = Topology::new();
    let body = base_body(&mut topo);
    let faces = explorer::solid_faces(&topo, body).unwrap();
    let open: Vec<_> = faces
        .iter()
        .filter(|fid| {
            let f = topo.face(**fid).unwrap();
            matches!(f.surface(), FaceSurface::Plane { normal, d } if (*normal - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9 && (*d - 1.5).abs() < 1e-9)
        })
        .copied()
        .collect();
    assert_eq!(open.len(), 1);
    assert_thin_wall_is_exact(&mut topo, body, 0.1, &open, 1.0);
}

#[test]
fn scaled_thin_wall_is_exact() {
    let mut topo = Topology::new();
    let body = base_body(&mut topo);
    transform_solid(&mut topo, body, &Mat4::scale(1000.0, 1000.0, 1000.0)).unwrap();
    assert_thin_wall_is_exact(&mut topo, body, 0.1, &[], 1000.0);
}

/// Rigid placement keeps both outcomes: the thin wall and the refusal, with
/// rollback, of one the walls meet in.
#[test]
fn rigid_placement_preserves_outcome() {
    let place = Mat4::translation(10.0, -20.0, 30.0);
    let mut topo = Topology::new();
    let body = base_body(&mut topo);
    transform_solid(&mut topo, body, &place).unwrap();
    assert_thin_wall_is_exact(&mut topo, body, 0.1, &[], 1.0);
    let before = remus_io::arena_io::serialize_solid(&topo, body).unwrap();
    let err = shell(&mut topo, body, 0.6, &[]).expect_err("placed 0.6 must refuse");
    assert!(matches!(
        err,
        remus_operations::OperationsError::Unsupported { .. }
    ));
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, body).unwrap(),
        before
    );
}
