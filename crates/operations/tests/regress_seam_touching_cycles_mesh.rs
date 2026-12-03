//! Display meshes of cylinder faces whose inner cycles touch the outer wire
//! (review of #2114, round 3).
//!
//! - A boss-wall-like face (the bottom rim as the outer wire, a slit up a
//!   ruling and the top rim as inner cycles touching it; finding 4) went to
//!   the standard band's snap path, which meshed it to no triangles and
//!   still succeeded, leaving the wall out of the solid's mesh. It is now
//!   joined into one walk and meshed whole, for every rim split, outer and
//!   ring start, stored trim direction and inner-wire order (rims split
//!   into descending partial arcs may still mesh to nothing on the
//!   shared-edge path, as without the splice, #2122).
//! - Holes pinched to a doubled seam (findings 1 to 3: descending rim
//!   trims, a seam-tangent hole beside a second one, a diamond across the
//!   seam) are never spliced; each face meshes with its holes open, or
//!   refuses with a typed error. A mesh never fills a hole or drops wall.
//!
//! Round 4 (the splice only adds meshes, never removes one):
//!
//! - A doubled ruling on a partial wall, which has no periodic seam, beside
//!   a separate pocket (finding 1) is not spliced: the wall meshes exactly
//!   as without the splice, the same triangle count for every start of
//!   every wire.
//! - A bottom rim stored as one rational NURBS circle with three short
//!   quarter spans (finding 2) still joins, and meshes whole at `1e-3`.
//! - A ring whose arcs drift in height past the tolerance end to end
//!   (finding 3) reads the same from every arc it starts at.
//!
//! Round 5 (the output is the stored-wire path's wherever the splice does
//! not add a mesh):
//!
//! - No new refusal: a wall neither the stored wires nor the splice mesh is
//!   left empty as without the splice, so a sheet capping the #2123 wall
//!   with a disc keeps the cap's mesh (finding 3).
//! - The NURBS rim reversed under the descending trim `(1, 0)` meshes as
//!   the ascending one (finding 2).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_operations::OperationsError;
use remus_operations::tessellate::{TriangleMesh, tessellate, tessellate_sheet};
use remus_topology::face::FaceId;
use remus_topology::test_utils::{
    OffSeamSlitSpec, RingedCylinderSpec, SeamCylinderSpec, SeamHole, make_off_seam_slit_face,
    make_ringed_cylinder_face, make_seam_cylinder_face,
};
use remus_topology::{BodyClass, Topology};
use std::f64::consts::{PI, TAU};

const HEIGHT: f64 = 4.0;

/// The chart polygon area of `corners` (the unit cylinder's area element is
/// `du dv`).
fn chart_area(corners: &[(f64, f64)]) -> f64 {
    let n = corners.len();
    (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            a.0.mul_add(b.1, -(b.0 * a.1))
        })
        .sum::<f64>()
        .abs()
        * 0.5
}

fn in_polygon(point: (f64, f64), corners: &[(f64, f64)]) -> bool {
    let n = corners.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (corners[i], corners[(i + 1) % n]);
        if (a.1 > point.1) != (b.1 > point.1) {
            let x = (b.0 - a.0).mul_add((point.1 - a.1) / (b.1 - a.1), a.0);
            if point.0 < x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Area and the area of triangles whose centroid lies in a hole.
fn read_mesh(mesh: &TriangleMesh, holes: &[&[(f64, f64)]]) -> (f64, f64) {
    let (mut area, mut in_holes) = (0.0, 0.0);
    for tri in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[tri[k] as usize]);
        let triangle = (b - a).cross(c - a).length() * 0.5;
        area += triangle;
        let centroid = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        let du = centroid.y().atan2(centroid.x());
        if holes
            .iter()
            .any(|hole| in_polygon((du, centroid.z()), hole))
        {
            in_holes += triangle;
        }
    }
    (area, in_holes)
}

/// `Ok(())` when `mesh` covers the wall less `holes` (area within 1%, no
/// triangle in a hole), `Err` with what is wrong otherwise.
fn check_mesh(
    result: Result<TriangleMesh, OperationsError>,
    holes: &[&[(f64, f64)]],
) -> Result<(), String> {
    let mesh = match result {
        Ok(mesh) => mesh,
        Err(OperationsError::InvalidInput { .. }) => return Ok(()),
        Err(other) => return Err(format!("untyped refusal {other:?}")),
    };
    let expected = holes
        .iter()
        .fold(TAU * HEIGHT, |area, hole| area - chart_area(hole));
    let (area, in_holes) = read_mesh(&mesh, holes);
    if (area - expected).abs() > 0.01 * expected || in_holes > 1e-3 {
        return Err(format!(
            "{} triangles, area {area} (wall {expected}), {in_holes} in holes",
            mesh.indices.len() / 3
        ));
    }
    Ok(())
}

/// As [`check_mesh`], also accepting a wall meshed to no triangles: the
/// result of the stored-wire path where the splice cannot add a mesh
/// either. A wall is never meshed in part.
fn check_mesh_or_empty(
    result: Result<TriangleMesh, OperationsError>,
    holes: &[&[(f64, f64)]],
) -> Result<(), String> {
    match result {
        Ok(mesh) if mesh.indices.is_empty() => Ok(()),
        result => check_mesh(result, holes),
    }
}

fn sheet_of(topo: &mut Topology, face: FaceId) -> remus_topology::shell::ShellId {
    let shell = topo.add_shell(remus_topology::shell::Shell::new(vec![face]).unwrap());
    topo.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
    shell
}

/// Both display paths: the standalone face mesher and the shared-edge
/// pipeline (a one-face sheet), at two deflections.
fn check_both_paths(
    topo: &mut Topology,
    face: FaceId,
    holes: &[&[(f64, f64)]],
    what: &str,
    failures: &mut Vec<String>,
) {
    let sheet = sheet_of(topo, face);
    for deflection in [1e-2, 1e-3] {
        if let Err(why) = check_mesh(tessellate(topo, face, deflection), holes) {
            failures.push(format!("{what}, face mesher at {deflection}: {why}"));
        }
        if let Err(why) = check_mesh(tessellate_sheet(topo, sheet, deflection), holes) {
            failures.push(format!("{what}, sheet at {deflection}: {why}"));
        }
    }
}

/// Finding 4: the boss-wall structure meshes whole on both display paths.
#[test]
fn a_ringed_cylinder_wall_meshes_whole() {
    let mut failures = Vec::new();
    for outer_arcs in [1, 3] {
        for ring_arcs in [1, 2] {
            for tail in [false, true] {
                for descending_rims in [false, true] {
                    for ring_first in [false, true] {
                        for outer_start in 0..outer_arcs {
                            let spec = RingedCylinderSpec {
                                outer_arcs,
                                outer_start,
                                ring_arcs,
                                ring_start: ring_arcs,
                                tail,
                                descending_rims,
                                ring_winds_with_outer: false,
                                ring_first,
                                outer_nurbs: false,
                                ring_lift: 0.0,
                                outer_nurbs_descending: false,
                                second_slit: None,
                            };
                            let mut topo = Topology::new();
                            let fixture = make_ringed_cylinder_face(&mut topo, &spec);
                            let sheet = sheet_of(&mut topo, fixture.face);
                            for deflection in [1e-2, 1e-3] {
                                for (path, result) in [
                                    ("face", tessellate(&topo, fixture.face, deflection)),
                                    ("sheet", tessellate_sheet(&topo, sheet, deflection)),
                                ] {
                                    // This wall meshes whole, except that the
                                    // shared pool's circle refinement
                                    // misreads descending partial arcs
                                    // (#2122, predates this splice): there
                                    // the splice cannot mesh it either, and
                                    // the stored-wire path's empty wall
                                    // stands.
                                    let split = outer_arcs > 1 || ring_arcs > 1;
                                    if descending_rims && split && path == "sheet" {
                                        if let Err(why) = check_mesh_or_empty(result, &[]) {
                                            failures.push(format!(
                                                "{spec:?} {path} {deflection}: {why}"
                                            ));
                                        }
                                        continue;
                                    }
                                    match result {
                                        Ok(mesh) => {
                                            if let Err(why) = check_mesh(Ok(mesh), &[]) {
                                                failures.push(format!(
                                                    "{spec:?} {path} {deflection}: {why}"
                                                ));
                                            }
                                        }
                                        Err(e) => failures
                                            .push(format!("{spec:?} {path} {deflection}: {e}")),
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// A ring turning the same way as the outer rim bounds no region: the
/// joined walk is not kept, and neither path meshes the wall in part (the
/// stored-wire path's empty wall stands).
#[test]
fn a_ring_winding_with_the_outer_rim_never_meshes_partially() {
    let mut failures = Vec::new();
    for tail in [false, true] {
        for descending_rims in [false, true] {
            let spec = RingedCylinderSpec {
                outer_arcs: 1,
                outer_start: 0,
                ring_arcs: 1,
                ring_start: 0,
                tail,
                descending_rims,
                ring_winds_with_outer: true,
                ring_first: false,
                outer_nurbs: false,
                ring_lift: 0.0,
                outer_nurbs_descending: false,
                second_slit: None,
            };
            let mut topo = Topology::new();
            let fixture = make_ringed_cylinder_face(&mut topo, &spec);
            let sheet = sheet_of(&mut topo, fixture.face);
            for deflection in [1e-2, 1e-3] {
                for (path, result) in [
                    ("face", tessellate(&topo, fixture.face, deflection)),
                    ("sheet", tessellate_sheet(&topo, sheet, deflection)),
                ] {
                    if let Err(why) = check_mesh_or_empty(result, &[]) {
                        failures.push(format!("{spec:?} {path} {deflection}: {why}"));
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

const LEFT: [(f64, f64); 3] = [(0.0, 0.0), (-0.4, 1.5), (-0.1, 3.0)];
const RIGHT: [(f64, f64); 3] = [(0.0, 0.0), (0.1, 3.0), (0.4, 1.5)];
const DIAMOND: [(f64, f64); 4] = [(0.0, 1.0), (-0.4, 2.0), (0.0, 3.0), (0.4, 2.0)];

fn check_seam_case(splits: &[f64], holes: &[SeamHole<'_>], failures: &mut Vec<String>) {
    let corners: Vec<&[(f64, f64)]> = holes.iter().map(|hole| hole.corners).collect();
    let outer_len = 2 + 2 * (splits.len() + 1);
    for outer_start in 0..outer_len {
        for descending_rims in [false, true] {
            let spec = SeamCylinderSpec {
                seam_splits: splits,
                holes,
                outer_start,
                descending_rims,
            };
            let mut topo = Topology::new();
            let fixture = make_seam_cylinder_face(&mut topo, &spec);
            check_both_paths(
                &mut topo,
                fixture.face,
                &corners,
                &format!("{spec:?}"),
                failures,
            );
        }
    }
}

fn plain(corners: &[(f64, f64)]) -> SeamHole<'_> {
    SeamHole {
        corners,
        seam_tangent: false,
    }
}

/// Findings 1 and the round-2 fixture: a triangle pinched to the seam's
/// bottom vertex on either side, rims stored either way.
#[test]
fn a_pinched_hole_never_meshes_filled() {
    let mut failures = Vec::new();
    check_seam_case(&[], &[plain(&LEFT)], &mut failures);
    check_seam_case(&[], &[plain(&RIGHT)], &mut failures);
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Finding 2: a seam-tangent hole beside a second hole at the same vertex.
#[test]
fn two_holes_at_one_seam_vertex_never_mesh_filled() {
    let tangent = SeamHole {
        corners: &LEFT,
        seam_tangent: true,
    };
    let mut failures = Vec::new();
    check_seam_case(&[], &[tangent, plain(&RIGHT)], &mut failures);
    check_seam_case(&[], &[plain(&RIGHT), tangent], &mut failures);
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Finding 3: a diamond across the doubled seam.
#[test]
fn a_hole_across_the_seam_never_meshes_filled() {
    let mut failures = Vec::new();
    check_seam_case(&[1.0, 3.0], &[plain(&DIAMOND)], &mut failures);
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Finding 1: a slit on a partial wall (no periodic seam) is no boss-wall
/// slit. The wall meshes as it does without the splice (280 triangles at
/// `1e-2`, 2093 at `1e-3`), its pocket open, for every start of every wire,
/// on both paths.
#[test]
fn a_slit_off_the_seam_meshes_as_without_the_splice() {
    let pocket: &[(f64, f64)] = &[(1.3, 2.0), (1.7, 2.0), (1.7, 3.0), (1.3, 3.0)];
    let wall = 2.0 * HEIGHT - chart_area(pocket);
    let mut failures = Vec::new();
    for outer_start in 0..5 {
        for slit_start in 0..2 {
            for pocket_start in 0..4 {
                for pocket_first in [false, true] {
                    let spec = OffSeamSlitSpec {
                        outer_start,
                        slit_start,
                        pocket_start,
                        pocket_first,
                    };
                    let mut topo = Topology::new();
                    let face = make_off_seam_slit_face(&mut topo, &spec);
                    let sheet = sheet_of(&mut topo, face);
                    for (deflection, triangles) in [(1e-2, 280), (1e-3, 2093)] {
                        for (path, result) in [
                            ("face", tessellate(&topo, face, deflection)),
                            ("sheet", tessellate_sheet(&topo, sheet, deflection)),
                        ] {
                            let what = format!("{spec:?} {path} {deflection}");
                            match result {
                                Ok(mesh) => {
                                    let (area, in_holes) = read_mesh(&mesh, &[pocket]);
                                    if mesh.indices.len() / 3 != triangles
                                        || (area - wall).abs() > 0.01 * wall
                                        || in_holes > 1e-3
                                    {
                                        failures.push(format!(
                                            "{what}: {} triangles, area {area} (wall \
                                             {wall}), {in_holes} in the pocket",
                                            mesh.indices.len() / 3
                                        ));
                                    }
                                }
                                Err(e) => failures.push(format!("{what}: {e}")),
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

fn ringed(ring_arcs: usize, ring_start: usize, tail: bool, ring_first: bool) -> RingedCylinderSpec {
    RingedCylinderSpec {
        outer_arcs: 1,
        outer_start: 0,
        ring_arcs,
        ring_start,
        tail,
        descending_rims: false,
        ring_winds_with_outer: false,
        ring_first,
        outer_nurbs: false,
        ring_lift: 0.0,
        outer_nurbs_descending: false,
        second_slit: None,
    }
}

/// Finding 2: a bottom rim stored as one rational NURBS circle whose first
/// three quarter spans lie in `t ∈ [0, 0.006]`. The joined walk is proven
/// and meshes whole at `1e-3` on both paths, for every ring start, tail and
/// inner-wire order, for the rim stored either way (ascending, or the
/// reversed curve under the descending trim `(1, 0)`; round 5). At `1e-2`
/// the rim's samples are too coarse over the short spans for the chart CDT
/// (#2123), so the splice adds nothing and the stored-wire path's empty
/// wall stands, never a partial mesh or a refusal.
#[test]
fn a_nurbs_rim_with_short_spans_meshes_whole() {
    let mut failures = Vec::new();
    for tail in [false, true] {
        for ring_first in [false, true] {
            let ring_len = 4 + if tail { 2 } else { 0 };
            for (ring_start, outer_nurbs_descending) in
                (0..ring_len).flat_map(|start| [(start, false), (start, true)])
            {
                let spec = RingedCylinderSpec {
                    outer_nurbs: true,
                    outer_nurbs_descending,
                    ..ringed(4, ring_start, tail, ring_first)
                };
                let mut topo = Topology::new();
                let fixture = make_ringed_cylinder_face(&mut topo, &spec);
                let sheet = sheet_of(&mut topo, fixture.face);
                for deflection in [1e-2, 1e-3] {
                    for (path, result) in [
                        ("face", tessellate(&topo, fixture.face, deflection)),
                        ("sheet", tessellate_sheet(&topo, sheet, deflection)),
                    ] {
                        let what = format!("{spec:?} {path} {deflection}");
                        let checked = match result {
                            Err(e) => Err(format!("{e}")),
                            result if deflection < 1e-2 => check_mesh(result, &[]),
                            result => check_mesh_or_empty(result, &[]),
                        };
                        if let Err(why) = checked {
                            failures.push(format!("{what}: {why}"));
                        }
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Finding 3: three ring arcs drifting in height. `0.75 tol` apart (`1.5
/// tol` end to end) they are no ring: the wall meshes as it does without
/// the splice, to no triangles (round 5: no refusal), from every arc the
/// ring starts at. `0.4 tol` apart they are one: it meshes whole from every arc.
#[test]
fn a_drifting_ring_meshes_the_same_from_every_start() {
    let mut failures = Vec::new();
    for (lift, joins) in [(7.5e-8, false), (4e-8, true)] {
        for tail in [false, true] {
            for ring_first in [false, true] {
                let ring_len = 3 + if tail { 2 } else { 0 };
                for ring_start in 0..ring_len {
                    let spec = RingedCylinderSpec {
                        ring_lift: lift,
                        ..ringed(3, ring_start, tail, ring_first)
                    };
                    let mut topo = Topology::new();
                    let fixture = make_ringed_cylinder_face(&mut topo, &spec);
                    let sheet = sheet_of(&mut topo, fixture.face);
                    for deflection in [1e-2, 1e-3] {
                        for (path, result) in [
                            ("face", tessellate(&topo, fixture.face, deflection)),
                            ("sheet", tessellate_sheet(&topo, sheet, deflection)),
                        ] {
                            let what = format!("{spec:?} {path} {deflection}");
                            match (joins, result) {
                                (false, Ok(mesh)) if mesh.indices.is_empty() => {}
                                (true, Ok(mesh)) => {
                                    if let Err(why) = check_mesh(Ok(mesh), &[]) {
                                        failures.push(format!("{what}: {why}"));
                                    }
                                }
                                (_, Ok(mesh)) => failures
                                    .push(format!("{what}: {} triangles", mesh.indices.len() / 3)),
                                (_, Err(e)) => failures.push(format!("{what}: {e}")),
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn chart_area_is_the_polygon_area() {
    assert!((chart_area(&[(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]) - 0.5).abs() < 1e-15);
    assert!(in_polygon((-0.2, 2.0), &DIAMOND));
    assert!(!in_polygon((PI, 2.0), &DIAMOND));
}

/// Round 5, finding 3: the #2123 wall in a sheet with the planar disc
/// capping its NURBS bottom rim. At `1e-2` the splice cannot mesh the wall
/// and is rolled back; the stored wires leave it empty, and the sheet is
/// the cap's mesh alone (as without the splice), never a refusal of the
/// whole sheet. At `1e-3` the wall is added whole beside the cap.
#[test]
fn a_capped_wall_the_splice_cannot_mesh_keeps_its_cap() {
    use remus_math::vec::Vec3;
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::wire::{OrientedEdge, Wire};
    for tail in [false, true] {
        for outer_nurbs_descending in [false, true] {
            let spec = RingedCylinderSpec {
                outer_nurbs: true,
                outer_nurbs_descending,
                ..ringed(4, 0, tail, false)
            };
            let mut topo = Topology::new();
            let wall = make_ringed_cylinder_face(&mut topo, &spec).face;
            let rim = topo
                .wire(topo.face(wall).unwrap().outer_wire())
                .unwrap()
                .edges()[0];
            let outline = topo.add_wire(
                Wire::new(vec![OrientedEdge::new(rim.edge(), !rim.is_forward())], true).unwrap(),
            );
            let cap = topo.add_face(Face::new(
                outline,
                Vec::new(),
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, -1.0),
                    d: 0.0,
                },
            ));
            let both = topo.add_shell(remus_topology::shell::Shell::new(vec![cap, wall]).unwrap());
            topo.set_shell_body_class(both, BodyClass::Sheet).unwrap();
            let alone = sheet_of(&mut topo, cap);
            for deflection in [1e-2, 1e-3] {
                let what = format!("{spec:?} at {deflection}");
                let cap_mesh = tessellate_sheet(&topo, alone, deflection).unwrap();
                let mesh = tessellate_sheet(&topo, both, deflection)
                    .unwrap_or_else(|e| panic!("{what}: the sheet refused with {e}"));
                let cap_triangles = cap_mesh.indices.len() / 3;
                let triangles = mesh.indices.len() / 3;
                assert!(cap_triangles > 0, "{what}");
                if deflection < 1e-2 {
                    let (area, _) = read_mesh(&mesh, &[]);
                    let wall_area = area - read_mesh(&cap_mesh, &[]).0;
                    assert!(
                        triangles > cap_triangles
                            && (wall_area - TAU * HEIGHT).abs() < 0.01 * TAU * HEIGHT,
                        "{what}: {triangles} triangles, area {area}"
                    );
                } else {
                    // The wall adds nothing: the mesh is the lone cap's
                    // triangles (its rim's vertices are pooled for the wall
                    // too). The cap itself is read short at this deflection,
                    // as its rim's samples step over the short spans
                    // (#2123); that is the cap's own mesh, splice or not.
                    let (area, _) = read_mesh(&mesh, &[]);
                    let (cap_area, _) = read_mesh(&cap_mesh, &[]);
                    assert!(
                        triangles == cap_triangles && (area - cap_area).abs() < 1e-12,
                        "{what}: {triangles} triangles, area {area} (cap alone \
                         {cap_triangles}, {cap_area})"
                    );
                }
            }
        }
    }
}
