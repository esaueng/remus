//! A boss's top rim, split into arcs by the fuse that made the part, rounds
//! and chamfers as the full rim it is (#2116).
//!
//! Fusing a 60 × 40 × 20 block with an r8 boss 45 tall splits the boss's top
//! circle into three or four arcs, although the block never reaches it. The
//! rim rebuild that rounds or bevels a full circular rim took only a single
//! closed circle edge, so a split rim fell to the per-face trimmer. Where
//! the unified boss wall carries the rim in an inner wire (the boss on the
//! block's corner), the trimmer cannot cut the wall, and every fillet and
//! chamfer of the rim refused with a trimming failure; on the edit-qualify
//! generator that left about two hundred cases skipped or inconclusive.
//!
//! The rebuild now takes a rim in an inner wire whole: one closed contact
//! circle each side and a seamed torus or cone band. A rim in the wall's
//! outer wire (the boss on the block's back face) is left to the paths that
//! already blend it, and stays here as the control: its round is one torus
//! bounded by two rings of arcs, its chamfer one cone band per rim arc.
//! Each result is checked against the closed-form volume (the sharp part's
//! volume less the solid of revolution of the round's or bevel's section),
//! strict validation, a watertight mesh, its band's exact surface, the
//! cap's boundary, and material probes round the whole rim, across the
//! arcs' split points.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_blend::chamfer_builder::ChamferBuilder;
use remus_check::classify::PointClassification::{self, Inside, Outside};
use remus_check::classify::{ClassifyOptions, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::{chamfer_v2, fillet_cascade};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const WIDTH: f64 = 60.0;
const DEPTH: f64 = 40.0;
const TOP: f64 = 20.0;
const R: f64 = 8.0;
const H: f64 = 45.0;

/// Where the boss stands, and how much of its footprint the block covers.
#[derive(Clone, Copy, Debug)]
enum Layout {
    /// Axis on the back face, half the footprint inside the block.
    BackFace,
    /// Axis on the back right corner, a quarter inside.
    BackCorner,
}

impl Layout {
    const ALL: [Self; 2] = [Self::BackCorner, Self::BackFace];

    fn axis(self) -> (f64, f64) {
        match self {
            Self::BackFace => (WIDTH / 2.0, DEPTH),
            Self::BackCorner => (WIDTH, DEPTH),
        }
    }

    /// The round's cap edges and its band's wire count for a rim of `arcs`
    /// arcs: the split kept (rim in the wall's outer wire, the rolling-ball
    /// band), or one closed circle and a seamed band (rim in an inner wire).
    const fn contacts(self, arcs: usize) -> (usize, usize) {
        match self {
            Self::BackFace => (arcs, 2),
            Self::BackCorner => (1, 1),
        }
    }

    /// The block, plus the boss less the part of it inside the block.
    fn sharp_volume(self) -> f64 {
        let covered: f64 = match self {
            Self::BackFace => 0.5,
            Self::BackCorner => 0.25,
        };
        (PI * R * R).mul_add(covered.mul_add(-TOP, H), WIDTH * DEPTH * TOP)
    }
}

fn part(topo: &mut Topology, layout: Layout) -> SolidId {
    part_at(topo, layout, H, 0.0)
}

/// The part with a boss `height` tall, moved `shift` along `+x`.
fn part_at(topo: &mut Topology, layout: Layout, height: f64, shift: f64) -> SolidId {
    let block = make_box(topo, WIDTH, DEPTH, TOP).unwrap();
    let boss = make_cylinder(topo, R, height).unwrap();
    let (cx, cy) = layout.axis();
    transform_solid(topo, boss, &Mat4::translation(cx, cy, 0.0)).unwrap();
    let fused = fuse_solids(topo, &[block, boss]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    if shift != 0.0 {
        transform_solid(topo, fused, &Mat4::translation(shift, 0.0, 0.0)).unwrap();
    }
    fused
}

/// The boss's top rim: the circle edges at the boss's top.
fn top_rim(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    rim_at(topo, solid, H)
}

/// The circle edges of radius `R` at `height`.
fn rim_at(topo: &Topology, solid: SolidId, height: f64) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let edge = topo.edge(edge).unwrap();
            matches!(edge.curve(), EdgeCurve::Circle(circle)
                if (circle.radius() - R).abs() < 1e-9
                    && (circle.center().z() - height).abs() < 1e-9)
        })
        .collect()
}

/// A point on the boss at radius `rho` and height `z`, `theta` round from
/// `+x`.
fn at(layout: Layout, rho: f64, theta: f64, z: f64) -> Point3 {
    let (cx, cy) = layout.axis();
    Point3::new(
        rho.mul_add(theta.cos(), cx),
        rho.mul_add(theta.sin(), cy),
        z,
    )
}

fn classify(topo: &Topology, solid: SolidId, point: Point3) -> PointClassification {
    classify_point(topo, solid, point, &ClassifyOptions::default()).unwrap()
}

/// Strict validation, a closed manifold mesh at two deflections, and the
/// expected volume.
fn assert_sound(topo: &Topology, solid: SolidId, expected: f64, context: &str) {
    let report = validate_solid(topo, solid).unwrap();
    assert_eq!(report.error_count(), 0, "{context}: {report:?}");
    for deflection in [0.05, 0.01] {
        let mesh = tessellate_solid(topo, solid, deflection).unwrap();
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "{context} at {deflection}"
        );
        assert_eq!(boundary_edge_count(&mesh), 0, "{context} at {deflection}");
    }
    let volume = solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{context}: volume {volume}, closed form {expected}"
    );
}

/// Probes all round the rim, at angles across every split point of the arcs
/// the fuse left: `removed` points lie in the material the blend takes away,
/// `kept` points in what stays. Both are inside the sharp boss (closer to
/// its axis than `R`, between the block top and the boss top).
fn assert_probes(
    topo: &Topology,
    blended: SolidId,
    layout: Layout,
    removed: (f64, f64),
    kept: (f64, f64),
    context: &str,
) {
    for step in 0..24 {
        let theta = f64::from(step) * TAU / 24.0 + 0.01;
        let gone = at(layout, R - removed.0, theta, H - removed.1);
        let stays = at(layout, R - kept.0, theta, H - kept.1);
        assert_eq!(
            classify(topo, blended, gone),
            Outside,
            "{context}: {gone:?}"
        );
        assert_eq!(
            classify(topo, blended, stays),
            Inside,
            "{context}: {stays:?}"
        );
        let above = at(layout, R - kept.0, theta, H + 0.1);
        assert_eq!(
            classify(topo, blended, above),
            Outside,
            "{context}: {above:?}"
        );
    }
}

/// An R1 round of the split rim is the rolling-ball torus all round: the
/// part loses the solid of revolution of the round's spandrel, of area
/// `r²(1 − π/4)` with its centroid `r(10 − 3π)/(12 − 3π)` in from the rim.
#[test]
fn a_split_top_rim_rounds_as_one_torus() {
    const RADIUS: f64 = 1.0;
    for layout in Layout::ALL {
        let context = format!("{layout:?} fillet");
        let mut topo = Topology::new();
        let sharp = part(&mut topo, layout);
        let rim = top_rim(&topo, sharp);
        assert!(
            rim.len() > 1,
            "{context}: the fuse left the rim whole ({rim:?})"
        );

        let result = fillet_cascade(&mut topo, sharp, &rim, RADIUS)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert!(!result.is_partial, "{context}: {:?}", result.failed);
        let solid = result.solid;

        let spandrel = RADIUS * RADIUS * (1.0 - PI / 4.0);
        let centroid = RADIUS * 3.0f64.mul_add(-PI, 10.0) / 3.0f64.mul_add(-PI, 12.0);
        let removed = TAU * spandrel * (R - centroid);
        assert_sound(&topo, solid, layout.sharp_volume() - removed, &context);

        let tori: Vec<_> = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .filter_map(|face| match topo.face(face).unwrap().surface() {
                FaceSurface::Torus(torus) => Some(torus.clone()),
                _ => None,
            })
            .collect();
        assert_eq!(tori.len(), 1, "{context}: one torus band");
        let (cx, cy) = layout.axis();
        let torus = &tori[0];
        assert!(
            (torus.major_radius() - (R - RADIUS)).abs() < 1e-9,
            "{context}"
        );
        assert!((torus.minor_radius() - RADIUS).abs() < 1e-9, "{context}");
        let centre = torus.center();
        assert!(
            (centre.x() - cx).abs() < 1e-9
                && (centre.y() - cy).abs() < 1e-9
                && (centre.z() - (H - RADIUS)).abs() < 1e-9,
            "{context}: torus centre {centre:?}"
        );
        // The cap is the disc inside the round. A rim in the wall's outer wire
        // keeps its split: the cap and the band's two rings in one arc per
        // rim arc. A rim in an inner wire of the unified wall becomes one
        // closed circle, and the band is seamed.
        let cap_edges = assert_cap_ring(&topo, solid, R - RADIUS, &context);
        let band = band_wires(&topo, solid, FaceKind::Torus);
        assert_eq!((cap_edges, band), layout.contacts(rim.len()), "{context}");

        // The corner at 0.05 in from both faces is beyond the round (its
        // distance from the ball's centre is 1.34 > 1); 1.5 in is material.
        assert_probes(&topo, solid, layout, (0.05, 0.05), (1.5, 0.3), &context);
    }
}

/// A 1.5 chamfer of the split rim is the 45° cone all round: the part loses
/// the solid of revolution of the bevel's triangle, `π d² (R − d/3)`.
#[test]
fn a_split_top_rim_chamfers_as_one_cone() {
    const SETBACK: f64 = 1.5;
    for layout in Layout::ALL {
        let context = format!("{layout:?} chamfer");
        let mut topo = Topology::new();
        let sharp = part(&mut topo, layout);
        let rim = top_rim(&topo, sharp);
        assert!(
            rim.len() > 1,
            "{context}: the fuse left the rim whole ({rim:?})"
        );

        let result = chamfer_v2(&mut topo, sharp, &rim, SETBACK, SETBACK)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert!(!result.is_partial, "{context}: {:?}", result.failed);
        let solid = result.solid;

        let removed = PI * SETBACK * SETBACK * SETBACK.mul_add(-1.0 / 3.0, R);
        assert_sound(&topo, solid, layout.sharp_volume() - removed, &context);

        let cones: Vec<_> = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .filter_map(|face| match topo.face(face).unwrap().surface() {
                FaceSurface::Cone(cone) => Some(cone.clone()),
                _ => None,
            })
            .collect();
        // A rim in an inner wire of the unified wall: one closed contact
        // circle and one seamed cone. In the wall's outer wire: one band per
        // rim arc, all on one cone.
        let bands = match layout {
            Layout::BackCorner => 1,
            Layout::BackFace => rim.len(),
        };
        assert_eq!(cones.len(), bands, "{context}: cone bands");
        for cone in &cones {
            assert!(
                (cone.half_angle() - PI / 4.0).abs() < 1e-9
                    && (cone.apex() - cones[0].apex()).length() < 1e-9
                    && cone.axis().dot(cones[0].axis()) > 1.0 - 1e-12,
                "{context}: one 45° bevel"
            );
        }
        let cap_edges = assert_cap_ring(&topo, solid, R - SETBACK, &context);
        if matches!(layout, Layout::BackCorner) {
            let band = band_wires(&topo, solid, FaceKind::Cone);
            assert_eq!((cap_edges, band), (1, 1), "{context}");
        }

        // In from both faces by 0.2 + 0.2 < 1.5: bevelled away; by
        // 1.6 + 0.1 > 1.5: material.
        assert_probes(&topo, solid, layout, (0.2, 0.2), (1.6, 0.1), &context);
    }
}

#[derive(Clone, Copy)]
enum FaceKind {
    Torus,
    Cone,
}

/// The number of wires of the solid's one band face of `kind`.
fn band_wires(topo: &Topology, solid: SolidId, kind: FaceKind) -> usize {
    let bands: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(
                (kind, topo.face(face).unwrap().surface()),
                (FaceKind::Torus, FaceSurface::Torus(_)) | (FaceKind::Cone, FaceSurface::Cone(_))
            )
        })
        .collect();
    assert_eq!(bands.len(), 1, "one band");
    1 + topo.face(bands[0]).unwrap().inner_wires().len()
}

/// The planar face at the boss's top, which must be bounded by circle arcs
/// of `radius` alone, once round: the number of its edges.
fn assert_cap_ring(topo: &Topology, solid: SolidId, radius: f64, context: &str) -> usize {
    let cap = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            let face = topo.face(face).unwrap();
            matches!(face.surface(), FaceSurface::Plane { .. })
                && face.effective_plane_normal().unwrap().z() > 0.999
                && topo
                    .wire(face.outer_wire())
                    .unwrap()
                    .edges()
                    .iter()
                    .all(|use_| {
                        let edge = topo.edge(use_.edge()).unwrap();
                        (topo.vertex(edge.start()).unwrap().point().z() - H).abs() < 1e-9
                    })
        })
        .expect("top cap");
    let face = topo.face(cap).unwrap();
    assert!(face.inner_wires().is_empty(), "{context}: cap holes");
    let uses = topo.wire(face.outer_wire()).unwrap().edges();
    let mut turn = 0.0;
    for use_ in uses {
        let edge = topo.edge(use_.edge()).unwrap();
        let EdgeCurve::Circle(circle) = edge.curve() else {
            panic!("{context}: cap edge {}", edge.curve().type_tag());
        };
        assert!(
            (circle.radius() - radius).abs() < 1e-9,
            "{context}: cap radius"
        );
        let (t0, t1) = edge.strict_domain().unwrap();
        turn += t1 - t0;
    }
    assert!((turn - TAU).abs() < 1e-9, "{context}: cap turns {turn}");
    uses.len()
}

/// A blend result that reports success must be a closed, valid solid; a
/// refusal (an error, or the failed edges of a partial result) is fine.
/// Returns whether it built.
fn built_sound(
    topo: &Topology,
    sharp: SolidId,
    result: Result<remus_blend::BlendResult, String>,
    context: &str,
) -> bool {
    let Ok(result) = result else {
        return false;
    };
    if result.is_partial || !result.failed.is_empty() || result.solid == sharp {
        return false;
    }
    let report = validate_solid(topo, result.solid).unwrap();
    assert_eq!(report.error_count(), 0, "{context}: {report:?}");
    for deflection in [0.05, 0.01] {
        let mesh = tessellate_solid(topo, result.solid, deflection).unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "{context}: open mesh at {deflection}"
        );
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "{context} at {deflection}"
        );
    }
    true
}

/// A boss on the block's corner standing 1 above the block top: its wall is
/// exposed down to its foot over three quarters of the turn, and only down
/// to the block top (1 below the rim) over the last quarter. A 1.5 round or
/// chamfer of the rim would put its wall contact 0.5 below the block top, off
/// the wall over that quarter, so it must not ship as a full band: before
/// the fix both came back complete and valid with an open mesh (34 and 26
/// boundary edges at 0.05). A 0.5 round and chamfer stay above the block top
/// and build, against their closed forms.
#[test]
fn a_rim_setback_past_where_the_wall_is_exposed_is_refused() {
    const HEIGHT: f64 = 21.0;
    let layout = Layout::BackCorner;
    // The boss above the block top is a full cylinder 1 tall; the block
    // keeps a quarter of the boss's footprint, which stands on its top.
    let sharp_volume =
        (PI * R * R).mul_add(0.75f64.mul_add(TOP, HEIGHT - TOP), WIDTH * DEPTH * TOP);
    for (kind, size) in [
        ("fillet", 1.5),
        ("chamfer", 1.5),
        ("fillet", 0.5),
        ("chamfer", 0.5),
    ] {
        let context = format!("{kind} {size} on a boss 1 above the block");
        let mut topo = Topology::new();
        let sharp = part_at(&mut topo, layout, HEIGHT, 0.0);
        let rim = rim_at(&topo, sharp, HEIGHT);
        assert!(rim.len() > 1, "{context}: the fuse left the rim whole");
        let result = if kind == "fillet" {
            fillet_cascade(&mut topo, sharp, &rim, size)
        } else {
            chamfer_v2(&mut topo, sharp, &rim, size, size)
        }
        .map_err(|error| error.to_string());
        let solid = result.as_ref().map(|r| r.solid).ok();
        let built = built_sound(&topo, sharp, result, &context);
        if size > HEIGHT - TOP {
            // Sound if it built at all; this rebuild must not be what built it.
            if built {
                let solid = solid.unwrap();
                assert!(
                    solid_faces(&topo, solid).unwrap().iter().all(|&face| {
                        !matches!(
                            topo.face(face).unwrap().surface(),
                            FaceSurface::Torus(_) | FaceSurface::Cone(_)
                        )
                    }),
                    "{context}: a full band below the block top"
                );
            }
            continue;
        }
        assert!(built, "{context}: refused");
        let solid = solid.unwrap();
        let removed = if kind == "fillet" {
            let spandrel = size * size * (1.0 - PI / 4.0);
            let centroid = size * 3.0f64.mul_add(-PI, 10.0) / 3.0f64.mul_add(-PI, 12.0);
            TAU * spandrel * (R - centroid)
        } else {
            PI * size * size * size.mul_add(-1.0 / 3.0, R)
        };
        let volume = solid_volume(&topo, solid, 0.01).unwrap();
        let expected = sharp_volume - removed;
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "{context}: volume {volume}, closed form {expected}"
        );
    }
}

/// Far from the origin, a split rim asked for 1.50 on one arc and 1.55 on
/// the others is no one band: before the fix the arcs' cones were compared
/// at a tolerance that grows with the distance from the origin (0.1 at 1e6),
/// so the arcs were grouped and the whole rim chamfered at one of the two
/// setbacks, reported as a success. It refuses, as an unsplit request it
/// cannot build does; the same rim asked for 1.5 all round still builds
/// one cone there.
#[test]
fn mixed_setbacks_on_a_split_rim_far_from_the_origin_are_refused() {
    const SHIFT: f64 = 1.0e6;
    let layout = Layout::BackCorner;
    for mixed in [true, false] {
        let context = format!(
            "{} setbacks at x + 1e6",
            if mixed { "mixed" } else { "equal" }
        );
        let mut topo = Topology::new();
        let sharp = part_at(&mut topo, layout, H, SHIFT);
        let rim = top_rim(&topo, sharp);
        assert!(rim.len() > 1, "{context}: the fuse left the rim whole");
        let mut builder = ChamferBuilder::new(&mut topo, sharp);
        if mixed {
            builder.add_edges_symmetric(&rim[..1], 1.50);
            builder.add_edges_symmetric(&rim[1..], 1.55);
        } else {
            builder.add_edges_symmetric(&rim, 1.5);
        }
        let result = builder.build().map_err(|error| error.to_string());
        let solid = result.as_ref().map(|r| r.solid).ok();
        let built = built_sound(&topo, sharp, result, &context);
        if mixed {
            assert!(!built, "{context}: built one band for two setbacks");
            continue;
        }
        assert!(built, "{context}: refused");
        let solid = solid.unwrap();
        let cones = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
            .count();
        assert_eq!(cones, 1, "{context}: one cone band");
        let removed = PI * 1.5 * 1.5 * 1.5f64.mul_add(-1.0 / 3.0, R);
        let expected = layout.sharp_volume() - removed;
        let volume = solid_volume(&topo, solid, 0.01).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-7 * expected,
            "{context}: volume {volume}, closed form {expected}"
        );
    }
}
