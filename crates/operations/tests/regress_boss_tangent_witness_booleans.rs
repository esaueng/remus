//! Regression (#2072): the partial boss-wall resize's witness booleans
//! (`push_pull/wall_witness.rs`) on a block whose boss stands over one side
//! and is tangent to another, through the public boolean API, and the
//! resizes they let the boolean rung build.
//!
//! A boss tangent to a block side pinches the block's top and bottom: a
//! small cusp face is left between the side, the tangent side and the boss
//! rim. The witness strips the boss with a cutter (the cylinder 2 % outside
//! the boss less the prism behind the wall's side plane), so the cutter's
//! rim runs just outside the boss rim, round the cusp. Four engine defects
//! refused that cut (or its fuse) on the edit-qualify generator's
//! boss-diameter cases; two are fixed:
//!
//! - The crescent between the boss rim and the cutter rim (0.18 wide on a
//!   r9 boss) was wound by the chord polygon of four samples per arc, whose
//!   sagitta is wider than the crescent: it came out reversed.
//! - Classifying that crescent sampled it against the polygon of its
//!   vertices, which crosses it, and landed in the boss disc: the fuse
//!   dropped it.
//!
//! Two were not. The coplanar phase sections the block's top with the
//! chord of the cutter's rim arc even where the regular phase has already
//! sectioned it with part of the arc itself; the chord crosses the cusp,
//! which the arc passes by, and the splitter's overlapping pieces cannot
//! be assembled. Skipping such chords by the sections' coverage of the
//! arc's stretch inside the target was refused in four review rounds.
//! The phase now skips the chord only of an arc lying whole within one
//! section of the target with the face the arc bounds, on its own circle,
//! which seed 514's cutter rim does: its strip builds at every scale, and
//! so do its resizes (at scales 1 and 100 the face splitter's chart
//! rescue, which no longer reads sections along the face's own edges,
//! already partitioned the block top). And
//! same-domain grouping joins the block's top and the cusp, two faces of
//! one operand that meet only at the tangent point, through the cutter's
//! coplanar face that overlaps both, and drops the cusp as a copy of the
//! top, so the shell comes out open. Nothing proves two faces apart where
//! they touch, so the strips of seeds 31 and 441 still refuse.
//!
//! Their resizes build all the same: when the strip refuses, the witness is
//! built again on a copy whose unified boss wall is split back at the
//! block's top, by the fuse with the new cylinder for a wall that grows and,
//! for one that shrinks, by the strip and fuse after first growing the wall
//! 1 % off the side it was tangent to, so the strip's cap meets no pinch
//! (`wall_witness.rs`, `detour`). The boolean rung still accepts the result
//! only against the edit's reading. Seed 561's wall, whose seam runs through
//! its partial turn, splits at two gaps; seed 31's shrinks, whose 1 % growth
//! crosses the block's side next to its corner, still refuse.
//!
//! Every outcome is pinned: each scale of each strip and each resize
//! either refuses with its typed error, leaving the source byte for byte
//! as it was before the call and as a fresh build makes it, or builds a
//! result checked against its closed-form volume, an exact plane and
//! cylinder census, strict validation, watertight meshes at two
//! deflections, ray-cast probes and its closed-form material either side
//! of every face; the booleans at three scales.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_io::arena_io::serialize_solid;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_offset::{OffsetError, RefusalKind};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::resize_cylindrical_face;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

const SCALES: [f64; 3] = [0.01, 1.0, 100.0];

/// The witness's outer reach and axial overrun (`OUTER_REACH`,
/// `AXIAL_REACH` in `wall_witness.rs`).
const REACH: f64 = 1.02;
const OVER: f64 = 0.05;

/// A generator part: a block with its corner at `min` and a boss standing
/// on its bottom plane.
#[derive(Clone, Copy)]
struct Part {
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
}

impl Part {
    fn scaled(self, s: f64) -> Self {
        Self {
            min: self.min.map(|v| v * s),
            size: self.size.map(|v| v * s),
            centre: self.centre.map(|v| v * s),
            radius: self.radius * s,
            height: self.height * s,
        }
    }

    fn block_volume(self) -> f64 {
        self.size[0] * self.size[1] * self.size[2]
    }
}

/// Seed 31: a block with an r9 boss over its `x_min` side and tangent to its
/// `y_max` side, taller than the block.
const SEED_31: Part = Part {
    min: [31.0, 25.0],
    size: [35.5, 45.5, 28.0],
    centre: [32.25, 61.5],
    radius: 9.0,
    height: 40.0,
};

/// Seed 441: an r18.75 boss over the block's `x_min` side and tangent to its
/// `y_max` side.
const SEED_441: Part = Part {
    min: [11.5, 35.0],
    size: [70.0, 71.0, 28.5],
    centre: [20.25, 87.25],
    radius: 18.75,
    height: 43.5,
};

/// Seed 561: an r9.25 boss over the block's `x_max` side and tangent to its
/// `y_min` side, its seam (`+x`) on the partial turn outside the block.
const SEED_561: Part = Part {
    min: [38.5, 36.5],
    size: [38.0, 47.0, 16.0],
    centre: [72.5, 45.75],
    radius: 9.25,
    height: 23.0,
};

/// Seed 514: an r9.25 boss centred on the block's `y_min` side and tangent
/// to its `x_max` side at the block's corner.
const SEED_514: Part = Part {
    min: [22.0, -25.0],
    size: [38.5, 64.0, 26.0],
    centre: [51.25, -25.0],
    radius: 9.25,
    height: 42.5,
};

/// Seed 638: an r10.75 boss over the block's `y_min` side and tangent to its
/// `x_max` side, whose edits spent most of a second in the face splitter.
const SEED_638: Part = Part {
    min: [-27.0, 36.0],
    size: [70.0, 62.0, 28.0],
    centre: [32.25, 40.25],
    radius: 10.75,
    height: 41.5,
};

fn placed_box(topo: &mut Topology, min: [f64; 3], size: [f64; 3]) -> SolidId {
    let solid = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(min[0], min[1], min[2])).unwrap();
    solid
}

/// A cylinder about the vertical through `base`, its seam turned `seam`
/// radians from `+x` (the witness turns its cylinders' seams clear of the
/// prism).
fn placed_cylinder(
    topo: &mut Topology,
    base: [f64; 3],
    radius: f64,
    height: f64,
    seam: f64,
) -> SolidId {
    let solid = make_cylinder(topo, radius, height).unwrap();
    let placement = Mat4::translation(base[0], base[1], base[2]) * Mat4::rotation_z(seam);
    transform_solid(topo, solid, &placement).unwrap();
    solid
}

/// The part fused and unified the way a fresh part is built.
fn build(topo: &mut Topology, part: Part) -> SolidId {
    let block = placed_box(topo, [part.min[0], part.min[1], 0.0], part.size);
    let boss = placed_cylinder(
        topo,
        [part.centre[0], part.centre[1], 0.0],
        part.radius,
        part.height,
        0.0,
    );
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    body
}

/// The witness's cutter for `part`: the cylinder of the boss's reach over the
/// boss's heights and the overrun past them, less the prism (`prism_min`,
/// `prism_max` in x and y) behind the wall's side plane, from below the
/// overrun up to the block's top.
fn cutter(
    topo: &mut Topology,
    part: Part,
    prism_min: [f64; 2],
    prism_max: [f64; 2],
    seam: f64,
) -> SolidId {
    let over = OVER * part.height;
    let reach = REACH * part.radius;
    let cylinder = placed_cylinder(
        topo,
        [part.centre[0], part.centre[1], -over],
        reach,
        over.mul_add(2.0, part.height),
        seam,
    );
    let prism = placed_box(
        topo,
        [prism_min[0], prism_min[1], -2.0 * over],
        [
            prism_max[0] - prism_min[0],
            prism_max[1] - prism_min[1],
            over.mul_add(2.0, part.size[2]),
        ],
    );
    boolean(topo, BooleanOp::Cut, cylinder, prism).unwrap()
}

/// The prism the witness keeps for a wall over the block's `x_min` side: the
/// square of half-width twice the reach about the axis, on the block's side.
fn prism_behind_x_min(part: Part) -> ([f64; 2], [f64; 2]) {
    let half = 2.0 * REACH * part.radius;
    (
        [part.min[0], part.centre[1] - half],
        [part.centre[0] + half, part.centre[1] + half],
    )
}

/// The same for a wall over the block's `y_min` side.
fn prism_behind_y_min(part: Part) -> ([f64; 2], [f64; 2]) {
    let half = 2.0 * REACH * part.radius;
    (
        [part.centre[0] - half, part.min[1]],
        [part.centre[0] + half, part.centre[1] + half],
    )
}

/// `solid` is exact (a handful of plane and cylinder faces), strictly valid,
/// meshes watertight at two deflections, has `volume`, and classifies
/// `probes` as given.
fn assert_solid(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    assert_body(topo, solid, volume, probes, Validation::Strict, label);
}

/// What validation a result must pass.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Validation {
    /// No issue at all.
    Strict,
    /// No error. The resizes' unified boss wall keeps its seam slit and the
    /// ring above the block as cycles touching its outer wire (the boolean
    /// rung's `unify_faces_checked`, as a fresh part is built); the validator
    /// warns that such a periodic face's rims are not closed cycles of their
    /// own. The rung accepts it (`verify_after::sound` reads errors only).
    NoErrors,
}

fn assert_body(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    probes: &[([f64; 3], PointClassification)],
    validation: Validation,
    label: &str,
) {
    let faces = explorer::solid_faces(topo, solid).unwrap();
    assert!(
        faces.len() < 30
            && faces.iter().all(|&face| {
                matches!(
                    topo.face(face).unwrap().surface().type_tag(),
                    "plane" | "cylinder"
                )
            }),
        "{label}: {} faces, not an exact plane and cylinder result",
        faces.len()
    );
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        report.issues.is_empty() || (validation == Validation::NoErrors && report.is_valid()),
        "{label}: validation: {:?}",
        report.issues
    );
    let measured = remus_operations::measure::solid_volume(topo, solid, 1e-4).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-9 * volume,
        "{label}: volume {measured}, expected {volume}"
    );
    let bounds = remus_operations::measure::solid_bounding_box(topo, solid).unwrap();
    for relative in [1e-3, 1e-2] {
        let deflection = relative * (bounds.max - bounds.min).length();
        let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
        assert!(
            remus_operations::tessellate::welded_mesh_quality(&mesh).is_watertight(),
            "{label}: mesh at deflection {deflection} is not watertight"
        );
    }
    let options = ClassifyOptions::default();
    for &([x, y, z], want) in probes {
        let got = classify_point(topo, solid, Point3::new(x, y, z), &options).unwrap();
        assert_eq!(got, want, "{label}: probe ({x}, {y}, {z})");
    }
}

/// The area of `{x ≥ a, y ≥ b, x² + y² ≤ r²}`, in closed form (checked against
/// quadrature in `regress_boss_resize_topology_change.rs`).
fn disc_quadrant(r: f64, a: f64, b: f64) -> f64 {
    // ∫ √(r² − x²) dx.
    let half = |x: f64| 0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * (x / r).asin());
    let lo = a.clamp(-r, r);
    if b >= r || lo >= r {
        return 0.0;
    }
    if b <= -r {
        return 2.0 * (half(r) - half(lo));
    }
    let c = r.mul_add(r, -b * b).sqrt();
    let mut area = 0.0;
    let (x0, x1) = (lo.max(-c), c);
    if x1 > x0 {
        area += half(x1) - half(x0) - b * (x1 - x0);
    }
    if b < 0.0 {
        for (x0, x1) in [(lo.max(-r), -c), (lo.max(c), r)] {
            if x1 > x0 {
                area += 2.0 * (half(x1) - half(x0));
            }
        }
    }
    area
}

/// The part with its boss at `radius`: the block, plus the disc over the
/// boss's height, less the disc's footprint inside the block (`inside`)
/// over the block's height.
fn part_volume(part: Part, radius: f64, inside: f64) -> f64 {
    part.size[2].mul_add(
        -inside,
        part.height
            .mul_add(PI * radius * radius, part.block_volume()),
    )
}

/// Strips `part`'s boss with the witness's cutter at every scale. At the
/// scales in `refuses` the cut must refuse as exact-only unattainable and
/// leave the source untouched ([`assert_source_untouched`]); at the others
/// it must build, and the strip is checked as the block (closed-form
/// volume, validation, watertight meshes, `strip_probes` and the block's
/// [`material_probes`]). When `fuse_probes` is given, a wall of
/// `new_radius` is fused back and checked against `inside` (the new disc's
/// footprint inside the block), its probes and the material of the block
/// joined with the new boss.
#[allow(clippy::too_many_arguments)]
fn strip_and_regrow(
    part: Part,
    prism: fn(Part) -> ([f64; 2], [f64; 2]),
    seam: f64,
    strip_probes: &[([f64; 3], PointClassification)],
    new_radius: f64,
    inside: f64,
    fuse_probes: Option<&[([f64; 3], PointClassification)]>,
    refuses: &[f64],
    label: &str,
) {
    for s in SCALES {
        let part = part.scaled(s);
        let mut topo = Topology::new();
        let body = build(&mut topo, part);
        let (lo, hi) = prism(part);
        let tool = cutter(&mut topo, part, lo, hi, seam);
        let at = |probes: &[([f64; 3], PointClassification)]| {
            probes
                .iter()
                .map(|&(p, c)| (p.map(|v| v * s), c))
                .collect::<Vec<_>>()
        };
        let strip_label = format!("{label} strip at scale {s}");
        let before = snapshot(&topo, body);
        let stripped = match boolean(&mut topo, BooleanOp::Cut, body, tool) {
            Err(OperationsError::ExactOnlyUnattainable { .. }) if refuses.contains(&s) => {
                assert_source_untouched(&topo, body, part, &before, &strip_label);
                continue;
            }
            Ok(_) if refuses.contains(&s) => panic!("{strip_label}: built where pinned to refuse"),
            Ok(stripped) => stripped,
            Err(error) => panic!("{strip_label}: {error}"),
        };
        assert_solid(
            &topo,
            stripped,
            part.block_volume(),
            &at(strip_probes),
            &strip_label,
        );
        assert_material(&topo, stripped, part, false, &strip_label);
        let Some(fuse_probes) = fuse_probes else {
            continue;
        };
        let wall = placed_cylinder(
            &mut topo,
            [part.centre[0], part.centre[1], 0.0],
            new_radius * s,
            part.height,
            seam,
        );
        let fuse_label = format!("{label} regrow at scale {s}");
        let regrown = boolean(&mut topo, BooleanOp::Fuse, stripped, wall)
            .unwrap_or_else(|error| panic!("{fuse_label}: {error}"));
        assert_solid(
            &topo,
            regrown,
            part_volume(part, new_radius * s, inside * s * s),
            &at(fuse_probes),
            &fuse_label,
        );
        let grown = Part {
            radius: new_radius * s,
            ..part
        };
        assert_material(&topo, regrown, grown, true, &fuse_label);
    }
}

/// After a refusal, `body` is still `part` as it was just before the call
/// (`before`, its serialization then) and as a fresh build makes it:
/// [`source_handles`], [`source_serialized`], [`source_counts`],
/// [`source_geometry`] and [`source_material`] all hold.
fn assert_source_untouched(
    topo: &Topology,
    body: SolidId,
    part: Part,
    before: &Snapshot,
    label: &str,
) {
    let mut fresh_topo = Topology::new();
    let fresh = build(&mut fresh_topo, part);
    for check in [
        source_handles(topo, body, &before.handles),
        source_serialized(topo, body, &before.bytes, &fresh_topo, fresh),
        source_counts(topo, body, &fresh_topo, fresh),
        source_geometry(topo, body, &fresh_topo, fresh),
        source_material(topo, body, part),
    ] {
        if let Err(message) = check {
            panic!("{label}: refusal {message}");
        }
    }
}

/// The source as it was just before a call: its exact serialization and
/// the raw handles of everything it reaches.
struct Snapshot {
    bytes: Vec<u8>,
    handles: Handles,
}

fn snapshot(topo: &Topology, body: SolidId) -> Snapshot {
    Snapshot {
        bytes: serialize_solid(topo, body).unwrap(),
        handles: handles(topo, body),
    }
}

/// The raw arena handles of a solid and everything it reaches, in
/// traversal order. A serialization numbers entities locally, so it cannot
/// see a handle retired and replaced by an identical entity.
#[derive(Debug, PartialEq, Eq)]
struct Handles {
    solid: SolidId,
    shells: Vec<remus_topology::shell::ShellId>,
    faces: Vec<FaceId>,
    loops: Vec<remus_topology::face_loop::LoopId>,
    coedges: Vec<remus_topology::coedge::CoedgeId>,
    wires: Vec<remus_topology::wire::WireId>,
    edges: Vec<remus_topology::edge::EdgeId>,
    vertices: Vec<remus_topology::vertex::VertexId>,
}

fn handles(topo: &Topology, solid: SolidId) -> Handles {
    let data = topo.solid(solid).unwrap();
    let mut shells = vec![data.outer_shell()];
    shells.extend_from_slice(data.inner_shells());
    let faces = explorer::solid_faces(topo, solid).unwrap();
    let loops: Vec<_> = faces
        .iter()
        .flat_map(|&face| topo.loops_of_face(face).unwrap_or(&[]).to_vec())
        .collect();
    let coedges = loops
        .iter()
        .flat_map(|&id| topo.face_loop(id).unwrap().coedges().to_vec())
        .collect();
    let wires = faces
        .iter()
        .flat_map(|&face| explorer::face_wires(topo, face).unwrap())
        .collect();
    Handles {
        solid,
        shells,
        faces,
        loops,
        coedges,
        wires,
        edges: explorer::solid_edges(topo, solid).unwrap(),
        vertices: explorer::solid_vertices(topo, solid).unwrap(),
    }
}

/// Every handle the source reached before the call still resolves, and the
/// source reaches exactly those handles now.
fn source_handles(topo: &Topology, body: SolidId, before: &Handles) -> Result<(), String> {
    let stale = topo.solid(before.solid).is_err()
        || before.shells.iter().any(|&id| topo.shell(id).is_err())
        || before.faces.iter().any(|&id| topo.face(id).is_err())
        || before.loops.iter().any(|&id| topo.face_loop(id).is_err())
        || before.coedges.iter().any(|&id| topo.coedge(id).is_err())
        || before.wires.iter().any(|&id| topo.wire(id).is_err())
        || before.edges.iter().any(|&id| topo.edge(id).is_err())
        || before.vertices.iter().any(|&id| topo.vertex(id).is_err());
    if stale {
        return Err("retired a handle the source reached before the call".into());
    }
    let now = handles(topo, body);
    if &now == before {
        Ok(())
    } else {
        Err(format!(
            "changed the source's handles: {now:?}, before the call {before:?}"
        ))
    }
}

/// The source's exact arena serialization (every entity, curve, surface,
/// pcurve and tolerance, bit for bit) is what it was just before the call,
/// and what a fresh build of the part serializes to.
fn source_serialized(
    topo: &Topology,
    body: SolidId,
    before: &[u8],
    fresh_topo: &Topology,
    fresh: SolidId,
) -> Result<(), String> {
    let now = serialize_solid(topo, body).unwrap();
    if now != before {
        return Err("changed the source's serialization since the call".into());
    }
    if now != serialize_solid(fresh_topo, fresh).unwrap() {
        return Err("left a source that serializes unlike a fresh build".into());
    }
    Ok(())
}

/// The source has the fresh build's face, edge and vertex counts.
fn source_counts(
    topo: &Topology,
    body: SolidId,
    fresh_topo: &Topology,
    fresh: SolidId,
) -> Result<(), String> {
    let (got, want) = (
        explorer::solid_entity_counts(topo, body).unwrap(),
        explorer::solid_entity_counts(fresh_topo, fresh).unwrap(),
    );
    if got == want {
        Ok(())
    } else {
        Err(format!(
            "changed the source's face, edge and vertex counts: {got:?}, fresh {want:?}"
        ))
    }
}

/// Points of `edge` at 17 parameters across its authoritative domain.
fn edge_samples(topo: &Topology, edge: remus_topology::edge::EdgeId) -> Vec<Point3> {
    let edge = topo.edge(edge).unwrap();
    let start = topo.vertex(edge.start()).unwrap().point();
    let end = topo.vertex(edge.end()).unwrap().point();
    let (t0, t1) = edge.strict_domain().unwrap();
    (0..17)
        .map(|i| {
            let t = (t1 - t0).mul_add(f64::from(i) / 16.0, t0);
            edge.curve().evaluate_with_endpoints(t, start, end)
        })
        .collect()
}

/// The source's geometry is the fresh build's to 1e-12 of the part's size,
/// in traversal order: its bounding box, every vertex position, every
/// edge's curve type and points at 17 parameters, every face's orientation
/// and carrier (a plane's normal and offset; a curved carrier on a 5 × 5
/// grid over the parameter range its boundary covers), and its validation
/// report.
#[allow(clippy::too_many_lines)]
fn source_geometry(
    topo: &Topology,
    body: SolidId,
    fresh_topo: &Topology,
    fresh: SolidId,
) -> Result<(), String> {
    let got = remus_operations::measure::solid_bounding_box(topo, body).unwrap();
    let want = remus_operations::measure::solid_bounding_box(fresh_topo, fresh).unwrap();
    let size = (want.max - want.min).length();
    let tol = 1e-12 * size;
    if (got.min - want.min).length() > tol || (got.max - want.max).length() > tol {
        return Err(format!("moved the source's box: {got:?}, fresh {want:?}"));
    }
    let vertices = |topo: &Topology, solid: SolidId| {
        explorer::solid_vertices(topo, solid)
            .unwrap()
            .into_iter()
            .map(|vertex| topo.vertex(vertex).unwrap().point())
            .collect::<Vec<_>>()
    };
    let (got, want) = (vertices(topo, body), vertices(fresh_topo, fresh));
    if got.len() != want.len() {
        return Err(format!(
            "changed the source's vertex count: {}, fresh {}",
            got.len(),
            want.len()
        ));
    }
    for (i, (p, q)) in got.iter().zip(&want).enumerate() {
        if (*p - *q).length() > tol {
            return Err(format!("moved the source's vertex {i}: {p:?}, fresh {q:?}"));
        }
    }
    let edges = |topo: &Topology, solid: SolidId| explorer::solid_edges(topo, solid).unwrap();
    let (got, want) = (edges(topo, body), edges(fresh_topo, fresh));
    if got.len() != want.len() {
        return Err(format!(
            "changed the source's edge count: {}, fresh {}",
            got.len(),
            want.len()
        ));
    }
    for (i, (&a, &b)) in got.iter().zip(&want).enumerate() {
        let (ta, tb) = (
            topo.edge(a).unwrap().curve().type_tag(),
            fresh_topo.edge(b).unwrap().curve().type_tag(),
        );
        if ta != tb {
            return Err(format!(
                "changed the source's edge {i}: a {ta}, fresh a {tb}"
            ));
        }
        for (p, q) in edge_samples(topo, a)
            .iter()
            .zip(&edge_samples(fresh_topo, b))
        {
            if (*p - *q).length() > tol {
                return Err(format!(
                    "changed the source's edge {i} ({ta}): {p:?}, fresh {q:?}"
                ));
            }
        }
    }
    let faces = |topo: &Topology, solid: SolidId| explorer::solid_faces(topo, solid).unwrap();
    let (got, want) = (faces(topo, body), faces(fresh_topo, fresh));
    if got.len() != want.len() {
        return Err(format!(
            "changed the source's face count: {}, fresh {}",
            got.len(),
            want.len()
        ));
    }
    for (i, (&a, &b)) in got.iter().zip(&want).enumerate() {
        let (fa, fb) = (topo.face(a).unwrap(), fresh_topo.face(b).unwrap());
        let same = fa.is_reversed() == fb.is_reversed()
            && match (fa.surface(), fb.surface()) {
                (FaceSurface::Plane { normal: n, d }, FaceSurface::Plane { normal: m, d: e }) => {
                    (*n - *m).length() <= 1e-12 && (d - e).abs() <= tol
                }
                (s, t) if s.type_tag() == t.type_tag() => {
                    // The parameter range the fresh face's boundary covers.
                    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
                    for edge in explorer::face_edges(fresh_topo, b).unwrap() {
                        for p in edge_samples(fresh_topo, edge) {
                            if let Some((u, v)) = t.project_point(p) {
                                lo = [lo[0].min(u), lo[1].min(v)];
                                hi = [hi[0].max(u), hi[1].max(v)];
                            }
                        }
                    }
                    lo[0].is_finite()
                        && (0..5).all(|j| {
                            (0..5).all(|k| {
                                let u = (hi[0] - lo[0]).mul_add(f64::from(j) / 4.0, lo[0]);
                                let v = (hi[1] - lo[1]).mul_add(f64::from(k) / 4.0, lo[1]);
                                match (s.evaluate(u, v), t.evaluate(u, v)) {
                                    (Some(p), Some(q)) => (p - q).length() <= tol,
                                    _ => false,
                                }
                            })
                        })
                }
                _ => false,
            };
        if !same {
            return Err(format!(
                "changed the source's face {i}: {:?} (reversed {}), fresh {:?} (reversed {})",
                fa.surface(),
                fa.is_reversed(),
                fb.surface(),
                fb.is_reversed()
            ));
        }
    }
    let issues = |topo: &Topology, solid: SolidId| {
        remus_operations::validate::validate_solid(topo, solid)
            .unwrap()
            .issues
            .iter()
            .map(|issue| format!("{:?}: {}", issue.severity, issue.description))
            .collect::<Vec<_>>()
    };
    let (got, want) = (issues(topo, body), issues(fresh_topo, fresh));
    if got == want {
        Ok(())
    } else {
        Err(format!(
            "changed the source's validation report: {got:?}, fresh {want:?}"
        ))
    }
}

/// Probes a small step either side of every face of `part`'s block and
/// boss: over a 3 × 3 grid on each block side, top and bottom, round the
/// boss wall at eight angles and two heights, and over its cap and bottom.
/// Each carries the closed-form material of the block's box, joined with
/// the boss's cylinder when `boss` holds; probes nearer either one's
/// boundary than a quarter step are left out.
fn material_probes(part: Part, boss: bool) -> Vec<([f64; 3], PointClassification)> {
    let [x0, y0] = part.min;
    let [sx, sy, top] = part.size;
    let [cx, cy] = part.centre;
    let (r, h) = (part.radius, part.height);
    let step = 0.02 * sx.min(sy).min(top).min(r);
    // Signed distances to the box and the cylinder (negative inside).
    let in_box = |[x, y, z]: [f64; 3]| {
        let d = [
            (x0 - x).max(x - x0 - sx),
            (y0 - y).max(y - y0 - sy),
            (-z).max(z - top),
        ];
        let outside = d.iter().map(|v| v.max(0.0).powi(2)).sum::<f64>().sqrt();
        outside + d[0].max(d[1]).max(d[2]).min(0.0)
    };
    let in_boss = |[x, y, z]: [f64; 3]| {
        let d = [(x - cx).hypot(y - cy) - r, (-z).max(z - h)];
        d[0].max(0.0).hypot(d[1].max(0.0)) + d[0].max(d[1]).min(0.0)
    };
    let mut points = Vec::new();
    let thirds: [f64; 3] = [0.2, 0.5, 0.8];
    for a in thirds {
        for b in thirds {
            let (x, y, z) = (a.mul_add(sx, x0), b.mul_add(sy, y0), b * top);
            let y_on = a.mul_add(sy, y0);
            for sign in [-1.0, 1.0] {
                let s = sign * step;
                points.push([x0 + s, y_on, z]);
                points.push([x0 + sx + s, y_on, z]);
                points.push([x, y0 + s, z]);
                points.push([x, y0 + sy + s, z]);
                points.push([x, y, s]);
                points.push([x, y, top + s]);
            }
        }
    }
    for k in 0..8 {
        let angle = f64::from(k).mul_add(PI / 4.0, PI / 8.0);
        let (c, s) = (angle.cos(), angle.sin());
        for z in [0.25 * h, 0.75 * h] {
            for reach in [r - step, r + step] {
                points.push([reach.mul_add(c, cx), reach.mul_add(s, cy), z]);
            }
        }
        for z in [h - step, h + step, -step] {
            points.push([(0.5 * r).mul_add(c, cx), (0.5 * r).mul_add(s, cy), z]);
        }
    }
    points
        .into_iter()
        .filter_map(|p| {
            let (b, c) = (in_box(p), in_boss(p));
            if b.abs() < 0.25 * step || c.abs() < 0.25 * step {
                return None;
            }
            let inside = b < 0.0 || (boss && c < 0.0);
            Some((p, if inside { Inside } else { Outside }))
        })
        .collect()
}

/// `solid` holds material exactly where the probes say (checked first on a
/// fresh build of `part` when `against` is given, so a wrong closed form
/// cannot pass).
fn material_matches(
    topo: &Topology,
    solid: SolidId,
    probes: &[([f64; 3], PointClassification)],
    against: Option<Part>,
) -> Result<(), String> {
    let fresh = against.map(|part| {
        let mut fresh_topo = Topology::new();
        let fresh = build(&mut fresh_topo, part);
        (fresh_topo, fresh)
    });
    let options = ClassifyOptions::default();
    for &([x, y, z], want) in probes {
        let point = Point3::new(x, y, z);
        if let Some((fresh_topo, fresh)) = &fresh {
            assert_eq!(
                classify_point(fresh_topo, *fresh, point, &options).unwrap(),
                want,
                "fresh part at ({x}, {y}, {z})"
            );
        }
        let got = classify_point(topo, solid, point, &options).unwrap();
        if got != want {
            return Err(format!(
                "changed the material at ({x}, {y}, {z}): {got:?}, closed form {want:?}"
            ));
        }
    }
    Ok(())
}

/// A 24 × 24 × 24 lattice over the box of `part`'s block (joined with its
/// boss when `boss` holds) grown by 2 % of its diagonal each way, each
/// point with that solid's closed-form material. Points within 1e-6 of the
/// diagonal of the block's or the boss's boundary are left out.
fn lattice_probes(part: Part, boss: bool) -> Vec<([f64; 3], PointClassification)> {
    let [x0, y0] = part.min;
    let [sx, sy, top] = part.size;
    let [cx, cy] = part.centre;
    let (r, h) = (part.radius, part.height);
    let (mut lo, mut hi) = ([x0, y0, 0.0], [x0 + sx, y0 + sy, top]);
    if boss {
        lo = [lo[0].min(cx - r), lo[1].min(cy - r), 0.0];
        hi = [hi[0].max(cx + r), hi[1].max(cy + r), hi[2].max(h)];
    }
    let diagonal = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(hi[2] - lo[2]);
    let (grow, band) = (0.02 * diagonal, 1e-6 * diagonal);
    let at = |k: usize, i: usize| {
        #[allow(clippy::cast_precision_loss)]
        let t = (i as f64 + 0.5) / 24.0;
        (2.0f64.mul_add(grow, hi[k] - lo[k])).mul_add(t, lo[k] - grow)
    };
    let mut probes = Vec::new();
    for i in 0..24 {
        for j in 0..24 {
            for k in 0..24 {
                let [x, y, z] = [at(0, i), at(1, j), at(2, k)];
                let block = [
                    (x0 - x).max(x - x0 - sx),
                    (y0 - y).max(y - y0 - sy),
                    (-z).max(z - top),
                ];
                let wall = [(x - cx).hypot(y - cy) - r, (-z).max(z - h)];
                // Within the band of a face's plane or surface over its extent.
                let near_block =
                    block.iter().any(|d| d.abs() < band) && block.iter().all(|d| *d < band);
                let near_boss =
                    wall.iter().any(|d| d.abs() < band) && wall.iter().all(|d| *d < band);
                if near_block || near_boss {
                    continue;
                }
                let inside =
                    block.iter().all(|d| *d < 0.0) || (boss && wall.iter().all(|d| *d < 0.0));
                probes.push(([x, y, z], if inside { Inside } else { Outside }));
            }
        }
    }
    probes
}

/// A built `solid` holds the closed-form material of `part`'s block (joined
/// with its boss when `boss` holds) at every [`material_probes`] point and
/// every [`lattice_probes`] point.
fn assert_material(topo: &Topology, solid: SolidId, part: Part, boss: bool, label: &str) {
    for probes in [material_probes(part, boss), lattice_probes(part, boss)] {
        if let Err(message) = material_matches(topo, solid, &probes, None) {
            panic!("{label}: {message}");
        }
    }
}

/// The source holds material where `part` does and none where it does not,
/// at every one of its [`material_probes`].
fn source_material(topo: &Topology, body: SolidId, part: Part) -> Result<(), String> {
    material_matches(topo, body, &material_probes(part, true), Some(part))
}

/// The refusal check tells a source moved by a millionth of its size along
/// `x` apart from the fresh part.
#[test]
#[should_panic(expected = "refusal left a source that serializes unlike a fresh build")]
fn a_translated_source_is_not_untouched() {
    let part = SEED_31;
    let mut moved = part;
    moved.min[0] += 1e-6 * part.size[0];
    moved.centre[0] += 1e-6 * part.size[0];
    let mut topo = Topology::new();
    let body = build(&mut topo, moved);
    let before = snapshot(&topo, body);
    assert_source_untouched(&topo, body, part, &before, "translated");
}

/// A boss of half the radius: the serialization, the counts, the geometry
/// and the material each tell it apart.
#[test]
fn a_resized_source_is_not_untouched() {
    let part = SEED_514;
    let mut resized = part;
    resized.radius *= 0.5;
    let mut topo = Topology::new();
    let body = build(&mut topo, resized);
    let before = serialize_solid(&topo, body).unwrap();
    let mut fresh_topo = Topology::new();
    let fresh = build(&mut fresh_topo, part);
    assert!(source_serialized(&topo, body, &before, &fresh_topo, fresh).is_err());
    assert!(source_counts(&topo, body, &fresh_topo, fresh).is_err());
    assert!(source_geometry(&topo, body, &fresh_topo, fresh).is_err());
    let material = source_material(&topo, body, part).unwrap_err();
    assert!(material.contains("material"), "{material}");
}

/// Review of #2128 (round 4): `part` with its block's `x_min` side moved
/// half a unit in, its `x_max` side and boss where they were. The box, the
/// counts and the probes of round 3 all match the part.
fn x_min_moved_in(part: Part) -> Part {
    let mut moved = part;
    moved.min[0] += 0.5;
    moved.size[0] -= 0.5;
    moved
}

/// The `x_min`-moved sources keep the part's counts, and the serialization,
/// geometry and material checks each tell them apart, the material at the
/// review's probes among others.
#[test]
fn an_x_min_moved_source_is_told_apart_by_geometry_and_material() {
    for (part, probe) in [
        (SEED_31, [31.25, 30.0, 10.0]),
        (SEED_441, [11.75, 40.0, 10.0]),
    ] {
        let mut topo = Topology::new();
        let body = build(&mut topo, x_min_moved_in(part));
        let before = serialize_solid(&topo, body).unwrap();
        let mut fresh_topo = Topology::new();
        let fresh = build(&mut fresh_topo, part);
        assert!(source_serialized(&topo, body, &before, &fresh_topo, fresh).is_err());
        assert_eq!(source_counts(&topo, body, &fresh_topo, fresh), Ok(()));
        let geometry = source_geometry(&topo, body, &fresh_topo, fresh).unwrap_err();
        assert!(geometry.contains("moved the source's vertex"), "{geometry}");
        assert!(source_material(&topo, body, part).is_err());
        assert!(material_matches(&topo, body, &[(probe, Inside)], Some(part)).is_err());
    }
}

/// Seed 31 with its `x_min` side moved in fails the refusal check.
#[test]
#[should_panic(expected = "refusal")]
fn seed_31_x_min_moved_source_is_not_untouched() {
    let mut topo = Topology::new();
    let body = build(&mut topo, x_min_moved_in(SEED_31));
    let before = snapshot(&topo, body);
    assert_source_untouched(&topo, body, SEED_31, &before, "seed 31, x_min moved in");
}

/// Seed 441 with its `x_min` side moved in fails the refusal check.
#[test]
#[should_panic(expected = "refusal")]
fn seed_441_x_min_moved_source_is_not_untouched() {
    let mut topo = Topology::new();
    let body = build(&mut topo, x_min_moved_in(SEED_441));
    let before = snapshot(&topo, body);
    assert_source_untouched(&topo, body, SEED_441, &before, "seed 441, x_min moved in");
}

/// Review of #2128 (re-check of round 4): seed 514 with its block's longest
/// straight top-front edge (on `y = y_min`, `z = top`) replaced in place by
/// a quadratic bowed `0.001` into the block, with the same end vertices and
/// tolerances (and its whole `[0, 1]` domain as its trim). That takes
/// material away, yet the counts, vertices, carriers and probes all match
/// the part.
fn bow_top_front_edge(topo: &mut Topology, body: SolidId, part: Part) {
    use remus_math::nurbs::NurbsCurve;
    use remus_topology::edge::EdgeCurve;
    let [_, y0] = part.min;
    let top = part.size[2];
    let on = |p: Point3| (p.y() - y0).abs() < 1e-9 && (p.z() - top).abs() < 1e-9;
    let (edge, start, end) = explorer::solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .filter_map(|id| {
            let edge = topo.edge(id).unwrap();
            let start = topo.vertex(edge.start()).unwrap().point();
            let end = topo.vertex(edge.end()).unwrap().point();
            (matches!(edge.curve(), EdgeCurve::Line) && on(start) && on(end))
                .then_some((id, start, end))
        })
        .max_by(|a, b| (a.2 - a.1).length().total_cmp(&(b.2 - b.1).length()))
        .expect("a straight top-front edge");
    // A quadratic Bézier's middle control point twice the bow off the chord
    // puts its midpoint the bow off it.
    let middle = Point3::new(0.5 * (start.x() + end.x()), start.y() + 0.002, top);
    let curve = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![start, middle, end],
        vec![1.0; 3],
    )
    .unwrap();
    let edge = topo.edge_mut(edge).unwrap();
    edge.set_curve(EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((0.0, 1.0)));
}

/// The bowed edge keeps the part's counts, vertices and probed material, and
/// loses volume, but fails the serialization and edge checks.
#[test]
fn a_bowed_edge_is_told_apart() {
    let part = SEED_514;
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let before = serialize_solid(&topo, body).unwrap();
    bow_top_front_edge(&mut topo, body, part);
    let mut fresh_topo = Topology::new();
    let fresh = build(&mut fresh_topo, part);
    let serialized = source_serialized(&topo, body, &before, &fresh_topo, fresh).unwrap_err();
    assert!(serialized.contains("since the call"), "{serialized}");
    assert_eq!(source_counts(&topo, body, &fresh_topo, fresh), Ok(()));
    let geometry = source_geometry(&topo, body, &fresh_topo, fresh).unwrap_err();
    assert!(geometry.contains("changed the source's edge"), "{geometry}");
    // The probes stand clear of the bow, and the solid has lost material.
    assert_eq!(source_material(&topo, body, part), Ok(()));
    let volume = |topo: &Topology, solid: SolidId| {
        remus_operations::measure::solid_volume(topo, solid, 1e-4).unwrap()
    };
    let (bowed, whole) = (volume(&topo, body), volume(&fresh_topo, fresh));
    assert!(whole - bowed > 0.05, "volume {bowed}, fresh {whole}");
}

/// Seed 514 with the bowed edge fails the refusal check.
#[test]
#[should_panic(expected = "refusal changed the source's serialization since the call")]
fn seed_514_bowed_edge_source_is_not_untouched() {
    let part = SEED_514;
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let before = snapshot(&topo, body);
    bow_top_front_edge(&mut topo, body, part);
    assert_source_untouched(&topo, body, part, &before, "seed 514, bowed edge");
}

/// Review of #2128 (round 6): seed 514 with one face's boundary wires set
/// again to the same wires. That retires its loop and coedge handles for
/// new ones, which a serialization (numbering entities locally) cannot see.
fn rewire_a_face(topo: &mut Topology, body: SolidId) {
    let face = explorer::solid_faces(topo, body).unwrap()[0];
    let data = topo.face(face).unwrap();
    let (outer, inner) = (data.outer_wire(), data.inner_wires().to_vec());
    topo.set_face_boundary_wires(face, outer, inner).unwrap();
}

/// The rewired face serializes as before, but the handle check fails.
#[test]
fn a_rewired_face_is_told_apart() {
    let part = SEED_514;
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let before = snapshot(&topo, body);
    rewire_a_face(&mut topo, body);
    assert_eq!(serialize_solid(&topo, body).unwrap(), before.bytes);
    let message = source_handles(&topo, body, &before.handles).unwrap_err();
    assert!(message.contains("handle"), "{message}");
}

/// Seed 514 with a rewired face fails the refusal check.
#[test]
#[should_panic(expected = "refusal")]
fn seed_514_rewired_face_source_is_not_untouched() {
    let part = SEED_514;
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let before = snapshot(&topo, body);
    rewire_a_face(&mut topo, body);
    assert_source_untouched(&topo, body, part, &before, "seed 514, rewired face");
}

/// Seed 31: same-domain grouping still drops the cusp at the block's
/// `(x_min, y_max)` corner, so the strip refuses at every scale. Were it to
/// build, it would have to leave the block whole, the cusp included, and
/// an r5.5 wall fuse back over half a disc segment outside the block.
#[test]
fn seed_31_strip_keeps_the_cusp_and_regrows() {
    let r = 5.5;
    strip_and_regrow(
        SEED_31,
        prism_behind_x_min,
        PI,
        &[
            ([50.0, 50.0, 14.0], Inside),
            // The cusp between the sides and the boss rim, at mid-height and
            // just under the top.
            ([31.2, 70.47, 14.0], Inside),
            ([31.2, 70.47, 27.9], Inside),
            // The crescent between the boss rim and the cutter's.
            ([41.3, 61.5, 27.9], Inside),
            // The boss outside the block and above it.
            ([25.0, 61.5, 14.0], Outside),
            ([32.25, 61.5, 35.0], Outside),
        ],
        r,
        disc_quadrant(r, 31.0 - 32.25, -r - 1.0),
        Some(&[
            ([27.0, 61.5, 14.0], Inside),
            ([24.0, 61.5, 14.0], Outside),
            ([32.25, 61.5, 35.0], Inside),
            ([32.25, 68.0, 35.0], Outside),
            ([41.3, 61.5, 27.9], Inside),
            ([31.2, 70.47, 27.9], Inside),
        ]),
        &SCALES,
        "seed 31",
    );
}

/// Seed 441: the strip comes apart into an open growth shell of four faces,
/// so it refuses at every scale.
#[test]
fn seed_441_strip_keeps_the_block() {
    strip_and_regrow(
        SEED_441,
        prism_behind_x_min,
        PI,
        &[
            ([40.0, 60.0, 14.0], Inside),
            ([11.7, 105.9, 14.0], Inside),
            ([11.7, 105.9, 28.4], Inside),
            ([39.2, 87.25, 28.4], Inside),
            ([5.0, 87.25, 14.0], Outside),
            ([20.25, 87.25, 35.0], Outside),
        ],
        11.25,
        0.0,
        None,
        &SCALES,
        "seed 441",
    );
}

/// Seed 514: at every scale the strip leaves the block whole, the corner
/// where the boss is tangent to the `x_max` side included, and an r5.5 wall
/// fuses back over half a disc outside the block. At scales 1 and 100 the
/// face splitter's chart rescue without boundary sections partitions the
/// block top; at scale 0.01 the coplanar phase put the chord of the
/// cutter's rim arc across the corner until it skipped chords of arcs that
/// lie within their own face's section of the target.
#[test]
fn seed_514_strip_keeps_the_block_and_regrows() {
    let r = 5.5;
    strip_and_regrow(
        SEED_514,
        prism_behind_y_min,
        -FRAC_PI_2,
        &[
            ([40.0, 0.0, 13.0], Inside),
            ([60.4, -24.9, 13.0], Inside),
            ([60.4, -24.9, 25.9], Inside),
            ([51.25, -15.7, 25.9], Inside),
            ([51.25, -30.0, 13.0], Outside),
            ([51.25, -25.0, 35.0], Outside),
            // Review of #2128 (round 6): a notch in the front face and an
            // equal bump beside it keep the volume but flip these.
            ([58.6, -24.75, 23.5], Inside),
            ([57.5, -25.25, 23.5], Outside),
        ],
        r,
        disc_quadrant(r, -r - 1.0, 0.0),
        Some(&[
            ([51.25, -30.0, 13.0], Inside),
            ([51.25, -31.0, 13.0], Outside),
            ([51.25, -25.0, 35.0], Inside),
            ([51.25, -18.0, 35.0], Outside),
            ([60.4, -24.9, 25.9], Inside),
        ]),
        &[],
        "seed 514",
    );
}

/// Seed 638: the strip leaves the block whole, and decides it in
/// milliseconds rather than running the chart certificate out of spans
/// (most of a second per edit on main, ending in a refusal).
#[test]
fn seed_638_strip_keeps_the_block() {
    strip_and_regrow(
        SEED_638,
        prism_behind_y_min,
        -FRAC_PI_2,
        &[
            ([0.0, 60.0, 14.0], Inside),
            ([42.9, 36.2, 14.0], Inside),
            ([42.9, 36.2, 27.9], Inside),
            ([32.25, 51.1, 27.9], Inside),
            ([32.25, 31.0, 14.0], Outside),
            ([32.25, 40.25, 35.0], Outside),
        ],
        6.5,
        0.0,
        None,
        // At scale 100 the cutter's top face meets the block side at the
        // boss's tangent point, where the boss rim and the side leave the
        // pinch vertex along one direction; its established partition walks
        // through the pinch and fails the splitter's spur check, and no
        // chart reads line sections, so the cut refuses (a typed failure,
        // never a wrong solid: any result it returns is checked).
        &[100.0],
        "seed 638",
    );
}

/// The boss wall: the one cylindrical face of `radius`.
fn boss_wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    let walls: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder) if (cylinder.radius() - radius).abs() < 1e-9
            )
        })
        .collect();
    assert_eq!(walls.len(), 1, "one boss wall of radius {radius}");
    walls[0]
}

/// `part`'s boss resized to `new_radius` through the public resize: the
/// result has the new wall, `inside` as its footprint in the block, and
/// `probes`.
fn resize_case(
    part: Part,
    new_radius: f64,
    inside: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let wall = boss_wall(&topo, body, part.radius);
    let resized = resize_cylindrical_face(&mut topo, body, wall, new_radius)
        .unwrap_or_else(|error| panic!("{label}: resize refused: {error}"));
    boss_wall(&topo, resized, new_radius);
    assert_body(
        &topo,
        resized,
        part_volume(part, new_radius, inside),
        probes,
        Validation::NoErrors,
        label,
    );
    let grown = Part {
        radius: new_radius,
        ..part
    };
    assert_material(&topo, resized, grown, true, label);
    assert_like_fresh(&topo, resized, grown, label);
}

/// `solid` has the face census (faces by surface type) and the volume, to
/// 1e-9 of it, of `part` built fresh.
fn assert_like_fresh(topo: &Topology, solid: SolidId, part: Part, label: &str) {
    let mut fresh_topo = Topology::new();
    let fresh = build(&mut fresh_topo, part);
    let census = |topo: &Topology, solid: SolidId| {
        let mut types = std::collections::BTreeMap::<&'static str, usize>::new();
        for face in explorer::solid_faces(topo, solid).unwrap() {
            *types
                .entry(topo.face(face).unwrap().surface().type_tag())
                .or_default() += 1;
        }
        types
    };
    assert_eq!(
        census(topo, solid),
        census(&fresh_topo, fresh),
        "{label}: face census against the part built fresh"
    );
    let volume = |topo: &Topology, solid: SolidId| {
        remus_operations::measure::solid_volume(topo, solid, 1e-4).unwrap()
    };
    let (got, want) = (volume(topo, solid), volume(&fresh_topo, fresh));
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{label}: volume {got}, the part built fresh {want}"
    );
}

/// `part`'s boss resized to `new_radius` must refuse with an error `refusal`
/// accepts, leaving the source untouched ([`assert_source_untouched`]).
fn resize_refuses(part: Part, new_radius: f64, refusal: fn(&OperationsError) -> bool, label: &str) {
    let mut topo = Topology::new();
    let body = build(&mut topo, part);
    let wall = boss_wall(&topo, body, part.radius);
    let before = snapshot(&topo, body);
    match resize_cylindrical_face(&mut topo, body, wall, new_radius) {
        Ok(_) => panic!("{label}: built where pinned to refuse"),
        Err(error) => assert!(refusal(&error), "{label}: refused with {error:?}"),
    }
    assert_source_untouched(&topo, body, part, &before, label);
}

/// The partial-wall sweep refusal seeds 31 and 441 give.
fn sweep_may_contact(error: &OperationsError) -> bool {
    matches!(
        error,
        OperationsError::Offset(OffsetError::TopologyChange {
            kind: RefusalKind::Unproven,
            reason,
            ..
        }) if reason == "partial-wall sweep may contact a source edge"
    )
}

/// Seed 31, rungs 3 and 4: the boss grown from r9 to r9.5 and r10.75, past
/// the side it was tangent to. The witness strip refuses; the witness is
/// the source, its wall split at the block's top, fused with the new wall.
#[test]
fn seed_31_boss_grows_past_its_tangent_side() {
    for (r, label) in [(9.5, "seed 31 rung 3"), (10.75, "seed 31 rung 4")] {
        resize_case(
            SEED_31,
            r,
            // x ≥ 31 and y ≤ 70.5 about the centre (the second reflected).
            disc_quadrant(r, 31.0 - 32.25, 61.5 - 70.5),
            &[
                ([32.25, 61.5 + r - 0.2, 14.0], Inside),
                ([32.25, 61.5 + r + 0.2, 14.0], Outside),
                ([32.25 - r + 0.2, 61.5, 14.0], Inside),
                ([32.25, 61.5, 39.0], Inside),
                ([32.25, 61.5 + r - 0.2, 41.0], Outside),
                ([50.0, 50.0, 27.0], Inside),
            ],
            label,
        );
    }
}

/// Seed 31, rung 0: the boss shrunk from r9 to r5.5, off the side it was
/// tangent to, still refuses. Growing the wall 1 % off that side first
/// crosses the block's `y_max` side 0.02 from its corner on `x_min`, and the
/// boolean engine refuses that fuse; the source is left untouched.
#[test]
fn seed_31_boss_shrinks_off_its_tangent_side_and_refuses() {
    resize_refuses(SEED_31, 5.5, sweep_may_contact, "seed 31 rung 0");
}

/// Seed 441, rung 0: the boss shrunk from r18.75 to r11.25, off the side it
/// was tangent to. The witness strip refuses; the witness grows the split
/// wall 1 % past the tangent side, then strips and fuses that.
#[test]
fn seed_441_boss_shrinks_off_its_tangent_side() {
    let r = 11.25;
    resize_case(
        SEED_441,
        r,
        // x ≥ 11.5 about the centre; y ≤ 106 lies beyond the disc.
        disc_quadrant(r, 11.5 - 20.25, -r - 1.0),
        &[
            ([20.25, 87.25 + r - 0.2, 14.0], Inside),
            ([20.25, 87.25 + r + 0.2, 35.0], Outside),
            ([20.25 - r + 0.2, 87.25, 14.0], Inside),
            ([20.25 - r - 0.2, 87.25, 14.0], Outside),
            // Where the old boss stood outside the block and above it.
            ([20.25 - 15.0, 87.25, 14.0], Outside),
            ([20.25, 87.25 + 15.0, 35.0], Outside),
            ([20.25, 87.25 + 15.0, 14.0], Inside),
        ],
        "seed 441 rung 0",
    );
}

/// Seed 561, rungs 1 and 4: the boss shrunk from r9.25 to r7.75, off the
/// `y_min` side it was tangent to, and grown to r11, past it. The wall's
/// seam runs through its partial turn outside the block, so splitting it at
/// the block's top adds two arcs, one either side of the seam.
#[test]
fn seed_561_boss_shrinks_and_grows_through_its_tangent_side() {
    let r = 7.75;
    resize_case(
        SEED_561,
        r,
        // x ≤ 76.5 about the centre (reflected); y ≥ 36.5 lies beyond the
        // disc.
        disc_quadrant(r, 72.5 - 76.5, -r - 1.0),
        &[
            ([72.5 + r - 0.2, 45.75, 20.0], Inside),
            ([72.5 + r + 0.2, 45.75, 8.0], Outside),
            ([72.5, 45.75 - r + 0.2, 20.0], Inside),
            ([72.5, 45.75 - 9.0, 20.0], Outside),
            ([72.5, 45.75 - 9.0, 8.0], Inside),
            ([80.5, 45.75, 8.0], Outside),
        ],
        "seed 561 rung 1",
    );
    let r = 11.0;
    resize_case(
        SEED_561,
        r,
        // x ≤ 76.5 and y ≥ 36.5 about the centre (the first reflected).
        disc_quadrant(r, 72.5 - 76.5, 36.5 - 45.75),
        &[
            ([72.5, 45.75 - r + 0.2, 8.0], Inside),
            ([72.5, 45.75 - r - 0.2, 8.0], Outside),
            ([72.5 + r - 0.2, 45.75, 8.0], Inside),
            ([72.5 + r + 0.2, 45.75, 20.0], Outside),
            ([72.5, 45.75, 22.0], Inside),
            ([50.0, 70.0, 20.0], Outside),
        ],
        "seed 561 rung 4",
    );
}

/// Seed 514, rungs 0 and 4: the boss shrinks to r5.5, off the corner it
/// was tangent to, and grows to r11, past the `x_max` side. The
/// certificate refuses on the side tangency; the boolean rung builds both
/// once the witness strip builds at the part's own scale.
#[test]
fn seed_514_boss_shrinks_and_grows_through_its_tangent_corner() {
    let r = 5.5;
    resize_case(
        SEED_514,
        r,
        disc_quadrant(r, -r - 1.0, 0.0),
        &[
            ([51.25, -30.0, 13.0], Inside),
            ([51.25, -31.0, 13.0], Outside),
            ([51.25, -25.0, 35.0], Inside),
            ([51.25, -18.0, 35.0], Outside),
            ([58.0, -20.0, 13.0], Inside),
        ],
        "seed 514 rung 0",
    );
    let r = 11.0;
    resize_case(
        SEED_514,
        r,
        // y ≥ −25 and x ≤ 60.5 about the centre (the second reflected).
        disc_quadrant(r, 51.25 - 60.5, 0.0),
        &[
            ([61.0, -22.0, 13.0], Inside),
            ([61.5, -20.0, 13.0], Outside),
            ([51.25, -35.5, 13.0], Inside),
            ([51.25, -36.5, 13.0], Outside),
            ([51.25, -25.0, 40.0], Inside),
        ],
        "seed 514 rung 4",
    );
}

/// Seed 638, rungs 0 and 3: the boss shrinks to r6.5, off the side it was
/// tangent to, and grows to r11.25, past it.
#[test]
fn seed_638_boss_shrinks_and_grows_through_its_tangent_side() {
    let r = 6.5;
    resize_case(
        SEED_638,
        r,
        disc_quadrant(r, -r - 1.0, 36.0 - 40.25),
        &[
            ([32.25, 35.0, 14.0], Inside),
            ([32.25, 32.0, 14.0], Outside),
            ([32.25, 40.25, 35.0], Inside),
            ([32.25, 48.0, 35.0], Outside),
        ],
        "seed 638 rung 0",
    );
    let r = 11.25;
    resize_case(
        SEED_638,
        r,
        // y ≥ 36 and x ≤ 43 about the centre (the first reflected).
        disc_quadrant(r, 32.25 - 43.0, 36.0 - 40.25),
        &[
            ([43.3, 40.25, 14.0], Inside),
            ([43.6, 40.25, 14.0], Outside),
            ([32.25, 29.5, 14.0], Inside),
            ([32.25, 28.8, 14.0], Outside),
            ([32.25, 40.25, 35.0], Inside),
        ],
        "seed 638 rung 3",
    );
}
