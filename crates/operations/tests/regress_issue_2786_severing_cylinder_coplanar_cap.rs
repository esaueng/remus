//! A box severed by a cylinder one of whose caps lies in the plane of a box
//! face (#2786).
//!
//! The box `[0, 60] × [0, 18] × [0, 24]` is cut by a cylinder of radius `r`
//! about the vertical line through `(30, 9)`, from `z = 0` to `z = 28`. For
//! `r > 9` the cylinder leaves through both long sides and severs the box, and
//! its wall is cut along the four rulings where it meets them. The coplanar
//! cap puts the lower end of each ruling on the wall's own rim, at a vertex
//! computed another way than the one at the ruling's upper end. Projected onto
//! the wall, the two came out at angles one unit in the last place apart for
//! some radii (11, 11.5, 12, 13, 14 and 16 here, and not 10, 15 or 20), and
//! the chart that partitions the wall took only rulings whose two nodes had
//! the same bits in `u`. It declined the wall, the wall stayed in one piece
//! and the cut was refused as exact-only.
//!
//! Cut, intersection and union are read against closed forms with either cap
//! coplanar, at three scales, turned and moved, and with the cap just off the
//! box face either way; the radii that always built are the controls.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::{face_area, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const BOX: [f64; 3] = [60.0, 18.0, 24.0];
const AXIS: (f64, f64) = (30.0, 9.0);
/// The cylinder's height with one cap coplanar: past the box by 4.
const HEIGHT: f64 = 28.0;
/// The kernel's linear tolerance: a cap this near the box face is on it.
const TOL: f64 = 1e-7;

/// Where a scene stands: scaled about the origin, then placed rigidly.
struct Placement {
    name: &'static str,
    scale: f64,
    rigid: Mat4,
}

impl Placement {
    fn as_built() -> Self {
        Self {
            name: "as built",
            scale: 1.0,
            rigid: Mat4::identity(),
        }
    }

    fn all() -> Vec<Self> {
        let turned = Mat4::translation(120.0, -75.0, 40.0)
            * Mat4::rotation_z(0.7)
            * Mat4::rotation_x(0.4)
            * Mat4::rotation_y(-1.1);
        let scaled = |name, scale| Self {
            name,
            scale,
            rigid: Mat4::identity(),
        };
        vec![
            Self::as_built(),
            scaled("at a hundredth of the scale", 0.01),
            scaled("at a hundred times the scale", 100.0),
            Self {
                name: "turned and moved",
                scale: 1.0,
                rigid: turned,
            },
        ]
    }

    fn world(&self, p: [f64; 3]) -> Point3 {
        self.rigid.mul_point(Point3::new(
            p[0] * self.scale,
            p[1] * self.scale,
            p[2] * self.scale,
        ))
    }
}

/// The box and the cylinder of radius `r` spanning `z`, placed.
fn operands(topo: &mut Topology, r: f64, z: (f64, f64), at: &Placement) -> (SolidId, SolidId) {
    let s = at.scale;
    let block = make_box(topo, BOX[0] * s, BOX[1] * s, BOX[2] * s).unwrap();
    transform_solid(topo, block, &at.rigid).unwrap();
    let tool = make_cylinder(topo, r * s, (z.1 - z.0) * s).unwrap();
    let stand = Mat4::translation(AXIS.0 * s, AXIS.1 * s, z.0 * s);
    transform_solid(topo, tool, &(at.rigid * stand)).unwrap();
    (block, tool)
}

/// Area of the disc of radius `r` within the box's outline.
fn section(r: f64) -> f64 {
    let half = 0.5 * BOX[1];
    if r <= half {
        return PI * r * r;
    }
    2.0 * half.mul_add((r * r - half * half).sqrt(), r * r * (half / r).asin())
}

/// Faces of `solid` grouped by shared edges.
fn pieces(topo: &Topology, solid: SolidId) -> usize {
    let faces = solid_faces(topo, solid).unwrap();
    let mut group: Vec<usize> = (0..faces.len()).collect();
    let mut first_use = BTreeMap::new();
    for (i, &face) in faces.iter().enumerate() {
        let face = topo.face(face).unwrap();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for edge in topo.wire(wire).unwrap().edges() {
                let j = *first_use.entry(edge.edge()).or_insert(i);
                let (from, to) = (group[i], group[j]);
                for g in &mut group {
                    if *g == from {
                        *g = to;
                    }
                }
            }
        }
    }
    group.compact_sort_unstable();
    group.dedup();
    group.len()
}

struct Want {
    volume: f64,
    pieces: usize,
    /// Area of the radius-`r` wall on the result.
    wall: f64,
}

/// What `op` on the box and the cylinder spanning `z` leaves.
fn want(op: BooleanOp, r: f64, z: (f64, f64)) -> Want {
    let shared = z.1.min(BOX[2]) - z.0.max(0.0);
    let common = section(r) * shared;
    let block = BOX[0] * BOX[1] * BOX[2];
    let tool = PI * r * r * (z.1 - z.0);
    // The wall inside the box: two arcs, or the whole turn.
    let inside = if r > 0.5 * BOX[1] {
        4.0 * r * (0.5 * BOX[1] / r).asin() * shared
    } else {
        2.0 * PI * r * shared
    };
    let severs = r > 0.5 * BOX[1] && z.0 <= TOL && z.1 >= BOX[2] - TOL;
    match op {
        BooleanOp::Cut => Want {
            volume: block - common,
            pieces: if severs { 2 } else { 1 },
            wall: inside,
        },
        BooleanOp::Intersect => Want {
            volume: common,
            pieces: 1,
            wall: inside,
        },
        BooleanOp::Fuse => Want {
            volume: block + tool - common,
            pieces: 1,
            wall: 2.0f64.mul_add(PI * r * (z.1 - z.0), -inside),
        },
    }
}

fn check(topo: &Topology, body: SolidId, r: f64, at: &Placement, want: &Want, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: invalid: {:?}", report.issues);
    let s = at.scale;
    let near = |got: f64, want: f64| (got - want).abs() <= 1e-8 * want.abs();
    let volume = solid_volume(topo, body, 0.01 * s).unwrap();
    assert!(
        near(volume, want.volume * s.powi(3)),
        "{what}: volume {volume} against {}",
        want.volume * s.powi(3)
    );
    assert_eq!(pieces(topo, body), want.pieces, "{what}: pieces");

    // Planes and the tool's own cylinder only, between lines and circles.
    let mut wall = 0.0;
    for id in solid_faces(topo, body).unwrap() {
        let face = topo.face(id).unwrap();
        match face.surface() {
            FaceSurface::Plane { .. } => {}
            FaceSurface::Cylinder(c) => {
                assert!(
                    near(c.radius(), r * s),
                    "{what}: wall radius {}",
                    c.radius()
                );
                wall += face_area(topo, id, 0.01 * s).unwrap();
            }
            other => panic!("{what}: a {} face", other.type_tag()),
        }
        for edge in topo.wire(face.outer_wire()).unwrap().edges() {
            let curve = topo.edge(edge.edge()).unwrap().curve();
            assert!(
                matches!(curve, EdgeCurve::Line | EdgeCurve::Circle(_)),
                "{what}: a {} edge",
                curve.type_tag()
            );
        }
    }
    assert!(
        near(wall, want.wall * s * s),
        "{what}: wall area {wall} against {}",
        want.wall * s * s
    );

    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.05 * s, DEFAULT_ANGULAR_TOL).unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
}

/// Material either side of the wall, in and above the box, read in closed
/// form.
fn check_probes(
    topo: &Topology,
    body: SolidId,
    (op, r, z): (BooleanOp, f64, (f64, f64)),
    at: &Placement,
    what: &str,
) {
    let diagonal = 0.5_f64.sqrt() * r;
    let probes = [
        [30.0, 9.0, 12.0],
        [31.0 - r, 9.0, 1.0],
        [29.0 - r, 9.0, 1.0],
        [29.0 + r, 9.0, 23.0],
        [31.0 + r, 9.0, 23.0],
        [30.0, 9.0, 26.0],
        [30.0, 9.0, -2.0],
        [2.0, 19.0, 12.0],
        [2.0, 2.0, 2.0],
        [30.0 + diagonal, 9.0 + diagonal - 1.0, 12.0],
    ];
    for p in probes {
        let in_box = (0..3).all(|k| p[k] > 0.0 && p[k] < BOX[k]);
        let in_tool = (p[0] - AXIS.0).hypot(p[1] - AXIS.1) < r && p[2] > z.0 && p[2] < z.1;
        let inside = match op {
            BooleanOp::Fuse => in_box || in_tool,
            BooleanOp::Intersect => in_box && in_tool,
            BooleanOp::Cut => in_box && !in_tool,
        };
        let expected = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        let got = classify_point(topo, body, at.world(p), &ClassifyOptions::default()).unwrap();
        assert_eq!(got, expected, "{what}: probe {p:?}");
    }
}

const OPS: [BooleanOp; 3] = [BooleanOp::Cut, BooleanOp::Intersect, BooleanOp::Fuse];

/// `op` on the box and the cylinder of radius `r` spanning `z`, exact-only,
/// checked. With `may_refuse`, the typed refusal is also accepted if it left
/// both operands as they were.
fn build(op: BooleanOp, r: f64, z: (f64, f64), at: &Placement, may_refuse: bool) {
    let what = format!("{op:?} r {r} z {z:?} {}", at.name);
    let mut topo = Topology::new();
    let (block, tool) = operands(&mut topo, r, z, at);
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    let outcome = match boolean_with_context(&mut topo, op, block, tool, &context) {
        Ok(outcome) => outcome,
        Err(e) => {
            assert!(
                may_refuse && matches!(e, OperationsError::ExactOnlyUnattainable { .. }),
                "{what}: {e}"
            );
            for (operand, volume) in [
                (block, BOX[0] * BOX[1] * BOX[2]),
                (tool, PI * r * r * (z.1 - z.0)),
            ] {
                assert!(validate_solid(&topo, operand).unwrap().is_valid(), "{what}");
                let got = solid_volume(&topo, operand, 0.01).unwrap();
                assert!((got - volume).abs() <= 1e-8 * volume, "{what}: operand");
            }
            return;
        }
    };
    assert!(
        matches!(outcome.quality, BooleanQuality::Exact),
        "{what}: not exact"
    );
    check(&topo, outcome.solid, r, at, &want(op, r, z), &what);
    check_probes(&topo, outcome.solid, (op, r, z), at, &what);
}

/// The cylinder's span with its bottom cap on the box's bottom face, and with
/// its top cap on the box's top face.
const COPLANAR: [(f64, f64); 2] = [(0.0, HEIGHT), (BOX[2] - HEIGHT, BOX[2])];

/// The same spans with the coplanar cap moved out of the box by `gap`
/// (into it when negative).
fn off_by(gap: f64) -> [(f64, f64); 2] {
    [(-gap, HEIGHT), (BOX[2] - HEIGHT, BOX[2] + gap)]
}

#[test]
fn a_severing_cylinder_with_a_coplanar_cap_builds() {
    // The issue's own figure for its r 14 cut.
    assert!((want(BooleanOp::Cut, 14.0, COPLANAR[0]).volume - 14_718.44).abs() < 5e-3);
    for at in Placement::all() {
        for z in COPLANAR {
            for r in [12.0, 14.0] {
                for op in OPS {
                    build(op, r, z, &at, false);
                }
            }
        }
    }
}

/// The other radii that sever the box, whose rulings may chart a bit apart
/// or not, and the ones that leave it whole.
#[test]
fn every_radius_builds_with_a_coplanar_cap() {
    let at = Placement::as_built();
    for z in COPLANAR {
        for r in [
            6.0, 8.9, 9.5, 10.0, 11.0, 11.5, 13.0, 15.0, 16.0, 20.0, 25.0,
        ] {
            for op in OPS {
                build(op, r, z, &at, false);
            }
        }
    }
}

/// The cap a little off the box face: past it the box is severed, short of it
/// a sheet of that thickness is left, and within the tolerance it is on it.
#[test]
fn a_cap_just_off_the_box_face_builds() {
    let at = Placement::as_built();
    for r in [12.0, 14.0] {
        for op in OPS {
            for gap in [0.5 * TOL, 1e-4, 1e-3, 0.1, 3.0] {
                for z in off_by(gap).into_iter().chain(off_by(-gap)) {
                    build(op, r, z, &at, false);
                }
            }
        }
    }
}

/// Past the tolerance and up to about `1e-5` the strip of wall between the
/// cap and the box face is too thin for the chart to prove a point inside
/// it, at every radius. Those may refuse, never build something else.
#[test]
fn a_cap_a_sliver_off_the_box_face_builds_or_refuses() {
    let at = Placement::as_built();
    for r in [12.0, 14.0, 20.0] {
        for op in OPS {
            for gap in [2e-7, 1e-6, 1e-5] {
                for z in off_by(gap).into_iter().chain(off_by(-gap)) {
                    build(op, r, z, &at, true);
                }
            }
        }
    }
}
