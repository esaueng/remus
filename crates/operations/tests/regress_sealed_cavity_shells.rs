//! Regression (#2031): a sealed cavity stays a shell of its own through
//! booleans, split and draft.
//!
//! Three defects met in one body, a 64 × 42 × 16 stock with a sealed bore
//! (a cylinder wall and two disc caps) inside it:
//!
//! * The shell classifier signs a shell by a fan over its faces' corner
//!   vertices. A wall bounded by two rims and a disc inside one circle have
//!   fewer than three corners, so the bore read a volume of exactly zero and
//!   was filed as an outer lump. A second cut refused (`shell is
//!   disconnected`), and a through cut beside the bore built with the bore's
//!   three faces folded into the outer shell. A cavity with only some faces
//!   missing from the fan (a box cavity a cylinder breaks into) read one way
//!   near the origin and the other way far from it.
//! * `split` refused any body with a cavity, also where the plane misses it.
//! * `draft` refused any body with a cavity, also where the drafted wall is
//!   nowhere near it.
//!
//! Every case runs at scales `1e-3 / 1 / 1e3` and in three placements: as
//! built, rotated about three axes and moved off the origin, and moved far
//! from it. Volumes are closed forms read by exact integration; the shell
//! list (faces per shell, outer first) is what the STEP writer turns into a
//! body with voids.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean, boolean_regions};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::draft::draft_with_evolution;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::split::split_with_evolution;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

const STOCK: [f64; 3] = [64.0, 42.0, 16.0];
const STOCK_VOLUME: f64 = 64.0 * 42.0 * 16.0;

/// The box cavity: 23 × 19 × 4 at (18, 10, 6).
const POCKET: ([f64; 3], [f64; 3]) = ([23.0, 19.0, 4.0], [18.0, 10.0, 6.0]);
const POCKET_VOLUME: f64 = 23.0 * 19.0 * 4.0;

/// The bore: radius 3, height 6, base centre (52, 21, 5).
const BORE: (f64, f64, [f64; 3]) = (3.0, 6.0, [52.0, 21.0, 5.0]);
const BORE_VOLUME: f64 = 54.0 * PI;
const BORE_CENTRE: [f64; 3] = [52.0, 21.0, 8.0];

/// A hole right through the stock, clear of both cavities: radius 2 about
/// (10, 10). 16 of its 30 lie inside the stock.
const THROUGH: (f64, f64, [f64; 3]) = (2.0, 30.0, [10.0, 10.0, -5.0]);
const THROUGH_VOLUME: f64 = 64.0 * PI;

/// A point of the stock's material that every result here keeps.
const MATERIAL: [f64; 3] = [60.0, 38.0, 14.0];

/// A scale and a rigid placement for one run of a case.
#[derive(Clone, Copy)]
struct Frame {
    k: f64,
    placement: Mat4,
    name: &'static str,
}

impl Frame {
    fn all() -> Vec<Self> {
        let mut frames = Vec::new();
        for k in SCALES {
            frames.push(Self {
                k,
                placement: Mat4::identity(),
                name: "as built",
            });
            frames.push(Self {
                k,
                placement: Mat4::translation(120.0 * k, -75.0 * k, 40.0 * k)
                    * Mat4::rotation_z(0.7)
                    * Mat4::rotation_x(-0.4)
                    * Mat4::rotation_y(1.1),
                name: "rotated",
            });
            frames.push(Self {
                k,
                placement: Mat4::translation(5000.0 * k, -3000.0 * k, 800.0 * k),
                name: "far",
            });
        }
        frames
    }

    fn label(&self, what: &str) -> String {
        format!("{what} at {:e}x, {}", self.k, self.name)
    }

    fn point(&self, p: [f64; 3]) -> Point3 {
        self.placement
            .mul_point(Point3::new(p[0] * self.k, p[1] * self.k, p[2] * self.k))
    }

    fn direction(&self, v: Vec3) -> Vec3 {
        let origin = self.placement.mul_point(Point3::new(0.0, 0.0, 0.0));
        self.placement.mul_point(Point3::new(v.x(), v.y(), v.z())) - origin
    }

    fn place(&self, topo: &mut Topology, solid: SolidId, at: [f64; 3]) -> SolidId {
        let k = self.k;
        let m = self.placement * Mat4::translation(at[0] * k, at[1] * k, at[2] * k);
        transform_solid(topo, solid, &m).unwrap();
        solid
    }

    fn boxed(&self, topo: &mut Topology, size: [f64; 3], at: [f64; 3]) -> SolidId {
        let k = self.k;
        let solid = make_box(topo, size[0] * k, size[1] * k, size[2] * k).unwrap();
        self.place(topo, solid, at)
    }

    fn cylinder(&self, topo: &mut Topology, (r, h, at): (f64, f64, [f64; 3])) -> SolidId {
        let solid = make_cylinder(topo, r * self.k, h * self.k).unwrap();
        self.place(topo, solid, at)
    }

    fn stock(&self, topo: &mut Topology) -> SolidId {
        self.boxed(topo, STOCK, [0.0; 3])
    }

    /// The stock with the sealed bore.
    fn housing(&self, topo: &mut Topology) -> SolidId {
        let stock = self.stock(topo);
        let bore = self.cylinder(topo, BORE);
        boolean(topo, BooleanOp::Cut, stock, bore).unwrap()
    }

    /// The stock with the sealed box cavity.
    fn pocketed(&self, topo: &mut Topology) -> SolidId {
        let stock = self.stock(topo);
        let pocket = self.boxed(topo, POCKET.0, POCKET.1);
        boolean(topo, BooleanOp::Cut, stock, pocket).unwrap()
    }
}

/// Faces per shell, the outer shell first.
fn shells(topo: &Topology, solid: SolidId) -> Vec<usize> {
    let data = topo.solid(solid).unwrap();
    std::iter::once(data.outer_shell())
        .chain(data.inner_shells().iter().copied())
        .map(|shell| topo.shell(shell).unwrap().faces().len())
        .collect()
}

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    mass_properties(topo, solid).unwrap().mass
}

/// The result validates, carries exactly `expected_shells`, and encloses
/// `unit_volume` at the frame's scale.
fn check(
    topo: &Topology,
    solid: SolidId,
    frame: Frame,
    what: &str,
    expected_shells: &[usize],
    unit_volume: f64,
) {
    assert_eq!(
        shells(topo, solid),
        expected_shells,
        "{}: faces per shell, outer first",
        frame.label(what)
    );
    check_volume(topo, solid, frame, what, unit_volume);
}

/// The result validates and encloses `unit_volume` at the frame's scale.
fn check_volume(topo: &Topology, solid: SolidId, frame: Frame, what: &str, unit_volume: f64) {
    let label = frame.label(what);
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let expected = unit_volume * frame.k.powi(3);
    let measured = volume(topo, solid);
    assert!(
        ((measured - expected) / expected).abs() < 1e-9,
        "{label}: volume {measured}, expected {expected}"
    );
}

fn side(topo: &Topology, solid: SolidId, frame: Frame, p: [f64; 3]) -> PointClassification {
    classify_point(topo, solid, frame.point(p), 0.01 * frame.k, 1e-7).unwrap()
}

/// The bore's middle is void and the far corner is material.
fn check_bore_is_void(topo: &Topology, solid: SolidId, frame: Frame, what: &str) {
    let label = frame.label(what);
    assert_eq!(
        side(topo, solid, frame, BORE_CENTRE),
        PointClassification::Outside,
        "{label}: the bore's middle must be void"
    );
    assert_eq!(
        side(topo, solid, frame, MATERIAL),
        PointClassification::Inside,
        "{label}: the stock's corner must be material"
    );
}

/// The issue's refusals and its silent variant: each result carries the bore
/// as a three-face inner shell.
#[test]
fn booleans_file_a_cylindrical_cavity_as_its_own_shell() {
    for frame in Frame::all() {
        let mut topo = Topology::new();
        let housing = frame.housing(&mut topo);
        let housing_volume = STOCK_VOLUME - BORE_VOLUME;
        check(&topo, housing, frame, "housing", &[6, 3], housing_volume);

        let pocketed = frame.pocketed(&mut topo);
        let pocketed_volume = STOCK_VOLUME - POCKET_VOLUME;
        check(&topo, pocketed, frame, "pocketed", &[6, 6], pocketed_volume);

        // Both tool orders. Either way the second cut goes through the
        // general pipeline, which has to file the bore among three shells.
        let both = STOCK_VOLUME - POCKET_VOLUME - BORE_VOLUME;
        let bore = frame.cylinder(&mut topo, BORE);
        let cut = boolean(&mut topo, BooleanOp::Cut, pocketed, bore)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("pocketed − bore")));
        check(&topo, cut, frame, "pocketed − bore", &[6, 6, 3], both);
        check_bore_is_void(&topo, cut, frame, "pocketed − bore");

        let pocket = frame.boxed(&mut topo, POCKET.0, POCKET.1);
        let cut = boolean(&mut topo, BooleanOp::Cut, housing, pocket)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("housing − pocket")));
        check(&topo, cut, frame, "housing − pocket", &[6, 3, 6], both);
        check_bore_is_void(&topo, cut, frame, "housing − pocket");

        // The part of the housing above z = 3, as an intersection and as a
        // cut. The bore (z from 5 to 11) is wholly kept.
        let clipped = 64.0 * 42.0 * 13.0 - BORE_VOLUME;
        let clip = frame.boxed(&mut topo, [84.0, 62.0, 32.0], [-10.0, -10.0, 3.0]);
        let kept = boolean(&mut topo, BooleanOp::Intersect, housing, clip)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("housing ∩ clip")));
        check(&topo, kept, frame, "housing ∩ clip", &[6, 3], clipped);
        check_bore_is_void(&topo, kept, frame, "housing ∩ clip");

        let under = frame.boxed(&mut topo, [84.0, 62.0, 32.0], [-10.0, -10.0, -29.0]);
        let kept = boolean(&mut topo, BooleanOp::Cut, housing, under)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("housing − under")));
        check(&topo, kept, frame, "housing − under", &[6, 3], clipped);

        // A lug through the x = 64 wall: 6 × 10 × 10 of it is outside.
        let lug = frame.boxed(&mut topo, [10.0, 10.0, 10.0], [60.0, 5.0, 3.0]);
        let fused = boolean(&mut topo, BooleanOp::Fuse, housing, lug)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("housing ∪ lug")));
        check(
            &topo,
            fused,
            frame,
            "housing ∪ lug",
            &[11, 3],
            housing_volume + 600.0,
        );
        check_bore_is_void(&topo, fused, frame, "housing ∪ lug");

        // The silent variant: this built before, with the right volume and
        // the bore's three faces in one ten-face outer shell.
        let through = frame.cylinder(&mut topo, THROUGH);
        let drilled = boolean(&mut topo, BooleanOp::Cut, housing, through)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("housing − through hole")));
        check(
            &topo,
            drilled,
            frame,
            "housing − through hole",
            &[7, 3],
            housing_volume - THROUGH_VOLUME,
        );
        check_bore_is_void(&topo, drilled, frame, "housing − through hole");
    }
}

/// One outer shell of `outer` faces and one cavity shell. The cavity has ten
/// faces at unit scale and above; below it the pocket's walls come out of the
/// cut in more pieces, which is not what this pins.
fn check_mixed(
    topo: &Topology,
    solid: SolidId,
    frame: Frame,
    what: &str,
    outer: usize,
    unit_volume: f64,
) {
    let found = shells(topo, solid);
    assert!(
        found.len() == 2 && found[0] == outer && found[1] >= 10,
        "{}: expected {outer} outer faces and one cavity shell, got {found:?}",
        frame.label(what)
    );
    if frame.k >= 1.0 {
        assert_eq!(found[1], 10, "{}: cavity faces", frame.label(what));
    }
    check_volume(topo, solid, frame, what, unit_volume);
}

/// A box cavity a cylinder breaks into has four faces the corner fan reads
/// and six it does not, so the fan is an open surface and its volume moved
/// with the body: a hole near the origin, an outer lump five metres away
/// (one 17-face shell).
#[test]
fn a_cavity_of_planar_and_cylindrical_walls_does_not_depend_on_position() {
    // The cylinder (radius 3 about (40, 20), z from 5 to 11) crosses the
    // pocket's x = 41 wall and its floor and ceiling. Inside the pocket it
    // is the disc less the segment beyond x = 41, over the pocket's height 4.
    let segment = 9.0 * (1.0_f64 / 3.0).acos() - 8.0_f64.sqrt();
    let shared = 4.0 * (9.0 * PI - segment);
    let mixed_volume = STOCK_VOLUME - POCKET_VOLUME - (BORE_VOLUME - shared);

    for frame in Frame::all() {
        let mut topo = Topology::new();
        let pocketed = frame.pocketed(&mut topo);
        let overlapping = frame.cylinder(&mut topo, (3.0, 6.0, [40.0, 20.0, 5.0]));
        let mixed = boolean(&mut topo, BooleanOp::Cut, pocketed, overlapping)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("pocketed − overlapping bore")));
        check_mixed(
            &topo,
            mixed,
            frame,
            "pocketed − overlapping bore",
            6,
            mixed_volume,
        );

        let through = frame.cylinder(&mut topo, THROUGH);
        let drilled = boolean(&mut topo, BooleanOp::Cut, mixed, through)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("mixed cavity − through hole")));
        check_mixed(
            &topo,
            drilled,
            frame,
            "mixed cavity − through hole",
            7,
            mixed_volume - THROUGH_VOLUME,
        );
        assert_eq!(
            side(&topo, drilled, frame, [40.0, 20.0, 8.0]),
            PointClassification::Outside,
            "{}: the cavity's middle must be void",
            frame.label("mixed cavity − through hole")
        );
    }
}

/// Cavities whose every face the corner fan misses or barely reads: a
/// frustum (a cone wall and two discs) and a sphere (two hemispheres). The
/// sphere's fan summed to rounding noise of either sign.
#[test]
fn conical_and_spherical_cavities_are_filed_as_cavities() {
    for frame in Frame::all() {
        let k = frame.k;
        let mut topo = Topology::new();

        // Frustum: radii 2 and 5 over a height of 6.
        let pocketed = frame.pocketed(&mut topo);
        let frustum = make_cone(&mut topo, 2.0 * k, 5.0 * k, 6.0 * k).unwrap();
        let frustum = frame.place(&mut topo, frustum, BORE.2);
        let cut = boolean(&mut topo, BooleanOp::Cut, pocketed, frustum)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("pocketed − frustum")));
        check(
            &topo,
            cut,
            frame,
            "pocketed − frustum",
            &[6, 6, 3],
            STOCK_VOLUME - POCKET_VOLUME - 2.0 * PI * (4.0 + 10.0 + 25.0),
        );
        check_bore_is_void(&topo, cut, frame, "pocketed − frustum");

        // Pointed cone: base radius 3, height 6. Its wall closes over the
        // apex, where the angle around the axis means nothing.
        let pocketed = frame.pocketed(&mut topo);
        let cone = make_cone(&mut topo, 3.0 * k, 0.0, 6.0 * k).unwrap();
        let cone = frame.place(&mut topo, cone, BORE.2);
        let cut = boolean(&mut topo, BooleanOp::Cut, pocketed, cone)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("pocketed − cone")));
        check(
            &topo,
            cut,
            frame,
            "pocketed − cone",
            &[6, 6, 2],
            STOCK_VOLUME - POCKET_VOLUME - 18.0 * PI,
        );
        check_bore_is_void(&topo, cut, frame, "pocketed − cone");

        // Sphere: radius 3 about the bore's middle, then a through hole.
        let stock = frame.stock(&mut topo);
        let ball = make_sphere(&mut topo, 3.0 * k, 16).unwrap();
        let ball = frame.place(&mut topo, ball, BORE_CENTRE);
        let hollow = boolean(&mut topo, BooleanOp::Cut, stock, ball).unwrap();
        let ball_volume = 36.0 * PI;
        check(
            &topo,
            hollow,
            frame,
            "stock − ball",
            &[6, 2],
            STOCK_VOLUME - ball_volume,
        );
        let through = frame.cylinder(&mut topo, THROUGH);
        let drilled = boolean(&mut topo, BooleanOp::Cut, hollow, through)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("ball cavity − through hole")));
        check(
            &topo,
            drilled,
            frame,
            "ball cavity − through hole",
            &[7, 2],
            STOCK_VOLUME - ball_volume - THROUGH_VOLUME,
        );
        check_bore_is_void(&topo, drilled, frame, "ball cavity − through hole");
    }
}

/// A tool of two separate lumps wholly inside the blank leaves two cavities.
/// They were written as one inner shell of nine faces, which no reader of
/// the shell list could tell from one cavity.
#[test]
fn a_tool_of_two_lumps_cuts_two_cavity_shells() {
    for frame in Frame::all() {
        let mut topo = Topology::new();
        let pocket = frame.boxed(&mut topo, POCKET.0, POCKET.1);
        let bore = frame.cylinder(&mut topo, BORE);
        let tool = boolean(&mut topo, BooleanOp::Fuse, pocket, bore).unwrap();
        assert_eq!(
            shells(&topo, tool),
            [9],
            "{}: a disjoint fuse is one shell of two lumps",
            frame.label("tool")
        );
        let stock = frame.stock(&mut topo);
        let cut = boolean(&mut topo, BooleanOp::Cut, stock, tool)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("stock − two lumps")));
        check(
            &topo,
            cut,
            frame,
            "stock − two lumps",
            &[6, 6, 3],
            STOCK_VOLUME - POCKET_VOLUME - BORE_VOLUME,
        );
        check_bore_is_void(&topo, cut, frame, "stock − two lumps");
    }
}

fn face_indices(topo: &Topology, solid: SolidId) -> Vec<usize> {
    solid_faces(topo, solid)
        .unwrap()
        .iter()
        .map(|face| face.index())
        .collect()
}

fn cavity_faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    let data = topo.solid(solid).unwrap();
    data.inner_shells()
        .iter()
        .flat_map(|&shell| topo.shell(shell).unwrap().faces().to_vec())
        .collect()
}

/// A plane that misses the cavity leaves it whole in the half on its side; a
/// plane through it opens it onto the section as a pocket of each half.
/// Either way the halves add back up to the body, which is left as it was.
#[test]
fn split_carries_a_cavity_the_plane_misses_and_opens_one_it_meets() {
    struct Case {
        what: &'static str,
        cavity_volume: f64,
        /// How far the cavity reaches below z = 8.
        below_eight: f64,
        cavity_faces: usize,
        /// Faces of each half cut through the cavity: five of the stock, the
        /// cap, and the cavity's walls and floor.
        opened: usize,
    }
    let cases = [
        Case {
            what: "housing",
            cavity_volume: BORE_VOLUME,
            below_eight: 0.5,
            cavity_faces: 3,
            opened: 8,
        },
        Case {
            what: "pocketed",
            cavity_volume: POCKET_VOLUME,
            below_eight: 0.5,
            cavity_faces: 6,
            opened: 11,
        },
    ];
    for frame in Frame::all() {
        for case in &cases {
            let mut topo = Topology::new();
            let body = if case.what == "housing" {
                frame.housing(&mut topo)
            } else {
                frame.pocketed(&mut topo)
            };
            let body_volume = STOCK_VOLUME - case.cavity_volume;
            let body_shells = shells(&topo, body);
            let source_cavity = cavity_faces(&topo, body);
            let up = frame.direction(Vec3::new(0.0, 0.0, 1.0));

            // Below the cavity (which starts at z = 5 or 6), both ways up.
            for (normal, cavity_is_positive) in [(up, true), (-up, false)] {
                let label = frame.label(&format!(
                    "split {} at z = 3, cavity on the {} side",
                    case.what,
                    if cavity_is_positive {
                        "positive"
                    } else {
                        "negative"
                    }
                ));
                let (halves, evolution) =
                    split_with_evolution(&mut topo, body, frame.point([0.0, 0.0, 3.0]), normal)
                        .unwrap_or_else(|e| panic!("{label}: {e}"));
                let (with_cavity, slab, map) = if cavity_is_positive {
                    (halves.positive, halves.negative, &evolution.positive)
                } else {
                    (halves.negative, halves.positive, &evolution.negative)
                };
                check(
                    &topo,
                    with_cavity,
                    frame,
                    &label,
                    &[6, case.cavity_faces],
                    64.0 * 42.0 * 13.0 - case.cavity_volume,
                );
                check(&topo, slab, frame, &label, &[6], 64.0 * 42.0 * 3.0);
                // Every face of the half is accounted for, and the carried
                // cavity is recorded face by face.
                assert!(
                    map.accounts_for_result(face_indices(&topo, with_cavity)),
                    "{label}: evolution must account for every face of the half"
                );
                let carried = cavity_faces(&topo, with_cavity);
                for source in &source_cavity {
                    let images = map.modified.get(&source.index());
                    assert!(
                        images.is_some_and(|outs| outs
                            .iter()
                            .any(|out| carried.iter().any(|face| face.index() == *out))),
                        "{label}: cavity face {} must map to its copy",
                        source.index()
                    );
                }
            }

            // Through the cavity. Each half then has an open pocket whose
            // mouth must be counted in the shell orientation at every placement.
            let label = frame.label(&format!("split {} at z = 8", case.what));
            let (halves, evolution) =
                split_with_evolution(&mut topo, body, frame.point([0.0, 0.0, 8.0]), up)
                    .unwrap_or_else(|e| panic!("{label}: {e}"));
            let below = 64.0 * 42.0 * 8.0 - case.cavity_volume * case.below_eight;
            check(
                &topo,
                halves.positive,
                frame,
                &label,
                &[case.opened],
                body_volume - below,
            );
            check(&topo, halves.negative, frame, &label, &[case.opened], below);
            assert!(
                evolution
                    .positive
                    .accounts_for_result(face_indices(&topo, halves.positive))
                    && evolution
                        .negative
                        .accounts_for_result(face_indices(&topo, halves.negative)),
                "{label}: evolution must account for every face of both halves"
            );

            // The body itself is untouched by all three splits.
            check(&topo, body, frame, case.what, &body_shells, body_volume);
        }
    }
}

/// The outer wall of `solid` whose outward normal is `frame`'s −y.
fn front_wall(topo: &Topology, solid: SolidId, frame: Frame) -> FaceId {
    let want = frame.direction(Vec3::new(0.0, -1.0, 0.0));
    let outer = topo.solid(solid).unwrap().outer_shell();
    let walls: Vec<FaceId> = topo
        .shell(outer)
        .unwrap()
        .faces()
        .iter()
        .copied()
        .filter(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.dot(want) > 0.999)
        })
        .collect();
    assert_eq!(walls.len(), 1, "one front wall");
    walls[0]
}

/// A wall drafted clear of the cavity carries the cavity through; a taper
/// that would reach it is refused by cause and leaves the body as it was.
#[test]
fn draft_carries_a_cavity_clear_of_the_taper_and_refuses_one_it_may_reach() {
    // The y = 0 wall hinged at z = 0 and pulled along +z: at height h it
    // moves out by h·tan(angle), a wedge of 64 × 16 × 16·tan(angle) / 2.
    let wedge = |degrees: f64| 64.0 * 128.0 * degrees.to_radians().tan();

    for frame in Frame::all() {
        for (what, cavity_volume, cavity_faces_len) in
            [("housing", BORE_VOLUME, 3), ("pocketed", POCKET_VOLUME, 6)]
        {
            let mut topo = Topology::new();
            let body = if what == "housing" {
                frame.housing(&mut topo)
            } else {
                frame.pocketed(&mut topo)
            };
            let body_volume = STOCK_VOLUME - cavity_volume;
            let body_shells = shells(&topo, body);
            let source_cavity = cavity_faces(&topo, body);
            let wall = front_wall(&topo, body, frame);
            let pull = frame.direction(Vec3::new(0.0, 0.0, 1.0));
            let hinge = frame.point([0.0, 0.0, 0.0]);

            for degrees in [3.0_f64, 1.0, -3.0] {
                let label = frame.label(&format!("draft {what} by {degrees}°"));
                let (drafted, evolution) = draft_with_evolution(
                    &mut topo,
                    body,
                    &[wall],
                    pull,
                    hinge,
                    degrees.to_radians(),
                )
                .unwrap_or_else(|e| panic!("{label}: {e}"));
                check(
                    &topo,
                    drafted,
                    frame,
                    &label,
                    &[6, cavity_faces_len],
                    body_volume + wedge(degrees),
                );
                assert!(
                    evolution.is_construction_resolved_for_result(face_indices(&topo, drafted)),
                    "{label}: every face, the cavity's too, is recorded from the construction"
                );
                let carried = cavity_faces(&topo, drafted);
                for source in &source_cavity {
                    assert!(
                        evolution
                            .modified
                            .get(&source.index())
                            .is_some_and(|outs| outs
                                .iter()
                                .any(|out| carried.iter().any(|face| face.index() == *out))),
                        "{label}: cavity face {} must map to its copy",
                        source.index()
                    );
                }
            }

            // At −60° the wall leans in by 16·tan(60°) ≈ 27.7 at the top,
            // through the cavity (y from 10, or from 18 for the bore).
            let label = frame.label(&format!("draft {what} by -60°"));
            let refusal = draft_with_evolution(
                &mut topo,
                body,
                &[wall],
                pull,
                hinge,
                (-60.0_f64).to_radians(),
            )
            .unwrap_err();
            assert!(
                matches!(&refusal, OperationsError::Unsupported { operation, reason }
                    if *operation == "draft" && reason.contains("cavity")),
                "{label}: expected a typed cavity refusal, got {refusal:?}"
            );
            check(&topo, body, frame, what, &body_shells, body_volume);
        }
    }
}

/// The journaled draft and split record the carried cavity too: through a
/// draft every face, edge and vertex of the body, the cavity's included,
/// still resolves by construction; through a split below the cavity its
/// faces resolve to their copies in the upper half.
#[test]
fn journaled_draft_and_split_keep_the_cavity_in_the_history() {
    use remus_operations::journal_ops::{draft_journaled, solid_entity_keys, split_journaled};
    use remus_topology::journal::{EntityKey, EntityKind, EventDraft, EvolutionDraft, OpId};
    use remus_topology::naming::{PersistentRef, Provenance, Resolution, resolve};

    /// A journal entry that names every entity of `body` by position.
    fn anchor_over(topo: &mut Topology, body: SolidId) -> (OpId, Vec<EntityKey>) {
        let keys = solid_entity_keys(topo, body).unwrap();
        let pending = topo.journal_begin("sealed_cavity_fixture");
        let mut anchor = EvolutionDraft::construction();
        anchor.add_scope(keys.iter().copied());
        for &key in &keys {
            anchor.push(
                key,
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            );
        }
        (
            topo.journal_record_evolution(pending, anchor).unwrap(),
            keys,
        )
    }

    for frame in Frame::all() {
        for what in ["housing", "pocketed"] {
            let build = |topo: &mut Topology| {
                if what == "housing" {
                    frame.housing(topo)
                } else {
                    frame.pocketed(topo)
                }
            };
            let up = frame.direction(Vec3::new(0.0, 0.0, 1.0));

            // Split below the cavity.
            let label = frame.label(&format!("journaled split of {what}"));
            let mut topo = Topology::new();
            let body = build(&mut topo);
            let (anchor, keys) = anchor_over(&mut topo, body);
            let cavity = cavity_faces(&topo, body);
            let split = split_journaled(&mut topo, body, frame.point([0.0, 0.0, 3.0]), up)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            let carried = cavity_faces(&topo, split.result.positive);
            assert_eq!(carried.len(), cavity.len(), "{label}: carried cavity faces");
            let faces = keys.iter().filter(|key| key.kind == EntityKind::Face);
            for (position, key) in faces.enumerate() {
                if !cavity.iter().any(|face| face.index() == key.index) {
                    continue;
                }
                let reference = PersistentRef::operation_output(anchor, EntityKind::Face, position);
                match resolve(&topo, &reference) {
                    Resolution::Bound {
                        entity,
                        provenance: Provenance::Construction,
                    } => assert!(
                        carried.iter().any(|face| face.index() == entity.index),
                        "{label}: cavity face {} resolved outside the carried cavity",
                        key.index
                    ),
                    other => panic!("{label}: cavity face {}: {other:?}", key.index),
                }
            }

            // Draft clear of the cavity.
            let label = frame.label(&format!("journaled draft of {what}"));
            let mut topo = Topology::new();
            let body = build(&mut topo);
            let (anchor, keys) = anchor_over(&mut topo, body);
            let wall = front_wall(&topo, body, frame);
            let drafted = draft_journaled(
                &mut topo,
                body,
                &[wall],
                up,
                frame.point([0.0, 0.0, 0.0]),
                3.0_f64.to_radians(),
            )
            .unwrap_or_else(|e| panic!("{label}: {e}"));
            let live: std::collections::BTreeSet<_> = solid_entity_keys(&topo, drafted.solid)
                .unwrap()
                .into_iter()
                .collect();
            let mut resolved = std::collections::BTreeSet::new();
            for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
                for index in 0..keys.iter().filter(|key| key.kind == kind).count() {
                    let reference = PersistentRef::operation_output(anchor, kind, index);
                    match resolve(&topo, &reference) {
                        Resolution::Bound {
                            entity,
                            provenance: Provenance::Construction,
                        } => assert!(resolved.insert(entity), "{label}: {kind:?}/{index} twice"),
                        other => panic!("{label}: {kind:?}/{index}: {other:?}"),
                    }
                }
            }
            assert_eq!(resolved, live, "{label}: every entity of the drafted body");
        }
    }
}

// ── Cases from the review of this fix's first version ──────────────────

/// A lump with a pocket (an inner wire on its top face) and a tall fin, cut
/// free of a second lump. Read about its own centre from outer wires alone,
/// the pocket's mouth counts as a face the lump does not have; with the fin
/// pulling that centre far above the mouth, the phantom face outweighs the
/// body. The lump read as a void, and a cut the corner fan had right was
/// refused. The covered reading takes the pocket out of the top face.
#[test]
fn a_pocketed_lump_beside_another_stays_a_lump() {
    for frame in Frame::all() {
        let mut topo = Topology::new();
        let plate = frame.boxed(&mut topo, [40.0, 40.0, 1.0], [0.0, 0.0, 0.0]);
        let fin = frame.boxed(&mut topo, [0.1, 40.0, 500.0], [0.0, 0.0, 0.0]);
        let bridge = frame.boxed(&mut topo, [20.0, 20.0, 1.0], [40.0, 10.0, 0.0]);
        let block = frame.boxed(&mut topo, [20.0, 40.0, 10.0], [60.0, 0.0, 0.0]);
        let pocket = frame.boxed(&mut topo, [30.0, 30.0, 0.5], [5.0, 5.0, 0.5]);
        let gap = frame.boxed(&mut topo, [10.0, 60.0, 30.0], [45.0, -10.0, -10.0]);

        let mut body = plate;
        for (part, what) in [(fin, "fin"), (bridge, "bridge"), (block, "block")] {
            body = boolean(&mut topo, BooleanOp::Fuse, body, part)
                .unwrap_or_else(|e| panic!("{}: {e}", frame.label(what)));
        }
        let body = boolean(&mut topo, BooleanOp::Cut, body, pocket)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("pocket")));
        // Plate, fin less its foot in the plate, bridge and block, less the
        // pocket.
        let whole = 1600.0 + (2000.0 - 4.0) + 400.0 + 8000.0 - 450.0;
        check_volume(&topo, body, frame, "pocketed plate and block", whole);

        // The gap takes 10 × 20 × 1 out of the bridge and leaves two lumps.
        let apart = boolean(&mut topo, BooleanOp::Cut, body, gap)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("plate | block")));
        check_volume(&topo, apart, frame, "plate | block", whole - 200.0);
        assert!(
            topo.solid(apart).unwrap().inner_shells().is_empty(),
            "{}: neither lump is a void",
            frame.label("plate | block")
        );
        for (p, expected) in [
            ([20.0, 20.0, 0.25], PointClassification::Inside),
            ([20.0, 20.0, 0.75], PointClassification::Outside),
            ([70.0, 20.0, 5.0], PointClassification::Inside),
            ([50.0, 20.0, 0.5], PointClassification::Outside),
        ] {
            assert_eq!(
                side(&topo, apart, frame, p),
                expected,
                "{}: at {p:?}",
                frame.label("plate | block")
            );
        }
    }
}

/// A 4-cube about the origin holding a void built by hand: the unit ball
/// kept where `x <= 0.9`, as one sphere face bounded by one small circle and
/// the disc inside it. Nothing about that circle says whether the face is
/// the cap beyond it or the rest of the sphere.
fn capped_ball_cavity(topo: &mut Topology) -> SolidId {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::SphericalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let blank = make_box(topo, 4.0, 4.0, 4.0).unwrap();
    transform_solid(topo, blank, &Mat4::translation(-2.0, -2.0, -2.0)).unwrap();

    let x = Vec3::new(1.0, 0.0, 0.0);
    let circle = Circle3D::new(Point3::new(0.9, 0.0, 0.0), x, (1.0_f64 - 0.81).sqrt()).unwrap();
    let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let mut rim = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
    rim.set_trim(Some((0.0, 2.0 * PI)));
    let rim = topo.add_edge(rim);
    let ball_wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, false)], true).unwrap());
    let disc_wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
    let ball = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap();
    // Both faces turned to look into the void.
    let ball = Face::new_reversed(ball_wire, vec![], FaceSurface::Sphere(ball));
    let disc = Face::new_reversed(disc_wire, vec![], FaceSurface::Plane { normal: x, d: 0.9 });
    let faces = vec![topo.add_face(ball), topo.add_face(disc)];
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.solid_mut(blank).unwrap().add_inner_shell(shell);
    blank
}

/// The outer shell's faces of `solid` whose outward normal is `direction`.
fn walls_facing(topo: &Topology, solid: SolidId, direction: Vec3) -> Vec<FaceId> {
    use remus_topology::face::FaceSurface;

    let outer = topo.solid(solid).unwrap().outer_shell();
    topo.shell(outer)
        .unwrap()
        .faces()
        .iter()
        .copied()
        .filter(|&fid| {
            let face = topo.face(fid).unwrap();
            let FaceSurface::Plane { normal, .. } = face.surface() else {
                return false;
            };
            let outward = if face.is_reversed() {
                -*normal
            } else {
                *normal
            };
            outward.dot(direction) > 0.99
        })
        .collect()
}

/// A cavity is carried only where it is proven clear, and a sphere face is
/// proven to lie no further than its whole sphere. Read from the parameter
/// box of its one rim, the capped ball seemed to lie beyond `x = 0.81`: a
/// split at `x = 0.5` put the whole void in the far half and left the near
/// half solid, and a wall leaned in to `x = -0.9` cut into it. Both
/// validated, the split because the two halves still added up.
#[test]
fn a_ball_cavity_behind_one_small_rim_is_bounded_by_its_whole_sphere() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let mut topo = Topology::new();
    let hollow = capped_ball_cavity(&mut topo);
    assert!(validate_solid(&topo, hollow).unwrap().is_valid());
    assert_eq!(shells(&topo, hollow), [6, 2]);
    let solids = topo.num_solids();

    // Through the ball. The plane is not proven clear, the half-space
    // booleans do not build this body either, and nothing is left behind.
    let refusal = split_with_evolution(&mut topo, hollow, Point3::new(0.5, 0.0, 0.0), x)
        .expect_err("a plane through the ball must not carry the void whole");
    assert!(
        matches!(&refusal, OperationsError::Unsupported { reason, .. } if reason.contains("cavity")),
        "{refusal}"
    );
    assert_eq!(topo.num_solids(), solids);

    // Clear of the whole sphere on either side: the void goes with its half.
    for (at, holder_is_positive) in [(1.5, false), (-1.5, true)] {
        let (halves, _) = split_with_evolution(&mut topo, hollow, Point3::new(at, 0.0, 0.0), x)
            .unwrap_or_else(|e| panic!("split at x = {at}: {e}"));
        let (holder, other) = if holder_is_positive {
            (halves.positive, halves.negative)
        } else {
            (halves.negative, halves.positive)
        };
        assert_eq!(shells(&topo, holder), [6, 2], "split at x = {at}");
        assert_eq!(shells(&topo, other), [6], "split at x = {at}");
        for half in [holder, other] {
            assert!(validate_solid(&topo, half).unwrap().is_valid());
        }
    }

    // The -X wall hinged at the floor. Leaned in to x = -0.9 at z = 0 it
    // passes inside the sphere (which reaches x = -1); leaned in a tenth as
    // far it stays 0.79 clear of it; leaned out it only adds material.
    let wall = walls_facing(&topo, hollow, -x);
    assert_eq!(wall.len(), 1);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let floor = Point3::new(0.0, 0.0, -2.0);
    let solids = topo.num_solids();
    let refusal = draft_with_evolution(&mut topo, hollow, &wall, up, floor, -(0.55_f64.atan()))
        .expect_err("a wall leaned into the ball must not carry the void");
    assert!(
        matches!(&refusal, OperationsError::Unsupported { reason, .. } if reason.contains("cavity")),
        "{refusal}"
    );
    assert_eq!(topo.num_solids(), solids);
    for lean in [-(0.1_f64.atan()), 0.55_f64.atan()] {
        let (drafted, _) = draft_with_evolution(&mut topo, hollow, &wall, up, floor, lean)
            .unwrap_or_else(|e| panic!("lean {lean}: {e}"));
        assert_eq!(shells(&topo, drafted), [6, 2], "lean {lean}");
        assert!(validate_solid(&topo, drafted).unwrap().is_valid());
    }
}

/// A draft refused after its body is assembled leaves nothing in the
/// session. The fixture is a body no operation returns: a box whose cavity
/// shell was never turned inside out, which the draft's own validation
/// refuses once the wall is rebuilt and the cavity carried.
#[test]
fn a_draft_refused_after_assembly_leaves_no_solid_behind() {
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let inner = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
    transform_solid(&mut topo, inner, &Mat4::translation(4.0, 4.0, 4.0)).unwrap();
    let outward = topo.solid(inner).unwrap().outer_shell();
    topo.solid_mut(outer).unwrap().add_inner_shell(outward);
    let solids = topo.num_solids();

    let wall = walls_facing(&topo, outer, Vec3::new(1.0, 0.0, 0.0));
    let refusal = draft_with_evolution(
        &mut topo,
        outer,
        &wall,
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(0.0, 0.0, 0.0),
        3.0_f64.to_radians(),
    )
    .expect_err("an outward-wound cavity must fail the drafted body's validation");
    assert!(
        matches!(&refusal, OperationsError::Unsupported { reason, .. } if reason.contains("validation")),
        "{refusal}"
    );
    assert_eq!(
        topo.num_solids(),
        solids,
        "the refused body must be rolled back"
    );
    assert_eq!(topo.solid(outer).unwrap().inner_shells().len(), 1);
}

/// The ring: a torus of radii 5 and 2 lying flat about (30, 21, 8), wholly
/// inside the stock (z from 6 to 10, 3 to 7 from its axis).
const RING: (f64, f64, [f64; 3]) = (5.0, 2.0, [30.0, 21.0, 8.0]);
/// `2π²Rr²`.
const RING_VOLUME: f64 = 2.0 * PI * PI * 5.0 * 4.0;
/// A point of the ring's tube, beside its axis at x = 25.
const RING_TUBE: [f64; 3] = [25.0, 21.0, 8.0];

impl Frame {
    /// The stock with the sealed ring cavity.
    fn ringed(&self, topo: &mut Topology) -> SolidId {
        let stock = self.stock(topo);
        let ring = make_torus(topo, RING.0 * self.k, RING.1 * self.k, 32).unwrap();
        let ring = self.place(topo, ring, RING.2);
        boolean(topo, BooleanOp::Cut, stock, ring).unwrap()
    }
}

/// The ring's tube is void and the far corner is material.
fn check_ring_is_void(topo: &Topology, solid: SolidId, frame: Frame, what: &str) {
    let label = frame.label(what);
    assert_eq!(
        side(topo, solid, frame, RING_TUBE),
        PointClassification::Outside,
        "{label}: the ring's tube must be void"
    );
    assert_eq!(
        side(topo, solid, frame, MATERIAL),
        PointClassification::Inside,
        "{label}: the stock's corner must be material"
    );
}

/// Regression (#2304): a whole torus face is the untrimmed fundamental
/// polygon, its two seams zero-length `Line` loops at one vertex. Shell
/// assembly read that wire as a sliver of no area and dropped the face, so a
/// boolean that never touched the ring returned a valid one-shell body with
/// the ring's volume filled back in. Each result here carries the ring as a
/// one-face inner shell.
#[test]
fn booleans_keep_a_torus_cavity_they_do_not_touch() {
    for frame in Frame::all() {
        let mut topo = Topology::new();
        let ringed_volume = STOCK_VOLUME - RING_VOLUME;
        let ringed = frame.ringed(&mut topo);
        check(&topo, ringed, frame, "ringed", &[6, 1], ringed_volume);
        check_ring_is_void(&topo, ringed, frame, "ringed");

        // The part above z = 3, as an intersection and as a cut. The ring
        // (z from 6 to 10) is wholly kept.
        let clipped = 64.0 * 42.0 * 13.0 - RING_VOLUME;
        let clip = frame.boxed(&mut topo, [84.0, 62.0, 32.0], [-10.0, -10.0, 3.0]);
        let kept = boolean(&mut topo, BooleanOp::Intersect, ringed, clip)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("ringed ∩ clip")));
        check(&topo, kept, frame, "ringed ∩ clip", &[6, 1], clipped);
        check_ring_is_void(&topo, kept, frame, "ringed ∩ clip");

        let under = frame.boxed(&mut topo, [84.0, 62.0, 32.0], [-10.0, -10.0, -29.0]);
        let kept = boolean(&mut topo, BooleanOp::Cut, ringed, under)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("ringed − under")));
        check(&topo, kept, frame, "ringed − under", &[6, 1], clipped);
        check_ring_is_void(&topo, kept, frame, "ringed − under");

        // A 10 mm boss standing 6 mm proud of the top, and a 5 mm pocket
        // 4 mm deep into it, both well clear of the ring.
        let boss = frame.boxed(&mut topo, [10.0; 3], [5.0, 5.0, 12.0]);
        let fused = boolean(&mut topo, BooleanOp::Fuse, ringed, boss)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("ringed ∪ boss")));
        check(
            &topo,
            fused,
            frame,
            "ringed ∪ boss",
            &[11, 1],
            ringed_volume + 600.0,
        );
        check_ring_is_void(&topo, fused, frame, "ringed ∪ boss");

        let pocket = frame.boxed(&mut topo, [5.0; 3], [5.0, 5.0, 12.0]);
        let cut = boolean(&mut topo, BooleanOp::Cut, ringed, pocket)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("ringed − pocket")));
        check(
            &topo,
            cut,
            frame,
            "ringed − pocket",
            &[11, 1],
            ringed_volume - 100.0,
        );
        check_ring_is_void(&topo, cut, frame, "ringed − pocket");

        // The issue's through hole beside the ring, which refused.
        let through = frame.cylinder(&mut topo, THROUGH);
        let drilled = boolean(&mut topo, BooleanOp::Cut, ringed, through)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("ringed − through hole")));
        check(
            &topo,
            drilled,
            frame,
            "ringed − through hole",
            &[7, 1],
            ringed_volume - THROUGH_VOLUME,
        );
        check_ring_is_void(&topo, drilled, frame, "ringed − through hole");
    }
}

/// The controls: a clip that reaches the ring opens it (or, tilted, may
/// refuse; see [`opened_or_refused`]). The body is one shell and the tube is
/// open to the outside, as much of it as the clip leaves. Before the fix the half torus at the ring's mid-plane was
/// dropped: the algo ray caster read the whole torus as a planar face of no
/// area, so the tube read as material and the clip's face across it was
/// kept. A cut the face splitter cannot make through a whole torus refuses
/// by name; it kept the torus whole, classified it out, and filled the
/// cavity in.
#[test]
fn a_cut_that_reaches_a_torus_cavity_opens_it_or_refuses() {
    // The ring's tube below a height `h` above its mid-plane, by Pappus: the
    // tube section's disc below `h` swept round the axis at radius `R`.
    let below = |h: f64| {
        let (big_r, r) = (RING.0, RING.1);
        let segment_above = r * r * (h / r).acos() - h * (r * r - h * h).sqrt();
        2.0 * PI * big_r * (PI * r * r - segment_above)
    };
    assert!((below(0.0) - RING_VOLUME / 2.0).abs() < 1e-12 * RING_VOLUME);

    for frame in Frame::all() {
        let mut topo = Topology::new();

        // Clipped at the ring's own mid-plane: the lower half of the tube
        // is a groove in the top face.
        let ringed = frame.ringed(&mut topo);
        let clip = frame.boxed(&mut topo, [84.0, 62.0, 32.0], [-10.0, -10.0, -24.0]);
        let halved = boolean(&mut topo, BooleanOp::Intersect, ringed, clip);
        if let Some(halved) = opened_or_refused(halved, frame, "ringed ∩ lower half") {
            check_open(
                &topo,
                halved,
                frame,
                "ringed ∩ lower half",
                64.0 * 42.0 * 8.0 - below(0.0),
                [25.0, 21.0, 7.0],
                [60.0, 38.0, 2.0],
            );
        }

        // Cut off above z = 9, a millimetre over the mid-plane.
        let ringed = frame.ringed(&mut topo);
        let upper = frame.boxed(&mut topo, [84.0, 62.0, 32.0], [-10.0, -10.0, 9.0]);
        let groove = boolean(&mut topo, BooleanOp::Cut, ringed, upper);
        if let Some(groove) = opened_or_refused(groove, frame, "ringed − above z = 9") {
            check_open(
                &topo,
                groove,
                frame,
                "ringed − above z = 9",
                64.0 * 42.0 * 9.0 - below(1.0),
                RING_TUBE,
                [60.0, 38.0, 2.0],
            );
        }

        // A pocket over the quarter of the ring beyond x = 30 and above its
        // mid-plane meets the whole torus face in eight half circles that
        // close up only together. The band splitter cannot cut that; the
        // cut must say so rather than return the stock with the cavity
        // filled in.
        let ringed = frame.ringed(&mut topo);
        let pocket = frame.boxed(&mut topo, [40.0, 62.0, 20.0], [30.0, -10.0, 8.0]);
        match boolean(&mut topo, BooleanOp::Cut, ringed, pocket) {
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
            Err(other) => panic!(
                "{}: expected an exact-only refusal, got {other}",
                frame.label("ringed − quarter pocket")
            ),
            Ok(solid) => panic!(
                "{}: expected a refusal, got {:?} of volume {}",
                frame.label("ringed − quarter pocket"),
                shells(&topo, solid),
                volume(&topo, solid)
            ),
        }
    }
}

/// The result of a cut through the ring, or `None` for a refusal where one
/// is allowed. The band splitter cuts the whole torus by the rings of a
/// plane square to its axis as built and moved far off, and refuses the
/// same cut tilted, at unit scale and above, by name
/// (`closed torus face ... crossed by a closed section loop`). A refusal is
/// what a cut it cannot make must return; a body without the opened tube is
/// what this pins against.
fn opened_or_refused(
    result: Result<SolidId, OperationsError>,
    frame: Frame,
    what: &str,
) -> Option<SolidId> {
    match result {
        Ok(solid) => Some(solid),
        Err(OperationsError::ExactOnlyUnattainable { .. }) if frame.name == "rotated" => None,
        Err(e) => panic!("{}: {e}", frame.label(what)),
    }
}

/// One shell, valid, `unit_volume`, `void` open and `material` kept.
fn check_open(
    topo: &Topology,
    solid: SolidId,
    frame: Frame,
    what: &str,
    unit_volume: f64,
    void: [f64; 3],
    material: [f64; 3],
) {
    let label = frame.label(what);
    let found = shells(topo, solid);
    assert_eq!(found.len(), 1, "{label}: one shell, got {found:?}");
    check_volume(topo, solid, frame, what, unit_volume);
    assert_eq!(
        side(topo, solid, frame, void),
        PointClassification::Outside,
        "{label}: the opened tube must be void"
    );
    assert_eq!(
        side(topo, solid, frame, material),
        PointClassification::Inside,
        "{label}: the stock must be material"
    );
}

/// Review of #2319: a cavity goes to the region that contains it, not to the
/// smallest region whose bounding box does. A 6 × 6 × 200 bar with a sealed
/// R2 × r0.5 ring at its middle is fused with a 20 × 20 × 2 washer around
/// it, whose 8 × 8 opening clears the bar by 1. Both regions' boxes hold the
/// ring and the washer's is the smaller, so the washer was given the ring
/// and the bar came back solid. The rule predates the torus fix; the torus
/// cavity is what now reaches it.
#[test]
fn a_cavity_goes_to_the_region_that_contains_it() {
    let ring_volume = 2.0 * PI * PI * 2.0 * 0.25;
    for frame in Frame::all() {
        let k = frame.k;
        let mut topo = Topology::new();
        let bar = frame.boxed(&mut topo, [6.0, 6.0, 200.0], [0.0; 3]);
        let ring = make_torus(&mut topo, 2.0 * k, 0.5 * k, 32).unwrap();
        let ring = frame.place(&mut topo, ring, [3.0, 3.0, 100.0]);
        let bar = boolean(&mut topo, BooleanOp::Cut, bar, ring).unwrap();
        check(
            &topo,
            bar,
            frame,
            "bar − ring",
            &[6, 1],
            7200.0 - ring_volume,
        );

        let plate = frame.boxed(&mut topo, [20.0, 20.0, 2.0], [-7.0, -7.0, 99.0]);
        let opening = frame.boxed(&mut topo, [8.0, 8.0, 10.0], [-1.0, -1.0, 95.0]);
        let washer = boolean(&mut topo, BooleanOp::Cut, plate, opening).unwrap();
        check_volume(&topo, washer, frame, "washer", 800.0 - 128.0);

        let what = "bar ∪ washer (regions)";
        let result = boolean_regions(&mut topo, BooleanOp::Fuse, bar, washer)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label(what)));
        let solids = topo.compound(result.compound).unwrap().solids().to_vec();
        assert_eq!(solids.len(), 2, "{}: two regions", frame.label(what));
        let mut found: Vec<(Vec<usize>, f64)> = solids
            .iter()
            .map(|&solid| {
                let report = validate_solid(&topo, solid).unwrap();
                assert!(
                    report.is_valid(),
                    "{}: {:?}",
                    frame.label(what),
                    report.issues
                );
                (shells(&topo, solid), volume(&topo, solid) / k.powi(3))
            })
            .collect();
        found.compact_sort_by(|a, b| a.1.total_cmp(&b.1));
        let (washer_shells, washer_volume) = &found[0];
        let (bar_shells, bar_volume) = &found[1];
        assert_eq!(
            washer_shells.len(),
            1,
            "{}: the washer has no cavity",
            frame.label(what)
        );
        // The bar's walls come out of the fuse split at the washer's
        // heights; what this pins is the one-face ring among its shells.
        assert!(
            bar_shells.len() == 2 && bar_shells[1] == 1,
            "{}: the bar keeps its ring, got {found:?}",
            frame.label(what)
        );
        for (measured, expected) in [(*washer_volume, 672.0), (*bar_volume, 7200.0 - ring_volume)] {
            assert!(
                ((measured - expected) / expected).abs() < 1e-9,
                "{}: volume {measured}, expected {expected}",
                frame.label(what)
            );
        }
    }
}

/// Review of #3001: a ring standing in the void a thicker ring leaves holds
/// the middle of that ring's tube, but none of its surface. The void belongs
/// to the box round it, however the rings lie and whichever is named first.
#[test]
fn a_ring_in_a_rings_void_does_not_take_the_void() {
    let (void, island) = [2.0, 1.5].map(|r| 2.0 * PI * PI * 5.0 * r * r).into();
    let lean = (1.0 / 3.0_f64.sqrt()).acos();
    for frame in Frame::all() {
        for (turn, name) in [
            (Mat4::identity(), "level"),
            (
                Mat4::rotation_z(PI / 4.0) * Mat4::rotation_y(lean),
                "on (1, 1, 1)",
            ),
        ] {
            for box_first in [true, false] {
                let k = frame.k;
                let mut topo = Topology::new();
                let block = frame.boxed(&mut topo, [20.0; 3], [-10.0; 3]);
                let [thick, thin] = [2.0, 1.5].map(|r| {
                    let ring = make_torus(&mut topo, 5.0 * k, r * k, 32).unwrap();
                    transform_solid(&mut topo, ring, &turn).unwrap();
                    frame.place(&mut topo, ring, [0.0; 3])
                });
                let hollow = boolean(&mut topo, BooleanOp::Cut, block, thick).unwrap();
                let (a, b) = if box_first {
                    (hollow, thin)
                } else {
                    (thin, hollow)
                };
                let what = format!("hollow box ∪ ring {name}, box first {box_first}");
                let result = boolean_regions(&mut topo, BooleanOp::Fuse, a, b)
                    .unwrap_or_else(|e| panic!("{}: {e}", frame.label(&what)));
                let mut solids = topo.compound(result.compound).unwrap().solids().to_vec();
                solids.compact_sort_by(|&a, &b| volume(&topo, b).total_cmp(&volume(&topo, a)));
                assert_eq!(solids.len(), 2, "{}: two regions", frame.label(&what));
                check(&topo, solids[0], frame, &what, &[6, 1], 8000.0 - void);
                check(&topo, solids[1], frame, &what, &[1], island);
            }
        }
    }
}

/// Review of #2319: a whole torus is bounded by its exact extent, not by its
/// carrier's loose box. The ring tilted 45° about x reaches 5/√2 + 2 ≈ 5.536
/// above its centre, where `ToroidalSurface::aabb` says 6.364. A clip at
/// z = 14 clears it by 0.464, yet the clipped stock's box did not hold the
/// loose one and the cut refused (`closed hole shell is not contained by any
/// growth region`).
#[test]
fn a_tilted_torus_cavity_is_bounded_by_its_own_extent() {
    for frame in Frame::all() {
        let k = frame.k;
        let mut topo = Topology::new();
        let stock = frame.stock(&mut topo);
        let ring = make_torus(&mut topo, RING.0 * k, RING.1 * k, 32).unwrap();
        transform_solid(&mut topo, ring, &Mat4::rotation_x(PI / 4.0)).unwrap();
        let ring = frame.place(&mut topo, ring, RING.2);
        let tilted = boolean(&mut topo, BooleanOp::Cut, stock, ring).unwrap();
        check(
            &topo,
            tilted,
            frame,
            "stock − tilted ring",
            &[6, 1],
            STOCK_VOLUME - RING_VOLUME,
        );

        let clip = frame.boxed(&mut topo, [84.0, 62.0, 30.0], [-10.0, -10.0, -16.0]);
        let kept = boolean(&mut topo, BooleanOp::Intersect, tilted, clip)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("tilted ring ∩ below z = 14")));
        check(
            &topo,
            kept,
            frame,
            "tilted ring ∩ below z = 14",
            &[6, 1],
            64.0 * 42.0 * 14.0 - RING_VOLUME,
        );
    }
}

/// Review of #2319: the lone torus a region boolean now assembles is one
/// face, a closed surface on its own, and passes the result's face-count
/// floor. A ring inside a box, intersected, is the ring.
#[test]
fn a_whole_torus_region_passes_the_face_floor() {
    for frame in Frame::all() {
        let k = frame.k;
        let mut topo = Topology::new();
        let ring = make_torus(&mut topo, RING.0 * k, RING.1 * k, 32).unwrap();
        let ring = frame.place(&mut topo, ring, RING.2);
        let stock = frame.stock(&mut topo);
        let what = "ring ∩ stock (regions)";
        let result = boolean_regions(&mut topo, BooleanOp::Intersect, ring, stock)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label(what)));
        let solids = topo.compound(result.compound).unwrap().solids().to_vec();
        assert_eq!(solids.len(), 1, "{}: one region", frame.label(what));
        check(&topo, solids[0], frame, what, &[1], RING_VOLUME);
    }
}

/// A closed cylinder of `radius` and `height` about the z axis, base at
/// z = 0, built as `make_cylinder` builds it but with each rim split into
/// four arcs at the points where x = ±`split`, the seam through the first.
/// Its corner box is then `2·split` wide, far less than the cylinder.
fn split_rim_cylinder(topo: &mut Topology, radius: f64, height: f64, split: f64) -> SolidId {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let a = (split / radius).acos();
    let angles = [a, PI - a, PI + a, 2.0 * PI - a, a + 2.0 * PI];
    let z = Vec3::new(0.0, 0.0, 1.0);
    let rim = |topo: &mut Topology, h: f64| {
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, h),
            z,
            radius,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let vertices: Vec<_> = angles[..4]
            .iter()
            .map(|&t| topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)))
            .collect();
        let arcs: Vec<_> = (0..4)
            .map(|i| {
                let mut edge = Edge::new(
                    vertices[i],
                    vertices[(i + 1) % 4],
                    EdgeCurve::Circle(circle.clone()),
                );
                edge.set_trim(Some((angles[i], angles[i + 1])));
                topo.add_edge(edge)
            })
            .collect();
        (vertices[0], arcs)
    };
    let (bottom_seam, bottom) = rim(topo, 0.0);
    let (top_seam, top) = rim(topo, height);
    let seam = topo.add_edge(Edge::new(bottom_seam, top_seam, EdgeCurve::Line));

    let mut lateral: Vec<_> = bottom.iter().map(|&e| OrientedEdge::new(e, true)).collect();
    lateral.push(OrientedEdge::new(seam, true));
    lateral.extend(top.iter().rev().map(|&e| OrientedEdge::new(e, false)));
    lateral.push(OrientedEdge::new(seam, false));
    let lateral = topo.add_wire(Wire::new(lateral, true).unwrap());
    let surface = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z, radius).unwrap();
    let lateral = topo.add_face(Face::new(lateral, vec![], FaceSurface::Cylinder(surface)));

    let floor: Vec<_> = bottom
        .iter()
        .rev()
        .map(|&e| OrientedEdge::new(e, false))
        .collect();
    let floor = topo.add_wire(Wire::new(floor, true).unwrap());
    let floor = topo.add_face(Face::new(
        floor,
        vec![],
        FaceSurface::Plane { normal: -z, d: 0.0 },
    ));
    let roof: Vec<_> = top.iter().map(|&e| OrientedEdge::new(e, true)).collect();
    let roof = topo.add_wire(Wire::new(roof, true).unwrap());
    let roof = topo.add_face(Face::new(
        roof,
        vec![],
        FaceSurface::Plane {
            normal: z,
            d: height,
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![lateral, floor, roof]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// Re-check of #2319: of two regions that both hold a cavity, the cavity
/// goes to the one the other contains, not to the one with the smaller box.
/// A drum (radius 10, height 20) with a sealed void (radius 8, height 16)
/// holds a 10-cube in its void, and the cube holds a small ring (radii 0.6
/// and 0.2). The drum's rims are split where x = ±1 (the void's where
/// x = ±0.75), so the drum's corner box, 2 × 2√99 × 20 ≈ 796, is smaller
/// than the cube's 1000. Both hold the ring's tube; read by box size the
/// ring went to the drum and the cube came back solid.
#[test]
fn a_cavity_goes_to_the_innermost_of_nested_regions() {
    let drum_volume = 20.0 * 100.0 * PI - 16.0 * 64.0 * PI;
    let ring_volume = 2.0 * PI * PI * 0.6 * 0.04;
    // The corner boxes are what this pins, and they are the arithmetic
    // above only as built and moved off the origin; the tilted placement
    // refuses the hand-built drum's fuse on free boundary edges, which
    // says nothing about where a cavity goes.
    for frame in Frame::all().into_iter().filter(|f| f.name != "rotated") {
        let k = frame.k;
        let mut topo = Topology::new();
        let drum = split_rim_cylinder(&mut topo, 10.0 * k, 20.0 * k, 1.0 * k);
        let drum = frame.place(&mut topo, drum, [0.0; 3]);
        check_volume(&topo, drum, frame, "split-rim drum", 2000.0 * PI);
        let void = split_rim_cylinder(&mut topo, 8.0 * k, 16.0 * k, 0.75 * k);
        let void = frame.place(&mut topo, void, [0.0, 0.0, 2.0]);
        let drum = boolean(&mut topo, BooleanOp::Cut, drum, void)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label("drum − void")));
        check(&topo, drum, frame, "hollow drum", &[3, 3], drum_volume);

        let cube = frame.boxed(&mut topo, [10.0; 3], [-5.0, -5.0, 5.0]);
        let ring = make_torus(&mut topo, 0.6 * k, 0.2 * k, 32).unwrap();
        let ring = frame.place(&mut topo, ring, [0.0, 0.0, 10.0]);
        let cube = boolean(&mut topo, BooleanOp::Cut, cube, ring).unwrap();
        check(
            &topo,
            cube,
            frame,
            "cube − ring",
            &[6, 1],
            1000.0 - ring_volume,
        );

        let what = "drum ∪ cube (regions)";
        let result = boolean_regions(&mut topo, BooleanOp::Fuse, drum, cube)
            .unwrap_or_else(|e| panic!("{}: {e}", frame.label(what)));
        let solids = topo.compound(result.compound).unwrap().solids().to_vec();
        assert_eq!(solids.len(), 2, "{}: two regions", frame.label(what));
        let mut found: Vec<(Vec<usize>, f64)> = solids
            .iter()
            .map(|&solid| {
                let report = validate_solid(&topo, solid).unwrap();
                assert!(
                    report.is_valid(),
                    "{}: {:?}",
                    frame.label(what),
                    report.issues
                );
                (shells(&topo, solid), volume(&topo, solid) / k.powi(3))
            })
            .collect();
        found.compact_sort_by(|a, b| a.1.total_cmp(&b.1));
        let (cube_shells, cube_volume) = &found[0];
        let (drum_shells, drum_measured) = &found[1];
        assert_eq!(
            cube_shells,
            &[6, 1],
            "{}: the cube keeps its ring, got {found:?}",
            frame.label(what)
        );
        assert_eq!(
            drum_shells,
            &[3, 3],
            "{}: the drum keeps only its void, got {found:?}",
            frame.label(what)
        );
        for (measured, expected) in [
            (*cube_volume, 1000.0 - ring_volume),
            (*drum_measured, drum_volume),
        ] {
            assert!(
                ((measured - expected) / expected).abs() < 1e-9,
                "{}: volume {measured}, expected {expected}",
                frame.label(what)
            );
        }
    }
}
