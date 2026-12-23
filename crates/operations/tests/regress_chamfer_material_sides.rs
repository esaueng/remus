//! Regression: a chamfer goes on the material side of both its faces.
//!
//! The rim of a blind hole's floor or a post's foot is filled in, not cut
//! off, and the construction took the other corner there: it read the sides
//! off the plate's stored normal and never asked whether the plate's face was
//! `reversed`. What was left was the cutter, whose hidden corner lies one
//! setback behind the edge and came out through a floor or a wall thinner than
//! that: a chamfered blind hole grew a cone under the part and still passed
//! validation (#2915). Conical walls had the same fault on a plate a cut left.
//!
//! A rim that is only part of a turn may also run backwards about its axis.
//! Its contacts always ran forward, over the three quarters it is missing.
//!
//! All of these were closed, valid solids of the wrong shape, so sizes are
//! checked here against closed forms.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::HashMap;
use std::f64::consts::PI;

use remus_blend::BlendError;
use remus_check::properties::{PropertiesOptions, solid_properties};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::{chamfer_v2, fillet_v2};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_bounding_box;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::tessellate::tessellate_solid_with_tolerance;
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_edges;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

fn block(topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let solid = make_box(topo, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    solid
}

/// A round bar about the z axis from `(radius, z)` to `(radius, z)`.
fn bar(topo: &mut Topology, from: [f64; 2], to: [f64; 2]) -> SolidId {
    let height = to[1] - from[1];
    let solid = if (from[0] - to[0]).abs() < 1e-12 {
        make_cylinder(topo, from[0], height).unwrap()
    } else {
        make_cone(topo, from[0], to[0], height).unwrap()
    };
    transform_solid(topo, solid, &Mat4::translation(0.0, 0.0, from[1])).unwrap();
    solid
}

fn cut(topo: &mut Topology, body: SolidId, tool: SolidId) -> SolidId {
    boolean(topo, BooleanOp::Cut, body, tool).unwrap()
}

/// Which rim of a plate at `z = 0` with a wall about the z axis.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Rim {
    /// A hole's mouth: the wall goes down into the plate, material outside.
    Mouth,
    /// A blind hole's floor: the wall goes up, material outside.
    Floor,
    /// A post's foot: the wall goes up, material inside.
    Foot,
    /// A post's end: the wall goes down, material inside.
    End,
}

/// A plate with one rim of radius 4 at `z = 0`, and walls 6 long.
#[derive(Clone, Copy, Debug)]
struct Part {
    rim: Rim,
    /// How much the wall's radius grows for each unit away from the plate.
    slope: f64,
    /// Whether the plate's face was left by a cut, and so is `reversed`.
    cut_plate: bool,
    /// Material behind the plate.
    thickness: f64,
    /// Radius of a bore through a post, 0 for none.
    bore: f64,
    /// How much of the turn is there: 1, 1/2 or 1/4.
    share: f64,
}

const PART: Part = Part {
    rim: Rim::Floor,
    slope: 0.0,
    cut_plate: false,
    thickness: 5.0,
    bore: 0.0,
    share: 1.0,
};
const RADIUS: f64 = 4.0;
const WALL: f64 = 6.0;

impl Part {
    fn build(&self, topo: &mut Topology) -> SolidId {
        let at = |z: f64| [RADIUS + self.slope * z.abs(), z];
        let below = -self.thickness;
        let solid = match self.rim {
            Rim::Mouth => {
                // The hole goes right through, `thickness` deep.
                let plate = if self.cut_plate {
                    let blank = block(topo, [-14.0, -14.0, below], [14.0, 14.0, 3.0]);
                    let mill = block(topo, [-13.0, -13.0, 0.0], [13.0, 13.0, 4.0]);
                    cut(topo, blank, mill)
                } else {
                    block(topo, [-14.0, -14.0, below], [14.0, 14.0, 0.0])
                };
                // A cutter that starts in the plate would leave coplanar caps.
                let drill = bar(topo, at(below - 1.0), [RADIUS - self.slope, 1.0]);
                cut(topo, plate, drill)
            }
            Rim::Floor => {
                // A floor left by a drill is always a cut's face; one that is
                // not comes from joining a ring to a plate.
                if self.cut_plate {
                    let blank = block(topo, [-14.0, -14.0, below], [14.0, 14.0, WALL]);
                    let drill = bar(topo, at(0.0), at(WALL + 1.0));
                    cut(topo, blank, drill)
                } else {
                    let plate = block(topo, [-14.0, -14.0, below], [14.0, 14.0, 0.0]);
                    let ring = block(topo, [-13.0, -13.0, 0.0], [13.0, 13.0, WALL]);
                    let through = bar(topo, [RADIUS - self.slope, -1.0], at(WALL + 1.0));
                    let ring = cut(topo, ring, through);
                    boolean(topo, BooleanOp::Fuse, plate, ring).unwrap()
                }
            }
            Rim::Foot => {
                let body = if self.cut_plate {
                    let blank = block(topo, [-14.0, -14.0, below], [14.0, 14.0, WALL]);
                    let around = block(topo, [-13.0, -13.0, 0.0], [13.0, 13.0, WALL + 1.0]);
                    let post = bar(topo, [RADIUS - self.slope, -1.0], at(WALL + 2.0));
                    let around = cut(topo, around, post);
                    cut(topo, blank, around)
                } else {
                    let plate = block(topo, [-14.0, -14.0, below], [14.0, 14.0, 0.0]);
                    let post = bar(topo, at(0.0), at(WALL));
                    boolean(topo, BooleanOp::Fuse, plate, post).unwrap()
                };
                self.bored(topo, body)
            }
            Rim::End => {
                let post = if self.cut_plate {
                    let post = bar(topo, at(-WALL), [RADIUS - self.slope, 1.0]);
                    let saw = block(topo, [-14.0, -14.0, 0.0], [14.0, 14.0, 2.0]);
                    cut(topo, post, saw)
                } else {
                    bar(topo, at(-WALL), at(0.0))
                };
                self.bored(topo, post)
            }
        };
        if self.share > 0.9 {
            return solid;
        }
        let half = block(topo, [0.0, -30.0, -30.0], [30.0, 30.0, 30.0]);
        let solid = cut(topo, solid, half);
        if self.share > 0.4 {
            return solid;
        }
        let half = block(topo, [-30.0, 0.0, -30.0], [30.0, 30.0, 30.0]);
        cut(topo, solid, half)
    }

    fn bored(&self, topo: &mut Topology, body: SolidId) -> SolidId {
        if self.bore <= 0.0 {
            return body;
        }
        let drill = bar(topo, [self.bore, -20.0], [self.bore, 20.0]);
        cut(topo, body, drill)
    }

    /// The section the rim sweeps: the corner and the two ways out of it.
    fn section(&self) -> ([f64; 2], [f64; 2], [f64; 2]) {
        let plate = match self.rim {
            Rim::Mouth | Rim::Foot => [1.0, 0.0],
            Rim::Floor | Rim::End => [-1.0, 0.0],
        };
        let up = match self.rim {
            Rim::Mouth | Rim::End => -1.0,
            Rim::Floor | Rim::Foot => 1.0,
        };
        let length = self.slope.hypot(1.0);
        ([RADIUS, 0.0], plate, [self.slope / length, up / length])
    }

    /// Change of volume of a chamfer (Pappus).
    fn chamfer_change(&self, on_plate: f64, on_wall: f64) -> f64 {
        let (corner, plate, wall) = self.section();
        let sine = (plate[0] * wall[1] - plate[1] * wall[0]).abs();
        let centroid = corner[0] + (plate[0] * on_plate + wall[0] * on_wall) / 3.0;
        self.signed(on_plate * on_wall * sine / 2.0 * centroid)
    }

    /// Change of volume of a fillet; upright walls only.
    fn fillet_change(&self, r: f64) -> f64 {
        assert!(self.slope == 0.0);
        let area = r * r * (1.0 - PI / 4.0);
        let moment = r * r * r / 2.0 - PI * r * r / 4.0 * (r - 4.0 * r / (3.0 * PI));
        let (corner, plate, _) = self.section();
        self.signed(area * corner[0] + plate[0] * moment)
    }

    fn signed(&self, moment: f64) -> f64 {
        let volume = 2.0 * PI * self.share * moment;
        match self.rim {
            Rim::Floor | Rim::Foot => volume,
            Rim::Mouth | Rim::End => -volume,
        }
    }

    /// The part, its rim's edges, and whether the plate is the first face of
    /// each, the one a chamfer's first distance is on.
    fn made(&self, topo: &mut Topology) -> (SolidId, Vec<EdgeId>, bool) {
        let solid = self.build(topo);
        let rims: Vec<EdgeId> = solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                    if (c.radius() - RADIUS).abs() < 1e-9 && c.center().z().abs() < 1e-9)
            })
            .collect();
        assert!(!rims.is_empty(), "{self:?}: no rim");
        let adjacency = topo.build_adjacency(solid).unwrap();
        let is_plate = |face: FaceId| {
            matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Plane { .. }
            )
        };
        let first: Vec<bool> = rims
            .iter()
            .map(|&edge| {
                let faces = adjacency.faces_for_edge(edge);
                let plate = usize::from(!is_plate(faces[0]));
                assert_eq!(
                    topo.face(faces[plate]).unwrap().is_reversed(),
                    self.cut_plate,
                    "{self:?}: the plate no longer has the orientation under test"
                );
                plate == 0
            })
            .collect();
        assert!(first.iter().all(|&f| f == first[0]), "{self:?}: {first:?}");
        (solid, rims, first[0])
    }

    fn check_chamfer(&self, on_plate: f64, on_wall: f64) {
        let mut topo = Topology::new();
        let (solid, rims, plate_first) = self.made(&mut topo);
        let what = format!("{self:?}, chamfer {on_plate} x {on_wall}");
        let (d1, d2) = if plate_first {
            (on_plate, on_wall)
        } else {
            (on_wall, on_plate)
        };
        let before = Before::of(&topo, solid);
        let result =
            chamfer_v2(&mut topo, solid, &rims, d1, d2).unwrap_or_else(|e| panic!("{what}: {e}"));
        let want = self.chamfer_change(on_plate, on_wall);
        before.assert_changed_by(&topo, result.solid, want, &what);
    }
}

/// What a blend starts from.
struct Before {
    volume: f64,
    lo: Point3,
    hi: Point3,
}

impl Before {
    fn of(topo: &Topology, solid: SolidId) -> Self {
        let bounds = solid_bounding_box(topo, solid).unwrap();
        Self {
            volume: mass(topo, solid),
            lo: bounds.min,
            hi: bounds.max,
        }
    }

    /// The blended body is sound, its mesh closes, it stays within the bounds
    /// it had, and it changed by exactly `want`.
    fn assert_changed_by(&self, topo: &Topology, solid: SolidId, want: f64, what: &str) {
        let report = validate_solid(topo, solid).unwrap();
        assert!(report.is_valid(), "{what}: {report:?}");
        let change = mass(topo, solid) - self.volume;
        assert!(
            (change - want).abs() < 1e-7 * self.volume,
            "{what}: changed by {change}, not {want}"
        );
        let bounds = solid_bounding_box(topo, solid).unwrap();
        for (out, past) in [
            ("below", self.lo - bounds.min),
            ("above", bounds.max - self.hi),
        ] {
            assert!(
                past.x().max(past.y()).max(past.z()) < 1e-6,
                "{what}: reaches {past:?} {out} the part"
            );
        }

        // Every mesh edge is run once each way, seams welded by position.
        let mesh = tessellate_solid_with_tolerance(topo, solid, 0.02, 0.1).unwrap();
        #[allow(clippy::cast_possible_truncation)]
        let corner = |index: u32| {
            let p = mesh.positions[index as usize];
            [p.x(), p.y(), p.z()].map(|x| (x * 1e6).round() as i64)
        };
        let mut runs: HashMap<_, i32> = HashMap::new();
        for triangle in mesh.indices.chunks_exact(3) {
            for (from, to) in [(0, 1), (1, 2), (2, 0)] {
                let (a, b) = (corner(triangle[from]), corner(triangle[to]));
                if a != b {
                    *runs.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
                }
            }
        }
        let open = runs.values().filter(|&&sum| sum != 0).count();
        assert_eq!(open, 0, "{what}: the mesh must close");
    }
}

fn mass(topo: &Topology, solid: SolidId) -> f64 {
    solid_properties(topo, solid, &PropertiesOptions::default())
        .unwrap()
        .mass
}

/// The three parts of #2915: a radius 4 blind hole in a block 10 high, its
/// floor chamfered by 2. Nothing may show below the part.
#[test]
fn a_blind_hole_floor_is_filled_whatever_lies_behind_it() {
    for (half, floor, want) in [
        (10.0, 5.0, 3_790.560),
        (10.0, 1.0, 3_589.499),
        (5.5, 5.0, 1_000.560),
    ] {
        let mut topo = Topology::new();
        let blank = block(&mut topo, [-half, -half, 0.0], [half, half, 10.0]);
        let drill = bar(&mut topo, [4.0, floor], [4.0, 11.0]);
        let solid = cut(&mut topo, blank, drill);
        let rim: Vec<EdgeId> = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(c)
                    if (c.center().z() - floor).abs() < 1e-9)
            })
            .collect();
        assert_eq!(rim.len(), 1);
        let what = format!("block {half}, floor {floor}");
        let before = Before::of(&topo, solid);
        let result = chamfer_v2(&mut topo, solid, &rim, 2.0, 2.0).unwrap();
        before.assert_changed_by(&topo, result.solid, 4.0 * PI * (4.0 - 2.0 / 3.0), &what);
        let volume = mass(&topo, result.solid);
        assert!((volume - want).abs() < 1e-3, "{what}: {volume}");
    }
}

/// Floors and feet with less behind them than the chamfer is wide, on plates
/// of either orientation.
#[test]
fn filled_rims_do_not_reach_through_thin_plates_or_posts() {
    for cut_plate in [false, true] {
        for thickness in [0.25, 1.0, 5.0] {
            for (d1, d2) in [(0.5, 0.5), (2.0, 2.0), (1.0, 2.5), (2.5, 1.0)] {
                for (rim, bore) in [(Rim::Floor, 0.0), (Rim::Foot, 0.0), (Rim::Foot, 3.5)] {
                    let part = Part {
                        rim,
                        cut_plate,
                        thickness,
                        bore,
                        ..PART
                    };
                    part.check_chamfer(d1, d2);
                }
            }
        }
    }
}

/// Every rim of a conical wall, on plates of either orientation.
#[test]
fn conical_walls_are_chamfered_on_their_material_side() {
    for rim in [Rim::Mouth, Rim::Floor, Rim::Foot, Rim::End] {
        for cut_plate in [false, true] {
            for slope in [-0.25, 0.25, 0.5] {
                for (d1, d2) in [(0.5, 0.5), (1.5, 1.5), (0.6, 1.4), (1.4, 0.6)] {
                    let part = Part {
                        rim,
                        slope,
                        cut_plate,
                        ..PART
                    };
                    part.check_chamfer(d1, d2);
                }
            }
        }
    }
}

/// Half and quarter turns: whichever way the rim's arcs run, the bevel lies
/// along them and not along the rest of the circle.
#[test]
fn part_turn_rims_are_chamfered_along_their_own_arc() {
    for rim in [Rim::Mouth, Rim::Floor, Rim::Foot, Rim::End] {
        for cut_plate in [false, true] {
            for share in [0.5, 0.25] {
                for (thickness, d1, d2) in [(5.0, 1.0, 1.0), (5.0, 0.6, 1.4), (0.5, 1.4, 0.6)] {
                    if rim == Rim::Mouth && thickness < d2 {
                        // The bevel would run out below the plate.
                        continue;
                    }
                    let part = Part {
                        rim,
                        cut_plate,
                        thickness,
                        share,
                        ..PART
                    };
                    part.check_chamfer(d1, d2);
                }
            }
        }
    }
}

/// The same body the other way up, so its arcs run the other way round.
#[test]
fn part_turn_rims_hold_in_any_frame() {
    let over = rotation_degrees(Vec3::new(1.0, 0.0, 0.0), 180.0, Point3::new(0.0, 0.0, 0.0));
    let askew = rotation_degrees(Vec3::new(0.3, -0.7, 0.5), 37.0, Point3::new(0.0, 0.0, 0.0));
    let frames = [
        over.unwrap(),
        Mat4::translation(400.0, -300.0, 200.0) * askew.unwrap(),
    ];
    for rim in [Rim::Mouth, Rim::Floor, Rim::Foot, Rim::End] {
        for frame in frames {
            let part = Part {
                rim,
                cut_plate: true,
                thickness: 2.0,
                share: 0.25,
                ..PART
            };
            let mut topo = Topology::new();
            let (solid, rims, _) = part.made(&mut topo);
            transform_solid(&mut topo, solid, &frame).unwrap();
            let what = format!("{part:?} turned by {frame:?}");
            let before = mass(&topo, solid);
            let result = chamfer_v2(&mut topo, solid, &rims, 1.0, 1.0)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(validate_solid(&topo, result.solid).unwrap().is_valid());
            let change = mass(&topo, result.solid) - before;
            let want = part.chamfer_change(1.0, 1.0);
            assert!(
                (change - want).abs() < 1e-6 * before,
                "{what}: changed by {change}, not {want}"
            );
        }
    }
}

/// Fillets took the same arc: half a hole, the rest of it lost to a slot.
#[test]
fn a_half_mouth_is_filleted_along_its_own_arc() {
    for over in [false, true] {
        for radius in [0.5, 1.5, 3.0] {
            let mut topo = Topology::new();
            let plate = block(&mut topo, [-14.0, -14.0, -9.0], [14.0, 14.0, 0.0]);
            let mill = block(&mut topo, [0.0, -15.0, -6.0], [4.5, 15.0, 1.0]);
            let plate = cut(&mut topo, plate, mill);
            let drill = bar(&mut topo, [RADIUS, -10.0], [RADIUS, 1.0]);
            let solid = cut(&mut topo, plate, drill);
            let rims =
                edges_at_the_floor(&topo, solid, |curve| matches!(curve, EdgeCurve::Circle(_)));
            if over {
                let axis = Vec3::new(1.0, 0.0, 0.0);
                let turn = rotation_degrees(axis, 180.0, Point3::new(0.0, 0.0, 0.0));
                transform_solid(&mut topo, solid, &turn.unwrap()).unwrap();
            }
            let what = format!("turned over: {over}, fillet {radius}");
            let before = Before::of(&topo, solid);
            let result = fillet_v2(&mut topo, solid, &rims, radius)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let mouth = Part {
                rim: Rim::Mouth,
                share: 0.5,
                ..PART
            };
            let want = mouth.fillet_change(radius);
            before.assert_changed_by(&topo, result.solid, want, &what);
        }
    }
}

/// The edges at `z = 0` within 5 of the axis, on a curve of the wanted kind.
fn edges_at_the_floor(
    topo: &Topology,
    solid: SolidId,
    wanted: impl Fn(&EdgeCurve) -> bool,
) -> Vec<EdgeId> {
    let edges: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let edge = topo.edge(edge).unwrap();
            wanted(edge.curve())
                && [edge.start(), edge.end()].iter().all(|&vertex| {
                    let p = topo.vertex(vertex).unwrap().point();
                    p.z().abs() < 1e-9 && p.x().hypot(p.y()) < 5.0 + 1e-9
                })
        })
        .collect();
    assert!(!edges.is_empty());
    edges
}

/// A D-shaped pocket: its floor's arcs and its flat each go to the cutter,
/// and how thick the floor is makes no difference to any of them.
#[test]
fn a_floor_is_filled_the_same_however_thin_it_is() {
    type Wanted = fn(&EdgeCurve) -> bool;
    let choices: [(&str, Wanted, &[f64]); 3] = [
        (
            "flat",
            |curve| matches!(curve, EdgeCurve::Line),
            &[0.3, 0.02],
        ),
        (
            "arcs",
            |curve| matches!(curve, EdgeCurve::Circle(_)),
            &[0.3],
        ),
        ("all", |_| true, &[0.3]),
    ];
    for (name, wanted, thin) in choices {
        for (d1, d2) in [(0.5, 0.5), (0.5, 1.2)] {
            let mut thick = None;
            for floor in std::iter::once(4.0).chain(thin.iter().copied()) {
                let mut topo = Topology::new();
                let blank = block(&mut topo, [-9.0, -9.0, -floor], [9.0, 9.0, 6.0]);
                let round = bar(&mut topo, [5.0, 0.0], [5.0, 8.0]);
                let flat = block(&mut topo, [1.0, -9.0, -1.0], [9.0, 9.0, 9.0]);
                let pocket = cut(&mut topo, round, flat);
                let solid = cut(&mut topo, blank, pocket);
                let edges = edges_at_the_floor(&topo, solid, wanted);
                let what = format!("{name}, {d1} x {d2}, floor {floor}");
                let before = Before::of(&topo, solid);
                let result = chamfer_v2(&mut topo, solid, &edges, d1, d2)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let change = mass(&topo, result.solid) - before.volume;
                assert!(change > 0.0, "{what}: a floor's chamfer adds material");
                let want = *thick.get_or_insert(change);
                before.assert_changed_by(&topo, result.solid, want, &what);
            }
        }
    }
}

/// A round bar milled down to a step, thin or not. The cutter's hidden corner
/// also came out through the bar's own round side.
#[test]
fn a_milled_step_is_filled_without_showing_behind_it() {
    for step in [4.0, 0.3] {
        for (d1, d2) in [(0.5, 0.5), (1.0, 1.0), (0.5, 1.2)] {
            let mut topo = Topology::new();
            let round = bar(&mut topo, [5.0, -step], [5.0, 6.0]);
            let mill = block(&mut topo, [0.0, -9.0, 0.0], [9.0, 9.0, 9.0]);
            let solid = cut(&mut topo, round, mill);
            let edges = edges_at_the_floor(&topo, solid, |curve| matches!(curve, EdgeCurve::Line));
            let what = format!("step {step}, {d1} x {d2}");
            let before = Before::of(&topo, solid);
            let result = chamfer_v2(&mut topo, solid, &edges, d1, d2)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            // The bevel ends square to the edge, 10 long.
            before.assert_changed_by(&topo, result.solid, d1 * d2 / 2.0 * 10.0, &what);
        }
    }
}

/// A narrow bore along the edge, behind the floor and the wall it joins. The
/// cutter's hidden part took it in, and the cutter's ends closed it.
#[test]
fn a_bore_behind_the_edge_is_left_open() {
    for (radius, at) in [(0.1, 0.25), (0.1, 0.4), (0.02, 0.05)] {
        let mut topo = Topology::new();
        let blank = block(&mut topo, [-9.0, -9.0, -4.0], [9.0, 9.0, 6.0]);
        let round = bar(&mut topo, [5.0, 0.0], [5.0, 8.0]);
        let flat = block(&mut topo, [1.0, -9.0, -1.0], [9.0, 9.0, 9.0]);
        let pocket = cut(&mut topo, round, flat);
        let blind = cut(&mut topo, blank, pocket);
        let bore = make_cylinder(&mut topo, radius, 40.0).unwrap();
        let place = Mat4::translation(1.0 + at, 20.0, -at) * Mat4::rotation_x(PI / 2.0);
        transform_solid(&mut topo, bore, &place).unwrap();
        let solid = cut(&mut topo, blind, bore);
        let edges = edges_at_the_floor(&topo, solid, |curve| matches!(curve, EdgeCurve::Line));
        for (d1, d2) in [(0.5, 0.5), (0.5, 1.2)] {
            let mut topo = topo.clone();
            let what = format!("bore {radius} at {at}, {d1} x {d2}");
            let before = Before::of(&topo, solid);
            let result = chamfer_v2(&mut topo, solid, &edges, d1, d2)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            before.assert_changed_by(&topo, result.solid, d1 * d2 * 24.0_f64.sqrt(), &what);
        }
    }
}

/// A post on a plate barely wider than its foot. The room the error names is
/// measured from the rim, not from where a flaring wall has widened to.
#[test]
fn a_foot_chamfer_past_its_plate_names_the_room_there_is() {
    for top in [2.0, 8.0] {
        let mut topo = Topology::new();
        let plate = bar(&mut topo, [5.1, -2.0], [5.1, 0.0]);
        let post = make_cone(&mut topo, 4.0, top, 8.0).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Fuse, plate, post).unwrap();
        let foot: Vec<EdgeId> = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let start = topo.edge(edge).unwrap().start();
                let p = topo.vertex(start).unwrap().point();
                p.z().abs() < 1e-9 && p.x().hypot(p.y()) < 4.5
            })
            .collect();
        chamfer_v2(&mut topo.clone(), solid, &foot, 1.0, 3.0).unwrap();
        match chamfer_v2(&mut topo, solid, &foot, 1.2, 3.0) {
            Err(OperationsError::Blend(BlendError::RadiusTooLarge { max_radius, .. })) => {
                assert!(
                    (max_radius - 1.1).abs() < 1e-9,
                    "flaring to {top}: {max_radius}"
                );
            }
            Err(error) => panic!("flaring to {top}: {error}"),
            Ok(_) => panic!("flaring to {top}: 1.2 does not fit in 1.1"),
        }
    }
}
