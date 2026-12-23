//! #2027: pcurves on swept surfaces, whose parameters the file states in its
//! own way, and the side such a surface faces.
//!
//! - `SURFACE_OF_REVOLUTION` over a `CIRCLE` becomes a torus. The file
//!   measures `v` from the circle's own x axis and in the circle's own
//!   direction, the torus from the outer equator towards the axis' tip.
//! - Over a B-spline it becomes a B-spline surface, whose `u` runs once round
//!   in rational quarters where the file's is an angle.
//! - The analytic surface's normal was taken for the file's. Where the
//!   profile runs the other way the two are opposite, and the face came in
//!   inside out: a solid called valid, with the volume of its wall's outside.
//! - A circle across the axis sweeps the inner sheet of a torus that crosses
//!   itself. The torus stands for its outer sheet only.
//!
//! The files this was found in are not committed. The fixtures are
//! hand-written wedges and turns in the same entity pattern.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
#![allow(clippy::print_stdout)]

mod step_text;

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_io::step::read_step_with_report;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use step_text::{Step, geometry_items};

const HEIGHT: f64 = 1.0;

/// The wall's profile, in the plane of radius and height.
#[derive(Clone, Copy, Debug)]
enum Profile {
    /// An ellipse, a circle where its axes are equal, about `(across, up)`:
    /// `start` is the angle of its first axis, `backwards` turns it clockwise.
    Conic {
        across: f64,
        up: f64,
        axes: [f64; 2],
        start: f64,
        backwards: bool,
    },
    /// A quadratic from `(1, 0)` by `(1.4, 0.5)` to `(1.1, 1)`.
    Spline,
    /// A line between the radii `bottom` and `top`, drawn downwards when
    /// `backwards`, whose own start is `before` ahead of the wall.
    Line {
        bottom: f64,
        top: f64,
        backwards: bool,
        before: f64,
    },
}

const SPLINE: [[f64; 2]; 3] = [[1.0, 0.0], [1.4, 0.5], [1.1, HEIGHT]];

impl Profile {
    const fn circle(across: f64, radius: f64, start: f64, backwards: bool) -> Self {
        Self::Conic {
            across,
            up: 0.4,
            axes: [radius, radius],
            start,
            backwards,
        }
    }

    /// Radius and height at the file's parameter `v`.
    fn at(self, v: f64) -> [f64; 2] {
        match self {
            Self::Conic {
                across,
                up,
                axes,
                start,
                backwards,
            } => {
                let turn = if backwards { -1.0 } else { 1.0 };
                let (sin, cos) = start.sin_cos();
                let (y, x) = v.sin_cos();
                let (x, y) = (axes[0] * x, turn * axes[1] * y);
                [across + x * cos - y * sin, up + x * sin + y * cos]
            }
            Self::Spline => [0, 1].map(|i| {
                let [a, b, c] = SPLINE.map(|pole| pole[i]);
                (1.0 - v) * (1.0 - v) * a + 2.0 * v * (1.0 - v) * b + v * v * c
            }),
            Self::Line {
                bottom,
                top,
                backwards,
                before,
            } => {
                let up = (v - before) / HEIGHT.hypot(top - bottom);
                let up = if backwards { 1.0 - up } else { up };
                [(top - bottom).mul_add(up, bottom), HEIGHT * up]
            }
        }
    }

    /// The parameter at the bottom and at the top of the wall.
    fn ends(self) -> [f64; 2] {
        match self {
            Self::Conic { .. } => {
                // The crossing of a height on the side away from the axis.
                let side = |height: f64| {
                    let off = |v: f64| self.at(v)[1] - height;
                    let steps = 720;
                    (0..steps)
                        .filter_map(|i| {
                            let at = |i: i32| TAU * f64::from(i) / f64::from(steps) - PI;
                            let (mut low, mut high) = (at(i), at(i + 1));
                            if off(low) * off(high) > 0.0 {
                                return None;
                            }
                            for _ in 0..80 {
                                let middle = low.midpoint(high);
                                if off(low) * off(middle) <= 0.0 {
                                    high = middle;
                                } else {
                                    low = middle;
                                }
                            }
                            Some(low.midpoint(high))
                        })
                        .max_by(|a, b| self.at(*a)[0].total_cmp(&self.at(*b)[0]))
                        .unwrap()
                };
                let bottom = side(0.0);
                let mut top = side(HEIGHT);
                top -= ((top - bottom) / TAU).round() * TAU;
                [bottom, top]
            }
            Self::Spline => [0.0, 1.0],
            Self::Line {
                bottom,
                top,
                backwards,
                before,
            } => {
                let after = before + HEIGHT.hypot(top - bottom);
                if backwards {
                    [after, before]
                } else {
                    [before, after]
                }
            }
        }
    }

    /// Half the integral of the radius squared over the height: the volume
    /// under one radian of wall.
    fn volume_per_radian(self) -> f64 {
        let [from, to] = self.ends();
        let steps = 2000;
        let at = |i: i32| self.at((to - from).mul_add(f64::from(i) / f64::from(steps), from));
        (0..steps)
            .map(|i| {
                let ([r0, z0], [r1, z1]) = (at(i), at(i + 1));
                (z1 - z0) * (r0 * r0 + r0 * r1 + r1 * r1) / 6.0
            })
            .sum()
    }
}

/// How the wall's pcurves are written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Form {
    /// None at all.
    Absent,
    /// A `LINE` from far before its edge.
    Line,
    /// A `LINE` trimmed to its use.
    Trimmed,
    /// A degree-one B-spline over the angle or the profile's parameter.
    Spline,
    /// The same, longer than its edge at both ends unless that is closed.
    LongSpline,
    /// The same, trimmed to its edge, and turning off across the wall's
    /// parameters after it.
    Tail,
}

/// A wall that is no revolved profile but its bottom ring, extruded.
#[derive(Clone, Copy, Debug)]
struct Extruded {
    /// The ring is drawn clockwise seen from where it is extruded to.
    against: bool,
    /// The ring's second axis as a share of its first: an ellipse unless 1.
    squash: f64,
}

#[derive(Clone, Copy, Debug)]
struct Turned {
    profile: Profile,
    /// The wall's `u`, a whole turn or less.
    from: f64,
    to: f64,
    /// The axis points down, so `u` turns clockwise seen from above.
    down: bool,
    degrees: bool,
    form: Form,
    extruded: Option<Extruded>,
}

/// The solid between the axis and `turned.profile`, over `u` from
/// `turned.from` to `turned.to`.
fn turned_solid(turned: Turned) -> String {
    let Turned { profile, .. } = turned;
    // The angle of the swept curve's plane, and of an extruded ring's start.
    let plane = if turned.extruded.is_some() { 0.0 } else { 0.35 };
    let squash = turned.extruded.map_or(1.0, |ring| ring.squash);
    let mut step = Step::default();
    let sign: f64 = if turned.down { -1.0 } else { 1.0 };
    let whole = turned.to - turned.from > TAU - 1e-9;
    let unit = if turned.degrees { 180.0 / PI } else { 1.0 };
    let place = |[across, z]: [f64; 2], u: f64| {
        let (sin, cos) = sign.mul_add(u, plane).sin_cos();
        [across * cos, squash * across * sin, z]
    };
    // The profile's curve in the half plane at `u`.
    let curve = |step: &mut Step, u: f64| match profile {
        Profile::Conic {
            across,
            up,
            axes,
            start,
            backwards,
        } => {
            let (sin, cos) = sign.mul_add(u, plane).sin_cos();
            let first = [start.cos() * cos, start.cos() * sin, start.sin()];
            // Counterclockwise from the radius to the height.
            let normal = if backwards {
                [-sin, cos, 0.0]
            } else {
                [sin, -cos, 0.0]
            };
            let frame = step.placement_along(place([across, up], u), normal, first);
            if (axes[0] - axes[1]).abs() < 1e-12 {
                step.add(&format!("CIRCLE('',#{frame},{:?})", axes[0]))
            } else {
                step.add(&format!("ELLIPSE('',#{frame},{:?},{:?})", axes[0], axes[1]))
            }
        }
        Profile::Spline => {
            let poles = SPLINE.map(|pole| step.point(&place(pole, u)));
            step.add(&format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
                Step::refs(&poles)
            ))
        }
        Profile::Line { .. } => {
            let (from, to) = (place(profile.at(0.0), u), place(profile.at(1.0), u));
            step.line(&from, &[0, 1, 2].map(|i| to[i] - from[i]))
        }
    };
    let ring = |step: &mut Step, frame: u64, radius: f64| {
        let item = if squash < 1.0 {
            format!("ELLIPSE('',#{frame},{radius:?},{:?})", squash * radius)
        } else {
            format!("CIRCLE('',#{frame},{radius:?})")
        };
        step.add(&item)
    };
    let wall = if let Some(Extruded { against, .. }) = turned.extruded {
        let normal = [0.0, 0.0, if against { -1.0 } else { 1.0 }];
        let frame = step.placement_along([0.0; 3], normal, [1.0, 0.0, 0.0]);
        let swept = ring(&mut step, frame, profile.at(0.0)[0]);
        let direction = step.direction(&[0.0, 0.0, 1.0]);
        let vector = step.add(&format!("VECTOR('',#{direction},1.)"));
        step.add(&format!(
            "SURFACE_OF_LINEAR_EXTRUSION('',#{swept},#{vector})"
        ))
    } else {
        let swept = curve(&mut step, 0.0);
        let origin = step.point(&[0.0, 0.0, -3.0]);
        let direction = step.direction(&[0.0, 0.0, sign]);
        let axis = step.add(&format!("AXIS1_PLACEMENT('',#{origin},#{direction})"));
        step.add(&format!("SURFACE_OF_REVOLUTION('',#{swept},#{axis})"))
    };

    // A pcurve from one parameter pair to another.
    let along_v = if matches!(profile, Profile::Conic { .. }) {
        unit
    } else {
        1.0
    };
    let along_u = match turned.extruded {
        Some(Extruded { against: true, .. }) => -unit,
        _ => unit,
    };
    let pcurve = |step: &mut Step, from: [f64; 2], to: [f64; 2]| {
        let scale = |[u, v]: [f64; 2]| [u * along_u, v * along_v];
        let (from, to) = (scale(from), scale(to));
        let along = [to[0] - from[0], to[1] - from[1]];
        let length = along[0].hypot(along[1]);
        let unit = along.map(|a| a / length);
        let at = |t: f64| [0, 1].map(|i| t.mul_add(along[i], from[i]));
        // A line does not start at its edge, nor a whole number of turns off.
        let item = match turned.form {
            Form::Absent => return None,
            Form::Line => step.line(&at(-100.3), &unit),
            Form::Trimmed => {
                let line = step.line(&at(-0.1), &unit);
                step.add(&format!(
                    "TRIMMED_CURVE('',#{line},(PARAMETER_VALUE({:?})),(PARAMETER_VALUE({:?})),.T.,.PARAMETER.)",
                    0.1 * length,
                    1.1 * length
                ))
            }
            Form::Spline | Form::LongSpline => {
                let more = if turned.form == Form::Spline || whole {
                    0.0
                } else {
                    0.05
                };
                let poles = [-more, 1.0 + more].map(|t| step.point(&at(t)));
                step.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,{length:?}),.UNSPECIFIED.)",
                    Step::refs(&poles)
                ))
            }
            Form::Tail => {
                let [u, v] = to;
                let poles = [from, to, [u + 0.4, v + 0.3]].map(|at| step.point(&at));
                let spline = step.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,{length:?},{:?}),.UNSPECIFIED.)",
                    Step::refs(&poles),
                    2.0 * length
                ));
                step.add(&format!(
                    "TRIMMED_CURVE('',#{spline},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({length:?})),.T.,.PARAMETER.)"
                ))
            }
        };
        Some(step.pcurve_of(wall, item))
    };

    let ends = profile.ends();
    let sides = if whole {
        vec![turned.from]
    } else {
        vec![turned.from, turned.to]
    };
    // Vertices and arcs, at the bottom and at the top.
    let corners = ends.map(|v| {
        let at = |&u: &f64| step.vertex(place(profile.at(v), u));
        sides.iter().map(at).collect::<Vec<_>>()
    });
    let arcs = [0, 1].map(|end| {
        let [across, z] = profile.at(ends[end]);
        // An ellipse has its own first axis; a circle's is at its start.
        let first = if squash < 1.0 {
            [1.0, 0.0, 0.0]
        } else {
            place([1.0, 0.0], turned.from)
        };
        let frame = step.placement_along([0.0, 0.0, z], [0.0, 0.0, sign], first);
        let circle = ring(&mut step, frame, across);
        let v = ends[end];
        let pcurves = pcurve(&mut step, [turned.from, v], [turned.to, v]);
        let corner = &corners[end];
        let ends = (corner[0], *corner.last().unwrap());
        step.edge(circle, ends, &Vec::from_iter(pcurves), true)
    });
    let rising = ends[1] > ends[0];
    let meridian = |step: &mut Step, side: usize, at: &[f64]| {
        let carrier = curve(step, at[0]);
        // Along the curve, whichever way the edge runs.
        let (first, last) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        let pcurves: Vec<_> = at
            .iter()
            .filter_map(|&u| pcurve(step, [u, first], [u, last]))
            .collect();
        step.edge(
            carrier,
            (corners[0][side], corners[1][side]),
            &pcurves,
            rising,
        )
    };
    let meridians = if whole {
        vec![meridian(&mut step, 0, &[turned.from, turned.to])]
    } else {
        vec![
            meridian(&mut step, 0, &[turned.from]),
            meridian(&mut step, 1, &[turned.to]),
        ]
    };
    let up = |edge: u64| (edge, true);
    let down = |edge: u64| (edge, false);
    // Counterclockwise seen from outside: bottom, up, top, down.
    let (first, last) = (meridians[0], *meridians.last().unwrap());
    let wall_uses = if turned.down {
        [down(arcs[0]), up(first), up(arcs[1]), down(last)]
    } else {
        [up(arcs[0]), up(last), down(arcs[1]), down(first)]
    };
    // Whether the surface's own normal, across `u` then `v`, points out.
    let same_sense = turned
        .extruded
        .map_or(rising != turned.down, |ring| !ring.against);
    let mut faces = vec![step.face(&wall_uses, wall, same_sense)];
    let (floor, roof) = (step.plane(0.0, -1.0), step.plane(HEIGHT, 1.0));
    if whole {
        faces.push(step.face(&[(arcs[0], turned.down)], floor, true));
        faces.push(step.face(&[(arcs[1], !turned.down)], roof, true));
        return step.file_in(&faces, turned.degrees);
    }
    // The side with the smaller angle about +z first.
    let (small, large) = if turned.down { (1, 0) } else { (0, 1) };
    let centers = [0.0, HEIGHT].map(|z| step.vertex([0.0, 0.0, z]));
    let spokes = [0, 1].map(|end| {
        [0, 1].map(|side| {
            let to = place(profile.at(ends[end]), sides[side]);
            let along = [to[0], to[1], 0.0];
            let line = step.line(&[0.0, 0.0, to[2]], &along);
            step.edge(line, (centers[end], corners[end][side]), &[], true)
        })
    });
    let line = step.line(&[0.0; 3], &[0.0, 0.0, 1.0]);
    let core = step.edge(line, (centers[0], centers[1]), &[], true);
    let bottom = [
        up(spokes[0][large]),
        (arcs[0], turned.down),
        down(spokes[0][small]),
    ];
    let top = [
        up(spokes[1][small]),
        (arcs[1], !turned.down),
        down(spokes[1][large]),
    ];
    faces.push(step.face(&bottom, floor, true));
    faces.push(step.face(&top, roof, true));
    for (side, out) in [(small, -1.0), (large, 1.0)] {
        let to = place([1.0, 0.0], sides[side]);
        let normal = [-out * to[1], out * to[0], 0.0];
        let frame = step.placement_along([0.0; 3], normal, [0.0, 0.0, 1.0]);
        let plane = step.add(&format!("PLANE('',#{frame})"));
        let (low, high) = (spokes[0][side], spokes[1][side]);
        let uses = if side == small {
            [up(low), up(meridians[side]), down(high), down(core)]
        } else {
            [down(low), up(core), up(high), down(meridians[side])]
        };
        faces.push(step.face(&uses, plane, true));
    }
    step.file_in(&faces, turned.degrees)
}

fn import(step: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let report = read_step_with_report(step, &mut topo).unwrap();
    assert_eq!(report.solids().len(), 1);
    assert!(
        report.diagnostics().is_empty(),
        "{:?}",
        report.diagnostics()
    );
    let solid = report.solids()[0];
    (topo, solid)
}

/// The volume: a wall that faces the wrong way takes its volume away instead
/// of adding it.
fn assert_volume(topo: &Topology, solid: SolidId, volume: f64) {
    let measured = solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (measured - volume).abs() <= 3e-3 * volume,
        "{measured} {volume}"
    );
}

fn assert_watertight(topo: &Topology, solid: SolidId) {
    let mesh = tessellate_solid(topo, solid, 0.02).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
}

/// Every pcurve of the wall runs from its use's start to its end and along
/// its edge in between. Returns how many there are.
fn assert_pcurves(topo: &Topology, solid: SolidId) -> usize {
    let mut found = 0;
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap();
        let surface = face.surface();
        if matches!(surface, FaceSurface::Plane { .. }) {
            continue;
        }
        for &boundary in face.boundary_loops() {
            for &id in topo.face_loop(boundary).unwrap().coedges() {
                let coedge = topo.coedge(id).unwrap();
                let Some(pcurve) = coedge.pcurve() else {
                    continue;
                };
                found += 1;
                let edge = topo.edge(coedge.edge()).unwrap();
                let vertices = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap());
                let (first, last) = (vertices[0].point(), vertices[1].point());
                let (from, to) = edge.strict_domain().unwrap();
                let on_edge: Vec<Point3> = (0..=400)
                    .map(|i| {
                        let t = (to - from).mul_add(f64::from(i) / 400.0, from);
                        edge.curve().evaluate_with_endpoints(t, first, last)
                    })
                    .collect();
                let at = |share: f64| {
                    let t = (pcurve.t_end() - pcurve.t_start()).mul_add(share, pcurve.t_start());
                    let uv = pcurve.evaluate(t);
                    surface.evaluate(uv.x(), uv.y()).unwrap()
                };
                let ends = if coedge.is_forward() { [0, 1] } else { [1, 0] };
                for (share, end) in [0.0, 1.0].into_iter().zip(ends) {
                    let gap = (at(share) - vertices[end].point()).length();
                    assert!(gap <= vertices[end].tolerance(), "{gap:e}");
                }
                for share in [0.1, 0.25, 0.5, 0.8] {
                    let point = at(share);
                    let gap = on_edge
                        .iter()
                        .map(|on| (*on - point).length())
                        .fold(f64::INFINITY, f64::min);
                    assert!(gap <= 0.04, "{share}: {gap}");
                }
            }
        }
    }
    found
}

fn volume(turned: &Turned) -> f64 {
    let squash = turned.extruded.map_or(1.0, |ring| ring.squash);
    (turned.to - turned.from) * squash * turned.profile.volume_per_radian()
}

/// Imports, writes and reopens `turned`, and with a pcurve also after a move.
fn assert_round_trip(turned: Turned) {
    println!("{turned:?}");
    let volume = volume(&turned);
    let uses = if turned.form == Form::Absent { 0 } else { 4 };
    let (mut topo, solid) = import(&turned_solid(turned));
    assert_eq!(assert_pcurves(&topo, solid), uses);
    assert_volume(&topo, solid, volume);
    assert_watertight(&topo, solid);
    let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
    assert_eq!(assert_pcurves(&again, reread), uses);
    assert_volume(&again, reread, volume);
    if turned.form == Form::Absent {
        return;
    }
    let moved = Mat4::translation(3.0, -4.0, 5.0) * Mat4::rotation_x(0.7);
    transform_solid(&mut topo, solid, &moved).unwrap();
    let (again, reread) = import(&write_step(&topo, &[solid]).unwrap());
    assert_eq!(assert_pcurves(&again, reread), uses);
    assert_volume(&again, reread, volume);
}

const FORMS: [Form; 5] = [
    Form::Line,
    Form::Trimmed,
    Form::Spline,
    Form::LongSpline,
    Form::Tail,
];

/// Every profile, both ways round where it has a way, over parts of a turn
/// that start or end at the seam, on it from either side, and whole turns.
#[test]
fn pcurves_on_a_revolved_wall_are_read_in_its_own_parameters() {
    let profiles = [
        // A torus that crosses itself, and an ordinary one.
        Profile::circle(0.5, 1.5, 0.7, false),
        Profile::circle(0.5, 1.5, 0.7, true),
        Profile::circle(3.0, 1.2, -2.0, false),
        Profile::circle(3.0, 1.2, 2.5, true),
        // The inner sheet of one that crosses itself.
        Profile::circle(-0.6, 1.5, 0.3, false),
        Profile::circle(-0.6, 1.5, 0.3, true),
        Profile::Spline,
    ];
    let parts = [
        (0.0, 1.6),
        (-1.6, 0.0),
        (TAU - 1.6, TAU),
        (0.3, 2.9),
        (0.0, TAU),
        (-TAU, 0.0),
    ];
    for (i, profile) in profiles.into_iter().enumerate() {
        for (j, (from, to)) in parts.into_iter().enumerate() {
            assert_round_trip(Turned {
                profile,
                from,
                to,
                down: (i + j) % 2 == 1,
                degrees: (i + j) % 3 == 1,
                form: FORMS[(i + j) % 5],
                extruded: None,
            });
        }
    }
    // A torus has no seam in the way.
    for (k, (from, to)) in [(5.35, 7.2), (-0.4, 0.4), (-9.0, -7.0)]
        .into_iter()
        .enumerate()
    {
        assert_round_trip(Turned {
            profile: profiles[k],
            from,
            to,
            down: k == 1,
            degrees: false,
            form: FORMS[k],
            extruded: None,
        });
    }
}

/// An extruded ellipse stays a B-spline too, whose `u` is its angle.
#[test]
fn pcurves_on_an_extruded_ellipse_are_read_in_its_own_angle() {
    let profile = Profile::Line {
        bottom: 1.4,
        top: 1.4,
        backwards: false,
        before: 0.0,
    };
    let parts = [
        (0.3, 2.9),
        (-1.6, 0.0),
        (TAU, TAU + 1.6),
        (0.0, TAU),
        (-2.1, -0.4),
    ];
    for (i, (from, to)) in parts.into_iter().enumerate() {
        assert_round_trip(Turned {
            profile,
            from,
            to,
            down: false,
            degrees: i > 1,
            form: FORMS[i],
            extruded: Some(Extruded {
                against: i % 2 == 0,
                squash: 0.6,
            }),
        });
    }
}

/// The side a swept wall faces does not depend on which way its profile was
/// drawn, or its axis points, with no pcurve to tell.
#[test]
fn a_swept_wall_faces_the_way_the_file_says() {
    let line = |bottom, top, backwards| Profile::Line {
        bottom,
        top,
        backwards,
        before: 0.0,
    };
    for backwards in [false, true] {
        let profiles = [
            Profile::circle(0.5, 1.5, 0.7, backwards),
            Profile::circle(3.0, 1.2, -2.0, backwards),
            // The inner sheet of a torus that crosses itself.
            Profile::circle(-0.6, 1.5, 0.3, backwards),
            line(1.0, 1.0, backwards),
            line(1.0, 1.6, backwards),
            line(1.6, 1.0, backwards),
            // Drawn from beyond the cone's tip.
            Profile::Line {
                bottom: 1.0,
                top: 1.6,
                backwards,
                before: 5.0,
            },
        ];
        for profile in profiles {
            for down in [false, true] {
                for to in [FRAC_PI_2, TAU] {
                    assert_round_trip(Turned {
                        profile,
                        from: 0.0,
                        to,
                        down,
                        degrees: false,
                        form: Form::Absent,
                        extruded: None,
                    });
                }
            }
        }
        for to in [FRAC_PI_2, TAU] {
            assert_round_trip(Turned {
                profile: line(1.0, 1.0, false),
                from: 0.0,
                to,
                down: false,
                degrees: false,
                form: Form::Absent,
                extruded: Some(Extruded {
                    against: backwards,
                    squash: 1.0,
                }),
            });
        }
    }
}

/// `step` with its swept curve wrapped in a trim against that curve's
/// direction, which turns the wall's normal, and the wall's sense turned with
/// it: the same solid.
fn against_its_profile(step: &str) -> String {
    let line = |start: &str| {
        let has = |line: &&str| line.contains(start);
        let line = step.lines().find(has).unwrap();
        (line, line[1..].split('=').next().unwrap().trim())
    };
    let (sweep, wall) = line("SURFACE_OF_");
    let swept = sweep.split('#').nth(2).unwrap().split(',').next().unwrap();
    let wrapped = sweep.replacen(&format!("('',#{swept},"), "('',#9001,", 1);
    let trim = format!(
        "#9001=TRIMMED_CURVE('',#{swept},(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(0.)),.F.,.PARAMETER.);"
    );
    let face = |sense: &str| format!("#{wall},.{sense}.)");
    let faces = ["T", "F"].map(|sense| step.matches(&face(sense)).count());
    assert_eq!(faces[0] + faces[1], 1);
    let [from, to] = if faces[0] == 1 {
        ["T", "F"]
    } else {
        ["F", "T"]
    };
    step.replace(sweep, &format!("{trim}\n{wrapped}"))
        .replace(&face(from), &face(to))
}

/// A trim may run against its curve. The surface swept from it then faces the
/// other way, also where it is kept as an exact B-spline.
#[test]
fn a_wall_swept_from_a_reversed_trim_faces_the_way_the_file_says() {
    let line = |bottom, top| Profile::Line {
        bottom,
        top,
        backwards: false,
        before: 0.0,
    };
    let ellipse = Some(Extruded {
        against: false,
        squash: 0.6,
    });
    for (profile, extruded) in [
        // Both sheets of a torus that crosses itself.
        (Profile::circle(0.5, 1.5, 0.7, false), None),
        (Profile::circle(-0.6, 1.5, 0.3, false), None),
        (Profile::circle(-0.6, 1.5, 0.3, true), None),
        (line(1.0, 1.6), None),
        (Profile::Spline, None),
        (line(1.4, 1.4), ellipse),
    ] {
        let turned = Turned {
            profile,
            from: 0.0,
            to: 1.6,
            down: false,
            degrees: false,
            form: Form::Absent,
            extruded,
        };
        println!("{turned:?}");
        let (topo, solid) = import(&against_its_profile(&turned_solid(turned)));
        assert_volume(&topo, solid, volume(&turned));
        assert_watertight(&topo, solid);
    }
}

/// The exact surface that stands in for the inner sheet of a torus costs the
/// import's geometry budget no more than the torus does.
#[test]
fn the_inner_sheet_of_a_torus_costs_no_more_geometry() {
    let [outer, inner] = [0.5, -0.6].map(|across| {
        geometry_items(&turned_solid(Turned {
            profile: Profile::circle(across, 1.5, 0.3, false),
            from: 0.0,
            to: TAU,
            down: false,
            degrees: false,
            form: Form::Absent,
            extruded: None,
        }))
    });
    assert_eq!(outer, inner);
}

/// What the reader says to `turned` with `from` replaced by `to` in its text.
fn refusal(turned: Turned, from: &str, to: &str) -> String {
    let step = turned_solid(turned);
    assert!(step.contains(from), "{from}");
    let step = step.replace(from, to);
    read_step_with_report(&step, &mut Topology::new())
        .unwrap_err()
        .to_string()
}

/// A pcurve end off its vertex is still refused in the new parameters. So is
/// one across a B-spline wall, which has no exact counterpart there, and any
/// on a wall whose surface closes both ways.
#[test]
fn a_revolved_wall_still_refuses_a_pcurve_off_its_edge() {
    let turned = |profile, form| Turned {
        profile,
        from: 0.0,
        to: 1.6,
        down: false,
        degrees: false,
        form,
        extruded: None,
    };
    let circle = Profile::circle(0.5, 1.5, 0.7, false);
    for profile in [circle, Profile::Spline] {
        // 1e-6 rad on a radius of 1 and more.
        let off = refusal(turned(profile, Form::Spline), "(1.6,", "(1.600001,");
        assert!(off.contains("misses its endpoint"), "{off}");
    }
    let across = refusal(
        turned(Profile::Spline, Form::Spline),
        "(1.6,1.0)",
        "(1.5,1.0)",
    );
    assert!(across.contains("across the parameter lines"), "{across}");
    let ellipse = Profile::Conic {
        across: 2.0,
        up: 0.4,
        axes: [1.6, 0.9],
        start: 3.5,
        backwards: false,
    };
    let closed = refusal(turned(ellipse, Form::Line), "(", "(");
    assert!(closed.contains("on a closed curve revolved"), "{closed}");
}
