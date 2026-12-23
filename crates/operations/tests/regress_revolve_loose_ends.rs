//! Revolved profiles whose sides end beside their corners, and whose corners
//! lie beside their plane and their axis, within what they state.
//!
//! An arc that ended 8e-5 past the axis was swept as a patch that closes at
//! the corner there while the solid kept the circle as the patch's edge,
//! 2.7e-4 off it for an edge that states 1e-7. A corner 4e-8 off the plane of
//! the others tilted the plane read from the corners off the axis, and the
//! profile was refused. One as far off the axis swept its flat side as a
//! freeform disc that measured a fourteenth of the body short.
//!
//! Closing such an arc at the axis moved its other end too, 3.2e-4 off the
//! arc as drawn, and a side stored backward left both caps 1.8e-7 off the
//! boundary, which had been held to a plane through another corner.
//!
//! The rim two arcs share then followed the one of them, 1.6e-3 off the other
//! for an edge that states 1e-3, and a full turn was refused for the corner
//! its wire began with, as every other was held to a plane through that one.
//!
//! Oracle: `θ/2 ∮ ρ² dz` on the sides as drawn, corner to corner, by fine
//! chords, and the distance of every edge of the body from the faces it
//! bounds, on their own equations.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::measure::mass_properties;
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve_with_options};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::edge_to_face_map;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const BOTH: [f64; 2] = [FRAC_PI_2, TAU];

/// An edge's curve and its trim.
type Side = (EdgeCurve, Option<(f64, f64)>);

/// A profile whose second and third sides may be curves, the others straight.
struct Profile {
    corners: Vec<Point3>,
    right: Side,
    top: Side,
    corner_tolerance: f64,
    edge_tolerance: Option<f64>,
    on_spline: bool,
    axis_corners: AxisCorners,
    /// The sides stored from their far corner, by bit.
    backward: u32,
    /// Whether the wire runs the other way round, over the same edges.
    unwound: bool,
    /// The side the wire begins with, of those it lists.
    first: usize,
}

const STRAIGHT: Side = (EdgeCurve::Line, None);

/// The curve stored from its other end.
fn reversed((curve, trim): &Side) -> Side {
    match curve {
        EdgeCurve::Circle(c) => {
            let (axis, v) = (-c.normal(), -c.v_axis());
            let turned = Circle3D::with_axes(c.center(), axis, c.radius(), c.u_axis(), v);
            let trim = trim.map(|(a, b)| (-b, -a));
            (EdgeCurve::Circle(turned.unwrap()), trim)
        }
        EdgeCurve::Ellipse(c) => {
            let (axis, v) = (-c.normal(), -c.v_axis());
            let (long, short) = (c.semi_major(), c.semi_minor());
            let turned = Ellipse3D::with_axes(c.center(), axis, long, short, c.u_axis(), v);
            let trim = trim.map(|(a, b)| (-b, -a));
            (EdgeCurve::Ellipse(turned.unwrap()), trim)
        }
        EdgeCurve::NurbsCurve(c) => (EdgeCurve::NurbsCurve(c.reversed()), *trim),
        other => (other.clone(), *trim),
    }
}

impl Profile {
    fn turned(&self, sweep: f64) -> (Topology, Result<SolidId, OperationsError>) {
        let mut topo = Topology::new();
        let corners: Vec<_> = self
            .corners
            .iter()
            .map(|&p| topo.add_vertex(Vertex::new(p, self.corner_tolerance)))
            .collect();
        let mut uses = Vec::new();
        for i in 0..corners.len() {
            let (mut from, mut to) = (corners[i], corners[(i + 1) % corners.len()]);
            let mut side = match i {
                1 => self.right.clone(),
                2 => self.top.clone(),
                _ => STRAIGHT,
            };
            let backward = self.backward >> i & 1 == 1;
            if backward {
                (from, to, side) = (to, from, reversed(&side));
            }
            let mut edge = Edge::with_tolerance(from, to, side.0, self.edge_tolerance);
            edge.set_trim(side.1);
            uses.push(OrientedEdge::new(topo.add_edge(edge), !backward));
        }
        if self.unwound {
            uses.reverse();
            for use_ in &mut uses {
                *use_ = OrientedEdge::new(use_.edge(), !use_.is_forward());
            }
        }
        uses.rotate_left(self.first);
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let surface = if self.on_spline {
            let at = |x: f64, z: f64| Point3::new(x, 0.0, z);
            let poles = vec![
                vec![at(-200.0, -200.0), at(-200.0, 200.0)],
                vec![at(200.0, -200.0), at(200.0, 200.0)],
            ];
            let knots = vec![0.0, 0.0, 1.0, 1.0];
            FaceSurface::Nurbs(
                NurbsSurface::new(1, 1, knots.clone(), knots, poles, vec![vec![1.0; 2]; 2])
                    .unwrap(),
            )
        } else {
            FaceSurface::Plane {
                normal: Vec3::new(0.0, -1.0, 0.0),
                d: 0.0,
            }
        };
        let face = topo.add_face(Face::new(wire, vec![], surface));
        let origin = Point3::new(0.0, 0.0, 0.0);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let options = RevolveOptions::new().with_axis_corners(self.axis_corners);
        let body = revolve_with_options(&mut topo, face, origin, axis, sweep, options);
        (topo, body)
    }

    /// `θ/2 ∮ ρ² dz`, curved sides by chords from corner to corner.
    fn volume(&self, sweep: f64) -> f64 {
        const STEPS: u32 = 20_000;
        let mut outline = Vec::new();
        for (i, &from) in self.corners.iter().enumerate() {
            outline.push(from);
            let to = self.corners[(i + 1) % self.corners.len()];
            let side = match i {
                1 => &self.right,
                2 => &self.top,
                _ => continue,
            };
            if let Some((low, high)) = side.1 {
                outline.extend((1..STEPS).map(|i| {
                    let t = (high - low).mul_add(f64::from(i) / f64::from(STEPS), low);
                    side.0.evaluate_with_endpoints(t, from, to)
                }));
            }
        }
        let ends = outline.iter().zip(outline.iter().cycle().skip(1));
        let moment: f64 = ends
            .map(|(p, q)| (p.x() * q.z() - q.x() * p.z()) * (p.x() + q.x()) / 6.0)
            .sum();
        moment.abs() * sweep
    }
}

/// How far `p` is from a face's carrier, on its own equation.
fn off(surface: &FaceSurface, p: Point3) -> f64 {
    let radial = |origin: Point3, axis: Vec3| {
        let along = (p - origin).dot(axis);
        ((p - origin - axis * along).length(), along)
    };
    match surface {
        FaceSurface::Plane { normal, d } => (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs(),
        FaceSurface::Cylinder(c) => (radial(c.origin(), c.axis()).0 - c.radius()).abs(),
        FaceSurface::Cone(c) => {
            let (across, along) = radial(c.apex(), c.axis());
            let (sin, cos) = c.half_angle().sin_cos();
            across.mul_add(sin, -(along * cos)).abs()
        }
        FaceSurface::Sphere(s) => ((p - s.center()).length() - s.radius()).abs(),
        FaceSurface::Torus(t) => {
            let (across, along) = radial(t.center(), t.z_axis());
            // Either side of the axis, as the tube may reach past it.
            let to = |x: f64| ((x - t.major_radius()).hypot(along) - t.minor_radius()).abs();
            to(across).min(to(-across))
        }
        FaceSurface::Nurbs(patch) => off_patch(patch, p),
    }
}

/// The distance from `p` to a patch, by a grid and halving steps from it.
fn off_patch(patch: &NurbsSurface, p: Point3) -> f64 {
    const GRID: u32 = 8;
    let ((a, b), (c, d)) = (patch.domain_u(), patch.domain_v());
    let at = |u: f64, v: f64| (patch.evaluate(u, v) - p).length();
    let grid = (0..=GRID).flat_map(|i| (0..=GRID).map(move |j| (i, j)));
    let (mut best, mut u, mut v) = grid
        .map(|(i, j)| {
            let u = (b - a).mul_add(f64::from(i) / f64::from(GRID), a);
            let v = (d - c).mul_add(f64::from(j) / f64::from(GRID), c);
            (at(u, v), u, v)
        })
        .min_by(|p, q| p.0.total_cmp(&q.0))
        .unwrap();
    let mut step = 1.0 / f64::from(GRID);
    let mut halvings = 40;
    while halvings > 0 {
        let mut moved = false;
        for (i, j) in [
            (1, 0),
            (-1, 0),
            (0, 1),
            (0, -1),
            (1, 1),
            (1, -1),
            (-1, 1),
            (-1, -1),
        ] {
            let to = (
                (f64::from(i) * step).mul_add(b - a, u).clamp(a, b),
                (f64::from(j) * step).mul_add(d - c, v).clamp(c, d),
            );
            let far = at(to.0, to.1);
            if far < best {
                (best, u, v, moved) = (far, to.0, to.1, true);
            }
        }
        if !moved {
            step /= 2.0;
            halvings -= 1;
        }
    }
    best
}

/// Holds every edge of a body to the faces it bounds, by its own tolerance or
/// else its ends', and never less than the kernel's.
fn holds_edges(label: &str, topo: &Topology, body: SolidId) {
    for (index, faces) in edge_to_face_map(topo, body).unwrap() {
        let edge = topo.edge(topo.edge_id_from_index(index).unwrap()).unwrap();
        let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap());
        let stated = edge
            .tolerance()
            .unwrap_or_else(|| ends[0].tolerance().max(ends[1].tolerance()))
            .max(1e-7);
        let (a, b) = edge.strict_domain().unwrap();
        for i in 0..=8 {
            let t = (b - a).mul_add(f64::from(i) / 8.0, a);
            let p = edge
                .curve()
                .evaluate_with_endpoints(t, ends[0].point(), ends[1].point());
            for &face in &faces {
                let surface = topo.face(face).unwrap().surface();
                let far = off(surface, p);
                assert!(
                    far <= stated + 1e-9,
                    "{label}: a {} {far:e} off its {}, stated {stated:e}",
                    edge.curve().type_tag(),
                    surface.type_tag()
                );
            }
        }
    }
}

/// Holds turns of a profile to `volume(sweep)` and to its own edges.
fn holds(label: &str, profile: &Profile, sweeps: &[f64], within: f64) {
    for &sweep in sweeps {
        let label = format!("{label}, turned {sweep:.2}");
        let (topo, body) = profile.turned(sweep);
        let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
        let report = validate_solid(&topo, body).unwrap();
        assert!(report.is_valid(), "{label}: {:?}", report.issues);
        let (mass, drawn) = (
            mass_properties(&topo, body).unwrap().mass,
            profile.volume(sweep),
        );
        assert!(
            (mass / drawn - 1.0).abs() < within,
            "{label}: {mass}, drawn {drawn}"
        );
        holds_edges(&label, &topo, body);
    }
}

fn at(x: f64, z: f64) -> Point3 {
    Point3::new(x, 0.0, z)
}

fn bezier(poles: Vec<Point3>) -> Side {
    let p = poles.len() - 1;
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let curve = NurbsCurve::new(p, knots, poles, vec![1.0; p + 1]).unwrap();
    (EdgeCurve::NurbsCurve(curve), Some((0.0, 1.0)))
}

/// An arc about (2, 5) of radius 4 that ends `past` the axis or short of it,
/// its corner on the axis where the circle crosses it or beside that.
#[test]
fn an_arc_that_ends_beside_the_axis_lies_on_its_faces() {
    let frame = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let circle = Circle3D::with_axes(
        at(2.0, 5.0),
        Vec3::new(0.0, -1.0, 0.0),
        4.0,
        frame.0,
        frame.1,
    );
    let circle = circle.unwrap();
    // The first corner is 4.5e-4 from the arc's end, as one was found.
    let crossing = 5.0 + 12_f64.sqrt();
    for (past, corner) in [
        (8e-5, 8.464_555_426),
        (8e-5, crossing),
        (2e-6, crossing),
        (-2e-6, crossing),
        (-8e-5, crossing),
        (-4e-4, crossing),
    ] {
        for edge_tolerance in [None, Some(1e-7)] {
            let end = f64::acos((-past - 2.0) / 4.0);
            let profile = Profile {
                corners: vec![at(0.0, 0.0), at(6.0, 0.0), at(6.0, 5.0), at(0.0, corner)],
                right: STRAIGHT,
                top: (EdgeCurve::Circle(circle.clone()), Some((0.0, end))),
                corner_tolerance: 1e-3,
                edge_tolerance,
                on_spline: false,
                axis_corners: AxisCorners::PerRing,
                backward: 0,
                unwound: false,
                first: 0,
            };
            holds(
                &format!("{past:e} past {corner}, {edge_tolerance:?}"),
                &profile,
                &BOTH,
                1e-5,
            );
        }
    }
}

/// A corner a hair off the plane that holds the others and the axis.
#[test]
fn a_corner_beside_the_plane_keeps_the_axis_in_it() {
    for off in [4e-8, -4e-8, 9e-9] {
        for on_spline in [false, true] {
            for (first, last) in [(0.0, off), (off, 0.0), (-off, off)] {
                let on = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
                let to = on(0.0, last, 6.0);
                let profile = Profile {
                    corners: vec![on(0.0, first, 0.0), at(6.0, 0.0), at(6.0, 5.0), to],
                    right: STRAIGHT,
                    top: bezier(vec![at(6.0, 5.0), at(5.0, 10.0), at(3.0, 10.0), to]),
                    corner_tolerance: 1e-7,
                    edge_tolerance: None,
                    on_spline,
                    axis_corners: AxisCorners::PerRing,
                    backward: 0,
                    unwound: false,
                    first: 0,
                };
                assert!((profile.volume(TAU) - 894.276_789).abs() < 1e-3);
                holds(
                    &format!("{first:e} {last:e} {on_spline}"),
                    &profile,
                    &BOTH,
                    1e-7,
                );
            }
        }
    }
}

/// An arc that ends beside its corner on the axis, and beside its other one.
/// Only the end on the axis moves, and only near it: the edges of both caps
/// are the arc as drawn, whichever end is the one on the axis.
#[test]
fn an_arc_closed_at_the_axis_is_the_drawn_arc_elsewhere() {
    let center = at(2.0, 5.0);
    let circle = Circle3D::with_axes(
        center,
        Vec3::new(0.0, -1.0, 0.0),
        4.0,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let circle = circle.unwrap();
    let trim = (0.8_f64, 2.094_372_008_536_384);
    for past in [8e-4, -8e-4, 0.0] {
        let far = circle.evaluate(trim.0) + Vec3::new(past, 0.0, 0.0);
        let pole = at(0.0, 8.464_101_615);
        for arrangement in 0..32_u32 {
            let profile = Profile {
                corners: vec![at(0.0, 0.0), at(far.x(), 0.0), far, pole],
                right: STRAIGHT,
                top: (EdgeCurve::Circle(circle.clone()), Some(trim)),
                corner_tolerance: 1e-3,
                edge_tolerance: Some(1e-7),
                on_spline: false,
                axis_corners: AxisCorners::PerRing,
                backward: arrangement & 15,
                unwound: arrangement > 15,
                first: 0,
            };
            let label = format!("{past:e}, sides stored {arrangement:05b}");
            let (topo, body) = profile.turned(FRAC_PI_2);
            let body = body.unwrap_or_else(|e| panic!("{label}: {e}"));
            assert!(validate_solid(&topo, body).unwrap().is_valid(), "{label}");
            let mass = mass_properties(&topo, body).unwrap().mass;
            let drawn = profile.volume(FRAC_PI_2);
            // A ring as wide as the end is loose is left between rim and corner.
            assert!((mass / drawn - 1.0).abs() < 2e-4, "{label}: {mass} {drawn}");
            if arrangement % 31 == 0 {
                holds_edges(&label, &topo, body);
            }
            let mut arcs = 0;
            for index in edge_to_face_map(&topo, body).unwrap().into_keys() {
                let edge = topo.edge(topo.edge_id_from_index(index).unwrap()).unwrap();
                let [a, b] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
                // From the corner on the axis to the other, in either cap.
                let is =
                    |p: Point3, r: f64, z: f64| (p.x().hypot(p.y()) - r).hypot(p.z() - z) < 2e-3;
                let joins = |a, b| is(a, 0.0, pole.z()) && is(b, far.x(), far.z());
                if !joins(a, b) && !joins(b, a) {
                    continue;
                }
                arcs += 1;
                let (low, high) = edge.strict_domain().unwrap();
                for i in 0..=200 {
                    let t = (high - low).mul_add(f64::from(i) / 200.0, low);
                    let p = edge.curve().evaluate_with_endpoints(t, a, b);
                    let r = p.x().hypot(p.y());
                    let off = ((r - 2.0).hypot(p.z() - 5.0) - 4.0).abs();
                    assert!(r < 2e-3 || off < 1e-9, "{label}: {off:e} off at {r}");
                }
            }
            assert_eq!(arcs, 2, "{label}");
        }
    }
}

/// A triangle whose corners step across the plane through the axis by less
/// than the tolerance each and by more in all. Its caps hold its boundary
/// whichever way its sides are stored and its wire runs.
#[test]
fn a_side_stored_backward_keeps_the_caps_on_their_boundary() {
    let d = 8.940_696_716e-8;
    for d in [d, -d, 4e-8] {
        for first in 0..3 {
            for arrangement in 0..16_u32 {
                let on = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
                let mut corners = vec![on(3.0, -d, 0.0), on(8.0, 0.0, 4.0), on(3.0, d, 8.0)];
                corners.rotate_left(first);
                let profile = Profile {
                    corners,
                    right: STRAIGHT,
                    top: STRAIGHT,
                    corner_tolerance: 1e-7,
                    edge_tolerance: Some(1e-7),
                    on_spline: true,
                    axis_corners: AxisCorners::PerRing,
                    backward: arrangement & 7,
                    unwound: arrangement > 7,
                    first: 0,
                };
                // Pappus: a triangle of area 20 about 14/3 from the axis.
                let volume = 20.0 * 14.0 / 3.0;
                assert!((profile.volume(1.0) - volume).abs() < 1e-9);
                holds(
                    &format!("{d:e} from corner {first}, sides stored {arrangement:04b}"),
                    &profile,
                    &[FRAC_PI_2],
                    1e-9,
                );
            }
        }
    }
}

/// Two arcs about (−2, 0) that share the corner (6, 0), one of radius 8.0008
/// and one of 7.9992, both a hair short of the axis: the circle the corner
/// sweeps is within what it states of both.
#[test]
fn a_rim_is_as_near_both_arcs_beside_it_as_it_states() {
    let top = 60.0_f64.sqrt();
    let corners = vec![at(0.0, top), at(0.0, -top), at(6.0, 0.0)];
    let ring = |center: Point3, radius: f64| {
        let (u, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        EdgeCurve::Circle(Circle3D::with_axes(center, u.cross(v), radius, u, v).unwrap())
    };
    let ends = |radius: f64| (2.0 / radius).acos() - 1e-5;
    for off in [8e-4, -8e-4, 1e-5] {
        let (over, under) = (8.0 + off, 8.0 - off);
        for arrangement in 0..12_u32 {
            let profile = Profile {
                corners: corners.clone(),
                right: (ring(at(-2.0, 0.0), under), Some((-ends(under), 0.0))),
                top: (ring(at(-2.0, 0.0), over), Some((0.0, ends(over)))),
                corner_tolerance: 1e-3,
                edge_tolerance: Some(1e-3),
                on_spline: arrangement % 2 == 1,
                axis_corners: AxisCorners::PerRing,
                backward: arrangement * 5 % 8,
                unwound: arrangement > 5,
                first: arrangement as usize % 3,
            };
            // A thousandth all along a boundary 8 from the axis at most.
            holds(
                &format!("{off:e} off, {arrangement}"),
                &profile,
                &BOTH,
                1e-3,
            );
        }
    }
}

/// Arcs that end on the axis and run 7e-4 past the straight spline they meet at
/// a corner that states 1e-3: the two meet there, and do not cross. One that
/// ends farther from the corner than it states is refused, on either side.
#[test]
fn an_arc_that_ends_past_its_neighbour_meets_it() {
    let circle = Circle3D::with_axes(
        at(-2.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        8.0,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let circle = circle.unwrap();
    let far = 0.4_f64;
    // Inside the circle, so that the arc passes it and then the spline.
    let inward = at(-2.0, 0.0) - circle.evaluate(far);
    let corner = circle.evaluate(far) + inward * (5e-4 / 8.0);
    let pole = at(0.0, 60.0_f64.sqrt());
    for (past, meets) in [
        (7e-4, true),
        (-7e-4, true),
        (2e-4, true),
        (2e-3, false),
        (-2e-3, false),
        (0.05, false),
        (0.6, false),
    ] {
        for arrangement in 0..32_u32 {
            let profile = Profile {
                corners: vec![at(0.0, 0.0), at(9.0, 3.0), corner, pole],
                right: bezier(vec![at(9.0, 3.0), corner]),
                top: (
                    EdgeCurve::Circle(circle.clone()),
                    Some((far - past / 8.0, 0.25_f64.acos() - 1e-5)),
                ),
                corner_tolerance: 1e-3,
                edge_tolerance: Some(1e-3),
                on_spline: arrangement % 2 == 1,
                axis_corners: AxisCorners::PerRing,
                backward: arrangement & 15,
                unwound: arrangement > 15,
                first: arrangement as usize % 4,
            };
            let label = format!("{past:e} past, {arrangement:05b}");
            let sweep = BOTH[arrangement as usize % 2];
            if meets {
                holds(&label, &profile, &[sweep], 1e-3);
            } else {
                assert!(profile.turned(sweep).1.is_err(), "{label}");
            }
        }
    }
}

/// Corners 8e-8 to either side of the plane through the axis, as far apart as
/// no plane through one of them allows: the profile is flat to the tolerance
/// about the plane between, whichever corner its wire begins with.
#[test]
fn no_corner_decides_the_plane_alone() {
    let d = 8e-8;
    let on = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let corners = vec![
        on(1.0, -d, 0.0),
        on(7.0, 0.0, 0.0),
        on(6.0, -d, 5.0),
        on(1.0, d, 5.0),
    ];
    let (u, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let oval = Ellipse3D::with_axes(at(3.5, 5.0), u.cross(v), 2.5, 0.5, u, v).unwrap();
    for (first, on_spline) in [0, 1, 2, 3]
        .into_iter()
        .flat_map(|i| [(i, true), (i, false)])
    {
        for arrangement in 0..32_u32 {
            let profile = Profile {
                corners: corners.clone(),
                right: STRAIGHT,
                top: (EdgeCurve::Ellipse(oval.clone()), Some((0.0, PI))),
                corner_tolerance: 1e-7,
                edge_tolerance: Some(1e-7),
                on_spline,
                axis_corners: AxisCorners::PerRing,
                backward: arrangement & 15,
                unwound: arrangement > 15,
                first,
            };
            let label = format!("from side {first}, stored {arrangement:05b}, {on_spline}");
            let sweep = BOTH[arrangement as usize % 2];
            holds(&label, &profile, &[sweep], 1e-7);
        }
    }
}

/// `SplitMix64`.
struct Draws(u64);

impl Draws {
    #[allow(clippy::cast_precision_loss)]
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn pick<T: Copy>(&mut self, from: &[T]) -> T {
        #[allow(clippy::cast_precision_loss)]
        let at = self.unit() * from.len() as f64;
        from[at as usize]
    }

    /// Either sign of a size between `low` and `high`, or half the time none.
    fn hair(&mut self, low: f64, high: f64) -> f64 {
        let size = low * (high / low).powf(self.unit());
        size * self.pick(&[0.0, 0.0, 1.0, -1.0])
    }
}

/// Straight splines, cubics, arcs, half ellipses and domes from (6, 5) to the axis or
/// to a corner clear of it, each end moved by anything from 1e-9 to what its
/// corner states, and each corner a hair off the plane.
#[test]
fn sides_that_end_anywhere_within_their_corners_lie_on_their_faces() {
    let mut draws = Draws(2931);
    let mut domes = 0;
    for case in 0..40_u32 {
        let kind = ["straight", "cubic", "arc", "ellipse", "dome"][case as usize % 5];
        let tolerance = draws.pick(&[1e-7, 1e-5, 1e-3]);
        let inner = draws.pick(&[0.0, 0.0, 2.0]);
        let mut corners = [at(inner, 0.0), at(6.0, 0.0), at(6.0, 5.0), at(inner, 6.0)];
        for corner in &mut corners {
            *corner = *corner + Vec3::new(0.0, draws.hair(1e-9, 4e-8), 0.0);
        }
        let mut stored = |p: Point3| {
            let (size, turn) = (draws.hair(1e-9, 0.9 * tolerance), TAU * draws.unit());
            p + Vec3::new(size * turn.cos(), 0.0, size * turn.sin())
        };
        let (from, to) = (stored(corners[2]), stored(corners[3]));
        let along = (to - from).normalize().unwrap();
        let half = (to - from).length() / 2.0;
        let middle = from + (to - from) * 0.5;
        // Square to the side in the plane, up and away from the profile.
        let up = Vec3::new(0.0, 1.0, 0.0).cross(along).normalize().unwrap();
        let up = if up.z() < 0.0 { -up } else { up };
        let side = -along;
        let top = match kind {
            "straight" => bezier(vec![from, to]),
            "cubic" => {
                let pole = |share: f64| from + (to - from) * share + up * 1.5;
                bezier(vec![from, pole(0.3), pole(0.7), to])
            }
            "arc" => {
                let rise = draws.pick(&[0.5, 1.5]);
                let radius = (half * half + rise * rise) / (2.0 * rise);
                let center = middle - up * (radius - rise);
                let angle = (half / radius).asin();
                let circle = Circle3D::with_axes(center, side.cross(up), radius, side, up);
                let trim = (FRAC_PI_2 - angle, FRAC_PI_2 + angle);
                (EdgeCurve::Circle(circle.unwrap()), Some(trim))
            }
            // About the point of the axis both ends are as far from.
            "dome" => {
                let (r, z) = (to.x(), to.z());
                let z0 = ((from.x().powi(2) + from.z().powi(2)) - (r * r + z * z))
                    / (2.0 * (from.z() - z));
                let center = at(0.0, z0);
                let (u, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
                let angle = |p: Point3| (p.z() - z0).atan2(p.x());
                let radius = (from - center).length();
                let circle = Circle3D::with_axes(center, u.cross(v), radius, u, v);
                (
                    EdgeCurve::Circle(circle.unwrap()),
                    Some((angle(from), angle(to))),
                )
            }
            _ => {
                let ellipse = Ellipse3D::with_axes(middle, side.cross(up), half, 0.7, side, up);
                (EdgeCurve::Ellipse(ellipse.unwrap()), Some((0.0, PI)))
            }
        };
        let profile = Profile {
            corners: corners.to_vec(),
            right: STRAIGHT,
            top,
            corner_tolerance: tolerance,
            edge_tolerance: draws.pick(&[None, Some(1e-7), Some(tolerance)]),
            on_spline: draws.pick(&[false, true]),
            // A sphere's wedge keeps the faces saved references read, and
            // then a flat side with a corner beside the axis measures short.
            axis_corners: if kind == "dome" {
                AxisCorners::Shared
            } else {
                AxisCorners::PerRing
            },
            backward: case * 7 % 16,
            unwound: case % 3 == 1,
            first: 0,
        };
        let label = format!("case {case}, {kind} from {inner} at {tolerance:e}");
        let sweep = draws.pick(&BOTH);
        if kind == "dome" {
            // A sphere's centre that is only near the axis is refused.
            match profile.turned(sweep).1 {
                Ok(_) => domes += 1,
                Err(OperationsError::Unsupported { .. }) => continue,
                Err(e) => panic!("{label}: {e}"),
            }
        }
        holds(&label, &profile, &[sweep], 1e-7 + tolerance);
    }
    assert!(domes >= 3, "{domes} domes built");
}
