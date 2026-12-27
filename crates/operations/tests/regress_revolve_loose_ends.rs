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
//! Held to a plane half way between the farthest points instead, a loose hole
//! moved both caps 2e-6 off an outline that states 1e-7, and the corner the
//! wire began with still decided whether the caps were flat. An arc let past
//! the side it meets within what their corner states crossed it outside that.
//!
//! Oracle: `θ/2 ∮ ρ² dz` on the sides as drawn, corner to corner, by fine
//! chords, and the distance of every edge of the body from the faces it
//! bounds, on their own equations.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::measure::mass_properties;
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve_with_options};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{edge_to_face_map, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const BOTH: [f64; 2] = [FRAC_PI_2, TAU];

/// An edge's curve and its trim.
type Side = (EdgeCurve, Option<(f64, f64)>);

/// A profile whose sides after the first may be curves.
struct Profile {
    corners: Vec<Point3>,
    right: Side,
    top: Side,
    /// The fourth side.
    last: Side,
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

/// The plane `y = 0`, as itself or as a spline.
fn carrier(on_spline: bool) -> FaceSurface {
    if on_spline {
        let poles = vec![
            vec![at(-200.0, -200.0), at(-200.0, 200.0)],
            vec![at(200.0, -200.0), at(200.0, 200.0)],
        ];
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let weights = vec![vec![1.0; 2]; 2];
        let spline = NurbsSurface::new(1, 1, knots.clone(), knots, poles, weights);
        FaceSurface::Nurbs(spline.unwrap())
    } else {
        FaceSurface::Plane {
            normal: Vec3::new(0.0, -1.0, 0.0),
            d: 0.0,
        }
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
                3 => self.last.clone(),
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
        let surface = carrier(self.on_spline);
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
                3 => &self.last,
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
                last: STRAIGHT,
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
                    last: STRAIGHT,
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
                last: STRAIGHT,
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
                    last: STRAIGHT,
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
                last: STRAIGHT,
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

/// Arcs that end on the axis and beside a corner that states 1e-3, where they
/// meet a straight spline: one that stops short of it is joined to it, one
/// that runs past crosses it and is refused, and so is one that ends farther
/// from the corner than it states.
#[test]
fn an_arc_that_ends_past_its_neighbour_is_refused() {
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
        (7e-4, false),
        (-7e-4, true),
        (2e-4, true),
        (2e-3, false),
        (-2e-3, false),
        (0.05, false),
        (0.6, false),
    ] {
        for arrangement in (0..32_u32).step_by(if meets { 7 } else { 1 }) {
            let profile = Profile {
                corners: vec![at(0.0, 0.0), at(9.0, 3.0), corner, pole],
                right: bezier(vec![at(9.0, 3.0), corner]),
                top: (
                    EdgeCurve::Circle(circle.clone()),
                    Some((far - past / 8.0, 0.25_f64.acos() - 1e-5)),
                ),
                last: STRAIGHT,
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

/// An arc of radius 4 that runs past a straight spline 0.025 from the corner
/// they share, which states 0.02125. They cross there, wherever along the
/// spline that is, halving points of its parameter among them.
#[test]
fn a_crossing_beside_a_shared_corner_is_refused() {
    let (u, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let circle = Circle3D::with_axes(at(2.0, 0.0), u.cross(v), 4.0, u, v).unwrap();
    let on = |t: f64| circle.evaluate(t);
    let corner = on(0.0) + (on(0.0125) - on(0.0)) * 0.5;
    let crossing = on(0.0125);
    assert!((crossing - corner).length() > 0.0249);
    let mut shares: Vec<f64> = (0..=20)
        .map(|i| 0.0005_f64.mul_add(i.into(), 0.495))
        .collect();
    shares.extend([0.25, 0.75, 0.375, 0.625, 0.6875, 0.3, 0.7]);
    for share in shares {
        // The spline runs to the corner and crosses the arc at this share.
        let far = corner + (crossing - corner) * (1.0 / (1.0 - share));
        for arrangement in 0..12_u32 {
            let profile = Profile {
                corners: vec![on(0.01625), far, corner],
                right: bezier(vec![far, corner]),
                top: (
                    EdgeCurve::Circle(circle.clone()),
                    Some((0.007_125, 0.01625)),
                ),
                last: STRAIGHT,
                corner_tolerance: 0.02125,
                edge_tolerance: None,
                on_spline: arrangement % 2 == 1,
                axis_corners: AxisCorners::PerRing,
                backward: arrangement * 5 % 8,
                unwound: arrangement > 5,
                first: arrangement as usize % 3,
            };
            for sweep in BOTH {
                let refused = profile.turned(sweep).1;
                assert!(
                    matches!(&refused, Err(OperationsError::InvalidInput { reason })
                        if reason.contains("crossing")),
                    "{share} along, {arrangement}, turned {sweep:.2}: {refused:?}"
                );
            }
        }
    }
}

/// A straight spline out of a half circle through any point of it, the middle
/// where the circle is cut into quarters among them, crosses it.
#[test]
fn a_crossing_where_an_arc_is_cut_is_refused() {
    let (u, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let circle = Circle3D::with_axes(at(6.0, 0.0), u.cross(v), 3.0, u, v).unwrap();
    for share in [0.5, 0.25, 0.375, 0.3, 0.47, 0.6] {
        for rise in [6.0, 7.5, 11.0] {
            // Past the disc, so that the next side runs clear of it.
            let through = circle.evaluate(PI * share);
            let far = at(9.5, through.z() + rise);
            let within = through + (through - far) * 0.1;
            for arrangement in 0..16_u32 {
                let profile = Profile {
                    corners: vec![at(3.0, 0.0), within, far, at(9.0, 0.0)],
                    right: bezier(vec![within, far]),
                    top: STRAIGHT,
                    last: (EdgeCurve::Circle(circle.clone()), Some((0.0, PI))),
                    corner_tolerance: 1e-7,
                    edge_tolerance: None,
                    on_spline: arrangement % 2 == 1,
                    axis_corners: AxisCorners::PerRing,
                    backward: arrangement,
                    unwound: arrangement > 7,
                    first: arrangement as usize % 4,
                };
                let refused = profile.turned(BOTH[arrangement as usize % 2]).1;
                assert!(
                    matches!(&refused, Err(OperationsError::InvalidInput { reason })
                        if reason.contains("crossing")),
                    "{share} round, {rise} up, {arrangement}: {refused:?}"
                );
            }
        }
    }
}

/// Splines of several spans that wander between two straight sides: refused
/// where they cross themselves as drawn, within a span or over a knot, and
/// built where they do not.
#[test]
fn a_spline_is_refused_where_it_crosses_itself() {
    const CHORDS: usize = 300;
    let mut state = 1_u64;
    let mut random = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as f64 / (1_u64 << 31) as f64
    };
    let turn = |a: Point3, b: Point3, c: Point3| (b - a).cross(c - a).y() > 0.0;
    let (mut crossed, mut clear) = (0, 0);
    for seed in 0..240_u32 {
        let degree = 2 + seed as usize % 2;
        let count = degree + 2 + seed as usize % 5;
        let mut poles = vec![at(9.0, 0.0)];
        for i in 1..count - 1 {
            // Upward on the whole, so that about half of them cross.
            let up = 8.0 * i as f64 / (count - 1) as f64;
            let z = 5.0_f64.mul_add(random() - 0.5, up + 1.0);
            poles.push(at(10.0_f64.mul_add(random(), 4.0), z.clamp(0.5, 9.5)));
        }
        poles.push(at(9.0, 10.0));
        let spans = count - degree;
        let mut knots = vec![0.0; degree];
        knots.extend((0..=spans).map(|i| i as f64 / spans as f64));
        knots.extend(vec![1.0; degree]);
        let curve = NurbsCurve::new(degree, knots, poles, vec![1.0; count]).unwrap();
        let drawn: Vec<_> = (0..=CHORDS)
            .map(|i| curve.evaluate(i as f64 / CHORDS as f64))
            .collect();
        let crosses = drawn.windows(2).enumerate().any(|(i, a)| {
            drawn[i + 1..].windows(2).skip(1).any(|b| {
                turn(a[0], a[1], b[0]) != turn(a[0], a[1], b[1])
                    && turn(b[0], b[1], a[0]) != turn(b[0], b[1], a[1])
            })
        });
        let profile = Profile {
            corners: vec![at(3.0, 0.0), at(9.0, 0.0), at(9.0, 10.0), at(3.0, 10.0)],
            right: (EdgeCurve::NurbsCurve(curve), None),
            top: STRAIGHT,
            last: STRAIGHT,
            corner_tolerance: 1e-7,
            edge_tolerance: None,
            on_spline: seed % 3 == 1,
            axis_corners: AxisCorners::PerRing,
            backward: seed & 15,
            unwound: seed % 7 > 3,
            first: seed as usize % 4,
        };
        let built = profile.turned(BOTH[seed as usize / 4 % 2]).1;
        if crosses {
            crossed += 1;
            assert!(
                matches!(&built, Err(OperationsError::InvalidInput { reason })
                    if reason.contains("crossing")),
                "{seed} crosses itself: {built:?}"
            );
        } else {
            clear += 1;
            assert!(built.is_ok(), "{seed} is clear of itself: {built:?}");
        }
    }
    assert!(crossed > 40 && clear > 40, "{crossed} {clear}");
}

/// A loop of straight sides: its corners, and what each side states.
type Loop = Vec<(Point3, Option<f64>)>;

/// A body turned from straight-sided loops, the first the outline, each begun
/// at its corner `first`.
struct Turned {
    topo: Topology,
    body: SolidId,
}

fn turned_loops(
    loops: &[Loop],
    sweep: f64,
    first: usize,
    backward: bool,
    on_spline: bool,
) -> Result<Turned, OperationsError> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let corners = AxisCorners::Shared;
    turned_about(loops, origin, corners, sweep, first, backward, on_spline)
}

/// `turned_loops` about the parallel to `z` through `origin`, which the loops
/// are given from.
fn turned_about(
    loops: &[Loop],
    origin: Point3,
    axis_corners: AxisCorners,
    sweep: f64,
    first: usize,
    backward: bool,
    on_spline: bool,
) -> Result<Turned, OperationsError> {
    let mut topo = Topology::new();
    let mut wires = Vec::new();
    let place = origin - Point3::new(0.0, 0.0, 0.0);
    for sides in loops {
        let corner = |&(p, _): &(Point3, Option<f64>)| Vertex::new(p + place, 1e-3);
        let corners: Vec<_> = sides.iter().map(|c| topo.add_vertex(corner(c))).collect();
        let mut uses = Vec::new();
        for (i, &(_, stated)) in sides.iter().enumerate() {
            let (from, to) = (corners[i], corners[(i + 1) % corners.len()]);
            let (from, to) = if backward { (to, from) } else { (from, to) };
            let edge = Edge::with_tolerance(from, to, EdgeCurve::Line, stated);
            uses.push(OrientedEdge::new(topo.add_edge(edge), !backward));
        }
        uses.rotate_left(first % corners.len());
        wires.push(topo.add_wire(Wire::new(uses, true).unwrap()));
    }
    let surface = match carrier(on_spline) {
        FaceSurface::Plane { normal, d } => FaceSurface::Plane {
            normal,
            d: d + normal.dot(place),
        },
        FaceSurface::Nurbs(spline) => {
            let mut poles = spline.control_points().to_vec();
            for pole in poles.iter_mut().flatten() {
                *pole = *pole + place;
            }
            let (u, v) = (spline.knots_u().to_vec(), spline.knots_v().to_vec());
            let weights = spline.weights().to_vec();
            FaceSurface::Nurbs(NurbsSurface::new(1, 1, u, v, poles, weights).unwrap())
        }
        other => other,
    };
    let face = topo.add_face(Face::new(wires[0], wires[1..].to_vec(), surface));
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let options = RevolveOptions::new().with_axis_corners(axis_corners);
    let body = revolve_with_options(&mut topo, face, origin, axis, sweep, options)?;
    Ok(Turned { topo, body })
}

impl Turned {
    /// The caps: the faces no turned rim bounds.
    fn caps(&self) -> Vec<FaceId> {
        let faces = solid_faces(&self.topo, self.body).unwrap();
        let straight = |use_: &OrientedEdge| {
            let edge = self.topo.edge(use_.edge()).unwrap();
            matches!(edge.curve(), EdgeCurve::Line)
        };
        let is_cap = |face: &FaceId| {
            let wire = self.topo.face(*face).unwrap().outer_wire();
            self.topo.wire(wire).unwrap().edges().iter().all(straight)
        };
        faces.into_iter().filter(is_cap).collect()
    }

    /// The kinds of the caps' carriers.
    fn kinds(&self) -> String {
        let kind = |&face: &FaceId| self.topo.face(face).unwrap().surface().type_tag();
        let mut kinds: Vec<_> = self.caps().iter().map(kind).collect();
        kinds.compact_sort_unstable();
        kinds.join(" ")
    }

    /// The middle of every edge and the point of each flat cap nearest to the
    /// origin: what tells two bodies built alike apart.
    fn places(&self) -> Vec<Point3> {
        let mut places = Vec::new();
        for index in edge_to_face_map(&self.topo, self.body).unwrap().into_keys() {
            let edge = self.topo.edge_id_from_index(index).unwrap();
            let edge = self.topo.edge(edge).unwrap();
            let ends = [edge.start(), edge.end()].map(|v| self.topo.vertex(v).unwrap().point());
            let (a, b) = edge.strict_domain().unwrap();
            let middle = f64::midpoint(a, b);
            let curve = edge.curve();
            places.push(curve.evaluate_with_endpoints(middle, ends[0], ends[1]));
        }
        for cap in self.caps() {
            if let FaceSurface::Plane { normal, d } = self.topo.face(cap).unwrap().surface() {
                places.push(Point3::new(0.0, 0.0, 0.0) + *normal * *d);
            }
        }
        places
    }

    /// Holds every edge on a cap to the cap within what the edge states, or
    /// 1e-7, and gives how far the worst that states no more than that is off.
    fn holds_caps(&self, label: &str) -> f64 {
        let topo = &self.topo;
        let caps = self.caps();
        let mut tight = 0.0_f64;
        for (index, faces) in edge_to_face_map(topo, self.body).unwrap() {
            let edge = topo.edge(topo.edge_id_from_index(index).unwrap()).unwrap();
            let stated = edge.tolerance().unwrap_or(1e-7);
            for face in faces {
                let surface = topo.face(face).unwrap().surface();
                if !caps.contains(&face) {
                    continue;
                }
                for v in [edge.start(), edge.end()] {
                    let p = topo.vertex(v).unwrap().point();
                    let far = off(surface, p);
                    // Coordinates round far from the origin.
                    let places = p.x().abs().max(p.y().abs()).max(p.z().abs());
                    let slack = 1e-12 + 16.0 * f64::EPSILON * places;
                    assert!(far <= stated + slack, "{label}: {far:e} off, {stated:e}");
                    if stated <= 1e-7 {
                        tight = tight.max(far);
                    }
                }
            }
        }
        tight
    }
}

/// How far any of `others` is from the nearest of `places`, one for one.
fn apart(places: &[Point3], others: &[Point3]) -> f64 {
    assert_eq!(places.len(), others.len());
    let nearest = |&p: &Point3| {
        let gaps = places.iter().map(|&q| (p - q).length());
        gaps.fold(f64::INFINITY, f64::min)
    };
    others.iter().map(nearest).fold(0.0, f64::max)
}

/// `θ ∬ ρ dA`, holes taken out, of loops of straight sides.
fn loops_volume(loops: &[Loop], sweep: f64) -> f64 {
    let moment = |sides: &Loop| {
        let ends = sides.iter().zip(sides.iter().cycle().skip(1));
        let sum: f64 = ends
            .map(|((p, _), (q, _))| (p.x() * q.z() - q.x() * p.z()) * (p.x() + q.x()) / 6.0)
            .sum();
        sum.abs()
    };
    let holes: f64 = loops[1..].iter().map(moment).sum();
    (moment(&loops[0]) - holes) * sweep
}

/// A 20 x 5 rectangle whose edges state 1e-7 with a 4 x 3 hole 4e-6 off its
/// plane that states 4e-5: the caps stay on the rectangle.
#[test]
fn a_loose_hole_does_not_move_the_caps() {
    let on = |y: f64, stated: Option<f64>, corners: [[f64; 2]; 4]| -> Loop {
        let corner = |[x, z]: [f64; 2]| (Point3::new(x, y, z), stated);
        corners.into_iter().map(corner).collect()
    };
    for stated in [Some(1e-7), None] {
        for lift in [4e-6, -4e-6, 3.9e-5] {
            let outline = on(0.0, stated, [[1., 0.], [21., 0.], [21., 5.], [1., 5.]]);
            let hole = on(lift, Some(4e-5), [[8., 1.], [8., 4.], [12., 4.], [12., 1.]]);
            let loops = [outline, hole];
            // Pappus: 100 about 11 from the axis less 12 about 10.
            let volume = FRAC_PI_2 * 980.0;
            assert!((loops_volume(&loops, FRAC_PI_2) - volume).abs() < 1e-9);
            for start in 0..8 {
                let label = format!("{stated:?}, hole {lift:e} off, start {start}");
                let made = turned_loops(&loops, FRAC_PI_2, start % 4, start > 3, false);
                let made = made.unwrap_or_else(|e| panic!("{label}: {e}"));
                let report = validate_solid(&made.topo, made.body).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let mass = mass_properties(&made.topo, made.body).unwrap().mass;
                assert!((mass / volume - 1.0).abs() < 1e-9, "{label}: {mass}");
                assert_eq!(made.kinds(), "plane plane", "{label}");
                let tight = made.holds_caps(&label);
                assert!(tight < 1e-13, "{label}: outline {tight:e} off its caps");
            }
        }
    }
    // One that states less than it is off leaves no plane for a flat cap.
    let outline = on(0.0, None, [[1., 0.], [21., 0.], [21., 5.], [1., 5.]]);
    let hole = on(4e-6, Some(3e-6), [[8., 1.], [8., 4.], [12., 4.], [12., 1.]]);
    let loops = [outline, hole];
    for start in 0..8 {
        assert!(turned_loops(&loops, FRAC_PI_2, start % 4, start > 3, false).is_err());
    }
}

/// Rectangles with a hole whose edges state 1e-9, far from the origin. Where
/// the corners beside the axis turn with each ring, 4e-8 off it is no matter.
/// Where the outline and the hole lie 4e-8 beside the axis, the plane through
/// it does not hold them, and their own does, on a plane or a spline carrier.
#[test]
fn a_tight_holed_profile_keeps_flat_caps_beside_the_axis() {
    let far = Point3::new(100_000.0, -100_000.0, 700_000.0);
    let near = Point3::new(0.0, 0.0, 0.0);
    let on = |y: f64, corners: [[f64; 2]; 4]| -> Loop {
        let corner = |[x, z]: [f64; 2]| (Point3::new(x, y, z), Some(1e-9));
        corners.into_iter().map(corner).collect()
    };
    for (inner, y) in [(4e-8, 0.0), (1.0, 4e-8), (1.0, -4e-8), (0.5, 9e-8)] {
        let outline = on(y, [[inner, 0.], [21., 0.], [21., 5.], [inner, 5.]]);
        let hole = on(y, [[8., 1.], [8., 4.], [12., 4.], [12., 1.]]);
        let loops = [outline, hole];
        // Pappus on the outline, less 12 about 10.
        let volume = FRAC_PI_2 * (2.5 * inner.mul_add(-inner, 441.0) - 120.0);
        for origin in [far, near] {
            for arrangement in 0..16 {
                let (first, on_spline) = (arrangement % 4, arrangement > 7);
                let backward = arrangement & 4 == 4;
                let label = format!("from {inner:e} at {y:e}, {origin:?}, {arrangement}");
                let corners = AxisCorners::PerRing;
                let made = turned_about(
                    &loops, origin, corners, FRAC_PI_2, first, backward, on_spline,
                );
                let made = made.unwrap_or_else(|e| panic!("{label}: {e}"));
                let report = validate_solid(&made.topo, made.body).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let mass = mass_properties(&made.topo, made.body).unwrap().mass;
                assert!((mass / volume - 1.0).abs() < 1e-9, "{label}: {mass}");
                assert_eq!(made.kinds(), "plane plane", "{label}");
                made.holds_caps(&label);
            }
        }
    }
    // A corner that stays where it is through the turn is off the other cap.
    let outline = on(0.0, [[4e-8, 0.], [21., 0.], [21., 5.], [4e-8, 5.]]);
    let hole = on(0.0, [[8., 1.], [8., 4.], [12., 4.], [12., 1.]]);
    for start in 0..8 {
        let made = turned_loops(
            &[outline.clone(), hole.clone()],
            FRAC_PI_2,
            start % 4,
            start > 3,
            false,
        );
        assert!(made.is_err(), "start {start}");
    }
}

/// A strip 0.02 wide beside the axis whose corners stray 0.08 from the plane
/// it is given on, with edges that state 0.013. A plane that holds it for flat
/// caps leans far from that one, and in it the strip runs past the point
/// nearest to the axis. The strip itself does not: at every height one side is
/// farther from the axis than the other.
#[test]
fn a_leaning_cap_does_not_move_the_profile_over_the_axis() {
    for (side, up) in [(-1.0, 1.0), (1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)] {
        let corners = [
            (1.0, 1.0, 0.0),
            (1.02, 1.0, 0.0),
            (10.02, 0.92, 5.0),
            (10.0, 1.0, 5.0),
        ]
        .map(|(x, y, z)| Point3::new(x, side * y, up * z));
        let volume = turned_volume(&corners, FRAC_PI_2);
        assert!((volume - 0.559_727_091_114_562).abs() < 1e-12, "{volume}");
        let mut first_caps = None;
        for arrangement in 0..16_usize {
            let label = format!("side {side}, up {up}, {arrangement}");
            let made = off_carrier(&[&corners], side, arrangement);
            let turned = made.unwrap_or_else(|e| panic!("{label}: {e}"));
            let (topo, body) = (&turned.topo, turned.body);
            let report = validate_solid(topo, body).unwrap();
            assert!(report.is_valid(), "{label}: {:?}", report.issues);
            holds_edges(&label, topo, body);
            let places = turned.places();
            let same = first_caps.get_or_insert_with(|| places.clone());
            assert!(apart(same, &places) < 1e-12, "{label}: {places:?}");
            let mass = mass_properties(&turned.topo, body).unwrap().mass;
            assert!((mass - volume).abs() < 1e-12, "{label}: {mass}");
            if arrangement == 0 {
                meshes_whole(&label, &turned);
            }
            if arrangement == 0 && side < 0.0 && up > 0.0 {
                let mesh = tessellate_solid(&turned.topo, body, 1e-4).unwrap();
                assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open at 1e-4");
            }
        }
    }
}

/// `θ/2 ∮ ρ² dz` round straight sides, each a quadratic in `ρ²`.
fn turned_volume(corners: &[Point3], sweep: f64) -> f64 {
    let square = |p: Point3| p.x().mul_add(p.x(), p.y() * p.y());
    let next = corners.iter().cycle().skip(1);
    let sides = corners.iter().zip(next).map(|(&p, &q)| {
        let middle = square(p + (q - p) * 0.5);
        (q.z() - p.z()) * (4.0_f64.mul_add(middle, square(p)) + square(q)) / 6.0
    });
    sweep / 2.0 * sides.sum::<f64>().abs()
}

/// A quarter turn about `z` of loops of straight sides that state 0.013, the
/// first the outline, on the carrier `y = level`.
fn off_carrier(
    loops: &[&[Point3]],
    level: f64,
    arrangement: usize,
) -> Result<Turned, OperationsError> {
    let mut topo = Topology::new();
    let backward = arrangement & 4 == 4;
    let mut wires = Vec::new();
    for corners in loops {
        let corner = |&p: &Point3| topo.add_vertex(Vertex::new(p, 0.013));
        let vertices: Vec<_> = corners.iter().map(corner).collect();
        let mut uses = Vec::new();
        for (i, &from) in vertices.iter().enumerate() {
            let to = vertices[(i + 1) % vertices.len()];
            let (from, to) = if backward { (to, from) } else { (from, to) };
            let edge = Edge::with_tolerance(from, to, EdgeCurve::Line, Some(0.013));
            uses.push(OrientedEdge::new(topo.add_edge(edge), !backward));
        }
        if arrangement & 8 == 8 {
            uses.reverse();
            for use_ in &mut uses {
                *use_ = OrientedEdge::new(use_.edge(), !use_.is_forward());
            }
        }
        uses.rotate_left(arrangement % 4);
        wires.push(topo.add_wire(Wire::new(uses, true).unwrap()));
    }
    let plane = FaceSurface::Plane {
        normal: Vec3::new(0.0, 1.0, 0.0),
        d: level,
    };
    let face = topo.add_face(Face::new(wires[0], wires[1..].to_vec(), plane));
    let (origin, axis) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let options = RevolveOptions::new();
    let body = revolve_with_options(&mut topo, face, origin, axis, FRAC_PI_2, options)?;
    Ok(Turned { topo, body })
}

/// The display mesh is closed, every edge between two triangles.
fn meshes_whole(label: &str, turned: &Turned) {
    for deflection in [0.01, 0.001] {
        let mesh = tessellate_solid(&turned.topo, turned.body, deflection).unwrap();
        let open = boundary_edge_count(&mesh);
        assert_eq!(open, 0, "{label}: open at {deflection}");
        let many = non_manifold_edge_count(&mesh);
        assert_eq!(many, 0, "{label}: not manifold at {deflection}");
    }
}

/// Profiles in a plane square to the ground that runs past its point nearest
/// to the axis, 0.4 off the carrier they are given on: a sweep that comes in
/// and goes out again covers a part of itself twice. The carrier's own points
/// all lie to one side of it. One whose level sides are met by a corner just
/// there turns back as well, though its distance from the axis runs one way
/// along every side. Cut off at the nearest point, each half is swept.
#[test]
fn a_profile_that_passes_its_nearest_point_is_refused() {
    let place = |t: f64, z: f64| Point3::new(0.3_f64.mul_add(t, 0.9), 0.6_f64.mul_add(t, -0.7), z);
    // `y = 2 x − 2.5` is nearest to the axis at `x = 1`.
    let nearest = 1.0 / 3.0;
    let whole = [(0.0, 0.0), (1.0, 0.0), (1.0, 5.0), (0.0, 5.0)];
    let kinked = [
        (0.0, 0.0),
        (nearest, 0.5),
        (1.0, 0.0),
        (1.0, 5.0),
        (nearest, 4.5),
        (0.0, 5.0),
    ];
    let far = [(nearest, 0.0), (1.0, 0.0), (1.0, 5.0), (nearest, 5.0)];
    let near = [(0.0, 0.0), (nearest, 0.0), (nearest, 5.0), (0.0, 5.0)];
    // Past it by 0.01 over a height of 0.02 at one corner.
    let nick = [
        (0.0, 0.0),
        (nearest, 0.0),
        (nearest + 0.01, 1.86),
        (nearest, 1.88),
        (0.0, 5.0),
    ];
    let cases: [(&[(f64, f64)], bool); 5] = [
        (&nick, false),
        (&whole, false),
        (&kinked, false),
        (&far, true),
        (&near, true),
    ];
    for (outline, built) in cases {
        let places = [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)];
        for (turned, (across, up)) in places.into_iter().enumerate() {
            let corners: Vec<_> = outline
                .iter()
                .map(|&(t, z)| place(t, up * z))
                .map(|p| Point3::new(p.x(), across * p.y(), p.z()))
                .collect();
            let volume = turned_volume(&corners, FRAC_PI_2);
            for arrangement in (0..4).map(|i| 4 * i + (i + turned) % 4) {
                let label = format!("{outline:?}, {across}, {up}, {arrangement}");
                let made = off_carrier(&[&corners], across * -0.5, arrangement);
                assert_eq!(made.is_ok(), built, "{label}");
                let Ok(turned) = made else { continue };
                let report = validate_solid(&turned.topo, turned.body).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let mass = mass_properties(&turned.topo, turned.body).unwrap().mass;
                assert!((mass / volume - 1.0).abs() < 1e-9, "{label}: {mass}");
                if arrangement < 4 {
                    meshes_whole(&label, &turned);
                }
            }
        }
    }
}

/// Straight-sided strips read alike whichever nearly right plane they are
/// stored on. Three lie exactly in a plane that leans 0.05 from the carrier
/// `y = level`: one came back inside out and one was refused, on that carrier
/// alone, and the third passes its point nearest to the axis and was built.
/// Two warped ones have one end nearer to the axis on one side at the bottom
/// and on the other at the top: their sides cross on the way, seen by their
/// distance from the axis, and they were built inside out.
#[test]
fn no_stored_plane_decides_what_a_strip_sweeps() {
    let leaning = |low: f64, high: f64, level: f64| {
        let middle = f64::midpoint(low, high);
        [(low, 0.0), (high, 0.0), (high, 5.0), (low, 5.0)]
            .map(|(x, z)| Point3::new(x, 0.05_f64.mul_add(x - middle, level), z))
    };
    let warped = |y: f64| {
        [
            (1.0, -1.0, 0.0),
            (1.02, -1.0, 0.0),
            (10.02, y, 5.0),
            (10.0, -1.0, 5.0),
        ]
        .map(|(x, y, z)| Point3::new(x, y, z))
    };
    let level = Vec3::new(0.0, 1.0, 0.0);
    let leans = Vec3::new(-0.05, 1.0, 0.0).normalize().unwrap();
    let cases = [
        (leaning(0.2, 0.3, -10.0), 0.00125, Some(0.196_349_54)),
        (leaning(-0.04, 0.06, 10.0), 0.00125, Some(0.400_553_06)),
        (leaning(-0.62, -0.41, 10.0), 0.0025, None),
        (warped(-0.72), 0.013, None),
        (warped(-0.65), 0.013, None),
    ];
    for (case, (corners, stated, swept)) in cases.into_iter().enumerate() {
        if let Some(swept) = swept {
            let volume = turned_volume(&corners, FRAC_PI_2);
            assert!((volume - swept).abs() < 1e-8, "{volume}");
        }
        for (size, carrier, arrangement) in [0.01, 1.0, 100.0]
            .into_iter()
            .flat_map(|size| [level, leans].map(|carrier| (size, carrier)))
            .flat_map(|(size, carrier)| (0..16_usize).map(move |i| (size, carrier, i)))
        {
            let label = format!("strip {case}, {size}, {carrier:?}, {arrangement}");
            let out = if arrangement % 3 == 0 {
                0.0
            } else {
                1e3 * size
            };
            let origin = Point3::new(0.6 * out, -0.8 * out, out);
            let mut topo = Topology::new();
            let vertices = corners.map(|p| {
                let p = origin + Vec3::new(p.x(), p.y(), p.z()) * size;
                topo.add_vertex(Vertex::new(p, stated * size))
            });
            let mut uses: Vec<_> = (0..4)
                .map(|i| {
                    let (from, to) = (vertices[i], vertices[(i + 1) % 4]);
                    let within = Some(stated * size);
                    let edge = Edge::with_tolerance(from, to, EdgeCurve::Line, within);
                    OrientedEdge::new(topo.add_edge(edge), true)
                })
                .collect();
            if arrangement & 4 == 4 {
                uses.reverse();
                for use_ in &mut uses {
                    *use_ = OrientedEdge::new(use_.edge(), false);
                }
            }
            uses.rotate_left(arrangement % 4);
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            let normal = if arrangement & 8 == 8 {
                -carrier
            } else {
                carrier
            };
            // Through the middle of the bottom edge.
            let middle = corners[0] + (corners[1] - corners[0]) * 0.5;
            let middle = Vec3::new(middle.x(), middle.y(), middle.z()) * size;
            let d = normal.dot(origin + middle - Point3::new(0.0, 0.0, 0.0));
            let plane = FaceSurface::Plane { normal, d };
            let face = topo.add_face(Face::new(wire, vec![], plane));
            let axis = Vec3::new(0.0, 0.0, 1.0);
            let options = RevolveOptions::new().with_axis_corners(AxisCorners::Shared);
            let made = revolve_with_options(&mut topo, face, origin, axis, FRAC_PI_2, options);
            assert_eq!(made.is_ok(), swept.is_some(), "{label}: {made:?}");
            let Ok(body) = made else { continue };
            let report = validate_solid(&topo, body).unwrap();
            assert!(report.is_valid(), "{label}: {:?}", report.issues);
            let options = remus_check::validate::ValidateOptions::default();
            let strict = remus_check::validate::validate_solid(&topo, body, &options).unwrap();
            // That one reads each rim by eight chords, which sag 0.003 at a
            // radius of 10: more than these rings are wide.
            let mut other = strict.issues.iter().filter(|issue| {
                issue.check != remus_check::validate::CheckId::WireSelfIntersection
            });
            assert!(other.next().is_none(), "{label}: {strict:?}");
            let volume = turned_volume(&corners, FRAC_PI_2) * size.powi(3);
            let mass = mass_properties(&topo, body).unwrap().mass;
            assert!((mass / volume - 1.0).abs() < 1e-8, "{label}: {mass}");
            if arrangement == 0 || arrangement == 13 {
                // Rings 0.0025 wide are meshed whole from about there down.
                for deflection in [0.001, 0.0003] {
                    let mesh = tessellate_solid(&topo, body, deflection * size).unwrap();
                    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: {deflection}");
                    assert_eq!(non_manifold_edge_count(&mesh), 0, "{label}: {deflection}");
                }
            }
        }
    }
}

/// A hole in such a profile, wound with the outline or against it, is taken
/// out: which way each runs is read where the sweep is, not on the carrier.
#[test]
fn a_hole_off_the_carrier_is_taken_out() {
    let nearest = 1.0 / 3.0;
    let loops = |outer: [f64; 2], inner: [f64; 2], side: f64| {
        [(outer, [0.0, 5.0]), (inner, [1.0, 3.0])].map(|([from, to], [low, high])| {
            [(from, low), (to, low), (to, high), (from, high)].map(|(t, z)| {
                let y = 0.6_f64.mul_add(t, -0.7);
                Point3::new(0.3_f64.mul_add(t, 0.9), side * y, z)
            })
        })
    };
    for (outer, inner) in [([nearest, 1.2], [0.5, 0.9]), ([-0.5, nearest], [-0.2, 0.1])] {
        for side in [1.0, -1.0] {
            let [outline, mut hole] = loops(outer, inner, side);
            let volumes = [&outline, &hole].map(|corners| turned_volume(corners, FRAC_PI_2));
            let volume = volumes[0] - volumes[1];
            for arrangement in 0..8 {
                hole.reverse();
                let label = format!("{outer:?}, {side}, {arrangement}");
                let made = off_carrier(&[&outline, &hole], side * -0.5, 2 * arrangement);
                let turned = made.unwrap_or_else(|e| panic!("{label}: {e}"));
                let report = validate_solid(&turned.topo, turned.body).unwrap();
                assert!(report.is_valid(), "{label}: {:?}", report.issues);
                let mass = mass_properties(&turned.topo, turned.body).unwrap().mass;
                assert!((mass / volume - 1.0).abs() < 1e-9, "{label}: {mass}");
                if arrangement == 0 {
                    meshes_whole(&label, &turned);
                }
            }
        }
    }
}

/// Four-sided strips at random, narrow to wide, off their carrier and off any
/// one plane by up to what they state. One comes back towards the axis where
/// the straight run across it at some height is nearest to the axis between
/// its ends: it is refused, and every other is built, with the volume of its
/// sides as drawn and a whole mesh. (A level end that sweeps a ring under 0.003 wide, less than a
/// third of the coarser deflection, is not meshed whole on any cap.)
#[test]
fn strips_off_their_carrier_are_swept_whole_or_refused() {
    let mut draws = Draws(20_261_223);
    let (mut built, mut folded) = (0, 0);
    for case in 0..200 {
        let mut draw = |low: f64, high: f64| (high - low).mul_add(draws.unit(), low);
        let (x, y) = (draw(0.6, 2.0), draw(-1.0, 1.0));
        let turn = draw(-1.4, 1.4);
        let wide = 0.02 * 50.0_f64.powf(draw(0.0, 1.0));
        let (lean_x, lean_y) = (draw(-0.4, 2.0), draw(-0.3, 0.3));
        let grown = draw(0.7, 1.4);
        let to = Vec3::new(turn.cos(), turn.sin(), 0.0) * wide;
        let foot = Point3::new(x, y, 0.0);
        let head = Point3::new(x + lean_x, y + lean_y, 1.5);
        let mut corners = [foot, foot + to, head + to * grown, head];
        for corner in &mut corners {
            *corner = *corner + Vec3::new(draw(-4e-3, 4e-3), draw(-4e-3, 4e-3), 0.0);
        }
        let level = draw(-0.2, 0.2) + y;
        let about = |p: Point3| Vec3::new(p.x(), p.y(), 0.0);
        let dip = (0..=4000)
            .map(|i| {
                let t = f64::from(i) / 4000.0;
                let p = about(corners[0] + (corners[3] - corners[0]) * t);
                let q = about(corners[1] + (corners[2] - corners[1]) * t);
                let across = q - p;
                let foot = -p.dot(across) / across.dot(across);
                let nearest = p + across * foot.clamp(0.0, 1.0);
                p.length().min(q.length()) - nearest.length()
            })
            .fold(0.0, f64::max);
        let label = format!("case {case}: {corners:?} on {level}, dips {dip}");
        let made = off_carrier(&[&corners], level, case % 16);
        assert!(made.is_err() || dip < 1.1e-7, "{label}");
        let why = made.as_ref().err();
        assert!(made.is_ok() || dip > 0.9e-7, "{label}: {why:?}");
        let Ok(turned) = made else {
            folded += 1;
            continue;
        };
        built += 1;
        let report = validate_solid(&turned.topo, turned.body).unwrap();
        assert!(report.is_valid(), "{label}: {:?}", report.issues);
        holds_edges(&label, &turned.topo, turned.body);
        let volume = turned_volume(&corners, FRAC_PI_2);
        let mass = mass_properties(&turned.topo, turned.body).unwrap().mass;
        assert!((mass - volume).abs() < 1e-9, "{label}: {mass}, {volume}");
        let ring = |p: Point3, q: Point3| (about(p).length() - about(q).length()).abs();
        if case % 8 == 0 && ring(corners[0], corners[1]).min(ring(corners[2], corners[3])) > 0.003 {
            meshes_whole(&label, &turned);
        }
    }
    assert!(folded > 10 && built > 100, "{built} built, {folded} folded");
}

/// A corner 8e-6 off its plane and a hole 2.5e-6 off it, by edges that state
/// 1e-7: no plane holds them, wherever they are along the axis. How far along
/// it they are rounds a distance from a plane that holds the axis by next to
/// nothing. A flat profile as far out keeps flat caps.
#[test]
fn a_place_along_the_axis_does_not_loosen_the_caps() {
    let on = |y: f64, corners: [[f64; 2]; 4]| -> Loop {
        let corner = |[x, z]: [f64; 2]| (Point3::new(x, y, z), Some(1e-7));
        corners.into_iter().map(corner).collect()
    };
    let flat = on(0.0, [[1., 0.], [5., 0.], [5., 5.], [1., 5.]]);
    let mut bent = flat.clone();
    bent[2].0 = Point3::new(5.0, 8e-6, 5.0);
    let hole = |y: f64| on(y, [[2.4, 1.], [2.4, 4.], [3.6, 4.], [3.6, 1.]]);
    // 20 about 3 from the axis, less 3.6 about 3.
    let volume = FRAC_PI_2 * 49.2;
    for along in [0.0, 1e4, 1e6, 1e8, 1e9] {
        let origin = Point3::new(0.0, 0.0, along);
        for start in 0..8 {
            let label = format!("{along:e} along, start {start}");
            let turned = |outline: &Loop, hole: Loop| {
                let loops = [outline.clone(), hole];
                let corners = AxisCorners::PerRing;
                let (first, backward) = (start % 4, start > 3);
                turned_about(&loops, origin, corners, FRAC_PI_2, first, backward, false)
            };
            assert!(turned(&bent, hole(2.5e-6)).is_err(), "{label}");
            let made = turned(&flat, hole(5e-8)).unwrap_or_else(|e| panic!("{label}: {e}"));
            assert_eq!(made.kinds(), "plane plane", "{label}");
            let mass = mass_properties(&made.topo, made.body).unwrap().mass;
            let slack = 1e-9 + along * 1e-14;
            assert!((mass / volume - 1.0).abs() < slack, "{label}: {mass}");
        }
    }
}

/// A rectangle whose top is a cubic that bulges 3.08e-5 off the plane of the
/// other sides, a third of the way along. The caps are flat where what the
/// straight sides and the cubic state adds up to that, and refused where no
/// plane holds both: the one that leans most towards the bulge has the top
/// corners `s` to that side of it and the bottom ones `s` to the other, for
/// straight sides that state `s`.
#[test]
fn a_bulge_between_samples_is_held_to_its_peak() {
    let peak = 6.93e-5 * 4.0 / 9.0;
    let mut cases = vec![(1.6e-5, 3e-5, true), (3e-5, 1.6e-5, true)];
    for straight in [1e-7, 8e-7, peak / 2.0, 1.6e-5] {
        let least = (0..=10_000_u32)
            .map(|i| {
                let t = f64::from(i) / 1e4;
                let rise = 3.0 * t * (1.0 - t);
                let bulge = 6.93e-5 * (1.0 - t);
                rise.mul_add(0.4_f64.mul_add(-straight, bulge), -straight)
            })
            .fold(0.0, f64::max);
        cases.push((straight, peak - straight + 1e-10, true));
        cases.push((straight, least - 1e-10, false));
    }
    for (straight, cubic, flat) in cases {
        for arrangement in 0..32_usize {
            let side = if arrangement > 15 { -1.0 } else { 1.0 };
            let mut poles = vec![
                at(21.0, 5.0),
                Point3::new(43.0 / 3.0, side * 6.93e-5, 6.0),
                at(23.0 / 3.0, 6.0),
                at(1.0, 5.0),
            ];
            let mut topo = Topology::new();
            let corners = [at(1.0, 0.0), at(21.0, 0.0), at(21.0, 5.0), at(1.0, 5.0)]
                .map(|p| topo.add_vertex(Vertex::new(p, 1e-4)));
            let backward = arrangement & 4 == 4;
            if backward {
                poles.reverse();
            }
            let mut uses = Vec::new();
            for i in 0..4 {
                let (mut from, mut to) = (corners[i], corners[(i + 1) % 4]);
                if backward {
                    (from, to) = (to, from);
                }
                let (curve, trim) = if i == 2 {
                    bezier(poles.clone())
                } else {
                    STRAIGHT
                };
                let stated = if i == 2 { cubic } else { straight };
                let mut edge = Edge::with_tolerance(from, to, curve, Some(stated));
                edge.set_trim(trim);
                uses.push(OrientedEdge::new(topo.add_edge(edge), !backward));
            }
            if arrangement & 8 == 8 {
                uses.reverse();
                for use_ in &mut uses {
                    *use_ = OrientedEdge::new(use_.edge(), !use_.is_forward());
                }
            }
            uses.rotate_left(arrangement % 4);
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], carrier(false)));
            let (origin, axis) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
            let options = RevolveOptions::new();
            let made = revolve_with_options(&mut topo, face, origin, axis, FRAC_PI_2, options);
            let label = format!("{straight:e}, {cubic:e}, {arrangement}");
            assert_eq!(made.is_ok(), flat, "{label}: {made:?}");
            let Ok(body) = made else { continue };
            let report = validate_solid(&topo, body).unwrap();
            assert!(report.is_valid(), "{label}: {:?}", report.issues);
            // ∬ ρ dA = 20 ∫ (21 − 20 t)(5 + 3 t (1 − t)) dt.
            let volume = FRAC_PI_2 * 1210.0;
            let mass = mass_properties(&topo, body).unwrap().mass;
            // The cubic lies up to 3e-5 beside caps of 110 that it is read on.
            assert!((mass / volume - 1.0).abs() < 1e-6, "{label}: {mass}");
            holds_edges(&label, &topo, body);
        }
    }
}

/// A profile with one corner `h = 3e-5` off the plane of the others has caps
/// that hold its edges, from whichever corner its wire begins. Four straight
/// sides get a ruled one, which every side lies on. Five get flat ones where
/// their edges state enough, and where they do not, no plane holds them: the
/// loose corner is `(10 F + 11 D − 4 A) / 17`, and no plane is nearer than
/// `17 h / (17 + 10 + 11 + 4)` to all four.
#[test]
fn no_corner_decides_whether_caps_are_flat() {
    let (a, b) = ((1., 0., 0.), (21., 0., 0.));
    let (f, c, d) = ((18., 0., 3.), (11., 3e-5, 5.), (1., 0., 5.));
    let (four, five) = (vec![a, b, c, d], vec![a, b, f, c, d]);
    let ruled = [None, Some(1e-7), Some(1.4e-5), Some(1e-3)].map(|s| (&four, s, false));
    let either = [
        (&five, None, false),
        (&five, Some(1e-7), false),
        (&five, Some(1.21e-5), false),
        (&five, Some(1.6e-5), true),
        (&five, Some(1e-3), true),
    ];
    for (corners, stated, flat) in ruled.into_iter().chain(either) {
        let corner = |&(x, y, z): &(f64, f64, f64)| (Point3::new(x, y, z), stated);
        let loops = [corners.iter().map(corner).collect::<Loop>()];
        let count = corners.len();
        let volume = loops_volume(&loops, FRAC_PI_2);
        let mut places = Vec::new();
        for start in 0..2 * count {
            let label = format!("{stated:?}, start {start}, {count} corners");
            let made = turned_loops(&loops, FRAC_PI_2, start % count, start >= count, false);
            let made = made.unwrap_or_else(|e| panic!("{label}: {e}"));
            assert!(validate_solid(&made.topo, made.body).unwrap().is_valid());
            let kinds = if flat { "plane plane" } else { "nurbs nurbs" };
            assert_eq!(made.kinds(), kinds, "{label}");
            made.holds_caps(&label);
            // A flat cap's edges are half of 3e-5 off it, over an area of 75.
            let mass = mass_properties(&made.topo, made.body).unwrap().mass;
            assert!((mass / volume - 1.0).abs() < 1e-5, "{label}: {mass}");
            places.push(made.places());
        }
        for others in &places {
            assert!(apart(&places[0], others) < 1e-12, "{places:?}");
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
                last: STRAIGHT,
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

/// A hole in an outline no plane holds, which turned all the way needs none,
/// is taken out whichever way its wire runs; it was added where it ran the
/// way the outline does.
#[test]
fn a_hole_in_no_plane_is_taken_out_either_way() {
    let corner = |(x, y, z)| (Point3::new(x, y, z), None);
    let outline = [(1., 0., 0.), (7., 0., 0.), (6., 1e-5, 5.), (1., 0., 6.)];
    let hole = [(3., 0., 2.), (5., 0., 2.), (4., 0., 3.)];
    for unwound in [false, true] {
        for hole_unwound in [false, true] {
            let mut loops: [Loop; 2] = [
                outline.into_iter().map(corner).collect(),
                hole.into_iter().map(corner).collect(),
            ];
            for (sides, turn) in loops.iter_mut().zip([unwound, hole_unwound]) {
                if turn {
                    sides.reverse();
                }
            }
            let volume = loops_volume(&loops, TAU);
            for start in 0..4 {
                let label = format!("{unwound} {hole_unwound} from {start}");
                let made = turned_loops(&loops, TAU, start, false, true);
                let made = made.unwrap_or_else(|e| panic!("{label}: {e}"));
                assert!(validate_solid(&made.topo, made.body).unwrap().is_valid());
                let mass = mass_properties(&made.topo, made.body).unwrap().mass;
                assert!((mass / volume - 1.0).abs() < 1e-5, "{label}: {mass}");
            }
        }
    }
}

/// An outline with a corner 9e-8 off the axis to one side of its plane, which
/// stays where it is while the end cap turns: every edge is within what it
/// states of both caps, or the caps are not flat.
#[test]
fn a_corner_beside_the_axis_is_held_to_both_caps() {
    let mut built = 0;
    for stated in [Some(1e-8), Some(5e-8), None, Some(1e-6)] {
        for low in [0.0, 9e-8, -9e-8] {
            for far in [0.0, 9e-8, -9e-8, 1.8e-7] {
                for sweep in [FRAC_PI_2, PI, 4.5] {
                    let corners = [(0., low, 0.), (7., far, 0.), (6., far, 5.), (0., low, 6.)];
                    let corner = |(x, y, z)| (Point3::new(x, y, z), stated);
                    let loops = [corners.into_iter().map(corner).collect::<Loop>()];
                    let label = format!("{stated:?}, {low:e} to {far:e}, turned {sweep:.1}");
                    let Ok(made) = turned_loops(&loops, sweep, 0, false, false) else {
                        continue;
                    };
                    built += 1;
                    made.holds_caps(&label);
                    let mass = mass_properties(&made.topo, made.body).unwrap().mass;
                    let volume = loops_volume(&loops, sweep);
                    assert!((mass / volume - 1.0).abs() < 1e-6, "{label}: {mass}");
                }
            }
        }
    }
    assert!(built > 80, "{built} built");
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
            last: STRAIGHT,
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

/// Outlines with a hole, each wire at a level of its own, each corner off it
/// and each edge stating something of its own. From every corner, and with
/// every edge stored either way, the answer is one: the same refusal, or caps
/// of the same kind that hold each edge within what it states, and the volume.
#[test]
fn every_start_gives_the_same_caps() {
    let mut draws = Draws(4096);
    let (mut flat, mut curved, mut refused) = (0, 0, 0);
    for case in 0..36 {
        let tight = case % 2 == 0;
        let mut wire = |corners: &[[f64; 2]], tight: bool| -> Loop {
            let lift = if tight { 0.0 } else { draws.hair(1e-8, 3e-5) };
            let stray = if tight { 0.0 } else { draws.hair(1e-8, 3e-5) };
            // Every other loose outline is off any plane by more than it states:
            // its corners are to either side by turns.
            let states = if tight || case % 4 == 1 {
                [None, Some(1e-7), None, Some(1e-7)]
            } else {
                [None, Some(1e-5), Some(1e-4), Some(1e-3)]
            };
            let ways = [0.0, 1.0, -1.0];
            let ways: [&[f64]; 2] = if case % 4 == 1 {
                [&[1.0], &[-1.0]]
            } else {
                [&ways, &ways]
            };
            corners
                .iter()
                .enumerate()
                .map(|(i, &[x, z])| {
                    let y = stray.mul_add(draws.pick(ways[i % 2]), lift);
                    (Point3::new(x, y, z), draws.pick(&states))
                })
                .collect()
        };
        let mut loops = vec![wire(&[[1., 0.], [21., 0.], [16., 5.], [2., 6.]], tight)];
        if case % 3 == 1 {
            loops.push(wire(&[[8., 1.], [9., 4.], [12., 3.]], false));
        }
        let volume = loops_volume(&loops, FRAC_PI_2);
        let mut answers = Vec::new();
        for start in 0..8 {
            let label = format!("case {case}, start {start}");
            match turned_loops(&loops, FRAC_PI_2, start % 4, start > 3, false) {
                Ok(made) => {
                    assert!(
                        validate_solid(&made.topo, made.body).unwrap().is_valid(),
                        "{label}"
                    );
                    made.holds_caps(&label);
                    if start == case % 8 {
                        let mass = mass_properties(&made.topo, made.body).unwrap().mass;
                        assert!((mass / volume - 1.0).abs() < 1e-4, "{label}: {mass}");
                    }
                    answers.push((made.kinds(), made.places()));
                }
                Err(e) => answers.push((e.to_string(), Vec::new())),
            }
        }
        let (first, places) = &answers[0];
        for (answer, others) in &answers {
            assert_eq!(answer, first, "case {case}");
            assert!(apart(places, others) < 1e-12, "case {case}: {answers:?}");
        }
        match first.as_str() {
            "plane plane" => flat += 1,
            "nurbs nurbs" => curved += 1,
            _ => refused += 1,
        }
    }
    assert!(
        flat > 2 && curved > 2 && refused > 2,
        "{flat} {curved} {refused}"
    );
}
