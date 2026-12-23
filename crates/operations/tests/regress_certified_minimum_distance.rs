//! Regression: the material distance of bodies no closed form covers
//! (brep-conformance's distance queries on tori, drilled and cut bodies,
//! cones and splines).
//!
//! Every such pair was refused. The certified search bounds the distance of
//! the two trimmed boundaries from below over all of them and answers only
//! when a proven pair of points meets the bound.
//!
//! Distances are held to closed forms, or bracketed by an independent
//! oracle: one body's distance function in closed form, minimised over the
//! other's boundary by its Lipschitz constant alone. Witnesses are held to
//! their bodies by closed-form membership, never by the kernel's classifier.
//! Scenes run in both orders, at several scales, turned and far out. A pair
//! that cannot be certified has to stay refused, never be guessed.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::surfaces::{
    ConicalSurface, CylindricalSurface, SphericalSurface, SweptCurve, ToroidalSurface,
};
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::distance::{
    material_distance, points_to_material_distance, solid_interference,
};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn norm(c: [f64; 3]) -> f64 {
    c[0].hypot(c[1]).hypot(c[2])
}

/// A body and how far a point stands outside it (zero in the material),
/// exact unless said otherwise.
struct Body {
    solid: SolidId,
    out: Box<dyn Fn(Point3) -> f64>,
}

impl Body {
    fn moved(self, topo: &mut Topology, m: Mat4) -> Self {
        transform_solid(topo, self.solid, &m).unwrap();
        let back = m.inverse().unwrap();
        let out = self.out;
        Self {
            solid: self.solid,
            out: Box::new(move |q| out(back.mul_point(q))),
        }
    }

    fn at(self, topo: &mut Topology, x: f64, y: f64, z: f64) -> Self {
        self.moved(topo, Mat4::translation(x, y, z))
    }

    fn cut(self, topo: &mut Topology, tool: Self, op: BooleanOp) -> Self {
        let solid = boolean(topo, op, self.solid, tool.solid).unwrap();
        let (a, b) = (self.out, tool.out);
        Self {
            solid,
            // Membership only: a point inside the tool is off by an
            // unknown depth, so it reads as far out.
            out: Box::new(move |q| match op {
                BooleanOp::Cut => a(q) + if b(q) > 0.0 { 0.0 } else { 1e-300 },
                BooleanOp::Intersect => a(q).max(b(q)),
                BooleanOp::Fuse => a(q).min(b(q)),
            }),
        }
    }
}

/// Centred on the origin, about z.
fn ring(topo: &mut Topology, big: f64, small: f64) -> Body {
    Body {
        solid: make_torus(topo, big, small, 32).unwrap(),
        out: Box::new(move |q| ((q.x().hypot(q.y()) - big).hypot(q.z()) - small).max(0.0)),
    }
}

/// About z, centred on the origin.
fn rod(topo: &mut Topology, radius: f64, height: f64) -> Body {
    let solid = make_cylinder(topo, radius, height).unwrap();
    transform_solid(topo, solid, &Mat4::translation(0.0, 0.0, -0.5 * height)).unwrap();
    Body {
        solid,
        out: Box::new(move |q| {
            let side = (q.x().hypot(q.y()) - radius).max(0.0);
            side.hypot((q.z().abs() - 0.5 * height).max(0.0))
        }),
    }
}

/// Centred on the origin.
fn block(topo: &mut Topology, d: [f64; 3]) -> Body {
    let solid = make_box(topo, d[0], d[1], d[2]).unwrap();
    let shift = Mat4::translation(-0.5 * d[0], -0.5 * d[1], -0.5 * d[2]);
    transform_solid(topo, solid, &shift).unwrap();
    Body {
        solid,
        out: Box::new(move |q| {
            norm([
                (q.x().abs() - 0.5 * d[0]).max(0.0),
                (q.y().abs() - 0.5 * d[1]).max(0.0),
                (q.z().abs() - 0.5 * d[2]).max(0.0),
            ])
        }),
    }
}

fn ball(topo: &mut Topology, radius: f64) -> Body {
    Body {
        solid: make_sphere(topo, radius, 32).unwrap(),
        out: Box::new(move |q| (norm([q.x(), q.y(), q.z()]) - radius).max(0.0)),
    }
}

/// Base on z = 0, apex at `height`. `out` is exact outside.
fn spike(topo: &mut Topology, radius: f64, height: f64) -> Body {
    Body {
        solid: make_cone(topo, radius, 0.0, height).unwrap(),
        out: Box::new(move |q| {
            let (x, z) = (q.x().hypot(q.y()), q.z());
            if z >= 0.0 && x * height + z * radius <= radius * height {
                return 0.0;
            }
            // The profile's two segments in the half plane.
            let base = (x - x.min(radius)).hypot(z);
            let t = ((radius - x) * radius + z * height) / radius.hypot(height).powi(2);
            let t = t.clamp(0.0, 1.0);
            base.min((x - radius * (1.0 - t)).hypot(z - t * height))
        }),
    }
}

/// A slab about the origin with a round hole on the z axis.
fn plate(topo: &mut Topology, d: [f64; 3], hole: f64) -> Body {
    let slab = block(topo, d);
    let drill = rod(topo, hole, 3.0 * d[2]);
    let mut body = slab.cut(topo, drill, BooleanOp::Cut);
    body.out = Box::new(move |q| {
        let side = (q.x().abs() - 0.5 * d[0])
            .max(q.y().abs() - 0.5 * d[1])
            .max(0.0);
        let hole = (hole - q.x().hypot(q.y())).max(0.0);
        // Exact over the plate and in its hole.
        side.max(hole).hypot((q.z().abs() - 0.5 * d[2]).max(0.0))
    });
    body
}

/// A rational quadratic arc of up to half a turn, reparametrised by `grow`:
/// the same circle whatever `grow` is.
fn arc(from: f64, to: f64, radius: f64, z: f64, grow: f64) -> ([Point3; 3], [f64; 3]) {
    let (half, mid) = (0.5 * (to - from), 0.5 * (to + from));
    let far = radius / half.cos();
    (
        [
            p(radius * from.cos(), radius * from.sin(), z),
            p(far * mid.cos(), far * mid.sin(), z),
            p(radius * to.cos(), radius * to.sin(), z),
        ],
        [1.0, half.cos() * grow, grow * grow],
    )
}

/// A round bar whose wall is stored as splines: four arcs, each with weights
/// growing by `grow` along it, over the knot span `span`.
fn spline_bar(topo: &mut Topology, radius: f64, height: f64, grow: f64, span: f64) -> Body {
    let levels = [-0.5 * height, 0.5 * height];
    let knots = vec![0.0, 0.0, 0.0, span, span, span];
    let corner = |k: usize| [0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2][k % 4];
    let rows = levels
        .map(|z| [0, 1, 2, 3].map(|k| arc(corner(k), corner(k) + FRAC_PI_2, radius, z, grow)));
    let vertices = rows.map(|row| row.map(|(net, _)| topo.add_vertex(Vertex::new(net[0], 1e-7))));
    let rims = [0, 1].map(|l| {
        [0, 1, 2, 3].map(|k| {
            let (net, weights) = rows[l][k];
            let curve = NurbsCurve::new(2, knots.clone(), net.to_vec(), weights.to_vec()).unwrap();
            let ends = (vertices[l][k], vertices[l][(k + 1) % 4]);
            let mut edge = Edge::new(ends.0, ends.1, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0.0, span)));
            topo.add_edge(edge)
        })
    });
    let posts = [0, 1, 2, 3]
        .map(|k| topo.add_edge(Edge::new(vertices[0][k], vertices[1][k], EdgeCurve::Line)));
    let mut faces = Vec::new();
    for k in 0..4 {
        let (low, high) = (rows[0][k], rows[1][k]);
        let surface = NurbsSurface::new(
            2,
            1,
            knots.clone(),
            vec![0.0, 0.0, 1.0, 1.0],
            (0..3).map(|i| vec![low.0[i], high.0[i]]).collect(),
            (0..3).map(|i| vec![low.1[i], high.1[i]]).collect(),
        )
        .unwrap();
        let run = vec![
            OrientedEdge::new(rims[0][k], true),
            OrientedEdge::new(posts[(k + 1) % 4], true),
            OrientedEdge::new(rims[1][k], false),
            OrientedEdge::new(posts[k], false),
        ];
        let wire = topo.add_wire(Wire::new(run, true).unwrap());
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface))));
    }
    for (l, way) in [(0, false), (1, true)] {
        let mut run = rims[l].map(|e| OrientedEdge::new(e, way)).to_vec();
        if !way {
            run.reverse();
        }
        let wire = topo.add_wire(Wire::new(run, true).unwrap());
        let sign = if way { 1.0 } else { -1.0 };
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, sign),
            d: sign * levels[l],
        };
        faces.push(topo.add_face(Face::new(wire, vec![], surface)));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    Body {
        solid: topo.add_solid(Solid::new(shell, vec![])),
        out: Box::new(move |q| {
            let side = (q.x().hypot(q.y()) - radius).max(0.0);
            side.hypot((q.z().abs() - 0.5 * height).max(0.0))
        }),
    }
}

/// The charts of every curved face turned about their axis: their seams lie
/// elsewhere, the geometry is the same.
fn turn_charts(topo: &mut Topology, solid: SolidId, angle: f64) {
    for id in solid_faces(topo, solid).unwrap() {
        let turn = |x: Vec3, y: Vec3| x * angle.cos() + y * angle.sin();
        let face = topo.face_mut(id).unwrap();
        let surface = match face.surface() {
            FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => continue,
            FaceSurface::Cylinder(c) => FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(
                    c.origin(),
                    c.axis(),
                    c.radius(),
                    turn(c.x_axis(), c.y_axis()),
                )
                .unwrap(),
            ),
            FaceSurface::Cone(c) => FaceSurface::Cone(
                ConicalSurface::with_ref_dir(
                    c.apex(),
                    c.axis(),
                    c.half_angle(),
                    turn(c.x_axis(), c.y_axis()),
                )
                .unwrap(),
            ),
            FaceSurface::Sphere(c) => FaceSurface::Sphere(
                SphericalSurface::with_axis(
                    c.center(),
                    c.radius(),
                    Vec3::new(angle.sin(), 0.6 * angle.cos(), 0.8 * angle.cos()),
                )
                .unwrap(),
            ),
            FaceSurface::Torus(c) => FaceSurface::Torus(
                ToroidalSurface::with_axis_and_ref_dir(
                    c.center(),
                    c.major_radius(),
                    c.minor_radius(),
                    c.z_axis(),
                    turn(c.x_axis(), c.y_axis()),
                )
                .unwrap(),
            ),
        };
        face.set_surface(surface);
    }
}

/// Every edge of the solid cut in two at `share` of its range.
fn split_edges(topo: &mut Topology, solid: SolidId, share: f64) {
    let faces = solid_faces(topo, solid).unwrap();
    let wires = |topo: &Topology, id| -> Vec<WireId> {
        let face = topo.face(id).unwrap();
        std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect()
    };
    let mut halves: Vec<(EdgeId, EdgeId, EdgeId)> = Vec::new();
    for &face in &faces {
        for wire in wires(topo, face) {
            for used in topo.wire(wire).unwrap().edges().to_vec() {
                let id = used.edge();
                if halves.iter().any(|h| h.0 == id) {
                    continue;
                }
                let edge = topo.edge(id).unwrap().clone();
                let (a, b) = (
                    topo.vertex(edge.start()).unwrap().point(),
                    topo.vertex(edge.end()).unwrap().point(),
                );
                let (t0, t1) = edge.strict_domain().unwrap();
                let t = t0 + (t1 - t0) * share;
                let line = matches!(edge.curve(), EdgeCurve::Line);
                if line && (a - b).length() == 0.0 {
                    continue;
                }
                let at = edge.curve().evaluate_with_endpoints(t, a, b);
                let mid = topo.add_vertex(Vertex::new(at, 1e-7));
                let mut first = Edge::new(edge.start(), mid, edge.curve().clone());
                let mut second = Edge::new(mid, edge.end(), edge.curve().clone());
                if !line {
                    first.set_trim(Some((t0, t)));
                    second.set_trim(Some((t, t1)));
                }
                let first = topo.add_edge(first);
                halves.push((id, first, topo.add_edge(second)));
            }
        }
        for wire in wires(topo, face) {
            let mut run = Vec::new();
            for used in topo.wire(wire).unwrap().edges() {
                let way = used.is_forward();
                match halves.iter().find(|h| h.0 == used.edge()) {
                    None => run.push(*used),
                    Some(&(_, a, b)) => {
                        let pair = if way { [a, b] } else { [b, a] };
                        run.extend(pair.map(|e| OrientedEdge::new(e, way)));
                    }
                }
            }
            topo.replace_boundary_wire(wire, Wire::new(run, true).unwrap())
                .unwrap();
        }
    }
}

/// Both orders, the distance and its witnesses.
fn check(topo: &Topology, a: &Body, b: &Body, expected: (f64, f64), tol: f64, what: &str) {
    for (first, second, order) in [(a, b, "a b"), (b, a, "b a")] {
        let hit = material_distance(topo, first.solid, second.solid)
            .unwrap_or_else(|e| panic!("{what} ({order}): refused: {e}"));
        assert!(
            hit.distance >= expected.0 - tol && hit.distance <= expected.1 + tol,
            "{what} ({order}): distance {} against {expected:?}",
            hit.distance
        );
        let apart = (hit.point_b - hit.point_a).length();
        assert!(
            (apart - hit.distance).abs() <= tol,
            "{what} ({order}): witnesses {apart} apart for distance {}",
            hit.distance
        );
        let off = ((first.out)(hit.point_a), (second.out)(hit.point_b));
        assert!(
            off.0 <= tol && off.1 <= tol,
            "{what} ({order}): witnesses off their bodies by {off:?}"
        );
    }
}

/// A builder at a scale, and the distance at scale one.
type Pair = fn(&mut Topology, f64) -> (Body, Body);

/// `s` is the body's own scale: the builders take their sizes times `s`.
fn scenes(name: &str, gap: f64, build: Pair) {
    let turn = Mat4::rotation_z(0.7) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
    for (s, shift) in [
        (1.0, None),
        (0.1, Some(Vec3::new(3.0, -2.0, 1.0))),
        (10.0, Some(Vec3::new(300.0, -200.0, 100.0))),
        (1.0, Some(Vec3::new(-1e4, 3e4, 2e4))),
        (1.0, Some(Vec3::new(1e6, -3e5, 7e5))),
    ] {
        let mut topo = Topology::new();
        let (mut a, mut b) = build(&mut topo, s);
        let far = if let Some(d) = shift {
            let m = Mat4::translation(d.x(), d.y(), d.z()) * turn;
            a = a.moved(&mut topo, m);
            b = b.moved(&mut topo, m);
            d.length()
        } else {
            0.0
        };
        let what = format!("{name}, scale {s}, {far} out");
        // The accuracy, and the rounding of the stored coordinates.
        let tol = 2.5e-8 + 1e-9 * s + 64.0 * f64::EPSILON * far;
        check(&topo, &a, &b, (gap * s, gap * s), tol, &what);
    }
}

#[test]
fn rings_and_rods_measure_their_closed_forms() {
    // The minimum is a whole circle.
    scenes("a rod up the middle of a ring", 0.75, |t, s| {
        (ring(t, 2.0 * s, 0.5 * s), rod(t, 0.75 * s, 3.0 * s))
    });
    scenes("a rod off the middle of a ring", 0.45, |t, s| {
        let bar = rod(t, 0.75 * s, 3.0 * s).at(t, 0.0, 0.3 * s, 0.0);
        (ring(t, 2.0 * s, 0.5 * s), bar)
    });
    // The second centre circle comes nearest where the first pierces its
    // plane, 0.2 off its centre.
    scenes("linked rings", 0.45, |t, s| {
        let turn = Mat4::translation(2.2 * s, 0.0, 0.0) * Mat4::rotation_x(FRAC_PI_2);
        let other = ring(t, 1.2 * s, 0.25 * s).moved(t, turn);
        (ring(t, 2.0 * s, 0.3 * s), other)
    });
    // The tube's centre against a ruling of the spike.
    scenes(
        "a spike through a ring",
        3.2 / 10.96_f64.sqrt() - 0.4,
        |t, s| {
            let cone = spike(t, 1.4 * s, 3.0 * s).at(t, 0.0, 0.0, -s);
            (ring(t, 2.0 * s, 0.4 * s), cone)
        },
    );
}

#[test]
fn holes_and_trims_hide_the_carriers_nearest_points() {
    // The ball hangs over the hole: its nearest point of the plate is on the
    // rim, not under its centre.
    scenes("a ball over a hole", 0.9_f64.hypot(0.5) - 0.9, |t, s| {
        let top = ball(t, 0.9 * s).at(t, 0.1 * s, 0.0, 1.4 * s);
        (plate(t, [4.0 * s, 4.0 * s, s], 0.6 * s), top)
    });
    scenes("a ring in a hole", 0.2, |t, s| {
        let inner = ring(t, 0.7 * s, 0.2 * s).at(t, 0.1 * s, 0.0, 0.1 * s);
        (plate(t, [4.0 * s, 4.0 * s, s], 1.2 * s), inner)
    });
    // Half a ring: the ball sits where the other half was.
    scenes("a ball over the cut of half a ring", 0.5, |t, s| {
        let whole = ring(t, 2.0 * s, 0.3 * s);
        let tool = block(t, [8.0 * s, 4.0 * s, 4.0 * s]).at(t, 0.0, 2.0 * s, 0.0);
        let half = whole.cut(t, tool, BooleanOp::Cut);
        (half, ball(t, 0.3 * s).at(t, 2.0 * s, 0.8 * s, 0.0))
    });
}

#[test]
fn nested_bodies_are_contained_or_clear_of_their_void() {
    scenes("a ring in a block", 0.0, |t, s| {
        (
            block(t, [6.0 * s, 6.0 * s, 6.0 * s]),
            ring(t, 1.2 * s, 0.4 * s),
        )
    });
    // The void's walls are 2 out and its floor 1: the tube passes the walls
    // by 0.4 and the floor by 0.6.
    scenes("a ring in a void", 0.4, |t, s| {
        let mut hollow = block(t, [6.0 * s, 6.0 * s, 6.0 * s]);
        let void = block(t, [4.0 * s, 4.0 * s, 2.0 * s]);
        hollow = hollow.cut(t, void, BooleanOp::Cut);
        (hollow, ring(t, 1.2 * s, 0.4 * s))
    });
}

#[test]
fn crossing_and_touching_bodies_measure_zero() {
    scenes("a rod through a tube", 0.0, |t, s| {
        let bar = rod(t, 0.2 * s, 3.0 * s).at(t, 2.0 * s, 0.1 * s, 0.0);
        (ring(t, 2.0 * s, 0.5 * s), bar)
    });
    scenes("a spike into a drilled plate", 0.0, |t, s| {
        let cone = spike(t, s, 2.0 * s).at(t, 1.0 * s, 0.4 * s, 0.3 * s);
        (plate(t, [4.0 * s, 4.0 * s, s], 0.6 * s), cone)
    });
    // Flush with the wall of a pocket and sunk into its floor: they are found
    // to meet on the wall, and the overlap is elsewhere.
    scenes("a post sunk into the floor of its pocket", 0.0, |t, s| {
        let hole = rod(t, s, 4.0 * s).at(t, 0.0, 0.0, 2.5 * s);
        let slab = block(t, [6.0 * s, 6.0 * s, 3.0 * s]);
        let mut body = slab.cut(t, hole, BooleanOp::Cut);
        body.out = Box::new(move |q| {
            let [x, y, z] = [q.x().abs(), q.y().abs(), q.z().abs()];
            let out = (x - 3.0 * s).max(y - 3.0 * s).max(z - 1.5 * s).max(0.0);
            let hole = (s - q.x().hypot(q.y())).min(q.z() - 0.5 * s);
            out.max(hole)
        });
        (body, rod(t, s, 4.0 * s).at(t, 0.0, 0.0, 1.5 * s))
    });
}

#[test]
fn contact_is_zero_or_refused_never_a_gap() {
    // Touching along a circle and at a circle's points, with no point the
    // two are proven to share.
    let turn = Mat4::translation(37.0, -12.5, 8.25) * Mat4::rotation_x(0.61);
    for motion in [Mat4::identity(), turn] {
        let mut topo = Topology::new();
        let loop_ = ring(&mut topo, 2.0, 0.5).moved(&mut topo, motion);
        let bar = rod(&mut topo, 1.5, 3.0).moved(&mut topo, motion);
        let lower = block(&mut topo, [8.0, 8.0, 1.0])
            .at(&mut topo, 0.0, 0.0, -1.0)
            .moved(&mut topo, motion);
        for other in [&bar, &lower] {
            for (a, b) in [(&loop_, other), (other, &loop_)] {
                if let Ok(hit) = material_distance(&topo, a.solid, b.solid) {
                    assert!(hit.distance <= 0.0, "{hit:?}");
                }
                if let Ok((_, gap)) = solid_interference(&topo, a.solid, b.solid) {
                    assert!(gap <= 0.0, "{gap}");
                }
            }
        }
    }
}

#[test]
fn near_contacts_keep_their_gaps() {
    for gap in [1e-2, 1e-4, 1e-6, 2e-7] {
        let mut topo = Topology::new();
        let loop_ = ring(&mut topo, 2.0, 0.5);
        let bar = rod(&mut topo, 1.5 - gap, 3.0);
        let what = format!("a rod {gap} inside a ring");
        check(&topo, &loop_, &bar, (gap, gap), 3e-8, &what);
        let flat = plate(&mut topo, [4.0, 4.0, 1.0], 0.6);
        // Under the middle of the plate's solid part, and under its rim.
        let low = ball(&mut topo, 0.7).at(&mut topo, 1.2, 0.3, -1.2 - gap);
        let what = format!("a ball {gap} under a plate");
        check(&topo, &flat, &low, (gap, gap), 3e-8, &what);
    }
    // Below the accuracy the answer may be refused, never read as contact.
    for gap in [1e-8, 1e-9, 1e-11] {
        let mut topo = Topology::new();
        let loop_ = ring(&mut topo, 2.0, 0.5);
        let bar = rod(&mut topo, 1.5 - gap, 3.0);
        if let Ok(hit) = material_distance(&topo, loop_.solid, bar.solid) {
            assert!(
                hit.distance > 0.0 && (hit.distance - gap).abs() <= 2.6e-8,
                "gap {gap} read {}",
                hit.distance
            );
        }
    }
}

#[test]
fn splines_with_uneven_weights_measure_the_round_bar() {
    // `grow` 1e3 puts nearly all of an arc in a thousandth of its range.
    for (grow, span) in [(1.0, 1.0), (7.0, 1e-3), (0.02, 40.0), (1e3, 1e4)] {
        let mut topo = Topology::new();
        let bar = spline_bar(&mut topo, 1.0, 3.0, grow, span);
        let loop_ = ring(&mut topo, 2.0, 0.3).at(&mut topo, 0.2, 0.1, 0.4);
        let gap = 0.7 - 0.2_f64.hypot(0.1);
        let what = format!("weights {grow}, span {span}, a ring");
        check(&topo, &bar, &loop_, (gap, gap), 5e-8, &what);
        let side = ball(&mut topo, 0.5).at(&mut topo, 1.2, -1.6, 0.3);
        let what = format!("weights {grow}, span {span}, a ball");
        check(&topo, &bar, &side, (0.5, 0.5), 5e-8, &what);
        // Containment is left open where the weights run over 1e6.
        if grow > 100.0 {
            continue;
        }
        let inner = ball(&mut topo, 0.2).at(&mut topo, 0.3, 0.1, 0.0);
        let what = format!("weights {grow}, span {span}, a ball inside");
        check(&topo, &bar, &inner, (0.0, 0.0), 1e-12, &what);
    }
}

/// Equal rims face to face are nearest all the way round.
#[test]
fn stacked_spline_bars_measure_the_gap_between_their_caps() {
    let turn = Mat4::rotation_z(0.7) * Mat4::rotation_y(-1.1) * Mat4::rotation_x(0.4);
    for (grow, span) in [(1.0, 1.0), (7.0, 1e-3), (0.02, 40.0)] {
        for (gap, far) in [(0.5, 0.0), (1e-6, 0.0), (0.5, 1e4), (1e-6, 1e4)] {
            let mut topo = Topology::new();
            let place = Mat4::translation(far, -far, 0.5 * far) * turn;
            let low = spline_bar(&mut topo, 1.0, 3.0, grow, span).moved(&mut topo, place);
            let high = spline_bar(&mut topo, 1.0, 2.0, grow, span);
            let lift = Mat4::translation(0.0, 0.0, 2.5 + gap);
            let high = high.moved(&mut topo, place * lift);
            let what = format!("weights {grow}, span {span}, {gap} apart, {far} out");
            check(&topo, &low, &high, (gap, gap), 5e-8, &what);
        }
    }
}

#[test]
fn turned_seams_and_split_edges_change_nothing() {
    for angle in [-2.9, -1.3, 0.4, 2.2] {
        let mut topo = Topology::new();
        let flat = plate(&mut topo, [4.0, 4.0, 1.0], 0.6);
        let top = ball(&mut topo, 0.9).at(&mut topo, 0.1, 0.0, 1.4);
        let loop_ = ring(&mut topo, 2.0, 0.5).at(&mut topo, 0.0, 0.0, 9.0);
        let cone = spike(&mut topo, 1.0, 3.0).at(&mut topo, 0.0, 0.0, 7.5);
        // The tube's centre against a ruling, as above.
        let reach = (1.0 * 3.0 + 1.5) / 10_f64.sqrt() - 0.5;
        for share in [None, Some(0.37), Some(1e-3)] {
            for body in [&flat, &top, &loop_, &cone] {
                turn_charts(&mut topo, body.solid, angle);
                if let Some(share) = share {
                    split_edges(&mut topo, body.solid, share);
                }
            }
            let what = format!("seams at {angle}, split {share:?}");
            let gap = 0.9_f64.hypot(0.5) - 0.9;
            check(&topo, &flat, &top, (gap, gap), 3e-8, &what);
            check(&topo, &loop_, &cone, (reach, reach), 3e-8, &what);
        }
    }
}

/// A lens of two balls split by one ball's own great circle. A chart line
/// through that face may enter and leave it within one box of its boundary;
/// read as no crossing, that proved a point off the face and measured the
/// gap to the rest of the sphere.
#[test]
fn a_lens_is_measured_to_its_own_faces() {
    let (big, small) = (0.57, 0.32);
    let mut state = 7_u64;
    let mut split = 0;
    for k in 0..60 {
        let mut angle = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            #[allow(clippy::cast_precision_loss)]
            let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
            TAU * unit - PI
        };
        let mut topo = Topology::new();
        let a = ball(&mut topo, big);
        let turn = Mat4::rotation_x(angle()) * Mat4::rotation_y(angle());
        let b = ball(&mut topo, small);
        let b = b.moved(&mut topo, Mat4::translation(0.0, 0.0, 0.8) * turn);
        // A great circle that misses the lens leaves two faces, which the
        // boolean refuses.
        let Ok(solid) = boolean(&mut topo, BooleanOp::Intersect, a.solid, b.solid) else {
            continue;
        };
        split += 1;
        let lens = Body {
            solid,
            out: Box::new(move |q| (a.out)(q).max((b.out)(q))),
        };
        let tilt = angle();
        let lens = lens.moved(&mut topo, Mat4::rotation_x(tilt));
        // How far the lens reaches along +z after the tilt: the support of
        // each ball where its extreme point is in the other, else the rim's.
        let (n, side) = (tilt.cos(), tilt.sin().abs());
        let height = (0.8 * 0.8 + big * big - small * small) / 1.6;
        let rim = (big * big - height * height).sqrt();
        let reach = if big * n >= height {
            big
        } else if small * n <= height - 0.8 {
            0.8 * n + small
        } else {
            height * n + rim * side
        };
        let gap = 1e-3;
        let lid = block(&mut topo, [3.0, 3.0, 1.0]).at(&mut topo, 0.1, 0.2, reach + gap + 0.5);
        check(&topo, &lens, &lid, (gap, gap), 1e-7, &format!("lens {k}"));
    }
    assert!(split >= 20, "only {split} lenses built");
}

/// Half a rod whose chart is cut anywhere. Planes are read against a ruling
/// drawn where the chart is cut; on the missing half it is no part of the
/// body.
#[test]
fn a_missing_half_offers_no_ruling() {
    for k in 0..12_u8 {
        let mut topo = Topology::new();
        let tool = block(&mut topo, [2.0, 4.0, 4.0]).at(&mut topo, -1.0, 0.0, 0.0);
        let bar = rod(&mut topo, 0.5, 0.4);
        let half = bar.cut(&mut topo, tool, BooleanOp::Cut);
        turn_charts(&mut topo, half.solid, f64::from(k) * PI / 6.0);
        // A block standing where the missing half was, its top across the middle of
        // the missing wall. Its side is 0.2 off the origin along `n`, tilted both
        // ways, and the cut face, a rectangle on x = 0, reaches a lower
        // corner towards it.
        let turn = Mat4::rotation_z(0.02) * Mat4::rotation_y(-0.03);
        let n = turn.mul_point(p(-1.0, 0.0, 0.0));
        let gap = 0.2 - 0.5 * n.y().abs() + 0.2 * n.z();
        let side = block(&mut topo, [3.0, 4.0, 3.0]);
        let side = side.moved(&mut topo, turn * Mat4::translation(-1.7, 0.0, -1.47));
        let what = format!("chart cut at {k} twelfths");
        check(&topo, &half, &side, (gap, gap), 3e-8, &what);
    }
}

/// A patch of a boundary: its map from the unit square, how fast the map
/// moves (over the square's half diagonal), and which cells may be dropped
/// as off the trim, by centre and radius.
struct Patch {
    map: Box<dyn Fn(f64, f64) -> Point3>,
    speed: f64,
    off: Box<dyn Fn(Point3, f64) -> bool>,
}

/// The minimum of `reach`, a distance function (it moves no faster than its
/// argument), over the patches, to within `width`.
fn bracket(patches: &[Patch], reach: &dyn Fn(Point3) -> f64, width: f64) -> (f64, f64) {
    let mut best = f64::INFINITY;
    let mut cells: Vec<(usize, f64, f64, f64)> =
        (0..patches.len()).map(|k| (k, 0.5, 0.5, 0.5)).collect();
    loop {
        let mut low = f64::INFINITY;
        let mut bounds = Vec::with_capacity(cells.len());
        for &(k, u, v, h) in &cells {
            let at = (patches[k].map)(u, v);
            let radius = patches[k].speed * h;
            if (patches[k].off)(at, radius) {
                bounds.push(f64::INFINITY);
                continue;
            }
            let d = reach(at);
            if !(patches[k].off)(at, 0.0) {
                best = best.min(d);
            }
            low = low.min(d - radius);
            bounds.push(d - radius);
        }
        // A common point: nothing is nearer.
        if best == 0.0 || best - low <= width {
            return (low, best);
        }
        cells = cells
            .iter()
            .zip(&bounds)
            .filter(|&(_, &bound)| bound < best)
            .flat_map(|(&(k, u, v, h), _)| {
                let q = 0.5 * h;
                [(-q, -q), (q, -q), (-q, q), (q, q)].map(|(x, y)| (k, u + x, v + y, q))
            })
            .collect();
    }
}

/// The boundary of [`plate`] with half sides `d`: top, bottom, walls, hole.
fn plate_patches(d: [f64; 3], hole: f64) -> Vec<Patch> {
    let mut patches = Vec::new();
    let d = d.map(|x| 0.5 * x);
    for (axis, sign) in [
        (0, 1.0),
        (1, 1.0),
        (2, 1.0),
        (0, -1.0),
        (1, -1.0),
        (2, -1.0),
    ] {
        let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
        patches.push(Patch {
            map: Box::new(move |u, v| {
                let mut c = [0.0; 3];
                c[axis] = sign * d[axis];
                c[i] = (2.0 * u - 1.0) * d[i];
                c[j] = (2.0 * v - 1.0) * d[j];
                p(c[0], c[1], c[2])
            }),
            speed: 2.0 * d[i].hypot(d[j]),
            off: Box::new(move |q, r| axis == 2 && q.x().hypot(q.y()) + r < hole),
        });
    }
    patches.push(Patch {
        map: Box::new(move |u, v| {
            let (sin, cos) = (TAU * u).sin_cos();
            p(hole * cos, hole * sin, (2.0 * v - 1.0) * d[2])
        }),
        speed: (TAU * hole).hypot(2.0 * d[2]),
        off: Box::new(|_, _| false),
    });
    patches
}

#[test]
fn an_independent_oracle_brackets_general_placements() {
    let size = [3.0, 2.4, 0.8];
    let hole = 0.7;
    let patches = plate_patches(size, hole);
    let mut state = 11_u64;
    let mut unit = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        #[allow(clippy::cast_precision_loss)]
        let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
        2.0 * unit - 1.0
    };
    let mut apart = 0;
    for k in 0..40 {
        let mut topo = Topology::new();
        let flat = plate(&mut topo, size, hole);
        let other = match k % 5 {
            0 => ring(&mut topo, 1.1, 0.3),
            1 => rod(&mut topo, 0.4, 2.0),
            2 => spike(&mut topo, 0.6, 1.5),
            3 => ring(&mut topo, 0.9, 0.15),
            _ => block(&mut topo, [0.8, 0.5, 1.6]),
        };
        let turn = Mat4::rotation_x(PI * unit())
            * Mat4::rotation_y(PI * unit())
            * Mat4::rotation_z(PI * unit());
        let shift = Mat4::translation(1.8 * unit(), 1.8 * unit(), 1.8 * unit());
        let other = other.moved(&mut topo, shift * turn);
        // Both boundaries' distance to the other body's material; no body
        // here fits inside the plate.
        let (low, high) = bracket(&patches, &*other.out, 1e-4);
        let what = format!("placement {k}");
        if high > 0.0 {
            apart += 1;
            let hit = material_distance(&topo, flat.solid, other.solid).unwrap();
            let shut = (hit.distance >= low - 1e-7) && (hit.distance <= high + 1e-7);
            assert!(shut, "{what}: {} against {low}..{high}", hit.distance);
            assert!((other.out)(hit.point_b) <= 1e-7, "{what}: witness off");
            let on = (flat.out)(hit.point_a);
            assert!(on <= 1e-7, "{what}: witness off the plate by {on}");
        } else {
            check(&topo, &flat, &other, (0.0, 0.0), 1e-7, &what);
        }
    }
    assert!((8..36).contains(&apart), "{apart} of the placements apart");
}

#[test]
fn point_batches_keep_their_order_over_a_drilled_plate() {
    for (s, far) in [(1.0, 0.0), (0.1, 5.0), (10.0, 1e5)] {
        let mut topo = Topology::new();
        let move_ = Mat4::translation(far, -far, 0.5 * far) * Mat4::rotation_x(0.6);
        let flat = plate(&mut topo, [4.0 * s, 4.0 * s, s], 0.6 * s).moved(&mut topo, move_);
        let cases = [
            // Over the hole, in it, in the material, on a face, off a side.
            (p(0.1, 0.0, 1.4), 0.9_f64.hypot(0.5)),
            (p(0.0, 0.2, 0.1), 0.4),
            (p(1.3, 0.4, 0.2), 0.0),
            (p(1.0, 0.0, 0.5), 0.0),
            (p(3.0, 0.0, -0.1), 1.0),
            (p(0.0, 0.0, -2.5), 2.0_f64.hypot(0.6)),
        ];
        let points: Vec<_> = cases
            .iter()
            .map(|(q, _)| move_.mul_point(p(q.x() * s, q.y() * s, q.z() * s)))
            .collect();
        let hits = points_to_material_distance(&topo, &points, flat.solid).unwrap();
        for ((hit, query), (q, gap)) in hits.iter().zip(&points).zip(&cases) {
            let tol = 3e-8 + 1e-9 * s;
            assert!(
                (hit.distance - gap * s).abs() <= tol,
                "{q:?} at scale {s}: {} against {}",
                hit.distance,
                gap * s
            );
            assert!((hit.point_a - *query).length() <= tol);
            assert!(((hit.point_b - *query).length() - hit.distance).abs() <= tol);
            assert!((flat.out)(hit.point_b) <= tol);
        }
    }
}

#[test]
fn interference_reads_a_certified_gap() {
    let mut topo = Topology::new();
    let loop_ = ring(&mut topo, 2.0, 0.5);
    let bar = rod(&mut topo, 0.75, 3.0).at(&mut topo, 0.0, 0.3, 0.0);
    for (a, b) in [(&loop_, &bar), (&bar, &loop_)] {
        let (volume, gap) = solid_interference(&topo, a.solid, b.solid).unwrap();
        assert!(volume.to_bits() == 0 && (gap - 0.45).abs() < 3e-8, "{gap}");
    }
}

/// The ring and rod of the first test, spoiled by `spoil`, are refused.
fn refused(what: &str, spoil: impl Fn(&mut Topology, SolidId, SolidId) -> (SolidId, SolidId)) {
    let mut topo = Topology::new();
    let loop_ = ring(&mut topo, 2.0, 0.5);
    let bar = rod(&mut topo, 0.75, 3.0).at(&mut topo, 0.0, 0.3, 0.0);
    assert!(material_distance(&topo, loop_.solid, bar.solid).is_ok());
    let (a, b) = spoil(&mut topo, loop_.solid, bar.solid);
    for (a, b) in [(a, b), (b, a)] {
        if let Ok(hit) = material_distance(&topo, a, b) {
            panic!("{what}: answered {}", hit.distance);
        }
    }
}

/// A square bar standing on its corner profile, 2 across and 3 high. Each of
/// its two walls is one patch of degree one folded along a corner, running
/// past both rims by `over`.
fn folded_bar(topo: &mut Topology, over: f64) -> SolidId {
    let corners = [(0.0, -1.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)];
    let levels = [-1.5, 1.5];
    let at = |k: usize, z: f64| p(corners[k % 4].0, corners[k % 4].1, z);
    let knots = vec![0.0, 0.0, 0.5, 1.0, 1.0];
    let row = |k: usize, z: f64| vec![at(k, z), at(k + 1, z), at(k + 2, z)];
    let vertices = levels.map(|z| [0, 2].map(|k| topo.add_vertex(Vertex::new(at(k, z), 1e-7))));
    let rims = [0, 1].map(|l| {
        [0, 1].map(|w| {
            let curve =
                NurbsCurve::new(1, knots.clone(), row(2 * w, levels[l]), vec![1.0; 3]).unwrap();
            let ends = (vertices[l][w], vertices[l][1 - w]);
            let mut edge = Edge::new(ends.0, ends.1, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0.0, 1.0)));
            topo.add_edge(edge)
        })
    });
    let posts =
        [0, 1].map(|w| topo.add_edge(Edge::new(vertices[0][w], vertices[1][w], EdgeCurve::Line)));
    let mut faces = Vec::new();
    for w in 0..2 {
        let (low, high) = (row(2 * w, -1.5 - over), row(2 * w, 1.5 + over));
        let net = low.into_iter().zip(high).map(|(a, b)| vec![a, b]).collect();
        let ends = vec![0.0, 0.0, 1.0, 1.0];
        let surface =
            NurbsSurface::new(1, 1, knots.clone(), ends, net, vec![vec![1.0; 2]; 3]).unwrap();
        let run = vec![
            OrientedEdge::new(rims[0][w], true),
            OrientedEdge::new(posts[1 - w], true),
            OrientedEdge::new(rims[1][w], false),
            OrientedEdge::new(posts[w], false),
        ];
        let wire = topo.add_wire(Wire::new(run, true).unwrap());
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface))));
    }
    for (l, sign) in [(0, -1.0), (1, 1.0)] {
        let order = if l == 0 { [1, 0] } else { [0, 1] };
        let run = order
            .map(|w| OrientedEdge::new(rims[l][w], l == 1))
            .to_vec();
        let wire = topo.add_wire(Wire::new(run, true).unwrap());
        let normal = Vec3::new(0.0, 0.0, sign);
        let surface = FaceSurface::Plane { normal, d: 1.5 };
        faces.push(topo.add_face(Face::new(wire, vec![], surface)));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// A wall trimmed inside its patch bounds the distance but offers no point.
/// The search halved its cells until rounding ruled out the nearest pair, and
/// the distance to a point of the rim came out as the answer.
#[test]
fn a_wall_with_an_unread_trim_is_never_passed_over() {
    for k in 0..12_u8 {
        let angle = 0.37 * f64::from(k) - 1.9;
        let turn = Mat4::rotation_x(angle) * Mat4::rotation_z(1.3 * angle);
        for over in [0.0, 0.5] {
            let mut topo = Topology::new();
            let bar = folded_bar(&mut topo, over);
            // A cube turned to face the bar's corner with an edge that
            // crosses it 0.3 off.
            let cube = block(&mut topo, [0.8; 3]).solid;
            let place = Mat4::translation(1.3 + 0.8 * FRAC_1_SQRT_2, 0.0, 0.1)
                * Mat4::rotation_x(0.4 + 0.1 * f64::from(k))
                * Mat4::rotation_y(0.5 * FRAC_PI_2);
            transform_solid(&mut topo, bar, &turn).unwrap();
            transform_solid(&mut topo, cube, &(turn * place)).unwrap();
            for (a, b) in [(bar, cube), (cube, bar)] {
                let what = format!("turned {angle}, {over} past the rims");
                match material_distance(&topo, a, b) {
                    Ok(hit) => {
                        assert!(
                            (hit.distance - 0.3).abs() < 3e-8,
                            "{what}: {}",
                            hit.distance
                        );
                    }
                    Err(e) => assert!(over > 0.0, "{what}: {e}"),
                }
            }
        }
    }
}

#[test]
fn unproven_bodies_stay_refused() {
    refused("an open rod", |topo, a, b| {
        let faces = solid_faces(topo, b).unwrap();
        let shell = topo.add_shell(Shell::new(faces[1..].to_vec()).unwrap());
        (a, topo.add_solid(Solid::new(shell, vec![])))
    });
    // The rims stand 1e-6 inside the wall they bound.
    refused("a wall off its rims", |topo, a, b| {
        for id in solid_faces(topo, b).unwrap() {
            let face = topo.face_mut(id).unwrap();
            if let FaceSurface::Cylinder(c) = face.surface() {
                let wide =
                    CylindricalSurface::with_ref_dir(c.origin(), c.axis(), 0.75 + 1e-6, c.x_axis());
                let wide = FaceSurface::Cylinder(wide.unwrap());
                face.set_surface(wide);
            }
        }
        (a, b)
    });
    // Coordinates there are stored to no better than 1e-7.
    refused("turned and 1e9 out", |topo, a, b| {
        let m = Mat4::translation(1e9, -3e8, 7e8) * Mat4::rotation_x(0.4) * Mat4::rotation_y(1.1);
        for solid in [a, b] {
            transform_solid(topo, solid, &m).unwrap();
        }
        (a, b)
    });
}

/// A unit cube on `[0, 1]³` with a notch 0.2 deep in its wall on `y = 0`,
/// between x = 0.02 and 0.04. One spline edge runs the notched profile at
/// each level, over a sliver of its knots.
fn notched_cube(topo: &mut Topology, depth: f64) -> SolidId {
    let profile = [
        (0.0, 0.0),
        (0.02, 0.0),
        (0.025, depth),
        (0.035, depth),
        (0.04, 0.0),
        (1.0, 0.0),
    ];
    let knots = vec![0.0, 0.0, 0.02, 0.025, 0.035, 0.04, 1.0, 1.0];
    cube_with_a_side(topo, 1, &knots, &profile)
}

/// A unit cube on `[0, 1]³` whose wall on `y = 0` has two hollows, 0.2 deep,
/// with `y = 3.2 x (1 - x) (1 - 2x)²`: one Bézier arc that is back on
/// `y = 0` at both its ends and its middle.
fn hollowed_cube(topo: &mut Topology) -> SolidId {
    let y = [0.0, 0.8, -3.2 / 3.0, 0.8, 0.0];
    let profile = [0, 1, 2, 3, 4].map(|k| (0.25 * f64::from(k), y[k as usize]));
    let knots = [[0.0; 5], [1.0; 5]].concat();
    cube_with_a_side(topo, 4, &knots, &profile)
}

/// A unit cube on `[0, 1]³` whose wall on `y = 0` follows a spline from
/// `x = 0` to 1. The caps are bilinear patches over the whole square, trimmed
/// by its edges.
fn cube_with_a_side(
    topo: &mut Topology,
    degree: usize,
    knots: &[f64],
    profile: &[(f64, f64)],
) -> SolidId {
    let count = profile.len();
    let profile = |z: f64| -> Vec<Point3> { profile.iter().map(|&(x, y)| p(x, y, z)).collect() };
    let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let levels = [0.0, 1.0];
    let vertices =
        levels.map(|z| corners.map(|(x, y)| topo.add_vertex(Vertex::new(p(x, y, z), 1e-7))));
    let rims = [0, 1].map(|l| {
        [0, 1, 2, 3].map(|k| {
            let ends = (vertices[l][k], vertices[l][(k + 1) % 4]);
            if k > 0 {
                return topo.add_edge(Edge::new(ends.0, ends.1, EdgeCurve::Line));
            }
            let curve =
                NurbsCurve::new(degree, knots.to_vec(), profile(levels[l]), vec![1.0; count]);
            let curve = EdgeCurve::NurbsCurve(curve.unwrap());
            let mut edge = Edge::new(ends.0, ends.1, curve);
            edge.set_trim(Some((0.0, 1.0)));
            topo.add_edge(edge)
        })
    });
    let posts = [0, 1, 2, 3]
        .map(|k| topo.add_edge(Edge::new(vertices[0][k], vertices[1][k], EdgeCurve::Line)));
    let mut faces = Vec::new();
    for k in 0..4 {
        let run = vec![
            OrientedEdge::new(rims[0][k], true),
            OrientedEdge::new(posts[(k + 1) % 4], true),
            OrientedEdge::new(rims[1][k], false),
            OrientedEdge::new(posts[k], false),
        ];
        let wire = topo.add_wire(Wire::new(run, true).unwrap());
        let surface = match k {
            0 => {
                let (low, high) = (profile(0.0), profile(1.0));
                let net = low.iter().zip(&high).map(|(a, b)| vec![*a, *b]).collect();
                let flat = vec![0.0, 0.0, 1.0, 1.0];
                let weights = vec![vec![1.0; 2]; count];
                let wall = NurbsSurface::new(degree, 1, knots.to_vec(), flat, net, weights);
                FaceSurface::Nurbs(wall.unwrap())
            }
            1 => plane(Vec3::new(1.0, 0.0, 0.0), 1.0),
            2 => plane(Vec3::new(0.0, 1.0, 0.0), 1.0),
            _ => plane(Vec3::new(-1.0, 0.0, 0.0), 0.0),
        };
        faces.push(topo.add_face(Face::new(wire, vec![], surface)));
    }
    for (l, up) in [(0, false), (1, true)] {
        let mut run = rims[l].map(|e| OrientedEdge::new(e, up)).to_vec();
        if !up {
            run.reverse();
        }
        let wire = topo.add_wire(Wire::new(run, true).unwrap());
        let z = levels[l];
        let mut net = vec![
            vec![p(0.0, 0.0, z), p(0.0, 1.0, z)],
            vec![p(1.0, 0.0, z), p(1.0, 1.0, z)],
        ];
        if !up {
            net.reverse();
        }
        let flat = vec![0.0, 0.0, 1.0, 1.0];
        let cap = NurbsSurface::new(1, 1, flat.clone(), flat, net, vec![vec![1.0; 2]; 2]);
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(cap.unwrap()))));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

fn plane(normal: Vec3, d: f64) -> FaceSurface {
    FaceSurface::Plane { normal, d }
}

#[test]
fn a_notch_in_a_sliver_of_an_edge_is_not_covered() {
    // Over the middle of the notch the nearest material is the edge of one
    // of its walls, which lean by 0.005 over 0.2.
    let gap = 0.5_f64.hypot(0.0075 / 1.0_f64.hypot(0.025));
    let query = p(0.03, 0.1, 1.5);
    let near = |read: f64, gap: f64| (read - gap).abs() <= 2.6e-8;
    let mut topo = Topology::new();
    let cube = notched_cube(&mut topo, 0.2);
    let dot = ball(&mut topo, 1e-3).at(&mut topo, 0.03, 0.1, 1.5);
    if let Ok(hits) = points_to_material_distance(&topo, &[query], cube) {
        assert!(near(hits[0].distance, gap), "{}", hits[0].distance);
    }
    for (a, b) in [(cube, dot.solid), (dot.solid, cube)] {
        if let Ok(hit) = material_distance(&topo, a, b) {
            assert!(near(hit.distance, gap - 1e-3), "{}", hit.distance);
        }
    }
    // The same edges with no notch do run round the whole patch.
    let cube = notched_cube(&mut topo, 0.0);
    let hits = points_to_material_distance(&topo, &[query], cube).unwrap();
    assert!(near(hits[0].distance, 0.5), "{}", hits[0].distance);
}

/// The same body with every weight of its splines times `factor`.
fn reweigh(topo: &mut Topology, solid: SolidId, factor: f64) {
    let mut seen: Vec<EdgeId> = Vec::new();
    for id in solid_faces(topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        let wires: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        if let FaceSurface::Nurbs(s) = face.surface().clone() {
            let weights = s.weights().iter();
            let weights = weights.map(|row| row.iter().map(|w| w * factor).collect());
            let same = NurbsSurface::new(
                s.degree_u(),
                s.degree_v(),
                s.knots_u().to_vec(),
                s.knots_v().to_vec(),
                s.control_points().to_vec(),
                weights.collect(),
            );
            let face = topo.face_mut(id).unwrap();
            face.set_surface(FaceSurface::Nurbs(same.unwrap()));
        }
        for wire in wires {
            for oe in topo.wire(wire).unwrap().edges().to_vec() {
                let id = oe.edge();
                let EdgeCurve::NurbsCurve(c) = topo.edge(id).unwrap().curve().clone() else {
                    continue;
                };
                if seen.contains(&id) {
                    continue;
                }
                seen.push(id);
                let weights = c.weights().iter().map(|w| w * factor).collect();
                let points = c.control_points().to_vec();
                let same = NurbsCurve::new(c.degree(), c.knots().to_vec(), points, weights);
                let edge = topo.edge_mut(id).unwrap();
                let trim = edge.trim();
                edge.set_curve(EdgeCurve::NurbsCurve(same.unwrap()));
                edge.set_trim(trim);
            }
        }
    }
}

const FACTORS: [f64; 8] = [1e-300, 1e-170, 1e-85, 1e-20, 1.0, 1e85, 1e170, 1e300];

/// One factor common to all weights of a spline moves none of its points, so
/// it changes no answer and no refusal.
#[test]
fn a_common_factor_of_the_weights_changes_nothing() {
    // Cubes with a notch, with hollows and with neither, and a round bar whose
    // wall and rims are rational, each against a ball and a point.
    let builds: [&dyn Fn(&mut Topology) -> SolidId; 4] = [
        &|topo| notched_cube(topo, 0.2),
        &hollowed_cube,
        &|topo| notched_cube(topo, 0.0),
        &|topo| spline_bar(topo, 0.75, 3.0, 1.0, FRAC_PI_2).solid,
    ];
    let slant = 0.5_f64.hypot(0.0075 / 1.0_f64.hypot(0.025));
    // Over a hollow, the distance across it to its rim.
    let across = (0..=2_000_000)
        .map(|k| {
            let x = 0.5e-6 * f64::from(k);
            let y = 3.2 * x * (1.0 - x) * (1.0 - 2.0 * x).powi(2);
            (x - 0.146).hypot(y - 0.1)
        })
        .fold(f64::INFINITY, f64::min);
    let scenes = [
        (p(0.03, 0.1, 1.5), slant),
        (p(0.146, 0.1, 1.5), 0.5_f64.hypot(across)),
        (p(0.03, 0.1, 1.5), 0.5),
        (p(1.5, 0.3, 0.2), 1.5_f64.hypot(0.3) - 0.75),
    ];
    for (k, (build, (query, gap))) in builds.iter().zip(scenes).enumerate() {
        let read = |factor: f64| {
            let mut topo = Topology::new();
            let body = build(&mut topo);
            reweigh(&mut topo, body, factor);
            let dot = ball(&mut topo, 1e-3).at(&mut topo, query.x(), query.y(), query.z());
            let hits = points_to_material_distance(&topo, &[query], body);
            [
                hits.ok().map(|h| h[0].distance),
                material_distance(&topo, body, dot.solid)
                    .ok()
                    .map(|h| h.distance + 1e-3),
                material_distance(&topo, dot.solid, body)
                    .ok()
                    .map(|h| h.distance + 1e-3),
            ]
        };
        let plain = read(1.0);
        assert!(k < 2 || plain.iter().all(Option::is_some), "{k}: {plain:?}");
        for factor in FACTORS {
            let found = read(factor);
            for (found, plain) in found.iter().zip(&plain) {
                assert_eq!(found.is_some(), plain.is_some(), "{k} times {factor}");
                if let Some(d) = found {
                    assert!(
                        (d - gap).abs() <= 2.6e-8,
                        "{k} times {factor}: {d}, not {gap}"
                    );
                }
            }
        }
    }
}

/// The whole torus as one exact biquadratic patch, about z.
fn rational_torus(t: &ToroidalSurface) -> NurbsSurface {
    let quarter = [1.0, FRAC_1_SQRT_2];
    // A unit circle's control polygon is the square round it.
    let square = [
        (1, 0),
        (1, 1),
        (0, 1),
        (-1, 1),
        (-1, 0),
        (-1, -1),
        (0, -1),
        (1, -1),
        (1, 0),
    ]
    .map(|(x, y)| (f64::from(x), f64::from(y)));
    let mut knots = vec![0.0; 3];
    for t in [0.25, 0.5, 0.75] {
        knots.extend([t; 2]);
    }
    knots.extend([1.0; 3]);
    let (o, big, small) = (t.center(), t.major_radius(), t.minor_radius());
    let net = square.map(|(x, y)| {
        let row = square.map(|(out, up)| {
            let far = big + small * out;
            p(o.x() + far * x, o.y() + far * y, o.z() + small * up)
        });
        row.to_vec()
    });
    let weights = (0..9).map(|i| (0..9).map(|j| quarter[i % 2] * quarter[j % 2]).collect());
    NurbsSurface::new(2, 2, knots.clone(), knots, net.to_vec(), weights.collect()).unwrap()
}

/// A ring whose seams are exact rational circles, on the torus itself or on
/// its exact rational patch, beside a ball. The thin rings are where the
/// rounding of a torus of large radius shows.
#[test]
fn a_ring_with_rational_seams_is_measured() {
    let sizes = [
        (2.0, 0.5),
        (2e-3, 5e-4),
        (2.0, 1.9),
        (300.0, 0.5),
        (2e4, 0.5),
    ];
    for (patch, seams) in [(false, true), (true, false), (true, true)] {
        for (big, small) in sizes {
            for factor in FACTORS {
                let mut topo = Topology::new();
                let loop_ = ring(&mut topo, big, small).solid;
                rational_ring(&mut topo, loop_, patch, seams, 0.0);
                reweigh(&mut topo, loop_, factor);
                let ball = ball(&mut topo, small).at(&mut topo, big + 3.0 * small, 0.0, 0.0);
                let what = format!("({big}, {small}), patch {patch}, seams {seams}, {factor:e}");
                let hit = material_distance(&topo, loop_, ball.solid);
                let hit = hit.unwrap_or_else(|e| panic!("{what}: {e}"));
                assert!(
                    (hit.distance - small).abs() <= 2.6e-8,
                    "{what}: {}",
                    hit.distance
                );
            }
        }
    }
    // Seams that leave the torus between their ends prove nothing.
    for factor in FACTORS {
        refused("a seam off its torus", |topo, a, b| {
            rational_ring(topo, a, false, true, 1e-5);
            reweigh(topo, a, factor);
            (a, b)
        });
    }
}

/// Give a ring's edges, its face, or both an exact rational form, then move
/// one inner control point of each edge by `off`. The primitive's seams are
/// placeholders at one vertex: the circles through it round the axis and
/// round the tube.
fn rational_ring(topo: &mut Topology, ring: SolidId, patch: bool, seams: bool, off: f64) {
    for id in solid_faces(topo, ring).unwrap() {
        let face = topo.face(id).unwrap();
        let FaceSurface::Torus(t) = face.surface().clone() else {
            panic!("a ring is one torus");
        };
        let uses = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
        if patch {
            let whole = FaceSurface::Nurbs(rational_torus(&t));
            topo.face_mut(id).unwrap().set_surface(whole);
        }
        if !seams {
            continue;
        }
        let (big, small) = (t.major_radius(), t.minor_radius());
        let (x, y, z) = (t.x_axis(), t.y_axis(), t.z_axis());
        let round = Circle3D::with_axes(t.center(), z, big + small, x, y);
        let tube = Circle3D::with_axes(t.center() + x * big, x.cross(z), small, x, z);
        for (oe, circle) in uses.iter().zip([round, tube]) {
            let arc = SweptCurve::Circle(circle.unwrap());
            let arc = arc.to_nurbs(0.0, TAU).unwrap();
            let domain = arc.domain();
            let mut points = arc.control_points().to_vec();
            points[3] = points[3] + Vec3::new(off, off, off);
            let knots = arc.knots().to_vec();
            let arc = NurbsCurve::new(arc.degree(), knots, points, arc.weights().to_vec());
            let edge = topo.edge_mut(oe.edge()).unwrap();
            edge.set_curve(EdgeCurve::NurbsCurve(arc.unwrap()));
            edge.set_trim(Some(domain));
        }
    }
}

/// A ring whose seams meet on its inner rim, on x: `rim` round the axis and
/// a stored circle round the tube, or exact rational circles for both.
fn ring_seamed_inside(
    topo: &mut Topology,
    big: f64,
    small: f64,
    rim: Option<NurbsCurve>,
) -> SolidId {
    let solid = ring(topo, big, small).solid;
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let circle = |centre: Point3, radius: f64, x: Vec3, y: Vec3| {
        Circle3D::with_axes(centre, x.cross(y), radius, x, y).unwrap()
    };
    let exact = |circle: Circle3D| SweptCurve::Circle(circle).to_nurbs(0.0, TAU).unwrap();
    let tube = circle(p(big, 0.0, 0.0), small, x * -1.0, z * -1.0);
    let curves = rim.map_or_else(
        || {
            let rim = exact(circle(p(0.0, 0.0, 0.0), big - small, x, y));
            [rim, exact(tube.clone())].map(EdgeCurve::NurbsCurve)
        },
        |rim| [EdgeCurve::NurbsCurve(rim), EdgeCurve::Circle(tube.clone())],
    );
    let face = topo.face(solid_faces(topo, solid).unwrap()[0]).unwrap();
    let uses = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
    for (oe, curve) in uses.iter().zip(curves) {
        let vertex = topo.edge(oe.edge()).unwrap().start();
        let inner = p(big - small, 0.0, 0.0);
        topo.vertex_mut(vertex).unwrap().set_point(inner);
        let domain = if let EdgeCurve::NurbsCurve(c) = &curve {
            c.domain()
        } else {
            (0.0, TAU)
        };
        let edge = topo.edge_mut(oe.edge()).unwrap();
        edge.set_curve(curve);
        edge.set_trim(Some(domain));
    }
    solid
}

/// Near the inner rim of a ring whose hole is small next to it, the bound of
/// a seam's standoff must not lose the hole to the rounding of the ring.
#[test]
fn a_ring_with_a_tiny_hole_reads_its_inner_seam() {
    // The seam as a square with its corners on the rim, 2.2e-6 off between.
    let (big, gap) = (1024.0, 2.0_f64.powi(-17));
    let corners = [(1, 0), (0, 1), (-1, 0), (0, -1), (1, 0)];
    let corners = corners.map(|(x, y)| p(gap * f64::from(x), gap * f64::from(y), 0.0));
    let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
    let square = NurbsCurve::new(1, knots, corners.to_vec(), vec![1.0; 5]).unwrap();
    let mut topo = Topology::new();
    let ring = ring_seamed_inside(&mut topo, big, big - gap, Some(square));
    let outside = p(2.0 * big + 1.0, 0.0, 0.0);
    for query in [p(0.5 * gap, 0.5 * gap, 0.0), outside] {
        if let Ok(hits) = points_to_material_distance(&topo, &[query], ring) {
            panic!("answered {} by a square seam", hits[0].distance);
        }
    }
    let ring = ring_seamed_inside(&mut topo, big, big - gap, None);
    let hits = points_to_material_distance(&topo, &[outside], ring).unwrap();
    assert!((hits[0].distance - (1.0 + gap)).abs() <= 2.6e-8, "{hits:?}");
    // Exact seams, from holes of a tenth of the ring to a billionth.
    for big in [1.0, 100.0] {
        for power in 1..=9 {
            let small = big - big * 0.1_f64.powi(power);
            let mut topo = Topology::new();
            let ring = ring_seamed_inside(&mut topo, big, small, None);
            let query = p(big + small + 0.5, 0.0, 0.0);
            let what = format!("({big}, {small})");
            let hits = points_to_material_distance(&topo, &[query], ring);
            let hits = hits.unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!((hits[0].distance - 0.5).abs() <= 2.6e-8, "{what}: {hits:?}");
            let ball = ball(&mut topo, 0.125).at(&mut topo, query.x(), 0.0, 0.0);
            let hit = material_distance(&topo, ring, ball.solid);
            let hit = hit.unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!((hit.distance - 0.375).abs() <= 2.6e-8, "{what}: {hit:?}");
        }
    }
}

#[test]
fn a_rim_that_leaves_its_wall_for_a_sliver_is_refused() {
    // The lower rim of the rod as a spline that at one point steps out by
    // `step` and back, over a millionth of its knots.
    let rim = |topo: &mut Topology, bar: SolidId, step: f64| {
        let share = 1e-6;
        let mut net = Vec::new();
        let mut weights = Vec::new();
        for k in 0..4 {
            let from = FRAC_PI_2 * f64::from(k);
            let (points, w) = arc(from, from + FRAC_PI_2, 0.75, -1.5, 1.0);
            net.extend([points[0], points[1]]);
            weights.extend([1.0, w[1]]);
            if k == 1 {
                net.extend([points[2], p(-0.75 - step, 0.0, -1.5)]);
                weights.extend([1.0, 1.0]);
            }
        }
        net.push(net[0]);
        weights.push(1.0);
        let mut knots = vec![0.0; 3];
        for t in [0.25, 0.5, 0.5 + share, 0.75] {
            knots.extend([t; 2]);
        }
        knots.extend([1.0; 3]);
        let curve = NurbsCurve::new(2, knots, net, weights).unwrap();
        let start = p(0.75, 0.3, -1.5);
        let m = Mat4::translation(0.0, 0.3, 0.0);
        let points = curve.control_points().iter().map(|&q| m.mul_point(q));
        let curve = NurbsCurve::new(
            2,
            curve.knots().to_vec(),
            points.collect(),
            curve.weights().to_vec(),
        );
        let curve = curve.unwrap();
        let mut found = false;
        for id in solid_faces(topo, bar).unwrap() {
            let wire = topo.face(id).unwrap().outer_wire();
            let edges: Vec<_> = topo.wire(wire).unwrap().edges().to_vec();
            for oe in edges {
                let edge = topo.edge(oe.edge()).unwrap();
                let at = topo.vertex(edge.start()).unwrap().point();
                if edge.is_closed() && (at - start).length() < 1e-9 {
                    let edge = topo.edge_mut(oe.edge()).unwrap();
                    edge.set_curve(EdgeCurve::NurbsCurve(curve.clone()));
                    edge.set_trim(Some((0.0, 1.0)));
                    found = true;
                }
            }
        }
        assert!(found);
    };
    let mut topo = Topology::new();
    let loop_ = ring(&mut topo, 2.0, 0.5);
    let bar = rod(&mut topo, 0.75, 3.0).at(&mut topo, 0.0, 0.3, 0.0);
    rim(&mut topo, bar.solid, 0.0);
    let hit = material_distance(&topo, loop_.solid, bar.solid).unwrap();
    assert!((hit.distance - 0.45).abs() <= 2.6e-8, "{}", hit.distance);
    for factor in FACTORS {
        refused("a rim that steps off its wall", |topo, a, b| {
            rim(topo, b, 1e-5);
            reweigh(topo, b, factor);
            (a, b)
        });
    }
}

#[test]
fn a_gap_below_rounding_is_not_contact() {
    // Coaxial rings, one over the other: the gap is that of their heights.
    for (big, small, height) in [
        (20_000.0, [0.5, 0.25], 0.750_000_001),
        (2.0, [0.5, 0.25], 0.750_000_000_000_1),
        (2.0, [0.5, 0.25], 0.750_000_000_000_001),
    ] {
        let mut topo = Topology::new();
        let lower = ring(&mut topo, big, small[0]);
        let upper = ring(&mut topo, big, small[1]).at(&mut topo, 0.0, 0.0, height);
        let gap = height - 0.75;
        for (a, b) in [(lower.solid, upper.solid), (upper.solid, lower.solid)] {
            if let Ok(hit) = material_distance(&topo, a, b) {
                assert!(
                    hit.distance > 0.0 && (hit.distance - gap).abs() <= 2.6e-8,
                    "a gap of {gap:e} at {big} read {:e}",
                    hit.distance
                );
            }
            // Nor is it a proven gap there.
            if let Ok((_, read)) = solid_interference(&topo, a, b) {
                assert!(read > 0.0 && (read - gap).abs() <= 2.6e-8, "{read}");
            }
        }
    }
    // A point as far over the ring's top.
    let mut topo = Topology::new();
    let loop_ = ring(&mut topo, 2.0, 0.5);
    let query = p(2.0, 0.0, 0.500_000_000_000_1);
    if let Ok(hits) = points_to_material_distance(&topo, &[query], loop_.solid) {
        assert!(hits[0].distance > 0.0 && hits[0].distance <= 2.6e-8);
    }
}
