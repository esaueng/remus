//! Booleans of two prisms extruded from closed cubic spline profiles along
//! skew axes (`extrude_preserving_curves`: one ruled NURBS wall per Bézier
//! span), as the kernel benchmark's spline-prism family builds them.
//!
//! Two benchmark seeds failed before. In one, prism `A` pokes out of `B`
//! through `B`'s walls near `A`'s caps: the union misread material, and the
//! cut was refused. In the other, a thin prism `B` passes through `A`'s caps:
//! the union and the cut left an inner loop crossing a cap's outer loop.
//! A cap oblique to the other prism's walls met them in untrimmed sections
//! the splitter could not place, and two skew walls met in a fragmented
//! march. A plane now meets a right wall in the wall's profile projected onto
//! it, cut at the rows and at the cap's certified crossings. Two skew walls
//! meet in a fitted section of their carriers, cut where either wall's rows
//! cross the other, as phase EF reads those row edges. Turned off the axes,
//! the poke union was then refused by the fuse acceptance: `A`'s whole-wall
//! control hulls stand up to 0.14 off its walls, while the union's pieces of
//! those walls have tighter hulls, so `A`'s box left the union's. The
//! acceptance now reads an operand's NURBS faces by halved hulls before
//! refusing.
//!
//! Each operation, in both operand orders and in a moved and turned frame,
//! is held to the following:
//!
//! - strict validation and a closed edge-manifold display mesh;
//! - ray-cast probes against an independent membership oracle (each
//!   profile a 20 000-gon in its own plane), on a grid and in the regions
//!   where `A` pokes out of `B`;
//! - the exact identities `|A ∪ B| + |A ∩ B| = |A| + |B|` and
//!   `|A ∖ B| + |A ∩ B| = |A|`, operand volumes read from the profile's
//!   exact Green area, within 1e-7 of the operands (`solid_volume`'s error
//!   control, 1e-8 of each face's integral, over walls that stand off the
//!   origin);
//! - an independent volume oracle. For each of a grid of vertical lines
//!   through `A`'s profile it integrates the length inside `B`, read from
//!   the line's crossings with `B`'s profile polygon in `B`'s own frame. Its
//!   midpoint-rule error is stated with each check.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal
)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// A prism: a closed uniform cubic profile in the plane through `origin`
/// spanned by the orthonormal `x` and `y`, extruded along `z = x × y` by
/// `height`.
#[derive(Clone)]
struct Prism {
    origin: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
    height: f64,
    ctrl: Vec<[f64; 2]>,
}

/// A rigid placement with a uniform scale: `p ↦ s R p + t`.
#[derive(Clone, Copy)]
struct Place {
    scale: f64,
    turn: [[f64; 3]; 3],
    shift: [f64; 3],
}

const IDENTITY: Place = Place {
    scale: 1.0,
    turn: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    shift: [0.0; 3],
};

impl Place {
    fn rotate(&self, v: [f64; 3]) -> [f64; 3] {
        let r = &self.turn;
        [
            r[0][0] * v[0] + r[0][1] * v[1] + r[0][2] * v[2],
            r[1][0] * v[0] + r[1][1] * v[1] + r[1][2] * v[2],
            r[2][0] * v[0] + r[2][1] * v[1] + r[2][2] * v[2],
        ]
    }

    fn point(&self, p: [f64; 3]) -> Point3 {
        let q = self.rotate(p);
        Point3::new(
            self.scale.mul_add(q[0], self.shift[0]),
            self.scale.mul_add(q[1], self.shift[1]),
            self.scale.mul_add(q[2], self.shift[2]),
        )
    }

    fn prism(&self, p: &Prism) -> Prism {
        let o = self.point(p.origin);
        Prism {
            origin: [o.x(), o.y(), o.z()],
            x: self.rotate(p.x),
            y: self.rotate(p.y),
            z: self.rotate(p.z),
            height: p.height * self.scale,
            ctrl: p
                .ctrl
                .iter()
                .map(|c| [c[0] * self.scale, c[1] * self.scale])
                .collect(),
        }
    }
}

/// The rotation by `angle` about the unit `axis` (Rodrigues).
fn turned(axis: [f64; 3], angle: f64) -> [[f64; 3]; 3] {
    let (s, c) = angle.sin_cos();
    let [x, y, z] = axis;
    let t = 1.0 - c;
    [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]
}

fn at(o: [f64; 3], x: [f64; 3], y: [f64; 3], p: [f64; 2]) -> Point3 {
    Point3::new(
        o[0] + p[0] * x[0] + p[1] * y[0],
        o[1] + p[0] * x[1] + p[1] * y[1],
        o[2] + p[0] * x[2] + p[1] * y[2],
    )
}

fn knots(n: usize) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    (0..n + 4).map(|k| k as f64).collect()
}

/// The profile placed in space, as the benchmark builds it.
fn curve(p: &Prism) -> NurbsCurve {
    let n = p.ctrl.len();
    let points = p.ctrl.iter().map(|&c| at(p.origin, p.x, p.y, c)).collect();
    NurbsCurve::new(3, knots(n), points, vec![1.0; n]).unwrap()
}

/// The profile in its own plane.
fn flat_curve(ctrl: &[[f64; 2]]) -> NurbsCurve {
    let n = ctrl.len();
    let points = ctrl.iter().map(|c| Point3::new(c[0], c[1], 0.0)).collect();
    NurbsCurve::new(3, knots(n), points, vec![1.0; n]).unwrap()
}

fn build(topo: &mut Topology, p: &Prism) -> SolidId {
    let spans = curve_to_bezier_segments(&curve(p)).unwrap();
    let vertices: Vec<_> = spans
        .iter()
        .map(|c| topo.add_vertex(Vertex::new(c.evaluate(c.domain().0), 1e-7)))
        .collect();
    let m = vertices.len();
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, c)| {
            let domain = c.domain();
            let mut edge = Edge::with_tolerance(
                vertices[i],
                vertices[(i + 1) % m],
                EdgeCurve::NurbsCurve(c),
                Some(1e-7),
            );
            edge.set_trim(Some(domain));
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    let z = Vec3::new(p.z[0], p.z[1], p.z[2]);
    remus_operations::extrude::extrude_preserving_curves(topo, face, z, p.height).unwrap()
}

/// `½ ∮ (x dy − y dx)` over a polynomial piece of degree at most three, by
/// five-point Gauss–Legendre (exact up to rounding).
fn green(piece: &NurbsCurve) -> f64 {
    const NODES: [(f64, f64); 5] = [
        (0.0, 0.568_888_888_888_888_9),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let (a, b) = piece.domain();
    NODES
        .iter()
        .map(|&(x, w)| {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let d = piece.derivatives(t, 1);
            0.5 * w * 0.5 * (b - a) * (d[0].x() * d[1].y() - d[0].y() * d[1].x())
        })
        .sum()
}

/// The prism's exact volume: its profile's Green area times its height.
fn exact_volume(p: &Prism) -> f64 {
    let area: f64 = curve_to_bezier_segments(&flat_curve(&p.ctrl))
        .unwrap()
        .iter()
        .map(green)
        .sum();
    area.abs() * p.height
}

/// The profile as a dense polygon in its own plane.
fn ring(ctrl: &[[f64; 2]], n: u32) -> Vec<[f64; 2]> {
    let c = flat_curve(ctrl);
    let (a, b) = c.domain();
    (0..n)
        .map(|i| {
            let q = c.evaluate(a + (b - a) * f64::from(i) / f64::from(n));
            [q.x(), q.y()]
        })
        .collect()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The point's coordinates in the prism's frame.
fn local(p: &Prism, q: [f64; 3]) -> [f64; 3] {
    let d = [q[0] - p.origin[0], q[1] - p.origin[1], q[2] - p.origin[2]];
    [dot(d, p.x), dot(d, p.y), dot(d, p.z)]
}

/// Whether `p` lies inside the polygon, and its distance from it.
fn inside_ring(ring: &[[f64; 2]], p: [f64; 2]) -> (bool, f64) {
    let mut inside = false;
    let mut best = f64::INFINITY;
    for k in 0..ring.len() {
        let a = ring[k];
        let b = ring[(k + 1) % ring.len()];
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > p[0] {
                inside = !inside;
            }
        }
        let e = [b[0] - a[0], b[1] - a[1]];
        let w = [p[0] - a[0], p[1] - a[1]];
        let t = ((w[0] * e[0] + w[1] * e[1]) / (e[0] * e[0] + e[1] * e[1])).clamp(0.0, 1.0);
        best = best.min((w[0] - t * e[0]).hypot(w[1] - t * e[1]));
    }
    (inside, best)
}

/// Whether the point lies in the prism, and its clearance from its boundary.
fn member(p: &Prism, ring: &[[f64; 2]], q: [f64; 3]) -> (bool, f64) {
    let l = local(p, q);
    let (inside, d) = inside_ring(ring, [l[0], l[1]]);
    let clear = d.min(l[2].abs()).min((l[2] - p.height).abs());
    (inside && l[2] > 0.0 && l[2] < p.height, clear)
}

/// The heights along the line `base + z slope` (in a prism's frame) where
/// its trace in the profile plane crosses the polygon, sorted.
fn trace_crossings(ring: &[[f64; 2]], base: [f64; 2], slope: [f64; 2], out: &mut Vec<f64>) {
    out.clear();
    for k in 0..ring.len() {
        let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
        let e = [b[0] - a[0], b[1] - a[1]];
        let w = [a[0] - base[0], a[1] - base[1]];
        let det = slope[0] * e[1] - slope[1] * e[0];
        if det == 0.0 {
            continue;
        }
        let z = (w[0] * e[1] - w[1] * e[0]) / det;
        let s = (w[0] * slope[1] - w[1] * slope[0]) / det;
        if (0.0..1.0).contains(&s) {
            out.push(z);
        }
    }
    out.compact_sort_by(f64::total_cmp);
}

/// `|A ∩ B|` and `|A ∖ B|` for the unplaced pair, `A` in the identity frame.
/// `A`'s profile box is cut into `n` columns `x = const`; each column's
/// stretches inside `A`'s profile polygon are found exactly and cut into
/// cells about `n` to the box's height, and each cell's middle vertical line
/// adds its length inside `B` between `A`'s caps (from its crossings with
/// `B`'s profile polygon in `B`'s frame, clipped to `B`'s caps) and the rest
/// of `A`'s height. Profiles are 4000-gons; the midpoint rule's error is
/// second order away from the lines where the length inside `B` jumps.
fn ray_oracle(pa: &Prism, pb: &Prism, n: u32) -> (f64, f64) {
    let ring_a = ring(&pa.ctrl, 4000);
    let ring_b = ring(&pb.ctrl, 4000);
    let (lo, hi) = ring_a.iter().fold(
        ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]),
        |(lo, hi), p| {
            (
                [lo[0].min(p[0]), lo[1].min(p[1])],
                [hi[0].max(p[0]), hi[1].max(p[1])],
            )
        },
    );
    let hx = (hi[0] - lo[0]) / f64::from(n);
    let hy = (hi[1] - lo[1]) / f64::from(n);
    // Along a vertical line `B`'s local coordinates move by `B`'s frame's
    // `z` components per unit of height.
    let slope = [pb.x[2], pb.y[2], pb.z[2]];
    let (mut common, mut rest) = (0.0, 0.0);
    let (mut stretches, mut cuts) = (Vec::new(), Vec::new());
    for i in 0..n {
        let x = (f64::from(i) + 0.5).mul_add(hx, lo[0]);
        // The column `x = const` in `A`'s plane: base `(x, 0)`, slope `(0, 1)`.
        trace_crossings(&ring_a, [x, 0.0], [0.0, 1.0], &mut stretches);
        for pair in stretches.chunks(2) {
            let [y0, y1] = pair else { continue };
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let m = ((y1 - y0) / hy).ceil().max(1.0) as u32;
            let dy = (y1 - y0) / f64::from(m);
            for j in 0..m {
                let y = (f64::from(j) + 0.5).mul_add(dy, *y0);
                let base = local(pb, [x, y, 0.0]);
                trace_crossings(&ring_b, [base[0], base[1]], [slope[0], slope[1]], &mut cuts);
                // `B`'s caps bound the height range too.
                let (c0, c1) = {
                    let z0 = -base[2] / slope[2];
                    let z1 = (pb.height - base[2]) / slope[2];
                    (z0.min(z1), z0.max(z1))
                };
                let mut inside_b = 0.0;
                for pair in cuts.chunks(2) {
                    if let [a, b] = pair {
                        let (a, b) = (a.max(c0).max(0.0), b.min(c1).min(pa.height));
                        if b > a {
                            inside_b += b - a;
                        }
                    }
                }
                common += inside_b * hx * dy;
                rest += (pa.height - inside_b) * hx * dy;
            }
        }
    }
    (common, rest)
}

const NONPAR_A_CTRL: &[[f64; 2]] = &[
    [4.385653334040026, 0.0],
    [2.63659284646653, 2.21236408503472],
    [0.7432081163572005, 4.214942678488913],
    [-1.5565325451571892, 2.6959934518467508],
    [-4.727831057427976, 1.7207897775430887],
    [-4.338990546315288, -1.5792634056212123],
    [-2.1559535442632445, -3.734221077422132],
    [0.5813974853501356, -3.297268988637685],
    [2.731564310214836, -2.2920546052382917],
    [4.385653334040026, 0.0],
    [2.63659284646653, 2.21236408503472],
    [0.7432081163572005, 4.214942678488913],
];
const NONPAR_B_CTRL: &[[f64; 2]] = &[
    [4.921222864928592, 0.0],
    [3.530342758643597, 3.530342758643596],
    [2.0621309174279703e-16, 3.367715359014054],
    [-3.428219894417838, 3.4282198944178384],
    [-4.876056996705899, 5.971447593475936e-16],
    [-3.109096459908033, -3.109096459908032],
    [-7.419041048536423e-16, -4.038737837827663],
    [3.602225087408539, -3.60222508740854],
    [4.921222864928592, 0.0],
    [3.530342758643597, 3.530342758643596],
    [2.0621309174279703e-16, 3.367715359014054],
];

const LOOP_A_CTRL: &[[f64; 2]] = &[
    [4.8262712323939745, 0.0],
    [3.2307583477983735, 3.230758347798373],
    [2.0694420423362123e-16, 3.379655332095815],
    [-3.4851721879572772, 3.4851721879572777],
    [-5.067109793751875, 6.205419789846439e-16],
    [-2.5568352395651512, -2.5568352395651504],
    [-5.816987845020937e-16, -3.1666206937221686],
    [3.582695650170466, -3.582695650170468],
    [4.8262712323939745, 0.0],
    [3.2307583477983735, 3.230758347798373],
    [2.0694420423362123e-16, 3.379655332095815],
];
const LOOP_B_CTRL: &[[f64; 2]] = &[
    [1.3004858921456524, 0.0],
    [0.9413425414179011, 0.6839253897607529],
    [0.5583845308949297, 1.7185308781486517],
    [-0.4698302706781794, 1.4459888893328265],
    [-1.3372160572022134, 0.9715443346890577],
    [-1.428560381034199, 1.749481898022255e-16],
    [-1.0902308505824942, -0.7920990782916402],
    [-0.5568178350309867, -1.713709084080433],
    [0.5295582163501997, -1.629812604436902],
    [1.4672882515578545, -1.06604731559941],
    [1.3004858921456524, 0.0],
    [0.9413425414179011, 0.6839253897607529],
    [0.5583845308949297, 1.7185308781486517],
];

const IDENT: ([f64; 3], [f64; 3], [f64; 3]) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);

/// The benchmark seed whose prism `A` pokes out of `B` through `B`'s walls
/// near both of `A`'s caps (the union once misread material there and the
/// cut was refused).
fn poke_pair() -> (Prism, Prism) {
    (
        Prism {
            origin: [0.0; 3],
            x: IDENT.0,
            y: IDENT.1,
            z: IDENT.2,
            height: 4.027896264016382,
            ctrl: NONPAR_A_CTRL.to_vec(),
        },
        Prism {
            origin: [-4.893021163916952, -4.740595541924262, 6.7084554301997645],
            x: [0.8063797698679371, -0.4202192840676694, 0.4161338967752903],
            y: [0.0, -0.7036443372112644, -0.7105523532509905],
            z: [0.5913980611633188, 0.572975043093655, -0.5674045587092966],
            height: 16.54730201276635,
            ctrl: NONPAR_B_CTRL.to_vec(),
        },
    )
}

/// The benchmark seed whose thin prism `B` passes through `A`'s caps (union
/// and cut once left an inner loop crossing a cap's outer loop).
fn through_pair() -> (Prism, Prism) {
    (
        Prism {
            origin: [0.0; 3],
            x: IDENT.0,
            y: IDENT.1,
            z: IDENT.2,
            height: 9.015494653393567,
            ctrl: LOOP_A_CTRL.to_vec(),
        },
        Prism {
            origin: [-1.9815656609588497, -2.031013571531263, -3.1481329409443743],
            x: [
                0.9701024245210393,
                -0.062231682712591656,
                -0.2345815500101409,
            ],
            y: [0.0, 0.9665658866336255, -0.2564183823288673],
            z: [0.2426958712842081, 0.2487520943889971, 0.9376679100826084],
            height: 16.32961986929184,
            ctrl: LOOP_B_CTRL.to_vec(),
        },
    )
}

/// Strict validation and a closed edge-manifold display mesh.
fn check_body(topo: &Topology, body: SolidId, scale: f64, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.02 * scale, DEFAULT_ANGULAR_TOL)
            .unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
}

/// Probe points for the unplaced pair, with what each lies in: a grid over
/// both prisms, and a fine grid over the stretches of `A` near its caps
/// where it pokes out of `B` (the points of `A ∖ B` there), every point
/// clear of both boundaries by `margin`.
fn probes(pa: &Prism, pb: &Prism) -> Vec<([f64; 3], bool, bool)> {
    let margin = 0.02;
    let (ra, rb) = (ring(&pa.ctrl, 20_000), ring(&pb.ctrl, 20_000));
    let mut out = Vec::new();
    let mut add = |q: [f64; 3], only_poke: bool| {
        let (ia, ca) = member(pa, &ra, q);
        let (ib, cb) = member(pb, &rb, q);
        if ca < margin || cb < margin || (only_poke && (!ia || ib)) {
            return;
        }
        out.push((q, ia, ib));
    };
    for i in 0..=16 {
        for j in 0..=16 {
            for k in 0..=10 {
                add(
                    [
                        -6.0 + 12.0 * f64::from(i) / 16.0,
                        -6.0 + 12.0 * f64::from(j) / 16.0,
                        (pa.height + 2.0).mul_add(f64::from(k) / 10.0, -1.0),
                    ],
                    false,
                );
            }
        }
    }
    for i in 0..=40 {
        for j in 0..=40 {
            for z in [0.08, 0.25, pa.height - 0.25, pa.height - 0.08] {
                add(
                    [
                        -5.0 + 10.0 * f64::from(i) / 40.0,
                        -5.0 + 10.0 * f64::from(j) / 40.0,
                        z,
                    ],
                    true,
                );
            }
        }
    }
    out
}

/// One seed's every operation in both orders, placed by `place`, against the
/// identities, the ray oracle (`|A ∩ B|` within `common_error`, `|A ∖ B|`
/// within `rest_error`) and the probes.
fn check_seed(name: &str, (pa, pb): (Prism, Prism), place: Place, errors: (f64, f64)) {
    let (common_error, rest_error) = errors;
    let cube = place.scale.powi(3);
    let (vol_a, vol_b) = (exact_volume(&pa) * cube, exact_volume(&pb) * cube);
    let (common, a_rest) = ray_oracle(&pa, &pb, ORACLE_N);
    let (common, a_rest) = (common * cube, a_rest * cube);
    let b_rest = vol_b - common;
    // `solid_volume` holds each face's integral to 1e-8 of its magnitude;
    // the walls of prisms standing off the origin integrate to several times
    // their volume (`B` of the poke seed reads 2.6e-8 off its exact volume).
    let reading = 1e-7 * (vol_a + vol_b);
    let probes = probes(&pa, &pb);
    let pokes = probes.iter().filter(|(_, a, b)| *a && !*b).count();
    assert!(pokes > 20, "{name}: only {pokes} probes in A outside B");
    let (placed_a, placed_b) = (place.prism(&pa), place.prism(&pb));
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let mut read = std::collections::BTreeMap::new();
    for flip in [false, true] {
        for op in [BooleanOp::Intersect, BooleanOp::Fuse, BooleanOp::Cut] {
            let what = format!(
                "{name} {op:?} {} at scale {} shift {:?}",
                if flip { "B, A" } else { "A, B" },
                place.scale,
                place.shift
            );
            let mut topo = Topology::new();
            let a = build(&mut topo, &placed_a);
            let b = build(&mut topo, &placed_b);
            let (first, second) = if flip { (b, a) } else { (a, b) };
            let outcome = boolean_with_context(&mut topo, op, first, second, &context)
                .unwrap_or_else(|e| panic!("{what}: refused: {e}"));
            check_body(&topo, outcome.solid, place.scale, &what);
            let volume = solid_volume(&topo, outcome.solid, 0.01 * place.scale).unwrap();
            let (want, error) = match (op, flip) {
                (BooleanOp::Intersect, _) => (common, common_error * cube),
                (BooleanOp::Fuse, _) => (vol_a + vol_b - common, common_error * cube),
                (BooleanOp::Cut, false) => (a_rest, rest_error * cube),
                (BooleanOp::Cut, true) => (b_rest, common_error * cube),
            };
            assert!(
                (volume - want).abs() <= error,
                "{what}: volume {volume} against the ray oracle {want} (± {error})"
            );
            read.insert((format!("{op:?}"), flip), volume);
            for &(q, ia, ib) in &probes {
                let keep = match (op, flip) {
                    (BooleanOp::Intersect, _) => ia && ib,
                    (BooleanOp::Fuse, _) => ia || ib,
                    (BooleanOp::Cut, false) => ia && !ib,
                    (BooleanOp::Cut, true) => ib && !ia,
                };
                let got = classify_point(
                    &topo,
                    outcome.solid,
                    place.point(q),
                    &ClassifyOptions::default(),
                )
                .unwrap();
                let want = if keep {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(got, want, "{what}: probe {q:?}");
            }
        }
    }
    // Exact identities between the readings, in each order.
    for flip in [false, true] {
        let get = |op: &str| read[&(op.to_string(), flip)];
        let (own, other) = if flip { (vol_b, vol_a) } else { (vol_a, vol_b) };
        let (fuse, common, cut) = (get("Fuse"), get("Intersect"), get("Cut"));
        assert!(
            (fuse + common - own - other).abs() <= reading,
            "{name}: union {fuse} and common {common} against {}",
            own + other
        );
        assert!(
            (cut + common - own).abs() <= reading,
            "{name}: cut {cut} and common {common} against {own}"
        );
    }
    for op in ["Fuse", "Intersect"] {
        let (x, y) = (
            read[&(op.to_string(), false)],
            read[&(op.to_string(), true)],
        );
        assert!(
            (x - y).abs() <= reading,
            "{name}: {op} differs between orders: {x} {y}"
        );
    }
}

/// The turned and moved frame: a third of a turn about an oblique axis,
/// 300 out.
fn moved() -> Place {
    let n = (1.0_f64 + 4.0 + 9.0).sqrt();
    Place {
        scale: 1.0,
        turn: turned([1.0 / n, -2.0 / n, 3.0 / n], 2.1),
        shift: [300.0, -200.0, 150.0],
    }
}

/// The ray oracle's resolution, and its error at that resolution for each
/// seed (`|A ∩ B|`, `|A ∖ B|`), about twice its last change from half the
/// resolution: the poke seed's `A ∖ B` (0.9425) and the through seed's
/// `A ∩ B` (63.786) are where the lengths integrated vanish away from the
/// columns' ends, so they converge fastest.
const ORACLE_N: u32 = 800;
const POKE_ERRORS: (f64, f64) = (8e-3, 5e-4);
const THROUGH_ERRORS: (f64, f64) = (6e-4, 2e-2);

#[test]
fn prism_poking_out_of_a_skew_prism_booleans_exactly() {
    check_seed("poke", poke_pair(), IDENTITY, POKE_ERRORS);
}

#[test]
fn prism_through_a_skew_prism_booleans_exactly() {
    check_seed("through", through_pair(), IDENTITY, THROUGH_ERRORS);
}

#[test]
fn skew_spline_prisms_boolean_exactly_moved_and_turned() {
    check_seed("poke", poke_pair(), moved(), POKE_ERRORS);
    check_seed("through", through_pair(), moved(), THROUGH_ERRORS);
}

// Results of more than one lump. Strict validation refuses a shell whose
// components overlap, and reads each face's mesh for that. A ruled wall the
// boolean cut short was meshed over its whole carrier, which runs on through
// the other lump, so two lumps 2.1 apart read as crossing ("shell is
// disconnected"). Each face is now meshed inside its own boundary, so lumps
// that are apart pass, and lumps that overlap are still refused.

/// The number of edge-connected components of `body`'s outer shell.
fn lumps(topo: &Topology, body: SolidId) -> usize {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let shell = topo.shell(topo.solid(body).unwrap().outer_shell()).unwrap();
    let faces = shell.faces().to_vec();
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut first_face = std::collections::BTreeMap::new();
    for (k, &face) in faces.iter().enumerate() {
        let face = topo.face(face).unwrap();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wire).unwrap().edges() {
                let other = *first_face.entry(oe.edge().index()).or_insert(k);
                let (x, y) = (root(&mut parent, k), root(&mut parent, other));
                parent[x] = y;
            }
        }
    }
    (0..faces.len())
        .filter(|&k| root(&mut parent, k) == k)
        .count()
}

/// A closed uniform cubic profile through an ellipse's `n` points, its
/// semi-axes `a` and `b` turned by `turn`.
fn ellipse_ctrl(a: f64, b: f64, turn: f64, n: u32) -> Vec<[f64; 2]> {
    let (s, c) = turn.sin_cos();
    let mut ctrl: Vec<[f64; 2]> = (0..n)
        .map(|k| {
            let t = std::f64::consts::TAU.mul_add(f64::from(k) / f64::from(n), 0.1);
            let (x, y) = (a * t.cos(), b * t.sin());
            [c.mul_add(x, -s * y), s.mul_add(x, c * y)]
        })
        .collect();
    ctrl.extend_from_within(..3);
    ctrl
}

/// `first ∖ second` of the pair is held to two lumps, strict validation, a
/// closed mesh, `|first ∖ second| + |first ∩ second| = |first|`, and the
/// probes of `probes` in `first` and out of `second`, and out of `first`.
fn check_two_lumps(name: &str, first: &Prism, second: &Prism) {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let mut topo = Topology::new();
    let a = build(&mut topo, first);
    let b = build(&mut topo, second);
    let cut = boolean_with_context(&mut topo, BooleanOp::Cut, a, b, &context)
        .unwrap_or_else(|e| panic!("{name}: cut refused: {e}"))
        .solid;
    let common = boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &context)
        .unwrap_or_else(|e| panic!("{name}: intersection refused: {e}"))
        .solid;
    assert_eq!(lumps(&topo, cut), 2, "{name}: the cut is not two lumps");
    check_body(&topo, cut, 1.0, name);
    let own = exact_volume(first);
    let (rest, both) = (
        solid_volume(&topo, cut, 0.01).unwrap(),
        solid_volume(&topo, common, 0.01).unwrap(),
    );
    assert!(
        (rest + both - own).abs() <= 1e-7 * own,
        "{name}: cut {rest} and common {both} against {own}"
    );
    let mut read = 0;
    for (q, inside_first, inside_second) in probes(first, second) {
        let got = classify_point(
            &topo,
            cut,
            Point3::new(q[0], q[1], q[2]),
            &ClassifyOptions::default(),
        )
        .unwrap();
        let want = if inside_first && !inside_second {
            read += 1;
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{name}: probe {q:?}");
    }
    assert!(read > 20, "{name}: only {read} probes in the cut");
}

/// The benchmark seed whose prism `A` cuts the skew prism `B` in two.
fn split_pair() -> (Prism, Prism) {
    (
        Prism {
            origin: [0.0; 3],
            x: IDENT.0,
            y: IDENT.1,
            z: IDENT.2,
            height: 4.170410994824675,
            ctrl: vec![
                [2.251370490706297, 0.0],
                [2.2095860169934856, 1.2757050817088216],
                [1.5581229937090555, 2.6987481895454053],
                [1.6645293358275714e-16, 2.7183826993815385],
                [-1.3329552568621466, 2.3087462291012626],
                [-2.8027799376823923, 1.6181857515002114],
                [-2.7127290796708237, 3.3221349843728197e-16],
                [-2.5264718603526615, -1.4586592086746226],
                [-1.4160895769477002, -2.4527390953421313],
                [-5.52059910718391e-16, -3.0052741797485703],
                [1.4215313244619314, -2.4621644785187433],
                [2.7285322560485827, -1.575318832522228],
                [2.251370490706297, 0.0],
                [2.2095860169934856, 1.2757050817088216],
                [1.5581229937090555, 2.6987481895454053],
            ],
        },
        Prism {
            origin: [-3.3279616601782718, 3.500047793340047, 4.1177457758515565],
            x: [0.7724172012984518, 0.5492235028978013, 0.3189438994602907],
            y: [0.0, -0.5021825349812972, 0.8647616443620512],
            z: [0.635115475435977, -0.6679567691283824, -0.38789442821121534],
            height: 10.479863233985228,
            ctrl: vec![
                [2.140458253276448, 0.0],
                [1.7102409258840168, 1.2425627657900027],
                [0.8062644519284106, 2.4814268303096974],
                [-0.5339968266984214, 1.6434732424335592],
                [-1.5238175187364509, 1.1071182322816377],
                [-1.712880072787237, 2.0976730984621753e-16],
                [-1.9386001083989872, -1.4084754235476664],
                [-0.5302888059509315, -1.6320611280235038],
                [0.6539793238844767, -2.0127413987722584],
                [1.418593018658563, -1.0306681579869488],
                [2.140458253276448, 0.0],
                [1.7102409258840168, 1.2425627657900027],
                [0.8062644519284106, 2.4814268303096974],
            ],
        },
    )
}

#[test]
fn skew_prism_cut_in_two_by_a_prism_validates() {
    let (a, b) = split_pair();
    check_two_lumps("split, B ∖ A", &b, &a);
}

#[test]
fn parallel_prism_cut_in_two_by_a_diagonal_band_validates() {
    // A band across an ellipse at a slant leaves lumps whose boxes overlap,
    // so the overlap reading meshes their faces (strict validation refused
    // this cut before the skew sections were added too).
    let ellipse = Prism {
        origin: [0.0; 3],
        x: IDENT.0,
        y: IDENT.1,
        z: IDENT.2,
        height: 3.0,
        ctrl: ellipse_ctrl(4.0, 2.0, 0.0, 9),
    };
    for turn in [0.6, 0.8] {
        let band = Prism {
            origin: [0.3, 0.1, -1.0],
            x: IDENT.0,
            y: IDENT.1,
            z: IDENT.2,
            height: 5.0,
            ctrl: ellipse_ctrl(0.5, 5.0, turn, 9),
        };
        check_two_lumps(&format!("band turned {turn}"), &ellipse, &band);
    }
}

/// A solid whose one shell holds the faces of both prisms, as they stand.
fn sewn_without_boolean(first: &Prism, second: &Prism) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let mut faces = Vec::new();
    for prism in [first, second] {
        let body = build(&mut topo, prism);
        let shell = topo.solid(body).unwrap().outer_shell();
        faces.extend_from_slice(topo.shell(shell).unwrap().faces());
    }
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    let solid = topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));
    (topo, solid)
}

#[test]
fn overlapping_spline_prisms_in_one_shell_stay_invalid() {
    // Two prisms through each other, and a small one inside a large one,
    // left in one shell: the faces, meshed inside their boundaries, still
    // read the overlap.
    let (a, b) = poke_pair();
    let small = Prism {
        origin: [0.2, -0.1, 1.0],
        x: IDENT.0,
        y: IDENT.1,
        z: IDENT.2,
        height: 1.0,
        ctrl: ellipse_ctrl(1.0, 0.5, 0.3, 9),
    };
    let large = Prism {
        origin: [0.0; 3],
        x: IDENT.0,
        y: IDENT.1,
        z: IDENT.2,
        height: 3.0,
        ctrl: ellipse_ctrl(4.0, 2.0, 0.0, 9),
    };
    for (name, first, second) in [("poke", &a, &b), ("nested", &large, &small)] {
        let (topo, solid) = sewn_without_boolean(first, second);
        assert_eq!(lumps(&topo, solid), 2, "{name}");
        let report = validate_solid(&topo, solid).unwrap();
        assert!(
            report
                .issues
                .iter()
                .any(|i| i.description.starts_with("shell is disconnected")),
            "{name}: overlapping lumps not refused: {:?}",
            report.issues
        );
    }
}
