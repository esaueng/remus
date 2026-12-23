//! A box fused with a frustum whose axis leans across all three box axes.
//!
//! The box's planes meet the frustum's cone in ellipse arcs. One box face
//! keeps a strip about 0.76 wide between such an arc and the box's edge.
//! Its interior sample, the centroid of a polygon of eight samples per
//! arc, landed 4.2e-3 past the arc (the chords miss it by 1.25e-2), in the
//! neighbouring material: the strip was classified with that material,
//! and the exact union and `box ∖ frustum` were refused. Plane cells
//! trimmed by noncircular conics now read their sample again from denser
//! chords, as spline-trimmed cells already did.
//!
//! Every boolean is held to an independent volume: the box and frustum in
//! closed form, their common part by slices square to the frustum's axis
//! (a disc within the box's convex section, in closed form, integrated by
//! Simpson's rule), with strict validation, a closed edge-manifold display
//! mesh and ray-cast material probes clear of both operands' boundaries.
// The case's coordinates are its recorded `f64` values, digit for digit.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal
)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: V, b: V, s: f64) -> V {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}

/// An axis-aligned box: its least corner and size.
#[derive(Clone, Copy)]
struct Block {
    origin: V,
    size: V,
}

/// A frustum standing on `origin` along the unit `z` of an orthonormal
/// frame: base radius `rb`, top radius `rt`, height `h`.
#[derive(Clone, Copy)]
struct Frustum {
    origin: V,
    x: V,
    y: V,
    z: V,
    rb: f64,
    rt: f64,
    h: f64,
}

impl Frustum {
    fn radius(self, s: f64) -> f64 {
        self.rb + (self.rt - self.rb) * s / self.h
    }

    fn volume(self) -> f64 {
        PI * self.h * (self.rb * self.rb + self.rb * self.rt + self.rt * self.rt) / 3.0
    }

    /// Signed gap, negative inside.
    fn gap(self, p: V) -> f64 {
        let d = sub(p, self.origin);
        let s = dot(d, self.z);
        let r = dot(d, self.x).hypot(dot(d, self.y));
        (r - self.radius(s)).max(-s).max(s - self.h)
    }
}

impl Block {
    fn volume(self) -> f64 {
        self.size[0] * self.size[1] * self.size[2]
    }

    fn gap(self, p: V) -> f64 {
        (0..3)
            .map(|i| (self.origin[i] - p[i]).max(p[i] - self.origin[i] - self.size[i]))
            .fold(f64::NEG_INFINITY, f64::max)
    }
}

/// Seed 37 of the cone-box family (`cone-box-07332c614d350056`).
const BLOCK: Block = Block {
    origin: [-3.14515471800914, -4.194377545005904, -3.051802545458881],
    size: [6.29030943601828, 8.388755090011808, 6.103605090917762],
};
const FRUSTUM: Frustum = Frustum {
    origin: [3.9437352976255022, 1.447828099483426, 1.8760964465899228],
    x: [
        -0.13143894506766512,
        0.9896376412954286,
        -0.05780261802652099,
    ],
    y: [0.4025605418134204, 0.0, -0.9153933636283833],
    z: [
        -0.9059077292386818,
        -0.14358739126824674,
        -0.3983890650788431,
    ],
    rb: 4.508407193930247,
    rt: 3.7765003413640263,
    h: 9.08217015852208,
};

/// Signed area of the part of the disc of radius `r` about the origin that
/// lies in the triangle `(0, p, q)`.
fn disc_triangle(r: f64, p: [f64; 2], q: [f64; 2]) -> f64 {
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let sector =
        |a: [f64; 2], b: [f64; 2]| 0.5 * r * r * cross(a, b).atan2(a[0] * b[0] + a[1] * b[1]);
    // Points of the segment p + t (q - p) on the circle, t in (0, 1).
    let d = [q[0] - p[0], q[1] - p[1]];
    let a = d[0] * d[0] + d[1] * d[1];
    if a == 0.0 {
        return 0.0;
    }
    let b = p[0] * d[0] + p[1] * d[1];
    let c = p[0] * p[0] + p[1] * p[1] - r * r;
    let disc = b * b - a * c;
    let at = |t: f64| [p[0] + t * d[0], p[1] + t * d[1]];
    let inside = |x: [f64; 2]| x[0] * x[0] + x[1] * x[1] <= r * r;
    if disc <= 0.0 {
        return sector(p, q);
    }
    let sq = disc.sqrt();
    let t0 = ((-b - sq) / a).clamp(0.0, 1.0);
    let t1 = ((-b + sq) / a).clamp(0.0, 1.0);
    let (m0, m1) = (at(t0), at(t1));
    let mut area = 0.0;
    area += if inside(p) { 0.0 } else { sector(p, m0) };
    area += 0.5 * cross(m0, m1);
    area += if inside(q) { 0.0 } else { sector(m1, q) };
    area
}

/// Area of a disc of radius `r` about the origin within a convex polygon.
fn disc_in_polygon(r: f64, poly: &[[f64; 2]]) -> f64 {
    (0..poly.len())
        .map(|i| disc_triangle(r, poly[i], poly[(i + 1) % poly.len()]))
        .sum::<f64>()
        .abs()
}

/// The box's section by the plane square to the frustum's axis at `s`, in
/// the frustum's `(x, y)` about its axis.
fn block_section(block: Block, f: Frustum, s: f64) -> Vec<[f64; 2]> {
    let centre = add(f.origin, f.z, s);
    let big = 1e3;
    let mut poly = vec![[-big, -big], [big, -big], [big, big], [-big, big]];
    for i in 0..3 {
        for (sign, bound) in [
            (-1.0, -block.origin[i]),
            (1.0, block.origin[i] + block.size[i]),
        ] {
            // sign * p[i] <= bound, with p = centre + u x + v y.
            let (cu, cv) = (sign * f.x[i], sign * f.y[i]);
            let c0 = bound - sign * centre[i];
            let keep = |p: [f64; 2]| cu * p[0] + cv * p[1] - c0;
            let mut out = Vec::new();
            for k in 0..poly.len() {
                let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
                let (ga, gb) = (keep(a), keep(b));
                if ga <= 0.0 {
                    out.push(a);
                }
                if (ga < 0.0) != (gb < 0.0) {
                    let t = ga / (ga - gb);
                    out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
                }
            }
            poly = out;
            if poly.len() < 3 {
                return Vec::new();
            }
        }
    }
    poly
}

/// Composite Simpson over `[a, b]` with `n` (even) intervals.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// Volume the box and the frustum share, by slices square to the axis.
fn common_volume(block: Block, f: Frustum) -> f64 {
    common_volume_n(block, f, 40_000)
}

fn common_volume_n(block: Block, f: Frustum, n: usize) -> f64 {
    simpson(
        |s| {
            let poly = block_section(block, f, s);
            if poly.is_empty() {
                0.0
            } else {
                disc_in_polygon(f.radius(s), &poly)
            }
        },
        0.0,
        f.h,
        n,
    )
}

fn build(topo: &mut Topology, block: Block, f: Frustum) -> (SolidId, SolidId) {
    let a = make_box(topo, block.size[0], block.size[1], block.size[2]).unwrap();
    let o = block.origin;
    transform_solid(topo, a, &Mat4::translation(o[0], o[1], o[2])).unwrap();
    let b = make_cone(topo, f.rb, f.rt, f.h).unwrap();
    let (x, y, z, o) = (f.x, f.y, f.z, f.origin);
    let m = Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, b, &m).unwrap();
    (a, b)
}

/// Strictly valid, closed edge-manifold display mesh, its volume against
/// `want`, and ray-cast probes clear of both operands' boundaries.
fn check_body(
    topo: &Topology,
    body: SolidId,
    want: f64,
    material: fn(f64, f64) -> bool,
    what: &str,
) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.02, DEFAULT_ANGULAR_TOL).unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
    let got = solid_volume(topo, body, 0.01).unwrap();
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "{what}: volume {got} against {want} (rel {:.2e})",
        (got - want).abs() / want
    );
    // Probe just inside the box beside the elliptic cut, close to
    // the edge at maximum y and minimum z, independently of grid spacing.
    let strip = [0.0, 4.0, -2.9];
    let (a, b) = (BLOCK.gap(strip), FRUSTUM.gap(strip));
    assert!(a < -0.1 && b > 0.1);
    assert_eq!(
        classify_point(
            topo,
            body,
            Point3::new(strip[0], strip[1], strip[2]),
            &ClassifyOptions::default()
        )
        .unwrap(),
        if material(a, b) {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        },
        "{what}: strip"
    );
    let (lo, hi) = ([-8.0, -8.0, -6.0], [9.0, 8.0, 7.0]);
    let margin = 0.1;
    let n = 12;
    let mut read = 0;
    for i in 0..=n {
        for j in 0..=n {
            for k in 0..=n {
                let t = |c: usize, q: i32| lo[c] + (hi[c] - lo[c]) * f64::from(q) / f64::from(n);
                let p = [t(0, i), t(1, j), t(2, k)];
                let (a, b) = (BLOCK.gap(p), FRUSTUM.gap(p));
                if a.abs() < margin || b.abs() < margin {
                    continue;
                }
                let got = classify_point(
                    topo,
                    body,
                    Point3::new(p[0], p[1], p[2]),
                    &ClassifyOptions::default(),
                )
                .unwrap();
                let want = if material(a, b) {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(got, want, "{what}: probe {p:?}");
                read += 1;
            }
        }
    }
    assert!(read > 500, "{what}: only {read} probes read");
}

#[test]
fn slice_oracle_converges() {
    let (coarse, fine) = (
        common_volume_n(BLOCK, FRUSTUM, 40_000),
        common_volume_n(BLOCK, FRUSTUM, 160_000),
    );
    assert!((coarse - fine).abs() < 1e-8, "{coarse} against {fine}");
}

/// A boolean's name, operation, whether the frustum is the first operand,
/// the expected volume, and the result's material from the signed gaps to
/// the box and the frustum.
type Case = (&'static str, BooleanOp, bool, f64, fn(f64, f64) -> bool);

#[test]
fn box_and_inclined_frustum_fuse_cut_and_intersect_exactly() {
    let common = common_volume(BLOCK, FRUSTUM);
    let cases: [Case; 5] = [
        (
            "box ∪ frustum",
            BooleanOp::Fuse,
            false,
            BLOCK.volume() + FRUSTUM.volume() - common,
            |a, b| a < 0.0 || b < 0.0,
        ),
        (
            "frustum ∪ box",
            BooleanOp::Fuse,
            true,
            BLOCK.volume() + FRUSTUM.volume() - common,
            |a, b| a < 0.0 || b < 0.0,
        ),
        (
            "box ∖ frustum",
            BooleanOp::Cut,
            false,
            BLOCK.volume() - common,
            |a, b| a < 0.0 && b > 0.0,
        ),
        (
            "frustum ∖ box",
            BooleanOp::Cut,
            true,
            FRUSTUM.volume() - common,
            |a, b| a > 0.0 && b < 0.0,
        ),
        (
            "box ∩ frustum",
            BooleanOp::Intersect,
            false,
            common,
            |a, b| a < 0.0 && b < 0.0,
        ),
    ];
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (what, op, swap, want, material) in cases {
        let mut topo = Topology::new();
        let (a, b) = build(&mut topo, BLOCK, FRUSTUM);
        let (first, second) = if swap { (b, a) } else { (a, b) };
        let out = boolean_with_context(&mut topo, op, first, second, &context)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(matches!(out.quality, BooleanQuality::Exact), "{what}");
        check_body(&topo, out.solid, want, material, what);
    }
}
