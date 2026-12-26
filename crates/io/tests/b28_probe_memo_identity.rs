//! B28 strict-validation probes under the opt-in face-integral cache.
//!
//! The orientation probe may be answered from
//! `remus_check::properties::face_cache` once an application enables it (the
//! WASM kernel does). The cache keys faces by content, so the probes must
//! agree — verdict, shell, Gauss order and face count exactly — whether the
//! cache is off, cold, warm, or serving a deserialized copy of the body in a
//! fresh topology, the way a consumer's short-lived probe kernel validates
//! it; the face areas exactly too.
//!
//! The signed volume is the one reading allowed to move, and only in its
//! last bits: a face whose content is a rigid translation of one integrated
//! before (a patterned hole, a repeated blend) reads that face's volume term
//! re-expressed by its vector area instead of integrating again, which
//! regroups the same sum. So the cached probes are compared with the
//! uncached one at relative 1e-12 — the tolerance the recorded values were
//! already pinned at, far below the 1e-9 × diag³ floor the verdict reads —
//! and with each other bit for bit (warm and copy replay the cold pass).
//! The signed volumes are also pinned against the values recorded before
//! the cache and the first-order NURBS solve landed (relative 1e-12: platform
//! `libm` may move the last bits of the analytic faces). The hammer holder's
//! was re-recorded when the fixed rule was aligned to NURBS knot spans
//! (B131): 50 245.521 289 691 05 before, 2.2e-7 off the converged adaptive
//! volume 50 245.532 161 522 77 that it now meets to 4e-17. It was
//! re-recorded again (50 245.219 468 574 97 before, 4.1e-11 lower) when the
//! trimmed rule began laying NURBS edges along a carrier's own iso curves as
//! chords: three faces' outlines lost the projection noise of 128 dense
//! samples, and the one that moved most (6e-7 of its area) now sits about
//! ten times closer to the limit of its ever finer meshes. It was
//! re-recorded once more (50 245.219 470 636 64 before, 1.73e-3 lower) when
//! the probe began reading cylinder and cone faces with fitted trims on
//! their own boundary: its eight such faces had read 128-sample trim
//! polygons, 9e-5 to 2.3e-3 off an independent quadrature of their stored
//! boundary that they now meet to 3e-12 (checked below); every other face's
//! term is unchanged. It was re-recorded again (50 245.217 741 724 84
//! before, 7.4e-3 higher) when every reading of a sampled trim began ending
//! its spans on smooth limits through the samples rather than their chords
//! (RFC 0011 stage 2). Read at 256 to 2048 trim samples, both the chord and
//! the limit readings converge to 50 245.236 12; at the 128 samples the
//! probe reads, the chords sat 3.7e-7 below it and the limits sat 2.2e-7
//! below. It was re-recorded again (50 245.225 159 181 03 before, 2.2e-3
//! higher) when sphere faces bounded by latitudes and meridians of one frame
//! began reading their exact `(u, v)` polygon, poles included (#2303): the
//! holder's four octant faces, three quarter great circles meeting at right
//! angles, had read the corner at their pole cut off, 2.5e-5 short of their
//! closed form πr²/2 = 14.137 166 941 154 07 (r = 3), which they now meet to
//! 2e-14. Every other face's term is unchanged. It was re-recorded again
//! (50 245.227 377 378 08 before, 8.1e-4 higher) when sphere faces began
//! reading their own boundary however it is stored (#2938): the holder has
//! four more such octants, each with one circle 1e-9 off the sphere's centre
//! in the file, which the exact polygon declines and the 128-chord trim had
//! read with its corner cut off. They now meet the same closed form, and an
//! independent reading of their stored curves (checked below). It was
//! re-recorded again (50 245.228 189 240 92 before, 1e-11 of it higher) when
//! trimmed NURBS faces began reading their own boundary (#2966), and again
//! (50 245.228 189 744 46 before, 3.8e-4 lower) when torus faces with a fitted
//! trim began reading theirs: the holder has four, each with one spline up to
//! 4.9e-4 off its torus, and they now meet an independent reading of their
//! stored curves to 4e-10 (checked below). Every other face's term is
//! unchanged. It was re-recorded again (50 245.227 810 617 88 before, 5.7e-4
//! higher) when NURBS faces whose carrier shrinks to a point at an end of `u`
//! began reading that point as a pole, as at an end of `v`: the holder has
//! two such corner blends, and they had read 2.5e-3 and 1.1e-2 off an
//! independent reading of their stored curves that they now meet to 1.5e-4
//! and 1.6e-3 (checked below; the curves lie up to 3.2e-4 off the carriers,
//! so no reading meets it more closely than that). Every other face's term is
//! unchanged. The probe sits 1.5e-7 below the converged 50 245.236 12.

#![allow(clippy::expect_used, clippy::unwrap_used)]

#[path = "../../operations/tests/fitted_face_oracle/mod.rs"]
mod fitted_face_oracle;

use remus_check::properties::face_cache::{
    enable_thread_face_cache, integrate_face_volume_about_memoized, set_thread_face_cache_limits,
    thread_face_cache_stats,
};
use remus_io::arena_io::{deserialize_solids, serialize_solids};
use remus_io::step::reader::read_step;
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::face_area;
use remus_operations::validate::{ValidationOptions, validate_solid_with_budget_probes};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Fixture, then (faces, signed volume) of its one measured outer shell.
const FIXTURES: [(&str, &str, usize, f64); 4] = [
    (
        "hammer holder",
        include_str!("data/shapr3d_hammer_holder.step"),
        160,
        50_245.228_378_905_12,
    ),
    (
        "bored plate",
        include_str!("data/openzcad_a_export_bored_plate.step"),
        7,
        8_814.601_836_602_664,
    ),
    (
        "analytic fillet plate",
        include_str!("data/openzcad_e_analytic_fillet_plate.step"),
        10,
        9_522.743_338_823_033,
    ),
    (
        "NURBS fillet plate",
        include_str!("data/openzcad_e_nurbs_fillet_plate.step"),
        10,
        9_499.999_999_999_985,
    ),
];

/// The sphere faces of `solid` read at the projection of their trims: for each, the term
/// the probe sums about the origin and the same term from the stored boundary
/// alone. A face is the fan of spherical triangles from its middle to dense
/// points of its curves; Richardson extrapolation takes out the chords.
fn fitted_sphere_faces(topo: &Topology, solid: SolidId) -> Vec<(f64, f64)> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut out = Vec::new();
    for id in solid_faces(topo, solid).expect("faces") {
        let face = topo.face(id).unwrap();
        let FaceSurface::Sphere(sphere) = face.surface() else {
            continue;
        };
        let wire = topo.wire(face.outer_wire()).unwrap();
        let term = integrate_face_volume_about_memoized(topo, id, 5, origin).unwrap();
        if term.fitted_boundary.is_none() {
            continue;
        }
        assert!(face.inner_wires().is_empty(), "one loop each on this body");
        let read = |count: u32| {
            let mut points: Vec<Vec3> = Vec::new();
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                let [p, q] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
                let (a, b) = edge.strict_domain().unwrap();
                let mut run: Vec<Vec3> = (0..=count)
                    .map(|i| {
                        let t = a + (b - a) * f64::from(i) / f64::from(count);
                        let at = edge.curve().evaluate_with_endpoints(t, p, q);
                        (at - sphere.center()).normalize().unwrap()
                    })
                    .collect();
                if !oe.is_forward() {
                    run.reverse();
                }
                points.extend(run);
            }
            let zero = Vec3::new(0.0, 0.0, 0.0);
            let middle = points.iter().fold(zero, |sum, n| sum + *n);
            let m = middle.normalize().unwrap();
            let next = points.iter().cycle().skip(1);
            points
                .iter()
                .zip(next)
                .fold((0.0, zero), |(angle, area), (a, b)| {
                    let across = a.cross(*b);
                    let half = m.dot(across).atan2(1.0 + m.dot(*a) + a.dot(*b) + b.dot(m));
                    (angle + 2.0 * half, area + across * 0.5)
                })
        };
        let ((a, u), (b, v)) = (read(1024), read(2048));
        let (angle, area) = (b + (b - a) / 3.0, v + (v - u) * (1.0 / 3.0));
        let r = sphere.radius();
        let volume = (r * angle + (sphere.center() - origin).dot(area)) * r * r / 3.0;
        let sign = if face.is_reversed() { -1.0 } else { 1.0 };
        out.push((term.volume, sign * volume));
    }
    out
}

/// The torus faces of `solid` read on their own boundary, each with the term
/// the probe sums about the origin and the same term from the stored curves
/// alone: Green's theorem in the torus's two angles, columns round the tube
/// summed by Gauss points and the loop by the trapezoidal rule over dense
/// points at their feet, extrapolated. One loop that winds neither way.
fn fitted_torus_faces(topo: &Topology, solid: SolidId) -> Vec<(f64, f64)> {
    use std::f64::consts::TAU;
    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut out = Vec::new();
    for id in solid_faces(topo, solid).expect("faces") {
        let face = topo.face(id).unwrap();
        let FaceSurface::Torus(torus) = face.surface() else {
            continue;
        };
        let term = integrate_face_volume_about_memoized(topo, id, 5, origin).unwrap();
        if term.fitted_boundary.is_none() {
            continue;
        }
        assert!(face.inner_wires().is_empty(), "one loop each on this body");
        let (major, minor) = (torus.major_radius(), torus.minor_radius());
        let from = torus.center() - origin;
        let density = |u: f64, v: f64| {
            let radial = torus.x_axis() * u.cos() + torus.y_axis() * u.sin();
            let normal = radial * v.cos() + torus.z_axis() * v.sin();
            let across = minor.mul_add(v.cos(), major);
            let from_axis = radial * major + normal * minor;
            (from + from_axis).dot(normal) * minor * across / 3.0
        };
        let column = |u: f64, low: f64, high: f64| {
            let (middle, half) = (f64::midpoint(low, high), 0.5 * (high - low));
            remus_math::quadrature::gauss_legendre_points(12)
                .iter()
                .map(|q| q.w * half * density(u, half.mul_add(q.x, middle)))
                .sum::<f64>()
        };
        let read = |count: u32| {
            let mut points: Vec<(f64, f64)> = Vec::new();
            for oe in topo.wire(face.outer_wire()).unwrap().edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                let [p, q] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
                let (a, b) = edge.strict_domain().unwrap();
                for i in 0..=count {
                    let i = if oe.is_forward() { i } else { count - i };
                    let t = a + (b - a) * f64::from(i) / f64::from(count);
                    let at = edge.curve().evaluate_with_endpoints(t, p, q) - torus.center();
                    let (x, y) = (at.dot(torus.x_axis()), at.dot(torus.y_axis()));
                    let (mut u, mut v) =
                        (y.atan2(x), at.dot(torus.z_axis()).atan2(x.hypot(y) - major));
                    if let Some(&(before, beside)) = points.last() {
                        u += ((before - u) / TAU).round() * TAU;
                        v += ((beside - v) / TAU).round() * TAU;
                    }
                    points.push((u, v));
                }
            }
            let (first, last) = (points[0], points[points.len() - 1]);
            assert!((first.0 - last.0).hypot(first.1 - last.1) < 1e-3, "closed");
            let next = points.iter().cycle().skip(1);
            -points
                .iter()
                .zip(next)
                .map(|(&(u, v), &(to, up))| {
                    (to - u) * 0.5 * (column(u, first.1, v) + column(to, first.1, up))
                })
                .sum::<f64>()
        };
        let (coarse, fine) = (read(1024), read(2048));
        let volume = fine + (fine - coarse) / 3.0;
        let sign = if face.is_reversed() { -1.0 } else { 1.0 };
        out.push((term.volume, sign * volume));
    }
    out
}

/// The NURBS faces of `solid` whose carrier shrinks to a point at an end of
/// `u` and at no end of `v`, each with the term the probe sums about the
/// origin and the same term from the stored curves alone: Green's theorem in
/// the carrier's parameters, columns summed from the pole by Gauss points in
/// every knot span and the loop by the trapezoidal rule over dense points at
/// their feet, extrapolated. A point on the pole ends an empty column, so
/// which `v` it is given does not matter.
fn u_pole_nurbs_faces(topo: &Topology, solid: SolidId) -> Vec<(f64, f64)> {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut out = Vec::new();
    for id in solid_faces(topo, solid).expect("faces") {
        let face = topo.face(id).unwrap();
        let FaceSurface::Nurbs(s) = face.surface() else {
            continue;
        };
        let net = s.control_points();
        let point = |row: Vec<Point3>| row.iter().all(|&p| (p - row[0]).length() < 1e-7);
        let last = net[0].len() - 1;
        let at_v = [0, last].map(|j| point(net.iter().map(|row| row[j]).collect()));
        let at_u = [0, net.len() - 1].map(|i| point(net[i].clone()));
        let (low, high) = s.domain_u();
        let (pole, tip) = match (at_u, at_v) {
            ([true, false], [false, false]) => (low, net[0][0]),
            ([false, true], [false, false]) => (high, net[net.len() - 1][0]),
            _ => continue,
        };
        assert!(face.inner_wires().is_empty(), "one loop each on this body");
        let term = integrate_face_volume_about_memoized(topo, id, 5, origin).unwrap();
        let mut stops = s.knots_u().to_vec();
        stops.dedup();
        let column = |u: f64, v: f64| -> f64 {
            let inside = |k: &f64| *k > pole.min(u) && *k < pole.max(u);
            let mut ends = vec![pole.min(u)];
            ends.extend(stops.iter().copied().filter(inside));
            ends.push(pole.max(u));
            let sum: f64 = ends
                .windows(2)
                .map(|span| {
                    let (middle, half) =
                        (f64::midpoint(span[0], span[1]), 0.5 * (span[1] - span[0]));
                    remus_math::quadrature::gauss_legendre_points(8)
                        .iter()
                        .map(|q| {
                            let d = s.derivatives(half.mul_add(q.x, middle), v, 1);
                            q.w * half * d[0][0].dot(d[1][0].cross(d[0][1])) / 3.0
                        })
                        .sum::<f64>()
                })
                .sum();
            if u >= pole { sum } else { -sum }
        };
        let (left, right) = s.domain_v();
        let foot = |at: Point3, from: Option<(f64, f64)>| {
            let away = |(u, v): (f64, f64)| (s.evaluate(u, v) - at).length();
            let (mut u, mut v) = from.unwrap_or_else(|| {
                (0..=60)
                    .flat_map(|i| (0..=60).map(move |j| (i, j)))
                    .map(|(i, j)| {
                        (
                            low + (high - low) * f64::from(i) / 60.0,
                            left + (right - left) * f64::from(j) / 60.0,
                        )
                    })
                    .min_by(|a, b| away(*a).total_cmp(&away(*b)))
                    .unwrap()
            });
            for _ in 0..50 {
                let d = s.derivatives(u, v, 1);
                let miss = (at - origin) - d[0][0];
                let (a, b) = (d[1][0], d[0][1]);
                let damping = 1e-12 * (a.dot(a) + b.dot(b));
                let (aa, ab, bb) = (a.dot(a) + damping, a.dot(b), b.dot(b) + damping);
                let det = aa * bb - ab * ab;
                let (x, y) = (a.dot(miss), b.dot(miss));
                u = (u + (bb * x - ab * y) / det).clamp(low, high);
                v = (v + (aa * y - ab * x) / det).clamp(left, right);
            }
            assert!(away((u, v)) < 1e-3, "a stored curve leaves its face");
            (u, v)
        };
        let read = |count: u32| {
            let mut points: Vec<(f64, f64)> = Vec::new();
            for oe in topo.wire(face.outer_wire()).unwrap().edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                let [p, q] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
                let (a, b) = edge.strict_domain().unwrap();
                let mut feet: Vec<Option<(f64, f64)>> = Vec::new();
                for i in 0..=count {
                    let i = if oe.is_forward() { i } else { count - i };
                    let t = a + (b - a) * f64::from(i) / f64::from(count);
                    let at = edge.curve().evaluate_with_endpoints(t, p, q);
                    let before = feet.last().copied().flatten();
                    feet.push(((at - tip).length() > 1e-6).then(|| foot(at, before)));
                }
                for i in 0..feet.len() {
                    let beside = [i.checked_sub(1), Some(i + 1)];
                    let next = || {
                        beside
                            .into_iter()
                            .flatten()
                            .find_map(|j| feet.get(j).copied().flatten())
                    };
                    points.push(feet[i].unwrap_or_else(|| (pole, next().unwrap().1)));
                }
            }
            let next = points.iter().cycle().skip(1);
            let (area, volume) =
                points
                    .iter()
                    .zip(next)
                    .fold((0.0, 0.0), |(area, volume), (&(u, v), &(to, up))| {
                        (
                            area + (up - v) * 0.5 * (u + to),
                            volume + (up - v) * 0.5 * (column(u, v) + column(to, up)),
                        )
                    });
            volume * f64::signum(area)
        };
        let (coarse, fine) = (read(512), read(1024));
        let volume = fine + (fine - coarse) / 3.0;
        let sign = if face.is_reversed() { -1.0 } else { 1.0 };
        out.push((term.volume, sign * volume));
    }
    out
}

struct CacheOff;

impl Drop for CacheOff {
    fn drop(&mut self) {
        set_thread_face_cache_limits(0, 0);
    }
}

type Reading = (String, Vec<(usize, usize, usize, u64)>, Vec<u64>);

fn read(topo: &Topology, solid: SolidId) -> Reading {
    let (report, probes) =
        validate_solid_with_budget_probes(topo, solid, &ValidationOptions::default())
            .expect("strict validation runs");
    let areas = solid_faces(topo, solid)
        .expect("faces")
        .into_iter()
        .map(|face| face_area(topo, face, 0.08).expect("face area").to_bits())
        .collect();
    (
        format!("{report:?}"),
        probes
            .shells
            .iter()
            .map(|p| (p.shell, p.order, p.faces, p.signed_volume.to_bits()))
            .collect(),
        areas,
    )
}

/// Report, probe shells/orders/face counts and face areas exactly; the
/// signed volume to relative 1e-12 (see the module docs).
fn assert_agrees(cached: &Reading, uncached: &Reading, label: &str) {
    assert_eq!(cached.0, uncached.0, "{label}: report");
    assert_eq!(cached.2, uncached.2, "{label}: face areas");
    assert_eq!(cached.1.len(), uncached.1.len(), "{label}: probes");
    for (c, u) in cached.1.iter().zip(&uncached.1) {
        assert_eq!((c.0, c.1, c.2), (u.0, u.1, u.2), "{label}: probe");
        let (c, u) = (f64::from_bits(c.3), f64::from_bits(u.3));
        assert!(
            (c - u).abs() <= u.abs() * 1e-12,
            "{label}: signed volume {c} vs uncached {u}"
        );
    }
}

#[test]
fn b28_probes_are_identical_with_the_face_cache() {
    set_thread_face_cache_limits(0, 0);
    let _off = CacheOff;
    let order = remus_check::properties::PropertiesOptions::default().gauss_order;
    for (label, step, faces, signed) in FIXTURES {
        let mut topo = Topology::new();
        let solids = read_step(step, &mut topo).expect("import");
        assert_eq!(solids.len(), 1, "{label}");
        let solid = solids[0];

        set_thread_face_cache_limits(0, 0);
        let uncached = read(&topo, solid);
        assert!(!uncached.0.contains("Error"), "{label}: strictly valid");
        assert_eq!(uncached.1.len(), 1, "{label}: one measured shell");
        let (shell, probe_order, probe_faces, bits) = uncached.1[0];
        assert_eq!(
            (shell, probe_order, probe_faces),
            (0, order, faces),
            "{label}"
        );
        let measured = f64::from_bits(bits);
        assert!(
            (measured - signed).abs() <= signed.abs() * 1e-12,
            "{label}: signed volume {measured} moved from the recorded {signed}"
        );
        // The faces read on their fitted boundary: eight on the hammer
        // holder, none on the plates.
        let fitted = fitted_face_oracle::assert_fitted_faces_match(&topo, solid, 1e-9);
        assert_eq!(fitted, usize::from(label == "hammer holder") * 8, "{label}");
        let spheres = fitted_sphere_faces(&topo, solid);
        // Its four octants with a circle just off the sphere.
        for (kernel, oracle) in &spheres {
            assert!(
                (kernel - oracle).abs() <= 1e-9,
                "{label}: {kernel} vs oracle {oracle}"
            );
        }
        assert_eq!(
            spheres.len(),
            usize::from(label == "hammer holder") * 4,
            "{label}"
        );

        // Its four blends with a spline trim.
        let tori = fitted_torus_faces(&topo, solid);
        for (kernel, oracle) in &tori {
            assert!(
                (kernel - oracle).abs() <= 1e-9,
                "{label}: {kernel} vs oracle {oracle}"
            );
        }
        assert_eq!(
            tori.len(),
            usize::from(label == "hammer holder") * 4,
            "{label}"
        );

        // Its two corner blends that run out to a point.
        let poles = u_pole_nurbs_faces(&topo, solid);
        for (kernel, oracle) in &poles {
            assert!(
                (kernel - oracle).abs() <= 2e-3,
                "{label}: {kernel} vs oracle {oracle}"
            );
        }
        assert_eq!(
            poles.len(),
            usize::from(label == "hammer holder") * 2,
            "{label}"
        );

        enable_thread_face_cache();
        let cold = read(&topo, solid);
        let before_warm = thread_face_cache_stats();
        let warm = read(&topo, solid);
        let after_warm = thread_face_cache_stats();
        assert_agrees(&cold, &uncached, &format!("{label}: cold cache"));
        assert_eq!(warm, cold, "{label}: warm cache replays the cold pass");
        assert_eq!(
            after_warm.misses, before_warm.misses,
            "{label}: warm must hit"
        );

        // A deserialized copy in a fresh topology is the same content.
        let bytes = serialize_solids(&topo, &[solid]).expect("serialize");
        let mut copy = Topology::new();
        let copied = deserialize_solids(&bytes, &mut copy).expect("deserialize")[0];
        let before_copy = thread_face_cache_stats();
        assert_eq!(
            read(&copy, copied),
            cold,
            "{label}: deserialized copy replays the cold pass"
        );
        assert_eq!(
            thread_face_cache_stats().misses,
            before_copy.misses,
            "{label}: the copy must hit"
        );
    }
}
