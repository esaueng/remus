//! A wall's foot rounded through a valley (or over a ridge) of radius 1 in the
//! floor it stands on: one tangent chain, flat for 10, turning 30° about the
//! round's axis, then up (or down) a ramp 8 long.
//!
//! The cascade builds the round as one walked band, rational quadratic
//! sections joined linearly between stations, whose boundary runs along its
//! carrier's iso rows and end sections. `solid_area_with_ruled_walls` read it
//! on its mesh, 2.6e-3 to 9.6e-3 mm² high at a deflection of 1e-4. It now
//! integrates the stored rectangle.
//!
//! Oracles: the area and volume in closed form (Pappus through the turn,
//! derived below), and the band's own area integrated here by Gauss–Legendre
//! with central differences, independently of `remus-check`.
#![allow(clippy::unwrap_used, clippy::expect_used, missing_docs)]

use remus_math::curves::Circle3D;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

const TOL: f64 = 1e-7;
const RHO: f64 = 1.0;
const FLAT: f64 = 10.0;
const RAMP: f64 = 8.0;
const TURN: f64 = PI / 6.0;
const DEFLECTION: f64 = 1e-4;

#[derive(Clone, Copy)]
enum Seg {
    Line([f64; 2], [f64; 2]),
    /// Centre, radius, start angle, signed sweep.
    Arc([f64; 2], f64, f64, f64),
}

fn sign(ridge: bool) -> f64 {
    if ridge { -1.0 } else { 1.0 }
}

/// The ramp's start, direction and upward normal in xz.
fn ramp(ridge: bool) -> ([f64; 2], [f64; 2], [f64; 2]) {
    let k = sign(ridge);
    let (s, c) = (0.5, 0.75f64.sqrt());
    ([RHO * s, k * RHO * (1.0 - c)], [c, k * s], [-k * s, c])
}

/// The floor's profile in xz (`top` = `None`) or the wall's, up to `top`.
fn profile(ridge: bool, top: Option<f64>) -> Vec<Seg> {
    let (p1, t, n) = ramp(ridge);
    let p2 = [p1[0] + RAMP * t[0], p1[1] + RAMP * t[1]];
    let low = -10.0;
    let at = |z: f64| [p2[0] + (z - p2[1]) / n[1] * n[0], z];
    let mut lp = vec![Seg::Line([-FLAT, low], at(low))];
    let last = if let Some(h) = top {
        lp.push(Seg::Line(at(low), at(h)));
        lp.push(Seg::Line(at(h), [-FLAT, h]));
        [-FLAT, h]
    } else {
        let k = sign(ridge);
        lp.push(Seg::Line(at(low), p2));
        lp.push(Seg::Line(p2, p1));
        lp.push(Seg::Arc(
            [0.0, k * RHO],
            RHO,
            -k * FRAC_PI_2 + k * TURN,
            -k * TURN,
        ));
        lp.push(Seg::Line([0.0, 0.0], [-FLAT, 0.0]));
        [-FLAT, 0.0]
    };
    lp.push(Seg::Line(last, [-FLAT, low]));
    lp
}

/// Area (Green's theorem, exact for lines and arcs) and perimeter.
fn area_and_perimeter(segs: &[Seg]) -> (f64, f64) {
    let (mut area, mut length) = (0.0, 0.0);
    for s in segs {
        match *s {
            Seg::Line(a, b) => {
                area += 0.5 * (a[0] * b[1] - b[0] * a[1]);
                length += (b[0] - a[0]).hypot(b[1] - a[1]);
            }
            Seg::Arc(c, r, t0, dt) => {
                // ½∮(x dz − z dx) over x = cx + r cos t, z = cz + r sin t.
                let t1 = t0 + dt;
                area += 0.5
                    * (r * r * dt + c[0] * r * (t1.sin() - t0.sin())
                        - c[1] * r * (t1.cos() - t0.cos()));
                length += r * dt.abs();
            }
        }
    }
    (area.abs(), length)
}

/// The rounded part's area and volume in closed form, and the band's own area.
///
/// Along the flat and the ramp the round takes a strip `r` wide from the wall
/// and the floor and adds a quarter cylinder. Through the turn, about the
/// valley's axis, the floor strip is `ρ r` per radian, the wall's annular
/// sector `(2ρr ∓ r²)/2` and the band, by Pappus, `r((ρ ∓ r)π/2 ± r)`. Each end
/// face gains the spandrel `A = r²(1 − π/4)`. The fill is `A` along the
/// straight runs and `ρA ∓ M` per radian through the turn, `M = r³(5/6 − π/4)`
/// the spandrel's moment about the corner's line.
fn closed_form(r: f64, ridge: bool) -> (f64, f64, f64) {
    let k = sign(ridge);
    let (af, pf) = area_and_perimeter(&profile(ridge, None));
    let (aw, pw) = area_and_perimeter(&profile(ridge, Some(12.0)));
    // The floor's profile lies within the wall's: their shared face on y = 0.
    let base_area = 6.0f64.mul_add(pf, 2.0 * af) + 5.0f64.mul_add(pw, 2.0 * aw) - 2.0 * af;
    let base_volume = 6.0f64.mul_add(af, 5.0 * aw);
    let straight = FLAT + RAMP;
    let band = straight * FRAC_PI_2 * r + TURN * r * ((RHO - k * r) * FRAC_PI_2 + k * r);
    let taken = straight * 2.0 * r + TURN * RHO * r + TURN * 0.5 * (2.0 * RHO * r - k * r * r);
    let spandrel = r * r * (1.0 - FRAC_PI_4);
    let moment = r.powi(3) * (5.0 / 6.0 - FRAC_PI_4);
    let area = base_area - taken + band + 2.0 * spandrel;
    let volume = base_volume + spandrel * straight + TURN * (RHO * spandrel - k * moment);
    (area, volume, band)
}

fn sketch(topo: &mut Topology, origin: Point3, segs: &[Seg]) -> FaceId {
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let at = |p: [f64; 2]| origin + x * p[0] + y * p[1];
    let mut spans = Vec::new();
    for s in segs {
        match *s {
            Seg::Line(a, _) => spans.push((at(a), EdgeCurve::Line, None)),
            Seg::Arc(c, r, start, sweep) => {
                // A clockwise arc on the mirrored circle, so its trim rises.
                let n = x.cross(y);
                let (nrm, v, t0) = if sweep >= 0.0 {
                    (n, y, start)
                } else {
                    (-n, -y, -start)
                };
                let circle = Circle3D::with_axes(at(c), nrm, r, x, v).unwrap();
                let p = at([c[0] + r * start.cos(), c[1] + r * start.sin()]);
                spans.push((p, EdgeCurve::Circle(circle), Some((t0, t0 + sweep.abs()))));
            }
        }
    }
    let verts: Vec<_> = spans
        .iter()
        .map(|s| topo.add_vertex(Vertex::new(s.0, TOL)))
        .collect();
    let n = spans.len();
    let mut edges = Vec::new();
    for (i, (_, curve, trim)) in spans.into_iter().enumerate() {
        let mut e = Edge::with_tolerance(verts[i], verts[(i + 1) % n], curve, trim.map(|_| TOL));
        e.set_trim(trim);
        edges.push(OrientedEdge::new(topo.add_edge(e), true));
    }
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = remus_topology::builder::wire_plane(topo, wire).unwrap();
    topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }))
}

/// The profile extruded along y from `y0` by `w` (toward −y where negative).
fn prism(topo: &mut Topology, segs: &[Seg], y0: f64, w: f64) -> SolidId {
    let top = if w > 0.0 { y0 + w } else { y0 };
    let face = sketch(topo, Point3::new(0.0, top, 0.0), segs);
    remus_operations::extrude::extrude_preserving_curves(
        topo,
        face,
        Vec3::new(0.0, -1.0, 0.0),
        w.abs(),
    )
    .unwrap()
}

fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in solid_edges(topo, solid).unwrap() {
        let d = remus_operations::distance::point_to_edge(topo, p, e)
            .unwrap()
            .distance;
        if d < best.0 {
            best = (d, Some(e));
        }
    }
    assert!(best.0 < 1e-6, "no foot edge at {p:?}");
    best.1.unwrap()
}

/// The floor and wall fused, and the foot rounded `r` by the cascade.
fn rounded_foot(topo: &mut Topology, r: f64, ridge: bool) -> SolidId {
    let floor = prism(topo, &profile(ridge, None), 0.0, 6.0);
    let wall = prism(topo, &profile(ridge, Some(12.0)), 0.0, -5.0);
    let base = boolean(topo, BooleanOp::Fuse, floor, wall).unwrap();
    let foot = edge_at(topo, base, Point3::new(-5.0, 0.0, 0.0));
    remus_operations::blend_ops::fillet_cascade_mitered(topo, base, &[foot], r)
        .unwrap()
        .solid
}

/// The one NURBS face: the band.
fn band(topo: &Topology, solid: SolidId) -> (FaceId, NurbsSurface) {
    let mut found = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|f| match topo.face(f).unwrap().surface() {
            FaceSurface::Nurbs(s) => Some((f, s.clone())),
            _ => None,
        });
    let one = found.next().expect("a NURBS band");
    assert!(found.next().is_none(), "one NURBS face");
    one
}

fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let legendre = |z: f64| {
        let (mut p0, mut p1) = (1.0, z);
        for k in 2..=n {
            let p2 = ((2 * k - 1) as f64 * z * p1 - (k - 1) as f64 * p0) / k as f64;
            p0 = p1;
            p1 = p2;
        }
        (p1, n as f64 * (z * p1 - p0) / (z * z - 1.0))
    };
    (0..n)
        .map(|i| {
            let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            for _ in 0..64 {
                let (p, dp) = legendre(z);
                z -= p / dp;
            }
            let (_, dp) = legendre(z);
            (z, 2.0 / ((1.0 - z * z) * dp * dp))
        })
        .collect()
}

/// The stored surface's area over its whole rectangle, span by span, from
/// central differences of its points alone.
fn stored_rectangle_area(s: &NurbsSurface) -> f64 {
    let rule = gauss_legendre(16);
    let spans = |knots: &[f64]| {
        let mut k = knots.to_vec();
        k.dedup();
        k.windows(2).map(|w| (w[0], w[1])).collect::<Vec<_>>()
    };
    // Stay inside this station interval even when a span is very short.
    let step = |x: f64, a: f64, b: f64| 5e-6_f64.min(0.5 * (x - a).min(b - x));
    let mut area = 0.0;
    for (ua, ub) in spans(s.knots_u()) {
        for (va, vb) in spans(s.knots_v()) {
            for &(xu, wu) in &rule {
                for &(xv, wv) in &rule {
                    let u = 0.5 * (ua + ub + (ub - ua) * xu);
                    let v = 0.5 * (va + vb + (vb - va) * xv);
                    let h = step(u, ua, ub);
                    let su = (s.evaluate(u + h, v) - s.evaluate(u - h, v)) * (0.5 / h);
                    let h = step(v, va, vb);
                    let sv = (s.evaluate(u, v + h) - s.evaluate(u, v - h)) * (0.5 / h);
                    area += wu * wv * su.cross(sv).length() * 0.25 * (ub - ua) * (vb - va);
                }
            }
        }
    }
    area
}

struct Reading {
    natural: bool,
    /// `solid_area_with_ruled_walls` at two deflections.
    area: f64,
    coarse: f64,
    volume: f64,
    /// The stored band's area less the exact round's.
    walk: f64,
}

fn read(r: f64, ridge: bool) -> Reading {
    let mut topo = Topology::new();
    let solid = rounded_foot(&mut topo, r, ridge);
    let (face, surface) = band(&topo, solid);
    assert_eq!((surface.degree_u(), surface.degree_v()), (2, 1));
    let area_at = |deflection| {
        remus_operations::measure::solid_area_with_ruled_walls(&topo, solid, deflection).unwrap()
    };
    let natural =
        remus_check::properties::face_integrator::nurbs_face_is_natural_rectangle(&topo, face)
            .unwrap();
    let reference = stored_rectangle_area(&surface);
    let area = area_at(DEFLECTION);
    if natural {
        let mut options = remus_operations::measure::mass_properties_default_options();
        options.gauss_order = remus_math::quadrature::MAX_ORDER;
        options.max_depth = 12;
        options.adaptive_eps = 1e-9;
        let measured = remus_check::properties::face_integrator::integrate_face_with_options(
            &topo, face, &options,
        )
        .unwrap()
        .area;
        assert!(
            (measured - reference).abs() < 1e-9 * reference,
            "band at r {r}: integral {measured} vs independent {reference}"
        );
        let rest = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .filter(|id| *id != face)
            .map(|id| {
                remus_check::properties::face_integrator::integrate_face_with_options(
                    &topo, id, &options,
                )
                .unwrap()
                .area
            })
            .sum::<f64>();
        assert!(
            ((area - rest) - reference).abs() < 1e-9 * reference,
            "public reading at r {r}: remaining band {} vs independent {reference}",
            area - rest
        );
    } else {
        let mesh = remus_operations::measure::solid_surface_area(&topo, solid, DEFLECTION).unwrap();
        assert_eq!(
            area.to_bits(),
            mesh.to_bits(),
            "short band must follow the trim-aware route"
        );
    }
    Reading {
        natural,
        area,
        coarse: area_at(10.0 * DEFLECTION),
        volume: remus_operations::measure::mass_properties(&topo, solid)
            .unwrap()
            .mass,
        walk: reference - closed_form(r, ridge).2,
    }
}

/// The band is its carrier's whole rectangle, so the area is read on the
/// stored surface at any deflection, and agrees with the closed form up to
/// the walk's own chords.
fn check(r: f64, ridge: bool) {
    let tag = if ridge { "ridge" } else { "valley" };
    let (area, volume, _) = closed_form(r, ridge);
    let got = read(r, ridge);
    assert!(
        got.natural,
        "{tag} r {r}: the band is not its whole rectangle"
    );
    // Changing deflection checks routing. The independent band integral
    // above checks accuracy.
    assert!(
        (got.coarse - got.area).abs() < 1e-9,
        "{tag} r {r}: area {} at 1e-3 but {} at 1e-4",
        got.coarse,
        got.area
    );
    // The walk joins its sections linearly, within a chord (1.5e-4 here) of
    // the exact round. Its band and the contact polylines on the planar faces
    // move the area and the fill by a few 1e-5.
    assert!(got.walk.abs() < 1e-4, "{tag} r {r}: walk {:e}", got.walk);
    assert!(
        (got.area - area).abs() < 1e-4,
        "{tag} r {r}: area {} against {area}: off {:e}",
        got.area,
        got.area - area
    );
    assert!(
        (got.volume - volume).abs() < 1e-4,
        "{tag} r {r}: volume {} against {volume}: off {:e}",
        got.volume,
        got.volume - volume
    );
}

/// Valley rounds whose mesh areas ran 2.6e-3 to 4.0e-3 mm² high.
#[test]
fn a_valley_foot_round_measures_its_area() {
    for r in [0.5, 0.534_400_885_699_859_2, 0.512_695_043_062_157_9] {
        check(r, false);
    }
}

/// The ridge draws, which read 2.6e-3 and 9.6e-3 mm² high.
#[test]
fn a_ridge_foot_round_measures_its_area() {
    for r in [0.5, 0.273_464_318_082_885_9] {
        check(r, true);
    }
}

/// Draws that already passed: a hair under the valley's radius and at it.
#[test]
fn near_limit_valley_rounds_still_measure() {
    check(0.99999, false);
    check(1.0, false);
}

/// A large ridge round near the end-section limit must remain accurate
/// whether the walker reaches the end or leaves a short contact.
#[test]
fn a_large_ridge_round_retains_its_accuracy() {
    let r = 0.963_891_781_961_317_8;
    let (area, volume, _) = closed_form(r, true);
    let got = read(r, true);
    assert!((got.area - area).abs() < 1e-3, "off {:e}", got.area - area);
    assert!((got.volume - volume).abs() < 1e-4);
}

/// A band whose contact stops short of its carrier's end is not the whole
/// rectangle: the integrator's own witness declines it, so the area query
/// keeps the boundary-aware route for it.
#[test]
fn a_short_contact_is_not_the_whole_rectangle() {
    let mut topo = Topology::new();
    let solid = rounded_foot(&mut topo, 0.5, false);
    let (face, _) = band(&topo, solid);
    let natural = |topo: &Topology| {
        remus_check::properties::face_integrator::nurbs_face_is_natural_rectangle(topo, face)
            .unwrap()
    };
    assert!(natural(&topo));
    let edges: Vec<_> = topo
        .wire(topo.face(face).unwrap().outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .collect();
    let mut shortened = 0;
    for e in edges {
        let edge = topo.edge(e).unwrap();
        if let (EdgeCurve::NurbsCurve(_), Some((a, b))) = (edge.curve(), edge.trim()) {
            for fraction in [0.5, 1.0 - 1e-8] {
                let mut short = topo.clone();
                short
                    .edge_mut(e)
                    .unwrap()
                    .set_trim(Some((a, f64::mul_add(fraction, b - a, a))));
                assert!(!natural(&short), "{e:?} at {fraction} still reads whole");
                if shortened == 0 && fraction > 0.9 {
                    let direct =
                        remus_operations::measure::solid_surface_area(&short, solid, DEFLECTION)
                            .unwrap();
                    let routed = remus_operations::measure::solid_area_with_ruled_walls(
                        &short, solid, DEFLECTION,
                    )
                    .unwrap();
                    assert_eq!(direct.to_bits(), routed.to_bits());
                }
            }
            shortened += 1;
        }
    }
    assert_eq!(shortened, 4);
}
