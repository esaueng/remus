//! B366: a sphere cut by a box whose wall passes through the sphere's pole.
//!
//! The `modifier_ops` fuzz target cut an r6 sphere (8 equator segments) by
//! the box `[0, 3] x [-4, 1.5] x [2.5, 7.5]`. The box's `x = 0` wall is a
//! plane through the sphere's axis, so the hole it leaves in the northern
//! hemisphere is bounded by an arc through the north pole. The B-rep is
//! right (strictly valid, closed census, the material of a sphere less a
//! box), but its display mesh was open: 48 to 136 boundary half-edges
//! depending on the deflection, on both hemispheres and on four box walls.
//!
//! The latitude-band mesher's collar case took the holed hemisphere for a
//! polar pocket inside the equator. It qualified the hole as a loop winding
//! the axis only by its largest sorted longitude gap being at most a half
//! turn, and a loop through the pole covers exactly a half turn on each side
//! of it, so the gap is exactly `pi`. The collar it built sorted the hole's
//! samples by longitude, a boundary no neighbour shares. The loop must now
//! wind the axis once, monotonically, with every chord clear of the axis (by
//! the rounding of reading a sample's distance from it, not the deflection:
//! a tilted rim within the deflection of the axis still bounds a collar);
//! this face goes to the holed-hemisphere chart instead.
//!
//! Each case runs at three scales, unplaced and rigidly placed, and is read
//! against the closed form of a ball less a box: the B-rep (strict
//! validation, census), its material (ray-cast probes), `solid_volume`, and
//! the display mesh at several deflections including the fuzz harness's
//! (closed, edge-manifold, every triangle wound outward, enclosing
//! `solid_volume` to within its chord slab). Two controls bracket the pole:
//! a pocket clear of it, and a pocket holding it (a true collar, which the
//! band mesher still takes; an ignored ready repro for B370, whose collar
//! mesh closes but cuts under the sphere). A sphere band whose tilted upper
//! rim passes within the deflection of the axis must stay a collar (review
//! of #2228), with a ready repro for its mesh's slab (B370); its
//! `solid_volume` and `mass_properties` read the closed form (B371).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_bounding_box, solid_volume};
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Sphere radius in the unit frame (the fuzz case's).
const R: f64 = 6.0;

/// A box cut from the sphere, in the unit frame: `[lo, hi]` per axis.
#[derive(Clone, Copy, Debug)]
struct Case {
    name: &'static str,
    lo: [f64; 3],
    hi: [f64; 3],
}

/// The fuzz input: the `x = 0` wall runs through the north pole.
const FUZZ: Case = Case {
    name: "fuzz B366, x wall through the north pole",
    lo: [0.0, -4.0, 2.5],
    hi: [3.0, 1.5, 7.5],
};

/// A `y = 0` wall through the north pole: the hole's arc crosses the pole
/// along another longitude.
const Y_WALL: Case = Case {
    name: "y wall through the north pole",
    lo: [-4.0, 0.0, 2.5],
    hi: [1.5, 3.0, 7.5],
};

/// The same hole on the southern hemisphere.
const SOUTH: Case = Case {
    name: "x wall through the south pole",
    lo: [0.0, -4.0, -7.5],
    hi: [3.0, 1.5, -2.5],
};

/// Control: the pocket holds the pole, a true collar about the axis.
const POLE_INSIDE: Case = Case {
    name: "pocket holding the pole",
    lo: [-0.5, -4.0, 2.5],
    hi: [3.0, 1.5, 7.5],
};

/// Control: the pocket stops short of the pole.
const POLE_OUTSIDE: Case = Case {
    name: "pocket clear of the pole",
    lo: [0.5, -4.0, 2.5],
    hi: [3.0, 1.5, 7.5],
};

const SCALES: [f64; 3] = [1e-2, 1.0, 1e2];

/// Rigid placements applied to the built body, in units of the scale.
fn placements(s: f64) -> [Mat4; 3] {
    [
        Mat4::identity(),
        Mat4::translation(37.25 * s, -18.5 * s, 11.75 * s),
        Mat4::translation(-1.0e3 * s, 2.5e2 * s, 7.0e2 * s)
            * Mat4::rotation_z(0.3)
            * Mat4::rotation_x(0.7),
    ]
}

/// The body for `case` at scale `s`, placed by `place`.
fn build(case: Case, s: f64, place: &Mat4) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, R * s, 8).unwrap();
    let size = [0, 1, 2].map(|k| (case.hi[k] - case.lo[k]) * s);
    let tool = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
    transform_solid(
        &mut topo,
        tool,
        &Mat4::translation(case.lo[0] * s, case.lo[1] * s, case.lo[2] * s),
    )
    .unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, sphere, tool).unwrap();
    transform_solid(&mut topo, body, place).unwrap();
    (topo, body)
}

/// `int_0^x min(c, sqrt(rho^2 - t^2)) dt` for `|x| <= rho`, `c > 0`: odd in
/// `x`, linear while the chord height exceeds `c`, the circle's area
/// integral past it.
fn clipped_chord_integral(c: f64, x: f64, rho: f64) -> f64 {
    let sign = x.signum();
    let x = x.abs().min(rho);
    let area =
        |t: f64| 0.5 * (t * (rho * rho - t * t).max(0.0).sqrt() + rho * rho * (t / rho).asin());
    let knee = (rho * rho - c * c).max(0.0).sqrt();
    let value = if x <= knee {
        c * x
    } else {
        c * knee + area(x) - area(knee)
    };
    sign * value
}

/// Area of the disc of radius `rho` about the axis inside `[x0, x1] x [y0,
/// y1]`, for `y0 < 0 < y1`: closed form.
fn disc_in_rectangle(case: Case, rho: f64) -> f64 {
    let ([x0, y0, _], [x1, y1, _]) = (case.lo, case.hi);
    assert!(
        y0 <= 0.0 && y1 >= 0.0,
        "the oracle needs the axis's y in the box"
    );
    let (a, b) = (x0.max(-rho), x1.min(rho));
    if a >= b {
        return 0.0;
    }
    let column = |c: f64| clipped_chord_integral(c, b, rho) - clipped_chord_integral(c, a, rho);
    column(y1) + column(-y0)
}

/// Volume of the unit-frame ball of radius [`R`] less the box: the ball's
/// volume less the box's share, integrated over height from the closed-form
/// cross sections. Panels break at every height where the section's form
/// changes and are graded, so the quadrature is converged to rounding.
fn closed_form_volume(case: Case) -> f64 {
    let (z0, z1) = (case.lo[2].max(-R), case.hi[2].min(R));
    let ([x0, y0, _], [x1, y1, _]) = (case.lo, case.hi);
    let mut radii = vec![x0.abs(), x1.abs(), y0.abs(), y1.abs()];
    for x in [x0, x1] {
        for y in [y0, y1] {
            radii.push(x.hypot(y));
        }
    }
    let mut breaks = vec![z0, z1];
    for rho in radii {
        if rho < R {
            let z = (R * R - rho * rho).sqrt();
            breaks.extend([z, -z]);
        }
    }
    breaks.retain(|z| *z >= z0 && *z <= z1);
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup();
    let section = |z: f64| disc_in_rectangle(case, (R * R - z * z).max(0.0).sqrt());
    let mut removed = 0.0;
    for pair in breaks.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let panels = 256;
        for k in 0..panels {
            let (p, q) = (
                a + (b - a) * f64::from(k) / f64::from(panels),
                a + (b - a) * f64::from(k + 1) / f64::from(panels),
            );
            for g in gauss_legendre_points(20) {
                removed += 0.5 * (q - p) * g.w * section(0.5 * (q - p).mul_add(g.x, p + q));
            }
        }
    }
    4.0 / 3.0 * PI * R.powi(3) - removed
}

/// Signed distance to the unit-frame box (negative inside).
fn box_gap(case: Case, p: [f64; 3]) -> f64 {
    let d = [0, 1, 2].map(|k| (case.lo[k] - p[k]).max(p[k] - case.hi[k]));
    let outside = d.iter().map(|v| v.max(0.0).powi(2)).sum::<f64>().sqrt();
    outside + d[0].max(d[1]).max(d[2]).min(0.0)
}

/// The B-rep: strictly valid, two sphere faces and five box walls, and the
/// material of the ball less the box at lattice probes clear of both.
fn check_brep(case: Case, s: f64, place: &Mat4, topo: &Topology, body: SolidId, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let faces = solid_faces(topo, body).unwrap();
    let spheres = faces
        .iter()
        .filter(|&&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Sphere(_)))
        .count();
    let planes = faces
        .iter()
        .filter(|&&f| topo.face(f).unwrap().surface().is_planar())
        .count();
    assert_eq!((spheres, planes, faces.len()), (2, 5, 7), "{what}: census");

    let margin = 0.2;
    let mut probes = 0;
    for i in 0..=6 {
        for j in 0..=6 {
            for k in 0..=6 {
                let p = [
                    -1.0 + 5.0 * f64::from(i) / 6.0,
                    -5.0 + 7.5 * f64::from(j) / 6.0,
                    (if case.lo[2] > 0.0 { 1.0 } else { -6.5 }) + 5.5 * f64::from(k) / 6.0,
                ];
                let sphere_gap = p.iter().map(|v| v * v).sum::<f64>().sqrt() - R;
                let hole_gap = box_gap(case, p);
                let expected = if sphere_gap < -margin && hole_gap > margin {
                    PointClassification::Inside
                } else if sphere_gap > margin || hole_gap < -margin {
                    PointClassification::Outside
                } else {
                    continue;
                };
                let world = place.mul_point(Point3::new(p[0] * s, p[1] * s, p[2] * s));
                let got = classify_point(topo, body, world, &ClassifyOptions::default()).unwrap();
                assert_eq!(got, expected, "{what}: probe {p:?}");
                probes += 1;
            }
        }
    }
    assert!(probes > 150, "{what}: only {probes} probes read");
}

/// The display mesh at `deflection`: closed, edge-manifold, every triangle
/// wound with its face's outward normal, and, given `volume`, enclosing it to
/// within its chord slab. Returns the enclosed volume, its tetrahedra summed
/// about the sphere's centre so a placed body reads like an unplaced one
/// (B56).
fn check_mesh(
    topo: &Topology,
    body: SolidId,
    centre: Point3,
    deflection: f64,
    volume: Option<f64>,
    what: &str,
) -> f64 {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(topo, body, deflection, DEFAULT_ANGULAR_TOL)
            .unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh at deflection {deflection:e}"
    );
    let faces = solid_faces(topo, body).unwrap();
    let corner = |t: usize, k: usize| mesh.positions[mesh.indices[3 * t + k] as usize];
    let mut inverted = 0;
    for (index, &face_id) in faces.iter().enumerate() {
        let face = topo.face(face_id).unwrap();
        for t in offsets[index] as usize / 3..offsets[index + 1] as usize / 3 {
            let [a, b, c] = [0, 1, 2].map(|k| corner(t, k));
            let winding = (b - a).cross(c - a);
            let centroid = a + ((b - a) + (c - a)) * (1.0 / 3.0);
            let outward: Vec3 = match face.surface() {
                FaceSurface::Plane { .. } => face.effective_plane_normal().unwrap(),
                FaceSurface::Sphere(sphere) => {
                    let radial = centroid - sphere.center();
                    if face.is_reversed() { -radial } else { radial }
                }
                other => panic!("{what}: unexpected {} face", other.type_tag()),
            };
            if winding.dot(outward) <= 0.0 {
                inverted += 1;
            }
        }
    }
    assert_eq!(
        inverted, 0,
        "{what}: inward triangles at deflection {deflection:e}"
    );
    let (mut six, mut twice_area) = (0.0, 0.0);
    for t in 0..mesh.indices.len() / 3 {
        let [a, b, c] = [0, 1, 2].map(|k| corner(t, k) - centre);
        six += a.dot(b.cross(c));
        twice_area += (b - a).cross(c - a).length();
    }
    let (mesh_volume, area) = (six / 6.0, twice_area / 2.0);
    if let Some(volume) = volume {
        assert!(
            (mesh_volume - volume).abs() <= deflection * area + 1e-9 * volume,
            "{what}: mesh encloses {mesh_volume:e}, solid_volume {volume:e}, slab {:e}",
            deflection * area
        );
    }
    mesh_volume
}

/// Every check at every scale and placement, the mesh at `relative`
/// deflections (times the scale) and at the fuzz harness's.
fn run(case: Case, relative: &[f64]) {
    for s in SCALES {
        for (p, place) in placements(s).iter().enumerate() {
            let what = format!("{} at scale {s:e}, placement {p}", case.name);
            let (topo, body) = build(case, s, place);
            check_brep(case, s, place, &topo, body, &what);

            let bbox = solid_bounding_box(&topo, body).unwrap();
            let diag = (bbox.max - bbox.min).length();
            let volume = solid_volume(&topo, body, diag * 4e-5).unwrap();
            let expected = closed_form_volume(case) * s.powi(3);
            // `solid_volume` reads this body by its per-face Gauss route
            // (`analytic_faces`), which lands 1.9e-6 to 2.9e-6 low here,
            // depending on the placement's rotation: within the volume bar,
            // but not exact, so the bound is 1e-5 rather than rounding.
            assert!(
                (volume - expected).abs() <= 1e-5 * expected,
                "{what}: solid_volume {volume:e}, closed form {expected:e}"
            );

            let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
            // The modifier_ops harness's watertightness deflection.
            let harness = diag * 1.6e-4;
            for deflection in relative.iter().map(|d| d * s).chain([harness]) {
                check_mesh(&topo, body, centre, deflection, Some(volume), &what);
            }
        }
    }
}

#[test]
fn closed_form_oracle_reads_known_volumes() {
    // A box holding the whole ball removes it; one holding none removes
    // nothing; a box over the upper half removes half.
    let all = Case {
        name: "",
        lo: [-7.0, -7.0, -7.0],
        hi: [7.0, 7.0, 7.0],
    };
    let none = Case {
        name: "",
        lo: [-1.0, -1.0, 6.5],
        hi: [1.0, 1.0, 7.0],
    };
    let half = Case {
        name: "",
        lo: [-7.0, -7.0, 0.0],
        hi: [7.0, 7.0, 7.0],
    };
    let ball = 4.0 / 3.0 * PI * R.powi(3);
    assert!(closed_form_volume(all).abs() <= 1e-9 * ball);
    assert!((closed_form_volume(none) - ball).abs() <= 1e-12 * ball);
    assert!((closed_form_volume(half) - 0.5 * ball).abs() <= 1e-9 * ball);
    // A quarter-space wedge through the axis: half the upper cap above 2.5.
    let wedge = Case {
        name: "",
        lo: [0.0, -7.0, 2.5],
        hi: [7.0, 7.0, 7.0],
    };
    let cap = PI * (R - 2.5).powi(2) * (3.0 * R - (R - 2.5)) / 3.0;
    assert!((closed_form_volume(wedge) - (ball - 0.5 * cap)).abs() <= 1e-9 * ball);
}

#[test]
fn fuzz_case_wall_through_the_north_pole_meshes_closed() {
    run(FUZZ, &[0.1, 1e-2, 3.3e-3]);
}

#[test]
fn y_wall_through_the_north_pole_meshes_closed() {
    run(Y_WALL, &[0.1, 1e-2]);
}

#[test]
fn wall_through_the_south_pole_meshes_closed() {
    run(SOUTH, &[0.1, 1e-2]);
}

#[test]
fn pocket_clear_of_the_pole_meshes_closed() {
    run(POLE_OUTSIDE, &[0.1, 1e-2]);
}

/// A pocket holding the pole is a true collar about the axis, and the band
/// mesher's collar case still takes it. Its mesh is closed and wound
/// outward, but encloses 798.6 against `solid_volume`'s 849.1 at unit scale
/// (deflection 0.1, chord slab 49): the collar's interior columns stand only
/// at the rim samples' longitudes, and a rim this close to the axis spreads
/// them so far apart that the chords across the equator cut deep under the
/// sphere. Unchanged by B366.
#[test]
#[ignore = "B370: polar-pocket collar columns under-sample longitude; ready repro"]
fn pocket_holding_the_pole_meshes_within_its_chord_slab() {
    run(POLE_INSIDE, &[0.1, 1e-2]);
}

/// Tilt of the band's upper plane from the sphere's axis (review of #2228).
const TILT: f64 = 0.08;

/// The ball between `z = 3` and the plane `n . p = sqrt(35)`, `n` the axis
/// tilted by `tilt` about `y` ([`TILT`] in most tests), at scale `s`, placed by `place`: one sphere
/// band whose upper rim (radius 1; at [`TILT`] its centre 0.473 off the axis)
/// winds the axis but passes within 0.527 of it. Built as the ball meet a slab above
/// `z = 3`, less the cap: cutting the part below `z = 3` away from the ball
/// with a box refuses as exact-only unattainable (B372).
fn build_tilted_band(tilt: f64, s: f64, place: &Mat4) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, R * s, 8).unwrap();
    let slab = make_box(&mut topo, 14.0 * s, 14.0 * s, 4.0 * s).unwrap();
    transform_solid(
        &mut topo,
        slab,
        &Mat4::translation(-7.0 * s, -7.0 * s, 3.0 * s),
    )
    .unwrap();
    let body = boolean(&mut topo, BooleanOp::Intersect, sphere, slab).unwrap();
    let cap = make_box(&mut topo, 14.0 * s, 14.0 * s, 7.0 * s).unwrap();
    transform_solid(
        &mut topo,
        cap,
        &(Mat4::rotation_y(tilt) * Mat4::translation(-7.0 * s, -7.0 * s, 35.0_f64.sqrt() * s)),
    )
    .unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, body, cap).unwrap();
    transform_solid(&mut topo, body, place).unwrap();
    (topo, body)
}

/// The tilted band's volume in the unit frame: the cap above `z = 3` less
/// the small cap past the tilted plane, which lies wholly above `z = 3`.
fn tilted_band_volume() -> f64 {
    let cap = |h: f64| PI * h * h * (3.0 * R - h) / 3.0;
    cap(3.0) - cap(R - 35.0_f64.sqrt())
}

/// The tilted band's B-rep: strictly valid, one sphere band and two planes,
/// and the material of the band at lattice probes clear of its boundary.
fn check_tilted_band_brep(
    tilt: f64,
    s: f64,
    place: &Mat4,
    topo: &Topology,
    body: SolidId,
    what: &str,
) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let faces = solid_faces(topo, body).unwrap();
    let spheres = faces
        .iter()
        .filter(|&&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Sphere(_)))
        .count();
    assert_eq!((spheres, faces.len()), (1, 3), "{what}: census");

    let normal = [tilt.sin(), 0.0, tilt.cos()];
    let (offset, margin) = (35.0_f64.sqrt(), 0.1);
    let mut probes = 0;
    for i in 0..=8 {
        for j in 0..=8 {
            for k in 0..=8 {
                let q = [
                    -6.0 + 12.0 * f64::from(i) / 8.0,
                    -6.0 + 12.0 * f64::from(j) / 8.0,
                    2.0 + 4.5 * f64::from(k) / 8.0,
                ];
                let gaps = [
                    q.iter().map(|v| v * v).sum::<f64>().sqrt() - R,
                    3.0 - q[2],
                    normal[0].mul_add(q[0], normal[2] * q[2]) - offset,
                ];
                let expected = if gaps.iter().all(|&g| g < -margin) {
                    PointClassification::Inside
                } else if gaps.iter().any(|&g| g > margin) {
                    PointClassification::Outside
                } else {
                    continue;
                };
                let world = place.mul_point(Point3::new(q[0] * s, q[1] * s, q[2] * s));
                let got = classify_point(topo, body, world, &ClassifyOptions::default()).unwrap();
                assert_eq!(got, expected, "{what}: probe {q:?}");
                probes += 1;
            }
        }
    }
    assert!(probes > 300, "{what}: only {probes} probes read");
}

/// A collar whose rim runs within the deflection of the axis is still a
/// collar (review of #2228): it is meshed from its rims' own samples, so
/// only their winding matters. B366's first fix asked the rim to clear the
/// axis by the deflection and declined this band at 0.6; the meshers after
/// the collar dropped its tilted trim, leaving 18 boundary edges. The mesh
/// is inscribed in the band, so it encloses no more than the closed form;
/// how far it falls short is B370's (its collar columns under-sample
/// longitude), and `solid_volume` is not read here (B371).
#[test]
fn tilted_collar_rim_near_the_axis_meshes_closed() {
    let expected_unit = tilted_band_volume();
    for s in SCALES {
        for (p, place) in placements(s).iter().enumerate() {
            let what = format!("tilted collar at scale {s:e}, placement {p}");
            let (topo, body) = build_tilted_band(TILT, s, place);
            check_tilted_band_brep(TILT, s, place, &topo, body, &what);

            let bbox = solid_bounding_box(&topo, body).unwrap();
            let diag = (bbox.max - bbox.min).length();
            let expected = expected_unit * s.powi(3);
            let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
            let harness = diag * 1.6e-4;
            for deflection in [0.6, 0.1, 1e-2].iter().map(|d| d * s).chain([harness]) {
                let enclosed = check_mesh(&topo, body, centre, deflection, None, &what);
                assert!(
                    enclosed > 0.9 * expected && enclosed <= expected * (1.0 + 1e-9),
                    "{what}: mesh at {deflection:e} encloses {enclosed:e}, closed form {expected:e}"
                );
            }
        }
    }
}

/// A tilt that brings the band's rim about 4e-4 from the axis.
const NEAR_AXIS_TILT: f64 = 0.167_398_079_219_668_5;

/// The same collar far from the origin (re-check of #2228): tilted 0.1674,
/// its rim winds the axis about 2.3e-4 clear of it at deflection 1e-4, and
/// placed 1e5 out. A clearance read back from the latitude (`asin` near the
/// pole, `sqrt(2 r e)` with `e` the rounding at the placement: 5.2e-4 here)
/// declined it, and the meshers after the collar left 730 open half-edges;
/// read from the sample's position, the clearance is about 1e-9, and the
/// band meshes as before B366 at every placement. That mesh is closed and
/// inscribed but encloses about half the band; coarser deflections leave it
/// open (B374, the same before B366).
#[test]
fn tilted_collar_rim_near_the_axis_meshes_closed_far_out() {
    let tilt = NEAR_AXIS_TILT;
    let expected = tilted_band_volume();
    for (p, place) in [
        Mat4::identity(),
        Mat4::translation(1.0e5, 0.0, 0.0),
        Mat4::translation(-7.0e4, 3.0e4, 6.0e4) * Mat4::rotation_z(0.3) * Mat4::rotation_x(0.7),
    ]
    .iter()
    .enumerate()
    {
        let what = format!("collar tilted {tilt}, placement {p}");
        let (topo, body) = build_tilted_band(tilt, 1.0, place);
        check_tilted_band_brep(tilt, 1.0, place, &topo, body, &what);
        let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
        for deflection in [3e-4, 1e-4] {
            let enclosed = check_mesh(&topo, body, centre, deflection, None, &what);
            assert!(
                enclosed > 0.0 && enclosed <= expected * (1.0 + 1e-9),
                "{what}: mesh at {deflection:e} encloses {enclosed:e}, closed form {expected:e}"
            );
        }
    }
}

/// The tilted band's mesh against its chord slab. At unit scale it encloses
/// 138.68 at deflection 1e-2 against the closed form's 141.24 (slab 1.97),
/// and 140.96 at 1e-3 (slab 0.20): the collar's columns stand only at the
/// tilted rim's samples, a rim near the axis spreads them, and the chords
/// across the `z = 3` rim cut under the sphere. The same mesh as before B366.
#[test]
#[ignore = "B370: collar columns under-sample longitude near the axis; ready repro"]
fn tilted_collar_meshes_within_its_chord_slab() {
    let (topo, body) = build_tilted_band(TILT, 1.0, &Mat4::identity());
    let expected = tilted_band_volume();
    for deflection in [1e-2, 1e-3] {
        check_mesh(
            &topo,
            body,
            Point3::new(0.0, 0.0, 0.0),
            deflection,
            Some(expected),
            "tilted collar",
        );
    }
}

/// The r6 ball less the cap past the plane tilted by `tilt` at distance
/// `sqrt(35)`, at scale `s`, placed by `place`: the northern hemisphere keeps
/// the tilted rim as a hole.
fn build_ball_less_tilted_cap(tilt: f64, s: f64, place: &Mat4) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, R * s, 8).unwrap();
    let cap = make_box(&mut topo, 14.0 * s, 14.0 * s, 7.0 * s).unwrap();
    transform_solid(
        &mut topo,
        cap,
        &(Mat4::rotation_y(tilt) * Mat4::translation(-7.0 * s, -7.0 * s, 35.0_f64.sqrt() * s)),
    )
    .unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, sphere, cap).unwrap();
    transform_solid(&mut topo, body, place).unwrap();
    (topo, body)
}

/// The ball less the tilted cap's volume in the unit frame.
fn ball_less_tilted_cap_volume() -> f64 {
    let h = R - 35.0_f64.sqrt();
    4.0 / 3.0 * PI * R.powi(3) - PI * h * h * (3.0 * R - h) / 3.0
}

/// B371: `solid_volume` of the tilted band read 140.49 at unit scale, at
/// every tolerance, against the closed form's 141.24 (and the ball less only
/// the tilted cap 903.22 against 904.65), with `mass_properties` agreeing:
/// both sum the per-face integrator. The sphere face's tilted rim, one closed
/// circle with one vertex, was taken for a latitude hole on that vertex alone,
/// so the band was clipped at the vertex's latitude and the rim's cap was
/// subtracted again as a pocket. Both bodies now read their closed forms at
/// three scales, unplaced and rigidly placed (translated and rotated), by
/// both routes. Tilt 0 (a true latitude rim) reads as before, and tilt 0.25
/// (a rim clear of the axis, a closed pocket) read right before the fix and
/// guards against one tuned to the band's tilt. Tilts 0.04 and 0.08 bring
/// the rim 0.76 and 0.53 from the axis; past that the pocket's 128-sample
/// outline costs about 1e-6 relative (B371 evidence).
#[test]
fn tilted_collar_solid_volume_reads_the_closed_form() {
    type Build = fn(f64, f64, &Mat4) -> (Topology, SolidId);
    let bodies: [(&str, Build, f64); 2] = [
        ("tilted band", build_tilted_band, tilted_band_volume()),
        (
            "ball less tilted cap",
            build_ball_less_tilted_cap,
            ball_less_tilted_cap_volume(),
        ),
    ];
    for (name, build_body, expected_unit) in bodies {
        for tilt in [0.0, 0.04, TILT, 0.25] {
            for s in [1e-3_f64, 1.0, 1e3] {
                let places = [
                    Mat4::identity(),
                    Mat4::translation(-1.0e3 * s, 2.5e2 * s, 7.0e2 * s)
                        * Mat4::rotation_z(0.3)
                        * Mat4::rotation_x(0.7),
                ];
                for (p, place) in places.iter().enumerate() {
                    let what = format!("{name} tilted {tilt}, scale {s:e}, placement {p}");
                    let (topo, body) = build_body(tilt, s, place);
                    let expected = expected_unit * s.powi(3);
                    for tolerance in [1e-2, 1e-4] {
                        let volume = solid_volume(&topo, body, tolerance * s).unwrap();
                        assert!(
                            (volume - expected).abs() <= 1e-6 * expected,
                            "{what}: solid_volume({tolerance:e}) {volume:e}, \
                             closed form {expected:e}"
                        );
                    }
                    let mass = mass_properties(&topo, body).unwrap().mass;
                    assert!(
                        (mass - expected).abs() <= 1e-6 * expected,
                        "{what}: mass_properties {mass:e}, closed form {expected:e}"
                    );
                }
            }
        }
    }
}

/// The band tilted [`NEAR_AXIS_TILT`] meshes open at deflections 1e-2, 3e-3
/// and 1e-3 (74, 134 and 232 open half-edges at unit scale), and at 3e-4 and
/// 1e-4 closes but encloses 71.46 and 72.77 against the closed form's
/// 141.24, wherever it is placed; the same before B366.
#[test]
#[ignore = "B374: sphere band with a rim near the axis meshes open or half empty; ready repro"]
fn near_axis_collar_meshes_within_its_chord_slab() {
    let (topo, body) = build_tilted_band(NEAR_AXIS_TILT, 1.0, &Mat4::identity());
    for deflection in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4] {
        check_mesh(
            &topo,
            body,
            Point3::new(0.0, 0.0, 0.0),
            deflection,
            Some(tilted_band_volume()),
            "near-axis collar",
        );
    }
}

/// A sphere band built by hand: an octagon of straight edges on the equator
/// (its vertices on the sphere, its tolerance covering the chords' sagitta)
/// and a tilted circle of radius `s` at height `sqrt(35) s`, with the
/// sphere's stored axis tilted `axis_tilt` about `y`. The band mesher frames
/// a polygonal outer wire about the polygon's own plane, so it sorts this
/// band's samples about `+z` whatever the stored axis.
fn build_framed_band(axis_tilt: f64, s: f64, place: &Mat4) -> (Topology, SolidId) {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::SphericalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let tilted = |t: f64| Vec3::new(t.sin(), 0.0, t.cos());
    let mut topo = Topology::new();
    let (radius, height) = (R * s, 35.0_f64.sqrt() * s);
    let centre = Point3::new(0.0, 0.0, 0.0);
    let normal = tilted(TILT);
    let circle = Circle3D::new_with_ref(
        centre + normal * height,
        normal,
        s,
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let mut wires = Vec::new();
    for (count, upper) in [(8_usize, false), (4, true)] {
        let angles: Vec<f64> = (0..=count)
            .map(|i| 2.0 * PI * i as f64 / count as f64)
            .collect();
        let vertices: Vec<_> = angles[..count]
            .iter()
            .map(|&a| {
                let (point, tolerance) = if upper {
                    (circle.evaluate(a), 1e-7 * s)
                } else {
                    let sagitta = radius * (1.0 - (PI / count as f64).cos());
                    (
                        Point3::new(radius * a.cos(), radius * a.sin(), 0.0),
                        2.0 * sagitta,
                    )
                };
                topo.add_vertex(Vertex::new(point, tolerance))
            })
            .collect();
        let edges: Vec<_> = (0..count)
            .map(|i| {
                let curve = if upper {
                    EdgeCurve::Circle(circle.clone())
                } else {
                    EdgeCurve::Line
                };
                let mut edge = Edge::new(vertices[i], vertices[(i + 1) % count], curve);
                if upper {
                    edge.set_trim(Some((angles[i], angles[i + 1])));
                }
                topo.add_edge(edge)
            })
            .collect();
        let forward = Wire::new(
            edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
            true,
        )
        .unwrap();
        let backward = Wire::new(
            edges
                .iter()
                .rev()
                .map(|&e| OrientedEdge::new(e, false))
                .collect(),
            true,
        )
        .unwrap();
        wires.push((topo.add_wire(forward), topo.add_wire(backward)));
    }
    let bottom = topo.add_face(Face::new(
        wires[0].1,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: 0.0,
        },
    ));
    let top = topo.add_face(Face::new(
        wires[1].0,
        vec![],
        FaceSurface::Plane { normal, d: height },
    ));
    let sphere = SphericalSurface::with_axis(centre, radius, tilted(axis_tilt)).unwrap();
    let side = topo.add_face(Face::new(
        wires[0].0,
        vec![wires[1].1],
        FaceSurface::Sphere(sphere),
    ));
    let shell = topo.add_shell(Shell::new(vec![side, bottom, top]).unwrap());
    let body = topo.add_solid(Solid::new(shell, vec![]));
    transform_solid(&mut topo, body, place).unwrap();
    (topo, body)
}

/// Review of #2228, round 3: the collar's winding test read its samples'
/// offsets about the sphere's stored axis while the mesher sorts them by
/// longitude about the axis it frames from a polygonal outer wire. With the
/// stored axis tilted `-0.09` from that frame, the test declined a rim that
/// winds the framed axis once, and the meshers after the collar left 28 to
/// 109 open half-edges. The offsets are now read in the chart the samples
/// are sorted in, so the band meshes as with an untilted stored axis.
#[test]
fn framed_collar_reads_its_winding_in_the_meshed_chart() {
    for s in SCALES {
        for (p, place) in placements(s).iter().enumerate() {
            let centre = place.mul_point(Point3::new(0.0, 0.0, 0.0));
            for axis_tilt in [0.0, -0.03, -0.09, -0.18, -0.5] {
                let what =
                    format!("framed band, stored axis {axis_tilt}, scale {s:e}, placement {p}");
                let (topo, body) = build_framed_band(axis_tilt, s, place);
                let report = validate_solid(&topo, body).unwrap();
                assert!(report.is_valid(), "{what}: {:?}", report.issues);
                for relative in [0.6, 0.1, 1e-2] {
                    let enclosed = check_mesh(&topo, body, centre, relative * s, None, &what);
                    assert!(enclosed > 0.0, "{what}: mesh encloses {enclosed:e}");
                }
            }
        }
    }
}

/// The ball between its equator and a rim plane at distance `3 s`, built by
/// hand: the equator one closed circle edge, the upper rim `arcs` edges of
/// one circle. The rim plane's normal is tilted `tilt` from the axis toward
/// `+x`; the rim's first vertex sits `seam` round from its lowest point, and
/// each of its vertices is lifted `lift` off the curve, inside the vertex's
/// own tolerance.
fn build_rim_segment(arcs: usize, tilt: f64, seam: f64, lift: f64, s: f64) -> (Topology, SolidId) {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::SphericalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let (radius, height) = (R * s, 3.0 * s);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let normal = Vec3::new(tilt.sin(), 0.0, tilt.cos());
    let mut wires = Vec::new();
    for (centre, about, low, rho, count, from, dz) in [
        (
            Point3::new(0.0, 0.0, 0.0),
            axis,
            Vec3::new(1.0, 0.0, 0.0),
            radius,
            1,
            0.0,
            0.0,
        ),
        (
            Point3::new(0.0, 0.0, 0.0) + normal * height,
            normal,
            Vec3::new(tilt.cos(), 0.0, -tilt.sin()),
            (radius * radius - height * height).sqrt(),
            arcs,
            seam,
            lift,
        ),
    ] {
        let circle = Circle3D::new_with_ref(centre, about, rho, low).unwrap();
        let angles: Vec<f64> = (0..=count)
            .map(|i| from + 2.0 * PI * i as f64 / count as f64)
            .collect();
        let vertices: Vec<_> = angles[..count]
            .iter()
            .map(|&a| {
                let on_curve = circle.evaluate(a);
                topo.add_vertex(Vertex::new(
                    Point3::new(on_curve.x(), on_curve.y(), on_curve.z() + dz),
                    1e-7,
                ))
            })
            .collect();
        let edges: Vec<_> = (0..count)
            .map(|i| {
                let mut edge = Edge::new(
                    vertices[i],
                    vertices[(i + 1) % count],
                    EdgeCurve::Circle(circle.clone()),
                );
                edge.set_trim(Some((angles[i], angles[i + 1])));
                topo.add_edge(edge)
            })
            .collect();
        let forward = Wire::new(
            edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
            true,
        )
        .unwrap();
        let backward = Wire::new(
            edges
                .iter()
                .rev()
                .map(|&e| OrientedEdge::new(e, false))
                .collect(),
            true,
        )
        .unwrap();
        wires.push((topo.add_wire(forward), topo.add_wire(backward)));
    }
    let bottom = topo.add_face(Face::new(
        wires[0].1,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: 0.0,
        },
    ));
    let top = topo.add_face(Face::new(
        wires[1].0,
        vec![],
        FaceSurface::Plane { normal, d: height },
    ));
    let sphere = SphericalSurface::with_axis(Point3::new(0.0, 0.0, 0.0), radius, axis).unwrap();
    let side = topo.add_face(Face::new(
        wires[0].0,
        vec![wires[1].1],
        FaceSurface::Sphere(sphere),
    ));
    let shell = topo.add_shell(Shell::new(vec![side, bottom, top]).unwrap());
    let body = topo.add_solid(Solid::new(shell, vec![]));
    (topo, body)
}

/// The hemisphere less the cap past a plane at distance 3, whatever the
/// plane's tilt while it stays clear of the equator: `99 pi` in the unit
/// frame.
fn rim_segment_volume() -> f64 {
    2.0 * PI * R.powi(3) / 3.0 - PI * 9.0 * (3.0 * R - 3.0) / 3.0
}

/// Both `solid_volume` (two tolerances) and `mass_properties` read `body`
/// within `relative` of `expected`.
fn assert_reads(topo: &Topology, body: SolidId, s: f64, expected: f64, relative: f64, what: &str) {
    for tolerance in [1e-2, 1e-4] {
        let volume = solid_volume(topo, body, tolerance * s).unwrap();
        assert!(
            (volume - expected).abs() <= relative * expected,
            "{what}: solid_volume({tolerance:e}) {volume:e}, closed form {expected:e}"
        );
    }
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass - expected).abs() <= relative * expected,
        "{what}: mass_properties {mass:e}, closed form {expected:e}"
    );
}

/// Review of #2278: a latitude rim is judged by its curve, not by how far a
/// vertex sits off it. On an r 0.006 sphere a seam vertex 2e-8 off its rim
/// (inside the vertex's 1e-7 tolerance) is 3.8e-6 rad of latitude away, and
/// counting it in the rim's spread declined a true latitude ring: the band
/// then ran on to the pole, 59 % high. The ring's own samples decide, and
/// give the latitude, for a rim of one closed edge and for one of four arcs
/// alike.
#[test]
fn latitude_rim_with_a_seam_vertex_off_its_curve_still_clips_the_band() {
    for (arcs, s, lift) in [
        (1, 1e-3, 0.0),
        (1, 1e-3, 2e-8),
        (1, 1e-3, -2e-8),
        (4, 1e-3, 2e-8),
        (1, 1.0, 2e-8),
        (4, 1.0, 2e-8),
    ] {
        let what =
            format!("latitude segment, {arcs} arc(s), scale {s:e}, vertices lifted {lift:e}");
        let (topo, body) = build_rim_segment(arcs, 0.0, 0.0, lift, s);
        // A vertex 2e-8 off an r 0.006 rim is itself 3e-6 of the body.
        assert_reads(
            &topo,
            body,
            s,
            rim_segment_volume() * s.powi(3),
            1e-5,
            &what,
        );
    }
}

/// #2282 and the re-check of #2278: a rim is trimmed once. A rim tilted
/// 4e-7 rad spreads 8e-7 rad of latitude, under the latitude ring's 1e-6 and
/// over the pole pocket's 1e-9, and took both: clipped as a latitude and its
/// cap subtracted again, 41.6 % short on a thin band. At 5.05e-7 the spread
/// straddles 1e-6 between the ring test's 16 samples and the pocket's 128,
/// so a lowered seam vertex, or the seam's place on the rim, chose the
/// reading. Tilts either side of the threshold read the same closed form.
#[test]
fn shallow_tilted_rim_is_trimmed_once() {
    for s in [1e-3_f64, 1.0, 1e3] {
        for tilt in [1e-8, 4e-7, 4.9e-7, 5.05e-7, 6e-7, 2e-6, 1e-4] {
            for (arcs, seam, lift) in [
                (1, 0.0, 0.0),
                (1, PI / 16.0, 0.0),
                (1, PI / 16.0, -8e-8 * s.min(1.0)),
                (1, PI, 0.0),
                (4, PI / 16.0, 0.0),
            ] {
                let what = format!(
                    "rim tilted {tilt:e}, {arcs} arc(s), seam {seam:.3}, lift {lift:e}, scale {s:e}"
                );
                let (topo, body) = build_rim_segment(arcs, tilt, seam, lift, s);
                assert_reads(
                    &topo,
                    body,
                    s,
                    rim_segment_volume() * s.powi(3),
                    1e-6,
                    &what,
                );
            }
        }
    }
}
