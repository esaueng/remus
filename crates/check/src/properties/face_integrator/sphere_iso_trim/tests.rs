//! The exact sphere trim: its polygon walk, and faces it must read exactly
//! or leave to the general path (#2303, the #2308 review).
#![allow(clippy::unwrap_used)]

use super::super::MomentRequest;
use super::*;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_topology::edge::Edge;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

fn unit() -> SphericalSurface {
    SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap()
}

/// Samples of the great circle in the plane through the axis at `u`, from
/// latitude `from` toward `to` (its end left for the next run), over the
/// pole when the walk passes it; each marked with the meridian's normal.
fn meridian(u: f64, from: f64, to: f64, n: usize) -> Vec<(Point3, Option<Vec3>)> {
    let normal = Vec3::new(u.sin(), -u.cos(), 0.0);
    (0..n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let t = from + (to - from) * i as f64 / n as f64;
            let (s, c) = t.sin_cos();
            (Point3::new(c * u.cos(), c * u.sin(), s), Some(normal))
        })
        .collect()
}

/// Samples of the latitude at `v` from `u = from` toward `to`.
fn latitude(v: f64, from: f64, to: f64, n: usize) -> Vec<(Point3, Option<Vec3>)> {
    (0..n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let u = from + (to - from) * i as f64 / n as f64;
            (
                Point3::new(v.cos() * u.cos(), v.cos() * u.sin(), v.sin()),
                None,
            )
        })
        .collect()
}

fn walk(runs: &[Vec<(Point3, Option<Vec3>)>]) -> Option<ExactLoop> {
    let (points, planes): (Vec<Point3>, Vec<Option<Vec3>>) = runs.iter().flatten().copied().unzip();
    exact_loop(&points, &planes, &unit())
}

/// A quarter of the northern hemisphere: the equator from `u = 0` to `π/2`,
/// up the meridian at `π/2` to the pole sample, down the one at `0`. The
/// pole becomes the segment from `π/2` back to `0`.
#[test]
fn a_pole_vertex_becomes_the_segment_the_face_keeps() {
    let exact = walk(&[
        latitude(0.0, 0.0, FRAC_PI_2, 16),
        meridian(FRAC_PI_2, 0.0, FRAC_PI_2, 16),
        meridian(0.0, FRAC_PI_2, 0.0, 16),
    ])
    .unwrap();
    // The quarter hemisphere: area π/2 on the unit sphere.
    assert!((exact.area - FRAC_PI_2).abs() < 1e-12, "{}", exact.area);
    let top: Vec<_> = exact
        .points
        .iter()
        .filter(|p| (p.y() - FRAC_PI_2).abs() < 1e-12)
        .collect();
    assert_eq!(top.len(), 2);
    assert!((top[0].x() - FRAC_PI_2).abs() < 1e-12 && top[1].x().abs() < 1e-12);
}

/// The same quarter of the southern hemisphere, wound the other way about
/// the axis: the pole segment runs toward increasing `u`.
#[test]
fn a_south_pole_segment_runs_toward_increasing_u() {
    let exact = walk(&[
        latitude(0.0, FRAC_PI_2, 0.0, 16),
        meridian(0.0, 0.0, -FRAC_PI_2, 16),
        meridian(FRAC_PI_2, -FRAC_PI_2, 0.0, 16),
    ])
    .unwrap();
    assert!((exact.area - FRAC_PI_2).abs() < 1e-12, "{}", exact.area);
}

/// One great circle through the poles, sampled off them: the walk passes
/// each pole between two samples. Up the meridian at `a`, the face lies
/// toward decreasing `u`, so it is the hemisphere `[a − π, a]`.
#[test]
fn a_meridian_passing_over_a_pole_between_samples_gets_its_segment() {
    let a = 0.3;
    let from = -FRAC_PI_2 + 0.01;
    let exact = walk(&[meridian(a, from, from + TAU, 64)]).unwrap();
    let (lo, hi) = exact
        .points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            (lo.min(p.x()), hi.max(p.x()))
        });
    assert!(
        (lo - (a - PI)).abs() < 1e-12 && (hi - a).abs() < 1e-12,
        "spans {lo}..{hi}"
    );
    assert!((exact.area - TAU).abs() < 1e-12, "{}", exact.area);
}

/// A boundary that winds about the axis (a polar cap's rim) or runs
/// clockwise is left to the general path.
#[test]
fn winding_and_clockwise_loops_are_declined() {
    assert!(walk(&[latitude(0.5, 0.0, TAU, 64)]).is_none());
    let runs = vec![
        latitude(0.0, 0.0, FRAC_PI_2, 16),
        meridian(FRAC_PI_2, 0.0, 1.0, 16),
        latitude(1.0, FRAC_PI_2, 0.0, 16),
        meridian(0.0, 1.0, 0.0, 16),
    ];
    assert!(walk(&runs).is_some());
    let mut reversed: Vec<(Point3, Option<Vec3>)> = runs.into_iter().flatten().collect();
    reversed.reverse();
    assert!(walk(&[reversed]).is_none());
}

// --- Faces: authored sphere patches read through `integrate`. ---

const R: f64 = 3.0;

fn sphere() -> SphericalSurface {
    SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), R).unwrap()
}

/// The sphere's point at longitude `u`, latitude `v` about `z`.
fn at(u: f64, v: f64) -> Point3 {
    Point3::new(R * v.cos() * u.cos(), R * v.cos() * u.sin(), R * v.sin())
}

/// The latitude at `v`, running toward increasing `u` when `east`.
fn lat(v: f64, east: bool) -> Circle3D {
    let up = if east { 1.0 } else { -1.0 };
    Circle3D::new(
        Point3::new(0.0, 0.0, R * v.sin()),
        Vec3::new(0.0, 0.0, up),
        R * v.cos(),
    )
    .unwrap()
}

/// The meridian at `u`, running toward the north pole when `north`.
fn mer(u: f64, north: bool) -> Circle3D {
    let normal = Vec3::new(u.sin(), -u.cos(), 0.0);
    Circle3D::new(
        Point3::new(0.0, 0.0, 0.0),
        if north { normal } else { -normal },
        R,
    )
    .unwrap()
}

/// The face whose outer wire runs from each corner to the next along its
/// circle, counter-clockwise about the circle's normal.
fn face(corners: &[(Point3, Circle3D)]) -> (Topology, Face) {
    let (topo, id) = face_on(&sphere(), corners);
    let face = topo.face(id).unwrap().clone();
    (topo, face)
}

/// [`face`] on `ball`, by id.
fn face_on(ball: &SphericalSurface, corners: &[(Point3, Circle3D)]) -> (Topology, FaceId) {
    let mut topo = Topology::new();
    let vertices: Vec<_> = corners
        .iter()
        .map(|(p, _)| topo.add_vertex(Vertex::new(*p, 1e-9)))
        .collect();
    let mut edges = Vec::new();
    for (i, (from, circle)) in corners.iter().enumerate() {
        let j = (i + 1) % corners.len();
        let t0 = circle.project(*from);
        // Counter-clockwise from `from` to the next corner.
        let t1 = t0 + (circle.project(corners[j].0) - t0).rem_euclid(TAU);
        let mut edge = Edge::new(vertices[i], vertices[j], EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((t0, t1)));
        edges.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let id = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(ball.clone())));
    (topo, id)
}

fn rule() -> IntegrationRule<'static> {
    IntegrationRule {
        order: 5,
        adaptive: None,
        knots: None,
        reference: Point3::new(0.0, 0.0, 0.0),
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    }
}

fn read(corners: &[(Point3, Circle3D)]) -> Option<FaceContribution> {
    let (topo, face) = face(corners);
    integrate::<false>(&topo, &face, &sphere(), rule(), 1.0).unwrap()
}

/// The area and, about the sphere's centre, the volume term `R A / 3`
/// within `1e-12` of the closed-form area.
fn assert_exact(reading: &FaceContribution, area: f64, what: &str) {
    for (name, got, want) in [
        ("area", reading.area, area),
        ("volume", reading.volume, R * area / 3.0),
    ] {
        assert!(
            ((got - want) / want).abs() <= 1e-12,
            "{what}: {name} {got} vs {want}"
        );
    }
}

/// The 90° sector between latitudes `v_lo` and `v_hi`.
fn sector(v_lo: f64, v_hi: f64) -> Vec<(Point3, Circle3D)> {
    vec![
        (at(0.0, v_lo), lat(v_lo, true)),
        (at(FRAC_PI_2, v_lo), mer(FRAC_PI_2, true)),
        (at(FRAC_PI_2, v_hi), lat(v_hi, false)),
        (at(0.0, v_hi), mer(0.0, false)),
    ]
}

/// Review finding 1: a sector between colatitudes `8e-8` and `2e-7`. Its
/// inner latitude lies inside the pole tolerance, and reading its samples
/// as the pole filled the sector to the pole, 19 % high. It falls back.
#[test]
fn a_latitude_within_the_pole_tolerance_falls_back() {
    let (near, far) = (FRAC_PI_2 - 8e-8, FRAC_PI_2 - 2e-7);
    assert!(read(&sector(far, near)).is_none());
}

/// Its control: the same sector between latitudes 0.2 and 1.3 reads its
/// closed form `R² (π/2) (sin 1.3 − sin 0.2)`.
#[test]
fn a_well_conditioned_sector_reads_its_closed_form() {
    let reading = read(&sector(0.2, 1.3)).unwrap();
    assert_exact(
        &reading,
        R * R * FRAC_PI_2 * (1.3f64.sin() - 0.2f64.sin()),
        "sector",
    );
}

/// The circle in the plane `x = −δR` (a meridian when `δ = 0`), running
/// north on the `y > 0` side.
fn shifted(delta: f64) -> Circle3D {
    Circle3D::new(
        Point3::new(-delta * R, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        R * (1.0 - delta * delta).sqrt(),
    )
    .unwrap()
}

/// The point at latitude `v` on that circle's `y > 0` side.
fn on_shifted(delta: f64, v: f64) -> Point3 {
    let z = R * v.sin();
    let y = ((R * v.cos()).powi(2) - (delta * R).powi(2)).sqrt();
    Point3::new(-delta * R, y, z)
}

/// The face between latitudes 0.1 and 1.5 from the meridian at `u_west`
/// (running south) east to the circle `x = −δR`.
fn strip(u_west: f64, delta: f64) -> Vec<(Point3, Circle3D)> {
    let (lo, hi) = (0.1, 1.5);
    vec![
        (at(u_west, lo), lat(lo, true)),
        (on_shifted(delta, lo), shifted(delta)),
        (on_shifted(delta, hi), lat(hi, false)),
        (at(u_west, hi), mer(u_west, false)),
    ]
}

/// Review finding 2: the `y > 0` strip between `x = 0` and `x = −9e-11 R`.
/// The shifted circle passes for a meridian, but its longitude varies with
/// latitude; read as one, the strip read 1.9e-4 high. It falls back.
#[test]
fn a_narrow_strip_beside_a_small_circle_falls_back() {
    assert!(read(&strip(FRAC_PI_2, 9e-11)).is_none());
}

/// The same small circle bounding a wide face: classified a meridian, its
/// departure (`9e-11` over the strip's height) is no certified `1e-12` of
/// the area, so the face falls back too.
#[test]
fn a_small_circle_read_as_a_meridian_is_not_certified() {
    assert!(read(&strip(0.0, 9e-11)).is_none());
}

/// Their control: with the circle on the meridian `x = 0`, the face from
/// `u = 0` to `π/2` reads its closed form `R² (π/2) (sin 1.5 − sin 0.1)`.
#[test]
fn a_strip_between_meridians_reads_its_closed_form() {
    let reading = read(&strip(0.0, 0.0)).unwrap();
    assert_exact(
        &reading,
        R * R * FRAC_PI_2 * (1.5f64.sin() - 0.1f64.sin()),
        "strip",
    );
}

/// The face from the equator to the north pole between the meridians at 0
/// and `w`.
fn wedge(w: f64) -> Vec<(Point3, Circle3D)> {
    vec![
        (at(0.0, 0.0), lat(0.0, true)),
        (at(w, 0.0), mer(w, true)),
        (Point3::new(0.0, 0.0, R), mer(0.0, false)),
    ]
}

/// Review finding 3: a wedge `5e-10` wide. Its pole segment rounded to
/// nothing and a chord cut across the wedge, 2.5e-5 low. It falls back.
#[test]
fn a_wedge_narrower_than_the_least_extent_falls_back() {
    assert!(read(&wedge(5e-10)).is_none());
}

/// Its control: a wedge 0.3 wide reads its closed form `0.3 R²`.
#[test]
fn a_wedge_reads_its_closed_form() {
    let reading = read(&wedge(0.3)).unwrap();
    assert_exact(&reading, 0.3 * R * R, "wedge");
}

/// Re-check finding 1: a wedge `2e-7` wide, above every width gate. Its
/// chart longitudes round by a few ulps of the angles, which is 1.6e-9 of
/// its width; uncharged, it read that far low. The rounding is now part of
/// the certificate, and the wedge falls back.
#[test]
fn a_wedge_whose_rounding_is_past_the_certificate_falls_back() {
    assert!(read(&wedge(2e-7)).is_none());
}

/// Re-check finding 2: the latitude at `v = π/4` as an ellipse whose
/// semiaxes `R √0.5` and `R (√0.5 − defect)` agree to the old tolerance. No
/// departure measured its eccentricity; only exact circles take the exact
/// reading now, and the sector falls back. The review's `9e-11` defect also
/// leans past the certificate (7.8e-13 against 4.6e-13); a tenth of it leans
/// a tenth as much and passes, while its rim still sits about 1e-11 off the
/// latitude, so only the circle gate holds it.
#[test]
fn an_ellipse_read_as_a_latitude_falls_back() {
    for defect in [9e-11, 9e-12] {
        assert!(ellipse_sector(defect).is_none(), "defect {defect:e}");
    }
}

/// The sector from the latitude ellipse at `v = π/4` (semiaxes `R √0.5` and
/// `R (√0.5 − defect)`) up to the north pole between the meridians at 0 and
/// `π/2`, read through `integrate`.
fn ellipse_sector(defect: f64) -> Option<FaceContribution> {
    let v = FRAC_PI_2 / 2.0;
    let half = 0.5f64.sqrt();
    let rim = Ellipse3D::new(
        Point3::new(0.0, 0.0, R * half),
        Vec3::new(0.0, 0.0, 1.0),
        R * half,
        R * (half - defect),
    )
    .unwrap();
    let corners = [at(0.0, v), at(FRAC_PI_2, v), Point3::new(0.0, 0.0, R)];
    let mut topo = Topology::new();
    let vertices: Vec<_> = corners
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-9)))
        .collect();
    let t0 = rim.project(corners[0]);
    let t1 = t0 + (rim.project(corners[1]) - t0).rem_euclid(TAU);
    let mut first = Edge::new(vertices[0], vertices[1], EdgeCurve::Ellipse(rim));
    first.set_trim(Some((t0, t1)));
    let mut edges = vec![OrientedEdge::new(topo.add_edge(first), true)];
    for (i, circle) in [(1, mer(FRAC_PI_2, true)), (2, mer(0.0, false))] {
        let j = (i + 1) % 3;
        let t0 = circle.project(corners[i]);
        let t1 = t0 + (circle.project(corners[j]) - t0).rem_euclid(TAU);
        let mut edge = Edge::new(vertices[i], vertices[j], EdgeCurve::Circle(circle));
        edge.set_trim(Some((t0, t1)));
        edges.push(OrientedEdge::new(topo.add_edge(edge), true));
    }
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let id = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(sphere())));
    let face = topo.face(id).unwrap().clone();
    integrate::<false>(&topo, &face, &sphere(), rule(), 1.0).unwrap()
}

// --- #2310: an exact octant with a meridian split near its pole. ---

/// A sphere of `radius` at `centre`, its longitude and latitude taken in the
/// right-handed frame `axes` (the third the polar axis).
struct Placed {
    centre: Point3,
    radius: f64,
    axes: [Vec3; 3],
}

impl Placed {
    fn surface(&self) -> SphericalSurface {
        SphericalSurface::new(self.centre, self.radius).unwrap()
    }

    fn at(&self, u: f64, v: f64) -> Point3 {
        let [x, y, z] = self.axes;
        let r = self.radius;
        self.centre + x * (r * v.cos() * u.cos()) + y * (r * v.cos() * u.sin()) + z * (r * v.sin())
    }

    fn pole(&self) -> Point3 {
        self.centre + self.axes[2] * self.radius
    }

    /// The latitude at `v`, running toward increasing `u`.
    fn lat(&self, v: f64) -> Circle3D {
        let r = self.radius;
        Circle3D::new(
            self.centre + self.axes[2] * (r * v.sin()),
            self.axes[2],
            r * v.cos(),
        )
        .unwrap()
    }

    /// The meridian at `u`, running toward the north pole when `north`.
    fn mer(&self, u: f64, north: bool) -> Circle3D {
        let normal = self.axes[0] * u.sin() - self.axes[1] * u.cos();
        let normal = if north { normal } else { normal * -1.0 };
        Circle3D::new(self.centre, normal, self.radius).unwrap()
    }

    /// The octant from the equator to the pole between the meridians at 0
    /// and `π/2`, its incoming meridian (at `π/2`) split `incoming` below the
    /// pole and its outgoing one `outgoing` below it, where given.
    fn octant(&self, incoming: Option<f64>, outgoing: Option<f64>) -> Vec<(Point3, Circle3D)> {
        let mut corners = vec![
            (self.at(0.0, 0.0), self.lat(0.0)),
            (self.at(FRAC_PI_2, 0.0), self.mer(FRAC_PI_2, true)),
        ];
        if let Some(d) = incoming {
            corners.push((self.at(FRAC_PI_2, FRAC_PI_2 - d), self.mer(FRAC_PI_2, true)));
        }
        corners.push((self.pole(), self.mer(0.0, false)));
        if let Some(d) = outgoing {
            corners.push((self.at(0.0, FRAC_PI_2 - d), self.mer(0.0, false)));
        }
        corners
    }

    /// The octant's area `R² π/2` and, about the origin, its volume term
    /// `(R A + C · ∫ n dA) / 3`, where `∫ n dA = R² (π/4) (x + y + z)`.
    fn octant_closed_form(&self) -> (f64, f64) {
        let r = self.radius;
        let area = r * r * FRAC_PI_2;
        let [x, y, z] = self.axes;
        let flux = (self.centre - Point3::new(0.0, 0.0, 0.0)).dot(x + y + z) * r * r * PI / 4.0;
        (area, (r * area + flux) / 3.0)
    }
}

/// The issue's unit sphere at `(0, 0, 10)`, and two more placements: a
/// tilted sphere of radius 2.5 far from the origin, and a large one.
fn placements() -> [Placed; 3] {
    let third = |x: f64, y: f64, z: f64| Vec3::new(x, y, z) * (1.0 / 3.0);
    [
        Placed {
            centre: Point3::new(0.0, 0.0, 10.0),
            radius: 1.0,
            axes: [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
        },
        Placed {
            centre: Point3::new(-40.0, 25.0, 3.0),
            radius: 2.5,
            axes: [
                third(2.0, 1.0, -2.0),
                third(-2.0, 2.0, -1.0),
                third(1.0, 2.0, 2.0),
            ],
        },
        Placed {
            centre: Point3::new(5e3, -2e3, 7e3),
            radius: 1e3,
            axes: [
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ],
        },
    ]
}

fn assert_within(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        ((got - want) / want).abs() <= rel,
        "{what}: {got} vs {want}, {:e} relative",
        (got - want) / want
    );
}

/// #2310: an exact octant with a meridian split `2e-7`, `1e-5` or `1e-3`
/// below its pole, on the incoming meridian, the outgoing one or both, reads
/// its closed form wherever the sphere sits. At `2e-7` the split's sample was
/// charged 4.3e-12 for its longitude against the octant's 1.6e-12, and the
/// face fell back to a reading 2.5e-5 low.
///
/// The exact path's area, and its volume term about the centre, `R A / 3`,
/// are within 1e-12 of the closed form, and so is the face integrator's
/// area. Its volume term about the origin adds `C · ∫ n dA`, whose smooth but
/// nonconstant integrand the order-5 rule reads to about 3e-11, split or not:
/// it must equal the unsplit octant's reading and stay within that rule's
/// error of the closed form.
#[test]
fn an_octant_split_near_its_pole_reads_its_closed_form() {
    for ball in placements() {
        let (area, volume) = ball.octant_closed_form();
        let whole = {
            let (topo, id) = face_on(&ball.surface(), &ball.octant(None, None));
            crate::properties::face_integrator::integrate_face(&topo, id, 5).unwrap()
        };
        for d in [2e-7, 1e-5, 1e-3] {
            for (incoming, outgoing) in [(Some(d), None), (None, Some(d)), (Some(d), Some(d))] {
                let what = format!(
                    "R {} at {:?}, split {d:e} in {incoming:?} out {outgoing:?}",
                    ball.radius, ball.centre
                );
                let (topo, id) = face_on(&ball.surface(), &ball.octant(incoming, outgoing));
                let face = topo.face(id).unwrap();
                let centred = IntegrationRule {
                    reference: ball.centre,
                    ..rule()
                };
                let exact = integrate::<false>(&topo, face, &ball.surface(), centred, 1.0).unwrap();
                assert!(exact.is_some(), "{what}: fell back");
                let exact = exact.unwrap();
                assert_within(exact.area, area, 1e-12, &format!("{what}: area"));
                assert_within(
                    exact.volume,
                    ball.radius * area / 3.0,
                    1e-12,
                    &format!("{what}: centred volume"),
                );
                let full =
                    crate::properties::face_integrator::integrate_face(&topo, id, 5).unwrap();
                assert_within(full.area, area, 1e-12, &format!("{what}: face area"));
                assert_within(
                    full.volume,
                    whole.volume,
                    1e-13,
                    &format!("{what}: as unsplit"),
                );
                assert_within(full.volume, volume, 1e-10, &format!("{what}: face volume"));
            }
        }
    }
}

/// The split octant's walk on the unit sphere at `(0, 0, 10)`, with its
/// meridians' longitudes read from their planes or, as before #2310, from
/// their samples.
fn split_walk(d: f64, planes: bool) -> ExactLoop {
    let lift = Vec3::new(0.0, 0.0, 10.0);
    let (points, normals): (Vec<Point3>, Vec<Option<Vec3>>) = [
        latitude(0.0, 0.0, FRAC_PI_2, 16),
        meridian(FRAC_PI_2, 0.0, FRAC_PI_2 - d, 16),
        meridian(FRAC_PI_2, FRAC_PI_2 - d, FRAC_PI_2, 16),
        meridian(0.0, FRAC_PI_2, 0.0, 16),
    ]
    .iter()
    .flatten()
    .map(|&(p, n)| (p + lift, n))
    .unzip();
    let frame = SphericalSurface::new(Point3::new(0.0, 0.0, 10.0), 1.0).unwrap();
    read_loop(&points, &normals, &frame, planes).unwrap()
}

/// The sensitivity of the fix: the same walk with its meridians' longitudes
/// read from their samples, as before #2310, charges the sample `2e-7` below
/// the pole past the octant's certificate, so the face fell back; read from
/// the planes, it is within it at every split. Both read the same polygon.
#[test]
fn the_split_octant_was_charged_past_its_certificate_on_sample_longitudes() {
    let budget = CERTIFIED * FRAC_PI_2;
    let old = split_walk(2e-7, false);
    assert!(
        old.lean + old.rounding > budget,
        "sample longitudes: {:e} within {budget:e}",
        old.lean + old.rounding
    );
    for d in [2e-7, 1e-5, 1e-3] {
        let new = split_walk(d, true);
        assert!(
            new.lean + new.rounding <= budget,
            "split {d:e}: plane longitudes charged {:e} of {budget:e}",
            new.lean + new.rounding
        );
        assert!(
            (new.area - FRAC_PI_2).abs() <= 1e-12 * FRAC_PI_2,
            "split {d:e}: {}",
            new.area
        );
    }
    assert!(
        (old.area - FRAC_PI_2).abs() <= 1e-12 * FRAC_PI_2,
        "{}",
        old.area
    );
}

// --- The #2318 review. ---

/// Review finding 1: on a unit sphere, the patch `x ≥ 1.65e-12`,
/// `z ≥ sin(−1.2)`, its latitude edge first. The circle `x = δ` passes for
/// a meridian, and its arc runs `π + 2.4` over the north pole; snapping it
/// to `x = 0` adds about 9.1e-12 of area. Charged over `π`, its departure
/// summed to 5.5e-12 against the 6.07e-12 budget, certifying a 1.5e-12
/// error; charged over its arc, it falls back.
#[test]
fn a_major_arc_is_charged_over_its_length() {
    let ball = unit();
    let (delta, low) = (1.65e-12, -1.2f64);
    let (s, rho) = (low.sin(), low.cos());
    let y = (rho * rho - delta * delta).sqrt();
    let (west, east) = (Point3::new(delta, -y, s), Point3::new(delta, y, s));
    let rim = Circle3D::new(Point3::new(0.0, 0.0, s), Vec3::new(0.0, 0.0, 1.0), rho).unwrap();
    let wall = Circle3D::new(
        Point3::new(delta, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        (1.0 - delta * delta).sqrt(),
    )
    .unwrap();
    let (topo, id) = face_on(&ball, &[(west, rim), (east, wall)]);
    let face = topo.face(id).unwrap();
    assert!(
        integrate::<false>(&topo, face, &ball, rule(), 1.0)
            .unwrap()
            .is_none()
    );
}

/// Its control: the same patch on `x = 0`, the half cap `π (1 + sin 1.2)`.
#[test]
fn the_half_cap_on_its_meridian_reads_its_closed_form() {
    let ball = unit();
    let low = -1.2f64;
    let (s, rho) = (low.sin(), low.cos());
    let (west, east) = (Point3::new(0.0, -rho, s), Point3::new(0.0, rho, s));
    let rim = Circle3D::new(Point3::new(0.0, 0.0, s), Vec3::new(0.0, 0.0, 1.0), rho).unwrap();
    let wall = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.0).unwrap();
    let (topo, id) = face_on(&ball, &[(west, rim), (east, wall)]);
    let face = topo.face(id).unwrap();
    let reading = integrate::<false>(&topo, face, &ball, rule(), 1.0)
        .unwrap()
        .unwrap();
    assert_within(reading.area, PI * (1.0 - s), 1e-12, "half cap");
}

/// The exact unit octant with its incoming meridian (at `π/2`) built with
/// evaluation axes `+y`, `+z` and the stored normal `+x` turned `turn`
/// toward `+y`.
fn octant_with_turned_normal(turn: f64) -> Option<FaceContribution> {
    let ball = unit();
    let upright = Circle3D::with_axes(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(turn.cos(), turn.sin(), 0.0),
        1.0,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let east = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let down = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 1.0).unwrap();
    let (topo, id) = face_on(
        &ball,
        &[
            (Point3::new(1.0, 0.0, 0.0), east),
            (Point3::new(0.0, 1.0, 0.0), upright),
            (Point3::new(0.0, 0.0, 1.0), down),
        ],
    );
    let face = topo.face(id).unwrap();
    integrate::<false>(&topo, face, &ball, rule(), 1.0).unwrap()
}

/// Review finding 2: the stored normal turned `1e-8` from the meridian's
/// evaluation axes. The trim the curve evaluates stays on the meridian at
/// `π/2`; read from the stored normal, the polygon put it at `π/2 + 1e-8`
/// and the octant read 6.4e-9 high with no departure charged. The plane is
/// now the axes' own, and the octant reads `π/2`.
#[test]
fn a_meridian_is_read_in_the_plane_it_evaluates() {
    for turn in [0.0, 1e-8] {
        let reading = octant_with_turned_normal(turn);
        assert!(reading.is_some(), "turn {turn:e}: fell back");
        assert_within(
            reading.unwrap().area,
            FRAC_PI_2,
            1e-12,
            &format!("turn {turn:e}"),
        );
    }
}

/// Three great-circle quadrants enclose one eighth of the sphere, whatever
/// its placement. Reverse a stored interval too: the wire walk must still
/// choose the same end of that arc for its first sample.
#[test]
fn distant_great_circle_corners_keep_their_octant_area() {
    use super::super::{integrate_face_area, integrate_face_fixed_about};

    for shift in [0.0, 2.0 * TAU, -3.0 * TAU] {
        for radius in [2.0, 0.2] {
            for centre in [
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, -0.5, 0.75),
                Point3::new(12_500.0, -8_600.0, 3_072.0),
                Point3::new(-4_093.0, 6_210.0, 17_003.0),
            ] {
                let ball = Placed {
                    centre,
                    radius,
                    axes: placements()[0].axes,
                };
                let sphere = ball.surface();
                let (mut topo, id) = face_on(&sphere, &ball.octant(None, None));
                let wire = topo.wire(topo.face(id).unwrap().outer_wire()).unwrap();
                let edge = topo.edge_mut(wire.edges()[1].edge()).unwrap();
                let (a, b) = edge.strict_domain().unwrap();
                edge.set_trim(Some((b + shift, a + shift)));
                let what = format!("R {radius} at {centre:?}, shift {shift}");
                let area = 4.0 * PI * radius * radius / 8.0;
                let full = integrate_face_fixed_about(&topo, id, 5, centre).unwrap();
                assert_within(full.area, area, 1e-12, &what);
                assert_within(full.volume, radius * area / 3.0, 1e-12, &what);
                assert_within(
                    integrate_face_area(&topo, id, 5).unwrap(),
                    area,
                    1e-12,
                    &what,
                );
                assert!(
                    integrate::<false>(&topo, topo.face(id).unwrap(), &sphere, rule(), 1.0)
                        .unwrap()
                        .is_some(),
                    "{what}: fell back"
                );
            }
        }
    }
}

/// A distant placement must not hide a bad join or cancel the charge for
/// the actual circle radii. A common radius error leaves all joins intact.
#[test]
fn local_samples_still_require_closed_arcs_on_the_sphere() {
    let ball = Placed {
        centre: Point3::new(12_500.0, -8_600.0, 3_072.0),
        radius: 2.0,
        axes: placements()[0].axes,
    };
    for bad_radius in [false, true] {
        let sphere = ball.surface();
        let arcs = Placed {
            radius: if bad_radius { 2.0 + 1e-11 } else { 2.0 },
            ..ball
        };
        let (mut topo, id) = face_on(&sphere, &arcs.octant(None, None));
        if !bad_radius {
            // Shorten the first arc by less than one world-coordinate ulp.
            let wire = topo.wire(topo.face(id).unwrap().outer_wire()).unwrap();
            let edge = topo.edge_mut(wire.edges()[0].edge()).unwrap();
            let (a, b) = edge.strict_domain().unwrap();
            edge.set_trim(Some((a, b - 1e-13)));
        }
        assert!(
            integrate::<false>(&topo, topo.face(id).unwrap(), &sphere, rule(), 1.0)
                .unwrap()
                .is_none()
        );
    }
}

fn contribution_bits(c: &FaceContribution) -> [u64; 14] {
    [
        c.area,
        c.volume,
        c.volume_moment_x,
        c.volume_moment_y,
        c.volume_moment_z,
        c.volume_second_x,
        c.volume_second_y,
        c.volume_second_z,
        c.volume_product_xy,
        c.volume_product_xz,
        c.volume_product_yz,
        c.centroid_x,
        c.centroid_y,
        c.centroid_z,
    ]
    .map(f64::to_bits)
}

/// The exact polygon and its trim's index do not depend on the order, so
/// within an operation's scope a face read at a second order takes the
/// first's: every order reads bit for bit what it reads alone, on octants
/// (whole and split near the pole) at every placement, a sector, and a face
/// the reading declines; each face keeps one polygon however often it is
/// read, a face of other numbers never takes another's, and the scope
/// leaves nothing behind.
#[test]
fn every_order_reads_the_kept_polygon_bit_for_bit() {
    use super::super::prepared_trims::{kept, kept_polygons, with_prepared_trims};
    use crate::properties::face_integrator::integrate_face;

    let mut faces: Vec<(Topology, FaceId)> = Vec::new();
    for ball in placements() {
        for (incoming, outgoing) in [(None, None), (Some(1e-5), None), (Some(1e-3), Some(2e-7))] {
            faces.push(face_on(&ball.surface(), &ball.octant(incoming, outgoing)));
        }
    }
    faces.push(face_on(&sphere(), &sector(0.2, 1.3)));
    // Declined: a latitude inside the pole tolerance.
    let (near, far) = (FRAC_PI_2 - 8e-8, FRAC_PI_2 - 2e-7);
    faces.push(face_on(&sphere(), &sector(far, near)));
    let orders = [5, 3, 8, 5];
    let alone: Vec<Vec<[u64; 14]>> = faces
        .iter()
        .map(|(topo, id)| {
            orders
                .iter()
                .map(|&order| contribution_bits(&integrate_face(topo, *id, order).unwrap()))
                .collect()
        })
        .collect();
    assert_eq!(kept_polygons(), None);
    with_prepared_trims(|| {
        for ((topo, id), alone) in faces.iter().zip(&alone) {
            for (&order, want) in orders.iter().zip(alone) {
                let got = contribution_bits(&integrate_face(topo, *id, order).unwrap());
                assert_eq!(&got, want, "order {order}");
            }
        }
        // One polygon per face, the last four kept; the trims' indexes too.
        assert_eq!(kept_polygons(), Some(4));
        assert!(kept().is_some_and(|n| n > 0));
        // Read in reverse, each face still reads its own polygon.
        for ((topo, id), alone) in faces.iter().zip(&alone).rev() {
            let got = contribution_bits(&integrate_face(topo, *id, 5).unwrap());
            assert_eq!(&got, &alone[0]);
        }
    });
    assert_eq!(kept_polygons(), None);
    assert_eq!(kept(), None);
}

/// The polygon's key reads what the sampler reads: two faces on one sphere
/// with the same circles and corners, whose wires differ only in which
/// vertex ends an edge (two vertices at one point, where the sampler chains
/// edges by identity), read apart. So does a corner moved by one unit in
/// the last place.
#[test]
fn faces_differing_in_a_vertex_or_a_corner_bit_do_not_share_a_polygon() {
    let corners = sector(0.2, 1.3);
    let (mut topo, id) = face_on(&sphere(), &corners);
    let face = topo.face(id).unwrap().clone();
    let key = polygon_key(&topo, &face, &sphere()).unwrap();
    assert_eq!(polygon_key(&topo, &face, &sphere()), Some(key.clone()));

    // The same wire with its first edge ending on a second vertex at the
    // same point.
    let edges = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
    let first = topo.edge(edges[0].edge()).unwrap().clone();
    let twin = topo.add_vertex(Vertex::new(corners[1].0, 1e-9));
    let mut moved = Edge::new(first.start(), twin, first.curve().clone());
    moved.set_trim(first.trim());
    let mut walk = edges;
    walk[0] = OrientedEdge::new(topo.add_edge(moved), true);
    let wire = topo.add_wire(Wire::new(walk, true).unwrap());
    let twin_face = Face::new(wire, vec![], FaceSurface::Sphere(sphere()));
    let twin_key = polygon_key(&topo, &twin_face, &sphere()).unwrap();
    assert_ne!(twin_key, key);
    // Its own polygon is read afresh: the same as with no scope.
    let rule = rule();
    let alone = integrate::<false>(&topo, &twin_face, &sphere(), rule, 1.0).unwrap();
    super::super::prepared_trims::with_prepared_trims(|| {
        let first = integrate::<false>(&topo, &face, &sphere(), rule, 1.0).unwrap();
        let second = integrate::<false>(&topo, &twin_face, &sphere(), rule, 1.0).unwrap();
        assert_eq!(
            second.as_ref().map(contribution_bits),
            alone.as_ref().map(contribution_bits)
        );
        assert!(first.is_some());
    });

    // A corner one unit in the last place off.
    let mut nudged = corners;
    nudged[0].0 = Point3::new(
        f64::from_bits(nudged[0].0.x().to_bits() + 1),
        nudged[0].0.y(),
        nudged[0].0.z(),
    );
    let (topo, id) = face_on(&sphere(), &nudged);
    assert_ne!(
        polygon_key(&topo, topo.face(id).unwrap(), &sphere()),
        Some(key)
    );
}
