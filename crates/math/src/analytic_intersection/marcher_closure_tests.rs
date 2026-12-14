//! A marched loop closes on the step that passes its seed (`passes_seed`),
//! and that step can stop any fraction of a step short of the seed. A last
//! sample a sliver from its seed left a closing span thousands of times
//! shorter than its neighbours, which the fit can only split, never widen:
//! the interpolant rang about it at ten times the fit residual and the whole
//! section was refused (#2374).

#![allow(clippy::unwrap_used, clippy::panic)]

use super::*;

/// The section of a consumer's tilted sphere × cylinder pair: a sphere of
/// radius 73.5 at (25.5, -1.5, 0) and a radius 7 cylinder from (0, 0, 58)
/// along a tilted axis, its wall band 64.1 long, as the boolean marches them.
/// The cylinder's lower cap lies inside the sphere and its upper cap outside,
/// so the wall crosses the sphere in one closed loop.
fn tilted_pair() -> (SphericalSurface, CylindricalSurface, (f64, f64)) {
    let sphere = SphericalSurface::new(Point3::new(25.5, -1.5, 0.0), 73.5).unwrap();
    let cylinder = CylindricalSurface::new(
        Point3::new(0.0, 0.0, 58.0),
        Vec3::new(
            0.163_175_911_166_534_4,
            -0.342_020_143_325_667_8,
            0.925_416_578_398_323_7,
        ),
        6.999_999_999_999_999,
    )
    .unwrap();
    (
        sphere,
        cylinder,
        (-5.168_784_327_091_745_5e-15, 64.100_000_000_000_01),
    )
}

#[test]
fn tilted_sphere_cylinder_loop_closes_and_fits() {
    let (sphere, cylinder, band) = tilted_pair();
    let curves = intersect_analytic_analytic_hinted(
        AnalyticSurface::Sphere(&sphere),
        AnalyticSurface::Cylinder(&cylinder),
        32,
        VRangeHint::from_width(None),
        VRangeHint::from_width(Some(band)),
    )
    .unwrap_or_else(|e| panic!("the section was refused: {e}"));
    assert_eq!(curves.len(), 1, "one loop round the wall");
    let curve = &curves[0];
    let samples: Vec<Point3> = curve.points.iter().map(|s| s.point).collect();
    assert_eq!(
        samples.first(),
        samples.last(),
        "the loop closes on its seed"
    );

    let to_sphere = |p: Point3| (p - sphere.center()).length() - sphere.radius();
    let to_cylinder = |p: Point3| {
        let w = p - cylinder.origin();
        (w - cylinder.axis() * w.dot(cylinder.axis())).length() - cylinder.radius()
    };
    // The fitted spline, not only its samples, stays on both carriers to the
    // marcher's 1e-9 fit residual.
    let (t0, t1) = curve.curve.domain();
    for i in 0..=2000 {
        let p = curve
            .curve
            .evaluate((t1 - t0).mul_add(f64::from(i) / 2000.0, t0));
        let off = to_sphere(p).abs().max(to_cylinder(p).abs());
        assert!(off <= 1e-9, "the spline sits {off:e} off a carrier");
    }
    // No closing span is a sliver of its neighbours: the shortest span is at
    // least a twentieth of the median.
    let mut spans: Vec<f64> = samples.windows(2).map(|w| (w[1] - w[0]).length()).collect();
    let shortest = spans.iter().copied().fold(f64::INFINITY, f64::min);
    spans.sort_by(f64::total_cmp);
    let median = spans[spans.len() / 2];
    assert!(
        shortest >= median / 20.0,
        "a span of {shortest:e} against a median of {median:e}"
    );
}
