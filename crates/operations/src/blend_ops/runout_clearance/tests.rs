//! Run-out clearance readings against closed forms.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;

/// A unit cylinder of height one: its two planar caps and its wall.
fn unit_cylinder(topo: &mut Topology) -> (Vec<(FaceId, f64)>, FaceId) {
    let solid = crate::primitives::make_cylinder(topo, 1.0, 1.0).unwrap();
    let mut caps = Vec::new();
    let mut wall = None;
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => {
                let edge = face_edges(topo, face).unwrap()[0];
                let height = topo
                    .vertex(topo.edge(edge).unwrap().start())
                    .unwrap()
                    .point()
                    .z();
                caps.push((face, height));
            }
            FaceSurface::Cylinder(_) => wall = Some(face),
            other => panic!("unexpected cylinder face {other:?}"),
        }
    }
    assert_eq!(caps.len(), 2);
    (caps, wall.unwrap())
}

fn budget() -> Budget {
    Budget { left: WORK_LIMIT }
}

#[allow(clippy::cast_precision_loss)]
fn angle(k: usize, count: usize) -> f64 {
    (k as f64 + 0.5) * std::f64::consts::TAU / count as f64
}

/// A cap's disk is read as the circle, not its chords: a point `0.0025`
/// inside the rim is on it and one `0.0025` outside is off it, at 64 angles,
/// most of them between any 32 samples of the rim, where a chord passes
/// within `0.995` of the centre.
#[test]
fn a_disk_is_read_up_to_its_rim() {
    let mut topo = Topology::new();
    let (caps, _) = unit_cylinder(&mut topo);
    for (face, height) in caps {
        let context =
            FaceContext::read(&topo, face, &Frame::at(Point3::new(0.0, 0.0, 0.0))).unwrap();
        for k in 0..64 {
            let (s, c) = angle(k, 64).sin_cos();
            for (rho, inside) in [(0.5, true), (0.9975, true), (1.0025, false), (2.0, false)] {
                let point = Point3::new(rho * c, rho * s, height);
                assert_eq!(
                    context.contains_exactly(point, &mut budget()).unwrap(),
                    Some(inside),
                    "cap at {height}, radius {rho}, angle {k}"
                );
            }
        }
    }
}

/// A band patch crossing a cap's plane `0.0025` inside its rim, with a
/// bounding ball far smaller than that, is not taken as clear of the cap.
#[test]
fn a_patch_through_a_disk_near_its_rim_is_refused() {
    let mut topo = Topology::new();
    let (caps, _) = unit_cylinder(&mut topo);
    let exempt = Exempt::new(Vec::new(), 1.0);
    for (face, height) in caps {
        let context =
            FaceContext::read(&topo, face, &Frame::at(Point3::new(0.0, 0.0, 0.0))).unwrap();
        for k in 0..32 {
            let (s, c) = angle(k, 32).sin_cos();
            let centre = Point3::new(0.9975 * c, 0.9975 * s, height);
            let along = Vec3::new(-s, c, 0.0) * 3e-4;
            let up = Vec3::new(0.0, 0.0, 3e-4);
            let patch: Patch = vec![
                vec![
                    homogeneous(centre - along - up, 1.0),
                    homogeneous(centre + along - up, 1.0),
                ],
                vec![
                    homogeneous(centre - along + up, 1.0),
                    homogeneous(centre + along + up, 1.0),
                ],
            ];
            let met = band_meets_face(patch, &context, &exempt, &mut budget(), 0).unwrap();
            assert!(met.is_some(), "cap at {height}, angle {k}: taken as clear");
            // The same patch outside the rim is clear.
            let outside = Point3::new(1.0025 * c, 1.0025 * s, height);
            let patch: Patch = vec![
                vec![
                    homogeneous(outside - along - up, 1.0),
                    homogeneous(outside + along - up, 1.0),
                ],
                vec![
                    homogeneous(outside - along + up, 1.0),
                    homogeneous(outside + along + up, 1.0),
                ],
            ];
            let met = band_meets_face(patch, &context, &exempt, &mut budget(), 0).unwrap();
            assert!(met.is_none(), "cap at {height}, angle {k}: outside refused");
        }
    }
}

/// A cylinder wall is read along its rulings: on it between its rims, off
/// it past them, `1e-3` from either rim.
#[test]
fn a_cylinder_wall_is_read_up_to_its_rims() {
    let mut topo = Topology::new();
    let (_, wall) = unit_cylinder(&mut topo);
    let context = FaceContext::read(&topo, wall, &Frame::at(Point3::new(0.0, 0.0, 0.0))).unwrap();
    for k in 0..16 {
        let (s, c) = angle(k, 16).sin_cos();
        for (z, inside) in [
            (0.5, true),
            (1e-3, true),
            (1.0 - 1e-3, true),
            (-1e-3, false),
            (1.0 + 1e-3, false),
            (2.0, false),
        ] {
            let point = Point3::new(c, s, z);
            assert_eq!(
                context.contains_exactly(point, &mut budget()).unwrap(),
                Some(inside),
                "height {z}, angle {k}"
            );
        }
    }
}

/// Weights are scaled before `w·P` is formed: a net whose weights are all the
/// smallest subnormal keeps its hull where the points are, and one whose
/// weights span more than `1e150` is not read.
#[test]
fn subnormal_weights_keep_the_hull() {
    let tiny = f64::from_bits(1);
    let points = vec![
        vec![
            Point3::new(13.55, 0.15, 12.72),
            Point3::new(13.55, 0.27, 12.80),
        ],
        vec![
            Point3::new(50.0, 0.15, 12.72),
            Point3::new(50.0, 0.27, 12.80),
        ],
    ];
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let surface = remus_math::nurbs::surface::NurbsSurface::new(
        1,
        1,
        knots.clone(),
        knots.clone(),
        points.clone(),
        vec![vec![tiny; 2]; 2],
    )
    .unwrap();
    let patches = surface_patches(&surface, &Frame::at(Point3::new(0.0, 0.0, 0.0))).unwrap();
    let bounds = Bounds::of(patches.iter().flatten().flatten()).unwrap();
    for (k, (lo, hi)) in [(13.55, 50.0), (0.15, 0.27), (12.72, 12.80)]
        .into_iter()
        .enumerate()
    {
        assert!(
            (bounds.lo[k] - lo).abs() < 1e-9,
            "axis {k}: {}",
            bounds.lo[k]
        );
        assert!(
            (bounds.hi[k] - hi).abs() < 1e-9,
            "axis {k}: {}",
            bounds.hi[k]
        );
    }
    let wide = remus_math::nurbs::surface::NurbsSurface::new(
        1,
        1,
        knots.clone(),
        knots,
        points,
        vec![vec![1.0, 1e-200], vec![1.0, 1.0]],
    )
    .unwrap();
    assert!(surface_patches(&wide, &Frame::at(Point3::new(0.0, 0.0, 0.0))).is_none());
    assert_eq!(weight_scale(&[tiny, tiny]), Some(tiny));
    assert_eq!(weight_scale(&[2.0, 1.0]), Some(2.0));
    assert_eq!(weight_scale(&[0.0, 1.0]), None);
}

/// A split at `t` lands on the curve: a line's at its point `t` along, a
/// quarter circle's on the unit circle.
#[test]
fn splits_land_on_the_curve() {
    let line = vec![
        homogeneous(Point3::new(0.0, 0.0, 0.0), 1.0),
        homogeneous(Point3::new(10.0, 0.0, 0.0), 1.0),
    ];
    let (left, right) = split_at(&line, 0.3);
    assert!((projected(left[1]).x() - 3.0).abs() < 1e-12);
    assert!((projected(right[0]).x() - 3.0).abs() < 1e-12);
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = vec![
        homogeneous(Point3::new(1.0, 0.0, 0.0), 1.0),
        homogeneous(Point3::new(1.0, 1.0, 0.0), w),
        homogeneous(Point3::new(0.0, 1.0, 0.0), 1.0),
    ];
    for t in [0.1, 0.37, 0.5, 0.9] {
        let (left, right) = split_at(&arc, t);
        let p = projected(*left.last().unwrap());
        assert!((p.x().hypot(p.y()) - 1.0).abs() < 1e-12, "t {t}");
        assert_eq!(left.last(), right.first());
    }
}

/// Far from the origin, read relative to a vertex of the part, a box about a
/// run-out vertex carries the rounding allowance of the part's size: at
/// `2^28` an allowance read from the coordinates alone would be a
/// half-diagonal of about `4.6e-4`, past the `4e-4` ball.
#[test]
fn far_out_boxes_keep_the_part_s_rounding() {
    let far = Point3::new(268_435_456.0, 15.0, 0.0);
    let global = Bounds::of(&[homogeneous(far, 1.0)]).unwrap();
    assert!(global.half_diagonal() > 4e-4);
    let frame = Frame::at(Point3::new(268_435_441.0, 0.0, 0.0));
    let vertex = frame.local(far);
    assert_eq!((vertex.x(), vertex.y(), vertex.z()), (15.0, 15.0, 0.0));
    assert!(frame.global(vertex) == far);
    let exempt = Exempt::new(vec![vertex], 2.0);
    let local = Bounds::of(&[homogeneous(vertex, 1.0)]).unwrap();
    assert!(local.half_diagonal() < 1e-10);
    assert!(exempt.covers(&local));
    // The shift's own rounding: a few units in the last place at `2^28`.
    assert!(frame.error > 0.0 && frame.error < 1e-6);
    assert!((exempt_radius(2.0) - 4e-4).abs() < 1e-18);
    assert!((exempt_radius(40.0) - 4e-3).abs() < 1e-15);
}

/// A point on the wall's periodic seam ruling, whose rays up and down each
/// pass a rim's vertex, is read by going round the circle first.
#[test]
fn a_point_on_the_seam_ruling_is_read() {
    let mut topo = Topology::new();
    let (_, wall) = unit_cylinder(&mut topo);
    let context = FaceContext::read(&topo, wall, &Frame::at(Point3::new(0.0, 0.0, 0.0))).unwrap();
    let seam = context.corners[0];
    for (z, inside) in [(0.5, true), (1e-3, true), (1.5, false), (-0.5, false)] {
        let point = Point3::new(seam.x(), seam.y(), z);
        assert_eq!(
            context.contains_exactly(point, &mut budget()).unwrap(),
            Some(inside),
            "height {z} on the seam ruling"
        );
    }
}

/// Weights are scaled before a surface of several spans is cut into patches:
/// knot insertion forms `w·P` itself, and with weights of `1e-320` it moved a
/// plane at `x = 0.37` by `4.35e-4`.
#[test]
fn subnormal_weights_keep_the_hull_across_spans() {
    let points: Vec<Vec<Point3>> = (0..4)
        .map(|i| {
            (0..2)
                .map(|j| Point3::new(0.37, 0.3 * f64::from(i), 0.7 * f64::from(j)))
                .collect()
        })
        .collect();
    let surface = remus_math::nurbs::surface::NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        points,
        vec![vec![1e-320; 2]; 4],
    )
    .unwrap();
    let patches = surface_patches(&surface, &Frame::at(Point3::new(0.0, 0.0, 0.0))).unwrap();
    assert_eq!(patches.len(), 2);
    for point in patches.iter().flatten().flatten() {
        let x = projected(*point).x();
        assert!((x - 0.37).abs() < 1e-12, "x = {x}");
    }
}
