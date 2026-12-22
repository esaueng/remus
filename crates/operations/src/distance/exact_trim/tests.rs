//! Trims and nets read against closed forms.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;

/// A unit cylinder of height one: its two planar caps and its wall.
pub fn unit_cylinder(topo: &mut Topology) -> (Vec<(FaceId, f64)>, FaceId) {
    let solid = crate::primitives::make_cylinder(topo, 1.0, 1.0).unwrap();
    let mut caps = Vec::new();
    let mut wall = None;
    for face in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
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
    Budget::new(1 << 22, "test: unread")
}

#[allow(clippy::cast_precision_loss)]
pub fn angle(k: usize, count: usize) -> f64 {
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
