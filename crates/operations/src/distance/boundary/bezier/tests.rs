#![allow(clippy::unwrap_used, clippy::float_cmp)]
use super::*;
use crate::boolean::{
    FaceSpec,
    assembly::{BoundaryCurveOverride, assemble_solid_mixed_with_history_and_curves},
};
use crate::distance::{nearest_boundary_curvatures, solid_boundary_normals};
use crate::transform::transform_solid;
use remus_math::mat::Mat4;
use remus_topology::SolidId;
use remus_topology::explorer::{solid_edges, solid_faces};

fn prism(flat: bool) -> (Topology, SolidId) {
    let mut t = Topology::new();
    let z = Vec3::new(0., 0., 1.);
    let up = z * 4.;
    let p = |x, y| Point3::new(x, y, 0.);
    let [a, b, c, d, e] = [p(1., 0.), p(0., 1.), p(0., 3.), p(3., 3.), p(3., 0.)];
    let (points, weights) = if flat {
        // Cubic with both second jets in the respective tangent planes.
        (vec![a, p(0., 0.), p(0., 0.), b], vec![1.; 4])
    } else {
        (
            vec![a, p(0., 0.), b],
            vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.],
        )
    };
    let n = points.len();
    let mut knots = vec![0.; n];
    knots.resize(n * 2, 1.);
    let surface = NurbsSurface::new(
        n - 1,
        1,
        knots.clone(),
        vec![0., 0., 1., 1.],
        points.iter().map(|&v| vec![v, v + up]).collect(),
        weights.iter().map(|&w| vec![w, w]).collect(),
    )
    .unwrap();
    let plane = |vertices: Vec<Point3>, normal: Vec3| FaceSpec::Planar {
        d: crate::dot_normal_point(normal, vertices[0]),
        vertices,
        normal,
        inner_wires: vec![],
    };
    let mut specs = vec![
        FaceSpec::Surface {
            vertices: vec![a, a + up, b + up, b],
            surface: FaceSurface::Nurbs(surface),
            reversed: true,
            inner_wires: vec![],
        },
        plane(vec![a, b, c, d, e], -z),
        plane(vec![e + up, d + up, c + up, b + up, a + up], z),
    ];
    for (l, r) in [(b, c), (c, d), (d, e), (e, a)] {
        specs.push(plane(
            vec![r, l, l + up, r + up],
            z.cross(r - l).normalize().unwrap(),
        ));
    }
    let curve = NurbsCurve::new(n - 1, knots, points.clone(), weights.clone()).unwrap();
    let far = NurbsCurve::new(
        n - 1,
        curve.knots().to_vec(),
        points.iter().map(|&v| v + up).collect(),
        weights,
    )
    .unwrap();
    let edges = [
        BoundaryCurveOverride {
            start: a,
            end: b,
            curve: EdgeCurve::NurbsCurve(curve),
            trim: (0., 1.),
        },
        BoundaryCurveOverride {
            start: b + up,
            end: a + up,
            curve: EdgeCurve::NurbsCurve(far),
            trim: (1., 0.),
        },
    ];
    let s = assemble_solid_mixed_with_history_and_curves(&mut t, &specs, &edges, Tolerance::new())
        .unwrap()
        .solid;
    (t, s)
}

fn check(t: &Topology, s: SolidId, p: Point3, n: Vec3, k: [f64; 2]) {
    let normal = solid_boundary_normals(t, &[p], s).unwrap()[0].unwrap();
    assert!((normal - n).length() < 1e-11, "{normal:?} vs {n:?}");
    let pair = nearest_boundary_curvatures(t, &[p], s).unwrap()[0].unwrap();
    assert!(
        pair.into_iter().zip(k).all(|(a, b)| (a - b).abs() < 1e-11),
        "{pair:?} vs {k:?}"
    );
}

#[test]
fn circular_section_known_feet_and_rigid_motion() {
    let (mut t, s) = prism(false);
    let n = Vec3::new(-0.6, -0.8, 0.);
    let p = Point3::new(0.4, 0.2, 1.7);
    for gap in [0., -2e-7, 5e-7] {
        check(&t, s, p + n * gap, n, [1., 0.]);
    }
    assert_eq!(
        solid_boundary_normals(&t, &[p + n * 2e-6], s).unwrap(),
        [None]
    );
    assert!(nearest_boundary_curvatures(&t, &[p + n * 0.01], s).is_err());
    let m = Mat4::translation(4., -3., 5.) * Mat4::rotation_x(0.32) * Mat4::rotation_y(-0.6);
    transform_solid(&mut t, s, &m).unwrap();
    check(
        &t,
        s,
        m.mul_point(p),
        m.mul_point(p + n) - m.mul_point(p),
        [1., 0.],
    );
}

#[test]
fn tangent_join_keeps_curvature_disagreement() {
    let rail = [Point3::new(1., 0., 2.)];
    let n = Vec3::new(0., -1., 0.);
    let (t, s) = prism(false);
    assert!((solid_boundary_normals(&t, &rail, s).unwrap()[0].unwrap() - n).length() < 1e-12);
    assert!(nearest_boundary_curvatures(&t, &rail, s).is_err());
    let (t, s) = prism(true);
    check(&t, s, rail[0], n, [0., 0.]);
    check(&t, s, Point3::new(1. + 1e-8, 0., 2.), n, [0., 0.]);
}

#[test]
fn planar_cap_keeps_curved_sliver_and_crease() {
    let (t, s) = prism(false);
    // This point is inside the arc but outside its endpoint chord.
    check(
        &t,
        s,
        Point3::new(0.35, 0.35, 0.),
        Vec3::new(0., 0., -1.),
        [0., 0.],
    );
    let rim = [Point3::new(0.4, 0.2, 0.), Point3::new(0.4, 0.2, 4.)];
    assert_eq!(solid_boundary_normals(&t, &rim, s).unwrap(), [None, None]);
    assert_eq!(
        nearest_boundary_curvatures(&t, &rim, s).unwrap(),
        [None, None]
    );
    assert_eq!(
        solid_boundary_normals(&t, &[Point3::new(0.1, 0.1, 0.)], s).unwrap(),
        [None]
    );
}

#[test]
fn altered_side_weight_partial_trim_and_singular_row_refuse() {
    for case in 0..3 {
        let (mut t, s) = prism(false);
        let edge = solid_edges(&t, s)
            .unwrap()
            .into_iter()
            .find(|&id| matches!(t.edge(id).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
            .unwrap();
        let face = solid_faces(&t, s)
            .unwrap()
            .into_iter()
            .find(|&id| matches!(t.face(id).unwrap().surface(), FaceSurface::Nurbs(_)))
            .unwrap();
        match case {
            0 => {
                let EdgeCurve::NurbsCurve(c) = t.edge(edge).unwrap().curve() else {
                    unreachable!()
                };
                let other = NurbsCurve::new(
                    2,
                    c.knots().to_vec(),
                    c.control_points().to_vec(),
                    vec![1.; 3],
                )
                .unwrap();
                t.edge_mut(edge)
                    .unwrap()
                    .set_curve(EdgeCurve::NurbsCurve(other));
            }
            1 => t.edge_mut(edge).unwrap().set_trim(Some((0., 0.9))),
            _ => {
                let FaceSurface::Nurbs(n) = t.face(face).unwrap().surface() else {
                    unreachable!()
                };
                let mut points = n.control_points().to_vec();
                points[1] = points[0].clone();
                let bad = n.with_control_points(points).unwrap();
                assert!(!Net::new(&bad).regular());
                t.face_mut(face)
                    .unwrap()
                    .set_surface(FaceSurface::Nurbs(bad));
            }
        }
        let p = [Point3::new(3., 2., 2.)];
        assert!(solid_boundary_normals(&t, &p, s).is_err());
        assert!(nearest_boundary_curvatures(&t, &p, s).is_err());
    }
}

#[test]
fn two_regular_preimages_cannot_claim_the_same_foot() {
    // x=48(t-1/4)(t-3/4), y=2x(t-1/2). The crossing has two
    // transverse tangents, neither of which is a singularity.
    let points = [(9., -9.), (-7., 13.), (-7., -13.), (9., 9.)];
    let s = NurbsSurface::new(
        3,
        1,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![0., 0., 1., 1.],
        points
            .map(|(x, y)| vec![Point3::new(x, y, 0.), Point3::new(x, y, 1.)])
            .to_vec(),
        vec![vec![1.; 2]; 4],
    )
    .unwrap();
    let net = Net::new(&s);
    assert!(net.regular());
    let p = Point3::new(0., 0., 0.5);
    for u in [0.25, 0.75] {
        assert_eq!((u - 0.25) * (u - 0.75), 0.);
        assert!((s.evaluate(u, 0.5) - p).length() < 1e-14);
        assert!(!net.certify(p, 1e-13, Some([u, 0.5])));
    }
}

#[test]
fn doubly_curved_rational_cap_and_bowed_line_refusal() {
    let mut t = Topology::new();
    let solid = crate::primitives::make_box(&mut t, 1., 1., 1.).unwrap();
    let z = Vec3::new(0., 0., 1.);
    let top = solid_faces(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&id| t.face(id).unwrap().effective_plane_normal() == Some(z))
        .unwrap();
    let knots = vec![0., 0., 0., 1., 1., 1.];
    let mut net = [0., 0.5, 1.]
        .map(|x| [0., 0.5, 1.].map(|y| Point3::new(x, y, 1.)).to_vec())
        .to_vec();
    let mut weights = vec![vec![1.; 3]; 3];
    net[1][1] = Point3::new(0.5, 0.5, 1.5);
    weights[1][1] = 2.;
    let cap = NurbsSurface::new(2, 2, knots.clone(), knots, net.clone(), weights).unwrap();
    let face = t.face_mut(top).unwrap();
    face.set_surface(FaceSurface::Nurbs(cap.clone()));
    face.set_reversed(false);
    // With B=4u(1-u)v(1-v), z=1+B/(1+B). At the centre both
    // tangents have length 4/5 and z_uu=z_vv=-32/25, z_uv=0.
    let p = Point3::new(0.5, 0.5, 1.2);
    check(&t, solid, p + z * 2e-7, z, [2., 2.]);
    net[0][1] = Point3::new(0., 0.5, 1.01);
    t.face_mut(top)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(cap.with_control_points(net).unwrap()));
    assert!(solid_boundary_normals(&t, &[p], solid).is_err());
}

#[test]
fn cap_centre_with_equidistant_arc_in_reach() {
    let (mut t, s) = prism(false);
    let r = 5e-7;
    transform_solid(&mut t, s, &Mat4::scale(r, r, r)).unwrap();
    let p = Point3::new(r, r, 0.);
    let n = Vec3::new(0., 0., -1.);
    let patches = super::super::prepare(&t, s).unwrap();
    let cap = patches
        .iter()
        .find(|patch| t.face(patch.id).unwrap().effective_plane_normal() == Some(n))
        .unwrap();
    assert_eq!(plane(&t, cap.id, p, n, 0.).unwrap(), Some(p));
    check(&t, s, p, n, [0., 0.]);
    check(&t, s, Point3::new(r, r, r * 0.1), n, [0., 0.]);
    // At 45 degrees each horizontal coordinate of the wall can
    // be closer than the cap, but the wall itself is farther away.
    check(&t, s, Point3::new(r, r, r * 0.8), n, [0., 0.]);
    check(&t, s, Point3::new(r, r, r * 3.2), -n, [0., 0.]);
    check(&t, s, Point3::new(r, r, 4. * r), -n, [0., 0.]);
    // At mid-height the entire quarter circle is nearest. A later
    // witness must not allow this unresolved tie to be discarded.
    let axis = [Point3::new(r, r, 2. * r)];
    assert!(solid_boundary_normals(&t, &axis, s).is_err());
    assert!(nearest_boundary_curvatures(&t, &axis, s).is_err());
}

fn cylindrical_join(bump: f64) -> (Topology, SolidId) {
    use remus_math::surfaces::CylindricalSurface;
    let mut t = Topology::new();
    let o = Point3::new(0., 0., 0.);
    let x = Vec3::new(1., 0., 0.);
    let y = Vec3::new(0., 1., 0.);
    let z = Vec3::new(0., 0., 1.);
    let (a, b) = (o + x, o + y);
    // (1-v², 2v)/(1+v²) lies exactly on the unit circle.
    let arc = [a, a + y, b];
    let knots = vec![0., 0., 0., 1., 1., 1.];
    let weights = vec![1., 1., 2.];
    let mut poles = [0., 0.5, 1.]
        .map(|h| arc.map(|p| p + z * h).to_vec())
        .to_vec();
    // Alter only the far section, leaving position and tangent plane
    // at the join identical but changing its axial second derivative.
    poles[2][1] = poles[2][1] + x * bump;
    let far = poles[2].clone();
    let surface = NurbsSurface::new(
        2,
        2,
        knots.clone(),
        knots.clone(),
        poles,
        vec![weights.clone(); 3],
    )
    .unwrap();
    let plane = |vertices: Vec<Point3>, normal: Vec3| FaceSpec::Planar {
        d: crate::dot_normal_point(normal, vertices[0]),
        vertices,
        normal,
        inner_wires: vec![],
    };
    let specs = [
        FaceSpec::CylindricalFace {
            vertices: vec![a - z, b - z, b, a],
            cylinder: CylindricalSurface::new(o, z, 1.).unwrap(),
            reversed: false,
            inner_wires: vec![],
        },
        FaceSpec::Surface {
            vertices: vec![a, b, b + z, a + z],
            surface: FaceSurface::Nurbs(surface),
            reversed: true,
            inner_wires: vec![],
        },
        plane(vec![o - z, b - z, a - z], -z),
        plane(vec![o + z, a + z, b + z], z),
        plane(vec![o - z, a - z, a, a + z, o + z], -y),
        plane(vec![o - z, o + z, b + z, b, b - z], -x),
    ];
    let edges = [BoundaryCurveOverride {
        start: a + z,
        end: b + z,
        trim: (0., 1.),
        curve: EdgeCurve::NurbsCurve(NurbsCurve::new(2, knots, far, weights).unwrap()),
    }];
    let s = assemble_solid_mixed_with_history_and_curves(&mut t, &specs, &edges, Tolerance::new())
        .unwrap()
        .solid;
    (t, s)
}

#[test]
fn placed_cylinder_has_exact_zero_along_the_ruling_only_for_an_extrusion() {
    let m = Mat4::translation(4., -3., 5.);
    let (mut t, s) = cylindrical_join(0.);
    transform_solid(&mut t, s, &m).unwrap();
    for k in 1..10 {
        let v = f64::from(k) / 10.;
        let n = Vec3::new(1. - v * v, 2. * v, 0.) * (1. + v * v).recip();
        let p = m.mul_point(Point3::new(n.x(), n.y(), 0.));
        check(&t, s, p, n, [1., 0.]);
    }
    let (mut t, s) = cylindrical_join(1e-13);
    transform_solid(&mut t, s, &m).unwrap();
    let p = [m.mul_point(Point3::new(0.6, 0.8, 0.))];
    assert!(solid_boundary_normals(&t, &p, s).unwrap()[0].is_some());
    assert!(nearest_boundary_curvatures(&t, &p, s).is_err());
}

#[test]
fn equal_rounded_steps_do_not_prove_an_extrusion() {
    let knots = vec![0., 0., 1., 1.];
    let mut poles = [0., 1.]
        .map(|u| [0., 1.].map(|v| Point3::new(u, v, u)).to_vec())
        .to_vec();
    let make =
        |net, weights| NurbsSurface::new(1, 1, knots.clone(), knots.clone(), net, weights).unwrap();
    let weights = vec![vec![1.; 2]; 2];
    assert!(linear_extrusion(&make(poles.clone(), weights.clone())));
    // The four poles are no longer coplanar, but subtracting in
    // ordinary precision still gives the same u step on both sides.
    poles[0][0] = Point3::new(0., 0., f64::EPSILON / 8.);
    assert_eq!(poles[1][0] - poles[0][0], poles[1][1] - poles[0][1]);
    assert!(!linear_extrusion(&make(poles, weights)));
}

#[test]
fn concentrated_parameter_speed_can_shrink_the_convex_neighbourhood() {
    // (x,y)=(256u/(1+255u), v). At u=0 the nearest point is
    // unique, but the second derivative of x² changes sign already
    // at 1/510, inside the first 1/256 cell.
    let knots = vec![0., 0., 1., 1.];
    let s = NurbsSurface::new(
        1,
        1,
        knots.clone(),
        knots,
        [0., 1.]
            .map(|x| vec![Point3::new(x, 0., 0.), Point3::new(x, 1., 0.)])
            .to_vec(),
        vec![vec![1.; 2], vec![256.; 2]],
    )
    .unwrap();
    let net = Net::new(&s);
    assert!(net.regular());
    let p = Point3::new(0., 0.5, 1e-8);
    assert!(net.certify(p, 1.001e-8, Some([0., 0.5])));
    assert!(!net.certify(p, 1.001e-8, None));

    // Use the same rational patch on the box's top at z=1. This time
    // the public query must locate the foot, including a constrained
    // minimum exactly on the shared edge, without a supplied seed.
    let mut t = Topology::new();
    let solid = crate::primitives::make_box(&mut t, 1., 1., 1.).unwrap();
    let up = Vec3::new(0., 0., 1.);
    let top = solid_faces(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&id| t.face(id).unwrap().effective_plane_normal() == Some(up))
        .unwrap();
    let poles = s
        .control_points()
        .iter()
        .map(|row| row.iter().map(|&q| q + up).collect())
        .collect();
    let face = t.face_mut(top).unwrap();
    face.set_surface(FaceSurface::Nurbs(s.with_control_points(poles).unwrap()));
    face.set_reversed(false);
    let near = Point3::new(0.01, 0.5, 1.);
    let edge = Point3::new(0., 0.5, 1.);
    let got = solid_boundary_normals(&t, &[near, edge, near + up * 1e-8], solid).unwrap();
    assert_eq!(got[1], None);
    for i in [0, 2] {
        assert!((got[i].unwrap() - up).length() < 1e-12);
    }
}

#[test]
fn shallow_rational_cap_retains_curvature_after_translation() {
    let z = 4096.;
    let h = 1. / 8192.;
    let w = 1.7;
    let mut t = Topology::new();
    let solid = crate::primitives::make_box(&mut t, 1., 1., z).unwrap();
    let up = Vec3::new(0., 0., 1.);
    let top = solid_faces(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&id| t.face(id).unwrap().effective_plane_normal() == Some(up))
        .unwrap();
    let knots = vec![0., 0., 0., 1., 1., 1.];
    let mut net = [0., 0.5, 1.]
        .map(|x| [0., 0.5, 1.].map(|y| Point3::new(x, y, z)).to_vec())
        .to_vec();
    let mut weights = vec![vec![1.; 3]; 3];
    net[1][1] = Point3::new(0.5, 0.5, z + h);
    weights[1][1] = w;
    let cap = NurbsSurface::new(2, 2, knots.clone(), knots, net, weights).unwrap();
    let face = t.face_mut(top).unwrap();
    face.set_surface(FaceSurface::Nurbs(cap));
    face.set_reversed(false);
    // B=4u(1-u)v(1-v), D=1+(w-1)B. Height over the base is
    // hwB/D, so at the centre z_uu=z_vv=-2hw/D² and speeds are 1/D.
    let p = Point3::new(0.5, 0.5, z + h * w / (3. + w));
    let pair = nearest_boundary_curvatures(&t, &[p], solid).unwrap()[0].unwrap();
    let expected = 2. * h * w;
    for k in pair {
        assert!(
            (k - expected).abs() <= Tolerance::new().relative * expected,
            "{pair:?}"
        );
    }
}

/// A sharp NURBS rim whose nearest point is forced unresolved is read by the
/// direct band test: half the band off on either face is the crease, three
/// bands off each face keeps that face's normal.
#[test]
fn unresolved_rim_projection_is_settled_on_the_curve() {
    use super::super::{BAND_PREFILTER, BAND_SETTLES, BAND_UNBOUNDED, edge_box};
    let band = Tolerance::new().linear;
    let (t, s) = prism(false);
    let rim = solid_edges(&t, s)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            matches!(e.curve(), EdgeCurve::NurbsCurve(_))
                && t.vertex(e.start()).unwrap().point().z() == 0.
        })
        .unwrap();
    // On the rim; the cap's material lies towards the arc's centre (1, 1).
    let r = Point3::new(0.4, 0.2, 0.);
    let into_cap = Vec3::new(0.6, 0.8, 0.);
    let up_wall = Vec3::new(0., 0., 1.);
    let points = [
        r + into_cap * (0.5 * band),
        r + up_wall * (0.5 * band),
        r + into_cap * (3. * band),
        r + up_wall * (3. * band),
    ];
    // Three bands up the wall clears the rim's box grown by two bands.
    // Check the normal both with the box and with all four probes sent
    // through the direct test.
    let grown = edge_box(&t, rim).unwrap().unwrap().expanded(2. * band);
    assert_eq!(
        points.map(|p| grown.contains_point(p)),
        [true, true, true, false]
    );
    BAND_UNBOUNDED.with(|f| f.set((Some(rim), false)));
    let before = BAND_SETTLES.with(std::cell::Cell::get);
    let read = solid_boundary_normals(&t, &points, s);
    let settles = BAND_SETTLES.with(std::cell::Cell::get) - before;
    BAND_PREFILTER.with(|on| on.set(false));
    let before = BAND_SETTLES.with(std::cell::Cell::get);
    let unfiltered = solid_boundary_normals(&t, &points, s);
    let all = BAND_SETTLES.with(std::cell::Cell::get) - before;
    BAND_PREFILTER.with(|on| on.set(true));
    BAND_UNBOUNDED.with(|f| f.set((None, false)));
    let read = read.unwrap();
    assert_eq!((settles, all), (3, 4));
    assert_eq!(unfiltered.unwrap(), read);
    assert_eq!(read[..2], [None, None]);
    assert!(
        (read[2].unwrap() - Vec3::new(0., 0., -1.)).length() < 1e-12,
        "{read:?}"
    );
    assert!(
        (read[3].unwrap() - Vec3::new(-0.6, -0.8, 0.)).length() < 1e-12,
        "{read:?}"
    );
    // Read alike with the projection left to resolve.
    assert_eq!(solid_boundary_normals(&t, &points, s).unwrap(), read);
}
