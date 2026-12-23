//! Shared interiors of straight spline prisms, judged by an independent
//! oracle: the uniform periodic cubic B-spline sampled in closed form, and
//! each witness read back in its body's own frame.
#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::unreadable_literal)]

use super::super::{Body, material_distance};
use super::shared_interior;
use crate::extrude::extrude_preserving_curves;
use crate::transform::transform_solid;
use remus_math::mat::Mat4;
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

/// A closed uniform cubic B-spline profile (its last three poles repeat the
/// first three) extruded along the frame's `z`. Frame rows: origin, x, y, z.
#[derive(Clone, Copy)]
struct Spec {
    ctrl: &'static [[f64; 2]],
    height: f64,
    frame: [[f64; 3]; 4],
}

/// Three spline-prism pairs of the focused qualification run (one coaxial,
/// two crossing). Every pair overlaps; `distance a b` was refused.
const EVIDENCE: &[(&str, Spec, Spec)] = &[
    (
        "spline-prisms-b496d114e2d8a70f",
        Spec {
            ctrl: &[
                [2.8018606634132044, 0.0],
                [2.5679439377342153, 1.4826031237147164],
                [1.3797557534071818, 2.3898070669367133],
                [1.7075139842222685e-16, 2.7885819575262127],
                [-1.4780206476942437, 2.5600068564422913],
                [-1.682133032855744, 0.9711799593320253],
                [-2.7901858576617413, 3.416992179611664e-16],
                [-2.179280367485408, -1.258208106807366],
                [-1.1510099528952042, -1.9936077184319516],
                [-4.884311554764415e-16, -2.658895369214516],
                [1.2701435258423606, -2.1999531196636415],
                [2.157623321111984, -1.24570440525382],
                [2.8018606634132044, 0.0],
                [2.5679439377342153, 1.4826031237147164],
                [1.3797557534071818, 2.3898070669367133],
            ],
            height: 5.913208355872665,
            frame: [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
        },
        Spec {
            ctrl: &[
                [2.787863030624791, 0.2797193229968888],
                [2.407101578874299, 1.7315629006118713],
                [1.1342801170874393, 2.515613716813649],
                [-0.2783936644195419, 2.7746506629577325],
                [-1.726210931940638, 2.399661634166511],
                [-1.7706855877622671, 0.7983950168454287],
                [-2.7762465502732736, -0.2785537872500318],
                [-2.0427818288012913, -1.469487311977332],
                [-0.946231027422643, -2.0985572399622465],
                [0.26544660921511426, -2.645611967406898],
                [1.4834269351129363, -2.062159749665019],
                [2.271207118515926, -1.0240781639492509],
                [2.787863030624791, 0.2797193229968888],
                [2.407101578874299, 1.7315629006118713],
                [1.1342801170874393, 2.515613716813649],
            ],
            height: 5.913208355872665,
            frame: [
                [0.0, 0.0, 1.7517498488835792],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
        },
    ),
    (
        "spline-prisms-31499de1c27d122b",
        Spec {
            ctrl: &[
                [3.212264171053214, 0.0],
                [2.1477479844614042, 2.147747984461404],
                [1.862118061102823e-16, 3.0410695759778283],
                [-1.5286993542699734, 1.5286993542699738],
                [-2.6376018183746917, 3.2301306242978047e-16],
                [-1.5358285383257335, -1.535828538325733],
                [-3.784223290315617e-16, -2.0600352106693625],
                [2.1288772665748943, -2.1288772665748956],
                [3.212264171053214, 0.0],
                [2.1477479844614042, 2.147747984461404],
                [1.862118061102823e-16, 3.0410695759778283],
            ],
            height: 5.6996795336410555,
            frame: [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
        },
        Spec {
            ctrl: &[
                [2.4985124173347306, 0.0],
                [1.5681524313191095, 1.568152431319109],
                [1.5770502279224865e-16, 2.5755184744213437],
                [-1.7393248369786505, 1.739324836978651],
                [-1.9865764475402614, 2.432854487741701e-16],
                [-1.761849626929876, -1.7618496269298753],
                [-3.66560834175665e-16, -1.9954642401432474],
                [1.7971574651815714, -1.7971574651815723],
                [2.4985124173347306, 0.0],
                [1.5681524313191095, 1.568152431319109],
                [1.5770502279224865e-16, 2.5755184744213437],
            ],
            height: 10.460954404771936,
            frame: [
                [5.063583903390292, -1.0436067038650156, 2.0568108482721086],
                [
                    0.1971213351261402,
                    0.9798929019943957,
                    -0.030871991498598133,
                ],
                [-0.15472806673974457, 0.0, -0.9879570969242446],
                [-0.9680921467510565, 0.1995241855540365, 0.15161693433759083],
            ],
        },
    ),
    (
        "spline-prisms-e67cf3971d9561b8",
        Spec {
            ctrl: &[
                [3.3698089300161396, 0.0],
                [2.107183306664986, 1.2165828493349151],
                [1.5283966914351408, 2.647260723685835],
                [1.3538409092862726e-16, 2.210989993570178],
                [-1.1402631371496081, 1.9749936875410012],
                [-2.2123430027370277, 1.2772968281700077],
                [-2.5737226525384327, 3.151901208324227e-16],
                [-2.912177896689284, -1.6813466925816352],
                [-1.5776204970577328, -2.732518855966057],
                [-6.009332669813831e-16, -3.2713283394568746],
                [1.1749422613422882, -2.0350596926047126],
                [2.49725415053431, -1.441790356045896],
                [3.3698089300161396, 0.0],
                [2.107183306664986, 1.2165828493349151],
                [1.5283966914351408, 2.647260723685835],
            ],
            height: 10.625202478584727,
            frame: [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
        },
        Spec {
            ctrl: &[
                [2.907825564897109, 0.0],
                [2.5433069411634595, 1.4683789471125668],
                [1.5210865556489095, 2.6345991970938547],
                [1.3740462594157477e-16, 2.243987834488135],
                [-1.3345817715467483, 2.3115634351742496],
                [-2.1161949840557486, 1.2217857437023218],
                [-3.0837831405108633, 3.776545152291201e-16],
                [-2.514896525930896, -1.4519761862302563],
                [-1.5046711227437917, -2.6061668332739507],
                [-3.525190178064313e-16, -1.9190241521167233],
                [1.4747603288085394, -2.554359818483373],
                [2.429703025668011, -1.4027896959202764],
                [2.907825564897109, 0.0],
                [2.5433069411634595, 1.4683789471125668],
                [1.5210865556489095, 2.6345991970938547],
            ],
            height: 10.938328391978654,
            frame: [
                [2.109163163020201, 3.815140064962126, 8.615311344519734],
                [0.9226466817365785, -0.291570321883395, -0.25240809827993704],
                [
                    -2.7755575615628914e-17,
                    -0.6545066584197523,
                    0.7560562373819886,
                ],
                [
                    -0.38564634145870086,
                    -0.6975727786267346,
                    -0.6038783965654806,
                ],
            ],
        },
    ),
];

fn placement(frame: [[f64; 3]; 4]) -> Mat4 {
    let [o, x, y, z] = frame;
    Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// Build the prism as the qualification harness does, then place it by
/// `motion * frame`. Returns the solid and its total placement.
fn prism(t: &mut Topology, spec: Spec, motion: Mat4) -> (SolidId, Mat4) {
    let n = spec.ctrl.len();
    let curve = NurbsCurve::new(
        3,
        (0..n + 4).map(|i| i as f64).collect(),
        spec.ctrl
            .iter()
            .map(|&[x, y]| Point3::new(x, y, 0.0))
            .collect(),
        vec![1.0; n],
    )
    .unwrap();
    let spans = curve_to_bezier_segments(&curve).unwrap();
    let vertices: Vec<_> = spans
        .iter()
        .map(|s| t.add_vertex(Vertex::new(s.control_points()[0], 1e-9)))
        .collect();
    let edges = spans
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let mut edge = Edge::new(
                vertices[i],
                vertices[(i + 1) % vertices.len()],
                EdgeCurve::NurbsCurve(s.clone()),
            );
            edge.set_trim(Some(s.domain()));
            OrientedEdge::new(t.add_edge(edge), true)
        })
        .collect();
    let wire = t.add_wire(Wire::new(edges, true).unwrap());
    let z = Vec3::new(0.0, 0.0, 1.0);
    let face = t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: z, d: 0.0 },
    ));
    let solid = extrude_preserving_curves(t, face, z, spec.height).unwrap();
    let total = motion * placement(spec.frame);
    transform_solid(t, solid, &total).unwrap();
    (solid, total)
}

/// Dense closed-form samples of the profile: the uniform cubic B-spline
/// basis on every span, independent of the kernel's evaluator.
fn outline(ctrl: &[[f64; 2]]) -> Vec<[f64; 2]> {
    const SAMPLES: usize = 512;
    let mut ring = Vec::new();
    for i in 0..ctrl.len() - 3 {
        for k in 0..SAMPLES {
            let s = k as f64 / SAMPLES as f64;
            let b = [
                (1.0 - s).powi(3),
                3.0 * s.powi(3) - 6.0 * s * s + 4.0,
                -3.0 * s.powi(3) + 3.0 * s * s + 3.0 * s + 1.0,
                s.powi(3),
            ];
            let mut p = [0.0; 2];
            for (j, w) in b.iter().enumerate() {
                p[0] += w * ctrl[i + j][0] / 6.0;
                p[1] += w * ctrl[i + j][1] / 6.0;
            }
            ring.push(p);
        }
    }
    ring
}

/// Signed clearance of a profile point: positive inside by at least that
/// much, negative outside. Sampling error is far below the slack used.
fn clearance(ring: &[[f64; 2]], q: [f64; 2]) -> f64 {
    let mut inside = false;
    let mut nearest = f64::INFINITY;
    for (i, &a) in ring.iter().enumerate() {
        let b = ring[(i + 1) % ring.len()];
        if (a[1] > q[1]) != (b[1] > q[1]) {
            let x = a[0] + (q[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > q[0] {
                inside = !inside;
            }
        }
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let s = (((q[0] - a[0]) * dx + (q[1] - a[1]) * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
        nearest = nearest.min((a[0] + s * dx - q[0]).hypot(a[1] + s * dy - q[1]));
    }
    if inside { nearest } else { -nearest }
}

/// The oracle: is `p` inside the placed prism by a clear margin?
fn strictly_inside(spec: Spec, total: Mat4, p: Point3) -> bool {
    let local = total.inverse().unwrap().mul_point(p);
    let margin = 1e-6;
    local.z() > margin
        && local.z() < spec.height - margin
        && clearance(&outline(spec.ctrl), [local.x(), local.y()]) > margin
}

#[track_caller]
fn assert_overlap(
    t: &Topology,
    (a, sa, ma): (SolidId, Spec, Mat4),
    (b, sb, mb): (SolidId, Spec, Mat4),
) {
    for (first, second) in [(a, b), (b, a)] {
        let result = material_distance(t, first, second).unwrap();
        assert_eq!(result.distance, 0.0);
        assert_eq!(result.point_a, result.point_b);
        let p = result.point_a;
        assert!(strictly_inside(sa, ma, p), "{p:?} outside a");
        assert!(strictly_inside(sb, mb, p), "{p:?} outside b");
    }
}

/// No common interior point is claimed: the helper finds none, and the
/// public route keeps its previous refusal.
#[track_caller]
fn assert_unclaimed(t: &Topology, a: SolidId, b: SolidId) {
    for (first, second) in [(a, b), (b, a)] {
        let x = Body::prepare(t, first).unwrap();
        let y = Body::prepare(t, second).unwrap();
        assert_eq!(shared_interior(t, (first, &x), (second, &y)).unwrap(), None);
        let result = material_distance(t, first, second);
        assert!(
            result.as_ref().is_err() || result.as_ref().unwrap().distance > 0.0,
            "{result:?}"
        );
    }
}

fn identity() -> Mat4 {
    Mat4::identity()
}

fn tumble(far: f64) -> Mat4 {
    Mat4::translation(far, -0.5 * far, 0.25 * far)
        * Mat4::rotation_z(0.41)
        * Mat4::rotation_x(-1.13)
        * Mat4::rotation_y(0.29)
}

#[test]
fn evidence_pairs_share_a_proven_interior_point() {
    for &(id, a, b) in EVIDENCE {
        for motion in [identity(), tumble(0.0), tumble(1e3), tumble(1e5)] {
            let mut t = Topology::new();
            let (sa, ma) = prism(&mut t, a, motion);
            let (sb, mb) = prism(&mut t, b, motion);
            let _ = id;
            assert_overlap(&t, (sa, a, ma), (sb, b, mb));
        }
    }
}

fn circle(r: f64, x: f64, y: f64) -> &'static [[f64; 2]] {
    // Eight poles on a circle, repeated three: a near-round closed spline.
    let mut ctrl = Vec::new();
    for k in 0..11 {
        let a = std::f64::consts::TAU * f64::from(k % 8) / 8.0;
        ctrl.push([x + r * a.cos(), y + r * a.sin()]);
    }
    Box::leak(ctrl.into_boxed_slice())
}

fn reversed(ctrl: &'static [[f64; 2]]) -> &'static [[f64; 2]] {
    // The same closed curve traversed the other way.
    let n = ctrl.len() - 3;
    let mut poles: Vec<_> = ctrl[..n].iter().rev().copied().collect();
    poles.extend_from_within(..3);
    Box::leak(poles.into_boxed_slice())
}

/// A thick C: the ring between radii 2 and 3 open over ±40° about `+x`.
fn crescent() -> &'static [[f64; 2]] {
    let mut poles = Vec::new();
    for k in 0..=10 {
        let a = (40.0 + 28.0 * f64::from(k)).to_radians();
        poles.push([3.0 * a.cos(), 3.0 * a.sin()]);
    }
    for k in (0..=10).rev() {
        let a = (40.0 + 28.0 * f64::from(k)).to_radians();
        poles.push([2.0 * a.cos(), 2.0 * a.sin()]);
    }
    poles.extend_from_within(..3);
    Box::leak(poles.into_boxed_slice())
}

fn at(ctrl: &'static [[f64; 2]], height: f64, z: f64) -> Spec {
    Spec {
        ctrl,
        height,
        frame: [
            [0.0, 0.0, z],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
    }
}

#[test]
fn either_winding_and_crossed_axes_overlap() {
    // Lying along +x through the crescent's left wall, off its centre.
    let lying = Spec {
        ctrl: circle(0.8, 0.0, 0.0),
        height: 10.0,
        frame: [
            [-5.0, 0.3, 2.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ],
    };
    for motion in [identity(), tumble(1e4)] {
        for a in [at(crescent(), 4.0, 0.0), at(reversed(crescent()), 4.0, 0.0)] {
            let mut t = Topology::new();
            let (sa, ma) = prism(&mut t, a, motion);
            let (sb, mb) = prism(&mut t, lying, motion);
            assert_overlap(&t, (sa, a, ma), (sb, lying, mb));
            // A rod standing in the ring's wall, CW profile.
            let post = at(reversed(circle(0.3, -2.5, 0.0)), 6.0, -1.0);
            let (sc, mc) = prism(&mut t, post, motion);
            assert_overlap(&t, (sa, a, ma), (sc, post, mc));
        }
    }
}

#[test]
fn notch_and_hollow_of_a_crescent_hold_no_material() {
    // The posts' axes and every axis station of the crescent lie in air,
    // and the control boxes overlap: candidates must be refuted, not trusted.
    for motion in [identity(), tumble(1e3)] {
        for post in [
            at(circle(0.3, 2.55, 0.0), 6.0, -1.0),
            at(circle(0.9, 0.0, 0.0), 6.0, -1.0),
            at(circle(0.9, 0.0, 0.0), 2.0, 1.0),
        ] {
            let mut t = Topology::new();
            let (a, _) = prism(&mut t, at(crescent(), 4.0, 0.0), motion);
            let (b, _) = prism(&mut t, post, motion);
            assert_unclaimed(&t, a, b);
        }
    }
}

#[test]
fn stacked_and_side_by_side_controls_are_not_overlap() {
    let round = circle(2.0, 0.0, 0.0);
    for motion in [identity(), tumble(1e4)] {
        // Stacked with a gap, a tiny gap, and sharing the cap plane.
        for z in [5.5, 5.0 + 1e-6, 5.0] {
            let mut t = Topology::new();
            let (a, ma) = prism(&mut t, at(round, 5.0, 0.0), motion);
            let (b, _) = prism(&mut t, at(round, 3.0, z), motion);
            if z > 5.0 {
                assert_unclaimed(&t, a, b);
                // The rims are nearest all the way round.
                let hit = material_distance(&t, a, b).unwrap();
                assert!((hit.distance - (z - 5.0)).abs() < 5e-8, "{hit:?}");
                continue;
            }
            // Contact is no shared interior; a point common to both caps
            // reads zero, or the pair stays refused.
            for (first, second) in [(a, b), (b, a)] {
                let x = Body::prepare(&t, first).unwrap();
                let y = Body::prepare(&t, second).unwrap();
                assert_eq!(
                    shared_interior(&t, (first, &x), (second, &y)).unwrap(),
                    None
                );
                if let Ok(hit) = material_distance(&t, first, second) {
                    let p = ma.inverse().unwrap().mul_point(hit.point_a);
                    assert!(hit.distance < 5e-8, "{hit:?}");
                    assert!((p.z() - 5.0).abs() < 5e-8, "{p:?}");
                    assert!(clearance(&outline(round), [p.x(), p.y()]) > -1e-4, "{p:?}");
                }
            }
        }
        // Side by side: 4.4 apart, near-round radius below 2.
        let mut t = Topology::new();
        let (a, _) = prism(&mut t, at(round, 5.0, 0.0), motion);
        let (b, _) = prism(&mut t, at(circle(2.0, 4.4, 0.0), 5.0, 1.0), motion);
        assert_unclaimed(&t, a, b);
    }
    // Just past the shared cap plane the pair overlaps by 1e-3.
    let mut t = Topology::new();
    let (a, ma) = prism(&mut t, at(round, 5.0, 0.0), identity());
    let b = at(round, 3.0, 5.0 - 1e-3);
    let (sb, mb) = prism(&mut t, b, identity());
    assert_overlap(&t, (a, at(round, 5.0, 0.0), ma), (sb, b, mb));
}

#[test]
fn material_around_a_cavity_is_not_the_cavity() {
    // A prism with a sealed prism cavity, and a rod wholly in the cavity.
    // The cavity is refused here: no shared point is claimed.
    let mut t = Topology::new();
    let (outer, _) = prism(&mut t, at(circle(3.0, 0.0, 0.0), 6.0, 0.0), identity());
    let (void, _) = prism(&mut t, at(circle(2.0, 0.0, 0.0), 4.0, 1.0), identity());
    let shell = t.solid(void).unwrap().outer_shell();
    t.solid_mut(outer).unwrap().add_inner_shell(shell);
    let (rod, _) = prism(&mut t, at(circle(0.5, 0.0, 0.0), 2.0, 2.0), identity());
    assert_unclaimed(&t, outer, rod);
}

#[test]
fn other_families_keep_their_route() {
    // A box against a prism is not a prism pair: the general search finds
    // their overlap.
    let mut t = Topology::new();
    let (a, _) = prism(&mut t, at(circle(2.0, 0.0, 0.0), 5.0, 0.0), identity());
    let b = crate::primitives::make_box(&mut t, 1.0, 1.0, 1.0).unwrap();
    for (x, y) in [(a, b), (b, a)] {
        let px = Body::prepare(&t, x).unwrap();
        let py = Body::prepare(&t, y).unwrap();
        assert_eq!(shared_interior(&t, (x, &px), (y, &py)).unwrap(), None);
        let hit = material_distance(&t, x, y).unwrap();
        assert_eq!(hit.distance, 0.0);
        let p = hit.point_a;
        assert!(
            [p.x(), p.y(), p.z()]
                .iter()
                .all(|c| (-1e-9..=1.0 + 1e-9).contains(c))
        );
        assert!(clearance(&outline(circle(2.0, 0.0, 0.0)), [p.x(), p.y()]) > -1e-4);
    }
}

/// A unit-half-width square twisted 45° over height 4 about `z`: planar
/// caps, freeform walls that are not ruled along the cap normal.
fn twisted(t: &mut Topology, motion: Mat4) -> SolidId {
    let corners =
        [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)].map(|(x, y)| Point3::new(x, y, 0.0));
    let wire = remus_topology::builder::make_polygon_wire(t, &corners, 1e-7).unwrap();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let face = t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: z, d: 0.0 },
    ));
    let rate = std::f64::consts::FRAC_PI_4 / 4.0;
    let solid = crate::extrude::twist::twisted_extrude_impl(
        t,
        face,
        Point3::new(0.0, 0.0, 0.0),
        z,
        4.0,
        rate,
        1e-7,
        256,
    )
    .unwrap()
    .solid;
    transform_solid(t, solid, &motion).unwrap();
    solid
}

#[test]
fn twisted_walls_are_crossed_before_the_cap() {
    // Each post stands outside the twisted body, over one cap and beside
    // the other: from (0.95, 0.95) high up the ray along -z enters through a
    // wall near the bottom, and from (0, 1.3) low down the ray along +z
    // enters through a wall near the top. Either way the cap alone counts
    // one crossing: only the wall hulls keep the post out, whichever cap's
    // normal the ray takes.
    for motion in [identity(), tumble(1e3)] {
        let mut t = Topology::new();
        let a = twisted(&mut t, motion);
        for post in [
            at(circle(0.03, 0.95, 0.95), 1.0, 2.5),
            at(circle(0.05, 0.0, 1.3), 0.6, 0.2),
        ] {
            let (b, _) = prism(&mut t, post, motion);
            assert_unclaimed(&t, a, b);
        }

        // A rod through the middle shares material with it.
        let rod = at(circle(0.3, 0.0, 0.0), 6.0, -1.0);
        let (c, mc) = prism(&mut t, rod, motion);
        for (first, second) in [(a, c), (c, a)] {
            let result = material_distance(&t, first, second).unwrap();
            assert_eq!(result.distance, 0.0);
            let local = motion.inverse().unwrap().mul_point(result.point_a);
            // Inside the inscribed cylinder of every section.
            assert!(local.x().hypot(local.y()) < 1.0 - 1e-6, "{local:?}");
            assert!(local.z() > 1e-6 && local.z() < 4.0 - 1e-6, "{local:?}");
            assert!(strictly_inside(rod, mc, result.point_a));
        }
    }
}

#[test]
fn loop_edge_hull_keeps_poles_of_skipped_spans() {
    // An interior triple knot leaves empty spans between two cubic spans,
    // whose pole ranges 0..=3 and 3..=6 are more than one pole apart. The loop
    // edge's hull must keep every pole between them, the bump at (0.6, 9)
    // included.
    let mut t = Topology::new();
    let curve = NurbsCurve::new(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.],
        [
            (0., 0.),
            (0.2, 1.),
            (0.4, 1.),
            (0.5, 1.),
            (0.6, 9.),
            (0.8, 1.),
            (1., 0.),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec(),
        vec![1.0; 7],
    )
    .unwrap();
    let a = t.add_vertex(Vertex::new(Point3::new(0., 0., 0.), 1e-9));
    let b = t.add_vertex(Vertex::new(Point3::new(1., 0., 0.), 1e-9));
    let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((0., 2.)));
    let group = super::edge_group(&t, &edge).unwrap().unwrap();
    assert!(group.contains(&Point3::new(0.6, 9.0, 0.0)), "{group:?}");
    assert_eq!(group.len(), 9);
    let (points, spans) = super::edge_spans(&t, &edge).unwrap().unwrap();
    assert_eq!(points.len(), 7);
    assert_eq!(spans, vec![0..=3, 3..=6]);
    // A trim on the second span alone keeps only its poles.
    edge.set_trim(Some((1.25, 2.)));
    assert_eq!(
        super::edge_spans(&t, &edge).unwrap().unwrap().1,
        vec![3..=6]
    );
    // Without an authoritative trim the span range is unknown.
    edge.set_trim(None);
    assert!(super::edge_spans(&t, &edge).unwrap().is_none());
}

#[test]
fn cap_equation_scale_does_not_move_the_crossing() {
    let mut t = Topology::new();
    let a = at(circle(2., 0., 0.), 3., 2.);
    let b = at(circle(1., 0., 0.), 2., 4.);
    let (sa, ma) = prism(&mut t, a, identity());
    let (sb, mb) = prism(&mut t, b, identity());
    for (solid, scale) in [(sa, 2.), (sb, 0.5)] {
        let shell = t.solid(solid).unwrap().outer_shell();
        let mut count = 0;
        for id in t.shell(shell).unwrap().faces().to_vec() {
            let f = t.face_mut(id).unwrap();
            if let FaceSurface::Plane { normal, d } = f.surface().clone() {
                f.set_surface(FaceSurface::Plane {
                    normal: normal * scale,
                    d: d * scale,
                });
                count += 1;
            }
        }
        assert_eq!(count, 2);
    }
    assert_overlap(&t, (sa, a, ma), (sb, b, mb));
}

#[test]
fn rational_quarter_wall_and_rim_require_positive_weights() {
    use remus_math::nurbs::NurbsSurface;
    let mut t = Topology::new();
    let knots = vec![0., 0., 0., 1., 1., 1.];
    let poles = vec![
        Point3::new(1., 0., 0.),
        Point3::new(1., 1., 0.),
        Point3::new(0., 1., 0.),
    ];
    let weights = vec![1., std::f64::consts::FRAC_1_SQRT_2, 1.];
    let a = t.add_vertex(Vertex::new(poles[0], 1e-9));
    let b = t.add_vertex(Vertex::new(poles[2], 1e-9));
    let net = poles
        .iter()
        .map(|&p| vec![p, p + Vec3::new(0., 0., 1.)])
        .collect();
    let wall = NurbsSurface::new(
        2,
        1,
        knots.clone(),
        vec![0., 0., 1., 1.],
        net,
        weights.iter().map(|&w| vec![w, w]).collect(),
    )
    .unwrap();
    let curve = NurbsCurve::new(2, knots, poles, weights).unwrap();
    let qualifies = |curve| {
        let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0., 1.)));
        super::edge_spans(&t, &edge).unwrap().is_some()
    };
    assert!(qualifies(curve.clone()));
    assert!(super::surface_groups(&wall).is_some());
    // Constructors reject these values. Exercise the proof's own guards
    // using the derived serialization of the same quarter cylinder.
    for bad in [0., -0.5] {
        let mut rim = serde_json::to_value(&curve).unwrap();
        rim["weights"][1] = serde_json::json!(bad);
        assert!(!qualifies(serde_json::from_value(rim).unwrap()));
        let mut net = serde_json::to_value(&wall).unwrap();
        net["weights"][1][0] = serde_json::json!(bad);
        let invalid: NurbsSurface = serde_json::from_value(net).unwrap();
        assert!(super::surface_groups(&invalid).is_none());
    }
}
