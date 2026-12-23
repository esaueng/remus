#![allow(clippy::unwrap_used)]

use crate::measure::solid_area_with_ruled_walls;
use crate::sweep::sweep_spline_path;
use remus_math::curves::Circle3D;
use remus_math::nurbs::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::builder::make_circle_edge_with_ref;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::{PI, TAU};

const O: Point3 = Point3::new(0., 0., 0.);
const X: Vec3 = Vec3::new(1., 0., 0.);
const Y: Vec3 = Vec3::new(0., 1., 0.);
const Z: Vec3 = Vec3::new(0., 0., 1.);

fn sweep(t: &mut Topology, edges: Vec<OrientedEdge>, poles: &[Point3], twist: f64) -> SolidId {
    let wire = t.add_wire(Wire::new(edges, true).unwrap());
    let profile = t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: Z, d: 0. },
    ));
    let n = poles.len();
    let mut knots = vec![0.; n];
    knots.extend(vec![1.; n]);
    let path = NurbsCurve::new(n - 1, knots, poles.to_vec(), vec![1.; n]).unwrap();
    sweep_spline_path(t, profile, &path, twist, 1e-7).unwrap()
}

#[test]
fn eccentric_disc_twist_resolves_narrow_minima_inside_profile_spans() {
    // The normal component of the centre's rotational velocity is
    // offset * twist * sin(theta). Rotation about the centre is tangential.
    // Integrate in physical angle by the periodic trapezoid rule.
    let mut t = Topology::new();
    let twist = 16. * TAU;
    let edge = make_circle_edge_with_ref(&mut t, O + X * 1.5, Z, 0.5, X + Y, 1e-7).unwrap();
    let solid = sweep(
        &mut t,
        vec![OrientedEdge::new(edge, true)],
        &[O, O + Z * 10.],
        twist,
    );
    let n = 16384;
    let stretch = (0..n)
        .map(|i| {
            let theta = TAU * f64::from(i) / f64::from(n);
            10_f64.hypot(1.5 * twist * theta.sin())
        })
        .sum::<f64>()
        / f64::from(n);
    let expected = PI * (stretch + 0.5);
    let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
}

#[test]
fn bent_half_disc_includes_both_the_diameter_and_the_curved_wall() {
    // P(t)=(2t²,0,4t) bends towards X. On both the upper semicircle
    // and its diameter the signed bend correction integrates to zero
    // by reflection across Y. Each wall contributes length × perimeter.
    let mut t = Topology::new();
    let a = t.add_vertex(Vertex::new(O + X, 1e-7));
    let b = t.add_vertex(Vertex::new(O - X, 1e-7));
    let mut arc = Edge::new(
        a,
        b,
        EdgeCurve::Circle(Circle3D::with_axes(O, Z, 1., X, Y).unwrap()),
    );
    arc.set_trim(Some((0., PI)));
    let arc = t.add_edge(arc);
    let line = t.add_edge(Edge::new(b, a, EdgeCurve::Line));
    let solid = sweep(
        &mut t,
        vec![OrientedEdge::new(arc, true), OrientedEdge::new(line, true)],
        &[O, O + Z * 2., O + X * 2. + Z * 4.],
        0.,
    );
    let expected = PI + (PI + 2.) * 2. * (2_f64.sqrt() + 1_f64.asinh());
    let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
}

#[test]
fn whole_rims_do_not_qualify_a_shortened_seam_or_an_inner_trim() {
    use remus_topology::explorer::solid_faces;
    let mut t = Topology::new();
    let edge = make_circle_edge_with_ref(&mut t, O, Z, 0.25, X, 1e-7).unwrap();
    let solid = sweep(
        &mut t,
        vec![OrientedEdge::new(edge, true)],
        &[O, O + Z * 2., O + X * 2. + Z * 4.],
        -1.,
    );
    let faces = solid_faces(&t, solid).unwrap();
    let wall = faces[0];
    let outer = t.face(wall).unwrap().outer_wire();
    let seam = t.wire(outer).unwrap().edges()[1].edge();
    let expected = TAU * 0.25 * (2. * (2_f64.sqrt() + 1_f64.asinh()) + 0.25);
    let area = super::area(&t, &faces, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
    t.edge_mut(seam).unwrap().set_trim(Some((0., 0.75)));
    assert!(super::area(&t, &faces, 1e-4).is_none());
    t.edge_mut(seam).unwrap().set_trim(Some((0., 1.)));
    let hole = t.face(faces[1]).unwrap().outer_wire();
    t.set_face_boundary_wires(wall, outer, vec![hole]).unwrap();
    assert!(super::area(&t, &faces, 1e-4).is_none());
}

#[test]
fn square_twist_resolves_the_slow_point_on_each_side() {
    let mut t = Topology::new();
    let twist = 16. * TAU;
    let corners = [O - X - Y, O + X - Y, O + X + Y, O - X + Y];
    let w = remus_topology::builder::make_polygon_wire(&mut t, &corners, 1e-7).unwrap();
    let edges = t.wire(w).unwrap().edges().to_vec();
    let solid = sweep(&mut t, edges, &[O, O + Z * 10.], twist);
    // On each of four sides the Jacobian at abscissa x is
    // hypot(10, twist*x). Integrate from -1 to 1 and include both caps.
    let side = 10_f64.hypot(twist) + 100. / twist * (twist / 10.).asinh();
    let expected = 8. + 4. * side;
    let faces = remus_topology::explorer::solid_faces(&t, solid).unwrap();
    let wall = nurbs(&t, faces[0]);
    assert_eq!(wall.degree_u(), 1);
    assert!(super::profile_spans(wall));
    let mut weights = wall.weights().to_vec();
    weights[0].fill(0.5);
    let rational = remus_math::nurbs::NurbsSurface::new(
        wall.degree_u(),
        wall.degree_v(),
        wall.knots_u().to_vec(),
        wall.knots_v().to_vec(),
        wall.control_points().to_vec(),
        weights,
    )
    .unwrap();
    assert!(!super::profile_spans(&rational));
    let adaptive = super::area(&t, &faces, 1e-4).unwrap();
    assert_eq!(
        solid_area_with_ruled_walls(&t, solid, 1e-4)
            .unwrap()
            .to_bits(),
        adaptive.to_bits()
    );
    let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
    assert!(
        (area - expected).abs() < 1e-8 * expected,
        "{area} vs {expected}"
    );
}

// A radius-2 circle swept along a cubic, with its cap rims rounded or
// chamfered by 0.5. `ends` names the cap at the path's start (`true`) and
// at its end (`false`).
fn capped_pipe(t: &mut Topology, poles: &[Point3], ends: &[bool], chamfer: bool) -> SolidId {
    use remus_topology::explorer::solid_faces;
    let edge = make_circle_edge_with_ref(t, O, Z, 2., X, 1e-7).unwrap();
    let solid = sweep(t, vec![OrientedEdge::new(edge, true)], poles, 0.);
    let mut rims = Vec::new();
    for face in solid_faces(t, solid).unwrap() {
        let face = t.face(face).unwrap();
        if !matches!(face.surface(), FaceSurface::Plane { .. }) {
            continue;
        }
        let wire = t.wire(face.outer_wire()).unwrap();
        let start = t.edge(wire.edges()[0].edge()).unwrap().start();
        let at_start = (t.vertex(start).unwrap().point() - O).length() < 3.;
        if ends.contains(&at_start) {
            rims.extend(wire.edges().iter().map(OrientedEdge::edge));
        }
    }
    assert_eq!(rims.is_empty(), ends.is_empty());
    if ends.is_empty() {
        return solid;
    }
    if chamfer {
        crate::blend_ops::chamfer_v2(t, solid, &rims, 0.5, 0.5)
    } else {
        crate::blend_ops::fillet_cascade(t, solid, &rims, 0.5)
    }
    .unwrap()
    .solid
}

const BENT: [Point3; 4] = [
    Point3::new(0., 0., 0.),
    Point3::new(0., 0., 5.),
    Point3::new(2., 1., 10.),
    Point3::new(6., 2., 12.),
];
const STRAIGHT: [Point3; 4] = [
    Point3::new(0., 0., 0.),
    Point3::new(0., 0., 4.),
    Point3::new(0., 0., 8.),
    Point3::new(0., 0., 12.),
];

fn nurbs(t: &Topology, face: remus_topology::face::FaceId) -> &remus_math::nurbs::NurbsSurface {
    match t.face(face).unwrap().surface() {
        FaceSurface::Nurbs(s) => Some(s),
        _ => None,
    }
    .unwrap()
}

// The wall cut back by a cap blend and the band the blend left on it.
fn wall_and_band(
    t: &Topology,
    solid: SolidId,
) -> (remus_topology::face::FaceId, remus_topology::face::FaceId) {
    let faces = remus_topology::explorer::solid_faces(t, solid).unwrap();
    let pick = |septic: bool| {
        faces
            .iter()
            .copied()
            .find(|&f| {
                matches!(t.face(f).unwrap().surface(),
                    FaceSurface::Nurbs(s) if (s.degree_v() == 7) == septic)
            })
            .unwrap()
    };
    (pick(true), pick(false))
}

#[test]
fn cap_blends_on_a_straight_pipe_leave_closed_form_areas() {
    // Length 12, radius 2. A cut end loses 0.5 of wall and keeps a radius
    // 1.5 cap; the chamfer adds a frustum of slant 0.5√2 between radii 1.5
    // and 2, the round a quarter torus about a radius-1.5 circle.
    let frustum = PI * 3.5 * 0.5 * 2_f64.sqrt();
    let torus = TAU * 0.5 * (1.5 * PI / 2. + 0.5);
    for chamfer in [false, true] {
        for ends in [&[true][..], &[false], &[true, false]] {
            let mut t = Topology::new();
            let solid = capped_pipe(&mut t, &STRAIGHT, ends, chamfer);
            let cut = if ends.len() == 2 { 2. } else { 1. };
            let band = if chamfer { frustum } else { torus };
            let expected =
                TAU * 2. * (12. - 0.5 * cut) + cut * (PI * 1.5 * 1.5 + band) + (2. - cut) * PI * 4.;
            let faces = remus_topology::explorer::solid_faces(&t, solid).unwrap();
            let native = super::area(&t, &faces, 1e-4).unwrap();
            let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
            assert_eq!(area.to_bits(), native.to_bits());
            assert!(
                (area - expected).abs() < 1e-9 * expected,
                "chamfer {chamfer}, ends {ends:?}: {area} vs {expected} ({:e})",
                area - expected
            );
        }
    }
}

#[test]
fn cap_blends_on_a_bent_pipe_add_up_and_match_the_trimmed_rule() {
    use remus_check::properties::face_integrator::integrate_face_area;
    let mut base = Topology::new();
    let solid = capped_pipe(&mut base, &BENT, &[], false);
    let uncut = solid_area_with_ruled_walls(&base, solid, 1e-4).unwrap();
    for chamfer in [false, true] {
        let mut areas = Vec::new();
        for ends in [&[true][..], &[false], &[true, false]] {
            let mut t = Topology::new();
            let solid = capped_pipe(&mut t, &BENT, ends, chamfer);
            let faces = remus_topology::explorer::solid_faces(&t, solid).unwrap();
            let native = super::area(&t, &faces, 1e-4).unwrap();
            let area = solid_area_with_ruled_walls(&t, solid, 1e-4).unwrap();
            assert_eq!(area.to_bits(), native.to_bits());
            // The order-20 trimmed rule reads the same faces another way.
            let rule = faces
                .iter()
                .map(|&f| integrate_face_area(&t, f, 20).unwrap().abs())
                .sum::<f64>();
            assert!(
                (area - rule).abs() < 1e-5,
                "chamfer {chamfer}, ends {ends:?}: {area} vs {rule} ({:e})",
                area - rule
            );
            areas.push(area);
        }
        // Each end's blend changes only its own end: the change from both is
        // the sum of the changes from each.
        let gap = areas[2] + uncut - areas[0] - areas[1];
        assert!(gap.abs() < 1e-7, "chamfer {chamfer}: {gap:e}");
    }
}

#[test]
fn a_contact_is_read_only_within_its_edge_tolerance_of_the_wall() {
    use remus_math::nurbs::NurbsCurve;
    let mut t = Topology::new();
    let solid = capped_pipe(&mut t, &STRAIGHT, &[true], true);
    let (wall, band) = wall_and_band(&t, solid);
    let carrier = nurbs(&t, wall).clone();
    let exact = super::trimmed_wall_area(&t, wall, &carrier).unwrap();
    let edges = |f| {
        let wire = t.wire(t.face(f).unwrap().outer_wire()).unwrap();
        wire.edges()
            .iter()
            .map(OrientedEdge::edge)
            .collect::<Vec<_>>()
    };
    let contacts: Vec<_> = edges(band)
        .into_iter()
        .filter(|e| edges(wall).contains(e))
        .collect();
    assert!(!contacts.is_empty());
    let originals: Vec<_> = contacts
        .iter()
        .map(|&e| t.edge(e).unwrap().clone())
        .collect();
    // Vertex closure alone cannot establish that the trimmed contact
    // reaches both rails. Keep the vertices fixed and shorten each end.
    let id = contacts[0];
    let (a, b) = originals[0].strict_domain().unwrap();
    let delta = 5e-4 * (b - a);
    for short in [(a + delta, b), (a, b - delta)] {
        t.edge_mut(id).unwrap().set_trim(Some(short));
        assert!(super::trimmed_wall_area(&t, wall, &carrier).is_none());
    }
    t.edge_mut(id).unwrap().set_trim(originals[0].trim());

    // Move every contact off the wall along its normal (radially, about the
    // straight axis) by a multiple of its tolerance.
    for (multiple, accepted) in [(0.5, true), (2., false)] {
        for (&id, edge) in contacts.iter().zip(&originals) {
            let c = match edge.curve() {
                EdgeCurve::NurbsCurve(c) => Some(c),
                _ => None,
            }
            .unwrap();
            let offset = multiple * edge.tolerance().unwrap_or(1e-7);
            let scale = 1. + offset / 2.;
            let poles = c
                .control_points()
                .iter()
                .map(|p| Point3::new(p.x() * scale, p.y() * scale, p.z()))
                .collect();
            let moved =
                NurbsCurve::new(c.degree(), c.knots().to_vec(), poles, c.weights().to_vec())
                    .unwrap();
            let target = t.edge_mut(id).unwrap();
            target.set_curve(EdgeCurve::NurbsCurve(moved));
            target.set_trim(edge.trim());
        }
        let area = super::trimmed_wall_area(&t, wall, &carrier);
        assert_eq!(area.is_some(), accepted, "{multiple} tolerances off");
        if let Some(area) = area {
            // The offset contact runs faster round the axis by its offset
            // over the radius, which scales the strip by as much.
            assert!((area - exact).abs() < 1e-8 * exact, "{area} vs {exact}");
        }
    }
}

#[test]
fn profile_spans_and_whole_bands_read_their_nets() {
    use remus_geometry::convert::cylinder_to_nurbs;
    use remus_math::nurbs::NurbsSurface;
    use remus_math::surfaces::CylindricalSurface;
    let mut t = Topology::new();
    let solid = capped_pipe(&mut t, &BENT, &[], false);
    let faces = remus_topology::explorer::solid_faces(&t, solid).unwrap();
    let s = nurbs(&t, faces[0]);
    assert!(super::profile_spans(s));
    let reweighted = |row: usize, w: f64| {
        let mut weights = s.weights().to_vec();
        weights[row].iter_mut().for_each(|x| *x = w);
        NurbsSurface::new(
            s.degree_u(),
            s.degree_v(),
            s.knots_u().to_vec(),
            s.knots_v().to_vec(),
            s.control_points().to_vec(),
            weights,
        )
        .unwrap()
    };
    // An end weight off one is no longer the rational arc `wall_area` reads.
    assert!(!super::profile_spans(&reweighted(0, 1.5)));
    assert!(!super::profile_spans(&reweighted(2, 0.5)));
    assert!(super::profile_spans(&reweighted(1, 0.5)));
    let cylinder = CylindricalSurface::new(O + X, Z, 2.).unwrap();
    let band = cylinder_to_nurbs(&cylinder, (-1., 2.)).unwrap();
    let expected = TAU * 2. * 3.;
    let area = super::band_area(&band).unwrap();
    assert!(
        (area - expected).abs() < 1e-12 * expected,
        "{area} vs {expected}"
    );
}

#[test]
fn split_contact_must_join_in_both_wire_directions() {
    let mut t = Topology::new();
    let solid = capped_pipe(&mut t, &STRAIGHT, &[false], true);
    let (wall, band) = wall_and_band(&t, solid);
    let carrier = nurbs(&t, wall).clone();
    let area = super::trimmed_wall_area(&t, wall, &carrier).unwrap();
    let outer = t.face(wall).unwrap().outer_wire();
    let mut uses = t.wire(outer).unwrap().edges().to_vec();
    let adjacent = t.wire(t.face(band).unwrap().outer_wire()).unwrap();
    let k = uses
        .iter()
        .position(|oe| adjacent.edges().iter().any(|u| u.edge() == oe.edge()))
        .unwrap();
    let edge = t.edge(uses[k].edge()).unwrap();
    let (a, b) = edge.strict_domain().unwrap();
    let middle = a.midpoint(b);
    let joint = match edge.curve() {
        EdgeCurve::NurbsCurve(c) => Some(c.evaluate(middle)),
        _ => None,
    }
    .unwrap();
    let (mut left, mut right) = (edge.clone(), edge.clone());
    let v = t.add_vertex(Vertex::new(joint, 1e-7));
    left.set_end(v);
    left.set_trim(Some((a, middle)));
    right.set_start(v);
    right.set_trim(Some((middle, b)));
    let l = t.add_edge(left);
    let r = t.add_edge(right);
    let forward = uses[k].is_forward();
    let pair = if forward { [l, r] } else { [r, l] };
    uses.splice(k..=k, pair.map(|id| OrientedEdge::new(id, forward)));
    for _ in 0..2 {
        let wire = t.add_wire(Wire::new(uses.clone(), true).unwrap());
        let surface = t.face(wall).unwrap().surface().clone();
        let wall = t.add_face(Face::new(wire, vec![], surface));
        let split = super::trimmed_wall_area(&t, wall, &carrier).unwrap();
        assert!((area - split).abs() < 1e-10 * area);
        // Each contact still reaches its outer rail. Only the interior joint has a gap.
        t.edge_mut(l)
            .unwrap()
            .set_trim(Some((a, middle - 5e-4 * (b - a))));
        assert!(super::trimmed_wall_area(&t, wall, &carrier).is_none());
        t.edge_mut(l).unwrap().set_trim(Some((a, middle)));
        uses.reverse();
        for oe in &mut uses {
            *oe = OrientedEdge::new(oe.edge(), !oe.is_forward());
        }
    }
}
