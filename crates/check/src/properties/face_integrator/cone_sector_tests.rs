//! Pointed cone sectors whose rim is more than one arc, or that a hole
//! pierces, against the independent quadrature of [`cone_nappe_tests`].
//!
//! The apex has no longitude. A sector's chart holds it as the segment from
//! one of its rulings to the other; read at the one angle the apex projects
//! to, the chart is bent towards it, and a sector of two thirds of a turn cut
//! into three arcs read the area of the whole cone (188.50 for 125.66).
//!
//! [`cone_nappe_tests`]: super::cone_nappe_tests

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::cone_nappe_tests::{Band, assert_close, carriers, terms};
use super::{
    FaceContribution, analytic_face_area, boundary_face_area, integrate_face_area,
    integrate_face_fixed_about, integrate_face_fixed_flux_about,
};
use crate::util::cone_sector_walk;

/// A sector of the cone with apex `apex`, axis `ẑ` and half-angle `a`, on the
/// nappe `sigma`, from longitude `from` on: `rim` lists each arc's sweep and
/// its distance from the apex along the rulings. Arcs at different distances
/// are joined along their shared ruling. `hole` is a window of the wall.
struct Sector {
    apex: Point3,
    a: f64,
    sigma: f64,
    from: f64,
    rim: Vec<(f64, f64)>,
    hole: Option<((f64, f64), (f64, f64))>,
}

impl Sector {
    fn band(&self, s: (f64, f64), phi: (f64, f64)) -> Band {
        Band {
            apex: self.apex,
            a: self.a,
            s,
            phi,
            sigma: self.sigma,
        }
    }

    /// The pointed piece under each arc of the rim.
    fn pieces(&self) -> Vec<Band> {
        let mut from = self.from;
        self.rim
            .iter()
            .map(|&(sweep, s)| {
                let to = from + sweep;
                let band = self.band((0.0, s), (from, to));
                from = to;
                band
            })
            .collect()
    }

    fn oracle(&self, reference: Point3) -> FaceContribution {
        let mut sum = self.pieces()[0].oracle(reference);
        for piece in &self.pieces()[1..] {
            add(&mut sum, &piece.oracle(reference), 1.0);
        }
        if let Some((s, phi)) = self.hole {
            add(&mut sum, &self.band(s, phi).oracle(reference), -1.0);
        }
        sum
    }

    /// An arc about the axis, from longitude `phi.0` to `phi.1`.
    fn arc(&self, topo: &Topology, ends: [VertexId; 2], s: f64, phi: (f64, f64)) -> Edge {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let (sin_a, cos_a) = self.a.sin_cos();
        let centre = self.apex + z * (self.sigma * s * sin_a);
        let circle = Circle3D::new(centre, z, s * cos_a).unwrap();
        let first = circle.project(topo.vertex(ends[0]).unwrap().point());
        let mut edge = Edge::new(ends[0], ends[1], EdgeCurve::Circle(circle));
        edge.set_trim(Some((first, first + phi.1 - phi.0)));
        edge
    }

    /// The same face for a whole turn, closed on its first ruling: the wall of
    /// a cone with a notch in its base, whose rim steps.
    fn closed_face(&self, topo: &mut Topology, carrier: ConicalSurface) -> FaceId {
        let open = self.face(topo, carrier);
        let mut uses = topo
            .wire(topo.face(open).unwrap().outer_wire())
            .unwrap()
            .edges()
            .to_vec();
        if self.sigma > 0.0 {
            uses = reversed(&uses);
        }
        let last = uses.len() - 1;
        let foot = topo.edge(uses[0].edge()).unwrap().end();
        let (first, end) = (self.rim[0].1, self.rim[self.rim.len() - 1].1);
        if (first - end).abs() < 1e-9 * end {
            let arc = topo.edge(uses[last - 1].edge()).unwrap();
            let mut closing = Edge::new(arc.start(), foot, arc.curve().clone());
            closing.set_trim(arc.trim());
            uses[last - 1] = OrientedEdge::new(topo.add_edge(closing), true);
        } else {
            // The rim steps along the seam's own ruling.
            let from = topo.edge(uses[last].edge()).unwrap().start();
            let step = topo.add_edge(Edge::new(from, foot, EdgeCurve::Line));
            uses.insert(last, OrientedEdge::new(step, true));
        }
        let last = uses.len() - 1;
        uses[last] = OrientedEdge::new(uses[0].edge(), false);
        if self.sigma > 0.0 {
            uses = reversed(&uses);
        }
        let outer = topo.add_wire(Wire::new(uses, true).unwrap());
        let face = topo.face(open).unwrap();
        let (surface, holes) = (face.surface().clone(), face.inner_wires().to_vec());
        topo.add_face(Face::new(outer, holes, surface))
    }

    /// The closed face with its seam cut in two `near` the apex.
    fn split_seam_face(&self, topo: &mut Topology, carrier: ConicalSurface, near: f64) -> FaceId {
        let closed = self.closed_face(topo, carrier);
        let face = topo.face(closed).unwrap();
        let (surface, holes) = (face.surface().clone(), face.inner_wires().to_vec());
        let uses = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
        let count = |edge| uses.iter().filter(|used| used.edge() == edge).count();
        let seam = uses.iter().map(OrientedEdge::edge).find(|&e| count(e) == 2);
        let seam = topo.edge(seam.unwrap()).unwrap();
        let (apex, foot) = (seam.start(), seam.end());
        let [top, base] = [apex, foot].map(|v| topo.vertex(v).unwrap().point());
        let cut = top + (base - top) * (near / (base - top).length());
        let cut = topo.add_vertex(Vertex::new(cut, 1e-7));
        let halves = [(apex, cut), (cut, foot)]
            .map(|(from, to)| topo.add_edge(Edge::new(from, to, EdgeCurve::Line)));
        let mut split = Vec::new();
        for used in &uses {
            if count(used.edge()) == 1 {
                split.push(*used);
            } else {
                let mut both = halves.map(|half| OrientedEdge::new(half, used.is_forward()));
                if !used.is_forward() {
                    both.reverse();
                }
                split.extend(both);
            }
        }
        let outer = topo.add_wire(Wire::new(split, true).unwrap());
        topo.add_face(Face::new(outer, holes, surface))
    }

    fn face(&self, topo: &mut Topology, carrier: ConicalSurface) -> FaceId {
        let at = |topo: &mut Topology, phi: f64, s: f64| {
            let point = self.band((0.0, s), (0.0, 0.0)).point(phi, s);
            topo.add_vertex(Vertex::new(point, 1e-7))
        };
        let apex = topo.add_vertex(Vertex::new(self.apex, 1e-7));
        // Out along the first ruling, round the rim and back.
        let mut walk = Vec::new();
        let mut last = apex;
        for piece in self.pieces() {
            let start = at(topo, piece.phi.0, piece.s.1);
            let end = at(topo, piece.phi.1, piece.s.1);
            let radius =
                |topo: &Topology, id| (topo.vertex(id).unwrap().point() - self.apex).length();
            let start = if last != apex && (radius(topo, last) - piece.s.1).abs() < 1e-9 * piece.s.1
            {
                last
            } else {
                let ruling = Edge::new(last, start, EdgeCurve::Line);
                walk.push(topo.add_edge(ruling));
                start
            };
            let arc = self.arc(topo, [start, end], piece.s.1, piece.phi);
            walk.push(topo.add_edge(arc));
            last = end;
        }
        walk.push(topo.add_edge(Edge::new(last, apex, EdgeCurve::Line)));
        // Along `+φ` the outward normal lies to the right above the apex.
        let outer = wire(topo, &walk, self.sigma < 0.0);
        let holes = self.hole.map(|(s, phi)| {
            let corners = [(phi.0, s.0), (phi.1, s.0), (phi.1, s.1), (phi.0, s.1)]
                .map(|(phi, s)| at(topo, phi, s));
            let near = self.arc(topo, [corners[0], corners[1]], s.0, phi);
            let far = self.arc(topo, [corners[3], corners[2]], s.1, phi);
            let edges = [
                topo.add_edge(near),
                topo.add_edge(Edge::new(corners[1], corners[2], EdgeCurve::Line)),
                topo.add_edge(far),
                topo.add_edge(Edge::new(corners[3], corners[0], EdgeCurve::Line)),
            ];
            let mut uses: Vec<_> = edges
                .iter()
                .enumerate()
                .map(|(i, &edge)| OrientedEdge::new(edge, i != 2))
                .collect();
            if self.sigma > 0.0 {
                uses = reversed(&uses);
            }
            topo.add_wire(Wire::new(uses, true).unwrap())
        });
        topo.add_face(Face::new(
            outer,
            holes.into_iter().collect(),
            FaceSurface::Cone(carrier),
        ))
    }
}

fn reversed(uses: &[OrientedEdge]) -> Vec<OrientedEdge> {
    uses.iter()
        .rev()
        .map(|used| OrientedEdge::new(used.edge(), !used.is_forward()))
        .collect()
}

fn wire(topo: &mut Topology, edges: &[remus_topology::edge::EdgeId], forward: bool) -> WireId {
    let uses: Vec<_> = edges.iter().map(|&e| OrientedEdge::new(e, true)).collect();
    let uses = if forward { uses } else { reversed(&uses) };
    topo.add_wire(Wire::new(uses, true).unwrap())
}

fn add(sum: &mut FaceContribution, part: &FaceContribution, sign: f64) {
    sum.area += sign * part.area;
    sum.volume += sign * part.volume;
    sum.volume_moment_x += sign * part.volume_moment_x;
    sum.volume_moment_y += sign * part.volume_moment_y;
    sum.volume_moment_z += sign * part.volume_moment_z;
    sum.volume_second_x += sign * part.volume_second_x;
    sum.volume_second_y += sign * part.volume_second_y;
    sum.volume_second_z += sign * part.volume_second_z;
    sum.volume_product_xy += sign * part.volume_product_xy;
    sum.volume_product_xz += sign * part.volume_product_xz;
    sum.volume_product_yz += sign * part.volume_product_yz;
    sum.centroid_x += sign * part.centroid_x;
    sum.centroid_y += sign * part.centroid_y;
    sum.centroid_z += sign * part.centroid_z;
}

/// Every reader of `sector`, on either carrier, against the oracle.
fn assert_reads(label: &str, sector: &Sector, relative: f64) {
    assert_built_reads(label, sector, relative, &Sector::face);
}

/// The same once `alter` has changed how the face is stored.
fn assert_altered_reads(
    label: &str,
    sector: &Sector,
    relative: f64,
    alter: &dyn Fn(&mut Topology, FaceId),
) {
    assert_built_reads(label, sector, relative, &|sector, topo, carrier| {
        let face = sector.face(topo, carrier);
        alter(topo, face);
        face
    });
}

/// The same for the face `build` makes of it.
fn assert_built_reads(
    label: &str,
    sector: &Sector,
    relative: f64,
    build: &dyn Fn(&Sector, &mut Topology, ConicalSurface) -> FaceId,
) {
    let reach = sector.rim.iter().fold(0.0_f64, |most, arc| most.max(arc.1));
    let reference = sector.apex + Vec3::new(-0.7, 1.9, 0.4) * reach;
    let want = sector.oracle(reference);
    for (name, carrier) in carriers(&sector.band((0.0, reach), (0.0, 1.0))) {
        let label = format!("{label}, {name}");
        let mut topo = Topology::new();
        let face = build(sector, &mut topo, carrier);
        let walk = cone_sector_walk(&topo, topo.face(face).unwrap()).unwrap();
        assert!(walk.is_some(), "{label}: not read as a sector");
        let got = integrate_face_fixed_about(&topo, face, 8, reference).unwrap();
        assert_close(&label, &got, &want, 3.0 * reach, relative);
        let (flux, _) = integrate_face_fixed_flux_about(&topo, face, 8, reference).unwrap();
        assert_close(
            &format!("{label} (flux)"),
            &flux,
            &want,
            3.0 * reach,
            relative,
        );
        let boundary = boundary_face_area(&topo, face).unwrap();
        for (reader, area) in [
            ("face", integrate_face_area(&topo, face, 8).unwrap()),
            ("analytic", analytic_face_area(&topo, face, 8).unwrap()),
            ("boundary", boundary.unwrap_or(want.area)),
        ] {
            assert!(
                (area.abs() - want.area).abs() <= relative * want.area,
                "{label}: {reader} area {area}, oracle {}",
                want.area
            );
        }
    }
}

/// Sweeps of a rim cut into arcs, among them two thirds of a turn cut at the
/// quarter turns, as a boolean cuts the wall of a cone primitive.
fn cut_rims() -> Vec<Vec<f64>> {
    let quarter = TAU / 4.0;
    vec![
        vec![0.4],
        vec![0.4, 1.1],
        vec![quarter, quarter, TAU / 3.0 * 2.0 - 2.0 * quarter],
        vec![1.0, 0.01, 2.0, 1.5, 1.6],
        vec![3.3, 2.9],
    ]
}

/// Every cut of the rim, on both nappes, over a few first rulings each. The
/// scale and the half-angle go round with them.
fn assert_cut_rims_read_alike(sigma: f64) {
    let shapes = [(1.0, 0.6), (1e-2, 1.4), (1e3, 0.15)];
    let starts = [0.0, 2.0, -TAU / 6.0, 5.9];
    for (case, sweeps) in cut_rims().into_iter().enumerate() {
        for (i, from) in starts.into_iter().enumerate() {
            let (scale, a) = shapes[(case + i) % shapes.len()];
            let sector = Sector {
                apex: Point3::new(2.0 * scale, -3.0 * scale, scale),
                a,
                sigma,
                from,
                rim: sweeps.iter().map(|&sweep| (sweep, 2.5 * scale)).collect(),
                hole: None,
            };
            let label = format!("rim {case} from {from}, nappe {sigma}, scale {scale}");
            assert_reads(&label, &sector, 1e-9);
        }
    }
}

#[test]
fn a_sector_above_its_apex_reads_alike_however_its_rim_is_cut() {
    assert_cut_rims_read_alike(1.0);
}

#[test]
fn a_sector_below_its_apex_reads_alike_however_its_rim_is_cut() {
    assert_cut_rims_read_alike(-1.0);
}

/// A rim that steps along a ruling, inwards and outwards.
#[test]
fn a_sector_with_a_stepped_rim_reads_its_own_outline() {
    for sigma in [1.0, -1.0] {
        for from in [0.3, 4.0] {
            let sector = Sector {
                apex: Point3::new(2.0, -3.0, 1.0),
                a: 0.6,
                sigma,
                from,
                rim: vec![(0.8, 2.5), (1.4, 1.0), (0.9, 1.0), (1.2, 3.0)],
                hole: None,
            };
            assert_reads(&format!("from {from}, nappe {sigma}"), &sector, 1e-9);
        }
    }
}

/// The wall of a whole pointed cone with a notch, or two, in its base: its
/// rim steps up along one ruling and down along another, and it is closed on a
/// seam, which may stand in the notch, beside it or away from it (review of
/// #2927: read as the whole cone, a notched one of 158.75 measured 249.33).
#[test]
fn a_whole_turn_with_a_stepped_rim_reads_its_own_outline() {
    let half = TAU / 2.0;
    for sigma in [1.0, -1.0] {
        for from in [0.0, 0.3, 4.0] {
            for (scale, rim) in [
                (1.0, vec![(1.0, 2.5), (1.4, 1.0), (TAU - 2.4, 2.5)]),
                (1e-2, vec![(1.0, 1.0), (half, 2.5), (half - 1.0, 1.0)]),
                (1e2, vec![(half, 1.0), (half, 2.5)]),
                (
                    1.0,
                    vec![
                        (1.0, 2.5),
                        (0.5, 1.0),
                        (1.5, 2.5),
                        (2.0, 2.0),
                        (TAU - 5.0, 2.5),
                    ],
                ),
            ] {
                let hole = (rim.len() == 5).then_some(((0.3, 0.8), (from + 1.2, from + 2.2)));
                let sector = Sector {
                    apex: Point3::new(2.0 * scale, -3.0 * scale, scale),
                    a: 0.6,
                    sigma,
                    from,
                    rim: rim.iter().map(|&(sweep, s)| (sweep, s * scale)).collect(),
                    hole,
                };
                let label = format!("{rim:?} from {from}, nappe {sigma}, scale {scale}");
                assert_built_reads(&label, &sector, 1e-9, &Sector::closed_face);
            }
        }
    }
}

/// The same wall with its seam cut in two within the tolerance of the apex:
/// the short piece is all there, and the wall is still read by its own outline
/// (review of #2927: a cut 5e-8 from the apex read as the whole cone).
#[test]
fn a_seam_cut_beside_the_apex_leaves_the_outline_alone() {
    for sigma in [1.0, -1.0] {
        for near in [1e-8, 5e-8, 9e-8, 2e-7, 0.3] {
            let sector = Sector {
                apex: Point3::new(2.0, -3.0, 1.0),
                a: 0.6,
                sigma,
                from: 0.3,
                rim: vec![(1.0, 2.5), (1.4, 1.0), (TAU - 2.4, 2.5)],
                hole: None,
            };
            let label = format!("cut {near:e} from the apex, nappe {sigma}");
            assert_built_reads(&label, &sector, 1e-9, &|sector, topo, carrier| {
                sector.split_seam_face(topo, carrier, near)
            });
        }
    }
}

/// A window in a sector's wall, wherever the chart's seam falls.
#[test]
fn a_drilled_sector_leaves_its_hole_out() {
    for sigma in [1.0, -1.0] {
        for from in [0.0, 1.1, 3.0, 5.0] {
            for sweeps in [vec![4.0], vec![1.0, 2.0, 1.0]] {
                let sector = Sector {
                    apex: Point3::new(2.0, -3.0, 1.0),
                    a: 0.6,
                    sigma,
                    from,
                    rim: sweeps.iter().map(|&sweep| (sweep, 2.5)).collect(),
                    hole: Some(((0.7, 1.6), (from + 1.3, from + 2.2))),
                };
                let label = format!("{} arcs from {from}, nappe {sigma}", sweeps.len());
                assert_reads(&label, &sector, 1e-9);
            }
        }
    }
}

/// Two rulings of a sector may lie closer than the linear tolerance, or than
/// the rounding of the face's own height, across the sector or across the gap
/// it leaves. They are two all the same, and a whole turn between them that
/// closes on no vertex is one too.
#[test]
fn rulings_from_two_vertices_bound_a_sector_however_near() {
    for (up, thin) in [(0.1, 5e-8), (1e8 + 1.0, 5e-7), (1e8 + 1.0, 5e-8)] {
        for rim in [
            vec![thin],
            vec![TAU - thin],
            vec![2.0, TAU - 2.0 - thin],
            vec![TAU],
            vec![2.0, TAU - 2.0],
        ] {
            for from in [0.7, 3.1] {
                let sector = Sector {
                    apex: Point3::new(0.2, -0.3, up),
                    a: TAU / 8.0,
                    sigma: -1.0,
                    from,
                    rim: rim.iter().map(|&sweep| (sweep, 2.0_f64.sqrt())).collect(),
                    hole: None,
                };
                // A rounding of a coordinate, over the width of the thin one.
                assert_reads(&format!("{rim:?} from {from}, {up} up"), &sector, 1e-7);
            }
        }
    }
}

/// Any vertex may be loose enough to reach the apex from where it stands. The
/// rim is stored as circles, or as ellipses with two equal axes.
#[test]
fn a_loose_vertex_moves_no_end_of_a_ruling() {
    for (sweeps, vertices) in [(vec![0.4], 3), (vec![1.0, 2.5, 1.1], 5)] {
        let sector = Sector {
            apex: Point3::new(0.2, -0.3, 0.1),
            a: 0.6,
            sigma: 1.0,
            from: 2.7,
            rim: sweeps.iter().map(|&sweep| (sweep, 1.4)).collect(),
            hole: None,
        };
        for loose in 0..vertices {
            for elliptic in [false, true] {
                let alter = |topo: &mut Topology, face: FaceId| {
                    let wire = topo.face(face).unwrap().outer_wire();
                    let uses = topo.wire(wire).unwrap().edges().to_vec();
                    let edge = topo.edge(uses[loose].edge()).unwrap();
                    let vertex = uses[loose].oriented_start(edge);
                    let vertex = topo.vertex_mut(vertex).unwrap();
                    vertex.set_tolerance(2.0).unwrap();
                    for used in uses {
                        let edge = topo.edge_mut(used.edge()).unwrap();
                        let EdgeCurve::Circle(circle) = edge.curve().clone() else {
                            continue;
                        };
                        if elliptic {
                            let (radius, trim) = (circle.radius(), edge.trim());
                            let (centre, normal) = (circle.center(), circle.normal());
                            let ellipse = Ellipse3D::new_with_ref(
                                centre,
                                normal,
                                radius,
                                radius,
                                circle.u_axis(),
                            );
                            edge.set_curve(EdgeCurve::Ellipse(ellipse.unwrap()));
                            edge.set_trim(trim);
                        }
                    }
                };
                let label = format!("{sweeps:?}, vertex {loose} loose, elliptic {elliptic}");
                assert_altered_reads(&label, &sector, 1e-9, &alter);
            }
        }
    }
}

/// Far from the origin the apex projects to a height that is only rounding.
#[test]
fn a_far_sector_reads_as_the_near_one() {
    for far in [1e4, 1e6] {
        let sector = Sector {
            apex: Point3::new(far, -2.0 * far, 0.5 * far),
            a: 0.6,
            sigma: 1.0,
            from: 0.7,
            rim: vec![(1.0, 2.5), (2.0, 2.5), (1.2, 2.5)],
            hole: None,
        };
        // A rounding of the farthest coordinate, over the sector's size.
        assert_reads(&format!("{far:e} out"), &sector, 1e-9 + 2.0 * far * 1e-15);
    }
}

/// A whole pointed cone, closed on its seam in one edge or two, a band, and
/// a face that comes to the apex along curves are not sectors.
#[test]
fn only_a_face_between_two_rulings_is_a_sector() {
    let whole = |split: bool| {
        let mut topo = Topology::new();
        let sector = Sector {
            apex: Point3::new(1.0, 2.0, 3.0),
            a: 0.6,
            sigma: 1.0,
            from: 0.4,
            rim: vec![(2.0, 2.5), (TAU - 2.0, 2.5)],
            hole: None,
        };
        let face = sector.face(
            &mut topo,
            carriers(&sector.band((0.0, 1.0), (0.0, 1.0)))[0].1.clone(),
        );
        // Back along the ruling the walk leaves by, on the same edge or on
        // another between the same two vertices.
        let (surface, old) = {
            let data = topo.face(face).unwrap();
            (data.surface().clone(), data.outer_wire())
        };
        let mut uses = topo.wire(old).unwrap().edges().to_vec();
        let last = uses.len() - 1;
        uses[last] = if split {
            let ruling = topo.edge(uses[0].edge()).unwrap();
            let ends = [uses[0].oriented_end(ruling), uses[0].oriented_start(ruling)];
            let back = Edge::new(ends[0], ends[1], EdgeCurve::Line);
            OrientedEdge::new(topo.add_edge(back), true)
        } else {
            OrientedEdge::new(uses[0].edge(), !uses[0].is_forward())
        };
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let closed = topo.add_face(Face::new(wire, vec![], surface));
        cone_sector_walk(&topo, topo.face(closed).unwrap()).unwrap()
    };
    assert!(whole(true).is_none() && whole(false).is_none());
    let band = Band {
        apex: Point3::new(1.0, 2.0, 3.0),
        a: 0.6,
        s: (1.0, 2.0),
        phi: (0.3, 1.9),
        sigma: 1.0,
    };
    let mut topo = Topology::new();
    let face = Sector {
        apex: band.apex,
        a: band.a,
        sigma: 1.0,
        from: 0.3,
        rim: vec![(1.6, 2.0)],
        hole: Some((band.s, band.phi)),
    }
    .face(&mut topo, carriers(&band)[0].1.clone());
    // The hole's wire alone bounds a band clear of the apex.
    let inner = topo.face(face).unwrap().inner_wires()[0];
    let surface = topo.face(face).unwrap().surface().clone();
    let alone = topo.add_face(Face::new(inner, vec![], surface));
    assert!(
        cone_sector_walk(&topo, topo.face(alone).unwrap())
            .unwrap()
            .is_none()
    );
    assert_eq!(terms(&band.oracle(band.apex)).len(), 14);
}
