//! The narrow ruled band ladder (`nonplanar/narrow_band.rs`) is taken only
//! where it meshes the face (#2423 fifth recheck): a concave trim, a face
//! reversed with its wire unchanged, and a twisted band at a fine deflection
//! were meshed wrongly by the ladder before; each now meshes its face. Its
//! sixth recheck: a trim facing against the carrier's middle, thin partial
//! trims and rims sampled unequally, and a band whose rims' chord error
//! leaves no room for the ladder's own.

#![allow(clippy::unwrap_used, clippy::print_stdout)]

use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{BodyClass, Topology};

use crate::tessellate::{TriangleMesh, tessellate_sheet};

/// A sheet of one face on `surface` bounded by straight edges through
/// `corners` in order, reversed or not, meshed at `deflection`.
fn mesh_face(
    surface: NurbsSurface,
    corners: &[Point3],
    reversed: bool,
    deflection: f64,
) -> TriangleMesh {
    let curves = vec![None; corners.len()];
    mesh_trim(surface, corners, &curves, false, reversed, deflection)
}

/// A sheet of one face on `surface` whose edges run from `corners[k]` to
/// `corners[k + 1]` along `curves[k]` (a line where `None`), its wire using
/// them in order or, `backwards`, each reversed in the opposite order;
/// reversed or not, meshed at `deflection`.
fn mesh_trim(
    surface: NurbsSurface,
    corners: &[Point3],
    curves: &[Option<NurbsCurve>],
    backwards: bool,
    reversed: bool,
    deflection: f64,
) -> TriangleMesh {
    let mut topo = Topology::new();
    let vertices: Vec<_> = corners
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-9)))
        .collect();
    let mut uses: Vec<OrientedEdge> = (0..vertices.len())
        .map(|k| {
            let curve = curves[k]
                .clone()
                .map_or(EdgeCurve::Line, EdgeCurve::NurbsCurve);
            let trimmed = curves[k].is_some();
            let mut edge = Edge::new(vertices[k], vertices[(k + 1) % vertices.len()], curve);
            if trimmed {
                edge.set_trim(Some((0.0, 1.0)));
            }
            OrientedEdge::new(topo.add_edge(edge), !backwards)
        })
        .collect();
    if backwards {
        uses.reverse();
    }
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let mut face = Face::new(wire, vec![], FaceSurface::Nurbs(surface));
    face.set_reversed(reversed);
    let face = topo.add_face(face);
    let shell = topo.add_shell(remus_topology::shell::Shell::new(vec![face]).unwrap());
    topo.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
    tessellate_sheet(&topo, shell, deflection).unwrap()
}

/// The mesh with the ladder count it was made with.
fn counting(mesh: impl FnOnce() -> TriangleMesh) -> (TriangleMesh, usize) {
    crate::tessellate::NARROW_BAND_LADDERS.with(|count| count.set(0));
    let mesh = mesh();
    (
        mesh,
        crate::tessellate::NARROW_BAND_LADDERS.with(std::cell::Cell::get),
    )
}

/// The mesh's undirected edges used once (its boundary) with their total
/// length, and the most uses of any edge.
fn boundary(mesh: &TriangleMesh) -> (usize, f64, usize) {
    let mut uses = std::collections::BTreeMap::new();
    for t in mesh.indices.chunks(3) {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *uses.entry((a.min(b), a.max(b))).or_insert(0_usize) += 1;
        }
    }
    let once: Vec<_> = uses.iter().filter(|(_, n)| **n == 1).collect();
    let length = once
        .iter()
        .map(|((a, b), _)| (mesh.positions[*a as usize] - mesh.positions[*b as usize]).length())
        .sum();
    (
        once.len(),
        length,
        uses.values().copied().max().unwrap_or(0),
    )
}

/// Each triangle's area signed about +z.
fn signed_areas(mesh: &TriangleMesh) -> Vec<f64> {
    mesh.indices
        .chunks(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).dot(Vec3::new(0.0, 0.0, 1.0))
        })
        .collect()
}

/// A flat degree-(2, 1) sheet over `[0, width] × [0, height]` in `z = 0`.
fn flat_sheet(width: f64, height: f64) -> NurbsSurface {
    let poles = [0.0, 0.5 * width, width]
        .iter()
        .map(|&x| vec![Point3::new(x, 0.0, 0.0), Point3::new(x, height, 0.0)])
        .collect();
    NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        poles,
        vec![vec![1.0; 2]; 3],
    )
    .unwrap()
}

/// A quadrilateral trim with a reflex corner at `(13, 1.5)` nm on a flat
/// 20 × 9 nm sheet: the ladder's diagonal `(20, 0)`–`(0, 9)` runs outside it
/// (triangles of +90 and −16.5 nm²). Every triangle must face +z and they
/// must sum to the trim's 73.5 nm².
#[test]
fn a_concave_trim_is_not_laddered_outside_itself() {
    let nm = 1e-6;
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(20.0 * nm, 0.0, 0.0),
        Point3::new(13.0 * nm, 1.5 * nm, 0.0),
        Point3::new(0.0, 9.0 * nm, 0.0),
    ];
    for deflection in [0.01, 1e-3] {
        let mesh = mesh_face(flat_sheet(20.0 * nm, 9.0 * nm), &corners, false, deflection);
        let areas = signed_areas(&mesh);
        assert!(!areas.is_empty(), "deflection {deflection}: empty mesh");
        assert!(
            areas.iter().all(|&a| a > 0.0),
            "deflection {deflection}: a triangle turned over: {areas:?}"
        );
        let total: f64 = areas.iter().sum();
        assert!(
            (total - 73.5 * nm * nm).abs() < 1e-9 * nm * nm,
            "deflection {deflection}: area {total}"
        );
    }
}

/// A 1 × 9e-6 flat sheet meshed with its face reversed or not and its wire
/// run either way round: the mesh faces the way the face does (+z unless
/// reversed), whatever the wire, and covers the sheet once. A reversed face
/// with its wire unchanged was flipped twice (once by the ladder, once by
/// the caller) and kept facing +z.
#[test]
fn the_ladder_faces_the_way_the_face_does_whatever_its_wire() {
    let height = 9e-6;
    let anticlockwise = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, height, 0.0),
        Point3::new(0.0, height, 0.0),
    ];
    let mut clockwise = anticlockwise;
    clockwise.reverse();
    for (wire, corners) in [("anticlockwise", anticlockwise), ("clockwise", clockwise)] {
        for reversed in [false, true] {
            let mesh = mesh_face(flat_sheet(1.0, height), &corners, reversed, 0.01);
            let areas = signed_areas(&mesh);
            let sign = if reversed { -1.0 } else { 1.0 };
            let label = format!("{wire} wire, reversed {reversed}");
            assert!(!areas.is_empty(), "{label}: empty mesh");
            assert!(
                areas.iter().all(|&a| a * sign > 0.0),
                "{label}: a triangle faces the wrong way: {areas:?}"
            );
            let total: f64 = areas.iter().sum();
            assert!(
                (total - sign * height).abs() < 1e-9 * height,
                "{label}: area {total}"
            );
        }
    }
}

/// The twisted band `S(u, v) = (u, 7e-6 v, 6e-6 v (2u − 1))` over the unit
/// square, its narrow direction listed as either parameter, meshed at a
/// deflection of 1e-6: every triangle's centroid and edge midpoints lie
/// within the deflection of the surface (vertically, against its closed form
/// `z = 6e-6 (y / 7e-6) (2x − 1)`). The ladder's two triangles put the middle
/// of their diagonal 3e-6 off it.
#[test]
fn a_twisted_band_is_meshed_within_its_deflection() {
    let deflection = 1e-6;
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 7e-6, 6e-6),
        Point3::new(0.0, 7e-6, -6e-6),
    ];
    let pole = |u: f64, v: f64| Point3::new(u, 7e-6 * v, 6e-6 * v * 2.0f64.mul_add(u, -1.0));
    let along_u = (0..2)
        .map(|i| (0..2).map(|j| pole(f64::from(i), f64::from(j))).collect())
        .collect();
    let along_v = (0..2)
        .map(|j| (0..2).map(|i| pole(f64::from(i), f64::from(j))).collect())
        .collect();
    for (name, poles, corners) in [
        ("narrow in v", along_u, corners.to_vec()),
        (
            "narrow in u",
            along_v,
            corners.iter().rev().copied().collect(),
        ),
    ] {
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let surface =
            NurbsSurface::new(1, 1, knots.clone(), knots, poles, vec![vec![1.0; 2]; 2]).unwrap();
        let mesh = mesh_face(surface, &corners, false, deflection);
        assert!(!mesh.indices.is_empty(), "{name}: empty mesh");
        let mut worst = 0.0_f64;
        for t in mesh.indices.chunks(3) {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            let mid = |p: Point3, q: Point3| p + (q - p) * 0.5;
            for point in [
                mid(a, b),
                mid(b, c),
                mid(c, a),
                a + ((b - a) + (c - a)) * (1.0 / 3.0),
            ] {
                let v = point.y() / 7e-6;
                let z = 6e-6 * v * 2.0f64.mul_add(point.x(), -1.0);
                worst = worst.max((point.z() - z).abs());
            }
        }
        println!(
            "{name}: {} triangles, worst {worst:e}",
            mesh.indices.len() / 3
        );
        assert!(worst <= deflection, "{name}: {worst:e} off the band");
    }
}

/// A strip 9e-6 wide along the XZ polyline (0, 0), (1, 0), (1, 1), (−1, 1),
/// (−1, 2), extruded along +y (the carrier faces −z at the middle of its
/// domain), its ruling listed as either parameter, trimmed to `x = 0.25 …
/// 0.75` of the first leg: the ladder faces the way the carrier faces on the
/// trim (+z when the rulings run in `v`, −z in `u`), turned over when the
/// face is reversed, for either wire direction, and covers the trim once
/// with every boundary segment. Oriented at the carrier's middle it faced
/// the trim backwards in all four cases.
#[test]
fn an_off_centre_trim_is_faced_by_the_carrier_there() {
    let polyline = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (-1.0, 1.0), (-1.0, 2.0)];
    let along = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
    assert_trim_winding(&polyline, along, 1.0);
}

/// The return leg is within the display deflection and has a closer coarse
/// sample than the trimmed leg. Only the first leg contains the rim points.
#[test]
fn a_close_return_leg_does_not_reverse_the_trim() {
    for gap in [0.001, 0.00001, -0.001] {
        let polyline = [(0.0, 0.0), (1.0, 0.0), (1.0, gap), (0.2, gap)];
        assert_trim_winding(&polyline, vec![0.0, 0.0, 4.0, 5.0, 6.0, 6.0], 1.0);
        // Also visit the misleading span first in parameter order.
        let mut reversed = polyline;
        reversed.reverse();
        assert_trim_winding(&reversed, vec![0.0, 0.0, 1.0, 2.0, 6.0, 6.0], -1.0);
    }
}

/// A return can reach the exact endpoint. Only the trimmed span carries
/// the rest of the rim, regardless of which end starts the projection.
#[test]
fn a_return_touching_the_rim_end_does_not_reverse_the_trim() {
    for end in [0.75, 0.25] {
        let mut polyline = [(end, 0.0), (0.125, 0.001), (0.0625, 0.0), (1.0625, 0.0)];
        assert_trim_winding(&polyline, vec![0.0, 0.0, 1.0, 2.0, 6.0, 6.0], 1.0);
        polyline.reverse();
        assert_trim_winding(&polyline, vec![0.0, 0.0, 4.0, 5.0, 6.0, 6.0], -1.0);
    }
}

#[test]
fn distant_zigzags_do_not_change_the_trim() {
    use crate::tessellate::nonplanar::REFINED_SPANS;

    let mut polyline = Vec::new();
    for i in 0..2048 {
        polyline.push((
            f64::from(i - 2048) / 1024.0,
            if i % 2 == 0 { -1.0 } else { 1.0 },
        ));
    }
    polyline.extend([(0.0, 0.0), (1.0, 0.0)]);
    let knots = std::iter::once(0.0)
        .chain((0..=2049).map(f64::from))
        .chain([2049.0])
        .collect();
    REFINED_SPANS.with(|count| count.set(0));
    assert_trim_winding(&polyline, knots, 1.0);
    // Two rims in each of eight orientation cases. The zigzags are
    // outside the deflection and need no coarse or refined evaluations.
    assert_eq!(REFINED_SPANS.with(std::cell::Cell::get), 16);
}

#[test]
fn a_touching_return_cannot_take_only_one_end_of_a_rim() {
    let mut polyline = [(0.75, 0.0), (0.7, 0.001), (0.0625, 0.0), (1.0625, 0.0)];
    for start in 0..4 {
        check_trim(
            &polyline,
            vec![0.0, 0.0, 0.25, 0.5, 8.0, 8.0],
            1.0,
            start,
            0.0,
        );
    }
    polyline.reverse();
    for start in 0..4 {
        check_trim(
            &polyline,
            vec![0.0, 0.0, 7.5, 7.75, 8.0, 8.0],
            -1.0,
            start,
            0.0,
        );
    }
}

#[test]
fn clustered_knots_do_not_rescan_the_same_bend() {
    for n in [256, 512, 1024] {
        check_cluster(n, false);
    }
}

#[test]
fn rational_rims_reuse_repeated_projections() {
    check_cluster(1024, true);
}

fn check_cluster(n: i32, rational: bool) {
    use crate::tessellate::nonplanar::{BENDS, REFINED_SPANS};
    let mut path = vec![(0.0, 0.0)];
    let cluster = |start: f64, length: f64| {
        (0..n).map(move |i| (start + length * f64::from(i) / f64::from(n), 0.0))
    };
    path.extend(cluster(63.0 / 127.0 + 0.0001, 0.0025));
    path.extend([(0.499, 0.0), (0.5, 0.0001), (0.501, 0.0)]);
    path.extend(cluster(64.0 / 127.0 - 0.00009, 0.00008));
    path.push((1.0, 0.0));
    let knots: Vec<_> = std::iter::once(0.0)
        .chain(path.iter().map(|&(x, _)| x))
        .chain([1.0])
        .collect();
    let width = 9e-6;
    let poles = path
        .iter()
        .map(|&(x, z)| vec![Point3::new(x, 0.0, z), Point3::new(x, width, z)])
        .collect();
    let weights: Vec<_> = path
        .iter()
        .map(|&(x, _)| if rational { 1.0 + x } else { 1.0 })
        .collect();
    let surface = NurbsSurface::new(
        1,
        1,
        knots.clone(),
        vec![0.0, 0.0, 1.0, 1.0],
        poles,
        weights.iter().map(|&w| vec![w; 2]).collect(),
    )
    .unwrap();
    let rim = |y, reversed| {
        let mut points: Vec<_> = path.iter().map(|&(x, z)| Point3::new(x, y, z)).collect();
        let mut rim_weights = weights.clone();
        let parameters = if reversed {
            rim_weights.reverse();
            points.reverse();
            knots.iter().rev().map(|x| 1.0 - x).collect()
        } else {
            knots.clone()
        };
        Some(NurbsCurve::new(1, parameters, points, rim_weights).unwrap())
    };
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, width, 0.0),
        Point3::new(0.0, width, 0.0),
    ];
    let curves = [rim(0.0, false), None, rim(width, true), None];
    BENDS.with(|c| c.set(0));
    REFINED_SPANS.with(|c| c.set(0));
    let (mesh, ladders) = counting(|| mesh_trim(surface, &corners, &curves, false, false, 0.01));
    let bends = BENDS.with(std::cell::Cell::get);
    let spans = REFINED_SPANS.with(std::cell::Cell::get);
    println!(
        "cluster {n}, rational {rational}, {ladders} ladders, {} triangles, {spans} spans, {bends} bends",
        mesh.indices.len() / 3
    );
    assert_eq!(ladders, 1);
    assert_eq!(mesh.indices.len(), 254 * 3);
    let areas = signed_areas(&mesh);
    assert!(areas.iter().all(|a| *a > 0.0));
    assert!((areas.iter().sum::<f64>() - width).abs() < 1e-15);
    assert!(
        bends <= 4 * path.len(),
        "{bends} bends for {} poles",
        path.len()
    );
}

#[test]
fn a_lead_in_before_the_touch_does_not_change_the_trim() {
    let mut polyline = [
        (0.765_625, -0.000_244_140_625),
        (0.753_906_25, -0.000_061_035_156_25),
        (0.6875, 0.000_976_562_5),
        (0.0625, 0.0),
        (1.0625, 0.0),
    ];
    for start in 0..4 {
        check_trim(
            &polyline,
            vec![0.0, 0.0, 0.046_875, 0.3125, 0.5, 1.5, 1.5],
            1.0,
            start,
            0.0,
        );
    }
    polyline.reverse();
    for start in 0..4 {
        check_trim(
            &polyline,
            vec![0.0, 0.0, 1.0, 1.1875, 1.453_125, 1.5, 1.5],
            -1.0,
            start,
            0.0,
        );
    }
}

#[test]
fn a_small_rim_residual_does_not_refine_every_nearby_return() {
    use crate::tessellate::nonplanar::REFINED_SPANS;

    let mut polyline = vec![(0.0, 0.0), (1.0, 0.0)];
    for i in 1..=2048 {
        polyline.push((f64::from(1 - i % 2), f64::from(i) * 1e-6));
    }
    let knots = std::iter::once(0.0)
        .chain((0..=2049).map(f64::from))
        .chain([2049.0])
        .collect();
    REFINED_SPANS.with(|count| count.set(0));
    check_trim(&polyline, knots, 1.0, 0, 1e-10);
    // At most the flat span and its immediate neighbour per rim.
    let refinements = REFINED_SPANS.with(std::cell::Cell::get);
    assert!(refinements <= 32, "{refinements} span refinements");
}

fn assert_trim_winding(polyline: &[(f64, f64)], along: Vec<f64>, direction: f64) {
    check_trim(polyline, along, direction, 0, 0.0);
}

fn check_trim(polyline: &[(f64, f64)], along: Vec<f64>, direction: f64, start: usize, lift: f64) {
    let width = 9e-6;
    let across = vec![0.0, 0.0, 1.0, 1.0];
    let rows: Vec<Vec<Point3>> = polyline
        .iter()
        .map(|&(x, z)| vec![Point3::new(x, 0.0, z), Point3::new(x, width, z)])
        .collect();
    let columns: Vec<Vec<Point3>> = (0..2)
        .map(|j| rows.iter().map(|row| row[j]).collect())
        .collect();
    let in_v = NurbsSurface::new(
        1,
        1,
        along.clone(),
        across.clone(),
        rows,
        vec![vec![1.0; 2]; polyline.len()],
    )
    .unwrap();
    let in_u = NurbsSurface::new(
        1,
        1,
        across,
        along,
        columns,
        vec![vec![1.0; polyline.len()]; 2],
    )
    .unwrap();
    let mut corners = [
        Point3::new(0.25, 0.0, lift),
        Point3::new(0.75, 0.0, 0.0),
        Point3::new(0.75, width, 0.0),
        Point3::new(0.25, width, lift),
    ];
    corners.rotate_left(start);
    let perimeter = 2.0 * (0.5 + width);
    for (layout, surface, native) in [
        ("rulings in v", in_v, direction),
        ("rulings in u", in_u, -direction),
    ] {
        for backwards in [false, true] {
            for reversed in [false, true] {
                let label = format!("{layout}, backwards {backwards}, reversed {reversed}");
                let (mesh, ladders) = counting(|| {
                    mesh_trim(
                        surface.clone(),
                        &corners,
                        &[None, None, None, None],
                        backwards,
                        reversed,
                        0.01,
                    )
                });
                let sign = if reversed { -native } else { native };
                let areas = signed_areas(&mesh);
                assert_eq!(ladders, 1, "{label}: not laddered");
                assert!(
                    areas.iter().all(|&a| a * sign > 0.0),
                    "{label}: a triangle faces the wrong way: {areas:?}"
                );
                let total: f64 = areas.iter().sum();
                assert!(
                    (total - sign * 0.5 * width).abs() < 1e-9 * width,
                    "{label}: area {total}"
                );
                let (_, length, most) = boundary(&mesh);
                assert!(
                    most <= 2 && (length - perimeter).abs() < 1e-12,
                    "{label}: boundary {length} of {perimeter}, an edge used {most} times"
                );
            }
        }
    }
}

/// A thin trim case's name, trim corners, edge curves and deflection.
type TrimCase<'a> = (&'a str, &'a [Point3], &'a [Option<NurbsCurve>], f64);

/// Thin trims of a narrow sheet, meshed with every boundary segment once
/// and covering the trim once, facing +z (or −z reversed) for either wire
/// direction: the trim `x = 0.1 … 0.9`, `y = 2.2495e-6 … 2.2515e-6` of the
/// 1 × 9e-6 sheet at a deflection of 1e-6 (the chart mesh covered 5625 times
/// its 1.6e-9 area in 32 triangles once the ladder refused it), and the
/// strip `y = 4e-8 … 6e-8` bounded by two straight rational rims weighted
/// `[1, 1]` and `[1.00001, 1]`, sampled unequally (the chart mesh kept 4 of
/// its 14 boundary segments and 28.6 % of its area), or by a line and the
/// rational rim (two samples against eight).
#[test]
fn thin_partial_trims_keep_every_boundary_sample() {
    let sheet = flat_sheet(1.0, 9e-6);
    let thin = [
        Point3::new(0.1, 2.2495e-6, 0.0),
        Point3::new(0.9, 2.2495e-6, 0.0),
        Point3::new(0.9, 2.2515e-6, 0.0),
        Point3::new(0.1, 2.2515e-6, 0.0),
    ];
    let strip = [
        Point3::new(0.0, 4e-8, 0.0),
        Point3::new(1.0, 4e-8, 0.0),
        Point3::new(1.0, 6e-8, 0.0),
        Point3::new(0.0, 6e-8, 0.0),
    ];
    let rim = |from: Point3, to: Point3, weights: [f64; 2]| {
        Some(
            NurbsCurve::new(
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![from, to],
                weights.to_vec(),
            )
            .unwrap(),
        )
    };
    let rims = [
        rim(strip[0], strip[1], [1.0, 1.0]),
        None,
        rim(strip[2], strip[3], [1.00001, 1.0]),
        None,
    ];
    let mixed = [None, None, rims[2].clone(), None];
    let cases: [TrimCase; 5] = [
        ("thin trim", &thin, &[None, None, None, None], 1e-6),
        ("a line against a rational rim", &strip, &mixed, 1e-2),
        ("rational rims, 1e-2", &strip, &rims, 1e-2),
        ("rational rims, 1e-4", &strip, &rims, 1e-4),
        ("rational rims, 1e-6", &strip, &rims, 1e-6),
    ];
    for (name, corners, curves, deflection) in cases {
        let area = (corners[1] - corners[0]).length() * (corners[3] - corners[0]).length();
        let perimeter =
            2.0 * ((corners[1] - corners[0]).length() + (corners[3] - corners[0]).length());
        for backwards in [false, true] {
            for reversed in [false, true] {
                let label = format!("{name}, backwards {backwards}, reversed {reversed}");
                let (mesh, ladders) = counting(|| {
                    mesh_trim(
                        sheet.clone(),
                        corners,
                        curves,
                        backwards,
                        reversed,
                        deflection,
                    )
                });
                let sign = if reversed { -1.0 } else { 1.0 };
                let areas = signed_areas(&mesh);
                let (segments, length, most) = boundary(&mesh);
                println!(
                    "{label}: {} triangles, {segments} boundary segments, ladders {ladders}",
                    areas.len()
                );
                assert_eq!(ladders, 1, "{label}: not laddered");
                assert!(
                    areas.iter().all(|&a| a * sign > 0.0),
                    "{label}: a triangle faces the wrong way: {areas:?}"
                );
                let total: f64 = areas.iter().sum();
                assert!(
                    (total - sign * area).abs() < 1e-9 * area,
                    "{label}: area {total} of {area}"
                );
                assert!(
                    most <= 2 && (length - perimeter).abs() < 1e-12,
                    "{label}: boundary {length} of {perimeter}, an edge used {most} times"
                );
            }
        }
    }
}

/// The band `S(u, v) = (u, 7e-6 v, c u (1 − u) + 1.2e-7 u v)` with
/// `c = 1.95804e-4`, bounded by its two parabolic rims, at a deflection of
/// 1e-6: each rim's seven chords sag 9.99e-7, so the ladder's diagonal,
/// 1.2e-7 / 28 further off, passes the deflection (1.003e-6 off the band at
/// its middle). The face is meshed with every measured point (each
/// triangle's four-division barycentric grid) within the deflection of the
/// band, vertically against its closed form, every triangle facing +z and
/// the planform covered once. At 4e-6, where the coarser rims leave room
/// for the diagonal, the ladder is taken (the measurement declines only what
/// it must).
#[test]
fn rim_chord_error_is_counted_with_the_ladder_error() {
    let deflection = 1e-6;
    let c = 1.95804e-4;
    let width = 7e-6;
    let height = |x: f64, y: f64| c * x * (1.0 - x) + 1.2e-7 * x * (y / width);
    let rows = vec![
        vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, width, 0.0)],
        vec![
            Point3::new(0.5, 0.0, 0.5 * c),
            Point3::new(0.5, width, 0.5 * c + 0.6e-7),
        ],
        vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, width, 1.2e-7)],
    ];
    let surface = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        rows.clone(),
        vec![vec![1.0; 2]; 3],
    )
    .unwrap();
    let parabola = |poles: Vec<Point3>| {
        Some(NurbsCurve::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], poles, vec![1.0; 3]).unwrap())
    };
    let corners = [rows[0][0], rows[2][0], rows[2][1], rows[0][1]];
    let curves = [
        parabola(vec![rows[0][0], rows[1][0], rows[2][0]]),
        None,
        parabola(vec![rows[2][1], rows[1][1], rows[0][1]]),
        None,
    ];
    // At 1e-6 the rims' chord error leaves no room for the ladder's own; at
    // 4e-6 (fewer, coarser chords) it does, and the ladder is taken: the
    // measurement declines only what it must.
    for (deflection, laddered) in [(deflection, None), (4e-6, Some(true))] {
        let (mesh, ladders) =
            counting(|| mesh_trim(surface.clone(), &corners, &curves, false, false, deflection));
        let mut worst = 0.0_f64;
        for t in mesh.indices.chunks(3) {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            for i in 0..=4 {
                for j in 0..=4 - i {
                    let point = a + (b - a) * (f64::from(i) / 4.0) + (c - a) * (f64::from(j) / 4.0);
                    worst = worst.max((point.z() - height(point.x(), point.y())).abs());
                }
            }
        }
        let (_, _, most) = boundary(&mesh);
        let areas = signed_areas(&mesh);
        let total: f64 = areas.iter().sum();
        println!(
            "deflection {deflection:e}: {} triangles, worst {worst:e}, ladders {ladders}",
            areas.len()
        );
        assert!(
            !areas.is_empty() && most <= 2,
            "{deflection:e}: mesh: {most}"
        );
        assert!(
            areas.iter().all(|&a| a > 0.0),
            "{deflection:e}: a triangle faces the wrong way: {areas:?}"
        );
        // The rims' chords project onto the planform's straight sides, so the
        // mesh covers its 1 × 7e-6 planform exactly once.
        assert!(
            (total - width).abs() < 1e-9 * width,
            "{deflection:e}: planform area {total} of {width}"
        );
        assert!(
            worst <= deflection,
            "{deflection:e}: {worst:e} off the band"
        );
        if let Some(laddered) = laddered {
            assert_eq!(ladders == 1, laddered, "{deflection:e}: ladders {ladders}");
        }
    }
}
