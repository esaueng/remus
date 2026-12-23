//! Boundary normals and curvatures on setback fillets (the conformance
//! suite's `fillet-setbacks` and `fillet-setbacks-g2` families).
//!
//! The crease band once projected the query point onto every nearby edge
//! before asking whether the edge was sharp. On a setback fillet the
//! blend's own boundary edges are G1, and a point on the blend lies inside
//! the certified boxes of several of them; projecting onto one whose minimum
//! the edge search could not bound refused the whole batch ("could not bound
//! the trimmed edge minimum"), although no smooth edge can make a crease. The
//! band now reads the G1 test first. Each part is a box with one corner's
//! three edges set back and rounded, circular and curvature-continuous, at
//! the suite's dimensions and at unit scale; the queries sit on and just off
//! every freeform face of the blend and beside its smooth edges, and must
//! read the face's own normal and, where the foot is inside a face, its
//! curvatures.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal,
    missing_docs
)]

use remus_math::vec::{Point3, Vec3};
use remus_operations::distance::{nearest_boundary_curvatures, solid_boundary_normals};
use remus_operations::fillet::{fillet_setback, fillet_setback_g2};
use remus_operations::primitives::make_box;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// The three edges of the box meeting at `corner`.
fn edges_at(topo: &Topology, solid: SolidId, corner: Point3) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = topo.edge(id).unwrap();
            [e.start(), e.end()]
                .iter()
                .any(|&v| (topo.vertex(v).unwrap().point() - corner).length() < 1e-9)
        })
        .collect()
}

/// A box `size` from the origin with the three edges at its far corner set
/// back `setback` and rounded at `radius`, circular or G2.
fn part(size: [f64; 3], radius: f64, setback: f64, g2: bool) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
    let edges = edges_at(&topo, solid, Point3::new(size[0], size[1], size[2]));
    assert_eq!(edges.len(), 3);
    let result = if g2 {
        fillet_setback_g2(&mut topo, solid, &edges, radius, setback)
    } else {
        fillet_setback(&mut topo, solid, &edges, radius, setback)
    }
    .unwrap();
    (topo, result)
}

/// The outward unit normal of a freeform face at `(u, v)`.
fn outward(topo: &Topology, face: FaceId, u: f64, v: f64) -> Vec3 {
    let f = topo.face(face).unwrap();
    let FaceSurface::Nurbs(s) = f.surface() else {
        panic!("not a freeform face");
    };
    let n = s.normal(u, v).unwrap();
    if f.is_reversed() { -n } else { n }
}

/// Interior samples of every freeform face: the point, its outward normal.
fn blend_samples(topo: &Topology, solid: SolidId) -> Vec<(FaceId, Point3, Vec3)> {
    let mut samples = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Nurbs(s) = topo.face(face).unwrap().surface() else {
            continue;
        };
        let ((u0, u1), (v0, v1)) = (s.domain_u(), s.domain_v());
        for i in 1..4 {
            for j in 1..4 {
                let (a, b) = (f64::from(i) / 4.0, f64::from(j) / 4.0);
                let (u, v) = (u0 + a * (u1 - u0), v0 + b * (v1 - v0));
                let p = s.evaluate(u, v);
                // A patch's net can reach past its trim; keep the samples
                // that lie on the face itself.
                let on = remus_operations::distance::point_to_face(topo, p, face).unwrap();
                if on.distance <= 1e-9 {
                    samples.push((face, p, outward(topo, face, u, v)));
                }
            }
        }
    }
    assert!(!samples.is_empty(), "the blend has freeform faces");
    samples
}

fn assert_close(got: Vec3, want: Vec3, what: &str) {
    assert!(
        (got - want).length() < 1e-6,
        "{what}: {got:?} against {want:?}"
    );
}

/// Every freeform sample, on the face and 5e-7 off it either way (inside the
/// normal query's 1e-6 cutoff and a freeform patch's qualified reach),
/// reads its face's normal, and its curvatures as on the face.
fn check_blend(topo: &Topology, solid: SolidId) {
    let samples = blend_samples(topo, solid);
    // One batch, as the suite asks: each sample on the face and either side.
    let offsets = [0.0, 5e-7, -5e-7];
    let points: Vec<Point3> = samples
        .iter()
        .flat_map(|&(_, p, n)| offsets.map(|t| p + n * t))
        .collect();
    let normals = solid_boundary_normals(topo, &points, solid).unwrap();
    let curvatures = nearest_boundary_curvatures(topo, &points, solid).unwrap();
    for (i, &(face, p, n)) in samples.iter().enumerate() {
        let on = curvatures[3 * i].unwrap_or_else(|| panic!("no curvature at {p:?}"));
        for j in 3 * i..3 * i + 3 {
            let q = points[j];
            let got = normals[j].unwrap_or_else(|| panic!("crease on {face:?} at {q:?}"));
            assert_close(got, n, "normal");
            let got = curvatures[j].unwrap_or_else(|| panic!("no curvature at {q:?}"));
            for (a, b) in got.into_iter().zip(on) {
                assert!(
                    (a - b).abs() < 1e-4 * (1.0 + b.abs()),
                    "{q:?}: {got:?} vs {on:?}"
                );
            }
        }
    }
}

/// Beside every smooth edge of a freeform face, 5e-7 off its middle along the
/// shared normal, the normal is the one both faces share.
fn check_smooth_edges(topo: &Topology, solid: SolidId) {
    let map = edge_to_face_map(topo, solid).unwrap();
    let mut mids = Vec::new();
    let mut freeform_edges = 0;
    for edge in solid_edges(topo, solid).unwrap() {
        let Some(faces) = map.get(&edge.index()) else {
            continue;
        };
        let [a, b] = faces[..] else { continue };
        let freeform = |f: FaceId| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_));
        if !(freeform(a) || freeform(b))
            || !remus_operations::query::edge_is_g1(topo, edge, a, b).unwrap()
        {
            continue;
        }
        let e = topo.edge(edge).unwrap();
        let (start, end) = (
            topo.vertex(e.start()).unwrap().point(),
            topo.vertex(e.end()).unwrap().point(),
        );
        // Every edge the blend builds stores its trim.
        let Some((t0, t1)) = e.trim() else { continue };
        mids.push(
            e.curve()
                .evaluate_with_endpoints(t0.midpoint(t1), start, end),
        );
        freeform_edges += usize::from(matches!(e.curve(), EdgeCurve::NurbsCurve(_)));
    }
    assert!(freeform_edges > 0, "some smooth freeform edge is checked");
    // The shared normal, read from the faces at each edge itself.
    let shared: Vec<Vec3> = solid_boundary_normals(topo, &mids, solid)
        .unwrap()
        .into_iter()
        .zip(&mids)
        .map(|(n, mid)| n.unwrap_or_else(|| panic!("smooth edge at {mid:?} read as a crease")))
        .collect();
    let beside: Vec<Point3> = mids
        .iter()
        .zip(&shared)
        .flat_map(|(&mid, &n)| [mid + n * 5e-7, mid - n * 5e-7])
        .collect();
    let normals = solid_boundary_normals(topo, &beside, solid).unwrap();
    for (i, got) in normals.into_iter().enumerate() {
        let got = got.unwrap_or_else(|| panic!("crease beside a smooth edge at {:?}", beside[i]));
        assert_close(got, shared[i / 2], "beside a smooth edge");
    }
}

/// The suite's case (seed 37, `fillet-setbacks-0d0f9fbe047ce982`) and a
/// unit-scale part, circular and G2.
#[test]
fn setback_blends_read_their_own_normals_and_curvatures() {
    let suite = [15.079781899838805, 13.825723054062221, 17.873932739549396];
    for g2 in [false, true] {
        for (size, radius, setback) in [
            (suite, 1.456978385291909, 4.099613057690766),
            ([10.0, 10.0, 10.0], 1.0, 2.0),
        ] {
            let (topo, solid) = part(size, radius, setback, g2);
            check_blend(&topo, solid);
            check_smooth_edges(&topo, solid);
        }
    }
}
