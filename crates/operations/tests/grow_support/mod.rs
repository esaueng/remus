//! What the `grow_solid` tests share: planar boundary pieces with their exact
//! distance, and the checks of a grown solid against the distance to its
//! source. Nothing here reads the construction under test.
#![allow(dead_code, clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::{measure, offset_v2};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

/// A boundary piece of a planar region, material on its left.
#[derive(Clone, Copy, Debug)]
pub enum Side {
    Line([f64; 2], [f64; 2]),
    /// Centre, radius, start angle, sweep.
    Arc([f64; 2], f64, f64, f64),
}

impl Side {
    pub fn at(&self, t: f64) -> [f64; 2] {
        match *self {
            Self::Line(a, b) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t],
            Self::Arc(c, r, from, sweep) => {
                let (s, k) = (from + sweep * t).sin_cos();
                [c[0] + r * k, c[1] + r * s]
            }
        }
    }

    pub fn scaled(&self, k: f64) -> Self {
        let s = |p: [f64; 2]| [p[0] * k, p[1] * k];
        match *self {
            Self::Line(a, b) => Self::Line(s(a), s(b)),
            Self::Arc(c, r, from, sweep) => Self::Arc(s(c), r * k, from, sweep),
        }
    }

    pub fn distance(&self, p: [f64; 2]) -> f64 {
        let to = |q: [f64; 2]| (p[0] - q[0]).hypot(p[1] - q[1]);
        match *self {
            Self::Line(a, b) => {
                let (u, v) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
                let t = (u[0] * v[0] + u[1] * v[1]) / (u[0] * u[0] + u[1] * u[1]);
                to(self.at(t.clamp(0.0, 1.0)))
            }
            Self::Arc(c, r, from, sweep) => {
                let angle = (p[1] - c[1]).atan2(p[0] - c[0]);
                let turn = ((angle - from) * sweep.signum()).rem_euclid(TAU);
                if turn <= sweep.abs() {
                    (to(c) - r).abs()
                } else {
                    to(self.at(0.0)).min(to(self.at(1.0)))
                }
            }
        }
    }

    /// Whether a ray from `p` towards `+x` crosses the piece an odd number of
    /// times.
    fn crossed(&self, p: [f64; 2]) -> bool {
        match *self {
            Self::Line(a, b) => {
                (a[1] > p[1]) != (b[1] > p[1])
                    && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
            }
            Self::Arc(c, r, from, sweep) => {
                let s = (p[1] - c[1]) / r;
                if s.abs() >= 1.0 {
                    return false;
                }
                let odd = [s.asin(), std::f64::consts::PI - s.asin()]
                    .into_iter()
                    .filter(|a| {
                        ((a - from) * sweep.signum()).rem_euclid(TAU) < sweep.abs()
                            && c[0] + r * a.cos() > p[0]
                    })
                    .count();
                odd == 1
            }
        }
    }
}

/// Distance from `p` to the region `sides` bound; zero inside.
pub fn region_distance(sides: &[Side], p: [f64; 2]) -> f64 {
    if sides.iter().filter(|s| s.crossed(p)).count() % 2 == 1 {
        return 0.0;
    }
    sides
        .iter()
        .map(|s| s.distance(p))
        .fold(f64::INFINITY, f64::min)
}

/// A closed wire through `sides`, carried into space by `lift`; `normal` is
/// the direction the plane is seen from.
pub fn wire(
    topo: &mut Topology,
    sides: &[Side],
    lift: &dyn Fn([f64; 2]) -> Point3,
    normal: Vec3,
) -> WireId {
    let n = sides.len();
    let vertices: Vec<_> = sides
        .iter()
        .map(|s| topo.add_vertex(Vertex::new(lift(s.at(0.0)), 1e-7)))
        .collect();
    let mut uses = Vec::new();
    for (i, side) in sides.iter().enumerate() {
        let (a, b) = (vertices[i], vertices[(i + 1) % n]);
        match *side {
            Side::Line(..) => {
                let edge = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
                uses.push(OrientedEdge::new(edge, true));
            }
            Side::Arc(c, r, from, sweep) => {
                let u = (lift([1.0, 0.0]) - lift([0.0, 0.0])).normalize().unwrap();
                let circle = Circle3D::new_with_ref(lift(c), normal, r, u).unwrap();
                let ccw = sweep > 0.0;
                let (s, e, t) = if ccw {
                    (a, b, (from, from + sweep))
                } else {
                    (b, a, (from + sweep, from))
                };
                let mut edge = Edge::new(s, e, EdgeCurve::Circle(circle));
                edge.set_trim(Some(t));
                uses.push(OrientedEdge::new(topo.add_edge(edge), ccw));
            }
        }
    }
    topo.add_wire(Wire::new(uses, true).unwrap())
}

pub fn volume(topo: &Topology, solid: SolidId) -> f64 {
    measure::mass_properties(topo, solid).unwrap().mass
}

pub fn assert_close(measured: f64, expected: f64, relative: f64) {
    assert!(
        (measured - expected).abs() <= relative * expected.abs(),
        "{measured} vs {expected}"
    );
}

/// Closed, consistently wound display mesh, its volume near the solid's.
pub fn assert_watertight(topo: &Topology, solid: SolidId, deflection: f64) {
    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
    let origin = mesh.positions[mesh.indices[0] as usize];
    let mut directed: BTreeMap<(u32, u32), (i32, i32)> = BTreeMap::new();
    // Weld by position: the mesh repeats a vertex per face.
    let grid = 1e-4 * deflection;
    let mut ids: BTreeMap<[i64; 3], u32> = BTreeMap::new();
    let welded: Vec<u32> = mesh
        .positions
        .iter()
        .map(|p| {
            let v = *p - origin;
            let key = [v.x(), v.y(), v.z()].map(|c| (c / grid).round() as i64);
            // A coordinate on a cell's border may round either way.
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(&id) = ids.get(&[key[0] + dx, key[1] + dy, key[2] + dz]) {
                            return id;
                        }
                    }
                }
            }
            let id = u32::try_from(ids.len()).unwrap();
            ids.insert(key, id);
            id
        })
        .collect();
    let mut enclosed = 0.0;
    for tri in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [tri[0], tri[1], tri[2]].map(|i| mesh.positions[i as usize] - origin);
        enclosed += a.dot(b.cross(c)) / 6.0;
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            let (a, b) = (welded[a as usize], welded[b as usize]);
            if a < b {
                directed.entry((a, b)).or_default().0 += 1;
            } else if b < a {
                directed.entry((b, a)).or_default().1 += 1;
            }
        }
    }
    let bad = directed.values().filter(|&&n| n != (1, 1)).count();
    assert_eq!(bad, 0, "{bad} of {} mesh edges not paired", directed.len());
    let area = measure::solid_surface_area(topo, solid, deflection).unwrap();
    let v = volume(topo, solid);
    assert!(
        (enclosed - v).abs() <= 1.5 * deflection * area,
        "mesh {enclosed} vs {v}"
    );
}

/// The source of a growth: its distance function and box in its own frame,
/// and where it stands.
pub struct Oracle<'a> {
    pub distance: &'a dyn Fn(Point3) -> f64,
    pub low: Point3,
    pub high: Point3,
    pub placement: Mat4,
}

/// Grow `source` and hold the result to its distance function, validation,
/// a closed mesh, `volume` (relative) and an area equal to the volume's rate
/// of change with the distance. The source must come out unchanged.
pub fn check_growth(
    topo: &mut Topology,
    source: SolidId,
    d: f64,
    oracle: &Oracle<'_>,
    (expected, relative): (f64, f64),
) -> SolidId {
    let before = volume(topo, source);
    let faces_before = solid_faces(topo, source).unwrap();
    let (solids, shells) = (topo.num_solids(), topo.num_shells());
    let grown = offset_v2::grow_solid(topo, source, d).unwrap_or_else(|e| panic!("by {d}: {e}"));
    assert_eq!(topo.num_solids(), solids + 1);
    assert_eq!(topo.num_shells(), shells + 1);
    assert_eq!(solid_faces(topo, source).unwrap(), faces_before);
    assert_close(volume(topo, source), before, 1e-12);

    let report = remus_operations::validate::validate_solid(topo, grown).unwrap();
    assert!(report.is_valid(), "by {d}: {:?}", report.issues);
    let measured = volume(topo, grown);
    assert_close(measured, expected, relative);

    // A parallel surface sweeps volume at the rate of its area.
    let e = 1e-4 * d;
    let mut scratch = topo.clone();
    let mut at = |d: f64| {
        let grown = offset_v2::grow_solid(&mut scratch, source, d).unwrap();
        volume(&scratch, grown)
    };
    let rate = (at(d + e) - at(d - e)) / (2.0 * e);
    let area = measure::solid_surface_area(topo, grown, 1e-3 * d).unwrap();
    assert_close(area, rate, 3e-7);

    // Material exactly where the distance says, up to the boundary.
    let (mut points, mut inside) = (Vec::new(), Vec::new());
    let extent = oracle.high - oracle.low;
    let mut near = 0;
    for i in 0..4000 {
        // A low-discrepancy walk of the box grown by 1.2 d.
        let f = |a: f64| (0.5 + a * f64::from(i)).fract();
        let along = |lo: f64, size: f64, a: f64| lo - 1.2 * d + (size + 2.4 * d) * f(a);
        let p = Point3::new(
            along(oracle.low.x(), extent.x(), 0.819_172_513_396_164_4),
            along(oracle.low.y(), extent.y(), 0.671_043_606_703_789_2),
            along(oracle.low.z(), extent.z(), 0.549_700_477_901_970_3),
        );
        let gap = (oracle.distance)(p) - d;
        // Keep every point near the grown boundary and some of the rest.
        if gap.abs() < 1e-3 * d || (gap.abs() > 0.2 * d && i % 8 != 0) {
            continue;
        }
        near += usize::from(gap.abs() <= 0.2 * d);
        points.push(oracle.placement.mul_point(p));
        inside.push(gap < 0.0);
    }
    assert!(near > 25 && inside.contains(&true) && inside.contains(&false));
    let got = classify_points(topo, grown, &points, 1e-4 * d, 1e-7).unwrap();
    for ((p, class), &inside) in points.iter().zip(&got).zip(&inside) {
        let expected = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(*class, expected, "by {d} at {p:?}");
    }
    assert_watertight(topo, grown, 0.02 * d);
    grown
}

/// `grow_solid` must refuse, leaving the source and the arena's live bodies
/// as they were.
pub fn assert_refused(topo: &mut Topology, source: SolidId, d: f64) -> String {
    let before = volume(topo, source);
    let faces = solid_faces(topo, source).unwrap();
    let counts = |t: &Topology| (t.num_solids(), t.num_shells(), t.num_faces());
    let live = counts(topo);
    let error = offset_v2::grow_solid(topo, source, d)
        .err()
        .unwrap_or_else(|| panic!("growth by {d} must refuse"));
    assert_eq!(counts(topo), live);
    assert_eq!(solid_faces(topo, source).unwrap(), faces);
    assert_close(volume(topo, source), before, 1e-12);
    error.to_string()
}
