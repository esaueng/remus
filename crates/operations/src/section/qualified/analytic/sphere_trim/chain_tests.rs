//! Shells holding several spheres, planes and cylinder walls at once, as
//! chained booleans leave them, against closed forms and an independent
//! chord integral of the operands' constructive geometry.
#![allow(clippy::unwrap_used, clippy::unreadable_literal)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use crate::primitives::{make_box, make_cylinder, make_sphere};
use crate::section::{solid_section_area, solid_section_curves};
use crate::transform::transform_solid;

#[derive(Clone, Copy)]
struct Frame {
    o: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
}

const fn at(o: [f64; 3]) -> Frame {
    Frame {
        o,
        x: [1., 0., 0.],
        y: [0., 1., 0.],
        z: [0., 0., 1.],
    }
}

// A box from the frame's origin out along its axes, a rod about the frame's
// z axis from its origin up by a height, a ball about the frame's origin.
#[derive(Clone, Copy)]
enum Prim {
    Box(Frame, [f64; 3]),
    Rod(Frame, f64, f64),
    Ball(Frame, f64),
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Step {
    Fuse,
    Common,
    Cut,
}
use Step::{Common, Cut, Fuse};

// `a` and `b` each fold their primitives left to right; the section is of
// `a ∩ b`.
struct Case {
    id: &'static str,
    plane: ([f64; 3], [f64; 3]),
    a: &'static [(Step, Prim)],
    b: &'static [(Step, Prim)],
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn p(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn exact(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> Option<SolidId> {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    match boolean_with_context(topo, op, a, b, &context) {
        Err(OperationsError::EmptyResult { .. }) => None,
        result => {
            let out = result.unwrap();
            assert!(matches!(out.quality, BooleanQuality::Exact));
            (!topo.is_empty_solid(out.solid)).then_some(out.solid)
        }
    }
}

fn make(topo: &mut Topology, prim: Prim) -> SolidId {
    let (solid, f) = match prim {
        Prim::Box(f, s) => (make_box(topo, s[0], s[1], s[2]).unwrap(), f),
        Prim::Rod(f, r, h) => (make_cylinder(topo, r, h).unwrap(), f),
        Prim::Ball(f, r) => (make_sphere(topo, r, 32).unwrap(), f),
    };
    let m = Mat4([
        [f.x[0], f.y[0], f.z[0], f.o[0]],
        [f.x[1], f.y[1], f.z[1], f.o[1]],
        [f.x[2], f.y[2], f.z[2], f.o[2]],
        [0., 0., 0., 1.],
    ]);
    transform_solid(topo, solid, &m).unwrap();
    solid
}

fn fold(topo: &mut Topology, chain: &[(Step, Prim)]) -> Option<SolidId> {
    let mut body = Some(make(topo, chain[0].1));
    for &(step, prim) in &chain[1..] {
        let tool = make(topo, prim);
        let op = match step {
            Fuse => BooleanOp::Fuse,
            Common => BooleanOp::Intersect,
            Cut => BooleanOp::Cut,
        };
        body = match (body, step) {
            (Some(b), _) => exact(topo, op, b, tool),
            (None, Fuse) => Some(tool),
            (None, Common | Cut) => None,
        };
    }
    body
}

fn sphere_carriers(topo: &Topology, body: SolidId) -> usize {
    let mut spheres: Vec<SphericalSurface> = Vec::new();
    for f in solid_faces(topo, body).unwrap() {
        if let FaceSurface::Sphere(s) = topo.face(f).unwrap().surface()
            && !spheres
                .iter()
                .any(|o| o.center() == s.center() && o.radius().to_bits() == s.radius().to_bits())
        {
            spheres.push(s.clone());
        }
    }
    spheres.len()
}

// Faces per carrier kind: plane, cylinder, sphere, other.
fn census(topo: &Topology, body: SolidId) -> [usize; 4] {
    let mut count = [0; 4];
    for f in solid_faces(topo, body).unwrap() {
        count[match topo.face(f).unwrap().surface() {
            FaceSurface::Plane { .. } => 0,
            FaceSurface::Cylinder(_) => 1,
            FaceSurface::Sphere(_) => 2,
            FaceSurface::Cone(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => 3,
        }] += 1;
    }
    count
}

// ---- The independent oracle: chords of the operands' constructive geometry.

// The material of a line `q + t d` in a primitive, as one interval of `t`.
fn interval(prim: Prim, q: Point3, d: Vec3) -> Option<(f64, f64)> {
    let slab = |lo: f64, hi: f64, w: f64, k: f64| -> Option<(f64, f64)> {
        if k == 0. {
            return (lo <= w && w <= hi).then_some((f64::NEG_INFINITY, f64::INFINITY));
        }
        let (a, b) = ((lo - w) / k, (hi - w) / k);
        Some((a.min(b), a.max(b)))
    };
    let meet = |a: Option<(f64, f64)>, b: Option<(f64, f64)>| {
        let (a, b) = (a?, b?);
        let m = (a.0.max(b.0), a.1.min(b.1));
        (m.0 < m.1).then_some(m)
    };
    match prim {
        Prim::Ball(f, r) => {
            let w = q - p(f.o);
            let b = w.dot(d);
            let disc = b * b - (w.dot(w) - r * r);
            (disc > 0.).then(|| (-b - disc.sqrt(), -b + disc.sqrt()))
        }
        Prim::Box(f, s) => {
            let w = q - p(f.o);
            let mut out = Some((f64::NEG_INFINITY, f64::INFINITY));
            for (axis, size) in [f.x, f.y, f.z].into_iter().zip(s) {
                let axis = v(axis);
                out = meet(out, slab(0., size, w.dot(axis), d.dot(axis)));
            }
            out
        }
        Prim::Rod(f, r, h) => {
            let k = v(f.z);
            let w = q - p(f.o);
            let wp = w - k * w.dot(k);
            let dp = d - k * d.dot(k);
            let (qa, qb, qc) = (dp.dot(dp), wp.dot(dp), wp.dot(wp) - r * r);
            let wall = if qa == 0. {
                (qc < 0.).then_some((f64::NEG_INFINITY, f64::INFINITY))
            } else {
                let disc = qb * qb - qa * qc;
                (disc > 0.).then(|| ((-qb - disc.sqrt()) / qa, (-qb + disc.sqrt()) / qa))
            };
            meet(wall, slab(0., h, w.dot(k), d.dot(k)))
        }
    }
}

type Set = Vec<(f64, f64)>;

fn combine(a: &Set, b: &Set, step: Step) -> Set {
    let mut cuts: Vec<f64> = a.iter().chain(b).flat_map(|&(x, y)| [x, y]).collect();
    cuts.sort_by(f64::total_cmp);
    let holds = |s: &Set, t: f64| s.iter().any(|&(x, y)| x < t && t < y);
    let mut out: Set = Vec::new();
    for w in cuts.windows(2) {
        if w[1] <= w[0] {
            continue;
        }
        let m = 0.5 * (w[0] + w[1]);
        let keep = match step {
            Fuse => holds(a, m) || holds(b, m),
            Common => holds(a, m) && holds(b, m),
            Cut => holds(a, m) && !holds(b, m),
        };
        if keep {
            match out.last_mut() {
                // Windows are consecutive, so a kept one meets the last.
                Some(last) if last.1 >= w[0] => last.1 = w[1],
                _ => out.push((w[0], w[1])),
            }
        }
    }
    out
}

fn chain_set(chain: &[(Step, Prim)], q: Point3, d: Vec3) -> Set {
    let mut set: Set = interval(chain[0].1, q, d).into_iter().collect();
    for &(step, prim) in &chain[1..] {
        let other: Set = interval(prim, q, d).into_iter().collect();
        set = combine(&set, &other, step);
    }
    set
}

// The section area of `a ∩ b` through `p0` across `n`, integrated from
// chord lengths along lines in the plane. Windows break wherever the
// presence or order of any primitive's chord ends changes; inside one the
// length is analytic, and `s = m - h cos t` absorbs the square-root ends.
fn chord_integral(a: &[(Step, Prim)], b: &[(Step, Prim)], p0: Point3, n: Vec3) -> f64 {
    chord_integral_at(a, b, p0, n, 40_000, 1e-10)
}

// Simpson's rule with Richardson's estimate, halving until each panel
// agrees within its share of `eps`: kinks and ends the grid
// missed are refined rather than smoothed over.
fn simpson(a: f64, b: f64, fa: f64, fm: f64, fb: f64) -> f64 {
    (b - a) / 6. * (fa + 4. * fm + fb)
}
#[allow(clippy::too_many_arguments)]
fn adapt(
    f: &dyn Fn(f64) -> f64,
    a: f64,
    b: f64,
    fa: f64,
    fm: f64,
    fb: f64,
    whole: f64,
    eps: f64,
    depth: u32,
) -> f64 {
    let m = 0.5 * (a + b);
    let (lm, rm) = (0.5 * (a + m), 0.5 * (m + b));
    let (flm, frm) = (f(lm), f(rm));
    let left = simpson(a, m, fa, flm, fm);
    let right = simpson(m, b, fm, frm, fb);
    let delta = left + right - whole;
    if depth == 0 || delta.abs() <= 15. * eps {
        return left + right + delta / 15.;
    }
    adapt(f, a, m, fa, flm, fm, left, 0.5 * eps, depth - 1)
        + adapt(f, m, b, fm, frm, fb, right, 0.5 * eps, depth - 1)
}

fn chord_integral_at(
    a: &[(Step, Prim)],
    b: &[(Step, Prim)],
    p0: Point3,
    n: Vec3,
    grid: u32,
    eps: f64,
) -> f64 {
    let n = n.normalize().unwrap();
    let helper = if n.x().abs() < 0.6 {
        Vec3::new(1., 0., 0.)
    } else {
        Vec3::new(0., 1., 0.)
    };
    let e1 = n.cross(helper).normalize().unwrap();
    let e2 = n.cross(e1);
    let prims: Vec<Prim> = a.iter().chain(b).map(|&(_, prim)| prim).collect();
    let line = |s: f64| p0 + e1 * s;
    let chord = |s: f64| {
        let q = line(s);
        let set = combine(&chain_set(a, q, e2), &chain_set(b, q, e2), Common);
        set.iter().map(|&(x, y)| y - x).sum::<f64>()
    };
    let order = |s: f64| {
        let q = line(s);
        let mut present = Vec::new();
        let mut ends = Vec::new();
        for (i, &prim) in prims.iter().enumerate() {
            let iv = interval(prim, q, e2);
            present.push(iv.is_some());
            if let Some((x, y)) = iv {
                ends.extend([(x, 2 * i), (y, 2 * i + 1)]);
            }
        }
        ends.sort_by(|x, y| x.0.total_cmp(&y.0));
        (present, ends.into_iter().map(|e| e.1).collect::<Vec<_>>())
    };
    let mut reach = 0_f64;
    for prim in &prims {
        let (o, size) = match *prim {
            Prim::Ball(f, r) => (p(f.o), r),
            Prim::Box(f, s) => (p(f.o), v(s).length()),
            Prim::Rod(f, r, h) => (p(f.o), r + h),
        };
        reach = reach.max((o - p0).length() + size);
    }
    let (lo, hi) = (-reach, reach);
    let at = |i: u32| lo + (hi - lo) * f64::from(i) / f64::from(grid);
    let mut cuts = vec![lo];
    let mut previous = order(lo);
    for i in 1..=grid {
        let here = order(at(i));
        if here != previous {
            let (mut x, mut y) = (at(i - 1), at(i));
            while (x + y) * 0.5 > x && (x + y) * 0.5 < y {
                let m = (x + y) * 0.5;
                if order(m) == previous {
                    x = m;
                } else {
                    y = m;
                }
            }
            cuts.push((x + y) * 0.5);
            previous = here;
        }
    }
    cuts.push(hi);
    let mut area = 0.;
    for window in cuts.windows(2) {
        let (x, y) = (window[0], window[1]);
        let f = |t: f64| chord((x + y) * 0.5 - (y - x) * 0.5 * t.cos()) * (y - x) * 0.5 * t.sin();
        let panels = 16;
        for i in 0..panels {
            let a = PI * f64::from(i) / f64::from(panels);
            let b = PI * f64::from(i + 1) / f64::from(panels);
            let (fa, fm, fb) = (f(a), f(0.5 * (a + b)), f(b));
            let whole = simpson(a, b, fa, fm, fb);
            area += adapt(&f, a, b, fa, fm, fb, whole, eps, 40);
        }
    }
    area
}

const X: Vec3 = Vec3::new(1., 0., 0.);
const Y: Vec3 = Vec3::new(0., 1., 0.);
const Z: Vec3 = Vec3::new(0., 0., 1.);
const O: Point3 = Point3::new(0., 0., 0.);

// The area through `p` across `n` and `-7 n`, its pieces on the plane and
// joined end to end.
fn assert_section(topo: &Topology, body: SolidId, p: Point3, n: Vec3, expected: f64, rel: f64) {
    let unit = n.normalize().unwrap();
    for direction in [n, -n * 7.] {
        let area = solid_section_area(topo, body, p, direction)
            .map_err(|e| format!("{e} at {p:?} {direction:?}"))
            .unwrap();
        assert!(
            (area - expected).abs() <= rel * expected.max(1.),
            "{area} against {expected}, {p:?} {direction:?}"
        );
        let pieces = solid_section_curves(topo, body, p, direction, 1e-3).unwrap();
        assert_eq!(pieces.is_empty(), expected == 0.);
        let mut ends = Vec::new();
        for piece in &pieces {
            assert!(piece.len() >= 2);
            for &q in piece {
                assert!((q - p).dot(unit).abs() < 1e-9, "{q:?} off the plane");
            }
            ends.extend([piece[0], *piece.last().unwrap()]);
        }
        for &end in &ends {
            let joined = ends
                .iter()
                .filter(|&&other| (end - other).length() < 1e-9)
                .count();
            assert_eq!(joined, 2, "{end:?} joins {joined} ends");
        }
    }
}

const CASES: [Case; 3] = [
    // random-chains-849e9ce8fa332c74 (seed 1)
    Case {
        id: "random-chains-849e9ce8fa332c74",
        plane: (
            [-2.030095890409047, -1.887485629866446, -1.2151835441727958],
            [0.8722790321486549, -0.4748624884902465, -0.1167686049358152],
        ),
        a: &[
            (
                Fuse,
                Prim::Ball(
                    at([-2.941669129127643, -2.9924393753218457, -1.0335976303899972]),
                    2.0478097500986063,
                ),
            ),
            (
                Fuse,
                Prim::Ball(
                    at([-0.4493697546385844, 2.722764611807678, 2.856758626356349]),
                    2.92198667634268,
                ),
            ),
            (
                Fuse,
                Prim::Ball(
                    at([1.9406749493033884, -2.74972254010022, 1.9692460085799581]),
                    3.1468268395608416,
                ),
            ),
        ],
        b: &[(
            Fuse,
            Prim::Ball(
                at([
                    -2.4447151681470274,
                    -1.8874856298664462,
                    -2.7229619744121702,
                ]),
                3.3740022665551823,
            ),
        )],
    },
    // long-chains-6eea07259355274b (seed 1)
    Case {
        id: "long-chains-6eea07259355274b",
        plane: (
            [10.722286002316103, 16.786200798456274, 12.293699096977665],
            [-0.6043154087077944, -0.2586930679268301, 0.7535786511074577],
        ),
        a: &[
            (Fuse, Prim::Box(at([0.0, 0.0, 0.0]), [20.0, 20.0, 20.0])),
            (
                Fuse,
                Prim::Rod(
                    at([19.743974178726795, 2.7992547229706166, 3.922754735098344]),
                    2.416797115579964,
                    4.833594231159928,
                ),
            ),
            (
                Fuse,
                Prim::Ball(
                    at([14.866480866980655, 2.6856623738092877, 2.7238055847487685]),
                    1.548655893220654,
                ),
            ),
            (
                Cut,
                Prim::Rod(
                    at([3.8974981375538253, 19.560468218035915, 2.2254551286684388]),
                    1.0626507934062799,
                    2.1253015868125598,
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([10.372477032519674, 10.167012041558959, 1.422529401686216]),
                    [1.388664806267954, 1.388664806267954, 1.3886648062679556],
                ),
            ),
            (
                Fuse,
                Prim::Rod(
                    at([3.6167624825466893, 2.1746951470480913, 9.217245066579007]),
                    1.041898507390454,
                    2.083797014780908,
                ),
            ),
            (
                Fuse,
                Prim::Ball(
                    at([11.41840166660258, 10.481069382644426, 10.3341125879387]),
                    2.4674297727892163,
                ),
            ),
            (
                Cut,
                Prim::Rod(
                    at([19.33460222429282, 9.325892677002237, 12.596201884946105]),
                    1.8444484485301378,
                    3.6888968970602756,
                ),
            ),
            (
                Fuse,
                Prim::Box(
                    at([9.168977693774817, 6.856682291211866, 9.559940087639253]),
                    [2.4497912984108936, 2.4497912984108936, 2.4497912984108936],
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([9.378993054412641, 11.147809112774446, 9.197964231745754]),
                    1.2310297679036726,
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([6.677733145179253, 15.630426443027137, 10.934634143459672]),
                    [1.099372768589653, 1.099372768589653, 1.099372768589653],
                ),
            ),
            (
                Fuse,
                Prim::Rod(
                    at([11.160855121903658, 18.901108138627166, 19.75854045743293]),
                    2.4144288682612003,
                    4.828857736522401,
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([9.484102810809418, 12.93508136781325, 6.293862078303616]),
                    2.0684064292577826,
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([10.166502350839774, 14.053676846476849, 13.096397091061966]),
                    [3.6108078237235297, 3.610807823723528, 3.6108078237235297],
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([12.025174485971377, -0.05674154170397361, 17.910051708908174]),
                    [2.5509919567056123, 2.5509919567056123, 2.5509919567056087],
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([8.043812523688745, 1.5589388244957183, -0.46694075529356205]),
                    [3.8694818949845775, 3.8694818949845784, 3.8694818949845784],
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([18.0116949577753, 8.485996786856004, 9.721827089815775]),
                    2.049484869589337,
                ),
            ),
            (
                Fuse,
                Prim::Ball(
                    at([0.6879947885213467, 0.33988261592200253, 3.7234390749894852]),
                    1.4041940781958997,
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([2.5896561513423566, 6.690752395864525, 6.0734839206040565]),
                    1.3276515168242644,
                ),
            ),
            (
                Cut,
                Prim::Rod(
                    at([9.236309200207272, 4.23352509335901, 19.208394342884052]),
                    1.4666904055766277,
                    2.9333808111532553,
                ),
            ),
        ],
        b: &[(
            Fuse,
            Prim::Box(
                Frame {
                    o: [-10.01423325536788, 12.256864590024184, 30.18131760475737],
                    x: [
                        0.99999200040222,
                        0.003992013932122475,
                        0.0002509110041695172,
                    ],
                    y: [0.0, 0.06272945345213743, -0.9980305685045905],
                    z: [
                        -0.003999891444311121,
                        0.9980225846614704,
                        0.06272895164174086,
                    ],
                },
                [40.0, 40.0, 40.0],
            ),
        )],
    },
    // long-chains-2128a45993a90bed (seed 37)
    Case {
        id: "long-chains-2128a45993a90bed",
        plane: (
            [9.930909959730334, 10.0, 10.0],
            [0.24162842266826878, 0.8774967829295253, 0.4142645305926854],
        ),
        a: &[
            (Fuse, Prim::Box(at([0.0, 0.0, 0.0]), [20.0, 20.0, 20.0])),
            (
                Cut,
                Prim::Ball(
                    at([17.685697683568634, 4.32716902027058, 15.96830666052567]),
                    0.6798625407509735,
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([12.414255683190554, 7.73288299065773, 0.1891364866188039]),
                    1.3513781133091007,
                ),
            ),
            (
                Fuse,
                Prim::Box(
                    at([8.130032033484808, 5.271362380269594, 6.5548556519543295]),
                    [1.230903107458719, 1.2309031074587171, 1.2309031074587171],
                ),
            ),
            (
                Cut,
                Prim::Rod(
                    at([3.2704604729955378, 16.605105681955862, 10.436996343171806]),
                    2.1244497793186223,
                    4.248899558637245,
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([12.174465918498479, 17.507983124117622, 5.9935860478434595]),
                    1.1421144916994999,
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([5.245788894485793, 15.404495226173294, 16.232404676936508]),
                    [4.5847181623348625, 4.584718162334864, 4.584718162334866],
                ),
            ),
            (
                Fuse,
                Prim::Ball(
                    at([9.71461130720112, 5.710443697837273, 1.883580777156042]),
                    0.9718648070612053,
                ),
            ),
            (
                Fuse,
                Prim::Ball(
                    at([1.1655693290242075, 7.589295923774253, 2.2528219485989998]),
                    1.30374940956354,
                ),
            ),
            (
                Fuse,
                Prim::Box(
                    at([1.4099776911067041, 5.8933006230341585, 14.832391426247034]),
                    [3.6907948753962954, 3.6907948753962954, 3.6907948753962945],
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([12.057545704428627, 9.952026442961204, 18.272050732058787]),
                    1.2292178487063028,
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([2.877912026635552, 4.730228426626786, 7.016718627932928]),
                    1.9282476160023274,
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([12.61355490724606, -0.4104050107289532, 14.540377478628223]),
                    [2.267922646353238, 2.267922646353239, 2.267922646353238],
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([2.868833975538238, 4.625179212260353, 11.34153274855871]),
                    [3.462703290264889, 3.462703290264889, 3.4627032902648907],
                ),
            ),
            (
                Cut,
                Prim::Ball(
                    at([7.968013018856162, 17.775158508087987, 7.498837292640901]),
                    1.6139504333575907,
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([6.609043494913307, 3.546169572870838, 6.101848925458972]),
                    [2.4394960803398256, 2.4394960803398256, 2.4394960803398256],
                ),
            ),
            (
                Cut,
                Prim::Box(
                    at([3.1861282342990274, 0.9014555857034874, 17.644489838086212]),
                    [4.474587172374319, 4.474587172374319, 4.474587172374321],
                ),
            ),
        ],
        b: &[(
            Fuse,
            Prim::Box(
                Frame {
                    o: [-8.30637668331383, 21.676968794669275, 28.213265201148968],
                    x: [0.8714641505414651, -0.4826364262211638, 0.08724857824346365],
                    y: [0.0, -0.17789161033421208, -0.9840500876341107],
                    z: [
                        0.49045920760145045,
                        0.8575643737103146,
                        -0.15502616108835743,
                    ],
                },
                [40.0, 40.0, 40.0],
            ),
        )],
    },
];

// Deterministic planes through points near `middle`.
fn planes(middle: Point3, reach: f64, count: usize) -> Vec<(Point3, Vec3)> {
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 53) as f64 * 2. - 1.
    };
    (0..count)
        .map(|_| {
            let n = Vec3::new(next(), next(), next());
            let p = middle + Vec3::new(next(), next(), next()) * reach;
            (p, n)
        })
        .collect()
}

// The area common to two discs whose centres lie `d` apart.
fn lens(r1: f64, r2: f64, d: f64) -> f64 {
    if d >= r1 + r2 {
        return 0.;
    }
    if d <= (r1 - r2).abs() {
        return PI * r1.min(r2).powi(2);
    }
    let a = ((d * d + r1 * r1 - r2 * r2) / (2. * d * r1)).acos();
    let b = ((d * d + r2 * r2 - r1 * r1) / (2. * d * r2)).acos();
    let k = ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    r1 * r1 * a + r2 * r2 * b - 0.5 * k
}

// The sections of balls `(centre, radius)` by a plane, as discs in it, and
// the area of their union where no three of them meet.
fn discs_union(balls: &[(Point3, f64)], o: Point3, n: Vec3) -> f64 {
    let n = n.normalize().unwrap();
    let discs: Vec<(Point3, f64)> = balls
        .iter()
        .filter_map(|&(c, r)| {
            let h = (c - o).dot(n);
            (h.abs() < r).then(|| (c - n * h, (r * r - h * h).sqrt()))
        })
        .collect();
    let meets = |i: usize, j: usize| {
        let (a, b) = (discs[i], discs[j]);
        (a.0 - b.0).length() < a.1 + b.1
    };
    let mut area = 0.;
    for i in 0..discs.len() {
        area += PI * discs[i].1 * discs[i].1;
        for j in i + 1..discs.len() {
            for k in j + 1..discs.len() {
                assert!(!(meets(i, j) && meets(j, k) && meets(i, k)));
            }
            area -= lens(discs[i].1, discs[j].1, (discs[i].0 - discs[j].0).length());
        }
    }
    area
}

fn ball(c: [f64; 3], r: f64) -> (Step, Prim) {
    (Fuse, Prim::Ball(at(c), r))
}

fn build(topo: &mut Topology, a: &[(Step, Prim)], b: &[(Step, Prim)]) -> SolidId {
    let a = fold(topo, a).unwrap();
    let b = fold(topo, b).unwrap();
    exact(topo, BooleanOp::Intersect, a, b).unwrap()
}

const SPACE: [(Step, Prim); 1] = [(Fuse, Prim::Box(at([-20., -20., -20.]), [40., 40., 40.]))];

#[test]
fn conformance_chains_cut_through_several_spheres() {
    for (case, carriers) in CASES.iter().zip([3, 1, 5]) {
        let mut topo = Topology::new();
        let body = build(&mut topo, case.a, case.b);
        let [planar, walls, ..] = census(&topo, body);
        assert_eq!(sphere_carriers(&topo, body), carriers, "{}", case.id);
        // The single carrier case must also exercise both trim families.
        assert!(
            sphere_carriers(&topo, body) > 2 || (planar > 0 && walls > 0),
            "{}",
            case.id
        );
        let (o, n) = (p(case.plane.0), v(case.plane.1));
        let mut cuts = vec![(o, n)];
        cuts.extend(planes(o, 0.8, 1));
        for (q, m) in cuts {
            let expected = chord_integral(case.a, case.b, q, m);
            assert_section(&topo, body, q, m, expected, 1e-9);
        }
    }
}

// Balls stacked nearly along z, so each rim between two of them stays clear
// of both balls' equators, which the exact boolean needs.
const ROW: [([f64; 3], f64); 3] = [
    ([0., 0., 0.], 2.),
    ([0.11, -0.07, 2.95], 1.9),
    ([-0.06, 0.09, 5.85], 2.1),
];

// Each ball's centre and radius, and the chain fusing them.
type Balls = (Vec<(Point3, f64)>, Vec<(Step, Prim)>);

fn balls(row: &[([f64; 3], f64)]) -> Balls {
    (
        row.iter().map(|&(c, r)| (p(c), r)).collect(),
        row.iter().map(|&(c, r)| ball(c, r)).collect(),
    )
}

#[test]
fn three_balls_in_a_row_against_closed_forms() {
    let (spheres, a) = balls(&ROW);
    let mut topo = Topology::new();
    let body = build(&mut topo, &a, &SPACE);
    assert_eq!(sphere_carriers(&topo, body), 3);
    let [planar, walls, _, other] = census(&topo, body);
    assert_eq!([planar, walls, other], [0, 0, 0]);
    for (q, m) in [
        (O + Z * 0.3, Z),
        (O - Z * 1.7, Z),
        (O + Z * 1.4, Vec3::new(0.2, 0.3, 1.)),
        (O + Z * 4. - Y * 0.5, Vec3::new(-0.1, 1., 0.25)),
        (O + Z * 1.85, Vec3::new(0.05, -0.02, 1.)),
        (O + X * 0.4, X),
        (O + Z * 4.6, Vec3::new(0.1, -0.05, 1.)),
        (O + Z * 7.2, Z),
    ] {
        assert_section(&topo, body, q, m, discs_union(&spheres, q, m), 1e-11);
    }
    for (q, m) in planes(O + Z * 3., 1.2, 4) {
        assert_section(&topo, body, q, m, chord_integral(&a, &SPACE, q, m), 1e-9);
    }
}

#[test]
fn a_cut_along_a_shared_rim_is_exact_or_refused() {
    let (spheres, a) = balls(&ROW[..2]);
    let mut topo = Topology::new();
    let body = build(&mut topo, &a, &SPACE);
    // The rim of two balls lies in their radical plane.
    let (c1, r1) = spheres[0];
    let (c2, r2) = spheres[1];
    let axis = c2 - c1;
    let d = axis.length();
    let n = axis * (1. / d);
    let on = c1 + n * ((d * d + r1 * r1 - r2 * r2) / (2. * d));
    let near = on + n * 1e-9;
    assert_section(&topo, body, near, n, discs_union(&spheres, near, n), 1e-9);
    for (q, m) in [(on, n), (on, -n)] {
        let expected = discs_union(&spheres, q, m);
        if let Ok(area) = solid_section_area(&topo, body, q, m) {
            assert!(
                (area - expected).abs() <= 1e-9 * expected,
                "{area} {expected}"
            );
        }
    }
}

#[test]
fn fused_balls_on_a_flat_against_closed_forms() {
    let floor = -1.2;
    let (spheres, a) = balls(&ROW[..2]);
    let b = [(Fuse, Prim::Box(at([-10., -10., floor]), [20., 20., 20.]))];
    let mut topo = Topology::new();
    let body = build(&mut topo, &a, &b);
    assert_eq!(sphere_carriers(&topo, body), 2);
    assert!(census(&topo, body)[0] > 0);
    let near = Z + X * 1e-13;
    let base = O + Z * floor;
    for n in [near, -near] {
        assert!(matches!(
            solid_section_area(&topo, body, base, n),
            Err(OperationsError::Unsupported { .. })
        ));
        assert!(matches!(
            solid_section_curves(&topo, body, base, n, 1e-3),
            Err(OperationsError::Unsupported { .. })
        ));
    }
    // Cut transversely through an actual break in the floor rim.
    let corner = remus_topology::explorer::solid_vertices(&topo, body)
        .unwrap()
        .into_iter()
        .map(|id| topo.vertex(id).unwrap().point())
        .find(|p| (p.z() - floor).abs() < 1e-10)
        .unwrap();
    let normal = Z.cross(corner - base).normalize().unwrap();
    // Distinct stored edges can round their endpoints independently.
    // CarrierTrim::crossings refuses a root at a real edge end. The cuts
    // just to either side must still close, with no lost or doubled arcs.
    for n in [normal, -normal] {
        assert!(matches!(
            solid_section_area(&topo, body, corner, n),
            Err(OperationsError::Unsupported { .. })
        ));
        assert!(matches!(
            solid_section_curves(&topo, body, corner, n, 1e-3),
            Err(OperationsError::Unsupported { .. })
        ));
        let q = corner + n * 1e-5;
        assert_section(
            &topo,
            body,
            q,
            normal,
            chord_integral(&a, &b, q, normal),
            1e-9,
        );
    }
    for z in [-0.9, 0.6, 1.6, 3.4] {
        let q = O + Z * z;
        assert_section(&topo, body, q, Z, discs_union(&spheres, q, Z), 1e-11);
    }
    for (q, m) in planes(O + Z * 1.5, 0.8, 5) {
        assert_section(&topo, body, q, m, chord_integral(&a, &b, q, m), 1e-9);
    }
}

#[test]
fn dent_of_two_balls_in_a_block_reads_reversed_patches() {
    let (r, d, top) = (2., 1.2, 5.);
    let a = [
        (Fuse, Prim::Box(at([-5., -5., -5.]), [10., 10., 10.])),
        (Cut, Prim::Ball(at([-d, 0., top]), r)),
        (Cut, Prim::Ball(at([d, 0., top]), r)),
    ];
    let mut topo = Topology::new();
    let body = build(&mut topo, &a, &SPACE);
    assert_eq!(sphere_carriers(&topo, body), 2);
    assert!(
        solid_faces(&topo, body)
            .unwrap()
            .iter()
            .any(|&f| topo.face(f).unwrap().is_reversed())
    );
    for z in [3.2, 4.1, 4.9] {
        let rho = (r * r - (z - top) * (z - top)).sqrt();
        let expected = 100. - (2. * PI * rho * rho - lens(rho, rho, 2. * d));
        assert_section(&topo, body, O + Z * z, Z, expected, 1e-11);
    }
    for (q, m) in planes(O + Z * 4., 0.8, 5) {
        assert_section(&topo, body, q, m, chord_integral(&a, &SPACE, q, m), 1e-9);
    }
}

#[test]
fn sealed_cavity_of_three_balls() {
    let row = [
        ([-0.05, 0.07, -2.5], 1.5),
        ([0.06, -0.04, 0.03], 1.45),
        ([0.04, 0.05, 2.45], 1.55),
    ];
    let (spheres, cavity) = balls(&row);
    let mut a = vec![(Fuse, Prim::Box(at([-6., -6., -6.]), [12., 12., 12.]))];
    a.extend(cavity.iter().map(|&(_, prim)| (Cut, prim)));
    let mut topo = Topology::new();
    let body = build(&mut topo, &a, &SPACE);
    let solid = topo.solid(body).unwrap();
    assert_eq!(solid.inner_shells().len(), 1);
    assert_eq!(sphere_carriers(&topo, body), 3);
    for (q, m) in [
        (O + Z * 0.4, Z),
        (O - Z * 1.2, Vec3::new(0.1, -0.2, 1.)),
        (O + Y * 0.3, Vec3::new(0.05, 1., 0.1)),
    ] {
        let unit = m.normalize().unwrap();
        // The block's own section by these planes, from the oracle; the
        // cavity's discs in closed form.
        let block = chord_integral(&a[..1], &SPACE, q, m);
        assert_section(
            &topo,
            body,
            q,
            unit,
            block - discs_union(&spheres, q, m),
            1e-9,
        );
    }
}

#[test]
fn moved_and_turned_chain_reads_the_same_section() {
    let (_, a) = balls(&ROW);
    let b = [(Fuse, Prim::Box(at([-10., -10., -1.2]), [20., 20., 20.]))];
    let mut topo = Topology::new();
    let body = build(&mut topo, &a, &b);
    let motion = Mat4::translation(1e3, -2e3, 5e2) * Mat4::rotation_x(0.7) * Mat4::rotation_z(-0.3);
    transform_solid(&mut topo, body, &motion).unwrap();
    for (q, m) in planes(O + Z * 2.5, 0.8, 4) {
        let expected = chord_integral(&a, &b, q, m);
        let moved = motion.mul_point(q);
        let turned = motion.mul_point(O + m) - motion.mul_point(O);
        assert_section(&topo, body, moved, turned, expected, 1e-8);
    }
}

#[test]
fn broken_chained_shells_are_refused() {
    let (_, a) = balls(&ROW);
    let mut topo = Topology::new();
    let body = build(&mut topo, &a, &SPACE);
    let (q, m) = (O + Z * 0.3, Vec3::new(0.2, 0.3, 1.));
    assert!(solid_section_area(&topo, body, q, m).unwrap() > 0.);
    let faces = solid_faces(&topo, body).unwrap();
    for &face in &faces {
        let mut broken = topo.clone();
        let flipped = !broken.face(face).unwrap().is_reversed();
        broken.face_mut(face).unwrap().set_reversed(flipped);
        assert!(solid_section_area(&broken, body, q, m).is_err());
        assert!(solid_section_curves(&broken, body, q, m, 1e-3).is_err());
        // A patch on a slightly larger sphere about the same centre.
        let mut broken = topo.clone();
        let FaceSurface::Sphere(s) = broken.face(face).unwrap().surface().clone() else {
            continue;
        };
        let larger = SphericalSurface::new(s.center(), s.radius() + 1e-4).unwrap();
        broken
            .face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Sphere(larger));
        assert!(solid_section_area(&broken, body, q, m).is_err());
    }
}
