//! `loft_through` with sections that are all one profile. There the loft has
//! one answer, the prism of the profile: volume `A h`, area `P h + 2 A`,
//! wherever each section's loops start, whichever way they run, however they
//! are cut and in whatever order the holes are listed.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::slice::from_ref;

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_operations::loft::loft_through;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

type P2 = [f64; 2];

/// One edge of a flat outline, run in its own direction.
#[derive(Clone, Debug)]
enum Seg {
    Line(P2, P2),
    /// Centre, radius, first angle, sweep.
    Arc(P2, f64, f64, f64),
    /// An arc of the ellipse about the origin with these half axes.
    Oval(P2, f64, f64),
    /// The same arc as one rational quadratic piece.
    Conic(P2, f64, f64),
    /// A span of the cubic with these poles over `[0, 1]`.
    Cubic([P2; 4], f64, f64),
}

use Seg::{Arc, Conic, Cubic, Line, Oval};

fn lerp(a: P2, b: P2, t: f64) -> P2 {
    [0, 1].map(|i| a[i] + (b[i] - a[i]) * t)
}

fn cubic(p: &[P2; 4], t: f64) -> P2 {
    let q = [0, 1, 2].map(|i| lerp(p[i], p[i + 1], t));
    let r = [0, 1].map(|i| lerp(q[i], q[i + 1], t));
    lerp(r[0], r[1], t)
}

impl Seg {
    fn at(&self, s: f64) -> P2 {
        match self {
            Line(a, b) => lerp(*a, *b, s),
            Arc(c, r, from, sweep) => {
                let t = from + sweep * s;
                [c[0] + r * t.cos(), c[1] + r * t.sin()]
            }
            Oval(axes, from, sweep) | Conic(axes, from, sweep) => {
                let t = from + sweep * s;
                [axes[0] * t.cos(), axes[1] * t.sin()]
            }
            Cubic(p, a, b) => cubic(p, a + (b - a) * s),
        }
    }

    /// The part between two shares of the way.
    fn part(&self, s: f64, t: f64) -> Self {
        match self {
            Line(..) => Line(self.at(s), self.at(t)),
            Arc(c, r, from, sweep) => Arc(*c, *r, from + sweep * s, sweep * (t - s)),
            Oval(axes, from, sweep) => Oval(*axes, from + sweep * s, sweep * (t - s)),
            Conic(axes, from, sweep) => Conic(*axes, from + sweep * s, sweep * (t - s)),
            Cubic(p, a, b) => Cubic(*p, a + (b - a) * s, a + (b - a) * t),
        }
    }
}

/// How a section writes its loops down.
#[derive(Clone, Copy, Debug, Default)]
struct Written {
    /// The edge the loop starts with.
    first: usize,
    /// Every edge is cut in this many uneven parts, less one.
    cuts: usize,
    /// The loop runs the other way, its edges used against themselves.
    backwards: bool,
    /// Holes in the other order.
    swapped: bool,
}

/// A frame in space: origin, two flat axes and a scale.
#[derive(Clone, Copy)]
struct Frame {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    scale: f64,
}

impl Frame {
    fn flat() -> Self {
        Self {
            origin: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            scale: 1.0,
        }
    }

    fn turned(origin: Point3, scale: f64) -> Self {
        let n = Vec3::new(2.0, -1.0, 3.0).normalize().unwrap();
        let x = n.cross(Vec3::new(0.3, 1.0, 0.2)).normalize().unwrap();
        Self {
            origin,
            x,
            y: n.cross(x),
            scale,
        }
    }

    fn all() -> [Self; 5] {
        [
            Self::flat(),
            Self::turned(Point3::new(1.0, 2.0, 3.0), 1.0),
            Self::turned(Point3::new(3e4, -2e4, 1e4), 1.0),
            Self::turned(Point3::new(0.0, 0.0, 0.0), 1e-2),
            Self::turned(Point3::new(-50.0, 0.0, 7.0), 1e2),
        ]
    }

    fn normal(&self) -> Vec3 {
        self.x.cross(self.y)
    }

    fn at(&self, p: P2, height: f64) -> Point3 {
        self.origin + (self.x * p[0] + self.y * p[1] + self.normal() * height) * self.scale
    }

    fn curve(&self, seg: &Seg, h: f64) -> (EdgeCurve, Option<(f64, f64)>) {
        let n = self.normal();
        match seg {
            Line(..) => (EdgeCurve::Line, None),
            Arc(c, r, from, sweep) => {
                let up = if *sweep > 0.0 { 1.0 } else { -1.0 };
                let circle = Circle3D::with_axes(
                    self.at(*c, h),
                    n * up,
                    r * self.scale,
                    self.x,
                    self.y * up,
                );
                let trim = (from * up, (from + sweep) * up);
                (EdgeCurve::Circle(circle.unwrap()), Some(trim))
            }
            Oval(axes, from, sweep) => {
                let ellipse = Ellipse3D::with_axes(
                    self.at([0.0, 0.0], h),
                    n,
                    axes[0] * self.scale,
                    axes[1] * self.scale,
                    self.x,
                    self.y,
                );
                let trim = (*from, from + sweep);
                (EdgeCurve::Ellipse(ellipse.unwrap()), Some(trim))
            }
            Conic(axes, from, sweep) => {
                let (half, middle) = (0.5 * sweep, from + 0.5 * sweep);
                let tip = [
                    axes[0] * middle.cos() / half.cos(),
                    axes[1] * middle.sin() / half.cos(),
                ];
                let poles = [seg.at(0.0), tip, seg.at(1.0)].map(|p| self.at(p, h));
                let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
                let weights = vec![1.0, half.cos(), 1.0];
                let curve = NurbsCurve::new(2, knots, poles.to_vec(), weights).unwrap();
                (EdgeCurve::NurbsCurve(curve), Some((0.0, 1.0)))
            }
            Cubic(p, a, b) => {
                let knots = [[0.0; 4], [1.0; 4]].concat();
                let poles = p.map(|p| self.at(p, h)).to_vec();
                let curve = NurbsCurve::new(3, knots, poles, vec![1.0; 4]).unwrap();
                (EdgeCurve::NurbsCurve(curve), Some((*a, *b)))
            }
        }
    }

    fn draw(&self, topo: &mut Topology, segs: &[Seg], h: f64, written: Written) -> WireId {
        let mut segs: Vec<Seg> = segs
            .iter()
            .flat_map(|seg| {
                let shares = (0..=written.cuts + 1).map(|i| {
                    let s = i as f64 / (written.cuts + 1) as f64;
                    s * (0.6 + 0.4 * s)
                });
                let shares: Vec<f64> = shares.collect();
                let parts = shares.windows(2).map(|w| seg.part(w[0], w[1]));
                parts.collect::<Vec<_>>()
            })
            .collect();
        let n = segs.len();
        segs.rotate_left(written.first % n);
        let corners: Vec<_> = segs
            .iter()
            .map(|seg| topo.add_vertex(Vertex::new(self.at(seg.at(0.0), h), 1e-7)))
            .collect();
        let mut edges: Vec<_> = segs
            .iter()
            .enumerate()
            .map(|(i, seg)| {
                let (curve, trim) = self.curve(seg, h);
                let mut edge = Edge::new(corners[i], corners[(i + 1) % n], curve);
                edge.set_trim(trim);
                OrientedEdge::new(topo.add_edge(edge), !written.backwards)
            })
            .collect();
        if written.backwards {
            edges.reverse();
        }
        topo.add_wire(Wire::new(edges, true).unwrap())
    }

    fn section(&self, topo: &mut Topology, loops: &[Vec<Seg>], h: f64, w: Written) -> FaceId {
        let mut wires: Vec<_> = loops.iter().map(|l| self.draw(topo, l, h, w)).collect();
        if w.swapped {
            wires[1..].reverse();
        }
        let normal = self.normal();
        let on = self.at([0.0, 0.0], h);
        let d = normal.dot(on - Point3::new(0.0, 0.0, 0.0));
        let plane = FaceSurface::Plane { normal, d };
        topo.add_face(Face::new(wires.remove(0), wires, plane))
    }
}

fn close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: {got}, not {want}"
    );
}

/// Loft the profile through `written` and hold it to the prism.
fn check(
    what: &str,
    frame: &Frame,
    loops: &[Vec<Seg>],
    written: &[Written],
    size: (f64, f64),
) -> (Topology, SolidId) {
    let sections: Vec<_> = written.iter().map(|&w| (loops, w)).collect();
    check_each(what, frame, &sections, size)
}

/// As `check`, each section with loops of its own.
fn check_each(
    what: &str,
    frame: &Frame,
    written: &[(&[Vec<Seg>], Written)],
    (area, outline): (f64, f64),
) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let heights = [0.0, 1.5, 4.0, 4.25, 7.0];
    let sections: Vec<_> = written
        .iter()
        .zip(heights)
        .map(|(&(loops, w), h)| frame.section(&mut topo, loops, h, w))
        .collect();
    let solid = loft_through(&mut topo, &sections).unwrap_or_else(|e| panic!("{what}: {e}"));
    let report = remus_operations::validate::validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{what}: {report:?}");
    let (s, h) = (frame.scale, heights[written.len() - 1]);
    let mass = remus_operations::measure::mass_properties(&topo, solid).unwrap();
    close(what, mass.mass, area * h * s.powi(3));
    let volume = remus_operations::measure::solid_volume(&topo, solid, 1e-3 * s).unwrap();
    close(what, volume, area * h * s.powi(3));
    let skin = remus_operations::measure::solid_surface_area(&topo, solid, 1e-4 * s).unwrap();
    assert!(
        (skin - (outline * h + 2.0 * area) * s * s).abs() <= 1e-6 * skin,
        "{what}: area {skin}"
    );
    let mesh = remus_operations::tessellate::tessellate_solid(&topo, solid, 0.02 * s).unwrap();
    assert!(
        remus_operations::tessellate::is_watertight(&mesh),
        "{what}: open mesh"
    );
    // The sections stay whole, and the solid takes none of their edges.
    let used = solid_edges(&topo, solid).unwrap();
    for id in sections {
        remus_topology::validation::validate_face_loops(&topo, id).unwrap();
        let wire = topo.wire(topo.face(id).unwrap().outer_wire()).unwrap();
        assert!(wire.edges().iter().all(|oe| !used.contains(&oe.edge())));
    }
    (topo, solid)
}

/// The walls of a solid by carrier: flat faces, cylinders, others.
fn carriers(topo: &Topology, solid: SolidId) -> [usize; 3] {
    let mut out = [0; 3];
    for id in solid_faces(topo, solid).unwrap() {
        let kind = match topo.face(id).unwrap().surface() {
            FaceSurface::Plane { .. } => 0,
            FaceSurface::Cylinder(_) => 1,
            FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => 2,
        };
        out[kind] += 1;
    }
    out
}

/// A rounded rectangle, `2 a` by `2 b` between the centres of its corners.
fn rounded(a: f64, b: f64, r: f64) -> Vec<Seg> {
    vec![
        Line([-a, -b - r], [a, -b - r]),
        Arc([a, -b], r, -FRAC_PI_2, FRAC_PI_2),
        Line([a + r, -b], [a + r, b]),
        Arc([a, b], r, 0.0, FRAC_PI_2),
        Line([a, b + r], [-a, b + r]),
        Arc([-a, b], r, FRAC_PI_2, FRAC_PI_2),
        Line([-a - r, b], [-a - r, -b]),
        Arc([-a, -b], r, PI, FRAC_PI_2),
    ]
}

fn square(half: f64) -> Vec<Seg> {
    let c = [[-half, -half], [half, -half], [half, half], [-half, half]];
    (0..4).map(|i| Line(c[i], c[(i + 1) % 4])).collect()
}

fn hole(centre: P2, r: f64) -> Vec<Seg> {
    vec![Arc(centre, r, 0.7, -TAU)]
}

/// Half axes 3 and 2, in four arcs.
fn oval(make: fn(P2, f64, f64) -> Seg, from: f64) -> Vec<Seg> {
    let quarter = |i: i32| make([3.0, 2.0], from + FRAC_PI_2 * f64::from(i), FRAC_PI_2);
    (0..4).map(quarter).collect()
}

/// The length of the ellipse with half axes 3 and 2, by the trapezoid rule,
/// which converges faster than any power on a whole turn.
fn oval_length() -> f64 {
    let n = 256;
    let speed = |i: i32| {
        let t = TAU * f64::from(i) / f64::from(n);
        (3.0 * t.sin()).hypot(2.0 * t.cos())
    };
    (0..n).map(speed).sum::<f64>() * TAU / f64::from(n)
}

fn written(first: usize, cuts: usize) -> Written {
    Written {
        first,
        cuts,
        ..Written::default()
    }
}

#[test]
fn a_rounded_rectangle_is_its_prism_from_any_start() {
    let (a, b, r) = (1.5, 1.0, 0.75);
    let outline = rounded(a, b, r);
    let area = 4.0 * a * b + 4.0 * (a + b) * r + PI * r * r;
    let length = 4.0 * (a + b) + TAU * r;
    for frame in Frame::all() {
        for step in 0..8 {
            let sections = [0, 1, 2, 3].map(|k| written(k * step, 0));
            let what = format!("step {step}");
            let (topo, solid) = check(&what, &frame, from_ref(&outline), &sections, (area, length));
            assert_eq!(carriers(&topo, solid), [6, 4, 0]);
        }
    }
}

#[test]
fn cuts_and_direction_do_not_matter() {
    let (a, b, r) = (1.5, 1.0, 0.75);
    let area = 4.0 * a * b + 4.0 * (a + b) * r + PI * r * r;
    let length = 4.0 * (a + b) + TAU * r;
    let back = Written {
        first: 5,
        cuts: 2,
        backwards: true,
        swapped: false,
    };
    for frame in Frame::all() {
        for sections in [
            vec![written(0, 0), written(3, 1), written(7, 4)],
            vec![written(4, 3), written(1, 0), written(2, 2), written(0, 1)],
            vec![written(0, 0), back],
            vec![back, written(6, 1), back],
        ] {
            let what = format!("{sections:?}");
            check(
                &what,
                &frame,
                &[rounded(a, b, r)],
                &sections,
                (area, length),
            );
        }
    }
}

#[test]
fn holes_pair_by_their_place() {
    let loops = [
        square(6.0),
        hole([-3.0, 0.5], 1.5),
        hole([3.0, 0.0], 1.5),
        rounded(0.4, 0.3, 0.2)
            .into_iter()
            .map(|seg| match seg {
                Line(p, q) => Line([p[0], p[1] + 4.0], [q[0], q[1] + 4.0]),
                Arc(c, r, from, sweep) => Arc([c[0], c[1] + 4.0], r, from, sweep),
                other => other,
            })
            .collect(),
    ];
    let slot = 4.0 * 0.4 * 0.3 + 4.0 * 0.7 * 0.2 + PI * 0.04;
    let area = 144.0 - 2.0 * PI * 2.25 - slot;
    let length = 48.0 + 2.0 * TAU * 1.5 + 2.8 + TAU * 0.2;
    let swapped = Written {
        first: 2,
        cuts: 1,
        backwards: false,
        swapped: true,
    };
    for frame in Frame::all() {
        for sections in [
            vec![written(0, 0), swapped, written(1, 0)],
            vec![swapped, written(3, 2)],
        ] {
            let what = format!("{sections:?}");
            check(&what, &frame, &loops, &sections, (area, length));
        }
    }
}

#[test]
fn equal_circles_are_one_cylinder() {
    for frame in Frame::all() {
        let loops = [
            vec![Arc([0.5, -0.25], 2.5, 0.3, TAU)],
            hole([1.0, 0.0], 0.75),
        ];
        let area = PI * (6.25 - 0.5625);
        for cuts in [[0, 0, 0], [2, 0, 3], [1, 4, 0]] {
            let sections = cuts.map(|c| written(c, c));
            let what = format!("{cuts:?}");
            let (topo, solid) = check(&what, &frame, &loops, &sections, (area, TAU * 3.25));
            assert_eq!(carriers(&topo, solid), [2, 2, 0]);
        }
    }
}

#[test]
fn equal_ellipses_are_one_elliptic_cylinder() {
    let (area, length) = (6.0 * PI, oval_length());
    for frame in Frame::all() {
        let mut topo = Topology::new();
        // The same curve as conics and as rational splines, a quarter turn
        // on from section to section, and from an odd start.
        for (what, outlines) in [
            (
                "splines",
                [oval(Conic, 0.0), oval(Conic, FRAC_PI_2), oval(Conic, PI)],
            ),
            (
                "ellipses",
                [oval(Oval, 0.0), oval(Oval, 0.4), oval(Oval, 2.0)],
            ),
            (
                "mixed",
                [oval(Conic, 0.0), oval(Oval, 1.1), oval(Conic, 0.2)],
            ),
        ] {
            let sections: Vec<_> = outlines
                .iter()
                .zip([0.0, 2.0, 5.0])
                .map(|(outline, h)| frame.section(&mut topo, from_ref(outline), h, written(1, 1)))
                .collect();
            let solid = loft_through(&mut topo, &sections).unwrap();
            let s = frame.scale;
            let mass = remus_operations::measure::mass_properties(&topo, solid).unwrap();
            close(what, mass.mass, area * 5.0 * s.powi(3));
            let skin =
                remus_operations::measure::solid_surface_area(&topo, solid, 1e-4 * s).unwrap();
            let want = (length * 5.0 + 2.0 * area) * s * s;
            assert!(
                (skin - want).abs() < 1e-5 * want,
                "{what}: {skin}, not {want}"
            );
        }
        let whole = [vec![Oval([3.0, 2.0], 0.25, TAU)]];
        check(
            "whole",
            &frame,
            &whole,
            &[written(0, 0), written(0, 2)],
            (area, length),
        );
    }
}

/// A chord and an arched cubic over it. By Green's theorem on the poles.
fn arch() -> (Vec<Seg>, f64) {
    let p = [[2.0, 0.0], [3.0, 3.0], [-1.0, 4.0], [-2.0, 0.5]];
    let cross = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
    // The area under a cubic: pole products with the shares 6, 3, 1, 3, 3, 6.
    let curve = (6.0 * cross(p[0], p[1])
        + 3.0 * cross(p[0], p[2])
        + cross(p[0], p[3])
        + 3.0 * cross(p[1], p[2])
        + 3.0 * cross(p[1], p[3])
        + 6.0 * cross(p[2], p[3]))
        / 20.0;
    let area = curve + 0.5 * cross(p[3], p[0]);
    (vec![Cubic(p, 0.0, 1.0), Line(p[3], p[0])], area)
}

#[test]
fn a_spline_outline_may_be_cut_anywhere() {
    let (outline, area) = arch();
    let Cubic(p, ..) = outline[0] else {
        unreachable!()
    };
    let n = 20_000;
    let length: f64 = (0..n)
        .map(|i| {
            let [a, b] = [i, i + 1].map(|i| cubic(&p, f64::from(i) / f64::from(n)));
            (a[0] - b[0]).hypot(a[1] - b[1])
        })
        .sum::<f64>()
        + 4.0_f64.hypot(0.5);
    for (i, frame) in Frame::all().into_iter().enumerate() {
        if i == 2 {
            // The profile's own plane is refused for trimmed splines this far
            // out: its winding check compares their ends to 1e-12.
            continue;
        }
        for sections in [
            vec![written(0, 0), written(1, 0)],
            vec![written(0, 0), written(1, 2), written(4, 3)],
            vec![written(2, 1), written(0, 0), written(3, 4)],
        ] {
            let what = format!("frame {i}: {sections:?}");
            check(&what, &frame, from_ref(&outline), &sections, (area, length));
        }
    }
}

#[test]
fn sections_that_only_look_equal_are_not_joined_into_a_prism() {
    let shape = || vec![square(6.0), hole([-3.0, 0.0], 1.5), hole([3.0, 1.0], 1.0)];
    let nudged = |by: f64| {
        let mut loops = shape();
        loops[1] = hole([-3.0 + by, 0.0], 1.5);
        loops
    };
    let mut bevelled = shape();
    bevelled[0] = vec![
        Line([-6.0, -6.0], [6.0, -6.0]),
        Line([6.0, -6.0], [6.0, 6.0 - 1e-5]),
        Line([6.0, 6.0 - 1e-5], [6.0 - 1e-5, 6.0]),
        Line([6.0 - 1e-5, 6.0], [-6.0, 6.0]),
        Line([-6.0, 6.0], [-6.0, -6.0]),
    ];
    let mut mirrored = shape();
    mirrored[1] = hole([3.0, 0.0], 1.5);
    mirrored[2] = hole([-3.0, 1.0], 1.0);
    let mut wider = shape();
    wider[2] = hole([3.0, 1.0], 1.0 + 1e-6);
    let lens = |bulge: f64| {
        let p = [[2.0, 0.0], [1.0, 2.0], [-1.0, 2.0 + bulge], [-2.0, 0.0]];
        vec![vec![Cubic(p, 0.0, 1.0), Line(p[3], p[0])]]
    };
    let ovals = |from: f64| vec![oval(Oval, from)];
    let mut turned = ovals(0.0);
    for seg in &mut turned[0] {
        if let Oval(axes, ..) = seg {
            *axes = [2.0, 3.0];
        }
    }
    for frame in [
        Frame::flat(),
        Frame::turned(Point3::new(1.0, 2.0, 3.0), 1.0),
    ] {
        for (what, lower, upper) in [
            ("a nudged hole", shape(), nudged(1e-6)),
            ("a bevelled corner", shape(), bevelled.clone()),
            ("mirrored", shape(), mirrored.clone()),
            ("a wider hole", shape(), wider.clone()),
            ("a missing hole", shape(), shape()[..2].to_vec()),
            ("another curve", lens(0.0), lens(1e-6)),
            ("another ellipse", ovals(0.0), turned.clone()),
        ] {
            for (first, last) in [(&lower, &upper), (&upper, &lower)] {
                let mut topo = Topology::new();
                let sections = [
                    frame.section(&mut topo, first, 0.0, written(0, 0)),
                    frame.section(&mut topo, first, 2.0, written(1, 0)),
                    frame.section(&mut topo, last, 5.0, written(0, 0)),
                ];
                let before = topo.allocated_slot_count();
                assert!(loft_through(&mut topo, &sections).is_err(), "{what}");
                assert_eq!(topo.allocated_slot_count(), before, "{what}");
            }
        }
        let mut topo = Topology::new();
        let falling =
            [0.0, 3.0, 2.0].map(|h| frame.section(&mut topo, &[square(1.0)], h, written(0, 0)));
        assert!(loft_through(&mut topo, &falling).is_err());
    }
}

/// Loft two one-loop or holed sections, three apart.
fn loft_two(topo: &mut Topology, sections: [FaceId; 2]) -> Result<SolidId, String> {
    let before = topo.allocated_slot_count();
    loft_through(topo, &sections).map_err(|error| {
        assert_eq!(topo.allocated_slot_count(), before, "{error}");
        error.to_string()
    })
}

/// A loop that goes on where the other has closed is another loop, whichever
/// section has the piece too many and wherever in the loop it comes.
#[test]
fn a_piece_too_many_is_not_dropped() {
    // From the circle's seam out to x = 4.25 and back to it.
    let lobe = |c: P2, sign: f64| {
        let at = |x: f64, y: f64| [c[0] + sign * x, c[1] + sign * y];
        Cubic(
            [at(0.0, 0.0), at(3.0, 1.5), at(3.0, -1.5), at(0.0, 0.0)],
            0.0,
            1.0,
        )
    };
    let hair = [Line([2.0, 0.0], [3.0, 0.0]), Line([3.0, 0.0], [2.0, 0.0])];
    let circle = || vec![Arc([0.0, 0.0], 2.0, 0.0, TAU)];
    let halves = || vec![Arc([0.0, 0.0], 2.0, 0.0, PI), Arc([0.0, 0.0], 2.0, PI, PI)];
    let with = |mut segs: Vec<Seg>, extra: &[Seg]| {
        segs.extend_from_slice(extra);
        segs
    };
    let twice = with(circle(), &circle());
    let corner = [6.0, 6.0];
    for frame in Frame::all() {
        for (what, plain, extended) in [
            ("a lobe", circle(), with(circle(), &[lobe([2.0, 0.0], 1.0)])),
            (
                "a lobe on halves",
                halves(),
                with(halves(), &[lobe([2.0, 0.0], 1.0)]),
            ),
            ("a hair", circle(), with(circle(), &hair)),
            ("two turns", circle(), twice.clone()),
            ("a lobe at a corner", square(6.0), {
                let mut segs = square(6.0);
                segs.insert(2, lobe(corner, 1.0));
                segs
            }),
        ] {
            let n = extended.len();
            for start in 0..n {
                for backwards in [false, true] {
                    let w = Written {
                        first: start,
                        backwards,
                        ..Written::default()
                    };
                    for swap in [false, true] {
                        let mut topo = Topology::new();
                        let (low, high) = if swap {
                            ((&extended, w), (&plain, written(0, 0)))
                        } else {
                            ((&plain, written(0, 0)), (&extended, w))
                        };
                        let pair = [
                            frame.section(&mut topo, from_ref(low.0), 0.0, low.1),
                            frame.section(&mut topo, from_ref(high.0), 3.0, high.1),
                        ];
                        let got = loft_two(&mut topo, pair);
                        assert!(got.is_err(), "{what} from {start}, {backwards}, {swap}");
                        // The same as holes of one plate.
                        let mut topo = Topology::new();
                        let plate = |topo: &mut Topology, (segs, w): (&Vec<Seg>, Written), h| {
                            let loops = [square(9.0), segs.clone()];
                            frame.section(topo, &loops, h, w)
                        };
                        let pair = [plate(&mut topo, low, 0.0), plate(&mut topo, high, 3.0)];
                        let got = loft_two(&mut topo, pair);
                        assert!(got.is_err(), "hole: {what} from {start}");
                    }
                }
            }
        }
        let one = [square(6.0), hole([-3.0, 0.0], 1.5)];
        let two = [square(6.0), hole([-3.0, 0.0], 1.5), hole([3.0, 0.0], 1.5)];
        for (low, high) in [(&one[..], &two[..]), (&two[..], &one[..])] {
            let mut topo = Topology::new();
            let pair = [
                frame.section(&mut topo, low, 0.0, written(0, 0)),
                frame.section(&mut topo, high, 3.0, written(0, 0)),
            ];
            assert!(loft_two(&mut topo, pair).is_err());
        }
    }
}

/// Arcs a little off one circle become that circle, and sections a little off
/// each other become one: the rims stay within the tolerance all the same.
#[test]
fn rims_stay_within_the_tolerance_of_every_section() {
    const OFF: f64 = 7e-8;
    let frame = Frame::flat();
    let circle = |x: f64| vec![Arc([x, 0.0], 2.0, 0.0, PI), Arc([x, 0.0], 2.0, PI, PI)];
    let shifted = |first: f64, second: f64| {
        let mut segs = circle(first);
        segs[1] = Arc([second, 0.0], 2.0, PI, PI);
        segs
    };
    for (what, low, high) in [
        ("the same way", shifted(0.0, OFF), shifted(OFF, 2.0 * OFF)),
        ("the other half", shifted(OFF, 0.0), shifted(2.0 * OFF, OFF)),
        ("one arc", shifted(0.0, OFF), shifted(0.0, OFF)),
        ("one section", circle(0.0), circle(OFF)),
    ] {
        for first in 0..2 {
            let mut topo = Topology::new();
            let pair = [
                frame.section(&mut topo, from_ref(&low), 0.0, written(first, 0)),
                frame.section(&mut topo, from_ref(&high), 3.0, written(first, 0)),
            ];
            let solid = loft_two(&mut topo, pair).unwrap();
            let mut rims = 0;
            for id in solid_edges(&topo, solid).unwrap() {
                let edge = topo.edge(id).unwrap();
                let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
                let (a, b) = edge.strict_domain().unwrap();
                let points = (0..=64).map(|i| {
                    let t = a + (b - a) * f64::from(i) / 64.0;
                    edge.curve().evaluate_with_endpoints(t, ends[0], ends[1])
                });
                let points: Vec<_> = points.collect();
                let segs = match (points[0].z(), points[32].z()) {
                    (0.0, 0.0) => &low,
                    (3.0, 3.0) => &high,
                    _ => continue,
                };
                rims += 1;
                for p in points {
                    // Clear of the ends, where the halves need not meet.
                    let half = usize::from(p.y() < 0.0);
                    if p.y().abs() < 1e-3 {
                        continue;
                    }
                    let Arc(c, r, ..) = segs[half] else {
                        unreachable!()
                    };
                    let gap = ((p.x() - c[0]).hypot(p.y() - c[1]) - r).abs();
                    assert!(gap <= 1e-7, "{what}: a rim {gap:e} off its section");
                }
            }
            assert!(rims >= 2, "{what}: {rims}");
        }
    }
}

/// A section must lie in its own plane and be closed, and its holes must be
/// inside it.
#[test]
fn faulty_sections_are_refused_as_before() {
    let shapes = || {
        [
            vec![vec![Arc([0.0, 0.0], 2.0, 0.0, TAU)]],
            vec![square(2.0)],
            vec![rounded(1.0, 1.0, 0.5)],
            vec![oval(Oval, 0.0)],
            vec![square(6.0), hole([3.0, 0.0], 1.0)],
        ]
    };
    for frame in [
        Frame::flat(),
        Frame::turned(Point3::new(1.0, 2.0, 3.0), 1.0),
    ] {
        for (i, loops) in shapes().iter().enumerate() {
            for fault in 0..4 {
                for upper in [false, true] {
                    let mut topo = Topology::new();
                    let pair = [
                        frame.section(&mut topo, loops, 0.0, written(0, 0)),
                        frame.section(&mut topo, loops, 3.0, written(0, 0)),
                    ];
                    let id = pair[usize::from(upper)];
                    let wire = topo.face(id).unwrap().outer_wire();
                    match fault {
                        // The plane one off, or a little.
                        0 | 1 => {
                            let by = [1.0, 1e-6][fault];
                            let FaceSurface::Plane { normal, d } =
                                *topo.face(id).unwrap().surface()
                            else {
                                unreachable!()
                            };
                            let surface = FaceSurface::Plane { normal, d: d + by };
                            topo.face_mut(id).unwrap().set_surface(surface);
                        }
                        // The plane leans.
                        2 => {
                            let normal = (frame.normal() + frame.x * 1e-5).normalize().unwrap();
                            let on = frame.at([0.0, 0.0], if upper { 3.0 } else { 0.0 });
                            let d = normal.dot(on - Point3::new(0.0, 0.0, 0.0));
                            let surface = FaceSurface::Plane { normal, d };
                            topo.face_mut(id).unwrap().set_surface(surface);
                        }
                        // The wire says that it is open.
                        _ => {
                            let edges = topo.wire(wire).unwrap().edges().to_vec();
                            let open = topo.add_wire(Wire::new(edges, false).unwrap());
                            let old = topo.face(id).unwrap().clone();
                            let face =
                                Face::new(open, old.inner_wires().to_vec(), old.surface().clone());
                            let open = topo.add_face(face);
                            let pair = if upper {
                                [pair[0], open]
                            } else {
                                [open, pair[1]]
                            };
                            let got = loft_two(&mut topo, pair);
                            assert!(got.is_err(), "shape {i}, an open wire, {upper}");
                            continue;
                        }
                    }
                    let got = loft_two(&mut topo, pair);
                    assert!(got.is_err(), "shape {i}, fault {fault}, {upper}");
                }
            }
        }
        // What `main` says of circles it still says.
        let mut topo = Topology::new();
        let loops = [vec![Arc([0.0, 0.0], 2.0, 0.0, TAU)]];
        let pair = [0.0, 3.0].map(|h| frame.section(&mut topo, &loops, h, written(0, 0)));
        let FaceSurface::Plane { normal, d } = *topo.face(pair[1]).unwrap().surface() else {
            unreachable!()
        };
        let surface = FaceSurface::Plane { normal, d: d + 1.0 };
        topo.face_mut(pair[1]).unwrap().set_surface(surface);
        let said = loft_two(&mut topo, pair).unwrap_err();
        assert!(said.contains("circle leaves the section plane"), "{said}");

        for (what, loops) in [
            ("outside", [square(2.0), hole([5.0, 0.0], 1.0)]),
            ("across", [square(2.0), hole([2.0, 0.0], 1.0)]),
            ("round it", [square(2.0), hole([0.0, 0.0], 4.0)]),
            (
                "outside a circle",
                [vec![Arc([0.0, 0.0], 2.0, 0.0, TAU)], hole([5.0, 0.0], 1.0)],
            ),
            ("round an ellipse", [oval(Oval, 0.0), hole([0.0, 0.0], 4.0)]),
        ] {
            let mut topo = Topology::new();
            let pair = [0.0, 3.0].map(|h| frame.section(&mut topo, &loops, h, written(0, 0)));
            assert!(loft_through(&mut topo, &pair).is_err(), "a hole {what}");
        }
    }
}

/// Edges only a few tolerances long, beside where a loop starts or where the
/// circle it becomes does, hide neither from the walk along the loops.
#[test]
fn short_edges_beside_the_start_do_not_matter() {
    // The loop with the edges on both sides of its first corner cut `e` off.
    let cut = |mut segs: Vec<Seg>, e: f64| {
        let share = |seg: &Seg| {
            let (a, b) = (seg.at(0.0), seg.at(1e-6));
            e * 1e-6 / (a[0] - b[0]).hypot(a[1] - b[1])
        };
        let (first, last) = (segs.remove(0), segs.pop().unwrap());
        let (s, t) = (share(&first), 1.0 - share(&last));
        let mut out = vec![first.part(0.0, s), first.part(s, 1.0)];
        out.extend(segs);
        out.extend([last.part(0.0, t), last.part(t, 1.0)]);
        out
    };
    let short = |c: P2, middle: f64, e: f64| {
        let half = 0.25 * e;
        vec![
            Arc(c, 2.0, middle - half, 2.0 * half),
            Arc(c, 2.0, middle + half, TAU - 2.0 * half),
        ]
    };
    let halves = |c: P2| vec![Arc(c, 2.0, 0.0, PI), Arc(c, 2.0, PI, PI)];
    let round = (4.0 * PI, 4.0 * PI);
    let plate = |hole: Vec<Seg>| [square(6.0), hole];
    let centre = [0.5, -0.25];
    for frame in [
        Frame::flat(),
        Frame::turned(Point3::new(1.0, 2.0, 3.0), 1.0),
    ] {
        for e in [3e-7, 1e-6, 5e-6, 2e-5, 1e-4] {
            let mut stacks = vec![
                (
                    "a square",
                    vec![cut(square(2.0), e)],
                    vec![square(2.0)],
                    (16.0, 16.0),
                    [6, 0, 0],
                ),
                (
                    "an ellipse",
                    vec![cut(oval(Conic, 0.3), e)],
                    vec![oval(Conic, 0.3)],
                    (6.0 * PI, oval_length()),
                    [2, 0, 4],
                ),
            ];
            for quarter in 0..4 {
                let middle = FRAC_PI_2 * f64::from(quarter);
                let (one, two) = (short(centre, middle, e), halves(centre));
                stacks.push((
                    "a circle",
                    vec![one.clone()],
                    vec![two.clone()],
                    round,
                    [2, 1, 0],
                ));
                stacks.push((
                    "a hole",
                    plate(one).to_vec(),
                    plate(two).to_vec(),
                    (144.0 - round.0, 48.0 + round.1),
                    [6, 1, 0],
                ));
            }
            // The mesh of a wall only 3e-7 wide has a gap, however it is made.
            if e < 1e-6 {
                stacks.drain(..2);
            }
            for (what, cut, plain, size, faces) in &stacks {
                let (w, what) = (written(0, 0), format!("{what} {e:e}"));
                for pair in [[cut, plain], [plain, cut], [cut, cut]] {
                    let pair = pair.map(|loops| (&loops[..], w));
                    let (topo, solid) = check_each(&what, &frame, &pair, *size);
                    let got = carriers(&topo, solid);
                    assert_eq!(got[1], faces[1], "{what}: {got:?}");
                    assert!(got[0] >= faces[0], "{what}: {got:?}");
                    assert_eq!(got[2] > 0, faces[2] > 0, "{what}: {got:?}");
                }
            }
        }
    }
}

/// A spline is held to its section's plane by where it runs, not by poles
/// that it stays well inside of.
#[test]
fn a_spline_leaves_its_plane_only_where_the_curve_does() {
    // Straight seen from above, its inner poles this far up and down.
    let build = |frame: &Frame, up: [f64; 2]| {
        let mut topo = Topology::new();
        let pair = [0, 1].map(|i| {
            let h = [0.0, 3.0][i];
            let id = frame.section(&mut topo, &[square(2.0)], h, written(0, 0));
            let wire = topo.face(id).unwrap().outer_wire();
            let edge = topo.wire(wire).unwrap().edges()[0].edge();
            let poles = [
                (-2.0, 0.0),
                (-2.0 / 3.0, up[i]),
                (2.0 / 3.0, -up[i]),
                (2.0, 0.0),
            ];
            let poles = poles.map(|(x, z)| frame.at([x, -2.0], h + z));
            let knots = [[0.0; 4], [1.0; 4]].concat();
            let curve = NurbsCurve::new(3, knots, poles.to_vec(), vec![1.0; 4]).unwrap();
            let edge = topo.edge_mut(edge).unwrap();
            edge.set_curve(EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0.0, 1.0)));
            id
        });
        let solid = loft_two(&mut topo, pair)?;
        remus_operations::measure::solid_volume(&topo, solid, 1e-3)
            .map_err(|error| error.to_string())
    };
    for frame in [
        Frame::flat(),
        Frame::turned(Point3::new(1.0, 2.0, 3.0), 1.0),
    ] {
        // The curve goes 0.2887 as far as its poles.
        let volume = build(&frame, [7.5e-8, 1.5e-7]).unwrap();
        assert!((volume - 48.0).abs() <= 1e-6, "{volume}");
        for up in [[0.0, 6e-7], [6e-7, 0.0], [6e-7, 6e-7]] {
            assert!(build(&frame, up).is_err(), "{up:?}");
        }
    }
}
