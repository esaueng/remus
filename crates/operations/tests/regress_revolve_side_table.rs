//! Every kind of profile side, on every kind of carrier, revolved.
//!
//! One side of a four-cornered profile is each of: a line, the same segment
//! stored as a spline in several ways, and a curve. It stands clear of the
//! axis, on it, with one end on it, reaching it between its ends, across it,
//! or across the opposite side. The boundary lies in a plane, carried by that
//! plane or by a flat spline, or in none. Each is turned by 90° and all the
//! way round.
//!
//! Oracle: the volume swept is `θ/2 · |∮ ρ² dz|` along the drawn boundary,
//! which holds for a boundary in no plane too, or the case bounds no body and
//! is refused.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout
)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::revolve::revolve;
use remus_operations::tessellate::tessellate_solid_grouped_with_tolerance;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

mod revolve_support;
use revolve_support::mesh_faults;

/// How a side runs from `a` to `b`.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Side {
    Line,
    /// Along the segment: poles as shares of the way, and weights.
    Along(&'static str, &'static [f64], &'static [f64]),
    /// A polyline along the segment, of degree one.
    Folded(&'static str, &'static [f64]),
    /// Half a circle or an ellipse on the segment, bowed by a share of its
    /// length.
    Half(f64),
    /// The same half circle, as two rational quadratic quarters.
    RationalHalf,
    /// A cubic or a rational cubic, bowed.
    Bowed(&'static [f64]),
}

const SEGMENTS: [Side; 10] = [
    Side::Line,
    Side::Along("even", &[0.0, 1.0], &[1.0; 2]),
    Side::Along("weighted", &[0.0, 1.0], &[1e-8, 1.0]),
    Side::Along("cubic", &[0.0, 0.1, 0.7, 1.0], &[1.0; 4]),
    Side::Along("rational", &[0.0, 0.2, 0.9, 1.0], &[1.0, 0.3, 2.0, 1.0]),
    Side::Along("poles out of order", &[0.0, 0.875, 0.125, 1.0], &[1.0; 4]),
    Side::Along("pole past its end", &[0.0, 1.1, 0.9, 1.0], &[1.0; 4]),
    Side::Along(
        "rational, out of order",
        &[0.0, 0.7, 0.4, 1.0],
        &[1.0, 0.8, 1.1, 1.0],
    ),
    Side::Folded("knots", &[0.0, 0.3, 0.300_000_1, 1.0]),
    // Back over itself, and never past its ends.
    Side::Folded("back", &[0.0, 0.6, 0.4, 1.0]),
];

const CURVES: [Side; 5] = [
    Side::Half(0.5),
    Side::Half(0.3),
    Side::RationalHalf,
    Side::Bowed(&[1.0; 4]),
    Side::Bowed(&[1.0, 0.4, 1.6, 1.0]),
];

impl Side {
    fn is_segment(self) -> bool {
        matches!(self, Self::Line | Self::Along(..) | Self::Folded(..))
    }

    /// The curve and its trim, bowed towards `out`, which is square to the
    /// segment.
    fn curve(self, a: Point3, b: Point3, out: Vec3) -> (EdgeCurve, Option<(f64, f64)>) {
        let run = b - a;
        let half = run.length() / 2.0;
        let middle = a + run * 0.5;
        let spline = |p: usize, knots: Vec<f64>, poles: Vec<Point3>, weights: Vec<f64>| {
            let ends = (knots[0], knots[knots.len() - 1]);
            let curve = NurbsCurve::new(p, knots, poles, weights).unwrap();
            (EdgeCurve::NurbsCurve(curve), Some(ends))
        };
        let clamped = |p: usize| [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        match self {
            Self::Line => (EdgeCurve::Line, None),
            Self::Along(_, shares, weights) => {
                let poles = shares.iter().map(|&s| a + run * s).collect();
                spline(
                    shares.len() - 1,
                    clamped(shares.len() - 1),
                    poles,
                    weights.to_vec(),
                )
            }
            Self::Folded(_, shares) => {
                let n = shares.len();
                let mut knots = vec![0.0];
                knots.extend((0..n).map(|i| f64::from(u32::try_from(i).unwrap())));
                knots.push(knots[n]);
                let poles = shares.iter().map(|&s| a + run * s).collect();
                spline(1, knots, poles, vec![1.0; n])
            }
            Self::Half(bow) => {
                // From `a`, at angle nought, through `out`.
                let from = (a - middle).normalize().unwrap();
                let axis = from.cross(out);
                let high = 2.0 * half * bow;
                let curve = if (high - half).abs() < 1e-12 {
                    EdgeCurve::Circle(Circle3D::new_with_ref(middle, axis, half, from).unwrap())
                } else {
                    EdgeCurve::Ellipse(
                        Ellipse3D::new_with_ref(middle, axis, half, high, from).unwrap(),
                    )
                };
                (curve, Some((0.0, PI)))
            }
            Self::RationalHalf => {
                let up = out * half;
                spline(
                    2,
                    vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
                    vec![a, a + up, middle + up, b + up, b],
                    vec![1.0, FRAC_1_SQRT_2, 1.0, FRAC_1_SQRT_2, 1.0],
                )
            }
            Self::Bowed(weights) => {
                let up = out * (0.6 * half);
                let poles = vec![a, a + run * 0.2 + up, a + run * 0.7 + up, b];
                spline(3, clamped(3), poles, weights.to_vec())
            }
        }
    }
}

/// Where the side stands: corners in `(r, z)`, the side from the first to the
/// second, and which way a curve bows.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Place {
    /// `r = 2`, the side nearest the axis; curves bow away from it.
    Clear,
    /// The same, bowing towards the axis and short of it.
    Towards,
    /// On the axis.
    On,
    /// Square to the axis, one end on it.
    End,
    /// Sloping off the axis, one end on it.
    Slope,
    /// Bowed to the axis, or past it, between its ends.
    Reaching,
    /// Square to the axis, across it.
    Across,
    /// Across the opposite side of the profile.
    Crossed,
}

const PLACES: [Place; 8] = [
    Place::Clear,
    Place::Towards,
    Place::On,
    Place::End,
    Place::Slope,
    Place::Reaching,
    Place::Across,
    Place::Crossed,
];

impl Place {
    fn corners(self) -> [[f64; 2]; 4] {
        match self {
            Self::Clear | Self::Towards => [[2.0, 1.0], [2.0, 0.0], [4.0, 0.0], [4.0, 1.0]],
            Self::On => [[0.0, 1.0], [0.0, 0.0], [4.0, 0.0], [4.0, 1.0]],
            Self::End => [[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [0.0, 1.0]],
            Self::Slope => [[0.0, 0.0], [3.0, 1.0], [3.0, 3.0], [0.0, 3.0]],
            Self::Reaching => [[0.2, 1.0], [0.2, 0.0], [4.0, 0.0], [4.0, 1.0]],
            Self::Across => [[-1.0, 0.0], [4.0, 0.0], [4.0, 1.0], [-1.0, 1.0]],
            Self::Crossed => [[2.0, 0.0], [5.0, 1.0], [1.0, 2.0], [4.0, 0.0]],
        }
    }

    /// Which way a curve bows, in `(r, z)`: into the profile but where it is
    /// to reach the axis.
    fn bow(self) -> [f64; 2] {
        match self {
            Self::Clear | Self::On => [1.0, 0.0],
            Self::Towards | Self::Reaching => [-1.0, 0.0],
            Self::End | Self::Across => [0.0, -1.0],
            Self::Slope => [1.0 / 10_f64.sqrt(), -3.0 / 10_f64.sqrt()],
            Self::Crossed => [-1.0 / 10_f64.sqrt(), 3.0 / 10_f64.sqrt()],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Boundary {
    Plane,
    /// In a plane, on a flat bilinear spline.
    FlatSpline,
    /// The two corners the side does not have lie off its plane.
    NoPlane,
}

struct Case {
    side: Side,
    place: Place,
    boundary: Boundary,
    sweep: f64,
    /// The wire run the other way, and from its third corner.
    turned: bool,
}

impl Case {
    fn label(&self) -> String {
        let Self {
            side,
            place,
            boundary,
            sweep,
            turned,
        } = self;
        format!(
            "{side:?} {place:?} {boundary:?} {} turned {turned}",
            sweep.to_degrees().round()
        )
    }

    fn at(&self, i: usize) -> Point3 {
        let [r, z] = self.place.corners()[i];
        let off = [0.0, 0.0, 0.6, -0.3][i];
        let on_axis = r == 0.0;
        if self.boundary == Boundary::NoPlane && !on_axis {
            Point3::new(r, off, z)
        } else {
            Point3::new(r, 0.0, z)
        }
    }

    fn drawn(&self) -> (EdgeCurve, Option<(f64, f64)>) {
        let [r, z] = self.place.bow();
        self.side
            .curve(self.at(0), self.at(1), Vec3::new(r, 0.0, z))
    }

    fn revolved(&self, topo: &mut Topology) -> Result<SolidId, OperationsError> {
        let vertices: Vec<_> = (0..4)
            .map(|i| topo.add_vertex(Vertex::new(self.at(i), 1e-7)))
            .collect();
        let mut uses: Vec<_> = (0..4)
            .map(|i| {
                let (curve, trim) = if i == 0 {
                    self.drawn()
                } else {
                    (EdgeCurve::Line, None)
                };
                let mut edge = Edge::new(vertices[i], vertices[(i + 1) % 4], curve);
                edge.set_trim(trim);
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        if self.turned {
            uses.rotate_left(2);
            uses.reverse();
            uses = uses
                .iter()
                .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
                .collect();
        }
        let wire = topo.add_wire(Wire::new(uses, true).unwrap());
        let bilinear = |corners: [Point3; 4]| {
            let [a, b, c, d] = corners;
            let knots = vec![0.0, 0.0, 1.0, 1.0];
            let poles = vec![vec![a, d], vec![b, c]];
            let weights = vec![vec![1.0; 2]; 2];
            FaceSurface::Nurbs(
                NurbsSurface::new(1, 1, knots.clone(), knots, poles, weights).unwrap(),
            )
        };
        let surface = match self.boundary {
            Boundary::Plane => FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
            Boundary::FlatSpline => bilinear(
                [[-9.0, -9.0], [9.0, -9.0], [9.0, 9.0], [-9.0, 9.0]]
                    .map(|[x, z]| Point3::new(x, 0.0, z)),
            ),
            Boundary::NoPlane => bilinear([0, 1, 2, 3].map(|i| self.at(i))),
        };
        let face = topo.add_face(Face::new(wire, vec![], surface));
        let up = Vec3::new(0.0, 0.0, 1.0);
        revolve(topo, face, Point3::new(0.0, 0.0, 0.0), up, self.sweep)
    }

    /// `θ/2 · |∮ ρ² dz|`, by Simpson's rule: exact on lines, and on a curve
    /// over each stretch between its knots in 4000 steps.
    fn volume(&self) -> f64 {
        let along = |f: &dyn Fn(f64) -> Point3, stops: &[f64]| -> f64 {
            let steps = 4000_u32;
            let mut sum = 0.0;
            for s in stops.windows(2) {
                let h = (s[1] - s[0]) / f64::from(steps);
                for i in 0..steps {
                    let t = h.mul_add(f64::from(i), s[0]);
                    let [a, m, b] = [f(t), f(t + 0.5 * h), f(t + h)];
                    let square = |p: Point3| p.x().mul_add(p.x(), p.y() * p.y());
                    // `z` is a quadratic through the three points.
                    let (up, down) = (m.z() - a.z(), b.z() - m.z());
                    let (first, last) = (3.0_f64.mul_add(up, -down), 3.0_f64.mul_add(down, -up));
                    let middle = up + down;
                    sum += (square(a) * first + 4.0 * square(m) * middle + square(b) * last) / 6.0;
                }
            }
            sum
        };
        let mut total = 0.0;
        for i in 0..4 {
            let (a, b) = (self.at(i), self.at((i + 1) % 4));
            // A segment sweeps what the line does, however it is run.
            if i > 0 || self.side.is_segment() {
                total += along(&|t| a + (b - a) * t, &[0.0, 1.0]);
            } else {
                let (curve, trim) = self.drawn();
                let (from, to) = trim.unwrap();
                let mut stops = vec![from, to];
                if self.side == Side::RationalHalf {
                    stops.insert(1, 1.0);
                }
                total += along(&|t| curve.evaluate_with_endpoints(t, a, b), &stops);
            }
        }
        total.abs() * self.sweep / 2.0
    }

    fn wanted(&self) -> Wanted {
        let (segment, full) = (self.side.is_segment(), self.sweep > PI);
        if self.boundary == Boundary::NoPlane {
            // The ends of a partial turn are closed by ruled caps, between
            // lines alone.
            if self.side != Side::Line && !full {
                return Wanted::Refusal;
            }
            // A circle square to the axis sweeps a torus wherever the rest
            // of the boundary lies. No other curve is swept out of a plane.
            let torus = self.side == Side::Half(0.5)
                && matches!(self.place, Place::Clear | Place::Towards | Place::Crossed);
            if !segment && !torus {
                return Wanted::Refusal;
            }
            if matches!(self.place, Place::Across | Place::Crossed) {
                return Wanted::AsALine;
            }
        }
        // Back over itself from an end on the axis.
        let back = matches!(self.side, Side::Folded("back", _));
        // From its end on the axis these run along it.
        let tangent = matches!(self.side, Side::Half(_) | Side::RationalHalf);
        let refused = match self.place {
            // A curve from the axis back to it bounds a void of the full turn
            // that touches the skin at both ends. A ball's own meridian is
            // carried only where a line along the axis closes it.
            Place::On => full && self.side == Side::Half(0.5),
            Place::Clear | Place::Towards => false,
            Place::End => back || tangent,
            Place::Slope => back,
            Place::Reaching => !segment,
            Place::Across | Place::Crossed => true,
        };
        if refused {
            Wanted::Refusal
        } else {
            Wanted::Body
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Wanted {
    Body,
    Refusal,
    /// Whether a boundary in no plane sweeps through itself is not decided, as
    /// it is not for lines: a side has to come to what one in its place does.
    AsALine,
}

fn cases(boundary: Boundary, sweep: f64) -> Vec<Case> {
    let mut all = Vec::new();
    for place in PLACES {
        for side in SEGMENTS.into_iter().chain(CURVES) {
            for turned in [false, true] {
                all.push(Case {
                    side,
                    place,
                    boundary,
                    sweep,
                    turned,
                });
            }
        }
    }
    all
}

/// What came of a case: a refusal, or what is wrong with the body.
fn outcome(case: &Case) -> Result<Vec<String>, OperationsError> {
    let mut topo = Topology::new();
    let body = case.revolved(&mut topo)?;
    let mut faults = Vec::new();
    let report = validate_solid(&topo, body).unwrap();
    if !report.is_valid() {
        faults.push(format!("invalid: {:?}", report.issues[0]));
    }
    let volume = case.volume();
    let mass = mass_properties(&topo, body).map_or(f64::NAN, |m| m.mass);
    if (mass / volume - 1.0).abs().partial_cmp(&1e-7) != Some(std::cmp::Ordering::Less) {
        faults.push(format!("mass {mass} for {volume}"));
    }
    let read = solid_volume(&topo, body, 0.05).unwrap_or(f64::NAN);
    if (read / volume - 1.0).abs().partial_cmp(&2e-3) != Some(std::cmp::Ordering::Less) {
        faults.push(format!("volume {read} for {volume}"));
    }
    match tessellate_solid_grouped_with_tolerance(&topo, body, 0.05, 0.5) {
        Ok((mesh, _)) => {
            let open = mesh_faults(&topo, body, &mesh);
            if open != (0, 0) {
                faults.push(format!("mesh {open:?}"));
            }
        }
        Err(e) => faults.push(format!("mesh {e}")),
    }
    Ok(faults)
}

fn check(boundary: Boundary, sweep: f64) {
    let mut wrong = Vec::new();
    // What the line in each place came to, by the way its wire runs.
    let mut lines = [String::new(), String::new()];
    for case in cases(boundary, sweep) {
        let label = case.label();
        let found = match outcome(&case) {
            Ok(faults) if faults.is_empty() => "built".to_string(),
            Ok(faults) => faults.join("; "),
            Err(e) => format!("refused: {e}"),
        };
        println!("TAB {label} => {found}");
        if case.side == Side::Line {
            lines[usize::from(case.turned)].clone_from(&found);
        }
        let kept = match case.wanted() {
            Wanted::Body => found == "built",
            Wanted::Refusal => found.starts_with("refused"),
            Wanted::AsALine => found == lines[usize::from(case.turned)],
        };
        if !kept {
            wrong.push(format!("{label}: {found}"));
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn sides_on_a_plane_by_a_quarter_turn() {
    check(Boundary::Plane, FRAC_PI_2);
}

#[test]
fn sides_on_a_plane_all_the_way_round() {
    check(Boundary::Plane, TAU);
}

#[test]
fn sides_on_a_flat_spline_by_a_quarter_turn() {
    check(Boundary::FlatSpline, FRAC_PI_2);
}

#[test]
fn sides_on_a_flat_spline_all_the_way_round() {
    check(Boundary::FlatSpline, TAU);
}

#[test]
fn sides_in_no_plane_by_a_quarter_turn() {
    check(Boundary::NoPlane, FRAC_PI_2);
}

#[test]
fn sides_in_no_plane_all_the_way_round() {
    check(Boundary::NoPlane, TAU);
}
