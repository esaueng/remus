//! Derived section traces on a junction ring: one loop of an unequal
//! perpendicular pair split into arcs, used forward by one support's face
//! and backward by the other's. Both radius orders, legitimate chart and
//! carrier variants, near-equal trims, and every refusal.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, exact_perpendicular_cylinder_sections,
};
use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point2, Point3, Vec2, Vec3};

use super::super::{
    CurveUseValidationError, validate_solid_pcurve_contracts, validate_solid_section_traces,
};
use crate::TopologyError;
use crate::coedge::PeriodicWinding;
use crate::edge::{Edge, EdgeCurve};
use crate::face::{Face, FaceId, FaceSurface};
use crate::pcurve::PCurve;
use crate::shell::Shell;
use crate::solid::{Solid, SolidId};
use crate::topology::Topology;
use crate::vertex::Vertex;
use crate::wire::{OrientedEdge, Wire};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const TOL: f64 = 1e-7;
const QUARTERS: [f64; 5] = [0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2, TAU];

/// A pair along X (run) and Z (branch) crossing at `center`, the run's
/// origin `50` back along it, as the pipe-tee exterior builds them.
fn pair(center: Point3, run: f64, branch: f64) -> (CylindricalSurface, CylindricalSurface) {
    (
        CylindricalSurface::with_ref_dir(center - X * 50.0, X, run, -Z).unwrap(),
        CylindricalSurface::with_ref_dir(center, Z, branch, X).unwrap(),
    )
}

fn carrier(
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
    loop_: usize,
) -> PerpendicularCylinderSectionCurve {
    let sections = exact_perpendicular_cylinder_sections(run, branch)
        .unwrap()
        .unwrap();
    PerpendicularCylinderSectionCurve::from_section(run, branch, &sections[loop_])
        .unwrap()
        .unwrap()
}

/// How a ring is built.
#[derive(Clone)]
struct Ring {
    run: CylindricalSurface,
    branch: CylindricalSurface,
    curve: PerpendicularCylinderSectionCurve,
    cuts: Vec<f64>,
    /// Store the reversed carrier (`S → −S`, side flipped) with each trim
    /// mirrored and each edge's ends swapped.
    reversed: bool,
    /// Use every arc the same way on both faces.
    same_way: bool,
    /// Leave the run's face out of the solid.
    branch_only: bool,
    /// Replace the run's face surface.
    run_surface: Option<FaceSurface>,
    /// Every vertex's tolerance and the validation tolerance.
    tolerance: f64,
}

impl Ring {
    fn new(run: CylindricalSurface, branch: CylindricalSurface) -> Self {
        let curve = carrier(&run, &branch, 0);
        Self {
            run,
            branch,
            curve,
            cuts: QUARTERS.to_vec(),
            reversed: false,
            same_way: false,
            branch_only: false,
            run_surface: None,
            tolerance: TOL,
        }
    }

    fn build(&self) -> (Topology, SolidId, [FaceId; 2]) {
        let mut topo = Topology::new();
        let tol = self.tolerance;
        let first = topo.add_vertex(Vertex::new(self.curve.evaluate(self.cuts[0]), tol));
        let mut from = first;
        let mut forward = Vec::new();
        let last = self.cuts.len() - 2;
        let stored = if self.reversed {
            self.curve.reversed().unwrap()
        } else {
            self.curve.clone()
        };
        for (i, span) in self.cuts.windows(2).enumerate() {
            let to = if i == last {
                first
            } else {
                topo.add_vertex(Vertex::new(self.curve.evaluate(span[1]), tol))
            };
            let section = EdgeCurve::PerpendicularCylinderSection(Box::new(stored.clone()));
            let edge = if self.reversed {
                let mut edge = Edge::new(to, from, section);
                edge.set_trim(Some((-span[1], -span[0])));
                edge
            } else {
                let mut edge = Edge::new(from, to, section);
                edge.set_trim(Some((span[0], span[1])));
                edge
            };
            forward.push((topo.add_edge(edge), !self.reversed));
            from = to;
        }
        let along: Vec<_> = forward
            .iter()
            .map(|&(e, f)| OrientedEdge::new(e, f))
            .collect();
        let back: Vec<_> = forward
            .iter()
            .rev()
            .map(|&(e, f)| OrientedEdge::new(e, f == self.same_way))
            .collect();
        let branch_wire = topo.add_wire(Wire::new(along, true).unwrap());
        let run_wire = topo.add_wire(Wire::new(back, true).unwrap());
        let branch_face = topo.add_face(Face::new(
            branch_wire,
            vec![],
            FaceSurface::Cylinder(self.branch.clone()),
        ));
        let run_surface = self
            .run_surface
            .clone()
            .unwrap_or_else(|| FaceSurface::Cylinder(self.run.clone()));
        let run_face = topo.add_face(Face::new(run_wire, vec![], run_surface));
        let faces = if self.branch_only {
            vec![branch_face]
        } else {
            vec![branch_face, run_face]
        };
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        (topo, solid, [branch_face, run_face])
    }

    fn validate(&self) -> Result<usize, CurveUseValidationError> {
        let (topo, solid, _) = self.build();
        let count = validate_solid_section_traces(&topo, solid, self.tolerance);
        // The general gate visits the same uses and agrees.
        match (
            &count,
            validate_solid_pcurve_contracts(&topo, solid, self.tolerance, 8),
        ) {
            (Ok(_), Ok(summary)) => {
                assert_eq!(summary.stored_pcurves, 0);
                assert_eq!(summary.validated_uses, 0);
            }
            (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
            (a, b) => panic!("gates disagree: {a:?} {b:?}"),
        }
        count
    }
}

/// `c` carried by another chart: axis negated or not, origin `shift` along
/// the axis, reference turned by `turn`.
fn rechart(c: &CylindricalSurface, negate: bool, shift: f64, turn: f64) -> CylindricalSurface {
    let axis = if negate { -c.axis() } else { c.axis() };
    let reference = c.x_axis() * turn.cos() + c.y_axis() * turn.sin();
    CylindricalSurface::with_ref_dir(c.origin() + c.axis() * shift, axis, c.radius(), reference)
        .unwrap()
}

fn orders() -> [(f64, f64); 4] {
    [(15.0, 12.0), (12.0, 15.0), (20.0, 3.0), (3.0, 20.0)]
}

#[test]
fn both_supports_validate_every_arc_in_both_radius_orders() {
    for (run, branch) in orders() {
        for loop_ in 0..2 {
            let (r, b) = pair(Point3::new(0.0, 0.0, 0.0), run, branch);
            let mut ring = Ring::new(r.clone(), b.clone());
            ring.curve = carrier(&r, &b, loop_);
            assert_eq!(ring.validate().unwrap(), 8, "{run} {branch} loop {loop_}");
        }
    }
}

#[test]
fn legitimate_charts_carriers_and_trims_validate() {
    let off_quarter = 0.37;
    for (run, branch) in orders() {
        let (r, b) = pair(Point3::new(0.0, 0.0, 0.0), run, branch);
        let base = Ring::new(r.clone(), b.clone());
        let mut cases: Vec<(&str, Ring, usize)> = Vec::new();
        for (negate, shift, turn) in [
            (true, 0.0, 0.0),
            (false, 7.0, off_quarter),
            (true, -3.5, 2.0 + off_quarter),
            (false, 0.0, -FRAC_PI_2 - off_quarter),
        ] {
            let mut ring = base.clone();
            ring.run = rechart(&r, negate, shift, turn);
            ring.branch = rechart(&b, !negate, -shift, -turn);
            cases.push(("rechart", ring, 8));
        }
        let mut reversed = base.clone();
        reversed.reversed = true;
        cases.push(("reversed carrier", reversed, 8));
        let mut reversed_rechart = base.clone();
        reversed_rechart.reversed = true;
        reversed_rechart.branch = rechart(&b, true, 1.0, off_quarter);
        cases.push(("reversed on a negated chart", reversed_rechart, 8));
        // Seams off the quarters: cuts and the charts' seams both turned.
        let mut off = base.clone();
        off.cuts = QUARTERS.iter().map(|q| q + off_quarter).collect();
        off.run = rechart(&r, false, 0.0, 1.1);
        cases.push(("off-quarter cuts", off, 8));
        // Arcs a nanoradian and an ulp long.
        let mut short = base.clone();
        short.cuts = vec![0.0, 1e-9, FRAC_PI_2, FRAC_PI_2.next_up(), PI, TAU];
        cases.push(("near-equal trims", short, 10));
        // An exact translation of everything.
        let offset = Vec3::new(64.0, -32.0, 0.5);
        let mut moved = base.clone();
        moved.run = r.translated(offset);
        moved.branch = b.translated(offset);
        moved.curve = base.curve.translated(offset).unwrap();
        cases.push(("translated", moved, 8));
        // A whole loop as one closed edge.
        let mut whole = base.clone();
        whole.cuts = vec![0.0, TAU];
        cases.push(("closed edge", whole, 2));
        for (label, ring, count) in cases {
            assert_eq!(
                ring.validate()
                    .unwrap_or_else(|e| panic!("{label} {run} {branch}: {e}")),
                count,
                "{label} {run} {branch}"
            );
        }
    }
}

fn refusal(ring: &Ring) -> CurveUseValidationError {
    ring.validate().expect_err("refused")
}

fn unavailable(error: &CurveUseValidationError) -> bool {
    matches!(
        error,
        CurveUseValidationError::SameParameterProofUnavailable {
            pcurve_type: "derived_section_trace",
            ..
        }
    )
}

#[test]
fn foreign_charts_and_supports_are_refused() {
    for (run, branch) in orders() {
        let (r, b) = pair(Point3::new(0.0, 0.0, 0.0), run, branch);
        let base = Ring::new(r.clone(), b.clone());
        let surfaces = [
            // One ulp of radius.
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(r.origin(), X, run.next_up(), -Z).unwrap(),
            ),
            // The other support's radius on the run's axis line.
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(r.origin(), X, branch, -Z).unwrap(),
            ),
            // A parallel axis line.
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(r.origin() + Y * 1.0, X, run, -Z).unwrap(),
            ),
            // An origin a nanometre and an ulp off the axis line.
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(r.origin() + Y * 1e-9, X, run, -Z).unwrap(),
            ),
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(
                    Point3::new(r.origin().x(), 0.0_f64.next_up(), 0.0),
                    X,
                    run,
                    -Z,
                )
                .unwrap(),
            ),
            // An axis a rounding unit off.
            FaceSurface::Cylinder(
                CylindricalSurface::with_ref_dir(r.origin(), Vec3::new(1.0, 1e-15, 0.0), run, -Z)
                    .unwrap(),
            ),
            // Not a cylinder.
            FaceSurface::Plane { normal: Z, d: 0.0 },
        ];
        for surface in surfaces {
            let mut ring = base.clone();
            let label = format!("{surface:?}");
            ring.run_surface = Some(surface);
            let error = refusal(&ring);
            assert!(unavailable(&error), "{label}: {error}");
        }
        // Both faces on one support.
        let mut twice = base.clone();
        twice.run_surface = Some(FaceSurface::Cylinder(b.clone()));
        assert!(unavailable(&refusal(&twice)));
    }
}

/// A chart origin `2⁶⁰` along the smaller support's axis cannot resolve the
/// loops; `2²⁶` back cannot either; `2¹⁰` can.
#[test]
fn unresolved_charts_are_refused() {
    let (r, b) = pair(Point3::new(0.0, 0.0, 0.0), 2.0, 1.0);
    for (shift, kept) in [
        (2f64.powi(60), false),
        (-(2f64.powi(26)), false),
        (1024.0, true),
    ] {
        let mut ring = Ring::new(r.clone(), b.clone());
        ring.branch = rechart(&b, false, shift, 0.0);
        match ring.validate() {
            Ok(count) => assert!(kept && count == 8, "{shift}"),
            Err(error) => assert!(!kept && unavailable(&error), "{shift}: {error}"),
        }
    }
}

#[test]
fn inconsistent_uses_are_refused() {
    let (r, b) = pair(Point3::new(0.0, 0.0, 0.0), 15.0, 12.0);
    let base = Ring::new(r, b);

    let mut same_way = base.clone();
    same_way.same_way = true;
    assert!(matches!(
        refusal(&same_way),
        CurveUseValidationError::Topology(TopologyError::NonManifold { .. })
    ));

    let mut alone = base.clone();
    alone.branch_only = true;
    assert!(matches!(
        refusal(&alone),
        CurveUseValidationError::Topology(TopologyError::NonManifold { .. })
    ));

    // The other loop's carrier between this loop's vertices, and a trim a
    // milliradian short of its vertex: the ends miss the vertices.
    let other =
        EdgeCurve::PerpendicularCylinderSection(Box::new(carrier(&base.run, &base.branch, 1)));
    let first_use = |topo: &Topology, face: FaceId| {
        let boundary = topo.face(face).unwrap().boundary_loops()[0];
        topo.face_loop(boundary).unwrap().coedges()[0]
    };
    for broken in 0..2 {
        let (mut topo, solid, faces) = base.build();
        let edge = topo.coedge(first_use(&topo, faces[0])).unwrap().edge();
        let stored = topo.edge_mut(edge).unwrap();
        if broken == 0 {
            // Setting a carrier drops the trim; keep this arc's.
            stored.set_curve(other.clone());
            stored.set_trim(Some((0.0, FRAC_PI_2)));
        } else {
            stored.set_trim(Some((0.0, FRAC_PI_2 - 1e-3)));
        }
        let result = validate_solid_section_traces(&topo, solid, TOL);
        assert!(
            matches!(
                result,
                Err(CurveUseValidationError::Topology(
                    TopologyError::SameRangeExceeded { .. }
                ))
            ),
            "{broken}: {result:?}"
        );
    }

    // A periodic lift with no pcurve to lift.
    let (mut topo, solid, faces) = base.build();
    let first = first_use(&topo, faces[0]);
    topo.set_coedge_periodic_winding(first, PeriodicWinding::new(1, 0))
        .unwrap();
    let error = validate_solid_section_traces(&topo, solid, TOL).unwrap_err();
    assert!(unavailable(&error), "{error}");

    // A stored pcurve on either support's use: the derived trace is the only
    // authority, so even a line through the right chart points is refused.
    for face in 0..2 {
        let (mut topo, solid, faces) = base.build();
        let first = first_use(&topo, faces[face]);
        let line = Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        topo.set_coedge_pcurve(first, PCurve::new(Curve2D::Line(line), 0.0, FRAC_PI_2))
            .unwrap();
        let error = validate_solid_section_traces(&topo, solid, TOL).unwrap_err();
        assert!(unavailable(&error), "face {face}: {error}");
    }

    // Bad tolerances.
    let (topo, solid, _) = base.build();
    for tolerance in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            validate_solid_section_traces(&topo, solid, tolerance),
            Err(CurveUseValidationError::InvalidTolerance { .. })
        ));
    }
}

/// A solid with no section edge costs nothing and counts nothing.
#[test]
fn legacy_solids_count_no_derived_uses() {
    let mut topo = Topology::new();
    let circle = remus_math::curves::Circle3D::new(Point3::new(0.0, 0.0, 0.0), Z, 2.0).unwrap();
    let v = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), TOL));
    let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
    edge.set_trim(Some((0.0, TAU)));
    let edge = topo.add_edge(edge);
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: Z, d: 0.0 },
    ));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    assert_eq!(validate_solid_section_traces(&topo, solid, TOL).unwrap(), 0);
    let summary = validate_solid_pcurve_contracts(&topo, solid, TOL, 8).unwrap();
    assert_eq!(summary.boundary_uses, 1);
    assert_eq!(summary.stored_pcurves, 0);
}

/// The start vertex of the first edge `face` uses.
fn first_vertex(topo: &Topology, face: FaceId) -> crate::vertex::VertexId {
    let boundary = topo.face(face).unwrap().boundary_loops()[0];
    let first = topo.face_loop(boundary).unwrap().coedges()[0];
    let edge = topo.coedge(first).unwrap().edge();
    topo.edge(edge).unwrap().start()
}

/// A whole loop stored as one closed edge whose anchored trim subtracts to
/// one rounding unit over 2π (`1.8 + 2π − 1.8`): the strict domain's closed
/// turn, accepted on both supports and both ways round, as is the reversed
/// carrier's mirrored trim. An open arc that long is still refused, and the
/// closed edge still answers for its vertex.
#[test]
fn an_anchored_closed_turn_an_ulp_over_two_pi_validates_both_ways() {
    let (start, end) = (1.8_f64, 1.8 + TAU);
    assert!(end - start > TAU, "the trim must overrun by rounding");
    for (run, branch) in orders() {
        let (r, b) = pair(Point3::new(0.0, 0.0, 0.0), run, branch);
        let mut whole = Ring::new(r, b);
        whole.cuts = vec![start, end];
        assert_eq!(whole.validate().unwrap(), 2, "{run} {branch}");
        let mut reversed = whole.clone();
        reversed.reversed = true;
        assert_eq!(reversed.validate().unwrap(), 2, "reversed {run} {branch}");

        // The closed edge's vertex moved off the loop: the ends miss it.
        let (mut topo, solid, faces) = whole.build();
        let vertex = first_vertex(&topo, faces[0]);
        let moved = whole.curve.evaluate(start + 1e-3);
        topo.vertex_mut(vertex).unwrap().set_point(moved);
        assert!(matches!(
            validate_solid_section_traces(&topo, solid, TOL),
            Err(CurveUseValidationError::Topology(
                TopologyError::SameRangeExceeded { .. }
            ))
        ));

        // An open arc of the same overrun is no strict domain.
        let (mut topo, solid, faces) = Ring::new(whole.run.clone(), whole.branch.clone()).build();
        let boundary = topo.face(faces[0]).unwrap().boundary_loops()[0];
        let first = topo.face_loop(boundary).unwrap().coedges()[0];
        let edge = topo.coedge(first).unwrap().edge();
        topo.edge_mut(edge).unwrap().set_trim(Some((start, end)));
        assert!(validate_solid_section_traces(&topo, solid, TOL).is_err());
    }
}

/// A ring at radii `1e-200` and `2e-200` with every tolerance `1e-210`:
/// it validates, and a vertex moved `1e-200` off it is caught, though the
/// squared distance underflows to zero.
#[test]
fn a_tiny_ring_measures_its_vertex_deviation_without_underflow() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (big, small, tol) = (2e-200, 1e-200, 1e-210);
    let run = CylindricalSurface::with_ref_dir(origin, X, big, -Z).unwrap();
    let branch = CylindricalSurface::with_ref_dir(origin, Z, small, X).unwrap();
    let mut ring = Ring::new(run, branch);
    ring.tolerance = tol;
    assert_eq!(ring.validate().unwrap(), 8);

    let (mut topo, solid, faces) = ring.build();
    let displacement = Vec3::new(0.0, 0.0, 1e-200);
    assert!(
        displacement.length_squared() <= 0.0,
        "the square must underflow"
    );
    let vertex = first_vertex(&topo, faces[0]);
    let moved = topo.vertex(vertex).unwrap().point() + displacement;
    topo.vertex_mut(vertex).unwrap().set_point(moved);
    let result = validate_solid_section_traces(&topo, solid, tol);
    let Err(CurveUseValidationError::Topology(TopologyError::SameRangeExceeded {
        max_deviation,
        ..
    })) = result
    else {
        panic!("{result:?}");
    };
    assert!((max_deviation - 1e-200).abs() <= 1e-210, "{max_deviation}");
}
