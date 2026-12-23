//! Exact supported profile regions and separate caps for material islands.
use super::{Face, FaceId, FaceSurface, OrientedEdge, Topology, Vec3, Wire, WireId};
use remus_check::properties::loop_nesting::face_loop_containment_defect;
use remus_check::validate::planar_regions::{PlanarRegions, planar_regions_with_domains};
use remus_geometry::bounds::curve::circle_arc_bounds;
use remus_math::{aabb::Aabb3, bvh::Bvh, curves::Circle3D, vec::Point3};
use remus_topology::edge::EdgeCurve;
use std::f64::consts::TAU;

pub(super) fn containment_error(
    topo: &Topology,
    face: FaceId,
    linear: f64,
) -> Option<crate::OperationsError> {
    labelled_containment_error(topo, face, linear, "extrude profile")
}

fn labelled_containment_error(
    topo: &Topology,
    face: FaceId,
    linear: f64,
    label: &str,
) -> Option<crate::OperationsError> {
    face_loop_containment_defect(topo, face, linear).map(|defect| {
        crate::OperationsError::InvalidInput {
            reason: format!("{label}: {defect}"),
        }
    })
}

/// One-sided preflight on the normalized planar boundaries. Unresolved
/// contacts and unsupported pairs supply no evidence of a crossing.
pub(super) fn check_boundaries(
    topo: &Topology,
    face: FaceId,
    normal: Vec3,
    linear: f64,
) -> Result<(), crate::OperationsError> {
    check_profile_boundaries(topo, face, normal, linear, "extrude profile")
}

/// [`check_boundaries`] for another sweep of a planar profile, with its
/// errors named by `label`. Trims must already be authoritative.
#[allow(clippy::redundant_pub_crate)]
pub(crate) fn check_profile_boundaries(
    topo: &Topology,
    face: FaceId,
    normal: Vec3,
    linear: f64,
    label: &str,
) -> Result<(), crate::OperationsError> {
    if let Some(error) = labelled_containment_error(topo, face, linear, label) {
        return Err(error);
    }
    let data = topo.face(face)?;
    let capacity = topo.wire(data.outer_wire())?.edges().len() + data.inner_wires().len();
    if capacity < 2 {
        return Ok(());
    }
    let mut spans = Vec::with_capacity(capacity);
    let mut boxes = Vec::with_capacity(capacity);
    let arc_label = format!("{label} arc");
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        let edges = topo.wire(wire)?.edges();
        for (index, oe) in edges.iter().enumerate() {
            let edge = topo.edge(oe.edge())?;
            let (span, bounds) = match edge.curve() {
                EdgeCurve::Line => {
                    let a = topo.vertex(oe.oriented_start(edge))?.point();
                    let b = topo.vertex(oe.oriented_end(edge))?.point();
                    let next_use = edges[(index + 1) % edges.len()];
                    let next = topo.edge(next_use.edge())?;
                    let continuation = if matches!(next.curve(), EdgeCurve::Line)
                        && oe.oriented_end(edge) == next_use.oriented_start(next)
                    {
                        let v = topo.vertex(next_use.oriented_end(next))?;
                        Some((v.point(), v.tolerance().max(next.tolerance().unwrap_or(0.))))
                    } else {
                        None
                    };
                    (Span::Line(a, b, continuation), Aabb3::from_points([a, b]))
                }
                EdgeCurve::Circle(c) => {
                    let (a, b) = super::source_curve_domain(edge, &arc_label)?;
                    (
                        Span::Arc(ArcSpan {
                            c,
                            lo: a.min(b),
                            hi: a.max(b),
                        }),
                        circle_arc_bounds(c, a, b).aabb(),
                    )
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => continue,
            };
            let tol = edge
                .tolerance()
                .unwrap_or(0.)
                .max(topo.vertex(edge.start())?.tolerance())
                .max(topo.vertex(edge.end())?.tolerance());
            boxes.push((spans.len(), bounds.expanded(linear)));
            spans.push((oe.edge(), span, tol + span.roundoff()));
        }
    }
    let crosses = |i: usize, j: usize| {
        let (id_a, a, ta) = spans[i];
        let (id_b, b, tb) = spans[j];
        // Two uses of one edge are a traversal question for the existing
        // winding check. Only compare distinct geometric edges here.
        id_a != id_b && a.crosses(b, normal, linear + ta + tb)
    };
    // Keep small sketches allocation-light and avoid an all-pairs
    // scan of fine polygonal profiles.
    let invalid = if spans.len() <= 16 {
        boxes.iter().any(|&(i, a)| {
            boxes[..i]
                .iter()
                .any(|&(j, b)| a.intersects(b) && crosses(i, j))
        })
    } else {
        let tree = Bvh::build(&boxes);
        let mut nearby = Vec::new();
        boxes.iter().any(|&(i, a)| {
            tree.query_overlap_into(&a, &mut nearby);
            nearby.iter().any(|&j| j < i && crosses(i, j))
        })
    };
    if invalid {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("{label} contains crossing or retraced edges"),
        });
    }
    Ok(())
}

#[derive(Clone, Copy)]
enum Span<'a> {
    Line(Point3, Point3, Option<(Point3, f64)>),
    Arc(ArcSpan<'a>),
}

#[derive(Clone, Copy)]
struct ArcSpan<'a> {
    c: &'a Circle3D,
    lo: f64,
    hi: f64,
}

fn straddles(a: f64, b: f64, band: f64) -> bool {
    (a < -band && b > band) || (b < -band && a > band)
}

// An edge may cross at the vertex joining two straight segments. Require
// actual collinearity in the stored geometry, not proximity to the line.
fn on_line(a: Point3, b: Point3, v: Point3) -> bool {
    use remus_math::{predicates::orient2d, vec::Point2};
    [(0, 1), (1, 2), (2, 0)].into_iter().all(|(i, j)| {
        let project = |p: Point3| Point2::new(p.0[i], p.0[j]);
        orient2d(project(a), project(b), project(v)) == 0.
    })
}

impl Span<'_> {
    // Allow for forming world-space points, projecting their differences
    // and reducing an anchored angle modulo a turn.
    fn roundoff(self) -> f64 {
        let size = |p: Point3| p.x().abs().max(p.y().abs()).max(p.z().abs());
        64. * f64::EPSILON
            * match self {
                Self::Line(a, b, _) => size(a).max(size(b)),
                Self::Arc(a) => {
                    size(a.c.center()) + a.c.radius() * (1. + a.lo.abs().max(a.hi.abs()))
                }
            }
    }

    fn crosses(self, other: Self, normal: Vec3, tol: f64) -> bool {
        match (self, other) {
            (Self::Line(a, b, ab), Self::Line(c, d, cd)) => {
                let splits = |p: Point3, q: Point3, x: Point3, y: Point3| {
                    let n = normal.cross(q - p);
                    straddles(n.dot(x - p), n.dot(y - p), tol * n.length())
                };
                let through_vertex =
                    |p: Point3, q: Point3, x: Point3, y: Point3, next: Option<(Point3, f64)>| {
                        let Some((z, z_tol)) = next else { return false };
                        let dir = q - p;
                        let n = normal.cross(dir);
                        let band = tol + z_tol + Self::Line(y, z, None).roundoff();
                        let gap = band * dir.length();
                        straddles(n.dot(x - p), n.dot(z - p), band * n.length())
                            && (y - p).dot(dir) > gap
                            && (q - y).dot(dir) > gap
                            && on_line(p, q, y)
                    };
                (splits(a, b, c, d) && splits(c, d, a, b))
                    || through_vertex(a, b, c, d, cd)
                    || through_vertex(c, d, a, b, ab)
            }
            (Self::Arc(arc), Self::Line(a, b, _)) | (Self::Line(a, b, _), Self::Arc(arc)) => {
                let Ok(dir) = (b - a).normalize() else {
                    return false;
                };
                let n = arc.c.normal().cross(dir);
                arc.c
                    .intersect_segment(a, b, tol)
                    .into_iter()
                    .any(|(_, t)| {
                        let p = arc.c.evaluate(t);
                        let room = (p - a).dot(dir).min((b - p).dot(dir));
                        arc.brackets(t, room, tol, |q| (q - a).dot(n))
                    })
            }
            (Self::Arc(a), Self::Arc(b)) => {
                if a.c.center() == b.c.center()
                    && a.c.radius().to_bits() == b.c.radius().to_bits()
                    && (a.c.normal() == b.c.normal() || a.c.normal() == -b.c.normal())
                {
                    // On the same carrier, an endpoint strictly inside the
                    // other span proves overlap. Midpoints cover equal spans.
                    return [(a, b), (b, a)].into_iter().any(|(x, y)| {
                        [x.lo, x.hi, x.lo.midpoint(x.hi)]
                            .into_iter()
                            .any(|t| y.clearance(y.c.project(x.c.evaluate(t))) > tol)
                    });
                }
                a.c.intersect_circle(b.c, tol).into_iter().any(|(_, t)| {
                    let p = a.c.evaluate(t);
                    let u = b.c.project(p);
                    let room = b.clearance(u) - (p - b.c.evaluate(u)).length();
                    a.brackets(t, room, tol, |q| (q - b.c.center()).length() - b.c.radius())
                })
            }
        }
    }
}

impl ArcSpan<'_> {
    // Lower bound on chord distance to either trim end, negative off
    // the arc. The nearer end is at most pi radians away along the span.
    fn clearance(self, t: f64) -> f64 {
        let s = (t - self.lo).rem_euclid(TAU);
        0.5 * self.c.radius() * s.min(self.hi - self.lo - s)
    }

    // A carrier hit is only a candidate. Prove a change of side on a
    // subarc too short to reach either trim's ends. Halving separates
    // close roots; a tangent or shared endpoint alone never straddles.
    fn brackets(self, t: f64, room: f64, tol: f64, side: impl Fn(Point3) -> f64) -> bool {
        let mut reach = 0.5 * room.min(self.clearance(t));
        while reach.is_finite() && reach > tol {
            let dt = reach / self.c.radius();
            if straddles(
                side(self.c.evaluate(t - dt)),
                side(self.c.evaluate(t + dt)),
                tol,
            ) {
                return true;
            }
            reach *= 0.5;
        }
        false
    }
}

pub(super) fn profile_regions(
    topo: &Topology,
    face: FaceId,
) -> Result<PlanarRegions, crate::OperationsError> {
    let count = topo.face(face)?.inner_wires().len();
    if count < 2 {
        return Ok(PlanarRegions {
            depths: vec![0; count],
            parents: vec![None; count],
        });
    }
    // Read exactly the ranges the existing normalizer will later write, on
    // missing trims only. This preflight does not mutate even the source
    // edges, so refused private sweeps and WASM calls preserve the document.
    let data = topo.face(face)?;
    let mut domains = std::collections::BTreeMap::new();
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            if edge.trim().is_none() && !matches!(edge.curve(), EdgeCurve::Line) {
                let range =
                    crate::reconstruct_legacy_edge_domain(topo, oe.edge(), "profile nesting")?;
                domains.insert(oe.edge(), range);
            }
        }
    }
    match planar_regions_with_domains(topo, face, &domains) {
        Ok(regions) => Ok(regions),
        Err(error) => Err(crate::OperationsError::Unsupported {
            operation: "profile sweep",
            reason: format!("profile nesting could not be certified: {error}"),
        }),
    }
}

#[allow(clippy::redundant_pub_crate)]
pub(crate) fn refuse_nested_profile(
    topo: &Topology,
    face: FaceId,
    operation: &str,
) -> Result<(), crate::OperationsError> {
    if profile_regions(topo, face)?
        .depths
        .iter()
        .any(|&depth| depth > 0)
    {
        return Err(crate::OperationsError::Unsupported {
            operation: "profile sweep",
            reason: format!("{operation} does not support nested inner wires"),
        });
    }
    Ok(())
}

pub(super) fn orient_profile_wire(
    topo: &mut Topology,
    wire: WireId,
    offset: Vec3,
    cw: bool,
) -> Result<WireId, crate::OperationsError> {
    let (normal, _) = remus_topology::builder::wire_plane(topo, wire)?;
    if (normal.dot(offset) < 0.) == cw {
        return Ok(wire);
    }
    let edges = topo
        .wire(wire)?
        .edges()
        .iter()
        .rev()
        .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
        .collect();
    Ok(topo.add_wire(Wire::new(edges, true)?))
}

pub(super) fn region_caps(
    topo: &mut Topology,
    outer: WireId,
    wires: &[WireId],
    regions: &PlanarRegions,
    surface: &FaceSurface,
    islands: &mut Vec<FaceId>,
) -> FaceId {
    let holes = wires
        .iter()
        .enumerate()
        .filter(|(i, _)| regions.depths[*i] == 0)
        .map(|(_, &wire)| wire)
        .collect();
    let main = topo.add_face(Face::new(outer, holes, surface.clone()));
    for (index, &wire) in wires.iter().enumerate() {
        if regions.depths[index].is_multiple_of(2) {
            continue;
        }
        let holes = wires
            .iter()
            .enumerate()
            .filter(|(i, _)| regions.parents[*i] == Some(index))
            .map(|(_, &wire)| wire)
            .collect();
        islands.push(topo.add_face(Face::new(wire, holes, surface.clone())));
    }
    main
}
