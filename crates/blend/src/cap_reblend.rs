//! Rebuild a rounded planar cap where its old rim meets joined supports.
//!
//! The cap's rolling-ball centres lie in its inward parallel plane. Their
//! contour on the inward offsets of the retained supports determines the new
//! contact curves. A band rolled on an axial cylinder or torus is an exact
//! torus whose two contacts are exact circles. This builder is explicitly
//! approximate on walked corner carriers; callers must preserve that quality
//! and validate the assembled body.

mod measured;
pub use measured::{
    MeasuredCarrier, sampled_canal_measured, sampled_project_measured,
    sampled_section_centre_measured,
};
mod restore;
mod smooth;
pub use restore::{SupportExtension, restore_joined_support_limits_in_place};
pub use smooth::{placed_carrier, verified_corner_record};
mod unjoin;
pub use unjoin::restore_unjoined_cap_in_place;
mod touch;
mod wedged;
pub use touch::{rebuild_touching_cap_in_place, restore_touching_support_limits_in_place};
mod flush;
pub use flush::rebuild_flush_cap_in_place;

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::body_edit::EditScope;
use crate::builder_utils::add_certified_curve_edge;
use crate::section::CircSection;
use crate::trimmer::{self, CutPiece};
use crate::{BlendEngine, BlendError, BlendFaceOrigins, BlendResult};

/// Explicit permission and work bound for the sampled cap-corner construction.
#[derive(Clone, Copy, Debug)]
pub struct CapReblendApproximation {
    /// Maximum number of stations on each contact contour.
    pub stations: usize,
}

/// A reconstructed cap with its approximation disclosed to the caller.
pub struct CapReblendOutcome {
    /// Constructed body and construction-derived face origins.
    pub result: BlendResult,
    /// Number of stations used per sampled corner; zero when the
    /// reconstruction sampled none.
    pub corner_stations: usize,
    /// Surviving children of split source edges, recorded by construction.
    pub edge_images: Vec<(EdgeId, EdgeId)>,
}

#[derive(Clone)]
struct Node {
    edge: EdgeId,
    parameter: f64,
    faces: [FaceId; 2],
    point: Point3,
    center: Point3,
    vertex: Option<VertexId>,
    top_vertex: Option<VertexId>,
    cross_edge: Option<EdgeId>,
    /// Distance from the node to the axial analytic supports it borders,
    /// when small enough for exact band contacts to share its vertices.
    exact_residual: Option<f64>,
    /// A contour end inside its support rather than on a boundary edge:
    /// the canal contact of a wedged ball.
    interior: bool,
}

struct Support {
    face: FaceId,
    a: usize,
    b: usize,
    sections: Vec<CircSection>,
    surface: FaceSurface,
    /// The exact contact circles of a band rolled on an analytic support;
    /// `None` for a sampled corner, whose contacts stay station polylines.
    exact: Option<ExactContacts>,
    lower_edge: Option<EdgeId>,
    upper_edge: Option<EdgeId>,
    /// The sampled contacts: every section's ends, short of the wedged
    /// sections' torus trim and their collapsed cap side.
    lower_points: Vec<Point3>,
    upper_points: Vec<Point3>,
}

/// What a wedged node adds: the torus band's lower end, off the node edge,
/// and the trim from the node vertex to it along the torus.
struct WedgeEdges {
    lower: VertexId,
    bridge: EdgeId,
}

/// The two contacts of a band rolled on an axial analytic support: the
/// support contact and the cap contact are coaxial circles traversed over
/// one shared angular span, from the band's start node to its end node.
struct ExactContacts {
    lower: Circle3D,
    upper: Circle3D,
    span: (f64, f64),
}

fn refusal(reason: impl Into<String>) -> BlendError {
    BlendError::InvalidInput {
        reason: reason.into(),
    }
}
fn height(point: Point3, axis: Vec3) -> f64 {
    (point - Point3::new(0.0, 0.0, 0.0)).dot(axis)
}
fn live(map: &remus_math::det_hash::DetHashMap<FaceId, FaceId>, face: FaceId) -> FaceId {
    map.get(&face).copied().unwrap_or(face)
}
fn outward(surface: &FaceSurface, reversed: bool, point: Point3) -> Result<Vec3, BlendError> {
    let (u, v) = surface
        .project_point(point)
        .ok_or_else(|| refusal("cap support projection failed"))?;
    let normal = surface.normal(u, v);
    Ok(if reversed { -normal } else { normal })
}
fn edge_point(topo: &Topology, edge: EdgeId, t: f64) -> Result<Point3, BlendError> {
    let data = topo.edge(edge)?;
    Ok(data.curve().evaluate_with_endpoints(
        t,
        topo.vertex(data.start())?.point(),
        topo.vertex(data.end())?.point(),
    ))
}
fn edge_domain(topo: &Topology, edge: EdgeId) -> Result<(f64, f64), BlendError> {
    topo.edge(edge)?
        .strict_domain()
        .map_err(|error| refusal(format!("cap edge has no parameter authority: {error}")))
}

fn roots(
    topo: &Topology,
    solid: SolidId,
    cap: FaceId,
    rims: &[FaceId],
    axis: Vec3,
    level: f64,
    radius: f64,
) -> Result<Vec<Node>, BlendError> {
    let adjacency = topo.build_adjacency(solid)?;
    let mut nodes = Vec::new();
    for edge in solid_edges(topo, solid)? {
        let adjacent = adjacency.faces_for_edge(edge);
        let [a, b] = adjacent else { continue };
        if a == b
            || [*a, *b]
                .iter()
                .any(|face| *face == cap || rims.contains(face))
        {
            continue;
        }
        let fa = topo.face(*a)?;
        let fb = topo.face(*b)?;
        let witness = if fa.surface().is_analytic() && !fa.surface().is_planar() {
            fa
        } else if fb.surface().is_analytic() && !fb.surface().is_planar() {
            fb
        } else {
            continue;
        };
        let value = |t| -> Result<f64, BlendError> {
            let point = edge_point(topo, edge, t)?;
            let normal = outward(witness.surface(), witness.is_reversed(), point)?;
            Ok(height(point - normal * radius, axis) - level)
        };
        let (t0, t1) = edge_domain(topo, edge)?;
        let mut hits = Vec::new();
        for i in 0..128 {
            let mut lo = t0 + (t1 - t0) * (f64::from(i) / 128.0);
            let mut hi = t0 + (t1 - t0) * (f64::from(i + 1) / 128.0);
            let flo = value(lo)?;
            let fhi = value(hi)?;
            if flo.abs() < 1e-10 || fhi.abs() < 1e-10 {
                return Err(refusal(
                    "cap contour meets an existing vertex or unresolved tangent",
                ));
            }
            if flo * fhi > 0.0 {
                continue;
            }
            for _ in 0..60 {
                let mid = f64::midpoint(lo, hi);
                if value(mid)? * flo > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let parameter = f64::midpoint(lo, hi);
            let point = edge_point(topo, edge, parameter)?;
            let normal = outward(witness.surface(), witness.is_reversed(), point)?;
            let center = point - normal * radius;
            if (height(center, axis) - level).abs() > 1e-7 {
                return Err(refusal("cap contour root is discontinuous"));
            }
            hits.push((point, center, parameter));
        }
        if hits.len() > 1 {
            return Err(refusal(
                "cap contour has multiple crossings on one boundary",
            ));
        }
        if let Some((point, center, parameter)) = hits.pop() {
            nodes.push(Node {
                edge,
                parameter,
                faces: [*a, *b],
                point,
                center,
                vertex: None,
                top_vertex: None,
                cross_edge: None,
                exact_residual: None,
                interior: false,
            });
        }
    }
    Ok(nodes)
}

/// Remove the old cap-ring excursion from an axial support's periodic wire.
/// Its two seam uses meet at the same lower vertex, so removing the complete
/// excursion preserves the lower boundary. The new contour replaces the old
/// ring. Its excluded angular wedge supplies a chart seam outside the kept
/// support, including when the new contour lies above the old seam endpoint.
fn detach_cap_detours(
    topo: &mut Topology,
    solid: SolidId,
    rim: FaceId,
    nodes: &[Node],
    axis: Vec3,
    replacements: &mut remus_math::det_hash::DetHashMap<FaceId, FaceId>,
) -> Result<(), BlendError> {
    let adjacency = topo.build_adjacency(solid)?;
    let mut supports: BTreeMap<FaceId, Vec<Point3>> = BTreeMap::new();
    for node in nodes {
        for &face in &node.faces {
            supports.entry(face).or_default().push(node.point);
        }
    }
    for (id, contacts) in supports {
        let face = topo.face(id)?.clone();
        let FaceSurface::Cylinder(cylinder) = face.surface() else {
            continue;
        };
        if cylinder.axis().cross(axis).length() > 1e-10 || face.is_reversed() {
            continue;
        }
        if contacts.len() != 2 || !face.inner_wires().is_empty() {
            return Err(refusal(
                "periodic cap support is not one bounded outer loop",
            ));
        }
        let wire = topo.wire(face.outer_wire())?.edges().to_vec();
        let mut detour = None;
        for start in 0..wire.len() {
            let seam = wire[start];
            let data = topo.edge(seam.edge())?;
            if !matches!(data.curve(), EdgeCurve::Line) {
                continue;
            }
            let span = topo.vertex(data.end())?.point() - topo.vertex(data.start())?.point();
            if span.cross(axis).length() > 1e-7 {
                continue;
            }
            for length in 3..wire.len() {
                let end = (start + length - 1) % wire.len();
                if wire[end].edge() != seam.edge() || wire[end].is_forward() == seam.is_forward() {
                    continue;
                }
                let ring_excursion = (1..length - 1).all(|offset| {
                    adjacency
                        .faces_for_edge(wire[(start + offset) % wire.len()].edge())
                        .contains(&rim)
                });
                if ring_excursion && detour.replace((start, length)).is_some() {
                    return Err(refusal(
                        "periodic cap support has ambiguous ring excursions",
                    ));
                }
            }
        }
        let Some((start, length)) = detour else {
            continue;
        };
        let kept: Vec<_> = (length..wire.len())
            .map(|offset| wire[(start + offset) % wire.len()])
            .collect();
        if kept.len() < 3 {
            return Err(refusal(
                "removing the cap excursion collapses its support boundary",
            ));
        }
        let radial = |point: Point3| {
            let delta = point - cylinder.origin();
            (delta - axis * delta.dot(axis)).normalize()
        };
        let a = radial(contacts[0])?;
        let b = radial(contacts[1])?;
        if a.dot(b) <= -1.0 + 1e-8 {
            return Err(refusal(
                "cap support does not have a unique excluded chart wedge",
            ));
        }
        let reference = (a + b).normalize()?;
        let surface = CylindricalSurface::with_ref_dir(
            cylinder.origin(),
            cylinder.axis(),
            cylinder.radius(),
            reference,
        )?;
        let wire_id = topo.add_wire(Wire::new(kept, true)?);
        let replacement = Face::new(wire_id, vec![], FaceSurface::Cylinder(surface));
        replacements.insert(id, topo.add_face(replacement));
    }
    Ok(())
}

/// The centre field of a sampled, constant-radius circular-section band.
/// Its two degree-one contact rows and weighted quadratic apex retain each
/// section's centre. Reading this continuous field avoids differentiating
/// across the sampled band's C0 station knots.
struct CanalNormal<'a> {
    /// The stored carrier, or the ruled station read of a smooth one,
    /// regenerated from its record ([`smooth::recorded_read`]).
    surface: std::borrow::Cow<'a, remus_math::nurbs::surface::NurbsSurface>,
    /// The face's own smooth corner carrier when `surface` is its ruled
    /// read: contours are solved on it, so their contacts lie on the face
    /// they trim (the ruled read is off it by up to its chord error).
    stored: Option<&'a remus_math::nurbs::surface::NurbsSurface>,
    sign: f64,
    /// The common radius, or the largest of a variable-radius carrier.
    radius: f64,
    /// Each station's ball radius (zero for an unresolved station).
    radii: Vec<f64>,
    /// Each station's ball centre on a variable-radius carrier, whose
    /// sections are the balls' characteristic circles rather than great
    /// circles; empty when the section centres are the ball centres.
    centres: Vec<Point3>,
    /// Stations whose section is resolved (all of them for a strict read);
    /// a measured read leaves out collapsed sections at either end.
    resolved: std::ops::Range<usize>,
    /// Whether the sections are only measured, not certified, to be the
    /// rolling balls' characteristic circles (a walked transition): the
    /// carrier's normal is then read off its own surface, not the radial
    /// field of its sections.
    measured: bool,
}

/// How strictly a sampled carrier's stations must agree.
#[derive(Clone, Copy)]
enum StationCheck {
    /// The construction family exactly: every station resolved, one radius
    /// to round-off.
    Strict,
    /// A walked carrier read for measurement: stations agree on one radius
    /// within `measured::MEASURED_RADIUS_DRIFT`, and a run of collapsed sections (a
    /// band riding out to a tangent point) may close either end. A carrier
    /// whose ball radius evolves (an unequal boss corner's ramp from its
    /// seam radius to its shoulder radius) is read too when its station
    /// radii change smoothly, at most `VARIABLE_RADIUS_STEP` from one
    /// station to the next; the caller measures each station at its own
    /// radius.
    Measured,
}

/// Largest relative change of the section radius between two neighbouring
/// stations of a variable-radius carrier read for measurement.
const VARIABLE_RADIUS_STEP: f64 = 2e-2;

/// The direction of a rail through its stations at `index`: the derivative
/// of the three-point quadratic through it and its neighbours by chord
/// length, second order however unevenly the stations are spaced (a
/// station is inserted where the boss's own seam crosses a corner).
fn rail_direction(
    rail: &[Point3],
    index: usize,
    resolved: std::ops::Range<usize>,
) -> Result<Vec3, BlendError> {
    let (a, b, c, end) = if index == resolved.start {
        (index, index + 1, index + 2, 0)
    } else if index + 1 == resolved.end {
        (index - 2, index - 1, index, 2)
    } else {
        (index - 1, index, index + 1, 1)
    };
    let (d1, d2) = (rail[b] - rail[a], rail[c] - rail[b]);
    let (h1, h2) = (d1.length(), d2.length());
    if h1 <= 0.0 || h2 <= 0.0 {
        return Err(refusal("variable-radius carrier has coincident stations"));
    }
    // Divided differences of the quadratic through the three stations.
    let (s1, s2) = (d1 * (1.0 / h1), d2 * (1.0 / h2));
    let curvature = (s2 - s1) * (1.0 / (h1 + h2));
    Ok(match end {
        0 => s1 - curvature * h1,
        2 => s2 + curvature * h2,
        _ => s1 + curvature * h1,
    })
}

/// The ball behind each resolved station of a variable-radius carrier.
///
/// The envelope of a sphere family touches each sphere along its
/// characteristic circle, which is not a great circle when the radius
/// changes: the ball's centre is off the section's plane, on its axis. The
/// envelope's normal at a section end is the ball's radius there, normal
/// to both the section circle and the contact rail, so the centre is where
/// that normal line meets the section axis. Both ends must name one centre
/// (a carrier off the family is refused). On return `radii` holds each
/// station's ball radius; a great-circle section yields its own centre.
fn ball_centres(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    resolved: std::ops::Range<usize>,
    radii: &mut [f64],
) -> Result<Vec<Point3>, BlendError> {
    let rows = surface.control_points();
    let weights = surface.weights();
    let n = rows[0].len();
    let mut centres = vec![Point3::new(0.0, 0.0, 0.0); n];
    for index in resolved.clone() {
        let (first, apex, last) = (rows[0][index], rows[1][index], rows[2][index]);
        let square = weights[1][index] * weights[1][index];
        let middle = first + (last - first) * 0.5;
        let circle = middle + (middle - apex) * (square / (1.0 - square));
        let axis = (first - circle).cross(last - circle).normalize()?;
        if resolved.len() < 3 {
            return Err(refusal("variable-radius carrier has too few sections"));
        }
        let mut offsets = [0.0; 2];
        for (slot, row) in [0_usize, 2].into_iter().enumerate() {
            let contact = rows[row][index];
            let rail = rail_direction(&rows[row], index, resolved.clone())?;
            let normal = axis.cross(contact - circle).cross(rail).normalize()?;
            // c = circle + s·axis with c − contact parallel to the normal.
            let across = axis.cross(normal);
            let denominator = across.dot(across);
            if denominator < 1e-12 {
                return Err(refusal(
                    "variable-radius carrier normal runs along its section axis",
                ));
            }
            offsets[slot] = -(circle - contact).cross(normal).dot(across) / denominator;
        }
        let scale = (first - circle).length();
        if (offsets[0] - offsets[1]).abs() > 1e-4 * scale {
            return Err(refusal(
                "variable-radius carrier sections are not one ball's characteristic circles",
            ));
        }
        let centre = circle + axis * (0.5 * (offsets[0] + offsets[1]));
        centres[index] = centre;
        radii[index] = (first - centre).length();
    }
    Ok(centres)
}

/// Largest middle weight of a resolved circular section: above it the
/// section's turn is too small to locate its centre.
const RESOLVED_WEIGHT: f64 = 0.999;

impl<'a> CanalNormal<'a> {
    /// The resolved span holding `v`: its first station and the fraction
    /// of the way to the next.
    fn span(&self, v: f64) -> Result<(usize, f64), BlendError> {
        let n = self.surface.control_points()[0].len();
        let knots = self.surface.knots_v();
        let mut index = knots
            .partition_point(|&knot| knot <= v)
            .saturating_sub(2)
            .min(n - 2);
        // The last resolved station closes the last resolved span.
        if index + 1 >= self.resolved.end && v <= knots[self.resolved.end] {
            index = self.resolved.end - 2;
        }
        if index < self.resolved.start || index + 1 >= self.resolved.end {
            return Err(refusal("sampled carrier section has collapsed there"));
        }
        let lo = knots[index + 1];
        let hi = knots[index + 2];
        if hi <= lo {
            return Err(refusal("cap canal station has no parameter extent"));
        }
        Ok((index, ((v - lo) / (hi - lo)).clamp(0.0, 1.0)))
    }

    fn centre(&self, v: f64) -> Result<Point3, BlendError> {
        let surface: &remus_math::nurbs::surface::NurbsSurface = &self.surface;
        let (index, fraction) = self.span(v)?;
        if !self.centres.is_empty() {
            let (a, b) = (self.centres[index], self.centres[index + 1]);
            return Ok(a + (b - a) * fraction);
        }
        let p = |row: usize| {
            surface.control_points()[row][index]
                + (surface.control_points()[row][index + 1] - surface.control_points()[row][index])
                    * fraction
        };
        let w0 = surface.weights()[1][index];
        let w1 = surface.weights()[1][index + 1];
        let weight = w0 + (w1 - w0) * fraction;
        let a = surface.control_points()[1][index];
        let b = surface.control_points()[1][index + 1];
        let apex = a + (b - a) * (fraction * w1 / weight);
        let first = p(0);
        let last = p(2);
        let middle = first + (last - first) * 0.5;
        let square = weight * weight;
        Ok(middle + (middle - apex) * (square / (1.0 - square)))
    }
    fn new(face: &'a remus_topology::face::Face) -> Result<Self, BlendError> {
        Self::read(face, StationCheck::Strict)
    }

    /// The strict read, or else the measured one: a corner the cap contour
    /// crosses may be a walked transition (a smaller convex band run into a
    /// seam round), whose stations agree on one radius only to the walk's
    /// tolerance and close on collapsed sections. Its resolved stations
    /// still give the rolling sections the contour is solved on; a contour
    /// that reaches a collapsed section refuses.
    fn contour_field(face: &'a remus_topology::face::Face) -> Result<Self, BlendError> {
        Self::new(face)
            .or_else(|strict| Self::read(face, StationCheck::Measured).map_err(|_| strict))
    }

    fn read(face: &'a remus_topology::face::Face, check: StationCheck) -> Result<Self, BlendError> {
        let FaceSurface::Nurbs(stored) = face.surface() else {
            return Err(refusal("expected circular-section corner"));
        };
        // A strict read sees an equal-radius boss corner's smooth carrier
        // through the ruled stations its record regenerates; a measured
        // read (recognition) reads the carrier as it is stored.
        let (carrier, smooth_source) = match check {
            StationCheck::Strict => match smooth::recorded_read(stored)? {
                Some(ruled) => (std::borrow::Cow::Owned(ruled), Some(stored)),
                None => (std::borrow::Cow::Borrowed(stored), None),
            },
            StationCheck::Measured => (std::borrow::Cow::Borrowed(stored), None),
        };
        let surface: &remus_math::nurbs::surface::NurbsSurface = &carrier;
        if surface.degree_u() != 2
            || surface.degree_v() != 1
            || surface.control_points().len() != 3
            || surface.domain_u() != (0.0, 1.0)
            || surface.domain_v() != (0.0, 1.0)
        {
            return Err(refusal("cap corner is outside the circular-section family"));
        }
        if surface.knots_u().len() != 6
            || surface.knots_u()[..3]
                .iter()
                .any(|k| k.to_bits() != 0.0_f64.to_bits())
            || surface.knots_u()[3..]
                .iter()
                .any(|k| k.to_bits() != 1.0_f64.to_bits())
        {
            return Err(refusal("cap corner has no clamped circular-section domain"));
        }
        let n = surface.control_points()[0].len();
        if n < 2
            || surface.control_points().iter().any(|row| row.len() != n)
            || surface.weights().len() != 3
            || surface.weights().iter().any(|row| row.len() != n)
        {
            return Err(refusal("cap corner has inconsistent station rows"));
        }
        let drift = match check {
            StationCheck::Strict => 1e-8,
            StationCheck::Measured => measured::MEASURED_RADIUS_DRIFT,
        };
        let collapsed = |index: usize| {
            let weight = surface.weights()[1][index];
            (RESOLVED_WEIGHT..=1.0).contains(&weight)
        };
        let resolved = match check {
            StationCheck::Strict => 0..n,
            StationCheck::Measured => {
                let start = (0..n).find(|&index| !collapsed(index)).unwrap_or(n);
                let end = (0..n)
                    .rfind(|&index| !collapsed(index))
                    .map_or(start, |index| index + 1);
                start..end
            }
        };
        if resolved.len() < 2 {
            return Err(refusal("cap corner has no circular sections"));
        }
        let mut expected = None;
        let mut variable = false;
        let mut radii = vec![0.0; n];
        for index in 0..n {
            let weight = surface.weights()[1][index];
            if surface.weights()[0][index].to_bits() != 1.0_f64.to_bits()
                || surface.weights()[2][index].to_bits() != 1.0_f64.to_bits()
                || (resolved.contains(&index) && !(0.1..RESOLVED_WEIGHT).contains(&weight))
            {
                return Err(refusal(
                    "cap corner has an unresolved or degenerate circular section",
                ));
            }
            if !resolved.contains(&index) {
                continue;
            }
            let first = surface.control_points()[0][index];
            let last = surface.control_points()[2][index];
            let apex = surface.control_points()[1][index];
            let middle = first + (last - first) * 0.5;
            let square = weight * weight;
            let centre = middle + (middle - apex) * (square / (1.0 - square));
            let radius = (first - centre).length();
            let source = *expected.get_or_insert(radius);
            if !radius.is_finite()
                || radius <= 0.0
                || (radius - (last - centre).length()).abs() > radius * drift + 1e-9
            {
                return Err(refusal(
                    "cap corner does not retain one circular-section radius",
                ));
            }
            if (radius - source).abs() > radius * drift + 1e-9 {
                if !matches!(check, StationCheck::Measured) {
                    return Err(refusal(
                        "cap corner does not retain one circular-section radius",
                    ));
                }
                variable = true;
            }
            radii[index] = radius;
        }
        let mut largest = expected.ok_or_else(|| refusal("cap corner has no circular sections"))?;
        let mut centres = Vec::new();
        if variable {
            centres = ball_centres(surface, resolved.clone(), &mut radii)?;
            largest = radii[resolved.start];
            for pair in radii[resolved.clone()].windows(2) {
                if (pair[1] - pair[0]).abs() > VARIABLE_RADIUS_STEP * pair[0].min(pair[1]) {
                    return Err(refusal(
                        "cap corner does not retain one circular-section radius",
                    ));
                }
                largest = largest.max(pair[1]);
            }
        }
        let mut field = Self {
            surface: carrier.clone(),
            stored: smooth_source,
            sign: 1.0,
            radius: largest,
            radii,
            centres,
            resolved,
            measured: matches!(check, StationCheck::Measured),
        };
        // Probe the middle of the resolved stations (the whole carrier on a
        // strict read, so its middle span holds v = 0.5 as before).
        let probe_v = if field.resolved.len() == n {
            0.5
        } else {
            let middle = field.resolved.start + field.resolved.len() / 2 - 1;
            0.5 * (surface.knots_v()[middle + 1] + surface.knots_v()[middle + 2])
        };
        let point = surface.evaluate(0.5, probe_v);
        let radial = (point - field.centre(probe_v)?).normalize()?;
        let mut outward = surface.normal(0.5, probe_v)?;
        if face.is_reversed() {
            outward = -outward;
        }
        let alignment = outward.dot(radial);
        if alignment.abs() < 0.9 {
            return Err(refusal(
                "cap corner normal does not follow its rolling sections",
            ));
        }
        field.sign = alignment.signum();
        Ok(field)
    }
    /// The `v` span of the resolved stations: the whole carrier on a strict
    /// read, short of its collapsed end sections on a measured one.
    fn resolved_v(&self) -> (f64, f64) {
        let knots = self.surface.knots_v();
        let n = self.surface.control_points()[0].len();
        if self.resolved.len() == n {
            return (0.0, 1.0);
        }
        (knots[self.resolved.start + 1], knots[self.resolved.end])
    }
    /// The outward contact normal at `(u, v)`: the radial field of the
    /// sections on a strict read, the carrier's own normal in the span
    /// holding `v` (the one after it at a station) on a measured one.
    fn normal(&self, u: f64, v: f64) -> Result<Vec3, BlendError> {
        let (index, _) = self.span(v)?;
        self.span_normal(u, v, index)
    }

    /// [`Self::normal`] at `(u, v)` read in span `index` (between stations
    /// `index` and `index + 1`), so a station's two spans can be told apart.
    ///
    /// A walked transition's sections are arcs of one radius, but not the
    /// characteristic circles of the sweep they sample: their planes lean
    /// off the ball path, and their radial field leans off the carrier by
    /// degrees (7.6 degrees on the R1.5-band / R4-seam transition of the
    /// Gentle-Gecko). A contour solved on that field lands off the
    /// carrier's true contact and folds where it leaves an exact neighbour.
    /// Nor does a field blended across stations follow the carrier: one
    /// displaced station tilts it by degrees on the spans beside it. The
    /// contact's normal is the carrier's own, from the derivatives of the
    /// span itself (its analytic partials). The carrier is linear between
    /// stations, so that normal turns at each station; [`crease_contact`]
    /// places a contact there.
    fn span_normal(&self, u: f64, v: f64, index: usize) -> Result<Vec3, BlendError> {
        // How far inside its upper station a span's own normal is read: the
        // carrier's derivatives there belong to the next span.
        const INSIDE: f64 = 1e-12;
        let radial = (self.surface.evaluate(u, v) - self.centre(v)?).normalize()? * self.sign;
        if !self.measured {
            return Ok(radial);
        }
        let knots = self.surface.knots_v();
        let (lo, hi) = (knots[index + 1], knots[index + 2]);
        let at = v.clamp(lo, hi - INSIDE * (hi - lo));
        let normal = self.surface.normal(u, at)?;
        Ok(if normal.dot(radial) < 0.0 {
            -normal
        } else {
            normal
        })
    }

    /// The surface the face itself carries: the stored smooth corner behind
    /// a ruled read, else the read carrier.
    fn face_surface(&self) -> &remus_math::nurbs::surface::NurbsSurface {
        self.stored.unwrap_or(&self.surface)
    }

    /// The support point at `(u, v)` on the face's own surface and its
    /// outward contact normal: on a smooth corner the stored carrier's own
    /// (G1) normal, turned to the sections' side; else [`Self::normal`].
    fn contact(&self, u: f64, v: f64) -> Result<(Point3, Vec3), BlendError> {
        let radial = self.normal(u, v)?;
        let Some(stored) = self.stored else {
            return Ok((self.surface.evaluate(u, v), radial));
        };
        let normal = stored.normal(u, v)?.normalize()?;
        Ok((
            stored.evaluate(u, v),
            if normal.dot(radial) < 0.0 {
                -normal
            } else {
                normal
            },
        ))
    }

    /// The interior resolved station whose parameter `v` lies on, if any.
    fn station_at(&self, v: f64) -> Option<usize> {
        let knots = self.surface.knots_v();
        let n = self.surface.control_points()[0].len();
        let tolerance = 1e-12 * (knots[knots.len() - 1] - knots[0]).max(1.0);
        self.resolved
            .clone()
            .filter(|&station| station > 0 && station + 1 < n)
            .find(|&station| (knots[station + 1] - v).abs() <= tolerance)
    }
}

/// A rolling-ball contact on the crease a measured carrier makes at station
/// `station`, where its spans meet only in position: the ball touches the
/// crease line, and its centre lies along a normal between the two spans'
/// normals there that puts it on the contour's level.
///
/// `None` when no normal between them does (the contour's root is not on
/// this crease).
fn crease_contact(
    field: &CanalNormal<'_>,
    u: f64,
    station: usize,
    contour: CapContour,
) -> Result<Option<(Point3, Vec3)>, BlendError> {
    let CapContour {
        axis,
        level,
        radius,
        ..
    } = contour;
    let v = field.surface.knots_v()[station + 1];
    let point = field.surface.evaluate(u, v);
    let before = field.span_normal(u, v, station - 1)?;
    let after = field.span_normal(u, v, station)?;
    let value = |s: f64| -> Result<(f64, Vec3), BlendError> {
        let normal = (before + (after - before) * s).normalize()?;
        Ok((height(point - normal * radius, axis) - level, normal))
    };
    let first = value(0.0)?.0;
    if first * value(1.0)?.0 > 0.0 {
        return Ok(None);
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let mid = f64::midpoint(lo, hi);
        if value(mid)?.0 * first > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (residual, normal) = value(f64::midpoint(lo, hi))?;
    Ok((residual.abs() <= 1e-7).then_some((point, normal)))
}

/// Radius of a qualified sampled circular-section carrier.
///
/// This identifies the construction family and its station radius. It does
/// not certify an exact constant-radius surface between sampled stations.
///
/// # Errors
/// Refuses carriers outside the bounded circular-section representation.
pub fn sampled_section_radius(face: &Face) -> Result<f64, BlendError> {
    Ok(CanalNormal::new(face)?.radius)
}

/// Outward rolling-section normal of a qualified sampled carrier at a point.
///
/// This is the construction's radial normal field, not a claim that the
/// piecewise interpolated surface has an exact continuous derivative there.
///
/// # Errors
/// Refuses an unqualified carrier or failed point projection.
pub fn sampled_section_normal(face: &Face, point: Point3) -> Result<Vec3, BlendError> {
    let field = CanalNormal::new(face)?;
    let (u, v) = face
        .surface()
        .project_point(point)
        .ok_or_else(|| refusal("sampled carrier contact projection failed"))?;
    field.normal(u, v)
}

/// One stored rolling station of a qualified sampled circular-section
/// carrier: the circular section the construction interpolated through.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SampledSection {
    /// The station's parameter along the carrier's V direction.
    pub v: f64,
    /// Rolling-ball centre of the station's circular section.
    pub centre: Point3,
    /// The section's radius: the carrier's common radius, or this station's
    /// own on a variable-radius carrier.
    pub radius: f64,
    /// Section end on the carrier's `U = 0` boundary.
    pub start: Point3,
    /// Section end on the carrier's `U = 1` boundary.
    pub end: Point3,
}

/// A qualified sampled circular-section carrier read back from its control
/// net: the construction family the walked and boss-corner blends store.
///
/// This names the stored stations and their common radius. It does not
/// certify the surface between stations; callers measure that themselves.
#[derive(Clone, Debug)]
pub struct SampledCanal {
    /// Common radius of every stored section; on a variable-radius carrier
    /// (a measured read only) the largest section radius, each section
    /// carrying its own.
    pub radius: f64,
    /// Whether the face's outward normal points away from the section
    /// centres (a convex round) rather than toward them (a concave one).
    pub convex: bool,
    /// Stored stations in increasing `v`.
    pub sections: Vec<SampledSection>,
}

/// Read a qualified sampled circular-section carrier's stations.
///
/// # Errors
/// Refuses carriers outside the bounded circular-section representation.
pub fn sampled_canal(face: &Face) -> Result<SampledCanal, BlendError> {
    canal_of(&CanalNormal::new(face)?)
}

fn canal_of(field: &CanalNormal<'_>) -> Result<SampledCanal, BlendError> {
    let surface: &remus_math::nurbs::surface::NurbsSurface = &field.surface;
    let knots = surface.knots_v();
    let rows = surface.control_points();
    let count = rows[0].len();
    if knots.len() != count + 2 {
        return Err(refusal(
            "sampled carrier is not linear between its stations",
        ));
    }
    let mut sections = Vec::with_capacity(field.resolved.len());
    for index in field.resolved.clone() {
        let v = knots[index + 1];
        sections.push(SampledSection {
            v,
            centre: field.centre(v)?,
            radius: field.radii[index],
            start: rows[0][index],
            end: rows[2][index],
        });
    }
    Ok(SampledCanal {
        radius: field.radius,
        convex: field.sign > 0.0,
        sections,
    })
}

/// Rolling-ball centre of a qualified sampled carrier's section through a
/// point, from the stored centre field at the point's projected `v`.
///
/// # Errors
/// Refuses an unqualified carrier or failed point projection.
pub fn sampled_section_centre(face: &Face, point: Point3) -> Result<Point3, BlendError> {
    section_centre(&CanalNormal::new(face)?, face, point)
}

fn section_centre(
    field: &CanalNormal<'_>,
    face: &Face,
    point: Point3,
) -> Result<Point3, BlendError> {
    let (_, v) = face
        .surface()
        .project_point(point)
        .ok_or_else(|| refusal("sampled carrier point projection failed"))?;
    field.centre(v)
}

#[derive(Clone, Copy)]
struct CapContour {
    axis: Vec3,
    level: f64,
    radius: f64,
    count: usize,
}

/// The contour's contact on a sampled carrier at section parameter `u`:
/// the support point, its ball centre in the cap's inward parallel plane,
/// and the point's parameters. On a smooth corner the contact is solved on
/// the stored carrier itself (see [`CanalNormal::contact`]).
fn contour_root(
    field: &CanalNormal<'_>,
    u: f64,
    contour: CapContour,
) -> Result<(Point3, Point3, (f64, f64)), BlendError> {
    let CapContour {
        axis,
        level,
        radius,
        ..
    } = contour;
    let value = |v| -> Result<(f64, Point3, Vec3), BlendError> {
        let (point, normal) = field.contact(u, v)?;
        Ok((height(point - normal * radius, axis) - level, point, normal))
    };
    let (mut lo, mut hi) = field.resolved_v();
    let flo = value(lo)?.0;
    let fhi = value(hi)?.0;
    if flo * fhi >= 0.0 {
        return Err(refusal("cap corner contour leaves its parameter domain"));
    }
    for _ in 0..60 {
        let mid = f64::midpoint(lo, hi);
        if value(mid)?.0 * flo > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let v = f64::midpoint(lo, hi);
    let (residual, point, normal) = value(v)?;
    if residual.abs() <= 1e-7 {
        Ok((point, point - normal * radius, (u, v)))
    } else if field.stored.is_none()
        && let Some(station) = field.station_at(lo).or_else(|| field.station_at(hi))
        && let Some((point, normal)) = crease_contact(field, u, station, contour)?
    {
        // The root is a station's crease: the ball touches it there (a
        // smooth corner has none).
        Ok((
            point,
            point - normal * radius,
            (u, field.surface.knots_v()[station + 1]),
        ))
    } else {
        Err(refusal("cap corner contour root was unresolved"))
    }
}

fn nurbs_sections(
    topo: &Topology,
    face: FaceId,
    a: &Node,
    b: &Node,
    contour: CapContour,
) -> Result<Vec<CircSection>, BlendError> {
    let CapContour {
        axis,
        radius,
        count,
        ..
    } = contour;
    let f = topo.face(face)?;
    let field = CanalNormal::contour_field(f)?;
    let (ua, va) = f
        .surface()
        .project_point(a.point)
        .ok_or_else(|| refusal("cap corner start projection failed"))?;
    let (ub, vb) = f
        .surface()
        .project_point(b.point)
        .ok_or_else(|| refusal("cap corner end projection failed"))?;
    let boundary = |u: f64, v: f64| {
        u.abs() < 1e-6 || (u - 1.0).abs() < 1e-6 || v.abs() < 1e-6 || (v - 1.0).abs() < 1e-6
    };
    if (!a.interior && !boundary(ua, va))
        || (!b.interior && !boundary(ub, vb))
        || (ua - ub).abs() < 1e-5
    {
        return Err(refusal(
            "cap corner contour does not span qualified parameter boundaries",
        ));
    }
    let mut sections = Vec::with_capacity(count);
    for i in 0..count {
        let t = i as f64 / (count - 1) as f64;
        let u = (ua + (ub - ua) * t).clamp(0.0, 1.0);
        let (point, center, uv) = if i == 0 {
            (a.point, a.center, (ua, va))
        } else if i + 1 == count {
            (b.point, b.center, (ub, vb))
        } else {
            contour_root(&field, u, contour)?
        };
        sections.push(CircSection {
            p1: point,
            p2: center + axis * radius,
            center,
            radius,
            uv1: uv,
            uv2: (0.0, 0.0),
            t,
        });
    }
    Ok(sections)
}

/// Largest distance from a contour node to the axial analytic supports it
/// borders, or `None` when it exceeds `1e-5` of the band radius. A sampled
/// source contact may lie slightly off the exact surface it bounds; exact
/// band contacts are built on that surface, so their shared vertices must
/// cover the gap. A larger gap keeps the sampled contacts through the node.
fn support_residual(
    topo: &Topology,
    faces: &[FaceId; 2],
    point: Point3,
    radius: f64,
) -> Result<Option<f64>, BlendError> {
    let mut residual: f64 = 0.0;
    for &face in faces {
        let surface = topo.face(face)?.surface();
        if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Torus(_)) {
            continue;
        }
        let (u, v) = surface
            .project_point(point)
            .ok_or_else(|| refusal("cap contour node projection failed"))?;
        let on_surface = surface
            .evaluate(u, v)
            .ok_or_else(|| refusal("cap contour node evaluation failed"))?;
        residual = residual.max((on_surface - point).length());
    }
    Ok((residual.is_finite() && residual <= radius * 1e-5).then_some(residual))
}

fn polyline(points: Vec<Point3>) -> Result<NurbsCurve, BlendError> {
    let n = points.len();
    if n < 2 {
        return Err(refusal("cap contact needs two stations"));
    }
    let mut knots = vec![0.0, 0.0];
    for i in 1..n - 1 {
        knots.push(i as f64 / (n - 1) as f64);
    }
    knots.extend([1.0, 1.0]);
    Ok(NurbsCurve::new(1, knots, points, vec![1.0; n])?)
}
fn arc_between(wire: &[OrientedEdge], from: usize, to: usize) -> Vec<OrientedEdge> {
    let mut arc = Vec::new();
    let mut pos = from;
    while pos != to {
        arc.push(wire[pos]);
        pos = (pos + 1) % wire.len();
    }
    arc
}
fn arc_field(
    topo: &Topology,
    face: FaceId,
    arc: &[OrientedEdge],
    axis: Vec3,
    level: f64,
    radius: f64,
) -> Result<(f64, f64), BlendError> {
    let f = topo.face(face)?;
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for edge in arc {
        let (a, b) = edge_domain(topo, edge.edge())?;
        let point = edge_point(topo, edge.edge(), f64::midpoint(a, b))?;
        let normal = outward(f.surface(), f.is_reversed(), point)?;
        let value = height(point - normal * radius, axis) - level;
        low = low.min(value);
        high = high.max(value);
    }
    Ok((low, high))
}
fn angular_advance(topo: &Topology, face: FaceId, arc: &[OrientedEdge]) -> Result<f64, BlendError> {
    let surface = topo.face(face)?.surface();
    let mut previous: Option<f64> = None;
    let mut advance = 0.0;
    for oe in arc {
        let (a, b) = edge_domain(topo, oe.edge())?;
        for i in 0..=8 {
            let fraction = f64::from(i) / 8.0;
            let t = if oe.is_forward() {
                a + (b - a) * fraction
            } else {
                b + (a - b) * fraction
            };
            let point = edge_point(topo, oe.edge(), t)?;
            let (u, _) = surface
                .project_point(point)
                .ok_or_else(|| refusal("cap angular boundary projection failed"))?;
            if let Some(last) = previous {
                advance += (u - last + PI).rem_euclid(TAU) - PI;
            }
            previous = Some(u);
        }
    }
    Ok(advance)
}

fn analytic_sections(
    topo: &Topology,
    face: FaceId,
    a: &Node,
    b: &Node,
    advance: f64,
    contour: CapContour,
) -> Result<(Vec<CircSection>, FaceSurface, ExactContacts), BlendError> {
    let CapContour {
        axis,
        level,
        radius,
        count,
    } = contour;
    let f = topo.face(face)?;
    let (u0, _) = f
        .surface()
        .project_point(a.point)
        .ok_or_else(|| refusal("cap analytic start projection failed"))?;
    let (base_center, base_radius, contact_v, contact_height, major, reference) = match f.surface()
    {
        FaceSurface::Cylinder(cylinder) if cylinder.axis().dot(axis) > 1.0 - 1e-10 => {
            let sign = if f.is_reversed() { -1.0 } else { 1.0 };
            let center = cylinder.origin() + axis * (level - height(cylinder.origin(), axis));
            (
                center,
                cylinder.radius(),
                0.0,
                level,
                cylinder.radius() - radius * sign,
                cylinder.x_axis(),
            )
        }
        FaceSurface::Torus(torus) if torus.z_axis().dot(axis) > 1.0 - 1e-10 && f.is_reversed() => {
            let offset_radius = torus.minor_radius() + radius;
            let dz = level - height(torus.center(), axis);
            if dz >= 0.0 || dz <= -offset_radius {
                return Err(refusal(
                    "cap does not cross the lower inner shoulder quadrant",
                ));
            }
            let radial = -(offset_radius * offset_radius - dz * dz).sqrt();
            let v = dz.atan2(radial).rem_euclid(TAU);
            let center = torus.center() + axis * (level - height(torus.center(), axis));
            (
                center,
                torus.major_radius() + torus.minor_radius() * v.cos(),
                v,
                height(torus.center(), axis) + torus.minor_radius() * v.sin(),
                torus.major_radius() + radial,
                torus.x_axis(),
            )
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => {
            return Err(refusal("cap analytic support is outside the axial family"));
        }
    };
    if major <= 0.0 {
        return Err(refusal("cap rolling circle collapses"));
    }
    let cap_torus =
        ToroidalSurface::with_axis_and_ref_dir(base_center, major, radius, axis, reference)?;
    let contact_circle = Circle3D::new_with_ref(base_center, axis, base_radius, reference)?;
    let mut sections = Vec::new();
    for i in 0..count {
        let t = i as f64 / (count - 1) as f64;
        let u = u0 + advance * t;
        let radial = cap_torus.x_axis() * u.cos() + cap_torus.y_axis() * u.sin();
        let center = base_center + radial * major;
        let point = match f.surface() {
            FaceSurface::Cylinder(_) => contact_circle.evaluate(u),
            FaceSurface::Torus(torus) => torus.evaluate(u, contact_v),
            FaceSurface::Plane { .. }
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Nurbs(_) => return Err(refusal("cap analytic support changed")),
        };
        sections.push(CircSection {
            p1: point,
            p2: center + axis * radius,
            center,
            radius,
            uv1: (u, contact_v),
            uv2: (0.0, 0.0),
            t,
        });
    }
    for (index, node) in [(0, a), (count - 1, b)] {
        sections[index].p1 = node.point;
        sections[index].center = node.center;
        sections[index].p2 = node.center + axis * radius;
    }
    // Both contacts share the support's angular parameter. A clockwise
    // span is the same arc on the circle about the reversed axis, whose
    // parameter is the negated angle, so the edge domain still increases.
    let (normal, start) = if advance >= 0.0 {
        (axis, u0)
    } else {
        (-axis, -u0)
    };
    let at_height = |level: f64| base_center + axis * (level - height(base_center, axis));
    let exact = ExactContacts {
        lower: Circle3D::new_with_ref(at_height(contact_height), normal, base_radius, reference)?,
        upper: Circle3D::new_with_ref(base_center + axis * radius, normal, major, reference)?,
        span: (start, start + advance.abs()),
    };
    Ok((sections, FaceSurface::Torus(cap_torus), exact))
}

/// Rebuild the selected planar cap against its joined lower supports.
///
/// Requires explicit approximation permission. The caller supplies a transient
/// candidate whose moving support carriers are already at their new positions;
/// its old rim may overlap those carriers. Unrelated input faces are preserved
/// through copy-on-write rewrites. The caller must validate the resulting solid
/// and disclose the sampled corner construction before publishing it.
///
/// # Errors
/// Refuses unsupported carriers, ambiguous roots, an open support chain, or a
/// trim that cannot be assembled using shared construction edges.
#[allow(clippy::too_many_lines)]
pub fn reblend_planar_cap(
    topo: &mut Topology,
    solid: SolidId,
    cap: FaceId,
    rim: FaceId,
    radius: f64,
    approximation: CapReblendApproximation,
) -> Result<CapReblendOutcome, BlendError> {
    reblend_planar_cap_group(topo, solid, cap, &[rim], radius, approximation)
}

/// [`reblend_planar_cap`] replacing a complete group of existing cap bands.
///
/// Every old band must have the declared section radius and belong to the
/// source. This permits rebuilding an already joined cap on later edits.
///
/// # Errors
/// Returns the same atomic refusals as the single-rim builder.
pub fn reblend_planar_cap_group(
    topo: &mut Topology,
    solid: SolidId,
    cap: FaceId,
    rims: &[FaceId],
    radius: f64,
    approximation: CapReblendApproximation,
) -> Result<CapReblendOutcome, BlendError> {
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let result = reblend_impl(topo, solid, cap, rims, radius, approximation);
    if result.is_ok() {
        snapshot.commit(topo);
    } else {
        snapshot.restore(topo);
    }
    result
}

fn reblend_impl(
    topo: &mut Topology,
    solid: SolidId,
    cap: FaceId,
    rims: &[FaceId],
    radius: f64,
    approximation: CapReblendApproximation,
) -> Result<CapReblendOutcome, BlendError> {
    if !radius.is_finite() || radius <= 0.0 || !(16..=2048).contains(&approximation.stations) {
        return Err(refusal("invalid cap radius or station budget"));
    }
    let cap_data = topo.face(cap)?;
    let axis = cap_data
        .effective_plane_normal()
        .ok_or_else(|| refusal("cap must be planar"))?;
    let FaceSurface::Plane { normal, d } = cap_data.surface() else {
        return Err(refusal("cap must be planar"));
    };
    let cap_level = *d * normal.dot(axis);
    let level = cap_level - radius;
    if !cap_data.inner_wires().is_empty() {
        return Err(refusal("cap holes are outside this reconstruction family"));
    }
    let original_faces = solid_faces(topo, solid)?;
    if !original_faces.contains(&cap)
        || rims.is_empty()
        || rims.len() > 12
        || rims
            .iter()
            .any(|rim| !original_faces.contains(rim) || *rim == cap)
    {
        return Err(refusal("cap and rim must belong to the source"));
    }
    let adjacency = topo.build_adjacency(solid)?;
    let declared: BTreeSet<_> = rims.iter().copied().collect_btree_set();
    let adjacent: BTreeSet<_> = remus_topology::explorer::face_edges(topo, cap)?
        .into_iter()
        .flat_map(|edge| adjacency.faces_for_edge(edge).iter().copied())
        .filter(|&face| face != cap)
        .collect_btree_set();
    if declared.len() != rims.len() || declared != adjacent {
        return Err(refusal(
            "cap reconstruction requires its complete distinct band group",
        ));
    }
    for &rim in rims {
        let face = topo.face(rim)?;
        let section_radius = match face.surface() {
            FaceSurface::Torus(torus) if torus.z_axis().cross(axis).length() < 1e-10 => {
                torus.minor_radius()
            }
            FaceSurface::Nurbs(_) => sampled_section_radius(face)?,
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => {
                return Err(refusal(
                    "old cap band is outside the axial circular-section family",
                ));
            }
        };
        if (section_radius - radius).abs() > 1e-7 {
            return Err(refusal("old cap band does not match its declared radius"));
        }
    }
    let inner_shells = topo.solid(solid)?.inner_shells().to_vec();
    if !inner_shells.is_empty() {
        return Err(refusal("cap reconstruction does not handle cavity shells"));
    }
    let mut nodes = roots(topo, solid, cap, rims, axis, level, radius)?;
    if nodes.len() < 4 || nodes.len() > 12 {
        return Err(refusal(format!(
            "cap contour needs a bounded support cycle, found {} nodes",
            nodes.len()
        )));
    }
    let mut incident: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (index, node) in nodes.iter().enumerate() {
        for &face in &node.faces {
            incident.entry(face).or_default().push(index);
        }
    }
    if incident.values().any(|nodes| nodes.len() != 2) {
        return Err(refusal("cap supports do not form a simple cycle"));
    }
    let contour = CapContour {
        axis,
        level,
        radius,
        count: approximation.stations,
    };
    // A node's partner across each of its supports.
    let partner = |index: usize, face: FaceId| {
        incident
            .get(&face)
            .and_then(|pair| pair.iter().copied().find(|&other| other != index))
    };
    let wedges = nodes
        .iter()
        .enumerate()
        .map(|(index, node)| {
            let canal = node.faces.iter().copied().find(|&face| {
                topo.face(face)
                    .is_ok_and(|data| matches!(data.surface(), FaceSurface::Nurbs(_)))
            });
            match canal.and_then(|face| partner(index, face)) {
                Some(other) => wedged::wedged_ball(topo, node, &nodes[other], contour),
                None => Ok(None),
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
    for (node, wedge) in nodes.iter_mut().zip(&wedges) {
        if let Some(wedge) = wedge {
            node.parameter = wedge.junction;
            node.point = wedge.junction_point;
        }
    }
    let mut wedge_edges: Vec<Option<WedgeEdges>> = Vec::with_capacity(nodes.len());
    let mut scope = EditScope::new(topo, original_faces.iter().copied())?;
    let mut replacements = remus_math::det_hash::DetHashMap::default();
    if let [rim] = rims {
        detach_cap_detours(topo, solid, *rim, &nodes, axis, &mut replacements)?;
    }
    let mut split_images = Vec::new();
    for (node, wedge) in nodes.iter_mut().zip(&wedges) {
        let face = live(&replacements, node.faces[0]);
        let mut edit = scope.edit(&mut replacements);
        let split = trimmer::split_body_boundary_at_parameter(
            topo,
            &mut edit,
            face,
            node.edge,
            node.parameter,
            node.point,
            1e-7,
        )?;
        if let Some((source, children)) = split.edge_images {
            if source != node.edge {
                return Err(refusal("cap split did not use its qualified source edge"));
            }
            split_images.extend(children.map(|child| (source, child)));
        }
        let vertex = split.vertex;
        // The node lies on its source edge. An exact band contact meets it
        // on the analytic support itself, so the node's vertices must also
        // cover the source edge's measured distance from that support.
        node.exact_residual = support_residual(topo, &node.faces, node.point, radius)?;
        let tolerance = node
            .exact_residual
            .map_or(1e-7, |residual| residual.mul_add(1.5, 1e-7));
        let split_tolerance = topo.vertex(vertex)?.tolerance();
        topo.vertex_mut(vertex)?
            .set_tolerance(split_tolerance.max(tolerance))?;
        node.vertex = Some(vertex);
        let (pa, center) = match wedge {
            Some(wedge) => (wedge.torus_contact, wedge.centre),
            None => (node.point, node.center),
        };
        node.top_vertex = Some(topo.add_vertex(Vertex::new(center + axis * radius, tolerance)));
        let lower = match wedge {
            Some(_) => topo.add_vertex(Vertex::new(pa, tolerance)),
            None => vertex,
        };
        wedge_edges.push(match wedge {
            Some(wedge) => Some(WedgeEdges {
                lower,
                bridge: add_certified_curve_edge(
                    topo,
                    vertex,
                    lower,
                    EdgeCurve::NurbsCurve(polyline(wedge.torus_trim.clone())?),
                    (0.0, 1.0),
                )?,
            }),
            None => None,
        });
        let pb = center + axis * radius;
        let ca = (pa - center).normalize()?;
        let cross_axis = ca.cross(axis).normalize()?;
        let circle = Circle3D::new_with_ref(center, cross_axis, radius, ca)?;
        let angle = circle.project(pb).rem_euclid(TAU);
        if angle <= 0.0 || angle >= PI {
            return Err(refusal("cap end section is not a minor circular arc"));
        }
        node.cross_edge = Some(add_certified_curve_edge(
            topo,
            lower,
            node.top_vertex
                .ok_or_else(|| refusal("cap top vertex missing"))?,
            EdgeCurve::Circle(circle),
            (0.0, angle),
        )?);
    }
    log::debug!("cap rebuild: {} shared contour nodes split", nodes.len());
    let mut supports = Vec::new();
    for (face, pair) in incident {
        let wire = topo
            .wire(topo.face(live(&replacements, face))?.outer_wire())?
            .edges()
            .to_vec();
        let position = |node: usize| -> Result<usize, BlendError> {
            let vertex = nodes[node]
                .vertex
                .ok_or_else(|| refusal("cap root vertex missing"))?;
            wire.iter()
                .position(|oe| {
                    topo.edge(oe.edge())
                        .is_ok_and(|edge| oe.oriented_start(edge) == vertex)
                })
                .ok_or_else(|| refusal("cap root is absent from its face wire"))
        };
        let (mut a, mut b) = (pair[0], pair[1]);
        let (pa, pb) = (position(a)?, position(b)?);
        let arc = arc_between(&wire, pa, pb);
        let reverse = arc_between(&wire, pb, pa);
        let af = arc_field(topo, face, &arc, axis, level, radius)?;
        let bf = arc_field(topo, face, &reverse, axis, level, radius)?;
        let kept = if af.1 < -1e-7 && bf.0 >= -1e-7 && bf.1 > 1e-7 {
            arc
        } else if bf.1 < -1e-7 && af.0 >= -1e-7 && af.1 > 1e-7 {
            std::mem::swap(&mut a, &mut b);
            reverse
        } else {
            return Err(refusal(format!(
                "cap contour cannot separate support {}: {af:?} {bf:?}",
                face.index()
            )));
        };
        // A wedged ball ends the canal band at its canal contact and starts
        // the torus band at its torus contact.
        let end = |index: usize| -> Option<&wedged::Wedge> {
            wedges[index]
                .as_ref()
                .filter(|wedge| wedge.canal == face || wedge.torus == face)
        };
        let synthetic = |index: usize| -> Node {
            let mut node = nodes[index].clone();
            if let Some(wedge) = end(index) {
                node.center = wedge.centre;
                if wedge.canal == face {
                    node.point = wedge.canal_trim[0];
                    node.interior = true;
                } else {
                    node.point = wedge.torus_contact;
                    node.exact_residual = Some(0.0);
                }
            }
            node
        };
        let (start, finish) = (synthetic(a), synthetic(b));
        let (sections, surface, exact) = match topo.face(face)?.surface() {
            FaceSurface::Nurbs(_) => {
                let field = CanalNormal::contour_field(topo.face(face)?)?;
                // The band with its rolled stations, any loops of its contour
                // resolved and any wedged ends carried on.
                let build = |count: usize| -> Result<Vec<CircSection>, BlendError> {
                    let rolled = CapContour { count, ..contour };
                    let mut sections = wedged::untangle(
                        &field,
                        nurbs_sections(topo, face, &start, &finish, rolled)?,
                        contour,
                    )?;
                    if let Some(wedge) = end(b) {
                        sections.pop();
                        sections.extend(wedge.sections(axis, radius)?);
                    }
                    if let Some(wedge) = end(a) {
                        let mut corner = wedge.sections(axis, radius)?;
                        corner.reverse();
                        corner.extend(sections.into_iter().skip(1));
                        sections = corner;
                    }
                    Ok(sections)
                };
                // Later edits read a band's section count back as their
                // station budget, so every band keeps exactly the budget:
                // its rolled stations make room for what replaces them.
                let budget = approximation.stations;
                let mut count = budget;
                let mut sections = build(count)?;
                // Step by the miss first: a wedge's sections are a fixed
                // number, so that lands at once.
                for _ in 0..4 {
                    if sections.len() == budget {
                        break;
                    }
                    let shift = budget.abs_diff(sections.len());
                    let next = if sections.len() > budget {
                        count.checked_sub(shift)
                    } else {
                        count.checked_add(shift)
                    };
                    let Some(next) = next.filter(|&next| next >= 4) else {
                        break;
                    };
                    count = next;
                    sections = build(count)?;
                }
                // A resolved loop's size moves with the sampling, so the
                // steps can straddle the budget: try the counts round the
                // last one, nearest first.
                let near = count;
                for offset in 1..=64 {
                    if sections.len() == budget {
                        break;
                    }
                    for candidate in [near.checked_add(offset), near.checked_sub(offset)] {
                        let Some(candidate) = candidate.filter(|&candidate| candidate >= 4) else {
                            continue;
                        };
                        sections = build(candidate)?;
                        if sections.len() == budget {
                            break;
                        }
                    }
                }
                if sections.len() != budget {
                    return Err(refusal("cap corner does not fit its station budget"));
                }
                let surface = FaceSurface::Nurbs(
                    crate::walker::approximate_blend_surface_linear_v(&sections)?,
                );
                (sections, surface, None)
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => {
                let mut advance = angular_advance(topo, face, &kept)?;
                let carrier = topo.face(face)?.surface();
                let turn = |node: &Node, moved: &Node| -> Result<f64, BlendError> {
                    let angle = |point: Point3| {
                        carrier
                            .project_point(point)
                            .map(|(u, _)| u)
                            .ok_or_else(|| refusal("wedged cap contact projection failed"))
                    };
                    Ok((angle(moved.point)? - angle(node.point)? + PI).rem_euclid(TAU) - PI)
                };
                advance += turn(&nodes[b], &finish)? - turn(&nodes[a], &start)?;
                let (sections, surface, exact) = analytic_sections(
                    topo,
                    live(&replacements, face),
                    &start,
                    &finish,
                    advance,
                    contour,
                )?;
                let shared = start.exact_residual.is_some() && finish.exact_residual.is_some();
                (sections, surface, shared.then_some(exact))
            }
        };
        log::debug!(
            "cap rebuild: support {} contour constructed from node {} to {}",
            face.index(),
            a,
            b
        );
        // The band's own contacts: a canal band carried past a wedged ball
        // stops its support contact at the junction, its cap contact at the
        // ball's cap point.
        let corner = |index: usize| {
            end(index)
                .filter(|wedge| wedge.canal == face)
                .map(|wedge| (wedge.canal_trim.len(), wedge.torus_trim.len() - 1))
        };
        let mut lower_points: Vec<Point3> = sections.iter().map(|section| section.p1).collect();
        let mut upper_points: Vec<Point3> = sections.iter().map(|section| section.p2).collect();
        if let Some((canal, torus)) = corner(b) {
            lower_points.truncate(lower_points.len() - torus);
            upper_points.truncate(upper_points.len() - (canal + torus - 1));
        }
        if let Some((canal, torus)) = corner(a) {
            lower_points.drain(..torus);
            upper_points.drain(..canal + torus - 1);
        }
        supports.push(Support {
            face,
            a,
            b,
            sections,
            surface,
            exact,
            lower_edge: None,
            upper_edge: None,
            lower_points,
            upper_points,
        });
    }
    for support in &mut supports {
        let a = &nodes[support.a];
        let b = &nodes[support.b];
        let (lower, upper, span) = match &support.exact {
            Some(exact) => (
                EdgeCurve::Circle(exact.lower.clone()),
                EdgeCurve::Circle(exact.upper.clone()),
                exact.span,
            ),
            None => (
                EdgeCurve::NurbsCurve(polyline(support.lower_points.clone())?),
                EdgeCurve::NurbsCurve(polyline(support.upper_points.clone())?),
                (0.0, 1.0),
            ),
        };
        // A torus band starts or ends at its wedged ball's torus contact.
        let support_face = support.face;
        let bridge = |index: usize| {
            wedges[index]
                .as_ref()
                .filter(|wedge| wedge.torus == support_face)
                .and(wedge_edges[index].as_ref())
        };
        let lower_vertex = |index: usize, node: &Node| {
            bridge(index)
                .map(|edges| edges.lower)
                .or(node.vertex)
                .ok_or_else(|| refusal("cap lower vertex missing"))
        };
        let av = lower_vertex(support.a, a)?;
        let bv = lower_vertex(support.b, b)?;
        let at = a
            .top_vertex
            .ok_or_else(|| refusal("cap upper vertex missing"))?;
        let bt = b
            .top_vertex
            .ok_or_else(|| refusal("cap upper vertex missing"))?;
        support.lower_edge = Some(add_certified_curve_edge(topo, av, bv, lower, span)?);
        support.upper_edge = Some(add_certified_curve_edge(topo, at, bt, upper, span)?);
        let current = live(&replacements, support.face);
        let wire = topo
            .wire(topo.face(current)?.outer_wire())?
            .edges()
            .to_vec();
        let position = |vertex| {
            wire.iter()
                .position(|oe| {
                    topo.edge(oe.edge())
                        .is_ok_and(|edge| oe.oriented_start(edge) == vertex)
                })
                .ok_or_else(|| refusal("cap cut vertex disappeared"))
        };
        let node_vertex = |node: &Node| {
            node.vertex
                .ok_or_else(|| refusal("cap lower vertex missing"))
        };
        let (pa, pb) = (position(node_vertex(a)?)?, position(node_vertex(b)?)?);
        let lower = support
            .lower_edge
            .ok_or_else(|| refusal("cap contact edge missing"))?;
        let mut cut = Vec::new();
        if let Some(edges) = bridge(support.a) {
            cut.push(OrientedEdge::new(edges.bridge, true));
        }
        cut.push(OrientedEdge::new(lower, true));
        if let Some(edges) = bridge(support.b) {
            cut.push(OrientedEdge::new(edges.bridge, false));
        }
        let consumed = arc_between(&wire, pb, pa);
        let avoid: Vec<_> = consumed.iter().map(OrientedEdge::edge).collect();
        let trimmed = trimmer::cut_face(
            topo,
            current,
            &wire,
            &[CutPiece {
                from: pa,
                to: pb,
                edges: cut,
            }],
            &avoid,
        )?;
        replacements.insert(support.face, trimmed);
    }
    log::debug!("cap rebuild: all support trims assembled");
    let mut created = Vec::new();
    let mut top_edges = Vec::new();
    let mut next = 0;
    let mut visited = vec![false; supports.len()];
    for _ in 0..supports.len() {
        let index = supports
            .iter()
            .enumerate()
            .position(|(index, support)| {
                !visited[index] && (support.a == next || support.b == next)
            })
            .ok_or_else(|| refusal("cap support cycle does not close"))?;
        visited[index] = true;
        let support = &supports[index];
        let forward = support.a == next;
        top_edges.push(OrientedEdge::new(
            support
                .upper_edge
                .ok_or_else(|| refusal("cap upper edge missing"))?,
            forward,
        ));
        next = if forward { support.b } else { support.a };
    }
    if next != 0 {
        return Err(refusal("cap contour is open"));
    }
    let mut polygon = Vec::new();
    for oe in &top_edges {
        let (a, b) = edge_domain(topo, oe.edge())?;
        for i in 0..16 {
            let f = f64::from(i) / 16.0;
            let t = if oe.is_forward() {
                a + (b - a) * f
            } else {
                b + (a - b) * f
            };
            polygon.push(edge_point(topo, oe.edge(), t)?);
        }
    }
    let mut area_normal = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..polygon.len() {
        area_normal +=
            (polygon[i] - polygon[0]).cross(polygon[(i + 1) % polygon.len()] - polygon[0]);
    }
    if area_normal.dot(axis) < 0.0 {
        top_edges = top_edges
            .into_iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
    }
    let top_wire = topo.add_wire(Wire::new(top_edges, true)?);
    let top = topo.add_face(Face::new(
        top_wire,
        vec![],
        FaceSurface::Plane {
            normal: axis,
            d: cap_level,
        },
    ));
    replacements.insert(cap, top);
    for support in &supports {
        let a = &nodes[support.a];
        let b = &nodes[support.b];
        // A canal band carried past a wedged ball runs on along the torus
        // trim to the torus contact.
        let carried = |index: usize| {
            wedges[index]
                .as_ref()
                .filter(|wedge| wedge.canal == support.face)
                .and(wedge_edges[index].as_ref())
                .map(|edges| edges.bridge)
        };
        let mut wire_edges = Vec::new();
        if let Some(bridge) = carried(support.a) {
            wire_edges.push(OrientedEdge::new(bridge, false));
        }
        wire_edges.push(OrientedEdge::new(
            support
                .lower_edge
                .ok_or_else(|| refusal("cap lower edge missing"))?,
            true,
        ));
        if let Some(bridge) = carried(support.b) {
            wire_edges.push(OrientedEdge::new(bridge, true));
        }
        wire_edges.extend([
            OrientedEdge::new(
                b.cross_edge.ok_or_else(|| refusal("cap end arc missing"))?,
                true,
            ),
            OrientedEdge::new(
                support
                    .upper_edge
                    .ok_or_else(|| refusal("cap upper edge missing"))?,
                false,
            ),
            OrientedEdge::new(
                a.cross_edge
                    .ok_or_else(|| refusal("cap start arc missing"))?,
                false,
            ),
        ]);
        let mid = &support.sections[support.sections.len() / 2];
        let desired = ((mid.p1 - mid.center).normalize()? + axis).normalize()?;
        let probe = mid.center + desired * radius;
        let (u, v) = support
            .surface
            .project_point(probe)
            .ok_or_else(|| refusal("new cap band projection failed"))?;
        let reversed = support.surface.normal(u, v).dot(desired) < 0.0;
        if reversed != topo.face(support.face)?.is_reversed() {
            wire_edges = wire_edges
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
        }
        let wire = topo.add_wire(Wire::new(wire_edges, true)?);
        let mut face = Face::new(wire, vec![], support.surface.clone());
        face.set_reversed(reversed);
        let mut parents = vec![cap, support.face];
        parents.extend_from_slice(rims);
        created.push((topo.add_face(face), parents));
    }
    let faces = original_faces
        .iter()
        .filter(|face| !rims.contains(face))
        .map(|&face| live(&replacements, face))
        .chain(created.iter().map(|(face, _)| *face))
        .collect();
    let shell = topo.add_shell(Shell::new(faces)?);
    let result = topo.add_solid(Solid::new(shell, inner_shells));
    let result_edges = solid_edges(topo, result)?;
    Ok(CapReblendOutcome {
        corner_stations: approximation.stations,
        edge_images: split_images
            .into_iter()
            .filter(|(_, child)| result_edges.contains(child))
            .collect(),
        result: BlendResult {
            solid: result,
            succeeded: vec![],
            failed: vec![],
            is_partial: false,
            skipped: Vec::new(),
            engine: BlendEngine::Walking,
            face_origins: Some(BlendFaceOrigins {
                survived: original_faces
                    .iter()
                    .filter(|face| !rims.contains(face))
                    .map(|&face| (face, live(&replacements, face)))
                    .collect(),
                deleted: rims.to_vec(),
                created,
                created_unattributed: vec![],
            }),
        },
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::equal_radius_boss_corner::{
        CornerRadii, ball_at, recorded_carrier, sections_with_radii,
    };
    use remus_math::frame::Frame3;

    /// A variable-radius envelope carrier (an unequal boss corner) gives
    /// back each station's ball, centre and radius, to the sampling's second
    /// order.
    #[test]
    fn variable_carrier_stations_recover_their_balls() {
        let frame =
            Frame3::from_normal(Point3::new(1.0, 2.0, -3.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        for radii in [
            CornerRadii {
                convex: 4.0,
                seam: 2.0,
                shoulder: 4.0,
            },
            CornerRadii {
                convex: 1.9,
                seam: 2.6,
                shoulder: 4.0,
            },
        ] {
            let sections = sections_with_radii(frame.into(), 6.0, radii, 513).unwrap();
            let surface = crate::walker::approximate_blend_surface_linear_v(&sections).unwrap();
            let mut found = vec![0.0; sections.len()];
            let centres = ball_centres(&surface, 0..sections.len(), &mut found).unwrap();
            let mut worst = 0.0f64;
            for (index, section) in sections.iter().enumerate() {
                let (centre, radius) = ball_at(frame.into(), 6.0, radii, section.t);
                worst = worst
                    .max((centres[index] - centre).length())
                    .max((found[index] - radius).abs());
            }
            assert!(worst < 5e-5, "{radii:?}: {worst}");
        }
    }

    /// A cap contour across a smooth boss corner (the Gentle-Gecko's R6
    /// boss under R4 rounds, an R1 cap whose ball centres run at local
    /// height 1.888458) lands on the stored carrier, the surface the trim
    /// cuts. Solved on the ruled read instead, the first contact checked
    /// (u = 0.25) stood 1.7e-6 off the stored face, against a tolerance of
    /// 1e-7 (the ruled family's chord error). Each
    /// contact here lies on the stored carrier, its ball one cap radius
    /// along the carrier's own normal, at the contour's level.
    #[test]
    fn smooth_corner_contour_lies_on_the_stored_carrier() {
        let frame =
            Frame3::from_normal(Point3::new(0.0, 0.0, 20.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let carrier = recorded_carrier(frame.into(), 6.0, 4.0).unwrap();
        let mut solved = 0;
        for reversed in [false, true] {
            let mut topo = Topology::new();
            let a = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
            let b = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
            let edge = topo.add_edge(remus_topology::edge::Edge::new(a, b, EdgeCurve::Line));
            let wire =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
            let mut face = Face::new(wire, vec![], FaceSurface::Nurbs(carrier.clone()));
            face.set_reversed(reversed);
            let field = CanalNormal::contour_field(&face).unwrap();
            assert!(field.stored.is_some(), "a strict read of the smooth corner");
            let radius = 1.0;
            let contour = CapContour {
                axis: frame.z,
                level: height(frame.origin + frame.z * 1.888_458, frame.z),
                radius,
                count: 64,
            };
            for u in [0.25, 0.5, 0.75] {
                let Ok((point, centre, (pu, pv))) = contour_root(&field, u, contour) else {
                    continue;
                };
                solved += 1;
                // The contact is the stored carrier's point at its
                // parameters, and projects back onto it within the
                // projection's own precision.
                assert!((carrier.evaluate(pu, pv) - point).length() < 1e-12);
                let on = FaceSurface::Nurbs(carrier.clone());
                let (qu, qv) = on.project_point(point).unwrap();
                let gap = (on.evaluate(qu, qv).unwrap() - point).length();
                assert!(
                    gap < 1e-7,
                    "reversed {reversed}, u {u}: {gap} off the stored face"
                );
                assert!(((point - centre).length() - radius).abs() < 1e-9);
                let normal = carrier.normal(pu, pv).unwrap().normalize().unwrap();
                let lean = normal.cross((point - centre).normalize().unwrap()).length();
                assert!(
                    lean < 1e-9,
                    "reversed {reversed}, u {u}: ball off the normal by {lean}"
                );
                assert!((height(centre, frame.z) - contour.level).abs() < 1e-7);
            }
        }
        assert!(
            solved >= 3,
            "the contour crosses the corner ({solved} roots)"
        );
    }

    /// A measured carrier whose stations do not follow one sweep: sixteen
    /// quarter-circle sections stacked along Z, the last displaced 0.5 sideways
    /// and one radius off by 5e-7 (so the strict read refuses and the measured
    /// one accepts). A field blended across stations leaned up to 7 degrees
    /// off this carrier on the spans beside the displaced station, and a
    /// 256-station R0.2 contour solved on it put its ball centres 0.023 mm off
    /// the carrier's own normal. The contact normal is the carrier's own: in
    /// a span it is the surface normal, and at a station's crease it lies
    /// between the two spans' normals.
    #[test]
    fn measured_contour_follows_the_carrier_normal() {
        let sections: Vec<_> = (0..16)
            .map(|i| {
                let x = if i == 15 { 0.5 } else { 0.0 };
                let r = if i == 14 { 1.000_000_5 } else { 1.0 };
                let c = Point3::new(x, 0.0, f64::from(i));
                CircSection {
                    p1: c + Vec3::new(r, 0.0, 0.0),
                    p2: c + Vec3::new(0.0, r, 0.0),
                    center: c,
                    radius: r,
                    uv1: (0.0, 0.0),
                    uv2: (0.0, 0.0),
                    t: f64::from(i) / 15.0,
                }
            })
            .collect();
        let surface = crate::walker::approximate_blend_surface_linear_v(&sections).unwrap();
        let knots = surface.knots_v().to_vec();
        // The carrier's normal, outward for `reversed`, from the span on
        // `side` of `v` (-1 before, +1 after) when `v` is a station.
        let actual = |u: f64, v: f64, side: f64, reversed: bool| {
            let normal = surface
                .normal(u, (v + side * 1e-9).clamp(0.0, 1.0))
                .unwrap();
            if reversed { -normal } else { normal }
        };
        let angle = |a: Vec3, b: Vec3| a.dot(b).clamp(-1.0, 1.0).acos().to_degrees();
        for reversed in [false, true] {
            let mut topo = Topology::new();
            let a = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
            let b = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
            let edge = topo.add_edge(remus_topology::edge::Edge::new(a, b, EdgeCurve::Line));
            let wire =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
            let mut face = Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone()));
            face.set_reversed(reversed);
            let id = topo.add_face(face.clone());

            let field = CanalNormal::contour_field(&face).unwrap();
            assert!(field.measured, "the strict read refuses this carrier");
            for (u, v) in [(0.5, 0.9), (0.0, 0.9), (1.0, 0.9), (0.5, 0.97), (0.3, 0.45)] {
                let error = angle(field.normal(u, v).unwrap(), actual(u, v, 0.0, reversed));
                assert!(
                    error < 1e-4,
                    "reversed {reversed}: ({u}, {v}) off by {error} degrees"
                );
            }

            let radius = 0.2;
            let node = |u: f64| {
                let point = surface.evaluate(u, 0.9);
                Node {
                    edge,
                    parameter: 0.0,
                    faces: [id, id],
                    point,
                    center: point - actual(u, 0.9, 0.0, reversed) * radius,
                    vertex: None,
                    top_vertex: None,
                    cross_edge: None,
                    exact_residual: None,
                    interior: false,
                }
            };
            let (first, last) = (node(0.0), node(1.0));
            let contour = CapContour {
                axis: Vec3::new(0.0, 0.0, 1.0),
                level: height(first.center, Vec3::new(0.0, 0.0, 1.0)),
                radius,
                count: 256,
            };
            let sections = nurbs_sections(&topo, id, &first, &last, contour).unwrap();
            let mut worst = 0.0_f64;
            for section in &sections {
                let (u, v) = section.uv1;
                let towards = (section.p1 - section.center) * (1.0 / radius);
                assert!((towards.length() - 1.0).abs() < 1e-9);
                let on_station = knots.iter().any(|&knot| (knot - v).abs() < 1e-12);
                if on_station && v > 0.0 && v < 1.0 {
                    // On a crease: between the two spans' normals.
                    let (before, after) =
                        (actual(u, v, -1.0, reversed), actual(u, v, 1.0, reversed));
                    let excess =
                        angle(towards, before) + angle(towards, after) - angle(before, after);
                    worst = worst.max(excess.to_radians() * radius);
                } else {
                    let correct = section.p1 - actual(u, v, 0.0, reversed) * radius;
                    worst = worst.max((correct - section.center).length());
                }
            }
            assert!(
                worst < 1e-6,
                "reversed {reversed}: centre off the carrier normal by {worst} mm"
            );
        }
    }
}
