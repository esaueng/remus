// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Comprehensive solid validation.
//!
//! Performs structural and geometric validation on solids.

pub use remus_check::properties::loop_nesting::{
    InnerLoopNesting, NestingReport, NestingUndecided, wire_loop_nesting_report,
};
use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::TopologyError;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// A validation issue found in a solid.
#[derive(Debug, Clone)]
pub struct ValidationIssue {
    /// Severity of the issue.
    pub severity: Severity,
    /// Human-readable description.
    pub description: String,
}

/// Severity of a validation issue.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Severity {
    /// The solid is invalid and may cause downstream failures.
    Error,
    /// The solid has a potential problem but may still be usable.
    Warning,
}

/// Result of validating a solid.
#[derive(Debug, Clone)]
pub struct ValidationReport {
    /// All issues found.
    pub issues: Vec<ValidationIssue>,
}

impl ValidationReport {
    /// Whether the solid passed all validation checks (no errors).
    #[must_use]
    pub fn is_valid(&self) -> bool {
        !self.issues.iter().any(|i| i.severity == Severity::Error)
    }

    /// Count of error-severity issues.
    #[must_use]
    pub fn error_count(&self) -> usize {
        self.issues
            .iter()
            .filter(|i| i.severity == Severity::Error)
            .count()
    }

    /// Count of warning-severity issues.
    #[must_use]
    pub fn warning_count(&self) -> usize {
        self.issues
            .iter()
            .filter(|i| i.severity == Severity::Warning)
            .count()
    }
}

/// How much quadrature the shell-orientation check may spend.
///
/// The check establishes a SIGN, and a sign needs far less accuracy than a
/// mass property: the verdict only has to clear a floor of `diag^3 * 1e-9`, so
/// a low order is enough wherever the cost matters. Integrating a trimmed
/// quadric face is expensive out of proportion to everything around it — on a
/// box with one cylindrical bore, one cylinder face costs 898 us at order 5
/// against under 3.6 us for each of the six planes — so the order is the knob
/// that decides whether a caller can afford the check at all.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrientationCheck {
    /// Do not run it. For callers that do not act on the answer.
    Skip,
    /// Run it at this Gauss order.
    Order(usize),
}

/// Options for controlling validation tolerance.
///
/// Operations like fillet and shell produce NURBS faces where geometric
/// checks (normal length, face area) may trigger false positives at
/// default tolerance. Increasing `tolerance_scale` relaxes these
/// thresholds.
#[derive(Debug, Clone)]
pub struct ValidationOptions {
    /// Multiplier applied to geometric tolerances for the face normal
    /// length check and the degenerate face area check. Default is `1.0`.
    /// A value of `10.0` means tolerances are 10x more permissive.
    pub tolerance_scale: f64,
    /// What the shell-orientation check is allowed to cost. Defaults to the
    /// same Gauss order `mass_properties` uses, so the default validation is
    /// the strict one; a caller that does not act on the report can turn it
    /// down or off.
    pub orientation: OrientationCheck,
    /// Check shell orientation consistency: adjacent faces must traverse
    /// each shared edge in opposite effective senses (is_forward XOR
    /// is_reversed). Defaults to `true`: construction ops (revolve,
    /// extrude, sweep, loft, pipe), GFA boolean outputs, and blend bands
    /// all emit consistent shells (the orientation-emission campaign).
    pub check_orientation: bool,
}

impl Default for ValidationOptions {
    fn default() -> Self {
        Self {
            tolerance_scale: 1.0,
            orientation: OrientationCheck::Order(
                remus_check::properties::PropertiesOptions::default().gauss_order,
            ),
            check_orientation: true,
        }
    }
}

/// Compute the raw Euler characteristic (V - E + F) for a solid.
///
/// Returns the unmodified V - E + F value. For a genus-0 closed manifold
/// solid without inner wire loops this equals 2. Solids with through-holes
/// (genus > 0) or inner loops will have different values — use
/// [`validate_solid`] for a full topological check that accounts for these.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub fn euler_characteristic(
    topo: &Topology,
    solid: SolidId,
) -> Result<i64, crate::OperationsError> {
    let (f, e, v) = explorer::solid_entity_counts(topo, solid)?;
    #[allow(clippy::cast_possible_wrap)]
    let euler = (v as i64) - (e as i64) + (f as i64);
    Ok(euler)
}

/// Return the material's Betti numbers (pieces, tunnels, enclosed voids).
///
/// The input must be a valid embedded solid with its voids represented by
/// inner shells. Each face is a topological disk minus its inner loops, with
/// periodic sides identified by seam edges. This reads the topology without
/// validating the geometry or integrating the volume. The caller supplies
/// the shell roles and correct placement of the voids. Separate components
/// meeting at a certified common vertex count as connected. For a pair
/// of components this also recognizes a shared cuboid edge interval,
/// exact axial sphere tangency, and an exact common generator segment
/// of a native capped cylinder and a cuboid or parallel cylinder with
/// coordinate-aligned axes and supports. Split box sides are supported
/// for panels with two strictly separated monotone chains. Separation
/// inside a spherical void or the central opening of a ring torus is
/// also supported.
///
/// # Errors
///
/// Missing topology propagates a lookup error. Inconsistent incidences,
/// more than 4,096 outer component pairs and contacts that cannot be resolved
/// from the bounds, vertices or supported analytic carriers return an unsupported result.
pub fn solid_betti_numbers(
    topo: &Topology,
    solid: SolidId,
) -> Result<[u64; 3], crate::OperationsError> {
    use std::collections::{BTreeMap, BTreeSet};

    let body = topo.solid(solid)?;
    if topo.is_empty_solid(solid) {
        return Ok([0; 3]);
    }
    let mut seen_faces = BTreeSet::new();
    let mut vertex_shells = BTreeMap::new();
    let mut parts = Vec::new();
    let mut tunnels = 0;
    let mut voids = 0;
    for (index, shell) in std::iter::once(body.outer_shell())
        .chain(body.inner_shells().iter().copied())
        .enumerate()
    {
        let faces = topo.shell(shell)?.faces();
        if faces.is_empty() || faces.iter().any(|f| !seen_faces.insert(f.index())) {
            return Err(betti_unsupported("empty shell or repeated face"));
        }
        let edges = explorer::edge_to_face_map_for_faces(topo, faces)?;
        if edges.values().any(|uses| uses.len() != 2) {
            return Err(betti_unsupported("every edge needs two uses in its shell"));
        }
        for component in face_connectivity_components(faces, &edges) {
            let (v, e, f, holes) = component_counts(topo, &component)?;
            let twice = 2 - (v - e + f - holes);
            if twice < 0
                || twice % 2 != 0
                || !has_vertex_disks(topo, &component, index, &mut vertex_shells)?
            {
                return Err(betti_unsupported(
                    "boundary is not a closed orientable surface",
                ));
            }
            tunnels += twice.unsigned_abs() / 2;
            if index == 0 {
                parts.push(component);
            } else {
                voids += 1;
            }
        }
    }
    let (pieces, cycles) = betti_contacts(topo, &parts, body.inner_shells())?;
    Ok([pieces, tunnels + cycles, voids])
}

fn betti_unsupported(reason: &str) -> crate::OperationsError {
    crate::OperationsError::Unsupported {
        operation: "solid_betti_numbers",
        reason: reason.into(),
    }
}

// At every corner link the two edge ends that leave the vertex, following
// the face's effective orientation. A manifold vertex has a single cycle.
// An end is identified by the edge *and* its side, including on a seam.
fn has_vertex_disks(
    topo: &Topology,
    component: &[FaceId],
    shell: usize,
    owners: &mut std::collections::BTreeMap<usize, usize>,
) -> Result<bool, TopologyError> {
    use std::collections::BTreeMap;
    let mut next = BTreeMap::new();
    let mut first = BTreeMap::new();
    for &fid in component {
        let face = topo.face(fid)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let edges = topo.wire(wire)?.edges();
            let Some(mut incoming) = edges.last() else {
                return Ok(false);
            };
            for outgoing in edges {
                let v = outgoing.oriented_start(topo.edge(outgoing.edge())?);
                topo.vertex(v)?;
                if owners
                    .insert(v.index(), shell)
                    .is_some_and(|owner| owner != shell)
                {
                    return Ok(false);
                }
                if incoming.oriented_end(topo.edge(incoming.edge())?) != v {
                    return Ok(false);
                }
                let back = (incoming.edge().index(), !incoming.is_forward());
                let forward = (outgoing.edge().index(), outgoing.is_forward());
                let (a, b) = if face.is_reversed() {
                    (forward, back)
                } else {
                    (back, forward)
                };
                first.entry(v.index()).or_insert(a);
                if next.insert(a, b).is_some() {
                    return Ok(false);
                }
                incoming = outgoing;
            }
        }
    }
    for start in first.into_values() {
        let mut end = start;
        loop {
            let Some(successor) = next.remove(&end) else {
                return Ok(false);
            };
            if successor == start {
                break;
            }
            end = successor;
        }
    }
    Ok(next.is_empty())
}

struct ComponentExtent {
    bounds: remus_math::aabb::Aabb3,
    vertices: Vec<Point3>,
}

impl ComponentExtent {
    fn read(topo: &Topology, faces: &[FaceId]) -> Result<Self, crate::OperationsError> {
        use remus_check::distance::face_bounds::face_bound;
        let mut vertices = Vec::new();
        let mut extra = Vec::new();
        for &id in faces {
            let face = topo.face(id)?;
            let mut linear = matches!(face.surface(), FaceSurface::Plane { .. });
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wire)?.edges() {
                    let edge = topo.edge(oe.edge())?;
                    linear &= matches!(edge.curve(), EdgeCurve::Line);
                    let p = topo.vertex(oe.oriented_start(edge))?.point();
                    if p.0.iter().any(|x| !x.is_finite()) {
                        return Err(betti_unsupported("nonfinite component vertex"));
                    }
                    vertices.push(p);
                }
            }
            // A linear planar patch attains each coordinate extreme at a
            // vertex. Keep these exact endpoints for single-point contact.
            if !linear {
                let bound = face_bound(topo, id)?;
                if !bound.prunable {
                    return Err(betti_unsupported("unknown component extent"));
                }
                extra.extend([bound.aabb.min, bound.aabb.max]);
            }
        }
        let bounds =
            remus_math::aabb::Aabb3::try_from_points(vertices.iter().copied().chain(extra))
                .ok_or_else(|| betti_unsupported("empty component"))?;
        Ok(Self { bounds, vertices })
    }

    fn contact(&self, other: &Self) -> Result<Option<[u64; 3]>, crate::OperationsError> {
        let (a, b) = (self.bounds, other.bounds);
        if !a.intersects(b) {
            return Ok(None);
        }
        let lo = std::array::from_fn::<_, 3, _>(|i| a.min.0[i].max(b.min.0[i]));
        let hi = std::array::from_fn::<_, 3, _>(|i| a.max.0[i].min(b.max.0[i]));
        let key = |x: [f64; 3]| x.map(|v| if v == 0.0 { 0 } else { v.to_bits() });
        let vertex = |c: &Self| c.vertices.iter().any(|p| key(p.0) == key(lo));
        if key(lo) == key(hi) && vertex(self) && vertex(other) {
            return Ok(Some(key(lo)));
        }
        Err(betti_unsupported(
            "component bounds overlap without a certified point contact",
        ))
    }
}

fn betti_contacts(
    topo: &Topology,
    parts: &[Vec<FaceId>],
    inner: &[remus_topology::shell::ShellId],
) -> Result<(u64, u64), crate::OperationsError> {
    use std::collections::{BTreeMap, BTreeSet};
    if parts.len() == 1 {
        return Ok((1, 0));
    }
    // Bound pair work as in the outer component validation pass.
    if parts.len().saturating_mul(parts.len().saturating_sub(1)) / 2 > 4096 {
        return Err(betti_unsupported("component contact budget exceeded"));
    }
    // General cylinder projections have no certified face bound. A
    // complete pair can instead prove its intersection on the carriers.
    if let [a, b] = parts
        && inner.is_empty()
        && betti_pair::cylinder::joined(topo, a, b)
    {
        return Ok((1, 0));
    }
    let extents = parts
        .iter()
        .map(|faces| ComponentExtent::read(topo, faces))
        .collect::<Result<Vec<_>, _>>()?;
    let mut contacts = BTreeMap::<_, BTreeSet<usize>>::new();
    for (i, a) in extents.iter().enumerate() {
        for (j, b) in extents[..i].iter().enumerate() {
            match a.contact(b) {
                Ok(Some(point)) => {
                    contacts.entry(point).or_default().extend([i, j]);
                }
                Ok(None) => {}
                Err(error) => {
                    return match betti_pair::certify(topo, parts, &extents, inner) {
                        Some(betti_pair::Relation::Separate) => Ok((2, 0)),
                        Some(betti_pair::Relation::Joined) => Ok((1, 0)),
                        None => Err(error),
                    };
                }
            }
        }
    }
    // Replace each contact node by a spanning star. Every edge that joins
    // already connected pieces contributes one independent material cycle.
    let mut graph = vec![Vec::new(); parts.len()];
    let mut links = 0_u64;
    for ids in contacts.values() {
        let mut iter = ids.iter();
        if let Some(&i) = iter.next() {
            for &j in iter {
                graph[i].push(j);
                graph[j].push(i);
                links += 1;
            }
        }
    }
    let mut seen = vec![false; parts.len()];
    let mut pieces = 0_u64;
    for i in 0..parts.len() {
        if !seen[i] {
            pieces += 1;
            let mut stack = vec![i];
            while let Some(j) = stack.pop() {
                if !std::mem::replace(&mut seen[j], true) {
                    stack.extend(&graph[j]);
                }
            }
        }
    }
    Ok((pieces, links + pieces - parts.len() as u64))
}

/// Decompose a solid's faces into edge-connected components.
///
/// Two faces belong to the same component when they share an edge. The
/// first component contains the solid's first face; ordering beyond that is
/// discovery order.
fn face_connectivity_components<V: std::ops::Deref<Target = [remus_topology::face::FaceId]>>(
    faces: &[remus_topology::face::FaceId],
    edge_map: &std::collections::BTreeMap<usize, V>,
) -> Vec<Vec<remus_topology::face::FaceId>> {
    use std::collections::{HashMap, HashSet, VecDeque};

    // Face index -> neighbor face indices via shared edges. A shared edge only
    // needs a spanning star to connect all of its incident faces; materializing
    // the complete clique would make this quadratic for malformed,
    // high-fanout edges that validation is expected to reject.
    let mut adjacency: HashMap<usize, HashSet<usize>> = HashMap::new();
    for adj_faces in edge_map.values() {
        let adj_faces: &[remus_topology::face::FaceId] = adj_faces;
        let Some((first, rest)) = adj_faces.split_first() else {
            continue;
        };
        for face in rest {
            if first.index() != face.index() {
                adjacency
                    .entry(first.index())
                    .or_default()
                    .insert(face.index());
                adjacency
                    .entry(face.index())
                    .or_default()
                    .insert(first.index());
            }
        }
    }

    let by_index: HashMap<usize, remus_topology::face::FaceId> =
        faces.iter().map(|f| (f.index(), *f)).collect();
    let mut visited: HashSet<usize> = HashSet::new();
    let mut components = Vec::new();
    for &start in faces {
        if !visited.insert(start.index()) {
            continue;
        }
        let mut component = vec![start];
        let mut queue = VecDeque::from([start.index()]);
        while let Some(current) = queue.pop_front() {
            if let Some(neighbors) = adjacency.get(&current) {
                for &n in neighbors {
                    if by_index.contains_key(&n) && visited.insert(n) {
                        component.push(by_index[&n]);
                        queue.push_back(n);
                    }
                }
            }
        }
        components.push(component);
    }
    components
}

/// Which edge-connected components the component checks read as outer
/// material, as opposed to cavity.
///
/// A component is cavity when it carries a face of an inner shell, or when
/// every one of its faces is in `declared` (see
/// [`validate_solid_with_cavity_faces`]). Declaring part of a component
/// exempts nothing.
struct OuterComponents {
    outer_shell: std::collections::HashSet<usize>,
    declared: std::collections::HashSet<usize>,
}

impl OuterComponents {
    fn new(
        topo: &Topology,
        solid: SolidId,
        declared: &[FaceId],
    ) -> Result<Self, crate::OperationsError> {
        Ok(Self {
            outer_shell: topo
                .shell(topo.solid(solid)?.outer_shell())?
                .faces()
                .iter()
                .map(|f| f.index())
                .collect(),
            declared: declared.iter().map(|f| f.index()).collect(),
        })
    }

    fn is_outer(&self, component: &[FaceId]) -> bool {
        component
            .iter()
            .all(|f| self.outer_shell.contains(&f.index()))
            && !component.iter().all(|f| self.declared.contains(&f.index()))
    }
}

/// The exact power of two that brings a pair of component boxes smaller than
/// a unit (their union's diagonal) to between one and two units across, or
/// `1` for a pair a unit or more across. Scaling by it is exact (no
/// coordinate is brought past a sixteenth of the largest float).
fn unit_scale(a: &remus_math::aabb::Aabb3, b: &remus_math::aabb::Aabb3) -> f64 {
    let span = Vec3::new(
        a.max.x().max(b.max.x()) - a.min.x().min(b.min.x()),
        a.max.y().max(b.max.y()) - a.min.y().min(b.min.y()),
        a.max.z().max(b.max.z()) - a.min.z().min(b.min.z()),
    )
    .length();
    if !(span.is_finite() && span > 0.0 && span < 1.0) {
        return 1.0;
    }
    // Its coordinates stay finite: doubling stops while the farthest one,
    // doubled again, would pass a sixteenth of the largest float.
    let reach = [a.min, a.max, b.min, b.max]
        .iter()
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(span, f64::max);
    // The doublings that bring `span` to `[1, 2)`.
    let mut unit = 1.0_f64;
    while span * unit < 1.0 && reach * unit < f64::MAX / 32.0 {
        unit *= 2.0;
    }
    unit
}

// Upper bound on the projection of one positive-weight rational quadratic.
// For h between max(a,c) and b, the Bernstein form of h - projection
// has a negative middle coefficient. It stays nonnegative on the span
// iff the product of the end coefficients is at least the squared middle
// coefficient. Only lower the upper bound after proving that inequality.
fn polar_span_bound([a, b, c]: [f64; 3], [wa, wb, wc]: [f64; 3]) -> f64 {
    let mut lo = a.max(c);
    if b <= lo {
        return lo;
    }
    let mut hi = b;
    for _ in 0..56 {
        let h = lo.midpoint(hi);
        if h <= lo || h >= hi {
            break;
        }
        let lower = |x: f64, w: f64| ((h - x).next_down() * w).next_down().max(0.);
        let ends = (lower(a, wa) * lower(c, wc)).next_down();
        let middle = ((b - h).next_up() * wb).next_up();
        if ends >= (middle * middle).next_up() {
            hi = h;
        } else {
            lo = h;
        }
    }
    hi
}

/// A contact between polar shells can be unresolved at every mesh
/// refinement. Try the direction between their pole midpoints as a
/// separating axis. The full projected surfaces must separate, using
/// the same margin as the world boxes. At fixed longitude the latitude
/// curve is a positive-weight average of the projected column curves.
pub(crate) fn polar_hull_overlap(topo: &Topology, a: &[FaceId], b: &[FaceId]) -> Option<f64> {
    let middle = |ids: &[FaceId]| {
        let FaceSurface::Nurbs(s) = topo.face(*ids.first()?).ok()?.surface() else {
            return None;
        };
        let row = &s.control_points()[0];
        Some(row[0] + (*row.last()? - row[0]) * 0.5)
    };
    let origin = middle(a)?;
    let axis = (middle(b)? - origin).normalize().ok()?;
    let support = |ids: &[FaceId], direction: Vec3| {
        let mut bound = f64::NEG_INFINITY;
        for &id in ids {
            let face = topo.face(id).ok()?;
            let FaceSurface::Nurbs(s) = face.surface() else {
                return None;
            };
            if !crate::measure::helpers::polar_patch(topo, face)
                || s.validate().is_err()
                || !s.knots_u().is_sorted()
                || !s.knots_v().is_sorted()
            {
                return None;
            }
            let clamped = s.knots_u() == [0., 0., 0., 1., 1., 1.];
            for j in 0..s.control_points()[0].len() {
                let mut values = [0.; 3];
                let mut weights = [0.; 3];
                for i in 0..3 {
                    let v = s.control_points()[i][j] - origin;
                    let value = v.dot(direction) + 32. * f64::EPSILON * v.length();
                    let w = s.weights()[i][j];
                    if !(value.is_finite() && w.is_finite() && w > 0.) {
                        return None;
                    }
                    values[i] = value;
                    weights[i] = w;
                }
                let upper = if clamped {
                    polar_span_bound(values, weights)
                } else {
                    values.into_iter().fold(f64::NEG_INFINITY, f64::max)
                };
                bound = bound.max(upper);
            }
        }
        Some(bound)
    };
    Some(support(a, axis)? + support(b, -axis)?)
}

/// Whether any two OUTER-shell face components materially overlap in space.
///
/// The hazard is NESTING — a tool fragment left closed but floating inside the
/// stock (the equal-radius cross-drill's sealed bore lobes), which must not be
/// blessed as a disjoint union or the consuming editor's repair path stays
/// silent. Side-by-side pieces are exactly what multi-component acceptance is
/// for.
///
/// AABB *intersection* is the wrong predicate for nesting, because an AABB is
/// only tight on axis-aligned geometry. A cylinder standing off the box's
/// CORNER diagonal is a clear distance from it, yet the two boxes interpenetrate
/// over the whole corner region — so an intersection-thickness test called a
/// genuinely disjoint fuse "debris" and reported a bogus disconnected shell,
/// dependent on where the operand sat rather than on whether it touched.
/// Containment is tight in the direction that matters: nesting implies it, and a
/// diagonal offset does not manufacture it.
///
/// So the test mirrors the boolean gate's `components_are_disjoint_pieces`: AABB
/// containment (from sampled face polygons — vertex positions alone
/// under-represent curved faces, whose only stored vertices may sit on a seam)
/// is the cheap PRE-FILTER, and a suspect pair earns its verdict from a real
/// ray-parity test against the enclosing candidate's own surface. That second
/// stage matters because containment is necessary but not sufficient: a ring's
/// box contains the box of a separate piece sitting in its hole. A vertex can
/// lie on the other's surface, so the middles of both pieces' faces are probed
/// in the other too ([`component_surface_reaches_into`]), and their surfaces
/// read for a crossing ([`component_surfaces_cross`]).
///
/// Two exemptions mirror how legitimate containment arises: components carrying
/// any inner-shell (cavity) face (containment is a cavity's defining property),
/// and pairs where either component has genus above zero (a full hollow revolve
/// stores its toroidal cavity wall as a second outer-shell component — the shape
/// the historical higher-genus connectivity skip existed for). A piece enclosed
/// by another is a separate lump only when it stands in air in one of the
/// solid's cavities ([`island::stands_in_air`]). Whenever the
/// answer cannot be established the result is `true`, failing toward the
/// historical "disconnected" report rather than blessing the unknown.
fn outer_components_materially_overlap(
    topo: &Topology,
    solid: SolidId,
    components: &[Vec<remus_topology::face::FaceId>],
    component_genus_2: &[i64],
    cavity_faces: &[FaceId],
) -> Result<bool, crate::OperationsError> {
    // Keep strict validation safe for untrusted models. A spatial index alone
    // cannot bound the worst case because arbitrarily many component AABBs can
    // be mutually nested. Exceeding this budget fails closed, preserving the
    // historical disconnected-shell verdict instead of spending quadratic
    // time on a crafted solid.
    const MAX_COMPONENT_PAIR_CHECKS: usize = 4_096;

    let outer = OuterComponents::new(topo, solid, cavity_faces)?;

    // (index into `components`, AABB, genus*2) for each outer-shell component.
    let mut boxes: Vec<(usize, remus_math::aabb::Aabb3, i64)> = Vec::new();
    // Whether the solid has a cavity an outer component may float in.
    let mut has_cavity = false;
    for (ci, comp) in components.iter().enumerate() {
        if !outer.is_outer(comp) {
            // A cavity component: containment is expected.
            has_cavity = true;
            continue;
        }
        let genus_2 = component_genus_2.get(ci).copied().unwrap_or(0);
        let mut pts: Vec<remus_math::vec::Point3> = Vec::new();
        for &fid in comp {
            if let Ok(poly) = crate::polygon::face_polygon(topo, fid) {
                pts.extend(poly);
            }
        }
        if pts.len() < 3 {
            // Cannot establish an extent — fail toward the historical
            // "disconnected" report rather than blessing the unknown.
            return Ok(true);
        }
        // A face's sampled polygon follows its boundary only: a hemisphere's
        // is its equator, so a ball's box was flat and a ball pressed into a
        // block's corner passed as disjoint. Widen it to the box of each
        // face's patch of its carrier.
        let mut bbox = remus_math::aabb::Aabb3::from_points(pts);
        if let Ok(patches) = crate::measure::face_set_bounding_box(topo, comp) {
            bbox = bbox.union(patches);
        }
        boxes.push((ci, bbox, genus_2));
    }

    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    let contains = |o: &remus_math::aabb::Aabb3, i: &remus_math::aabb::Aabb3| {
        o.min.x() - eps <= i.min.x()
            && o.min.y() - eps <= i.min.y()
            && o.min.z() - eps <= i.min.z()
            && o.max.x() + eps >= i.max.x()
            && o.max.y() + eps >= i.max.y()
            && o.max.z() + eps >= i.max.z()
    };
    let materially_intersects = |a: &remus_math::aabb::Aabb3, b: &remus_math::aabb::Aabb3| {
        a.max.x().min(b.max.x()) - a.min.x().max(b.min.x()) > eps
            && a.max.y().min(b.max.y()) - a.min.y().max(b.min.y()) > eps
            && a.max.z().min(b.max.z()) - a.min.z().max(b.min.z()) > eps
    };

    let mut pair_checks = 0usize;
    for (i, (ci_a, a, ga)) in boxes.iter().enumerate() {
        for (ci_b, b, gb) in boxes.iter().skip(i + 1) {
            pair_checks += 1;
            if pair_checks > MAX_COMPONENT_PAIR_CHECKS {
                return Ok(true);
            }
            if *ga > 0 || *gb > 0 {
                continue; // higher-genus containment is a cavity wall, not debris
            }
            if polar_hull_overlap(topo, &components[*ci_a], &components[*ci_b])
                .is_some_and(|overlap| overlap <= eps)
            {
                continue;
            }
            // Containment is the nesting case. For partial AABB overlap, test
            // every boundary vertex in both directions: accepting the pair
            // solely because neither box contains the other would let ordinary
            // interpenetrating components bypass validation.
            let (outer_ci, outer_box, inner_ci, inner_box) = if contains(a, b) {
                (*ci_a, a, *ci_b, b)
            } else if contains(b, a) {
                (*ci_b, b, *ci_a, a)
            } else {
                if !materially_intersects(a, b) {
                    continue;
                }
                if component_surfaces_cross(topo, [&components[*ci_a], &components[*ci_b]], [a, b])?
                {
                    return Ok(true);
                }
                for (probe_ci, surface_ci, surface_box) in [(*ci_a, *ci_b, b), (*ci_b, *ci_a, a)] {
                    let diag = (surface_box.max - surface_box.min).length();
                    let deflection = (diag / 200.0).max(1e-4);
                    // A vertex both components use is where they touch: it
                    // lies on the other's surface, so its ray parity reads
                    // only which side the fixed ray leaves by (one of two
                    // equal cylinders' halves, touching at the section's two
                    // tangent points, read as overlapping in one operand
                    // order and not the other). Every other vertex is probed.
                    let shared = component_vertex_indices(topo, &components[surface_ci])?;
                    let mut probes = Vec::new();
                    for &fid in &components[probe_ci] {
                        let face = topo.face(fid)?;
                        for wid in std::iter::once(face.outer_wire())
                            .chain(face.inner_wires().iter().copied())
                        {
                            for oe in topo.wire(wid)?.edges() {
                                let vid = topo.edge(oe.edge())?.start();
                                if shared.binary_search(&vid.index()).is_ok() {
                                    continue;
                                }
                                probes.push(topo.vertex(vid)?.point());
                            }
                        }
                    }
                    if probes.is_empty() {
                        return Ok(true);
                    }
                    match component_encloses_any_point_in_mesh_box(
                        topo,
                        &components[surface_ci],
                        &probes,
                        deflection,
                    ) {
                        Some(true) => return Ok(true),
                        Some(false) => {}
                        None => return Ok(true),
                    }
                }
                continue;
            };
            // Confirm with ray parity against the enclosing candidate's own
            // surface, so a piece merely sitting in a ring's hole survives.
            let diag = (outer_box.max - outer_box.min).length();
            let deflection = (diag / 200.0).max(1e-4);
            let Some(probe) = any_vertex_of(topo, &components[inner_ci]) else {
                return Ok(true);
            };
            match component_encloses_point(topo, &components[outer_ci], probe, deflection) {
                // Inside the other's outer surface, the piece is a separate
                // lump only when it stands in air: proven apart from every
                // other closed surface of the solid (the other components and
                // the cavities), so that no crossing is left to check, and
                // enclosed by an even number of them.
                Some(true) => {
                    let others: Vec<&[FaceId]> = components
                        .iter()
                        .enumerate()
                        .filter(|&(k, _)| k != inner_ci)
                        .map(|(_, faces)| faces.as_slice())
                        .collect();
                    if has_cavity && island::stands_in_air(topo, &components[inner_ci], &others) {
                        continue;
                    }
                    return Ok(true);
                }
                Some(false) => {}
                None => return Ok(true),
            }
            // The vertex can lie on a face the two share (a cube buried with
            // a face flush with the other's), and an inscribed piece touches
            // the other's faces with all its edges: probe the middles of the
            // faces of each in the other, which boxes alike may hold either
            // way round.
            for (surface_ci, surface_box, probe_ci, probe_box) in [
                (outer_ci, outer_box, inner_ci, inner_box),
                (inner_ci, inner_box, outer_ci, outer_box),
            ] {
                match component_surface_reaches_into(
                    topo,
                    &components[surface_ci],
                    surface_box,
                    &components[probe_ci],
                    probe_box,
                )? {
                    Some(false) => {}
                    Some(true) | None => return Ok(true),
                }
            }
            // The probe stands outside, yet the inner piece may still reach
            // into the outer one's material (a post in a notch whose wall
            // runs into the notch's arm): their surfaces then cross.
            if component_surfaces_cross(
                topo,
                [&components[outer_ci], &components[inner_ci]],
                [outer_box, inner_box],
            )? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Refinement levels past the first reading in [`component_surfaces_cross`],
/// each with a quarter of the last one's deflection, by which its reading is
/// established: out of budget before the last, it fails closed.
const SURFACE_CROSSING_LEVELS: u32 = 3;

/// Further levels [`component_surfaces_cross`] reads while faces still come
/// near and its budget holds them, each at a quarter of the last one's
/// deflection: out of budget, it keeps the established reading.
const SURFACE_CROSSING_CLOSER_LEVELS: u32 = 2;

/// Triangles one component may be meshed into at a closer level (at most
/// [`SurfaceCrossingBudget::triangles`]).
const SURFACE_CROSSING_CLOSER_TRIANGLES: usize = 1 << 14;

/// The work [`component_surfaces_cross`] may spend past its first reading.
#[derive(Clone, Copy, Debug)]
struct SurfaceCrossingBudget {
    /// Triangles one component may be meshed into at a refined level.
    triangles: usize,
    /// Candidate triangle pairs tested over all refined levels together.
    pairs: usize,
}

/// The budget strict validation reads with: with `2¹⁸` triangles a side and
/// `2²²` candidate pairs, a pair of components spends at most about four
/// million triangle tests past the first reading, however their boxes nest.
const SURFACE_CROSSING_BUDGET: SurfaceCrossingBudget = SurfaceCrossingBudget {
    triangles: 1 << 18,
    pairs: 1 << 22,
};

/// The work one [`component_surfaces_cross`] reading spent, for tests.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct SurfaceCrossingWork {
    /// The last level read (`0` for the first reading).
    level: u32,
    /// Candidate pairs tested at the first reading.
    first_pairs: usize,
    /// Faces meshed over the refined levels, both sides.
    refined_faces: usize,
    /// Triangles meshed over the refined levels, both sides, including a
    /// face's mesh that took its side past the budget.
    refined_triangles: usize,
    /// The most triangles one side was meshed into at one refined level.
    widest_side: usize,
    /// Candidate pairs tested over the refined levels.
    refined_pairs: usize,
    /// [`Self::refined_pairs`] by the end of the last established level.
    established_pairs: usize,
    /// [`Self::widest_side`] by the end of the last established level.
    established_widest: usize,
}

/// A face's mesh as triangles, as [`component_surfaces_cross`] reads it, or
/// `None` when it holds an `allowance` of triangles and the tessellator
/// declines a mesh past it before making it
/// ([`crate::tessellate::with_triangle_allowance`]), or when no mesh held to
/// the deflection is read for a full-turn band (its certified grid declined;
/// [`crate::tessellate::tessellate_within_trim_held`]), at any level. The face
/// is one of `body` where one is named.
fn face_triangles(
    topo: &Topology,
    body: Option<&crate::tessellate::BodyShells>,
    face: FaceId,
    deflection: f64,
    allowance: Option<usize>,
) -> Result<Option<Vec<[Point3; 3]>>, crate::OperationsError> {
    let held = || crate::tessellate::tessellate_within_trim_held(topo, body, face, deflection);
    let mesh = match allowance {
        None => held()?,
        Some(allowance) => {
            let (mesh, declined) = crate::tessellate::with_triangle_allowance(allowance, held);
            if declined {
                return Ok(None);
            }
            mesh?
        }
    };
    let Some(mesh) = mesh else {
        return Ok(None);
    };
    let pos = &mesh.positions;
    Ok(Some(
        mesh.indices
            .chunks_exact(3)
            .map(|tri| {
                [
                    pos[tri[0] as usize],
                    pos[tri[1] as usize],
                    pos[tri[2] as usize],
                ]
            })
            .collect(),
    ))
}

/// How far a face's mesh may stand from the face, for
/// [`component_surfaces_cross`].
#[derive(Clone, Copy, Debug)]
struct FaceChord {
    /// The largest tolerance the face's edges and vertices state.
    stated: f64,
    /// The face's carrier is curved: its triangles stand off it by up to the
    /// deflection (a plane's lie in it).
    curved_carrier: bool,
    /// The face has a curved carrier or a curved edge: its triangles' edges
    /// along its boundary stand within its carrier by up to the deflection (a
    /// plane bounded by straight edges is covered exactly).
    curved_boundary: bool,
}

impl FaceChord {
    fn of(topo: &Topology, face: FaceId) -> Result<Self, crate::OperationsError> {
        let data = topo.face(face)?;
        let curved_carrier = !matches!(data.surface(), FaceSurface::Plane { .. });
        let mut stated = 0.0_f64;
        let mut curved_edge = false;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                let edge = topo.edge(oe.edge())?;
                curved_edge |= !matches!(edge.curve(), EdgeCurve::Line);
                stated = stated.max(edge.tolerance().unwrap_or(0.0));
                for vertex in [edge.start(), edge.end()] {
                    stated = stated.max(topo.vertex(vertex)?.tolerance());
                }
            }
        }
        Ok(Self {
            stated,
            curved_carrier,
            curved_boundary: curved_carrier || curved_edge,
        })
    }

    /// How far the face's mesh at `deflection` stands off its carrier, and
    /// within it along its boundary.
    fn reach(self, deflection: f64) -> (f64, f64) {
        let charge = |curved: bool| self.stated + if curved { deflection } else { 0.0 };
        (charge(self.curved_carrier), charge(self.curved_boundary))
    }
}

/// A face still read by [`component_surfaces_cross`].
#[derive(Clone, Copy, Debug)]
struct ActiveFace {
    id: FaceId,
    chord: FaceChord,
    /// The triangles its last mesh held (`0` before the first).
    last_count: usize,
}

/// Do the surfaces of two outer components cross, so that they share material?
///
/// Read on their meshes, first at a two-hundredth of each component's box
/// diagonal (as the overlap veto always has, now with no absolute floor, so the
/// reading is the same at every scale). A mesh's triangles lie within its
/// deflection of the faces it stands for (the tessellator's chord bound), and
/// its vertices on them. Chords of a convex face stand inside its material and
/// chords of a concave one (a notch's wall) stand out into the air, by up to
/// the deflection, so two meshes can cross where their faces stand apart, or
/// only touch (a post `0.05` from a notch's wall whose chords stand `0.087`
/// out). A plane's triangles lie in it, and where it is bounded by straight
/// edges they cover it exactly; only curved carriers, and curved boundaries
/// within a carrier, are charged the deflection ([`FaceChord`]), and every face
/// the tolerances its edges and vertices state. A crossing counts only when
/// each triangle has vertices on both sides of the other's plane by more than
/// what the two faces are charged off their carriers, and they overlap along
/// the planes' common line by more than what they are charged along their
/// boundaries: then each surface has points on both sides of the other beyond
/// what its chords can account for, and they cross (an approximation resting on
/// the chord bound, not a proof). Pairs of triangles that come within twice the
/// deflections of each other, or cross less deeply, keep their faces: those
/// faces alone are meshed again at a quarter of the deflection, three times
/// over ([`SURFACE_CROSSING_LEVELS`]), and while faces still come near, twice
/// more ([`SURFACE_CROSSING_CLOSER_LEVELS`], each side held to
/// [`SURFACE_CROSSING_CLOSER_TRIANGLES`], so a ball touching a floor, whose
/// mesh grows fourfold a level, is not meshed finer than that); once no faces
/// come near, the surfaces meet nowhere, and what is left near at the last
/// level reads as contact. The common line's overlap is measured as a length
/// along it, so it reads alike whichever way the line runs. So material both
/// pieces share is found once it is thicker than about twice the sum of the two
/// components' deflections at the third level (`1 / 6400` of their box
/// diagonals together, which turning the part changes by up to `√3`) at most,
/// often down to the fifth's, and between planes bounded by straight edges once
/// it is thicker than their stated tolerances: the #2375 K10 drill's cap
/// meeting the bar's in a sliver `0.008` of its unit deep is found at every
/// scale and placement, where the first reading's chords missed it, and, at the
/// closer levels, the drill from `z ≥ 9.905` to `9.909` (an inscribed ball
/// `1.6e-3` to `3.2e-4` of the unit in radius) at full scale and at `3e-4`,
/// turned or not, as are two slabs `1000` long crossing in a cube `0.05`
/// across, while a post `1e-4` from a notch's wall, or an edge or a point on a
/// floor, is contact. Thinner material goes unseen (from `z ≥ 9.9099`, `2.9e-5`
/// in radius, and at `3e-4` of the scale near the linear tolerance, `9.9095`
/// turned): it is read as contact, which is not a proof of clearance. Triangles
/// are read at unit size ([`unit_scale`]), and candidate pairs come from a
/// bounding volume tree over one side's triangle boxes, so the first reading
/// tests no more pairs than the all-pairs test it replaces, and the refined
/// levels' work follows the pairs that come near, held to
/// [`SURFACE_CROSSING_BUDGET`] over all of them: a side's faces are meshed one
/// at a time only while the side has triangles left for at least as many as the
/// face's last mesh held (a mesh at a quarter of the deflection is seldom
/// coarser), and holding what it has left, so the analytic grid of a cylinder,
/// cone, sphere or torus band, and the triangulation of a plane (its simple
/// outline's samples, less two, and two more for each hole), that would take it
/// past are declined before they are made. A face meshed otherwise (a NURBS
/// patch, a chart triangulation of a curved face), or a planar outline that is
/// not simple, tells its size only once it is made, so it can take its side
/// past by its own mesh; that, a declined mesh (a full-turn band is read only
/// on its certified grid, at the first reading too, never a mesh no bound holds
/// to the deflection), or candidates past the pairs end the reading: by the
/// third level unestablished, which fails closed (`true`), past it keeping the
/// third level's reading (contact).
fn component_surfaces_cross(
    topo: &Topology,
    faces: [&[FaceId]; 2],
    boxes: [&remus_math::aabb::Aabb3; 2],
) -> Result<bool, crate::OperationsError> {
    let first: remus_math::det_hash::DetHashSet<FaceId> = faces[0].iter().copied().collect();
    let bodies = faces.map(crate::tessellate::BodyShells::of_faces);
    component_surfaces_cross_within(
        topo,
        faces,
        boxes,
        SURFACE_CROSSING_BUDGET,
        &mut SurfaceCrossingWork::default(),
        &mut |face, deflection, allowance| {
            let body = &bodies[usize::from(!first.contains(&face))];
            face_triangles(topo, Some(body), face, deflection, allowance)
        },
    )
}

/// Meshes a face at a deflection for [`component_surfaces_cross_within`],
/// holding an allowance of triangles past the first reading (see
/// [`face_triangles`]).
type FaceMesher<'a> = dyn FnMut(FaceId, f64, Option<usize>) -> Result<Option<Vec<[Point3; 3]>>, crate::OperationsError>
    + 'a;

/// [`component_surfaces_cross`] under `budget`, meshing each face through
/// `mesh` (holding the triangles its side has left past the first reading; see
/// [`face_triangles`]) and recording its work in `work`.
fn component_surfaces_cross_within(
    topo: &Topology,
    faces: [&[FaceId]; 2],
    boxes: [&remus_math::aabb::Aabb3; 2],
    budget: SurfaceCrossingBudget,
    work: &mut SurfaceCrossingWork,
    mesh: &mut FaceMesher<'_>,
) -> Result<bool, crate::OperationsError> {
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    // See `unit_scale`: the triangle tests' coplanarity gates are not
    // dimensionless, so a part smaller than a unit is read at unit size.
    let unit = unit_scale(boxes[0], boxes[1]);
    let scaled = |t: [Point3; 3]| t.map(|p| Point3::new(p.x() * unit, p.y() * unit, p.z() * unit));
    let mut deflection = boxes.map(|b| (b.max - b.min).length() / 200.0);
    let mut active: [Vec<ActiveFace>; 2] = [Vec::new(), Vec::new()];
    for (side, side_faces) in faces.iter().enumerate() {
        for &id in *side_faces {
            active[side].push(ActiveFace {
                id,
                chord: FaceChord::of(topo, id)?,
                last_count: 0,
            });
        }
    }
    let mut hits = Vec::new();
    for level in 0..=SURFACE_CROSSING_LEVELS + SURFACE_CROSSING_CLOSER_LEVELS {
        work.level = level;
        let refined = level > 0;
        // Out of budget by the last established level, the reading is
        // unestablished and fails closed; past it, it keeps that reading
        // (contact).
        let exhausted = level <= SURFACE_CROSSING_LEVELS;
        let side_triangles = if exhausted {
            budget.triangles
        } else {
            budget.triangles.min(SURFACE_CROSSING_CLOSER_TRIANGLES)
        };
        // (triangle, index of its face in `active`) per side.
        let mut triangles: [Vec<([Point3; 3], usize)>; 2] = [Vec::new(), Vec::new()];
        for side in 0..2 {
            for (index, face) in active[side].iter_mut().enumerate() {
                let allowance = if refined {
                    let left = side_triangles.saturating_sub(triangles[side].len());
                    if left == 0 || face.last_count > left {
                        return Ok(exhausted);
                    }
                    Some(left)
                } else {
                    None
                };
                let Some(face_mesh) = mesh(face.id, deflection[side], allowance)? else {
                    return Ok(exhausted);
                };
                let count = face_mesh.len();
                if refined {
                    work.refined_faces += 1;
                    work.refined_triangles += count;
                    if triangles[side].len() + count > side_triangles {
                        return Ok(exhausted);
                    }
                }
                face.last_count = count;
                triangles[side].extend(face_mesh.into_iter().map(|t| (t, index)));
            }
            if refined {
                work.widest_side = work.widest_side.max(triangles[side].len());
            }
        }
        // What each face's mesh at this level is charged, off its carrier and
        // along its boundary, at unit size.
        let reach: [Vec<(f64, f64)>; 2] = [0, 1].map(|side| {
            active[side]
                .iter()
                .map(|face| {
                    let (off, along) = face.chord.reach(deflection[side]);
                    (off * unit, along * unit)
                })
                .collect()
        });
        let near_reach = 2.0 * (deflection[0] + deflection[1]) + eps;
        let boxed: Vec<(usize, remus_math::aabb::Aabb3)> = triangles[1]
            .iter()
            .enumerate()
            .map(|(j, (t, _))| (j, remus_math::aabb::Aabb3::from_points(*t)))
            .collect();
        let tree = remus_math::bvh::Bvh::build(&boxed);
        let mut near = active.each_ref().map(|side| vec![false; side.len()]);
        let mut any_near = false;
        for &(ta, fa) in &triangles[0] {
            tree.query_overlap_into(
                &remus_math::aabb::Aabb3::from_points(ta).expanded(near_reach),
                &mut hits,
            );
            if refined {
                if work.refined_pairs + hits.len() > budget.pairs {
                    return Ok(exhausted);
                }
                work.refined_pairs += hits.len();
            } else {
                work.first_pairs += hits.len();
            }
            for &j in &hits {
                let (tb, fb) = triangles[1][j];
                let ((off_a, along_a), (off_b, along_b)) = (reach[0][fa], reach[1][fb]);
                let margin = eps * unit;
                if crate::triangle_intersection::triangles_cross(
                    scaled(ta),
                    scaled(tb),
                    off_a + off_b + margin,
                    along_a + along_b + margin,
                ) {
                    return Ok(true);
                }
                near[0][fa] = true;
                near[1][fb] = true;
                any_near = true;
            }
        }
        if level == SURFACE_CROSSING_LEVELS {
            work.established_pairs = work.refined_pairs;
            work.established_widest = work.widest_side;
        }
        if !any_near {
            return Ok(false);
        }
        for side in 0..2 {
            let mut is_near = near[side].iter();
            active[side].retain(|_| is_near.next().copied().unwrap_or(false));
            deflection[side] /= 4.0;
        }
    }
    Ok(false)
}

/// Most points [`component_surface_reaches_into`] probes on one component's
/// surface.
const MAX_SURFACE_PROBES: usize = 512;

/// Points [`component_surface_reaches_into`] probes on one face, at most: the
/// centroids of its largest triangles.
const SURFACE_PROBES_PER_FACE: usize = 4;

/// Does the surface of `probe_faces` reach into the material `faces` bound,
/// clear of their surface, so that the two components share material?
///
/// A point of one closed component's surface strictly inside another holds
/// material of both about it. Points are taken inside the faces, never on
/// their edges or vertices: a vertex can lie on a face the two share (a cube
/// buried with one face flush with the other's, its ray leaving through that
/// face), and the edges of a prism inscribed in a box lie on the box's faces,
/// while the middle of each face of either lies in the other's material.
/// They are the centroids of each face's largest triangles in its mesh at a
/// two-hundredth of its component's box diagonal, taken face by face, the
/// largest of each face first, at most [`SURFACE_PROBES_PER_FACE`] a face and
/// [`MAX_SURFACE_PROBES`] in all, so the work is bounded however many faces it
/// has. A centroid stands off its face by what the face is charged off its
/// carrier ([`FaceChord`]), and the other component's mesh (at a two-hundredth
/// of its own diagonal) from its surface by what each of its faces is charged
/// off its carrier and along its boundary: a centroid counts only when it lies
/// farther from that mesh than both charges and the overlap margin together,
/// so a point of a face the two share, or touching or standing near the
/// other's surface, never does (a post beside a notch's concave wall, whose
/// chords stand into the air). Then it lies on the same side of the mesh as of
/// the surface, which ray parity reads, every crossing decided exactly
/// ([`exact_ray_parity`]), at most [`PARITY_DIRECTIONS`] rays a point. `None`
/// when a face has no mesh, or no two of a point's rays agree.
fn component_surface_reaches_into(
    topo: &Topology,
    faces: &[FaceId],
    faces_box: &remus_math::aabb::Aabb3,
    probe_faces: &[FaceId],
    probe_box: &remus_math::aabb::Aabb3,
) -> Result<Option<bool>, crate::OperationsError> {
    use remus_math::aabb::Aabb3;
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    let [deflection, probe_deflection] =
        [faces_box, probe_box].map(|b| (b.max - b.min).length() / 200.0);
    // The surface's triangles, each with how far its face may stand from it.
    let [body, probed] = [faces, probe_faces].map(crate::tessellate::BodyShells::of_faces);
    let mut surface: Vec<([Point3; 3], f64)> = Vec::new();
    for &face in faces {
        let (off, along) = FaceChord::of(topo, face)?.reach(deflection);
        let Some(triangles) = face_triangles(topo, Some(&body), face, deflection, None)? else {
            return Ok(None);
        };
        surface.extend(triangles.into_iter().map(|t| (t, off + along)));
    }
    let Some(widest) = surface.iter().map(|&(_, reach)| reach).reduce(f64::max) else {
        return Ok(None);
    };
    // Each probe face's triangles, largest first, with its charge off its
    // carrier.
    let mut by_face: Vec<(Vec<[Point3; 3]>, f64)> = Vec::with_capacity(probe_faces.len());
    for &face in probe_faces {
        let (off, _) = FaceChord::of(topo, face)?.reach(probe_deflection);
        let Some(mut triangles) =
            face_triangles(topo, Some(&probed), face, probe_deflection, None)?
        else {
            return Ok(None);
        };
        let area = |t: &[Point3; 3]| (t[1] - t[0]).cross(t[2] - t[0]).length();
        triangles.compact_sort_by(|a, b| area(b).total_cmp(&area(a)));
        triangles.truncate(SURFACE_PROBES_PER_FACE);
        triangles.retain(|t| area(t) > 0.0);
        by_face.push((triangles, off));
    }
    let mut probes: Vec<(Point3, f64)> = Vec::new();
    'ranks: for rank in 0..SURFACE_PROBES_PER_FACE {
        for (triangles, off) in &by_face {
            if let Some(t) = triangles.get(rank) {
                if probes.len() == MAX_SURFACE_PROBES {
                    break 'ranks;
                }
                let c = Point3::new(
                    (t[0].x() + t[1].x() + t[2].x()) / 3.0,
                    (t[0].y() + t[1].y() + t[2].y()) / 3.0,
                    (t[0].z() + t[1].z() + t[2].z()) / 3.0,
                );
                probes.push((c, *off));
            }
        }
    }
    let boxed: Vec<(usize, Aabb3)> = surface
        .iter()
        .enumerate()
        .map(|(i, (t, _))| (i, Aabb3::from_points(*t)))
        .collect();
    let tree = remus_math::bvh::Bvh::build(&boxed);
    let mut hits = Vec::new();
    let clear: Vec<Point3> = probes
        .into_iter()
        .filter(|&(p, off)| {
            tree.query_overlap_into(
                &Aabb3::from_points([p]).expanded(widest + off + eps),
                &mut hits,
            );
            hits.iter().all(|&i| {
                let (t, reach) = surface[i];
                let q =
                    crate::triangle_intersection::closest_point_on_triangle(p, t[0], t[1], t[2]);
                (p - q).length() > reach + off + eps
            })
        })
        .map(|(p, _)| p)
        .collect();
    if clear.is_empty() {
        return Ok(Some(false));
    }
    let triangles: Vec<[Point3; 3]> = surface.iter().map(|&(t, _)| t).collect();
    let Some(extent) = triangles
        .iter()
        .map(|t| Aabb3::from_points(*t))
        .reduce(Aabb3::union)
    else {
        return Ok(None);
    };
    for p in clear {
        match exact_ray_parity(p, &triangles, &extent) {
            Some(false) => {}
            Some(true) => return Ok(Some(true)),
            None => return Ok(None),
        }
    }
    Ok(Some(false))
}

/// Directions [`exact_ray_parity`] casts along, in turn: irrational in every
/// component, no two parallel.
fn parity_directions() -> [Vec3; PARITY_DIRECTIONS] {
    let [r2, r3, r5, r7] = [2.0_f64, 3.0, 5.0, 7.0].map(f64::sqrt);
    [
        Vec3::new(r2, r3, r5),
        Vec3::new(r7, -r2, r3),
        Vec3::new(-r5, r7, -r2),
        Vec3::new(r3, r5, -r7),
    ]
}

/// Rays [`exact_ray_parity`] may cast from one point.
const PARITY_DIRECTIONS: usize = 4;

/// Is `p` inside the closed triangle mesh `triangles` (whose box is
/// `extent`), by the parity of rays' crossings, each decided exactly?
///
/// A point outside the mesh's box is outside it, and no ray is cast. Inside
/// it, a ray is the segment from `p` to a point `q` along a direction of
/// [`parity_directions`], farther from `p` than any point of `extent`, so it
/// crosses every triangle the ray does; [`segment_parity`] decides each
/// crossing by exact orientations. The sign for an edge is the same
/// computation, reversed exactly, in the two triangles sharing it, so a line
/// passing near a shared edge (the diagonal of a planar face's two triangles)
/// crosses exactly one of them; the watertight floating-point test reads its
/// edge functions with fused multiply-adds, which do not reverse exactly, and
/// a ray through a U block's inner face counted that diagonal twice, so a cube
/// standing clear in the block's slot read as inside it. A line through an
/// edge or vertex, or in a triangle's plane, is not read, and the next
/// direction is tried. Nothing is merged by distance, so no crossing of thin
/// material is lost.
///
/// Faces are meshed one by one, and two faces sharing a curved edge may
/// sample it apart (a sphere cap's band and the disc closing it), leaving a
/// sliver where a ray crosses one face's mesh and not the other's. So the
/// answer is the first parity two rays agree on: a ray through such a sliver
/// is outvoted, and when the rays split, or too few can be read, the point is
/// undecided (`None`).
///
/// `p` must be clear of every triangle (the caller keeps only such points), so
/// a triangle whose plane holds `p` or `q` is not crossed.
fn exact_ray_parity(
    p: Point3,
    triangles: &[[Point3; 3]],
    extent: &remus_math::aabb::Aabb3,
) -> Option<bool> {
    if !extent.contains_point(p) {
        return Some(false);
    }
    let reach = 2.0 * ((extent.max - extent.min).length() + (p - extent.min).length());
    let mut seen = [0_u8; 2];
    for dir in parity_directions() {
        let Ok(dir) = dir.normalize() else {
            continue;
        };
        let q = p + dir * reach;
        if !(q.x().is_finite() && q.y().is_finite() && q.z().is_finite()) || q == p {
            return None;
        }
        if let Some(odd) = segment_parity(p, q, triangles) {
            let count = &mut seen[usize::from(odd)];
            *count += 1;
            if *count == 2 {
                return Some(odd);
            }
        }
    }
    None
}

/// Does the segment `pq` cross `triangles` an odd number of times, decided
/// exactly? `None` when the line `pq` passes through an edge or vertex of a
/// triangle it meets, or lies in a triangle's plane. Neither end may lie on a
/// triangle.
fn segment_parity(p: Point3, q: Point3, triangles: &[[Point3; 3]]) -> Option<bool> {
    use remus_math::predicates::orient3d;
    let mut odd = false;
    for &[a, b, c] in triangles {
        let side_p = orient3d(a, b, c, p);
        let side_q = orient3d(a, b, c, q);
        if side_p == 0.0 && side_q == 0.0 {
            if collinear(a, b, c) {
                continue;
            }
            return None; // the line lies in the triangle's plane
        }
        if side_p == 0.0 || side_q == 0.0 || (side_p > 0.0) == (side_q > 0.0) {
            continue;
        }
        let edges = [
            orient3d(p, q, a, b),
            orient3d(p, q, b, c),
            orient3d(p, q, c, a),
        ];
        let positive = edges.iter().any(|&e| e > 0.0);
        let negative = edges.iter().any(|&e| e < 0.0);
        if positive && negative {
            continue;
        }
        if edges.contains(&0.0) {
            return None; // through an edge or a vertex
        }
        odd = !odd;
    }
    Some(odd)
}

/// Are `a`, `b` and `c` exactly collinear (every coordinate projection of
/// their triangle exactly degenerate)?
fn collinear(a: Point3, b: Point3, c: Point3) -> bool {
    use remus_math::predicates::orient2d;
    use remus_math::vec::Point2;
    let projections: [fn(Point3) -> Point2; 3] = [
        |p| Point2::new(p.x(), p.y()),
        |p| Point2::new(p.y(), p.z()),
        |p| Point2::new(p.z(), p.x()),
    ];
    projections
        .iter()
        .all(|f| orient2d(f(a), f(b), f(c)) == 0.0)
}

/// A planar face of two different OUTER-shell components that lie on one plane
/// with opposite effective normals and share interior points: an internal
/// wall (#1738).
///
/// Two closed components that meet face to face are one body with a
/// zero-thickness double wall through it, not a tangent or disjoint union. The
/// material-overlap test cannot see it (the components meet on a slab of zero
/// thickness), so a fuse that shell-merged two cylinders standing cap to cap
/// passed validation, and later fillets and cuts built wrong geometry.
///
/// Points are triangle centroids of each face's own mesh, so they lie in that
/// face's interior; a pair is a wall only when a centroid of one face is inside
/// BOTH trims, by the exact line-and-circle trim test, and on both planes
/// within linear tolerance. A centroid strictly
/// inside one face and inside the other means an open patch of contact, so
/// faces that meet only along an edge are never reported. The check adds an
/// error, so whatever it cannot decide (curved trims, an unresolved ray event,
/// an exhausted budget) is left unreported rather than flagged.
fn outer_components_internal_wall(
    topo: &Topology,
    solid: SolidId,
    components: &[Vec<FaceId>],
    cavity_faces: &[FaceId],
) -> Result<Option<(FaceId, FaceId)>, crate::OperationsError> {
    use remus_check::distance::PlanarTrim;

    const MAX_FACE_PAIR_CHECKS: usize = 4_096;
    const MAX_SAMPLES_PER_FACE: usize = 256;

    struct PlanarFace {
        component: usize,
        face: FaceId,
        normal: Vec3,
        offset: f64,
        bbox: remus_math::aabb::Aabb3,
    }

    let tol = Tolerance::new().linear;
    let outer = OuterComponents::new(topo, solid, cavity_faces)?;

    let mut planar = Vec::new();
    for (ci, comp) in components.iter().enumerate() {
        if !outer.is_outer(comp) {
            continue;
        }
        for &fid in comp {
            let Some(normal) = topo.face(fid)?.effective_plane_normal() else {
                continue;
            };
            let Ok(normal) = normal.normalize() else {
                continue;
            };
            let Ok(poly) = crate::polygon::face_polygon(topo, fid) else {
                continue;
            };
            let Some(&p0) = poly.first() else {
                continue;
            };
            planar.push(PlanarFace {
                component: ci,
                face: fid,
                normal,
                offset: normal.dot(p0 - Point3::new(0.0, 0.0, 0.0)),
                bbox: remus_math::aabb::Aabb3::from_points(poly),
            });
        }
    }

    // Interior samples of `face`: centroids of its own mesh triangles.
    let samples = |fid: FaceId, bbox: &remus_math::aabb::Aabb3| -> Option<Vec<Point3>> {
        let deflection = ((bbox.max - bbox.min).length() / 200.0).max(1e-4);
        let mesh = crate::tessellate::tessellate_within_trim(topo, None, fid, deflection).ok()?;
        let tris: Vec<_> = mesh.indices.chunks_exact(3).collect();
        let stride = tris.len().div_ceil(MAX_SAMPLES_PER_FACE).max(1);
        Some(
            tris.iter()
                .step_by(stride)
                .map(|t| {
                    let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
                    Point3::new(
                        (a.x() + b.x() + c.x()) / 3.0,
                        (a.y() + b.y() + c.y()) / 3.0,
                        (a.z() + b.z() + c.z()) / 3.0,
                    )
                })
                .collect(),
        )
    };

    let mut pair_checks = 0usize;
    for (i, a) in planar.iter().enumerate() {
        for b in planar.iter().skip(i + 1) {
            if a.component == b.component
                || a.normal.dot(b.normal) > -1.0 + 1e-9
                || (a.offset + b.offset).abs() > tol
                || !a.bbox.expanded(tol).intersects(b.bbox)
            {
                continue;
            }
            pair_checks += 1;
            if pair_checks > MAX_FACE_PAIR_CHECKS {
                return Ok(None);
            }
            let (Ok(trim_a), Ok(trim_b)) = (
                PlanarTrim::build(topo, a.face, a.normal),
                PlanarTrim::build(topo, b.face, b.normal),
            ) else {
                continue;
            };
            for (probe, bbox) in [(a.face, &a.bbox), (b.face, &b.bbox)] {
                let Some(points) = samples(probe, bbox) else {
                    continue;
                };
                // The pair filter compares normals and one offset each, which a
                // slightly tilted face through the same reference point passes
                // while sitting clear of the other face. `PlanarTrim::contains`
                // tests projected membership only, so a shared point must also
                // lie on both planes.
                let on_plane = |f: &PlanarFace, p: Point3| {
                    (f.normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - f.offset).abs() <= tol
                };
                if points.into_iter().any(|p| {
                    on_plane(a, p)
                        && on_plane(b, p)
                        && matches!(trim_a.contains(p), Ok(true))
                        && matches!(trim_b.contains(p), Ok(true))
                }) {
                    return Ok(Some((a.face, b.face)));
                }
            }
        }
    }
    Ok(None)
}

/// Count vertices, edges, faces, and inner wire loops of one face component.
///
/// Entities are deduplicated by id within the component, mirroring
/// [`explorer::solid_entity_counts`] scoped to the component's faces.
fn component_counts(
    topo: &Topology,
    component: &[remus_topology::face::FaceId],
) -> Result<(i64, i64, i64, i64), crate::OperationsError> {
    use std::collections::HashSet;

    let mut edge_ids: HashSet<usize> = HashSet::new();
    let mut vertex_ids: HashSet<usize> = HashSet::new();
    let mut inner_loops: i64 = 0;
    for &fid in component {
        let face = topo.face(fid)?;
        #[allow(clippy::cast_possible_wrap)]
        {
            inner_loops += face.inner_wires().len() as i64;
        }
        let wire_ids: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for wid in wire_ids {
            for oe in topo.wire(wid)?.edges() {
                let edge = topo.edge(oe.edge())?;
                edge_ids.insert(oe.edge().index());
                vertex_ids.insert(edge.start().index());
                vertex_ids.insert(edge.end().index());
            }
        }
    }
    #[allow(clippy::cast_possible_wrap)]
    Ok((
        vertex_ids.len() as i64,
        edge_ids.len() as i64,
        component.len() as i64,
        inner_loops,
    ))
}

/// A probe the strict-validation budget guard records per measured shell:
/// which shell was integrated, at what Gauss order, how many faces it holds,
/// and the signed volume that resulted.
#[derive(Debug, Clone, Copy)]
pub struct ShellOrientationProbe {
    /// Index of the shell in traversal order (0 is the outer shell).
    pub shell: usize,
    /// Gauss order the signed-volume integral ran at.
    pub order: usize,
    /// Faces integrated for this shell.
    pub faces: usize,
    /// Signed volume the integration returned.
    pub signed_volume: f64,
}

/// Strict-validation budget probes for one `validate_solid` call.
///
/// The probes name the measured inside-out integral — the floor the B28
/// roadmap row calls out on the hammer-holder body — without changing the
/// verdict: one entry per measured shell, each carrying that shell's face
/// count, Gauss order, and signed volume. They exist so the scaling guard can
/// assert the budget-relevant work (which shell ran, at what order, over how
/// many faces) and so the number stays comparable across runs.
#[derive(Debug, Clone)]
pub struct ValidateBudgetProbes {
    /// One entry per shell whose signed volume was integrated.
    pub shells: Vec<ShellOrientationProbe>,
}

impl ValidateBudgetProbes {
    /// Face count across every measured shell.
    #[must_use]
    pub fn measured_faces(&self) -> usize {
        self.shells.iter().map(|probe| probe.faces).sum()
    }
}

/// Report a shell that is turned the wrong way round.
///
/// A shell can be closed, 2-manifold and consistently wound and still face
/// inward; every check above passes on such a body, and so does
/// `measure::solid_volume`, which returns the magnitude of its integral and so
/// reads an inside-out solid at its correct positive volume. remus#59 built
/// exactly that from a segmented revolve and nothing in the kernel could say
/// so. The winding sign is what an STL facet normal is derived from, so the
/// body exported inside out.
///
/// Two statements, one per shell role:
///
/// * the OUTER shell must enclose a positive signed volume;
/// * every INNER shell is a cavity and must enclose a negative one — a cavity
///   wound outward adds its void to the body instead of removing it.
///
/// Both are silent when the answer cannot be established (a face that will not
/// integrate, a body with no measurable extent) rather than guessing.
///
fn shell_orientation_issues(
    topo: &Topology,
    solid: SolidId,
    check: OrientationCheck,
    cavity_components: &[&[FaceId]],
    observe: &mut impl FnMut(ShellOrientationProbe),
) -> Result<Vec<ValidationIssue>, crate::OperationsError> {
    let OrientationCheck::Order(order) = check else {
        return Ok(Vec::new());
    };
    #[cfg(test)]
    ORIENTATION_PROBES.with(|probes| {
        let (runs, faces) = probes.get();
        probes.set((runs + 1, faces));
    });
    let Some(floor) = crate::measure::negligible_volume(topo, solid) else {
        return Ok(Vec::new());
    };
    let solid_data = topo.solid(solid)?;
    let mut issues = Vec::new();

    let shells =
        std::iter::once(solid_data.outer_shell()).chain(solid_data.inner_shells().iter().copied());
    for (index, shell) in shells.enumerate() {
        let Some(signed) = crate::measure::shell_signed_volume(topo, shell, order) else {
            continue;
        };
        let faces = topo.shell(shell)?.faces().len();
        #[cfg(test)]
        ORIENTATION_PROBES.with(|probes| {
            let (runs, measured) = probes.get();
            probes.set((runs, measured + faces));
        });
        observe(ShellOrientationProbe {
            shell: index,
            order,
            faces,
            signed_volume: signed,
        });
        if index == 0 && signed < -floor {
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "the outer shell is inside out: it encloses a signed volume of {signed}, \
                     so every face points into the body"
                ),
            });
        } else if index > 0 && signed > floor {
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "cavity shell {} is wound outward: it encloses a signed volume of \
                     {signed}, so the void adds to the body instead of removing from it",
                    shell.index()
                ),
            });
        }
    }

    // Cavity components stored in the outer shell (see
    // `validate_solid_with_cavity_faces`) are read as cavity shells are: each
    // must face inward, and what remains of the outer shell outward. Summed
    // into the outer shell, an outward-wound cavity only adds to a positive
    // total, and the check above cannot see it.
    if !cavity_components.is_empty() {
        let mut cavity_faces = std::collections::HashSet::new();
        for (index, component) in cavity_components.iter().enumerate() {
            cavity_faces.extend(component.iter().map(|f| f.index()));
            let Some(signed) = crate::measure::faces_signed_volume(topo, component, order) else {
                continue;
            };
            if signed > floor {
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: format!(
                        "declared cavity component {index} is wound outward: it encloses a \
                         signed volume of {signed}, so the void adds to the body instead of \
                         removing from it"
                    ),
                });
            }
        }
        let rest: Vec<FaceId> = topo
            .shell(solid_data.outer_shell())?
            .faces()
            .iter()
            .copied()
            .filter(|f| !cavity_faces.contains(&f.index()))
            .collect();
        if let Some(signed) = crate::measure::faces_signed_volume(topo, &rest, order)
            && signed < -floor
        {
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "the outer shell less its declared cavity is inside out: it encloses a \
                     signed volume of {signed}, so every face points into the body"
                ),
            });
        }
    }

    Ok(issues)
}

#[cfg(test)]
std::thread_local! {
    /// Orientation checks run on this thread and the shell faces they
    /// integrated, so a caller's test can pin what it pays for the check.
    pub(crate) static ORIENTATION_PROBES: std::cell::Cell<(usize, usize)> =
        const { std::cell::Cell::new((0, 0)) };
}

/// Error count of the shell-orientation check alone, at the strict order.
///
/// Every issue that check reports is an error, so this is exactly what
/// [`validate_solid`] adds to the error count of the same validation run with
/// [`OrientationCheck::Skip`]; its only fallible steps are lookups that
/// validation has already made.
pub(crate) fn orientation_error_count(
    topo: &Topology,
    solid: SolidId,
) -> Result<usize, crate::OperationsError> {
    let check = ValidationOptions::default().orientation;
    Ok(shell_orientation_issues(topo, solid, check, &[], &mut discard_shell_probe)?.len())
}

/// Validate a solid, returning a report of all issues found.
///
/// Checks performed:
/// Returns `true` if every edge in the face is a straight line.
fn face_all_edges_straight(
    topo: &Topology,
    face: &remus_topology::face::Face,
) -> Result<bool, TopologyError> {
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wire_id)?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            if !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn same_oriented_circle(
    a: &remus_math::curves::Circle3D,
    b: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> bool {
    (a.center() - b.center()).length() <= tol.linear
        && tol.approx_eq(a.radius(), b.radius())
        && a.normal().dot(b.normal()) > 0.0
        && (1.0 - a.normal().dot(b.normal())) <= tol.angular.max(1e-12)
}

const MAX_AMBIGUOUS_CIRCLE_ARC_COMPARISONS: usize = 4_096;

fn ambiguous_circle_arc_warnings(
    topo: &Topology,
    face_id: remus_topology::face::FaceId,
    wire_id: remus_topology::wire::WireId,
    tol: Tolerance,
) -> Result<Vec<ValidationIssue>, crate::OperationsError> {
    // One diagnostic identifies the wire-level hazard. Bounding comparisons also
    // prevents a malformed wire with a huge endpoint bucket from making strict
    // validation quadratic when none of its circles match.
    let wire = topo.wire(wire_id)?;
    let mut by_endpoints = std::collections::HashMap::new();
    let mut comparisons = 0;
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            continue;
        };
        if edge.start() == edge.end() {
            continue;
        }
        let candidates = by_endpoints
            .entry((edge.start(), edge.end()))
            .or_insert_with(Vec::new);
        for &candidate_id in candidates.iter() {
            if comparisons == MAX_AMBIGUOUS_CIRCLE_ARC_COMPARISONS {
                return Ok(vec![ValidationIssue {
                    severity: Severity::Warning,
                    description: format!(
                        "wire {} on face {} has too many same-endpoint circle arcs to check \
                         individually",
                        wire_id.index(),
                        face_id.index()
                    ),
                }]);
            }
            comparisons += 1;
            if oriented.edge() == candidate_id {
                continue;
            }
            let candidate = topo.edge(candidate_id)?;
            let EdgeCurve::Circle(candidate_circle) = candidate.curve() else {
                continue;
            };
            if same_oriented_circle(candidate_circle, circle, tol) {
                return Ok(vec![ValidationIssue {
                    severity: Severity::Warning,
                    description: format!(
                        "wire {} on face {} has ambiguous complementary circle arcs {} and {} \
                         with the same stored vertex order",
                        wire_id.index(),
                        face_id.index(),
                        candidate_id.index(),
                        oriented.edge().index()
                    ),
                }]);
            }
        }
        candidates.push(oriented.edge());
    }
    Ok(Vec::new())
}

fn periodic_outer_rims_are_full_turns(
    topo: &Topology,
    face: &Face,
) -> Result<bool, crate::OperationsError> {
    if !matches!(
        face.surface(),
        FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
    ) {
        return Ok(true);
    }
    let wire = topo.wire(face.outer_wire())?;
    let mut uses = std::collections::HashMap::new();
    for oe in wire.edges() {
        *uses.entry(oe.edge()).or_insert(0_usize) += 1;
    }
    let doubled: std::collections::HashSet<_> = uses
        .iter()
        .filter_map(|(&edge, &count)| (count == 2).then_some(edge))
        .collect();
    if doubled.is_empty() {
        return Ok(true);
    }
    if uses.values().any(|&count| count > 2) {
        return Ok(false);
    }

    let mut curved = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for oe in wire.edges() {
        if doubled.contains(&oe.edge()) || !seen.insert(oe.edge()) {
            continue;
        }
        let edge = topo.edge(oe.edge())?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            curved.push((oe.edge().index(), edge.start(), edge.end()));
        }
    }
    if curved.is_empty() {
        return Ok(true);
    }

    let accepts = |project: &dyn Fn(remus_math::vec::Point3) -> f64| {
        Ok::<bool, crate::OperationsError>(
            crate::tessellate::rim_chain::collect_full_turn_rim_cycles_any(topo, &curved, project)?
                .is_some(),
        )
    };
    let project_u = |point| face.surface().project_point(point).map_or(0.0, |uv| uv.0);
    if accepts(&project_u)? {
        return Ok(true);
    }
    if matches!(face.surface(), FaceSurface::Torus(_)) {
        let project_v = |point| face.surface().project_point(point).map_or(0.0, |uv| uv.1);
        return accepts(&project_v);
    }
    Ok(false)
}

/// Enforce available whole-interval certificates for stored native NURBS
/// boundaries. Unproved curve/surface combinations retain their prior
/// validation behavior; a stored, admitted certificate must satisfy the
/// existing entity tolerance rather than silently being ignored.
fn native_pcurve_use_issues(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    tolerance: f64,
) -> Result<Vec<ValidationIssue>, crate::OperationsError> {
    use remus_topology::validation::{
        CurveUseValidationError, validate_same_parameter_strict, validate_same_range_strict,
    };
    let mut issues = Vec::new();
    for &face in faces {
        let data = topo.face(face)?;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for usage in topo.wire(wire)?.edges() {
                let edge = usage.edge();
                if !matches!(topo.edge(edge)?.curve(), EdgeCurve::NurbsCurve(_))
                    || topo
                        .pcurve_oriented(edge, face, usage.is_forward())
                        .is_none()
                {
                    continue;
                }
                match validate_same_parameter_strict(
                    topo,
                    edge,
                    face,
                    usage.is_forward(),
                    tolerance,
                    0,
                ) {
                    Ok(()) => {}
                    Err(CurveUseValidationError::SameParameterProofUnavailable { .. }) => continue,
                    Err(error) => {
                        issues.push(ValidationIssue {
                            severity: Severity::Error,
                            description: error.to_string(),
                        });
                        continue;
                    }
                }
                match validate_same_range_strict(topo, edge, face, usage.is_forward(), tolerance) {
                    Ok(()) | Err(CurveUseValidationError::SameRangeProofUnavailable { .. }) => {}
                    Err(error) => issues.push(ValidationIssue {
                        severity: Severity::Error,
                        description: error.to_string(),
                    }),
                }
            }
        }
    }
    Ok(issues)
}

/// 1. **Euler-Poincaré**: V - E + F = 2(1 - g) for genus-g closed solid
/// 2. **Manifold edges**: each edge shared by exactly 2 faces
/// 3. **Boundary edges**: no edge shared by only 1 face (open shell)
/// 4. **Degenerate faces**: each face has at least 3 vertices
/// 5. **Face normal consistency**: normals should be non-zero
/// 6. **Wire closure**: every wire forms a closed loop
/// 7. **Degenerate face area**: near-zero polygon area warning for planar faces
/// 8. **Zero-length edges**: edges with coincident start/end vertices
/// 9. **Empty wires**: wires with no edges
/// 10. **Shell connectivity**: multiple edge-connected components are valid
///     only when each is independently closed and Euler-consistent (tangent
///     or disjoint fuse results, cavity shells)
/// 11. **Redundant faces**: same face ID appearing twice in shell
/// 12. **Edge vertex consistency**: edge vertices belong to the solid
/// 13. **Native pcurve certificates**: available whole-interval NURBS use
///     certificates satisfy the existing parameter/range tolerance
/// 14. **Loop containment**: a planar face's inner loops lie inside its outer
///     loop and do not cross each other (certified; touching loops pass)
/// 15. **Cavity placement**: a cavity vertex proven outside the bounds of
///     the outer shell is an error. This check alone cannot prove containment.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub fn validate_solid(
    topo: &Topology,
    solid: SolidId,
) -> Result<ValidationReport, crate::OperationsError> {
    validate_solid_with_options(topo, solid, &ValidationOptions::default())
}

/// Strict validation that also reports the inside-out budget probes.
///
/// Same verdict as [`validate_solid`]: the probes are a read-out of the shell
/// signed-volume integrals the verdict already evaluates, recorded alongside
/// it. The result is identical by construction — no tolerance, sample count,
/// or threshold changes — so the B28 budget guard can pin the measured work
/// (shell, Gauss order, face count, signed volume) without re-running the
/// integral or loosening what the report accepts.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub fn validate_solid_with_budget_probes(
    topo: &Topology,
    solid: SolidId,
    options: &ValidationOptions,
) -> Result<(ValidationReport, ValidateBudgetProbes), crate::OperationsError> {
    let mut shells = Vec::new();
    let report =
        validate_solid_observed(topo, solid, options, &[], &mut |probe| shells.push(probe))?;
    Ok((report, ValidateBudgetProbes { shells }))
}

/// Validate a solid with configurable tolerance options.
///
/// Same checks as [`validate_solid`] but with tolerance scaling.
/// Use `ValidationOptions { tolerance_scale: 10.0, .. }` to relax
/// geometric checks for NURBS faces produced by fillet/shell operations.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
#[allow(clippy::too_many_lines)]
pub fn validate_solid_with_options(
    topo: &Topology,
    solid: SolidId,
    options: &ValidationOptions,
) -> Result<ValidationReport, crate::OperationsError> {
    validate_solid_observed(topo, solid, options, &[], &mut discard_shell_probe)
}

/// [`validate_solid`] for a solid that stores cavity faces in its outer shell.
///
/// `shell` keeps the closed hollow's cavity skin in the outer shell beside
/// the outside skin, so the two skins are separate edge-connected components
/// of one shell, and the check that vetoes one outer component nested inside
/// another (a boolean's tool fragment left floating in the stock) reports the
/// correct hollow as a disconnected shell. Each face in `cavity_faces` is read
/// as if it were stored in an inner shell. A component made wholly of such
/// faces is exempt from that veto and from the internal-wall check, as a
/// cavity shell's components are, and its signed volume must be inward on its
/// own, as a cavity shell's must (summed into the outer shell, an outward
/// cavity would only add to a positive total); the rest of the outer shell
/// must be outward. Declaring part of a component exempts nothing. Every
/// other check runs unchanged on every face, the declared ones included:
/// each component closed and Euler-consistent, loop containment and nesting
/// parity, edge and wire checks.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub(crate) fn validate_solid_with_cavity_faces(
    topo: &Topology,
    solid: SolidId,
    cavity_faces: &[FaceId],
) -> Result<ValidationReport, crate::OperationsError> {
    validate_solid_observed(
        topo,
        solid,
        &ValidationOptions::default(),
        cavity_faces,
        &mut discard_shell_probe,
    )
}

// Both non-recording entry points share the same observer type, so the
// validator is compiled once for them even when the cavity list differs.
fn discard_shell_probe(_: ShellOrientationProbe) {}

#[allow(clippy::too_many_lines)]
fn validate_solid_observed(
    topo: &Topology,
    solid: SolidId,
    options: &ValidationOptions,
    cavity_faces: &[FaceId],
    observe: &mut impl FnMut(ShellOrientationProbe),
) -> Result<ValidationReport, crate::OperationsError> {
    let mut issues = Vec::new();
    let tol = Tolerance::new();
    // Clamp to [0.1, 1000]: below 0.1 risks false positives on exact
    // geometry, above 1000 makes the check meaningless.
    let scale = options.tolerance_scale.clamp(0.1, 1000.0);

    let (f, e, v) = explorer::solid_entity_counts(topo, solid)?;

    // Euler-Poincaré formula for a cell complex with inner loops:
    //   V - E + F = 2(1 - g) + L
    // where g is the genus and L is the total number of inner wire loops
    // across all faces. For a genus-0 solid with no holes: V-E+F = 2.
    // With L inner wires: V-E+F = 2 + L.
    let mut total_inner_loops: i64 = 0;
    let faces = explorer::solid_faces(topo, solid)?;
    for fid in &faces {
        let face = topo.face(*fid)?;
        #[allow(clippy::cast_possible_wrap)]
        {
            total_inner_loops += face.inner_wires().len() as i64;
        }
    }

    let edge_map = explorer::edge_to_face_map(topo, solid)?;

    // Edge-connected face components. A fuse of solids that touch only on a
    // measure-zero set (tangent line/point) or not at all legitimately keeps
    // each operand as its own closed component, and a hollow solid's cavity
    // shell is a separate component by construction — so both the Euler and
    // connectivity checks below evaluate PER COMPONENT: the solid is valid
    // when every component independently forms a closed Euler-consistent
    // shell, and invalid when any component is itself defective.
    let components = face_connectivity_components(&faces, &edge_map);

    #[allow(clippy::cast_possible_wrap)]
    let euler = (v as i64) - (e as i64) + (f as i64);
    // Adjusted Euler: subtract inner loops to get the standard characteristic.
    let adjusted_euler = euler - total_inner_loops;
    let genus_times_2 = 2 - adjusted_euler;
    let mut components_euler_ok = true;
    let mut component_genus_2: Vec<i64> = Vec::new();
    if components.len() <= 1 {
        if genus_times_2 < 0 || genus_times_2 % 2 != 0 {
            components_euler_ok = false;
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "Euler characteristic V-E+F = {euler} is invalid \
                     (expected V-E+F = 2+L with L={total_inner_loops} inner loops, \
                     got V={v}, E={e}, F={f})"
                ),
            });
        }
    } else {
        for (ci, comp) in components.iter().enumerate() {
            let (cv, ce, cf, cl) = component_counts(topo, comp)?;
            let comp_euler = cv - ce + cf;
            let comp_genus_2 = 2 - (comp_euler - cl);
            component_genus_2.push(comp_genus_2);
            if comp_genus_2 < 0 || comp_genus_2 % 2 != 0 {
                components_euler_ok = false;
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: format!(
                        "Euler characteristic V-E+F = {comp_euler} is invalid for shell \
                         component {ci} (expected V-E+F = 2+L with L={cl} inner loops, \
                         got V={cv}, E={ce}, F={cf})"
                    ),
                });
            }
        }
    }
    let mut boundary_edges = 0;
    let mut non_manifold_edges = 0;

    for (&edge_idx, faces) in &edge_map {
        match faces.len() {
            0 => {
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: format!("edge {edge_idx} is not referenced by any face"),
                });
            }
            1 => {
                boundary_edges += 1;
            }
            2 => {} // correct
            n => {
                non_manifold_edges += 1;
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: format!(
                        "edge {edge_idx} is shared by {n} faces (non-manifold, expected 2)"
                    ),
                });
            }
        }
    }

    if boundary_edges > 0 {
        issues.push(ValidationIssue {
            severity: Severity::Error,
            description: format!("{boundary_edges} boundary edge(s) found (shell is not closed)"),
        });
    }

    if non_manifold_edges > 0 {
        issues.push(ValidationIssue {
            severity: Severity::Error,
            description: format!("{non_manifold_edges} non-manifold edge(s) found"),
        });
    }

    // Components made wholly of declared cavity faces. `components` comes in
    // hash order, so each is put in face-index order, and the list by its
    // first face: the signed volume is summed in that order, and a sum within
    // a rounding of the floor must not change its verdict from run to run.
    let cavity_components: Vec<Vec<FaceId>> = if cavity_faces.is_empty() {
        Vec::new()
    } else {
        let declared: std::collections::HashSet<usize> =
            cavity_faces.iter().map(|f| f.index()).collect();
        let mut wholly: Vec<Vec<FaceId>> = components
            .iter()
            .filter(|c| c.iter().all(|f| declared.contains(&f.index())))
            .map(|c| {
                let mut c = c.clone();
                c.compact_sort_unstable_by_key(|f| f.index());
                c
            })
            .collect();
        wholly.compact_sort_unstable_by_key(|c| c.first().map(|f| f.index()));
        wholly
    };
    let cavity_slices: Vec<&[FaceId]> = cavity_components.iter().map(Vec::as_slice).collect();
    issues.extend(shell_orientation_issues(
        topo,
        solid,
        options.orientation,
        &cavity_slices,
        observe,
    )?);

    let faces = explorer::solid_faces(topo, solid)?;
    let scaled_tol = Tolerance {
        linear: tol.linear * scale,
        angular: tol.angular * scale,
        relative: tol.relative * scale,
    };
    check_planar_faces(topo, &faces, scaled_tol, Severity::Error, &mut issues)?;

    for fid in &faces {
        let face = topo.face(*fid)?;
        if !periodic_outer_rims_are_full_turns(topo, face)? {
            issues.push(ValidationIssue {
                severity: Severity::Warning,
                description: format!(
                    "periodic face {} has a doubled seam edge but its remaining curved boundary \
                     does not form closed or full-turn rim cycles",
                    fid.index()
                ),
            });
        }
        let wire_ids: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();

        for wire_id in wire_ids {
            let wire = topo.wire(wire_id)?;
            if let Err(_e) = remus_topology::validation::validate_wire_closed(wire, topo) {
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: format!(
                        "wire {} on face {} is not closed",
                        wire_id.index(),
                        fid.index()
                    ),
                });
            }
            issues.extend(ambiguous_circle_arc_warnings(
                topo, *fid, wire_id, scaled_tol,
            )?);
        }
    }

    let all_edges = check_face_areas_and_edges(
        topo,
        solid,
        &faces,
        tol,
        scaled_tol,
        Severity::Error,
        &mut issues,
    )?;

    // Loop containment: a planar face whose outer loop crosses an inner loop
    // (a blend contact line run past a boss's foot) or whose inner loops cross
    // passes every count above and still meshes open. Certified and
    // tolerance-aware: touching or tangent loops are not reported.
    for fid in &faces {
        for issue in
            remus_check::validate::check_face_loop_containment(topo, *fid, scaled_tol.linear)
                .map_err(|e| crate::OperationsError::InvalidInput {
                    reason: e.to_string(),
                })?
        {
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: issue.description,
            });
        }
    }

    // Shell connectivity. Multiple edge-connected components are valid ONLY
    // when every component independently forms a closed Euler-consistent
    // shell (tangent/disjoint fuse keeps each operand whole; a cavity shell
    // shares no edges with the outer shell by construction) AND no two
    // OUTER-shell components materially overlap in space. The overlap veto is
    // what separates a legitimate tangent/disjoint union (components touch on
    // at most a measure-zero set, so their AABB intersection is a
    // zero-thickness slab) from a broken boolean that left tool fragments
    // closed but floating INSIDE the stock (the equal-radius cross-drill:
    // bore lobes sit wholly within the shaft, and blessing them silences the
    // downstream heal that used to repair the body). Cavity (inner-shell)
    // components are exempt — containment is their job. A disconnection
    // paired with ANY closure or per-component-Euler defect is still the
    // classic assembly failure and is reported as before. The historical
    // genus>0 skip is preserved via `components_euler_ok`, which
    // per-component Euler evaluation already accepts for higher-genus
    // components.
    if components.len() > 1 {
        let overlapping = outer_components_materially_overlap(
            topo,
            solid,
            &components,
            &component_genus_2,
            cavity_faces,
        )?;
        if !(components_euler_ok && boundary_edges == 0 && !overlapping) {
            let unreachable = faces.len() - components.first().map_or(0, Vec::len);
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "shell is disconnected: {unreachable} face(s) not reachable from first face"
                ),
            });
        } else if let Some((fa, fb)) =
            outer_components_internal_wall(topo, solid, &components, cavity_faces)?
        {
            // Components that meet face to face are not a tangent union: the
            // shell carries a zero-thickness internal wall (#1738).
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "faces {} and {} are coincident and oppositely oriented across \
                     shell components (internal wall)",
                    fa.index(),
                    fb.index()
                ),
            });
        }
    }

    check_face_and_vertex_references(topo, solid, &faces, &all_edges, &mut issues)?;

    // Cavity placement: a cavity shell must lie in the region the outer shell
    // encloses. One proven to reach outside it (a `BREP_WITH_VOIDS` void beside
    // its box) passes every check above, each shell being sound alone.
    for outside in cavity_placement::cavities_outside(topo, solid, scaled_tol.linear)? {
        let p = outside.point;
        issues.push(ValidationIssue {
            severity: Severity::Error,
            description: format!(
                "cavity shell {} lies outside the outer shell: its point ({}, {}, {}) is {} \
                 outside the outer shell's certain bounding box (margin {})",
                outside.shell.index(),
                p.x(),
                p.y(),
                p.z(),
                outside.gap,
                outside.margin
            ),
        });
    }

    // Orientation consistency: adjacent faces must traverse a shared edge in
    // opposite effective senses (is_forward XOR is_reversed). Edge-use
    // counting alone cannot see this — the mixed-socket bin's body operand
    // passed every count while 20 shared edges carried same-sense uses,
    // which surfaced two subsystems later as winding-inverted mesh triangles.
    // Delegates to the check-crate shell validator per shell.
    if options.check_orientation {
        let solid_data = topo.solid(solid)?;
        let shells = std::iter::once(solid_data.outer_shell())
            .chain(solid_data.inner_shells().iter().copied())
            .collect::<Vec<_>>();
        for shell_id in shells {
            for issue in remus_check::validate::shell::check_shell_orientation(topo, shell_id)
                .map_err(|e| crate::OperationsError::InvalidInput {
                    reason: e.to_string(),
                })?
            {
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: issue.description,
                });
            }
        }
        for &face_id in &faces {
            for issue in remus_check::validate::check_face_inner_wire_orientation(topo, face_id)
                .map_err(|e| crate::OperationsError::InvalidInput {
                    reason: e.to_string(),
                })?
            {
                // Preserve the check's severity: the planar variant is an
                // Error (its emitter side normalizes winding), the periodic
                // variant is a Warning until curved-face emission catches up.
                let severity = match issue.severity {
                    remus_check::validate::checks::Severity::Error => Severity::Error,
                    _ => Severity::Warning,
                };
                issues.push(ValidationIssue {
                    severity,
                    description: issue.description,
                });
            }
        }
    }

    issues.extend(native_pcurve_use_issues(topo, &faces, tol.linear)?);
    Ok(ValidationReport { issues })
}

/// Validate a solid with relaxed checks suitable for assembled geometry.
///
/// Operations like boolean, fillet, and shell produce solids where faces
/// may not share edges (each face has its own wire/edge topology). These
/// shapes are geometrically correct (volumes, tessellation, I/O all work)
/// but fail strict manifold checks.
///
/// Relaxed mode checks:
/// - Wire closure (every wire forms a closed loop)
/// - Degenerate faces (planar faces with < 3 vertices)
/// - Empty wires
/// - Zero-length edges
/// - Redundant faces
/// - Edge vertex consistency
///
/// Skipped in relaxed mode:
/// - Euler-Poincaré characteristic (assembled shells may have multiple components)
/// - Boundary edges (faces from different operations may not share edges)
/// - Non-manifold edges (edge duplication is expected in assembled geometry)
/// - Shell connectivity (multiple disconnected face groups are valid)
/// - Shell orientation (a shell that is not closed encloses no signed volume to
///   take the sign of, so [`ValidationOptions::orientation`] is not read here)
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub fn validate_solid_relaxed(
    topo: &Topology,
    solid: SolidId,
) -> Result<ValidationReport, crate::OperationsError> {
    validate_solid_relaxed_with_options(topo, solid, &ValidationOptions::default())
}

/// Validate a solid with relaxed checks and configurable tolerance options.
///
/// Combines the relaxed check set of [`validate_solid_relaxed`] with the
/// tolerance scaling of [`validate_solid_with_options`].
///
/// # Errors
///
/// Returns an error if topology lookups fail.
#[allow(clippy::too_many_lines)]
pub fn validate_solid_relaxed_with_options(
    topo: &Topology,
    solid: SolidId,
    options: &ValidationOptions,
) -> Result<ValidationReport, crate::OperationsError> {
    let mut issues = Vec::new();
    let tol = Tolerance::new();
    // Clamp to [0.1, 1000]: below 0.1 risks false positives on exact
    // geometry, above 1000 makes the check meaningless.
    let scale = options.tolerance_scale.clamp(0.1, 1000.0);

    let faces = explorer::solid_faces(topo, solid)?;
    let scaled_tol = Tolerance {
        linear: tol.linear * scale,
        angular: tol.angular * scale,
        relative: tol.relative * scale,
    };
    check_planar_faces(topo, &faces, scaled_tol, Severity::Warning, &mut issues)?;

    // Wire closure — demoted to Warning for relaxed validation.
    // Boolean assembly can produce faces with technically-open wires
    // when edge dedup or vertex merging creates tiny gaps. These are
    // usually below the linear tolerance and don't affect downstream use.
    for fid in &faces {
        let face = topo.face(*fid)?;
        let wire_ids: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();

        for wire_id in wire_ids {
            let wire = topo.wire(wire_id)?;
            if let Err(_e) = remus_topology::validation::validate_wire_closed(wire, topo) {
                // Demoted to Warning: boolean operations can produce
                // micro-gaps in wires from edge splitting that don't affect
                // downstream tessellation or volume. Strict checking would
                // reject ~25% of currently valid boolean results.
                issues.push(ValidationIssue {
                    severity: Severity::Warning,
                    description: format!(
                        "wire {} on face {} is not closed",
                        wire_id.index(),
                        fid.index()
                    ),
                });
            }
        }
    }

    let all_edges = check_face_areas_and_edges(
        topo,
        solid,
        &faces,
        tol,
        scaled_tol,
        Severity::Warning,
        &mut issues,
    )?;

    check_face_and_vertex_references(topo, solid, &faces, &all_edges, &mut issues)?;

    Ok(ValidationReport { issues })
}

// Both validation modes run these passes in the same order. Keep wire
// closure and the strict shell checks at the call sites between passes.
fn check_planar_faces(
    topo: &Topology,
    faces: &[FaceId],
    scaled_tol: Tolerance,
    vertex_severity: Severity,
    issues: &mut Vec<ValidationIssue>,
) -> Result<(), TopologyError> {
    // Only faces on a planar surface bounded entirely by straight edges
    // require ≥3 unique vertices. Faces with curved edges (Circle,
    // Ellipse, NURBS) or non-planar surfaces (Cylinder, Sphere, Torus,
    // etc.) can validly have fewer vertices because the surface/edge
    // geometry defines the boundary shape.
    for fid in faces {
        let face_data = topo.face(*fid)?;
        let is_planar = matches!(
            face_data.surface(),
            remus_topology::face::FaceSurface::Plane { .. }
        );

        if is_planar && face_all_edges_straight(topo, face_data)? {
            let face_verts = explorer::face_vertices(topo, *fid)?;
            if face_verts.len() < 3 {
                issues.push(ValidationIssue {
                    severity: vertex_severity,
                    description: format!(
                        "face {} has only {} vertices (need at least 3)",
                        fid.index(),
                        face_verts.len()
                    ),
                });
            }
        }
    }

    for fid in faces {
        let face = topo.face(*fid)?;
        if let remus_topology::face::FaceSurface::Plane { normal, .. } = face.surface() {
            let len = normal.length();
            if !scaled_tol.approx_eq(len, 1.0) {
                issues.push(ValidationIssue {
                    severity: Severity::Warning,
                    description: format!(
                        "face {} has non-unit normal (length = {len})",
                        fid.index()
                    ),
                });
            }
        }
    }

    Ok(())
}

fn check_face_areas_and_edges(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    tol: Tolerance,
    scaled_tol: Tolerance,
    length_severity: Severity,
    issues: &mut Vec<ValidationIssue>,
) -> Result<Vec<remus_topology::EdgeId>, TopologyError> {
    // Only meaningful for faces bounded entirely by straight edges.
    // The polygon area formula uses vertex positions, which is
    // meaningless when edges are curved (e.g. a cylinder cap has
    // 1 vertex → zero polygon area despite being a valid disc).
    let area_tol_sq = scaled_tol.linear * scaled_tol.linear;
    for fid in faces {
        let face = topo.face(*fid)?;

        // Skip non-planar faces and faces with curved edges — the polygon
        // area formula is only meaningful for planar faces with straight edges.
        if !matches!(
            face.surface(),
            remus_topology::face::FaceSurface::Plane { .. }
        ) {
            continue;
        }
        if !face_all_edges_straight(topo, face)? {
            continue;
        }

        let wire = topo.wire(face.outer_wire())?;

        let mut positions = Vec::new();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let vid = oe.oriented_start(edge);
            positions.push(topo.vertex(vid)?.point());
        }

        if positions.len() >= 3 {
            let area = polygon_area_3d(&positions);
            if area < area_tol_sq {
                issues.push(ValidationIssue {
                    severity: Severity::Warning,
                    description: format!(
                        "face {} has near-zero area ({area:.2e} < {area_tol_sq:.2e})",
                        fid.index()
                    ),
                });
            }
        }
    }

    // Skip intentionally closed edges (like circles) when checking for
    // coincident start/end vertices.
    let all_edges = explorer::solid_edges(topo, solid)?;
    for eid in &all_edges {
        let edge = topo.edge(*eid)?;
        if !edge.is_closed() {
            let p_start = topo.vertex(edge.start())?.point();
            let p_end = topo.vertex(edge.end())?.point();
            let dx = p_start.x() - p_end.x();
            let dy = p_start.y() - p_end.y();
            let dz = p_start.z() - p_end.z();
            let dist = (dx * dx + dy * dy + dz * dz).sqrt();
            // Honour a tolerance the edge declares for itself (the way the
            // classifier and pave filler do): an edge minted from sampled or
            // marched curves legitimately carries a tolerance above the
            // global floor, and a gap inside that declared band is honest
            // noise, not degeneracy. The vertex-inherited fallback is not
            // consulted: coincident endpoints on default-tolerance vertices
            // must keep flagging.
            let covered = edge.tolerance().is_some_and(|t| dist <= t);
            if dist < tol.linear && !covered {
                issues.push(ValidationIssue {
                    severity: length_severity,
                    description: format!(
                        "edge {} has near-zero length ({dist:.2e} < {:.2e})",
                        eid.index(),
                        tol.linear
                    ),
                });
            }
        }
    }

    for fid in faces {
        let face = topo.face(*fid)?;
        let wire_ids: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();

        for wire_id in wire_ids {
            let wire = topo.wire(wire_id)?;
            if wire.edges().is_empty() {
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: format!(
                        "wire {} on face {} has no edges",
                        wire_id.index(),
                        fid.index()
                    ),
                });
            }
        }
    }

    Ok(all_edges)
}

fn check_face_and_vertex_references(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    all_edges: &[remus_topology::EdgeId],
    issues: &mut Vec<ValidationIssue>,
) -> Result<(), TopologyError> {
    {
        let mut face_counts = std::collections::HashMap::new();
        for fid in faces {
            *face_counts.entry(fid.index()).or_insert(0usize) += 1;
        }
        for (&idx, &count) in &face_counts {
            if count > 1 {
                issues.push(ValidationIssue {
                    severity: Severity::Error,
                    description: format!("face {idx} appears {count} times in shell (redundant)"),
                });
            }
        }
    }

    let vertex_set: std::collections::HashSet<usize> = {
        let verts = explorer::solid_vertices(topo, solid)?;
        verts.iter().map(|v| v.index()).collect()
    };
    for eid in all_edges {
        let edge = topo.edge(*eid)?;
        if !vertex_set.contains(&edge.start().index()) {
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "edge {} start vertex {} not found in solid",
                    eid.index(),
                    edge.start().index()
                ),
            });
        }
        if !vertex_set.contains(&edge.end().index()) {
            issues.push(ValidationIssue {
                severity: Severity::Error,
                description: format!(
                    "edge {} end vertex {} not found in solid",
                    eid.index(),
                    edge.end().index()
                ),
            });
        }
    }

    Ok(())
}

/// Compute the area of a 3D polygon using the cross-product method.
///
/// For a planar polygon with vertices `p0, p1, ..., pN`, the area is
/// half the magnitude of the sum of cross products `(p[i] - p[0]) × (p[i+1] - p[0])`.
fn polygon_area_3d(positions: &[remus_math::vec::Point3]) -> f64 {
    use remus_math::vec::Vec3;

    if positions.len() < 3 {
        return 0.0;
    }

    let p0 = positions[0];
    let mut sum = Vec3::new(0.0, 0.0, 0.0);

    for i in 1..positions.len() - 1 {
        let a = positions[i] - p0;
        let b = positions[i + 1] - p0;
        sum += a.cross(b);
    }

    sum.length() * 0.5
}

/// Strict margin used by the disjoint-component shortcut's AABB containment
/// pre-filter, in mm.
pub(crate) const COMPONENT_OVERLAP_MARGIN_MM: f64 = 1e-7;

/// Does the closed surface made of `faces` enclose `p`?
///
/// Ray-parity against the component's own tessellation. Read-only by design:
/// building a temporary solid per component would add entities to an arena that
/// never reclaims, which is the growth cliff fixed in #1237.
///
/// `watertight_ray_triangle_intersect` reports exactly one hit on a shared edge,
/// so parity is meaningful across face boundaries. The direction is deliberately
/// irrational so the ray does not graze a face boundary or lie in a face plane —
/// the degeneracy that makes axis-aligned probes unreliable on the feature-plane
/// intersections these pieces are full of. Returns `None` when the component
/// cannot be tessellated, so callers can fall back rather than guess.
pub(crate) fn component_encloses_point(
    topo: &Topology,
    faces: &[FaceId],
    p: Point3,
    deflection: f64,
) -> Option<bool> {
    component_encloses_any_point(topo, faces, &[p], deflection)
}

/// Does the closed surface made of `faces` enclose any of `points`?
///
/// Tessellates the component only once, which keeps multi-probe validation from
/// repeating the expensive face tessellation for every boundary vertex.
pub(crate) fn component_encloses_any_point(
    topo: &Topology,
    faces: &[FaceId],
    points: &[Point3],
    deflection: f64,
) -> Option<bool> {
    // A sqrt-prime direction: irrational in every component, so the ray cannot
    // lie in a face plane or run along an edge — the same generic-direction
    // escape the ray-cast classifier uses for degenerate probes.
    let dir = Vec3::new(2.0_f64.sqrt(), 3.0_f64.sqrt(), 5.0_f64.sqrt())
        .normalize()
        .ok()?;
    let mut crossings = vec![0usize; points.len()];
    let mut any_triangle = false;
    let body = crate::tessellate::BodyShells::of_faces(faces);
    for &fid in faces {
        let mesh =
            crate::tessellate::tessellate_within_trim(topo, Some(&body), fid, deflection).ok()?;
        let pos = &mesh.positions;
        for tri in mesh.indices.chunks_exact(3) {
            let (a, b, c) = (
                pos[tri[0] as usize],
                pos[tri[1] as usize],
                pos[tri[2] as usize],
            );
            any_triangle = true;
            for (&point, count) in points.iter().zip(&mut crossings) {
                if let Some(hit) =
                    remus_math::ray_triangle::watertight_ray_triangle_intersect(point, dir, a, b, c)
                    && hit.t > 1e-9
                {
                    *count += 1;
                }
            }
        }
    }
    any_triangle.then_some(crossings.into_iter().any(|count| count % 2 == 1))
}

/// [`component_encloses_any_point`] for the overlap veto's partial branch,
/// reading only the points inside the component's mesh box.
///
/// A point outside the box of a closed mesh has even ray parity, so leaving it
/// out cannot hide material the mesh encloses: it only drops the odd counts a
/// ray picks up through a crack between two faces' independently sampled
/// meshes of a shared curved edge, which made a lidded box's cap (its rim
/// 0.03 clear of the wall's cap) read as inside the wall's component. The box
/// is the triangles' own, grown by the chord error `deflection` and
/// [`COMPONENT_OVERLAP_MARGIN_MM`], so a point on the surface past a chord is
/// still read. The points inside it are read exactly as
/// [`component_encloses_any_point`] reads them; `None` when a face cannot be
/// meshed or the component has no triangle, `Some(false)` when no point lies
/// in the box.
fn component_encloses_any_point_in_mesh_box(
    topo: &Topology,
    faces: &[FaceId],
    points: &[Point3],
    deflection: f64,
) -> Option<bool> {
    let dir = Vec3::new(2.0_f64.sqrt(), 3.0_f64.sqrt(), 5.0_f64.sqrt())
        .normalize()
        .ok()?;
    let mut triangles = Vec::new();
    let body = crate::tessellate::BodyShells::of_faces(faces);
    for &fid in faces {
        let mesh =
            crate::tessellate::tessellate_within_trim(topo, Some(&body), fid, deflection).ok()?;
        let pos = &mesh.positions;
        for tri in mesh.indices.chunks_exact(3) {
            triangles.push([
                pos[tri[0] as usize],
                pos[tri[1] as usize],
                pos[tri[2] as usize],
            ]);
        }
    }
    let extent = triangles
        .iter()
        .map(|t| remus_math::aabb::Aabb3::from_points(*t))
        .reduce(remus_math::aabb::Aabb3::union)?
        .expanded(deflection + COMPONENT_OVERLAP_MARGIN_MM);
    let inside: Vec<Point3> = points
        .iter()
        .copied()
        .filter(|&p| extent.contains_point(p))
        .collect();
    let mut crossings = vec![0usize; inside.len()];
    for [a, b, c] in &triangles {
        for (&point, count) in inside.iter().zip(&mut crossings) {
            if let Some(hit) =
                remus_math::ray_triangle::watertight_ray_triangle_intersect(point, dir, *a, *b, *c)
                && hit.t > 1e-9
            {
                *count += 1;
            }
        }
    }
    Some(crossings.into_iter().any(|count| count % 2 == 1))
}

/// The arena indices of every vertex on `faces`' wires, sorted and unique.
fn component_vertex_indices(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<Vec<usize>, crate::OperationsError> {
    let mut indices = Vec::new();
    for &fid in faces {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                let edge = topo.edge(oe.edge())?;
                indices.push(edge.start().index());
                indices.push(edge.end().index());
            }
        }
    }
    indices.compact_sort_unstable();
    indices.dedup();
    Ok(indices)
}

/// Any vertex position on `faces`, for use as a probe point.
pub(crate) fn any_vertex_of(topo: &Topology, faces: &[FaceId]) -> Option<Point3> {
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        let wire = topo.wire(face.outer_wire()).ok()?;
        if let Some(oe) = wire.edges().first()
            && let Ok(edge) = topo.edge(oe.edge())
            && let Ok(v) = topo.vertex(edge.start())
        {
            return Some(v.point());
        }
    }
    None
}

mod betti_pair;
mod cavity_placement;
pub(crate) mod island;

#[cfg(test)]
mod tests;
