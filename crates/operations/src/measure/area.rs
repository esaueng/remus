// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Face and solid surface area computation.

use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;
use remus_topology::{BodyClass, BodyId};

use crate::tessellate::{self, BodyShells};

use super::helpers::{collect_solid_face_ids, collect_wire_positions};

/// Compute the area of a single face.
///
/// Line-only planar faces use exact Newell integration. Planar faces whose
/// boundaries contain circles, ellipses, parabolas, hyperbolas, or NURBS arcs
/// recognized as one of those forms use the exact Green-theorem boundary
/// integrator, including inner wires. Other planar boundaries retain the
/// established 256-sample polygon path. Cylinder, cone, sphere and torus
/// faces reduce their area to exact boundary integrals of their edges
/// (`remus_check::properties::face_integrator::analytic_face_area`), with
/// the order-8 Gauss quadrature of the trimmed domain as the fallback for
/// boundaries the reduction does not qualify. Complete pole-to-pole NURBS
/// patches also use surface quadrature, and so do trims of their carriers
/// without holes (the pieces a cut leaves of a lemon or an apple), unless
/// the integrator declines the trim. Native builds additionally integrate
/// complete rational ring tori and hemisphere caps after affine transforms.
/// Other trimmed NURBS faces are integrated along their own boundary
/// (`remus_check::properties::face_integrator::nurbs_face_area_on_boundary`).
/// Where that is declined, and on whole patches, the triangle areas
/// of the face's trimmed tessellation are summed: the region bounded by the
/// outer wire minus the inner wires, never the whole carrier patch.
///
/// A ball face with one loop may be either side of it. The loop's direction
/// tells which once the faces beside it, or the shell that holds it, tell which
/// way they wind. Where nothing does, as for a face by itself, a loop round the
/// ball's axis is read by its direction and any other as bounding the lesser
/// side; and one with the lesser side on its left is read as that side without
/// asking, which is right wherever the shell winds as the kernel's own do.
/// [`solid_surface_area`] asks the solid's own shells.
///
/// The result is deflection-independent on every path except the NURBS-face
/// tessellation and the sampled planar fallback; both are documented at the
/// functions that own them. The tessellation is an inscribed mesh, so it
/// converges to the exact trimmed area as `deflection` shrinks.
///
/// The two quadrature paths go through the thread's face-integral cache
/// (`remus_check::properties::face_cache`, off unless an application enables
/// it), which returns a previous reading of the same face content bit for
/// bit.
/// The NURBS tessellation path can likewise reuse its scalar area through the
/// opt-in [`super::enable_thread_nurbs_area_memo`], keyed by the face's exact
/// support surface, boundary content and request policy. Neither memo
/// substitutes a display mesh or changes the measurement's numerical path.
///
/// # Errors
///
/// Returns an error if the face is missing or tessellation fails.
pub fn face_area(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    // Resolve before any identity hit, so retired or invalid handles retain
    // their original refusal even when a previous reading is present.
    topo.face(face_id)?;
    let area = face_area_by_its_loops(topo, face_id, deflection)?;
    on_its_side(topo, face_id, area, None)
}

/// [`face_area`] from the face alone.
/// A kept reading is good wherever the same face turns up again.
fn face_area_by_its_loops(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    super::reuse::face_area(topo, face_id, deflection, || {
        face_area_uncached(topo, face_id, deflection)
    })
}

/// The areas of all `faces` of one body, whose faces lie left of their loops as
/// `untold` says where neither their own lump nor another tells otherwise.
fn body_face_areas(
    topo: &Topology,
    faces: &[FaceId],
    body: &BodyShells,
    untold: Option<bool>,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let mut total = 0.0;
    for &face in faces {
        let area = face_area_by_its_loops(topo, face, deflection)?;
        total += on_its_side(topo, face, area, Some((body, untold)))?;
    }
    Ok(total)
}

/// `area`, or the area of the side of a ball face's only loop the face lies on,
/// where the faces about it tell. Any other face has one side of finite area.
fn on_its_side(
    topo: &Topology,
    face_id: FaceId,
    area: f64,
    body: Option<(&BodyShells, Option<bool>)>,
) -> Result<f64, crate::OperationsError> {
    use remus_check::{classify::lone_face_told_left, properties::face_integrator};

    let FaceSurface::Sphere(ball) = topo.face(face_id)?.surface() else {
        return Ok(area);
    };
    let half = std::f64::consts::TAU * ball.radius() * ball.radius();
    let Some(on_the_left) = face_integrator::ball_area_left_of_loop(topo, face_id)? else {
        return Ok(area);
    };
    let left = match body {
        Some((body, untold)) => match (body.told_left(topo, face_id)?, untold) {
            // What another lump says is reason enough not to take it as said.
            (None, Some(left)) if body.winds_left(topo, face_id)? == left => Some(left),
            (told, _) => told,
        },
        // `area` is the lesser side already.
        None if on_the_left < half * (1.0 + 1e-12) => None,
        None => lone_face_told_left(topo, face_id)?,
    };
    Ok(match left {
        Some(true) => on_the_left,
        Some(false) => 2.0f64.mul_add(half, -on_the_left),
        None => area,
    })
}

fn face_area_uncached(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let face = topo.face(face_id)?;
    match face.surface() {
        FaceSurface::Plane { .. } => match planar_boundary(topo, face_id)? {
            // `integrate_face` is the fixed rule about the origin.
            PlanarBoundary::Exact => {
                match remus_check::properties::face_cache::integrate_face_fixed_about_memoized(
                    topo,
                    face_id,
                    5,
                    Point3::new(0.0, 0.0, 0.0),
                ) {
                    Ok(contribution) => Ok(contribution.area.abs()),
                    // Inner loops whose nesting cannot be certified: measure
                    // the face on its mesh rather than guess their signs.
                    Err(remus_check::CheckError::UndecidedLoopNesting(_)) => {
                        planar_face_mesh_area(topo, face_id, deflection)
                    }
                    Err(error) => Err(error.into()),
                }
            }
            PlanarBoundary::Adaptive => {
                match remus_check::properties::face_integrator::planar_face_exact_area(
                    topo, face_id,
                )? {
                    Some(area) => Ok(area.abs()),
                    None => planar_face_area(topo, face_id, deflection),
                }
            }
            PlanarBoundary::Lines => planar_face_area(topo, face_id, deflection),
        },
        // Analytic curved faces reduce their area to exact boundary
        // integrals (Green's theorem), falling back to Gauss quadrature of
        // the exact surface over the trimmed domain; either way the area is
        // deflection-independent. `deflection` is accepted for API
        // compatibility and ignored on this path.
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => Ok(
            remus_check::properties::face_cache::analytic_face_area_memoized(topo, face_id, 8)?
                .abs(),
        ),
        FaceSurface::Nurbs(_)
            if super::helpers::polar_patch(topo, face)
                || super::helpers::polar_cap_patch(topo, face)
                || super::helpers::polar_lune_face(topo, face) =>
        {
            Ok(
                remus_check::properties::face_integrator::integrate_face_area(
                    topo,
                    face_id,
                    super::MASS_PROPERTIES_GAUSS_ORDER,
                )?
                .abs(),
            )
        }
        // The standalone per-face mesher skins the whole carrier patch, which
        // overhangs any trimmed face (a converted box face read 144 for 100).
        FaceSurface::Nurbs(surface) => {
            #[cfg(not(target_arch = "wasm32"))]
            if deflection.is_finite()
                && deflection > 0.
                && let Some(area) = affine_round::area(topo, face_id, surface)
            {
                return Ok(area);
            }
            super::nurbs_area_memo::memoized(topo, face_id, surface, deflection, || {
                if let Ok(Some(area)) =
                    remus_check::properties::face_integrator::nurbs_face_area_on_boundary(
                        topo, face_id,
                    )
                {
                    return Ok(area);
                }
                let mesh = tessellate::tessellate_face_for_measurement(topo, face_id, deflection)?;
                Ok(triangle_mesh_area(&mesh))
            })
        }
    }
}

/// How [`face_area`] measures a planar face's boundary.
enum PlanarBoundary {
    /// Straight edges only: the exact Newell polygon.
    Lines,
    /// Curves the moment integrator in `remus-check` has an exact rule for.
    Exact,
    /// A NURBS edge with no exact rule (rational, or past degree six): the
    /// integrator's self-certified adaptive rule, or this module's
    /// 256-sample polygon where that rule declines.
    Adaptive,
}

/// Classify the boundary of a planar face for [`face_area`].
///
/// Keep the exact list identical to
/// `face_integrator::planar_wire_monomial_moments`. Native circle, ellipse,
/// parabola, and hyperbola edges are exact. A NURBS edge is exact when it is
/// a unit-weight polynomial curve of degree at most six (the integrator's
/// exact per-span rule, see `face_integrator::has_exact_polynomial_green_rule`)
/// or when curve recognition identifies it as one of those forms at a
/// scale-relative tolerance (see [`nurbs_boundary_is_recognized`]); any other
/// NURBS edge is adaptive. The adaptive route goes through
/// `planar_face_exact_area`, never `integrate_face`, whose own fallback is a
/// coarser polygon than this module's.
fn planar_boundary(
    topo: &Topology,
    face_id: FaceId,
) -> Result<PlanarBoundary, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;

    let face = topo.face(face_id)?;
    let mut class = PlanarBoundary::Lines;
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wire_id)?;
        for oriented in wire.edges() {
            let edge = topo.edge(oriented.edge())?;
            match edge.curve() {
                EdgeCurve::Line => {}
                EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_) => class = PlanarBoundary::Exact,
                EdgeCurve::NurbsCurve(nc) => {
                    if !has_exact_polynomial_green_rule(nc)
                        && !nurbs_boundary_is_recognized(topo, edge, nc)?
                    {
                        return Ok(PlanarBoundary::Adaptive);
                    }
                    class = PlanarBoundary::Exact;
                }
            }
        }
    }
    Ok(class)
}

/// Whether the planar moment integrator has an exact span rule for `nc`:
/// unit weights (an algebraic precondition, not a closeness test) and degree
/// at most six. Mirrors `face_integrator::has_exact_polynomial_green_rule`,
/// duplicated because `operations` cannot call into `check`'s private
/// helpers.
fn has_exact_polynomial_green_rule(nc: &remus_math::nurbs::curve::NurbsCurve) -> bool {
    nc.degree() <= 6
        && nc
            .weights()
            .iter()
            .all(|weight| weight.to_bits() == 1.0_f64.to_bits())
}

/// Whether a NURBS boundary edge is recognized as an analytic form at a
/// scale-relative tolerance.
///
/// Uses the scale-relative tolerance of `face_integrator`'s recognized-edge
/// arm.
fn nurbs_boundary_is_recognized(
    topo: &Topology,
    edge: &remus_topology::edge::Edge,
    nc: &remus_math::nurbs::curve::NurbsCurve,
) -> Result<bool, crate::OperationsError> {
    use remus_geometry::convert::{RecognizedCurve, recognize_curve};

    let start = topo.vertex(edge.start())?.point();
    let mut extent: f64 = 0.0;
    for p in nc.control_points() {
        extent = extent.max((*p - start).length());
    }
    let extent = extent.max(1e-12);
    let tolerance = (extent * 1e-9).max(1e-12);
    Ok(!matches!(
        recognize_curve(nc, tolerance),
        RecognizedCurve::NotRecognized
    ))
}

/// Sampled fallback for a planar boundary the exact moment integrator does
/// not support. Computes the Newell area of a 256-sample polygon and
/// subtracts sampled inner-wire areas, adding back an island certified to
/// lie inside a hole (odd nesting depth). Where the inner loops' nesting
/// cannot be certified the face is measured on its mesh instead
/// ([`planar_face_mesh_area`]).
fn planar_face_area(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    use remus_check::properties::loop_nesting::{InnerLoopNesting, inner_loop_nesting};

    let face = topo.face(face_id)?;
    let outer_wire = topo.wire(face.outer_wire())?;
    let outer_positions = collect_wire_positions(topo, outer_wire)?;

    let outer_area = newell_area(&outer_positions);

    let inner = face
        .inner_wires()
        .iter()
        .map(|&wid| collect_wire_positions(topo, topo.wire(wid)?))
        .collect::<Result<Vec<_>, crate::OperationsError>>()?;
    // Nested inner wires alternate void and material: an island inside a
    // hole restores area, a hole inside that island removes it again. The
    // nesting is decided on the edges themselves, never on these samples. A
    // certified flat or invalid face subtracts every inner wire.
    let nesting = if inner.len() < 2 {
        InnerLoopNesting::Flat
    } else {
        inner_loop_nesting(topo, face_id)
    };
    let mut hole_area = 0.0;
    match nesting {
        InnerLoopNesting::Nested(depths) => {
            for (positions, &depth) in inner.iter().zip(&depths) {
                if depth % 2 == 0 {
                    hole_area += newell_area(positions);
                } else {
                    hole_area -= newell_area(positions);
                }
            }
        }
        InnerLoopNesting::Flat | InnerLoopNesting::Invalid => {
            for positions in &inner {
                hole_area += newell_area(positions);
            }
        }
        InnerLoopNesting::Undecided(_) => {
            return planar_face_mesh_area(topo, face_id, deflection);
        }
    }

    Ok((outer_area - hole_area).abs())
}

/// The area of a planar face's measurement mesh: the fallback for inner
/// loops whose nesting cannot be certified. The planar tessellator
/// constrains every wire and keeps the triangles an odd number of wires
/// enclose, so the mesh decides the parity itself, on the same boundary
/// samples the face is displayed and its solid's mesh volume is read with.
fn planar_face_mesh_area(
    topo: &Topology,
    face_id: FaceId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let mesh = tessellate::tessellate_face_for_measurement(topo, face_id, deflection)?;
    Ok(triangle_mesh_area(&mesh))
}

/// Compute the area of a polygon using Newell's method.
fn newell_area(positions: &[Point3]) -> f64 {
    let n = positions.len();
    if n < 3 {
        return 0.0;
    }

    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sz = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        let vi = positions[i];
        let vj = positions[j];
        sx = vi.z().mul_add(-vj.y(), vi.y().mul_add(vj.z(), sx));
        sy = vi.x().mul_add(-vj.z(), vi.z().mul_add(vj.x(), sy));
        sz = vi.y().mul_add(-vj.x(), vi.x().mul_add(vj.y(), sz));
    }

    0.5 * sz.mul_add(sz, sx.mul_add(sx, sy * sy)).sqrt()
}

/// Sum of triangle areas from a tessellated mesh.
fn triangle_mesh_area(mesh: &tessellate::TriangleMesh) -> f64 {
    let mut area = 0.0;
    let idx = &mesh.indices;
    let pos = &mesh.positions;
    let tri_count = idx.len() / 3;

    for t in 0..tri_count {
        let i0 = idx[t * 3] as usize;
        let i1 = idx[t * 3 + 1] as usize;
        let i2 = idx[t * 3 + 2] as usize;

        let a = pos[i1] - pos[i0];
        let b = pos[i2] - pos[i0];
        area += 0.5 * a.cross(b).length();
    }

    area
}

/// Compute the total surface area of a solid.
///
/// Sums the areas of every face in every shell, as [`face_area`] measures one
/// but for the side of a ball face's only loop, which the solid's shells tell.
///
/// # Errors
///
/// Returns an error if a topology lookup or tessellation fails.
pub fn solid_surface_area(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let faces = collect_solid_face_ids(topo, solid)?;
    body_face_areas(
        topo,
        &faces,
        &BodyShells::of_solid(solid),
        Some(true),
        deflection,
    )
}

/// Integrate ruled walls, whole bicubic patches and complete circular loft bands.
///
/// Native builds also integrate complete circular screw bands by Gauss quadrature
/// on the stored surface, including its fitted rise. Adaptive knot-span
/// quadrature covers full cubic loft bands between circular sections and
/// qualified spline sweeps with straight and circular profile edges, including
/// walls trimmed by cap rounds or chamfers. The trimmed area subtracts the
/// strips along projected contact curves and includes the adjoining complete
/// blend bands. Whole degree-(2, 1) rectangles, such as a walked fillet band
/// whose boundary runs along its carrier's iso rows and end sections, are
/// integrated on the stored surface by the adaptive knot-aligned rule.
///
/// Include the planar sides under a curved roof. Use surface quadrature for the
/// complete solid in these cases, so the side integrals use the same roof
/// curves. Other solids keep [`solid_surface_area`] at the given deflection.
///
/// # Errors
/// Propagates missing topology, quadrature and tessellation failures.
pub fn solid_area_with_ruled_walls(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let mut quadrature = false;
    let mut options = super::mass_properties_default_options();
    let faces = collect_solid_face_ids(topo, solid)?;
    #[cfg(not(target_arch = "wasm32"))]
    if faces.iter().any(|&id| {
        matches!(topo.face(id).map(remus_topology::face::Face::surface), Ok(FaceSurface::Nurbs(s))
            if matches!(s.degree_u(), 1 | 2) && s.degree_v() == 7)
    }) && let Some(area) = spline_sweep::area(topo, &faces, deflection)
    {
        return Ok(area);
    }
    for &id in &faces {
        match topo.face(id)?.surface() {
            FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) => {}
            FaceSurface::Nurbs(s) if s.degree_u() == 1 && s.knots_u().len() == 4 => {
                quadrature = true;
            }
            #[cfg(not(target_arch = "wasm32"))]
            FaceSurface::Nurbs(s) if circular_sweep_band(topo, id, s)? => {
                quadrature = true;
            }
            FaceSurface::Nurbs(s) if whole_area_patch(topo, id, s) => {
                // The norm of the Jacobian need not be polynomial, even on
                // one span. Request the knot-aligned adaptive rule. Convert
                // chord deflection to a relative target in the patch's units.
                let bounds = s.aabb();
                let extent = (bounds.max - bounds.min).length();
                if !(deflection.is_finite() && deflection > 0. && extent.is_finite() && extent > 0.)
                {
                    return solid_surface_area(topo, solid, deflection);
                }
                options.adaptive_eps = options
                    .adaptive_eps
                    .min((deflection / extent).clamp(1e-12, 1e-9));
                // Each bisection doubles the inner tiling too. A higher
                // order needs fewer levels at a narrow turn along v.
                options.gauss_order = remus_math::quadrature::MAX_ORDER;
                options.max_depth = 12;
                quadrature = true;
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Cone(_) => return solid_surface_area(topo, solid, deflection),
        }
    }
    if quadrature {
        Ok(remus_check::properties::solid_area(topo, solid, &options)?)
    } else {
        solid_surface_area(topo, solid, deflection)
    }
}

// A circle swept through even a fraction of a turn is closed in the
// profile direction. Require both entire rims and the common seam. A
// periodic carrier alone says nothing about the part left after trimming.
#[cfg(not(target_arch = "wasm32"))]
fn circular_sweep_band(
    topo: &Topology,
    id: FaceId,
    surface: &remus_math::nurbs::surface::NurbsSurface,
) -> Result<bool, crate::OperationsError> {
    use remus_check::properties::face_integrator::nurbs_face_is_full_turn_band;
    use remus_topology::edge::EdgeCurve;

    if surface.degree_u() != 2
        || surface.degree_v() != 2
        || !surface.is_periodic_u()
        || !rotating_profile(surface)
        || !nurbs_face_is_full_turn_band(topo, id)?
    {
        return Ok(false);
    }
    // The band witness also accepts spline rims. A screw moves a circle
    // rigidly, copying its radius unchanged onto the other cap.
    let mut radius = None;
    for oe in topo.wire(topo.face(id)?.outer_wire())?.edges() {
        if let EdgeCurve::Circle(circle) = topo.edge(oe.edge())?.curve() {
            let bits = circle.radius().to_bits();
            if let Some(first) = radius {
                return Ok(first == bits);
            }
            radius = Some(bits);
        }
    }
    Ok(false)
}

// For each quadratic span (a,m,b) the screw construction has
// m-a = velocity(a) and b-m = velocity(b), with one common field
// velocity(p) = translation + omega × (p-origin) on the entire net.
// |omega| = tan(half the span angle). Fit it at three noncollinear
// profile poles, then check BOTH arms of EVERY span. Rim positions
// alone cannot exclude a quadratic translation or a bowed middle row.
#[cfg(not(target_arch = "wasm32"))]
fn rotating_profile(surface: &remus_math::nurbs::NurbsSurface) -> bool {
    let points = surface.control_points();
    let weights = surface.weights();
    let count = weights[0].len();
    if count < 3 || count.is_multiple_of(2) || points.len() < 4 {
        return false;
    }
    let w = weights[0][1] / weights[0][0];
    if !(w > 0.
        && w < 1.
        && weights.iter().all(|row| {
            (row[1] / row[0] - w).abs() <= 4. * f64::EPSILON
                && row
                    .iter()
                    .enumerate()
                    .all(|(i, &x)| x.to_bits() == row[i % 2].to_bits())
        }))
    {
        return false;
    }
    // The join of successive quadratic Bezier spans is a double knot.
    let knots = surface.knots_v();
    if (3..count).step_by(2).any(|i| {
        knots[i].to_bits() != knots[i + 1].to_bits()
            || knots[i] <= knots[i - 1]
            || knots[i] >= knots[i + 2]
    }) {
        return false;
    }

    let origin = points[0][0];
    let velocity = points[0][1] - origin;
    let sample = |i: usize| {
        let row = &points[i];
        (row[0] - origin, (row[1] - row[0]) - velocity)
    };
    let (u, du) = sample((points.len() - 1) / 2);
    let (v, dv) = sample((points.len() - 1) / 4);
    let normal = u.cross(v);
    if u.length_squared() <= 0. || normal.length_squared() <= 0. {
        return false;
    }
    // u × (omega × u) determines the component perpendicular to u.
    // Resolve the remaining component with v.
    let perp = u.cross(du) * u.length_squared().recip();
    let omega = perp + u * ((dv - perp.cross(v)).dot(normal) / normal.length_squared());
    let scale = points
        .iter()
        .flatten()
        .flat_map(|p| p.0)
        .map(f64::abs)
        .fold(0., f64::max);
    let error = 128. * f64::EPSILON * scale;
    let baseline = u.length().min(normal.length() / u.length());
    let angular = error / baseline;
    if !(angular.is_finite()
        && angular < 1e-7
        && omega.length() > angular
        && ((1. + omega.length_squared()) * w * w - 1.).abs() <= 8. * angular)
    {
        return false;
    }
    let agrees = |p: Point3, step: remus_math::vec::Vec3| {
        let offset = p - origin;
        let predicted = velocity + omega.cross(offset);
        (step - predicted).length() <= error + angular * offset.length()
    };
    points.iter().all(|row| {
        row.windows(3)
            .step_by(2)
            .all(|q| agrees(q[0], q[1] - q[0]) && agrees(q[2], q[2] - q[1]))
    })
}

#[cfg(all(test, not(target_arch = "wasm32")))]
#[test]
fn translating_a_circle_along_a_quadratic_is_not_a_screw() -> Result<(), crate::OperationsError> {
    use remus_math::nurbs::NurbsSurface;
    use remus_math::vec::Vec3;
    let quarter = std::f64::consts::FRAC_1_SQRT_2;
    let circle = [
        (1., 0.),
        (1., 1.),
        (0., 1.),
        (-1., 1.),
        (-1., 0.),
        (-1., -1.),
        (0., -1.),
        (1., -1.),
        (1., 0.),
    ];
    let profile: Vec<_> = circle
        .iter()
        .map(|&(x, y)| {
            let p = Point3::new(x, y, 0.);
            vec![p, p + Vec3::new(1., 0., 1.), p + Vec3::new(0., 0., 2.)]
        })
        .collect();
    // Also exercise a rational translation with the alternating weights
    // of a turn. Only the pole differences distinguish it.
    for w in [1., 0.875] {
        let weights = (0..circle.len())
            .map(|i| {
                let r = if i % 2 == 0 { 1. } else { quarter };
                vec![r, r * w, r]
            })
            .collect();
        let surface = NurbsSurface::new(
            2,
            2,
            vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.],
            vec![0., 0., 0., 1., 1., 1.],
            profile.clone(),
            weights,
        )?;
        assert!(surface.is_periodic_u());
        assert!(!rotating_profile(&surface));
    }
    // Two equal horizontal rims, with the same twist and seam topology.
    // A common shift of the middle column preserves both end profiles
    // and every relative displacement within that column.
    for bow in [0., 0.25] {
        let net = circle
            .iter()
            .map(|&(x, y)| {
                vec![
                    Point3::new(x, y, 0.),
                    Point3::new(x - y + bow, y + x, 1.),
                    Point3::new(-y, x, 2.),
                ]
            })
            .collect();
        let weights = (0..circle.len())
            .map(|i| {
                let r = if i % 2 == 0 { 1. } else { quarter };
                vec![r, r * quarter, r]
            })
            .collect();
        let band = NurbsSurface::new(
            2,
            2,
            vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.],
            vec![0., 0., 0., 1., 1., 1.],
            net,
            weights,
        )?;
        assert_eq!(rotating_profile(&band), bow == 0.);
    }
    Ok(())
}

#[cfg(all(test, not(target_arch = "wasm32")))]
#[test]
fn circular_loft_with_a_short_rim_is_not_a_complete_band() -> Result<(), crate::OperationsError> {
    use remus_math::vec::Vec3;
    use remus_topology::builder::make_circle_edge;
    use remus_topology::edge::EdgeCurve;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let normal = Vec3::new(0., 0., 1.);
    let mut sections = Vec::new();
    for (d, radius) in [(0., 2.), (3., 2.5)] {
        let edge = make_circle_edge(&mut topo, Point3::new(0., 0., d), normal, radius, 1e-7)?;
        let rim = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true)?);
        sections.push(topo.add_face(Face::new(rim, vec![], FaceSurface::Plane { normal, d })));
    }
    let solid = crate::loft::loft_through(&mut topo, &sections)?;
    let mut checked = 0;
    for id in collect_solid_face_ids(&topo, solid)? {
        let face = topo.face(id)?;
        let FaceSurface::Nurbs(s) = face.surface().clone() else {
            continue;
        };
        assert!(whole_cubic_patch(&topo, id, &s));
        let rim = topo
            .wire(face.outer_wire())?
            .edges()
            .iter()
            .map(OrientedEdge::edge)
            .find(|&e| {
                topo.edge(e)
                    .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Circle(_)))
            })
            .ok_or(crate::OperationsError::ExactOnlyUnattainable { cause: None })?;
        topo.edge_mut(rim)?
            .set_trim(Some((0., std::f64::consts::PI)));
        assert!(!whole_cubic_patch(&topo, id, &s));
        checked += 1;
    }
    assert_eq!(checked, 1);
    Ok(())
}

/// A whole patch can use the knot-aligned adaptive rule. Coverage is
/// independent of how rapidly the surface stretches within each span.
fn whole_area_patch(
    topo: &Topology,
    id: FaceId,
    surface: &remus_math::nurbs::NurbsSurface,
) -> bool {
    #[cfg(not(target_arch = "wasm32"))]
    if surface.degree_u() == 2 && surface.degree_v() == 1 {
        // Walked rounds join rational quadratic sections linearly. Leave
        // any unproved trim on its existing boundary-aware route.
        return remus_check::properties::face_integrator::nurbs_face_is_natural_rectangle(topo, id)
            .unwrap_or(false);
    }
    whole_cubic_patch(topo, id, surface)
}

/// A full cubic loft band or a polynomial bicubic patch. The degree
/// alone says nothing about how much of the carrier the face uses.
fn whole_cubic_patch(
    topo: &Topology,
    id: FaceId,
    surface: &remus_math::nurbs::NurbsSurface,
) -> bool {
    use remus_math::curves2d::Curve2D;
    use remus_math::vec::Point2;

    // A circular loft has a single cubic span along its rise and a
    // rational circle across it. Verify both complete rims and both
    // uses of the same seam against the actual control net.
    #[cfg(not(target_arch = "wasm32"))]
    if surface.degree_u() == 3
        && surface.control_points().len() == 4
        && surface.degree_v() == 2
        && surface.is_periodic_v()
    {
        use remus_check::properties::face_integrator::nurbs_face_is_full_turn_band;
        use remus_topology::edge::EdgeCurve;

        let Ok(wire) = topo.face(id).and_then(|f| topo.wire(f.outer_wire())) else {
            return false;
        };
        return wire
            .edges()
            .iter()
            .filter(|oe| {
                topo.edge(oe.edge())
                    .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Circle(_)))
            })
            .count()
            == 2
            && nurbs_face_is_full_turn_band(topo, id).unwrap_or(false);
    }

    // For polynomial roofs require the four directed linear pcurves
    // to visit the corners of the carrier in order, in either direction.
    if surface.degree_u() != 3
        || surface.degree_v() != 3
        || surface
            .weights()
            .iter()
            .flatten()
            .any(|w| w.to_bits() != 1.0_f64.to_bits())
    {
        return false;
    }
    let Ok(face) = topo.face(id) else {
        return false;
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    if !face.inner_wires().is_empty() || !wire.is_closed() || wire.edges().len() != 4 {
        return false;
    }
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let corners = [
        Point2::new(u0, v0),
        Point2::new(u1, v0),
        Point2::new(u1, v1),
        Point2::new(u0, v1),
    ];
    let mut sides = [(corners[0], corners[0]); 4];
    for (side, edge) in sides.iter_mut().zip(wire.edges()) {
        let Some(pc) = topo.pcurve_oriented(edge.edge(), id, edge.is_forward()) else {
            return false;
        };
        if !matches!(pc.curve(), Curve2D::Line(_)) {
            return false;
        }
        *side = (pc.evaluate(pc.t_start()), pc.evaluate(pc.t_end()));
    }
    (0..4).any(|start| {
        [1, 3].into_iter().any(|step| {
            sides.iter().enumerate().all(|(i, &side)| {
                let j = start + i * step;
                side == (corners[j % 4], corners[(j + step) % 4])
            })
        })
    })
}

/// Compute the total area of a first-class sheet body.
///
/// # Errors
///
/// Returns a typed body-class mismatch for a solid-owned shell, or an error
/// if a topology lookup or face-area computation fails.
pub fn sheet_surface_area(
    topo: &Topology,
    sheet: ShellId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let actual = topo.body_class_of(BodyId::Shell(sheet))?;
    if actual != BodyClass::Sheet {
        return Err(crate::OperationsError::BodyClassMeasureMismatch {
            operation: "surface area",
            expected: BodyClass::Sheet.as_str(),
            actual: actual.as_str(),
        });
    }

    let faces = topo.shell(sheet)?.faces();
    body_face_areas(topo, faces, &BodyShells::of_faces(faces), None, deflection)
}

/// Compute the area-weighted center of a first-class sheet body.
///
/// The exact face geometry is integrated directly with bounded Gauss
/// quadrature; this does not depend on a tessellation deflection.
///
/// # Errors
///
/// Returns a typed body-class mismatch for a shell that is not tagged as a
/// sheet, or an error if integration fails or the sheet has zero area.
pub fn sheet_center_of_area(
    topo: &Topology,
    sheet: ShellId,
) -> Result<Point3, crate::OperationsError> {
    let actual = topo.body_class_of(BodyId::Shell(sheet))?;
    if actual != BodyClass::Sheet {
        return Err(crate::OperationsError::BodyClassMeasureMismatch {
            operation: "center of area",
            expected: BodyClass::Sheet.as_str(),
            actual: actual.as_str(),
        });
    }

    let gauss_order = remus_check::properties::PropertiesOptions::default().gauss_order;
    let mut area = 0.0;
    let mut center_x = 0.0;
    let mut center_y = 0.0;
    let mut center_z = 0.0;
    for &face in topo.shell(sheet)?.faces() {
        let contribution =
            remus_check::properties::face_integrator::integrate_face(topo, face, gauss_order)?;
        area += contribution.area;
        center_x += contribution.centroid_x;
        center_y += contribution.centroid_y;
        center_z += contribution.centroid_z;
    }
    if !area.is_finite() || area <= 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sheet has zero or non-finite area".to_owned(),
        });
    }
    let center = Point3::new(center_x / area, center_y / area, center_z / area);
    if !center.0.iter().all(|value| value.is_finite()) {
        return Err(crate::OperationsError::InvalidInput {
            reason: "sheet center of area is non-finite".to_owned(),
        });
    }
    Ok(center)
}

/// Compute the area of any surface-bearing body.
///
/// # Errors
///
/// Returns a typed mismatch for a wire body or a shell that is not tagged as
/// a sheet, or propagates topology and face-area failures.
pub fn body_surface_area(
    topo: &Topology,
    body: BodyId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    match body {
        BodyId::Solid(solid) => solid_surface_area(topo, solid, deflection),
        BodyId::Shell(sheet) => sheet_surface_area(topo, sheet, deflection),
        BodyId::Wire(wire) => {
            let actual = topo.body_class_of(BodyId::Wire(wire))?;
            Err(crate::OperationsError::BodyClassMeasureMismatch {
                operation: "surface area",
                expected: "solid or sheet",
                actual: actual.as_str(),
            })
        }
    }
}

#[cfg(test)]
mod flat_loop_oracle_tests;

#[cfg(not(target_arch = "wasm32"))]
mod spline_sweep;

#[cfg(not(target_arch = "wasm32"))]
mod affine_round;

#[cfg(all(test, not(target_arch = "wasm32")))]
mod affine_round_tests;
