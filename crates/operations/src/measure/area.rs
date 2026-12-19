// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Face and solid surface area computation.

use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;
use remus_topology::{BodyClass, BodyId};

use crate::tessellate;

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
/// boundaries the reduction does not qualify. NURBS faces sum the triangle areas
/// of the face's trimmed tessellation: the region bounded by the outer wire
/// minus the inner wires, never the whole carrier patch.
///
/// The result is deflection-independent on every path except the NURBS-face
/// tessellation and the sampled planar fallback; both are documented at the
/// functions that own them. The NURBS reading is an inscribed mesh, so it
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
    super::reuse::face_area(topo, face_id, deflection, || {
        face_area_uncached(topo, face_id, deflection)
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
        // The standalone per-face mesher skins the whole carrier patch, which
        // overhangs any trimmed face (a converted box face read 144 for 100).
        FaceSurface::Nurbs(surface) => {
            super::nurbs_area_memo::memoized(topo, face_id, surface, deflection, || {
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
/// Sums `face_area()` over every face in every shell.
///
/// # Errors
///
/// Returns an error if a topology lookup or tessellation fails.
pub fn solid_surface_area(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let mut total = 0.0;
    for fid in collect_solid_face_ids(topo, solid)? {
        total += face_area(topo, fid, deflection)?;
    }
    Ok(total)
}

/// Integrate the walls of a ruled solid, including extrusions with mixed
/// spline and circular boundaries. For solids outside that family, use
/// [`solid_surface_area`] with the supplied deflection.
///
/// # Errors
/// Propagates missing topology, quadrature and tessellation failures.
pub fn solid_area_with_ruled_walls(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<f64, crate::OperationsError> {
    let mut ruled = false;
    for id in collect_solid_face_ids(topo, solid)? {
        match topo.face(id)?.surface() {
            FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) => {}
            FaceSurface::Nurbs(s) if s.degree_u() == 1 && s.knots_u().len() == 4 => ruled = true,
            FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Cone(_) => return solid_surface_area(topo, solid, deflection),
        }
    }
    if ruled {
        Ok(remus_check::properties::solid_area(
            topo,
            solid,
            &super::mass_properties_default_options(),
        )?)
    } else {
        solid_surface_area(topo, solid, deflection)
    }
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

    let mut total = 0.0;
    for &face in topo.shell(sheet)?.faces() {
        total += face_area(topo, face, deflection)?;
    }
    Ok(total)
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
