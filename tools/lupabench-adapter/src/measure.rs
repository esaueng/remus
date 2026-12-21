//! Measure bodies for the judge.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::time::Instant;

use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::{solid_surface_area, solid_volume};
use remus_operations::tessellate::tessellate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use crate::lumps::Lumps;
use crate::protocol::{Aabb, Body, Mesh, Options, Response};

/// Samples per edge for curves with no closed-form extremes.
const CURVE_SAMPLES: usize = 512;

/// Include `p` in `b`.
fn include(b: &mut Aabb, p: Point3) {
    for (k, c) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
        b.min[k] = b.min[k].min(c);
        b.max[k] = b.max[k].max(c);
    }
}

/// Include the extremes of `centre + A cos t + B sin t` over `t0..t1`
/// (a circle or ellipse arc), coordinate by coordinate.
fn include_conic(b: &mut Aabb, centre: Point3, a: Vec3, bv: Vec3, t0: f64, t1: f64) {
    let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    let centre = [centre.x(), centre.y(), centre.z()];
    let (a, bv) = ([a.x(), a.y(), a.z()], [bv.x(), bv.y(), bv.z()]);
    for k in 0..3 {
        let amplitude = a[k].hypot(bv[k]);
        let phase = bv[k].atan2(a[k]);
        for (target, sign) in [(phase, 1.0), (phase + std::f64::consts::PI, -1.0)] {
            let n = ((lo - target) / TAU).ceil();
            if n.mul_add(TAU, target) <= hi {
                let value = sign * amplitude + centre[k];
                b.min[k] = b.min[k].min(value);
                b.max[k] = b.max[k].max(value);
            }
        }
    }
}

/// The box of a solid's edges: exact for lines, circles and ellipses,
/// sampled for other curves.
fn edge_box(topo: &Topology, solid: SolidId, b: &mut Aabb) -> Result<(), String> {
    for edge_id in solid_edges(topo, solid).map_err(|e| e.to_string())? {
        let edge = topo.edge(edge_id).map_err(|e| e.to_string())?;
        let p0 = topo
            .vertex(edge.start())
            .map_err(|e| e.to_string())?
            .point();
        let p1 = topo.vertex(edge.end()).map_err(|e| e.to_string())?.point();
        include(b, p0);
        include(b, p1);
        let (t0, t1) = edge.domain_with_endpoints(p0, p1);
        match edge.curve() {
            EdgeCurve::Line => {}
            EdgeCurve::Circle(c) => {
                include_conic(
                    b,
                    c.center(),
                    c.u_axis() * c.radius(),
                    c.v_axis() * c.radius(),
                    t0,
                    t1,
                );
            }
            EdgeCurve::Ellipse(e) => {
                include_conic(
                    b,
                    e.center(),
                    e.u_axis() * e.semi_major(),
                    e.v_axis() * e.semi_minor(),
                    t0,
                    t1,
                );
            }
            curve @ (EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)) => {
                for i in 0..=CURVE_SAMPLES {
                    #[allow(clippy::cast_precision_loss)]
                    let t = (t1 - t0).mul_add(i as f64 / CURVE_SAMPLES as f64, t0);
                    include(b, curve.evaluate_with_endpoints(t, p0, p1));
                }
            }
        }
    }
    Ok(())
}

const fn kind(surface: &FaceSurface) -> &'static str {
    match surface {
        FaceSurface::Plane { .. } => "plane",
        FaceSurface::Cylinder(_) => "cylinder",
        FaceSurface::Cone(_) => "cone",
        FaceSurface::Sphere(_) => "sphere",
        FaceSurface::Torus(_) => "torus",
        FaceSurface::Nurbs(_) => "bspline",
    }
}

/// The operations validator's first error on `solid`. It is run on each
/// solid before it is split into lumps: it is the one that reads how the
/// pieces of a shell lie against each other (overlapping, nested, or meeting
/// face to face), which no lump alone shows.
fn operations_invalid(topo: &Topology, solid: SolidId) -> Option<String> {
    match remus_operations::validate::validate_solid(topo, solid) {
        Ok(report) if report.is_valid() => None,
        Ok(report) => Some(
            report
                .issues
                .iter()
                .find(|i| i.severity == remus_operations::validate::Severity::Error)
                .map_or_else(|| "invalid".to_owned(), |i| i.description.clone()),
        ),
        Err(e) => Some(e.to_string()),
    }
}

/// The check crate's validator's first error on one lump.
fn check_invalid(topo: &Topology, lump: SolidId) -> Option<String> {
    match remus_check::validate::validate_solid(
        topo,
        lump,
        &remus_check::validate::ValidateOptions::default(),
    ) {
        Ok(report) if report.is_valid() => None,
        Ok(report) => Some(format!(
            "check: {}",
            report
                .issues
                .iter()
                .find(|i| i.severity == remus_check::validate::Severity::Error)
                .map_or_else(|| "invalid".to_owned(), |i| i.description.clone())
        )),
        Err(e) => Some(format!("check: {e}")),
    }
}

/// `reason`, naming item `index` of `count` when there are several.
fn numbered(what: &str, index: usize, count: usize, reason: String) -> String {
    if count > 1 {
        format!("{what} {} of {count}: {reason}", index + 1)
    } else {
        reason
    }
}

/// Measure `solids` (read together as one body) and answer.
///
/// Each solid is validated whole by the operations validator, then split
/// into its lumps, each validated by the check crate's validator. A solid
/// whose cavities cannot be given to its lumps is measured whole and
/// reported invalid. A body with no lump has no material: `lupabench/1` has
/// no empty body, so it is refused at `empty_stage`. A body holding a
/// number that is not finite is an adapter error, never `ok`.
#[must_use]
pub fn respond(
    topo: &mut Topology,
    solids: &[SolidId],
    options: crate::protocol::Options,
    started: Instant,
    empty_stage: &str,
) -> Response {
    let mut lumps = Vec::new();
    let mut invalid: Option<String> = None;
    for (index, &solid) in solids.iter().enumerate() {
        if invalid.is_none() && !topo.is_empty_solid(solid) {
            invalid = operations_invalid(topo, solid)
                .map(|reason| numbered("solid", index, solids.len(), reason));
        }
        match crate::lumps::lumps(topo, solid) {
            Ok(Lumps::Pieces(found)) => lumps.extend(found),
            Ok(Lumps::Defect(reason)) => {
                lumps.push(solid);
                invalid.get_or_insert_with(|| numbered("solid", index, solids.len(), reason));
            }
            Err(reason) => {
                return Response::Refused {
                    stage: "measure:lumps".to_owned(),
                    reason,
                };
            }
        }
    }
    if lumps.is_empty() {
        return Response::Refused {
            stage: empty_stage.to_owned(),
            reason: crate::replay::EMPTY_RESULT.to_owned(),
        };
    }
    match measure(topo, &lumps, options, started, invalid) {
        Ok(body) => match body.first_non_finite() {
            None => Response::Ok {
                body: Box::new(body),
            },
            Some(field) => Response::Error {
                reason: format!("the measured body's {field} is not finite"),
            },
        },
        Err((stage, reason)) => Response::Refused { stage, reason },
    }
}

fn fail(stage: &str, reason: String) -> (String, String) {
    (stage.to_owned(), reason)
}

/// Measure `lumps` as one body.
///
/// Volumes, areas and the box are summed over the lumps, meshes
/// concatenate, and faces, edges and vertices are counted once each. The
/// body is valid when `invalid` (what validating the unsplit solids found)
/// is `None` and the check crate's validator passes every lump. Each lump
/// should be one connected piece (see [`crate::lumps`]): a solid of several
/// fails that validator.
///
/// # Errors
///
/// The measuring stage that failed and its message.
pub fn measure(
    topo: &Topology,
    lumps: &[SolidId],
    options: Options,
    started: Instant,
    mut invalid: Option<String>,
) -> Result<Body, (String, String)> {
    let deflection = options.deflection;
    let mut volume = 0.0;
    let mut area = 0.0;
    let mut bbox = Aabb {
        min: [f64::INFINITY; 3],
        max: [f64::NEG_INFINITY; 3],
    };
    let (mut faces, mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new(), BTreeSet::new());
    let mut face_kinds: BTreeMap<String, usize> = BTreeMap::new();
    let mut mesh = options.mesh.then(Mesh::default);
    for (index, &solid) in lumps.iter().enumerate() {
        volume += solid_volume(topo, solid, deflection)
            .map_err(|e| fail("measure:volume", e.to_string()))?;
        area += solid_surface_area(topo, solid, deflection)
            .map_err(|e| fail("measure:area", e.to_string()))?;
        edge_box(topo, solid, &mut bbox).map_err(|e| fail("measure:box", e))?;
        let face_ids =
            solid_faces(topo, solid).map_err(|e| fail("measure:topology", e.to_string()))?;
        for face in face_ids {
            if !faces.insert(face) {
                continue;
            }
            let surface = topo
                .face(face)
                .map_err(|e| fail("measure:topology", e.to_string()))?
                .surface();
            *face_kinds.entry(kind(surface).to_owned()).or_default() += 1;
        }
        edges
            .extend(solid_edges(topo, solid).map_err(|e| fail("measure:topology", e.to_string()))?);
        vertices.extend(
            solid_vertices(topo, solid).map_err(|e| fail("measure:topology", e.to_string()))?,
        );
        if invalid.is_none() {
            invalid = check_invalid(topo, solid)
                .map(|reason| numbered("lump", index, lumps.len(), reason));
        }
        if let Some(out) = mesh.as_mut() {
            let triangles = tessellate_solid(topo, solid, deflection)
                .map_err(|e| fail("measure:mesh", e.to_string()))?;
            let base = u32::try_from(out.positions.len() / 3)
                .map_err(|_| fail("measure:mesh", "mesh too large".to_owned()))?;
            out.positions.extend(
                triangles
                    .positions
                    .iter()
                    .flat_map(|p| [p.x(), p.y(), p.z()]),
            );
            out.indices
                .extend(triangles.indices.iter().map(|i| i + base));
        }
    }
    Ok(Body {
        volume,
        area,
        bbox,
        faces: faces.len(),
        edges: edges.len(),
        vertices: vertices.len(),
        face_kinds,
        valid: invalid.is_none(),
        invalid_reason: invalid,
        mesh,
        ms: started.elapsed().as_secs_f64() * 1000.0,
    })
}
