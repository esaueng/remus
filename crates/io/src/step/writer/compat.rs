//! The writer's side of the opt-in STEP compatibility mode: every
//! perpendicular cylinder section edge of the exported bodies planned
//! before anything is written, then written as its certified spline with
//! its record ([`super::super::compat`]).
//!
//! Planning refuses, naming the edge, unless the edge is used exactly twice,
//! on two distinct cylinder faces, in opposite senses, and its carrier is bit
//! for bit one of the two quartic sections of those faces' stored cylinders
//! (as stored, or traced the other way, [`PerpendicularCylinderSectionCurve::reversed`]).
//! The larger cylinder is the record's run and the smaller its branch, as on
//! import. A use's sense is the orientation its `ORIENTED_EDGE` is written
//! with (the coedge's sense, reversed with the face's loops when the face is
//! written reversed). The edge's vertices are written at the certified
//! spline's ends, which must lie within each vertex's own tolerance of it; a
//! vertex two section edges end on must get the same point from both.

use std::collections::HashMap;

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, exact_perpendicular_cylinder_sections,
};
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;

use super::super::compat::certify::{CertifiedSpline, distance_upper};
use super::super::compat::record::SectionRecord;
use super::super::compat::{CompatibilityRequest, Side, approximate_section};
use super::super::compatibility::{SectionRefusal, StepCompatibilityError};
use super::topo_err;

/// One section edge, ready to write.
pub(super) struct PlannedSection {
    pub(super) spline: CertifiedSpline,
    pub(super) record: SectionRecord,
}

/// Every section edge of the export, keyed by edge index, and the points
/// their vertices are written at, keyed by vertex index.
pub(super) struct Plan {
    pub(super) sections: HashMap<u64, PlannedSection>,
    pub(super) vertex_points: HashMap<u64, Point3>,
    /// The largest certified bound and vertex move: the file's declared
    /// uncertainty must cover it.
    pub(super) largest_deviation: f64,
}

struct Use {
    face: FaceId,
    sense: bool,
    face_same_sense: bool,
}

/// The exported faces with the flip each is written with: an inner shell's
/// faces are written flipped ([`super::StepWriteContext::write_solid`]).
fn exported_faces(
    topo: &Topology,
    solids: &[SolidId],
    sheets: &[ShellId],
) -> Result<Vec<(FaceId, bool)>, StepCompatibilityError> {
    let mut faces = Vec::new();
    // write_shell_as emits fresh faces and loops for each occurrence,
    // even when two roots share topology. Count every emitted use.
    for &solid_id in solids {
        let solid = topo.solid(solid_id).map_err(topo_err)?;
        let mut shells = vec![(solid.outer_shell(), false)];
        shells.extend(solid.inner_shells().iter().map(|&shell| (shell, true)));
        for (shell, flip) in shells {
            for &face in topo.shell(shell).map_err(topo_err)?.faces() {
                faces.push((face, flip));
            }
        }
    }
    for &sheet in sheets {
        for &face in topo.shell(sheet).map_err(topo_err)?.faces() {
            faces.push((face, false));
        }
    }
    Ok(faces)
}

/// Plan every perpendicular cylinder section edge of the export. Nothing is
/// written; any refusal names its edge.
pub(super) fn plan(
    topo: &Topology,
    solids: &[SolidId],
    sheets: &[ShellId],
    request: &CompatibilityRequest,
) -> Result<Plan, StepCompatibilityError> {
    let mut uses: HashMap<EdgeId, Vec<Use>> = HashMap::new();
    for (face_id, flip) in exported_faces(topo, solids, sheets)? {
        let face = topo.face(face_id).map_err(topo_err)?;
        let step_face_reversed = face.is_reversed() != flip;
        for &loop_id in face.boundary_loops() {
            for &coedge_id in topo.face_loop(loop_id).map_err(topo_err)?.coedges() {
                let coedge = topo.coedge(coedge_id).map_err(topo_err)?;
                let edge = coedge.edge();
                if matches!(
                    topo.edge(edge).map_err(topo_err)?.curve(),
                    EdgeCurve::PerpendicularCylinderSection(_)
                ) {
                    uses.entry(edge).or_default().push(Use {
                        face: face_id,
                        sense: coedge.is_forward() != step_face_reversed,
                        face_same_sense: !step_face_reversed,
                    });
                }
            }
        }
    }

    let mut edges: Vec<EdgeId> = uses.keys().copied().collect();
    edges.sort_unstable_by_key(|edge| edge.index());
    let mut plan = Plan {
        sections: HashMap::new(),
        vertex_points: HashMap::new(),
        largest_deviation: 0.0,
    };
    for edge_id in edges {
        let refuse = |reason| StepCompatibilityError::Section {
            edge: edge_id.index(),
            reason,
        };
        let planned = plan_edge(topo, edge_id, &uses[&edge_id], request).map_err(refuse)?;
        let edge = topo.edge(edge_id).map_err(topo_err)?;
        let points = planned.spline.curve.control_points();
        let (first, last) = (points[0], points[points.len() - 1]);
        let (start, end) = if planned.record.edge_sense {
            (first, last)
        } else {
            (last, first)
        };
        let mut largest = planned.spline.certificate.total;
        for (vertex_id, point) in [(edge.start(), start), (edge.end(), end)] {
            let vertex = topo.vertex(vertex_id).map_err(topo_err)?;
            let distance = distance_upper(vertex.point(), point);
            if distance.is_nan() || distance > vertex.tolerance() {
                return Err(refuse(SectionRefusal::VertexOff {
                    distance,
                    tolerance: vertex.tolerance(),
                }));
            }
            largest = largest.max(distance);
            let key = vertex_id.index() as u64;
            match plan.vertex_points.get(&key) {
                Some(placed) if placed.0.map(f64::to_bits) != point.0.map(f64::to_bits) => {
                    return Err(refuse(SectionRefusal::VertexConflict));
                }
                Some(_) => {}
                None => {
                    plan.vertex_points.insert(key, point);
                }
            }
        }
        plan.largest_deviation = plan.largest_deviation.max(largest);
        plan.sections.insert(edge_id.index() as u64, planned);
    }
    Ok(plan)
}

fn plan_edge(
    topo: &Topology,
    edge_id: EdgeId,
    uses: &[Use],
    request: &CompatibilityRequest,
) -> Result<PlannedSection, SectionRefusal> {
    let [first, second] = uses else {
        return Err(SectionRefusal::Uses { count: uses.len() });
    };
    if first.face == second.face {
        return Err(SectionRefusal::SameFace);
    }
    if first.sense == second.sense {
        return Err(SectionRefusal::SameSense);
    }
    let cylinder = |face: FaceId| -> Result<&CylindricalSurface, SectionRefusal> {
        match topo.face(face).map(remus_topology::face::Face::surface) {
            Ok(FaceSurface::Cylinder(cylinder)) => Ok(cylinder),
            Ok(
                FaceSurface::Plane { .. }
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_),
            )
            | Err(_) => Err(SectionRefusal::NotOnCylinders),
        }
    };
    let (a, b) = (cylinder(first.face)?, cylinder(second.face)?);
    // The run is the larger cylinder, as the reader reads it.
    let ((run, run_use), (branch, branch_use)) = if a.radius() > b.radius() {
        ((a, first), (b, second))
    } else if b.radius() > a.radius() {
        ((b, second), (a, first))
    } else {
        // Equal radii: the section is an exact ellipse, never this carrier.
        return Err(SectionRefusal::NotSupportSection);
    };

    let edge = topo.edge(edge_id).map_err(|_| SectionRefusal::Trim)?;
    let EdgeCurve::PerpendicularCylinderSection(curve) = edge.curve() else {
        return Err(SectionRefusal::NotSupportSection);
    };
    let (side, reversed) = support_side(run, branch, curve)?;
    // Certify on the supports as a reader parses them back from the file.
    let (run, branch) = (
        as_written(run).ok_or(SectionRefusal::NotSupportSection)?,
        as_written(branch).ok_or(SectionRefusal::NotSupportSection)?,
    );
    let (run, branch) = (&run, &branch);
    let (t0, t1) = edge.strict_domain().map_err(|_| SectionRefusal::Trim)?;
    // On the reversed chart the edge runs from `-t0` to `-t1`.
    let (t0, t1) = if reversed { (-t0, -t1) } else { (t0, t1) };
    let edge_sense = t0 < t1;
    let trim = if edge_sense { (t0, t1) } else { (t1, t0) };

    let approximation = approximate_section(run, branch, side, Some(trim), request)
        .map_err(SectionRefusal::Certificate)?;
    let record = SectionRecord::issue(
        &approximation.carrier,
        &approximation.spline,
        (run, branch),
        (run_use.sense, branch_use.sense, edge_sense),
        [run_use.face_same_sense, branch_use.face_same_sense],
    );
    Ok(PlannedSection {
        spline: approximation.spline,
        record,
    })
}

/// `cylinder` as a reader builds it from the file: every stored number is
/// written as a round-trip decimal, except that the writer writes a
/// negative zero as `0.`, which reads back positive; the reader then builds
/// the cylinder from its placement as the builder does
/// ([`CylindricalSurface::with_ref_dir`]). The record and the certificate
/// describe these supports, which the reader compares bit for bit.
fn as_written(cylinder: &CylindricalSurface) -> Option<CylindricalSurface> {
    // `-0.0 + 0.0` is `+0.0`; every other value is unchanged.
    let point = |p: Point3| Point3::new(p.x() + 0.0, p.y() + 0.0, p.z() + 0.0);
    let vector = |v: Vec3| Vec3::new(v.x() + 0.0, v.y() + 0.0, v.z() + 0.0);
    CylindricalSurface::with_ref_dir(
        point(cylinder.origin()),
        vector(cylinder.axis()),
        cylinder.radius() + 0.0,
        vector(cylinder.x_axis()),
    )
    .ok()
}

/// Which section of `(run, branch)` the edge's carrier is, bit for bit, and
/// whether it is that section traced the other way.
fn support_side(
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
    curve: &PerpendicularCylinderSectionCurve,
) -> Result<(Side, bool), SectionRefusal> {
    let sections = exact_perpendicular_cylinder_sections(run, branch)
        .ok()
        .flatten()
        .ok_or(SectionRefusal::NotSupportSection)?;
    let reversed = curve.reversed().ok();
    for (section, side) in sections.iter().zip([Side::Positive, Side::Negative]) {
        let Ok(Some(support)) =
            PerpendicularCylinderSectionCurve::from_section(run, branch, section)
        else {
            continue;
        };
        if support.data().bits_eq(curve.data()) {
            return Ok((side, false));
        }
        if reversed
            .as_ref()
            .is_some_and(|reversed| support.data().bits_eq(reversed.data()))
        {
            return Ok((side, true));
        }
    }
    Err(SectionRefusal::NotSupportSection)
}

#[cfg(test)]
#[path = "compat/unit_tests.rs"]
mod unit_tests;
