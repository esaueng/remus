//! Recovering exact perpendicular cylinder sections from the Remus STEP
//! compatibility records ([`crate::step::compatibility`]).
//!
//! The index of records reuses the generator records' strict, linear
//! declaration chain ([`super::generator_record::declared_payloads`]): an
//! `EDGE_CURVE` keeps a record only when exactly one declaration reaches it.
//! A record is a claim, never a fact. Before anything exact is built, the
//! edge is read again in the file's own length unit, independently of the
//! builder: its `EDGE_CURVE`, the two `VERTEX_POINT`s, the cubic
//! `B_SPLINE_CURVE_WITH_KNOTS` in exactly the form the writer writes, and
//! the `CYLINDRICAL_SURFACE` of each of the exactly two faces that use the
//! edge, with the sense of each use. The record must then verify against
//! all of them ([`crate::step::compat::record::recover`]): the unit, the
//! supports and senses bit for bit, the spline as the canonical spline those
//! supports rebuild, the side unambiguous, the vertices at the spline's ends
//! and the bound. Only then is the exact section rebuilt, on the faces'
//! supports as the builder read them in millimetres, and its ends measured
//! against the imported vertices.
//!
//! Anything else keeps the spline as written, with its disclosure, and a
//! [`StepImportDiagnostic::PerpendicularSectionKeptApproximate`] saying
//! why; a spline whose name discloses a Remus compatibility spline but has
//! no record says so too.

use std::collections::HashMap;

use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, exact_perpendicular_cylinder_sections,
};
use remus_math::nurbs::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::traits::ParametricCurve as _;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::FaceSurface;
use remus_topology::vertex::VertexId;

use super::generator_record::declared_payloads;
use super::{
    AttrSlot, EntityKind, StepBuilder, StepEntity, StepImportDiagnostic, attr_text_value,
    exact_real_attribute_list, exact_reference_list, real_triple_attribute, split_attr_slots,
};
use crate::IoError;
use crate::step::compat::certify::MAX_SPANS;
use crate::step::compat::record::{ImportedEdge, PROPERTY_NAME, recover};
use crate::step::compat::{DISCLOSURE_PREFIX, Side};
use crate::step::compatibility::SectionRecoveryFailure;
use crate::step::writer::SECTION_ASSIGNMENT;

type Entities<'a> = HashMap<u64, StepEntity<'a>>;

/// The record each `EDGE_CURVE` is assigned by exactly one declaration,
/// still unverified.
pub(super) fn section_records(entities: &Entities<'_>) -> HashMap<u64, String> {
    declared_payloads(entities, PROPERTY_NAME, SECTION_ASSIGNMENT)
        .into_iter()
        .filter(|(item, _)| {
            entities
                .get(item)
                .is_some_and(|entity| entity.kind == EntityKind::EdgeCurve)
        })
        .collect()
}

/// One use of the edge: its face's support entity and whether the edge runs
/// with the bound it is in.
struct Use {
    face: u64,
    surface: u64,
    sense: bool,
    face_same_sense: bool,
}

/// The edge read in the file's own unit.
struct RawEdge {
    start: Point3,
    end: Point3,
    curve: NurbsCurve,
    same_sense: bool,
}

type Failure = SectionRecoveryFailure;

impl StepBuilder<'_> {
    /// The exact edge `EDGE_CURVE #ec_ref` records, when its record
    /// verifies; `None` (with a diagnostic when the edge is a Remus
    /// compatibility spline) when the spline is to be kept.
    pub(super) fn recovered_section_edge(
        &mut self,
        ec_ref: u64,
        start: VertexId,
        end: VertexId,
    ) -> Result<Option<Edge>, IoError> {
        let Some(text) = self.section_records.get(&ec_ref).cloned() else {
            if self.discloses_compatibility_spline(ec_ref) {
                self.diagnostics
                    .push(StepImportDiagnostic::PerpendicularSectionKeptApproximate {
                        edge_curve_entity: ec_ref,
                        reason: Failure::MissingRecord,
                    });
            }
            return Ok(None);
        };
        match self.verified_section_edge(ec_ref, &text, start, end)? {
            Ok((edge, deviation_mm)) => {
                self.diagnostics
                    .push(StepImportDiagnostic::PerpendicularSectionRecovered {
                        edge_curve_entity: ec_ref,
                        deviation_mm,
                    });
                Ok(Some(edge))
            }
            Err(reason) => {
                self.diagnostics
                    .push(StepImportDiagnostic::PerpendicularSectionKeptApproximate {
                        edge_curve_entity: ec_ref,
                        reason,
                    });
                Ok(None)
            }
        }
    }

    /// Whether the edge's curve is a B-spline whose name begins with the
    /// compatibility disclosure.
    fn discloses_compatibility_spline(&self, ec_ref: u64) -> bool {
        let Some(edge) = self.entities.get(&ec_ref) else {
            return false;
        };
        let slots = split_attr_slots(&edge.attrs);
        let Some(curve) = slots
            .get(3)
            .and_then(AttrSlot::as_ref_id)
            .and_then(|id| self.entities.get(&id))
        else {
            return false;
        };
        if curve.kind != EntityKind::BSplineCurveWithKnots {
            return false;
        }
        matches!(
            split_attr_slots(&curve.attrs).first(),
            Some(AttrSlot::Text(name)) if attr_text_value(name).starts_with(DISCLOSURE_PREFIX)
        )
    }

    /// Verify the record and rebuild the exact edge. The outer `Result`
    /// carries only budget refusals.
    fn verified_section_edge(
        &mut self,
        ec_ref: u64,
        text: &str,
        start: VertexId,
        end: VertexId,
    ) -> Result<Result<(Edge, f64), Failure>, IoError> {
        let raw = match self.raw_edge(ec_ref)? {
            Ok(raw) => raw,
            Err(failure) => return Ok(Err(failure)),
        };
        let uses = match self.edge_uses(ec_ref) {
            Ok(uses) => uses,
            Err(failure) => return Ok(Err(failure)),
        };
        let supports = uses
            .iter()
            .map(|use_| self.raw_cylinder(use_.surface))
            .collect::<Option<Vec<_>>>();
        let Some(supports) = supports else {
            return Ok(Err(Failure::NotOnCylinders));
        };
        // The run is the larger cylinder, as the writer records it.
        let (run, branch) = if supports[0].radius() > supports[1].radius() {
            (0, 1)
        } else if supports[1].radius() > supports[0].radius() {
            (1, 0)
        } else {
            return Ok(Err(Failure::Record(
                crate::step::compatibility::Refusal::SupportMismatch,
            )));
        };
        let imported = ImportedEdge {
            run: &supports[run],
            branch: &supports[branch],
            run_sense: uses[run].sense,
            branch_sense: uses[branch].sense,
            edge_sense: raw.same_sense,
            face_senses: [uses[run].face_same_sense, uses[branch].face_same_sense],
            curve: &raw.curve,
            start: raw.start,
            end: raw.end,
            length_scale_to_mm: self.units.length,
        };
        let recovered = match recover(text, &imported) {
            Ok(recovered) => recovered,
            Err(refusal) => return Ok(Err(Failure::Record(refusal))),
        };
        let deviation_mm = recovered.deviation * self.units.length;
        if !deviation_mm.is_finite() {
            return Ok(Err(Failure::Rebuild));
        }

        // The exact section on the supports the faces are built on.
        let cylinder_mm = |surface: u64| match self.build_surface(surface) {
            Ok(FaceSurface::Cylinder(cylinder)) => Some(cylinder),
            Ok(
                FaceSurface::Plane { .. }
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_),
            )
            | Err(_) => None,
        };
        let (Some(run_mm), Some(branch_mm)) = (
            cylinder_mm(uses[run].surface),
            cylinder_mm(uses[branch].surface),
        ) else {
            return Ok(Err(Failure::Rebuild));
        };
        let Some(curve) = exact_section(&run_mm, &branch_mm, recovered.side) else {
            return Ok(Err(Failure::Rebuild));
        };
        let (t0, t1) = recovered.trim;
        let trim = if recovered.edge_sense {
            (t0, t1)
        } else {
            (t1, t0)
        };
        let mut residual = 0.0_f64;
        for (vertex, parameter) in [(start, trim.0), (end, trim.1)] {
            let point = self.topo.vertex(vertex)?.point();
            let distance = (curve.section().evaluate(parameter) - point).length();
            if !distance.is_finite() {
                return Ok(Err(Failure::Rebuild));
            }
            residual = residual.max(distance);
        }
        // The ends must lie within the record's verified deviation (plus a
        // rounding allowance); the edge states what it measured.
        let allowance = deviation_mm + 64.0 * f64::EPSILON * self.vertex_scale(start, end)?;
        if residual > allowance {
            return Ok(Err(Failure::Rebuild));
        }
        let mut edge = Edge::new(
            start,
            end,
            EdgeCurve::PerpendicularCylinderSection(Box::new(curve)),
        );
        edge.set_trim(Some(trim));
        let tolerance = Tolerance::new().linear.max(deviation_mm).max(residual);
        if edge.set_tolerance(Some(tolerance)).is_err() {
            return Ok(Err(Failure::Rebuild));
        }
        Ok(Ok((edge, deviation_mm)))
    }

    fn vertex_scale(&self, start: VertexId, end: VertexId) -> Result<f64, IoError> {
        let mut scale = 1.0_f64;
        for vertex in [start, end] {
            let point = self.topo.vertex(vertex)?.point();
            scale = point.0.iter().fold(scale, |s, x| s.max(x.abs()));
        }
        Ok(scale)
    }

    /// The edge's vertices and spline in the file's unit, read strictly: a
    /// simple `EDGE_CURVE` whose geometry is a simple cubic
    /// `B_SPLINE_CURVE_WITH_KNOTS` (no `SURFACE_CURVE`, no rational form),
    /// as the writer writes it.
    fn raw_edge(&self, ec_ref: u64) -> Result<Result<RawEdge, Failure>, IoError> {
        let Some(edge) = self.simple(ec_ref, EntityKind::EdgeCurve) else {
            return Ok(Err(Failure::Unreadable));
        };
        let slots = split_attr_slots(&edge.attrs);
        let [
            _,
            AttrSlot::Ref(start),
            AttrSlot::Ref(end),
            AttrSlot::Ref(curve),
            AttrSlot::Enum(sense),
        ] = slots.as_slice()
        else {
            return Ok(Err(Failure::Unreadable));
        };
        let same_sense = match *sense {
            ".T." | ".TRUE." => true,
            ".F." | ".FALSE." => false,
            _ => return Ok(Err(Failure::Unreadable)),
        };
        let (Some(start), Some(end)) = (self.raw_vertex(*start), self.raw_vertex(*end)) else {
            return Ok(Err(Failure::Unreadable));
        };
        Ok(self.raw_spline(*curve)?.map(|curve| RawEdge {
            start,
            end,
            curve,
            same_sense,
        }))
    }

    fn raw_spline(&self, curve_ref: u64) -> Result<Result<NurbsCurve, Failure>, IoError> {
        let Some(curve) = self.simple(curve_ref, EntityKind::BSplineCurveWithKnots) else {
            return Ok(Err(Failure::Unreadable));
        };
        let slots = split_attr_slots(&curve.attrs);
        let [
            AttrSlot::Text(_),
            AttrSlot::Other(degree),
            AttrSlot::List(points),
            AttrSlot::Enum(_),
            AttrSlot::Enum(_),
            AttrSlot::Enum(_),
            AttrSlot::List(multiplicities),
            AttrSlot::List(_),
            AttrSlot::Enum(_),
        ] = slots.as_slice()
        else {
            return Ok(Err(Failure::Unreadable));
        };
        if degree.trim() != "3" {
            return Ok(Err(Failure::Unreadable));
        }
        let Ok(points) = exact_reference_list(points) else {
            return Ok(Err(Failure::Unreadable));
        };
        // A record never describes more than `MAX_SPANS` spans: refuse a
        // larger spline before anything is sized from it.
        let most_points = 2 * MAX_SPANS + 2;
        let multiplicities = multiplicities
            .strip_prefix('(')
            .and_then(|rest| rest.strip_suffix(')'))
            .map(|inner| {
                split_attr_slots(inner)
                    .into_iter()
                    .map(|slot| match slot {
                        AttrSlot::Other(raw) => raw.trim().parse::<usize>().ok(),
                        _ => None,
                    })
                    .collect::<Option<Vec<_>>>()
            });
        let Some(Some(multiplicities)) = multiplicities else {
            return Ok(Err(Failure::Unreadable));
        };
        let Ok(knots) =
            exact_real_attribute_list("B_SPLINE_CURVE_WITH_KNOTS", curve_ref, &slots, 7, "knots")
        else {
            return Ok(Err(Failure::Unreadable));
        };
        let total = multiplicities.iter().try_fold(0usize, |sum, &m| {
            (m <= 4).then(|| sum.checked_add(m)).flatten()
        });
        let well_formed = points.len() >= 4
            && points.len() <= most_points
            && knots.len() == multiplicities.len()
            && total == Some(points.len() + 4);
        if !well_formed {
            return Ok(Err(Failure::Unreadable));
        }
        self.reserve_geometry(
            points.len(),
            std::mem::size_of::<Point3>(),
            points.len() + 4,
            0,
        )?;
        let mut control = Vec::with_capacity(points.len());
        for point in points {
            let Some(point) = self.raw_point(point) else {
                return Ok(Err(Failure::Unreadable));
            };
            control.push(point);
        }
        let mut expanded = Vec::with_capacity(control.len() + 4);
        for (&knot, &multiplicity) in knots.iter().zip(&multiplicities) {
            expanded.extend(std::iter::repeat_n(knot, multiplicity));
        }
        let weights = vec![1.0; control.len()];
        Ok(NurbsCurve::new(3, expanded, control, weights).map_err(|_| Failure::Unreadable))
    }

    /// The exactly two uses of the edge, on two distinct faces, each through
    /// one `ORIENTED_EDGE` in one `EDGE_LOOP` of one bound of one
    /// `ADVANCED_FACE`.
    fn edge_uses(&mut self, ec_ref: u64) -> Result<Vec<Use>, Failure> {
        let entities = self.entities;
        let of_kind = |ids: &[u64], kinds: &[EntityKind]| -> Vec<u64> {
            ids.iter()
                .copied()
                .filter(|id| entities.get(id).is_some_and(|e| kinds.contains(&e.kind)))
                .collect()
        };
        let oriented = of_kind(self.boundary_referrers(ec_ref), &[EntityKind::OrientedEdge]);
        let mut uses = Vec::with_capacity(2);
        for oriented in oriented {
            let edge_orientation =
                logical_slot(entities.get(&oriented), 4, 3, ec_ref).ok_or(Failure::Unreadable)?;
            let loops = of_kind(self.boundary_referrers(oriented), &[EntityKind::EdgeLoop]);
            let [edge_loop] = loops.as_slice() else {
                return Err(Failure::Unreadable);
            };
            let bounds = of_kind(
                self.boundary_referrers(*edge_loop),
                &[EntityKind::FaceBound, EntityKind::FaceOuterBound],
            );
            let [bound] = bounds.as_slice() else {
                return Err(Failure::Unreadable);
            };
            let bound_orientation =
                logical_slot(entities.get(bound), 2, 1, *edge_loop).ok_or(Failure::Unreadable)?;
            let faces = of_kind(self.boundary_referrers(*bound), &[EntityKind::AdvancedFace]);
            let [face] = faces.as_slice() else {
                return Err(Failure::Unreadable);
            };
            let entity = self
                .simple(*face, EntityKind::AdvancedFace)
                .ok_or(Failure::Unreadable)?;
            let slots = split_attr_slots(&entity.attrs);
            let [_, _, AttrSlot::Ref(surface), face_sense] = slots.as_slice() else {
                return Err(Failure::Unreadable);
            };
            uses.push(Use {
                face: *face,
                surface: *surface,
                sense: edge_orientation == bound_orientation,
                face_same_sense: logical(face_sense).ok_or(Failure::Unreadable)?,
            });
        }
        match uses.as_slice() {
            [a, b] if a.face != b.face => Ok(uses),
            _ => Err(Failure::Uses { count: uses.len() }),
        }
    }

    /// A simple entity of `kind`.
    fn simple(&self, id: u64, kind: EntityKind) -> Option<&StepEntity<'_>> {
        self.entities
            .get(&id)
            .filter(|entity| entity.kind == kind && !entity.is_complex())
    }

    /// Three reals of a simple `CARTESIAN_POINT` or `DIRECTION`, as written.
    fn raw_triple(&self, id: u64, kind: EntityKind) -> Option<[f64; 3]> {
        let entity = self.simple(id, kind)?;
        if let Some(triple) = real_triple_attribute(&entity.attrs) {
            return Some(triple);
        }
        let slots = split_attr_slots(&entity.attrs);
        if slots.len() != 2 {
            return None;
        }
        match exact_real_attribute_list("", id, &slots, 1, "")
            .ok()?
            .as_slice()
        {
            &[x, y, z] => Some([x, y, z]),
            _ => None,
        }
    }

    fn raw_point(&self, id: u64) -> Option<Point3> {
        let [x, y, z] = self.raw_triple(id, EntityKind::CartesianPoint)?;
        Some(Point3::new(x, y, z))
    }

    fn raw_vertex(&self, id: u64) -> Option<Point3> {
        let vertex = self.simple(id, EntityKind::VertexPoint)?;
        match split_attr_slots(&vertex.attrs).as_slice() {
            [_, AttrSlot::Ref(point)] => self.raw_point(*point),
            _ => None,
        }
    }

    /// A simple `CYLINDRICAL_SURFACE` on an explicit `AXIS2_PLACEMENT_3D`,
    /// in the file's unit, built as the builder builds it.
    fn raw_cylinder(&self, id: u64) -> Option<CylindricalSurface> {
        let surface = self.simple(id, EntityKind::CylindricalSurface)?;
        let slots = split_attr_slots(&surface.attrs);
        let [_, AttrSlot::Ref(placement), AttrSlot::Other(radius)] = slots.as_slice() else {
            return None;
        };
        let radius = radius
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|r| r.is_finite())?;
        let placement = self.simple(*placement, EntityKind::Axis2Placement3d)?;
        let slots = split_attr_slots(&placement.attrs);
        let [
            _,
            AttrSlot::Ref(origin),
            AttrSlot::Ref(axis),
            AttrSlot::Ref(reference),
        ] = slots.as_slice()
        else {
            return None;
        };
        let origin = self.raw_point(*origin)?;
        let [ax, ay, az] = self.raw_triple(*axis, EntityKind::Direction)?;
        let [rx, ry, rz] = self.raw_triple(*reference, EntityKind::Direction)?;
        CylindricalSurface::with_ref_dir(
            origin,
            Vec3::new(ax, ay, az),
            radius,
            Vec3::new(rx, ry, rz),
        )
        .ok()
    }
}

/// The logical in slot `index` of `entity` whose slot `reference` names
/// `expected`.
fn logical_slot(
    entity: Option<&StepEntity<'_>>,
    index: usize,
    reference: usize,
    expected: u64,
) -> Option<bool> {
    let entity = entity.filter(|entity| !entity.is_complex())?;
    let slots = split_attr_slots(&entity.attrs);
    if slots.get(reference).and_then(AttrSlot::as_ref_id) != Some(expected) {
        return None;
    }
    logical(slots.get(index)?)
}

fn logical(slot: &AttrSlot<'_>) -> Option<bool> {
    match slot {
        AttrSlot::Enum(".T." | ".TRUE.") => Some(true),
        AttrSlot::Enum(".F." | ".FALSE.") => Some(false),
        _ => None,
    }
}

/// The live edge carrier of `side` of the perpendicular pair, in the
/// supports' own unit.
fn exact_section(
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
    side: Side,
) -> Option<PerpendicularCylinderSectionCurve> {
    let [positive, negative] = exact_perpendicular_cylinder_sections(run, branch).ok()??;
    let section = match side {
        Side::Positive => positive,
        Side::Negative => negative,
    };
    PerpendicularCylinderSectionCurve::from_section(run, branch, &section)
        .ok()
        .flatten()
}
