//! Axial features: holes, counterbores, countersinks and round bosses.
//!
//! The feature is the connected set of faces around the seed that lie on
//! one axis: cylinders and cones about it, and planes square to it bounded
//! only by circles about it (a floor, a cap, a step). Every other face
//! touching the set is a host and must be a plane square to the axis. The
//! material side is the classification of a point on the axis inside the
//! first stage, checked against the wall's own orientation.

use std::collections::{BTreeSet, VecDeque};
use std::f64::consts::PI;

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_edges, face_vertices};
use remus_topology::face::{FaceId, FaceSurface};

use super::{
    AxialFeature, AxialStage, Context, Editability, Feature, FeatureKind, FeatureParameter,
    FeatureQuality, FeatureReading, MaterialSense, NotEditableReason, Parameter, StageForm,
    parallel, positive,
};
use crate::OperationsError;
use crate::classify::PointClassification;

/// An axis: a point on it and its positive unit direction.
#[derive(Debug, Clone, Copy)]
struct Axis {
    origin: Point3,
    direction: Vec3,
}

impl Axis {
    fn coordinate(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.direction)
    }

    fn distance(&self, p: Point3) -> f64 {
        let offset = p - self.origin;
        (offset - self.direction * offset.dot(self.direction)).length()
    }

    fn at(&self, s: f64) -> Point3 {
        self.origin + self.direction * s
    }
}

/// What a face on the axis is.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Piece {
    Cylinder(f64),
    Cone,
    Plane,
}

/// One wall face with its span along the axis.
#[derive(Debug, Clone)]
struct Wall {
    face: FaceId,
    span: [f64; 2],
    /// Radius at each end of the span.
    radii: [f64; 2],
    cone: bool,
}

/// One flat face on the axis.
#[derive(Debug, Clone)]
struct Flat {
    face: FaceId,
    level: f64,
    /// Whether it has inner wires (an annular step).
    annulus: bool,
    outer_radius: f64,
}

type Read = Result<Result<FeatureReading, String>, OperationsError>;

/// Read `seed` as an axial feature; `Ok(Err(reason))` when it is none.
#[allow(clippy::too_many_lines)]
pub(super) fn read(context: &Context<'_>, seed: FaceId) -> Read {
    let topo = context.topo;
    let tol = context.length_tol();
    let Some(axis) = seed_axis(context, seed)? else {
        return Ok(Err(
            "the face is no cylinder or cone, nor a plane bounded by coaxial circles".into(),
        ));
    };
    if piece(context, seed, &axis)?.is_none() {
        return Ok(Err(format!(
            "face {} has an edge that is no circle about its axis",
            seed.index()
        )));
    }
    // The connected faces on the axis.
    let mut members = BTreeSet::from([seed]);
    let mut queue = VecDeque::from([seed]);
    let mut hosts = BTreeSet::new();
    while let Some(face) = queue.pop_front() {
        for &other in context.adjacency.neighbors_of_face(face) {
            if members.contains(&other) || hosts.contains(&other) {
                continue;
            }
            if piece(context, other, &axis)?.is_some() {
                members.insert(other);
                queue.push_back(other);
            } else {
                hosts.insert(other);
            }
        }
    }
    if hosts.is_empty() {
        return Ok(Err("the faces on the axis are the whole solid".into()));
    }
    for &host in &hosts {
        match context.plane(host)? {
            Some((normal, _)) if parallel(normal, axis.direction) => {}
            _ => {
                return Ok(Err(format!(
                    "face {} beside the feature is a {}, not a plane square to its axis",
                    host.index(),
                    context.surface_tag(host)?
                )));
            }
        }
    }
    let mut walls = Vec::new();
    let mut flats = Vec::new();
    for &face in &members {
        match piece(context, face, &axis)? {
            Some(Piece::Cylinder(radius)) => {
                let span = span(context, face, &axis)?;
                walls.push(Wall {
                    face,
                    span,
                    radii: [radius, radius],
                    cone: false,
                });
            }
            Some(Piece::Cone) => {
                let span = span(context, face, &axis)?;
                let circles = circles(context, face, &axis)?;
                let radius_at = |s: f64| {
                    circles
                        .iter()
                        .find(|(level, _)| (level - s).abs() <= tol)
                        .map(|&(_, r)| r)
                };
                let (Some(lo), Some(hi)) = (radius_at(span[0]), radius_at(span[1])) else {
                    return Ok(Err(format!(
                        "cone face {} does not end in circles at both ends",
                        face.index()
                    )));
                };
                walls.push(Wall {
                    face,
                    span,
                    radii: [lo, hi],
                    cone: true,
                });
            }
            Some(Piece::Plane) => {
                let data = topo.face(face)?;
                let circles = circles(context, face, &axis)?;
                let Some(&(level, _)) = circles.first() else {
                    return Ok(Err(format!("flat face {} has no circle", face.index())));
                };
                let mut outer_radius: f64 = 0.0;
                for oriented in topo.wire(data.outer_wire())?.edges() {
                    if let EdgeCurve::Circle(circle) = topo.edge(oriented.edge())?.curve() {
                        outer_radius = outer_radius.max(circle.radius());
                    }
                }
                flats.push(Flat {
                    face,
                    level,
                    annulus: !data.inner_wires().is_empty(),
                    outer_radius,
                });
            }
            None => {}
        }
    }
    if walls.is_empty() {
        return Ok(Err("no cylinder or cone lies on the axis".into()));
    }
    // Stages: walls with one span and form, in axis order.
    walls.compact_sort_by(|a, b| a.span[0].total_cmp(&b.span[0]));
    let mut stages: Vec<(Wall, Vec<FaceId>)> = Vec::new();
    for wall in walls {
        if let Some((last, faces)) = stages.last_mut()
            && (last.span[0] - wall.span[0]).abs() <= tol
            && (last.span[1] - wall.span[1]).abs() <= tol
            && last.cone == wall.cone
            && (last.radii[0] - wall.radii[0]).abs() <= tol
            && (last.radii[1] - wall.radii[1]).abs() <= tol
        {
            faces.push(wall.face);
            continue;
        }
        let face = wall.face;
        stages.push((wall, vec![face]));
    }
    for pair in stages.windows(2) {
        let (a, b) = (&pair[0].0, &pair[1].0);
        if (a.span[1] - b.span[0]).abs() > tol {
            return Ok(Err(format!(
                "the walls on the axis do not stack: faces {} and {} leave a gap or overlap",
                a.face.index(),
                b.face.index()
            )));
        }
        if (a.radii[1] - b.radii[0]).abs() <= tol && !a.cone && !b.cone {
            return Ok(Err(format!(
                "faces {} and {} are one cylinder split across its height",
                a.face.index(),
                b.face.index()
            )));
        }
    }
    let low = stages[0].0.span[0];
    let high = stages[stages.len() - 1].0.span[1];
    let low_radius = stages[0].0.radii[0];
    let high_radius = stages[stages.len() - 1].0.radii[1];
    let mut end_low = None;
    let mut end_high = None;
    let mut steps: Vec<(f64, FaceId)> = Vec::new();
    for flat in &flats {
        if !flat.annulus && (flat.level - low).abs() <= tol {
            if (flat.outer_radius - low_radius).abs() > tol || end_low.is_some() {
                return Ok(Err(format!("face {} closes no stage", flat.face.index())));
            }
            end_low = Some(flat.face);
        } else if !flat.annulus && (flat.level - high).abs() <= tol {
            if (flat.outer_radius - high_radius).abs() > tol || end_high.is_some() {
                return Ok(Err(format!("face {} closes no stage", flat.face.index())));
            }
            end_high = Some(flat.face);
        } else if flat.annulus
            && stages
                .windows(2)
                .any(|pair| (pair[0].0.span[1] - flat.level).abs() <= tol)
        {
            if steps
                .iter()
                .any(|(level, _)| (level - flat.level).abs() <= tol)
            {
                return Ok(Err(format!(
                    "two faces step the axis at one level, one of them face {}",
                    flat.face.index()
                )));
            }
            steps.push((flat.level, flat.face));
        } else {
            return Ok(Err(format!(
                "flat face {} on the axis is neither an end nor a step",
                flat.face.index()
            )));
        }
    }
    for pair in stages.windows(2) {
        let (a, b) = (&pair[0].0, &pair[1].0);
        let stepped = steps
            .iter()
            .any(|(level, _)| (level - a.span[1]).abs() <= tol);
        if stepped == ((a.radii[1] - b.radii[0]).abs() <= tol) {
            return Ok(Err(format!(
                "the step between faces {} and {} does not match their radii",
                a.face.index(),
                b.face.index()
            )));
        }
    }
    // Material side: a point on the axis inside the first stage.
    let first = &stages[0].0;
    let middle = axis.at(0.5 * (first.span[0] + first.span[1]));
    let sense = match context.classify(&[middle])?.first() {
        Some(PointClassification::Outside) => MaterialSense::Remove,
        Some(PointClassification::Inside) => MaterialSense::Add,
        _ => return Ok(Err("the point on the axis lies on the boundary".into())),
    };
    if let Some(&vertex) = face_vertices(topo, first.face)?.first() {
        let point = topo.vertex(vertex)?.point();
        let radial = (point - axis.origin) - axis.direction * axis.coordinate(point);
        if let Some(normal) = crate::query::effective_face_normal(topo, first.face, point) {
            let hole = normal.dot(radial) < 0.0;
            if hole != (sense == MaterialSense::Remove) {
                return Ok(Err(format!(
                    "the wall of face {} faces against the material its axis point reads",
                    first.face.index()
                )));
            }
        }
    }
    // Which end opens: a hole's entry, a boss's base.
    let (opening_high, through, end_face) = match sense {
        MaterialSense::Remove => match (end_low, end_high) {
            (Some(_), Some(_)) => {
                return Ok(Err("the hole is closed at both ends".into()));
            }
            (Some(floor), None) => (true, false, Some(floor)),
            (None, Some(floor)) => (false, false, Some(floor)),
            (None, None) => (high_radius >= low_radius - tol, true, None),
        },
        MaterialSense::Add => match (end_low, end_high) {
            (Some(cap), None) => (true, false, Some(cap)),
            (None, Some(cap)) => (false, false, Some(cap)),
            _ => return Ok(Err("the boss has no single flat cap".into())),
        },
    };
    let (start, direction, sign) = if opening_high {
        (high, -axis.direction, -1.0)
    } else {
        (low, axis.direction, 1.0)
    };
    let origin = axis.at(start);
    let depth = |s: f64| sign * (s - start);
    // Stages from the opening on.
    let mut ordered: Vec<AxialStage> = stages
        .iter()
        .map(|(wall, faces)| {
            let (near, far, near_radius, far_radius) = if opening_high {
                (wall.span[1], wall.span[0], wall.radii[1], wall.radii[0])
            } else {
                (wall.span[0], wall.span[1], wall.radii[0], wall.radii[1])
            };
            AxialStage {
                form: if wall.cone {
                    StageForm::Cone {
                        entry_radius: near_radius,
                        exit_radius: far_radius,
                    }
                } else {
                    StageForm::Cylinder {
                        radius: near_radius,
                    }
                },
                depths: [depth(near), depth(far)],
                faces: faces.clone(),
            }
        })
        .collect();
    if opening_high {
        ordered.reverse();
    }
    let mut steps: Vec<(f64, FaceId)> = steps
        .into_iter()
        .map(|(level, face)| (depth(level), face))
        .collect();
    steps.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    let steps: Vec<FaceId> = steps.into_iter().map(|(_, face)| face).collect();

    let kind = match (sense, ordered.as_slice()) {
        (MaterialSense::Remove, [only]) if matches!(only.form, StageForm::Cylinder { .. }) => {
            if through {
                FeatureKind::ThroughHole
            } else {
                FeatureKind::BlindHole
            }
        }
        (MaterialSense::Remove, [entry, bore])
            if matches!(entry.form, StageForm::Cylinder { .. })
                && matches!(bore.form, StageForm::Cylinder { .. })
                && entry.form.entry_radius() > bore.form.entry_radius() + tol =>
        {
            FeatureKind::Counterbore
        }
        (MaterialSense::Remove, [entry, bore])
            if matches!(entry.form, StageForm::Cone { .. })
                && matches!(bore.form, StageForm::Cylinder { .. })
                && entry.form.entry_radius() > entry.form.exit_radius() + tol
                && entry.form.exit_radius() >= bore.form.entry_radius() - tol =>
        {
            FeatureKind::Countersink
        }
        (MaterialSense::Add, [only]) if matches!(only.form, StageForm::Cylinder { .. }) => {
            FeatureKind::Boss
        }
        _ => {
            return Ok(Err(format!(
                "{} stages that make no hole, counterbore, countersink or boss",
                ordered.len()
            )));
        }
    };
    let last = ordered.len() - 1;
    let radius_editability = |stage: &AxialStage, index: usize| match stage.form {
        StageForm::Cone { .. } => {
            Editability::NotEditable(NotEditableReason::ConeStage { stage: index })
        }
        StageForm::Cylinder { .. } if stage.faces.len() != 1 => {
            Editability::NotEditable(NotEditableReason::SplitStage {
                stage: index,
                faces: stage.faces.len(),
            })
        }
        StageForm::Cylinder { .. } => Editability::Editable,
    };
    let mut parameters = Vec::new();
    if ordered.len() == 1 {
        parameters.push(FeatureParameter {
            name: Parameter::Radius,
            value: ordered[0].form.entry_radius(),
            editable: radius_editability(&ordered[0], 0),
        });
    } else {
        for (index, stage) in ordered.iter().enumerate() {
            parameters.push(FeatureParameter {
                name: Parameter::StageRadius(index),
                value: stage.form.entry_radius(),
                editable: radius_editability(stage, index),
            });
            if index < last {
                parameters.push(FeatureParameter {
                    name: Parameter::StageDepth(index),
                    value: stage.depths[1],
                    editable: match stage.form {
                        StageForm::Cone { .. } => {
                            Editability::NotEditable(NotEditableReason::ConeStage { stage: index })
                        }
                        StageForm::Cylinder { .. } => Editability::Editable,
                    },
                });
            }
        }
    }
    if end_face.is_some() {
        parameters.push(FeatureParameter {
            name: if sense == MaterialSense::Add {
                Parameter::Height
            } else {
                Parameter::Depth
            },
            value: ordered[last].depths[1],
            editable: Editability::Editable,
        });
    }
    let volume = ordered
        .iter()
        .map(|stage| {
            let h = stage.depths[1] - stage.depths[0];
            let (a, b) = (stage.form.entry_radius(), stage.form.exit_radius());
            PI * h * (a * a + a * b + b * b) / 3.0
        })
        .sum();
    let probe = origin + direction * (0.5 * (ordered[0].depths[0] + ordered[0].depths[1]));
    let faces: Vec<FaceId> = members.into_iter().collect();
    Ok(Ok(FeatureReading {
        seed,
        kind,
        deletable: context.deletable(&faces),
        feature: Feature::Axial(AxialFeature {
            origin,
            direction,
            sense,
            through,
            stages: ordered,
            end_face,
            steps,
        }),
        faces,
        parameters,
        quality: FeatureQuality::Exact,
        volume: Some(volume),
        probe: Some(probe),
    }))
}

/// The axis of a cylinder or cone, or of a plane bounded by circles about
/// one line along its normal.
fn seed_axis(context: &Context<'_>, face: FaceId) -> Result<Option<Axis>, OperationsError> {
    let topo = context.topo;
    Ok(match topo.face(face)?.surface() {
        FaceSurface::Cylinder(c) => Some(Axis {
            origin: c.origin(),
            direction: positive(c.axis()),
        }),
        FaceSurface::Cone(c) => Some(Axis {
            origin: c.apex(),
            direction: positive(c.axis()),
        }),
        FaceSurface::Plane { normal, .. } => {
            let mut axis = None;
            for edge in face_edges(topo, face)? {
                let EdgeCurve::Circle(circle) = topo.edge(edge)?.curve() else {
                    return Ok(None);
                };
                if !parallel(circle.normal(), *normal) {
                    return Ok(None);
                }
                axis.get_or_insert_with(|| Axis {
                    origin: circle.center(),
                    direction: positive(*normal),
                });
            }
            axis
        }
        FaceSurface::Nurbs(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => None,
    })
}

/// What `face` is on `axis`, or `None` when it is not on it: a cylinder or
/// cone about the axis, or a plane square to it, whose curved edges are all
/// circles about the axis (and, on a plane, every edge).
fn piece(
    context: &Context<'_>,
    face: FaceId,
    axis: &Axis,
) -> Result<Option<Piece>, OperationsError> {
    let topo = context.topo;
    let tol = context.length_tol();
    let data = topo.face(face)?;
    let (found, lines) = match data.surface() {
        FaceSurface::Cylinder(c) => {
            if !parallel(c.axis(), axis.direction) || axis.distance(c.origin()) > tol {
                return Ok(None);
            }
            (Piece::Cylinder(c.radius()), true)
        }
        FaceSurface::Cone(c) => {
            if !parallel(c.axis(), axis.direction) || axis.distance(c.apex()) > tol {
                return Ok(None);
            }
            (Piece::Cone, true)
        }
        FaceSurface::Plane { .. } => {
            let Some(normal) = data.effective_plane_normal() else {
                return Ok(None);
            };
            if !parallel(normal, axis.direction) {
                return Ok(None);
            }
            (Piece::Plane, false)
        }
        FaceSurface::Nurbs(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => {
            return Ok(None);
        }
    };
    for edge in face_edges(topo, face)? {
        let ok = match topo.edge(edge)?.curve() {
            EdgeCurve::Line => lines,
            EdgeCurve::Circle(circle) => {
                parallel(circle.normal(), axis.direction) && axis.distance(circle.center()) <= tol
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => false,
        };
        if !ok {
            return Ok(None);
        }
    }
    Ok(Some(found))
}

/// The span along `axis` of a face's vertices.
fn span(context: &Context<'_>, face: FaceId, axis: &Axis) -> Result<[f64; 2], OperationsError> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for vertex in face_vertices(context.topo, face)? {
        let s = axis.coordinate(context.topo.vertex(vertex)?.point());
        lo = lo.min(s);
        hi = hi.max(s);
    }
    Ok([lo, hi])
}

/// The circles bounding a face: each one's level along `axis` and radius.
fn circles(
    context: &Context<'_>,
    face: FaceId,
    axis: &Axis,
) -> Result<Vec<(f64, f64)>, OperationsError> {
    let mut out = Vec::new();
    for edge in face_edges(context.topo, face)? {
        if let EdgeCurve::Circle(circle) = context.topo.edge(edge)?.curve() {
            out.push((axis.coordinate(circle.center()), circle.radius()));
        }
    }
    Ok(out)
}
