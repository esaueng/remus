//! Runs of a ridge fillet whose band has a closed form.
//!
//! The ball rolls on one face of each side at a time. While those two faces
//! are planes and the spine runs along their common straight edge, the band
//! is the planes' fillet cylinder. While they are a plane and a cylinder
//! standing square on it and the spine runs along the circle the two meet
//! in, the band is the torus the ball sweeps round the cylinder's axis.
//! Such a run is stored as that exact surface and only the rest of the band
//! is walked.
//!
//! A run can sit anywhere along the march, not only at its start. A block's
//! top edge rounded into a boss seam band after a larger round was made on
//! the block's next top edge (issue #2298) wraps the larger round's end and
//! runs down the block's vertical corner: its march starts down there, turns
//! round the larger round as a torus, runs along the top edge as a cylinder
//! and only then climbs onto the seam band. Walking all of that refit the
//! band's straight run, the cylinder it had before the larger round was
//! made, as part of one NURBS surface.

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::VertexId;

use super::Ridge;
use crate::BlendError;
use crate::builder_utils::add_certified_curve_edge;
use crate::section::CircSection;

/// Normals closer than this (as `1 − |cos|`) make a cylinder's axis square
/// to a plane.
pub(super) const SQUARE: f64 = 1e-9;
/// The least `|n · axis|` a cap may cut a run at: a flatter cut slides its
/// contacts too far to read.
pub(super) const MIN_ALONG: f64 = 1e-3;

/// The closed form of one run.
#[derive(Debug, Clone, Copy)]
pub(super) enum RunForm {
    /// The fillet cylinder of two planes.
    Cylinder {
        /// A point of the line the ball's centre runs along.
        origin: Point3,
        /// Unit direction of that line, along the march.
        axis: Vec3,
        radius: f64,
        /// Unit normals of side 0's and side 1's planes, from the ball's
        /// centre toward its contact: outward on a convex ridge, inward on a
        /// concave one, whose ball rolls in the air.
        normals: [Vec3; 2],
        /// A point of the planes' common line: the sharp edge rounded.
        edge_point: Point3,
    },
    /// The torus a ball touching a plane and a cylinder square to it sweeps
    /// round the cylinder's axis.
    Torus {
        /// The centre of the circle the ball's centre runs along.
        center: Point3,
        /// Unit axis of the cylinder.
        axis: Vec3,
        /// Radius of the circle the ball's centre runs along.
        major: f64,
        /// The ball's radius.
        minor: f64,
        /// The cylinder's radius.
        wall: f64,
        /// Which side rolls on the plane.
        plane_side: usize,
        /// The plane's outward unit normal.
        plane_normal: Vec3,
        /// Unit radial direction of the run's first section, and the unit
        /// direction round the axis the march turns in; they measure levels.
        reference: Vec3,
        turn: Vec3,
    },
}

/// One stretch of the band, sections `start..=end`: on a closed form, or
/// walked (`form` is `None`).
#[derive(Debug, Clone, Copy)]
pub(super) struct Piece {
    pub start: usize,
    pub end: usize,
    pub form: Option<RunForm>,
}

/// The band's pieces in march order: `runs` (in march order, apart), and
/// the walked stretches between and after them, over `count` sections.
pub(super) fn band_pieces(runs: &[ExactRun], count: usize) -> Vec<Piece> {
    let mut pieces = Vec::with_capacity(2 * runs.len() + 1);
    let mut at = 0;
    for run in runs {
        if run.start > at {
            pieces.push(Piece {
                start: at,
                end: run.start,
                form: None,
            });
        }
        pieces.push(Piece {
            start: run.start,
            end: run.end,
            form: Some(run.form),
        });
        at = run.end;
    }
    if at + 1 < count {
        pieces.push(Piece {
            start: at,
            end: count - 1,
            form: None,
        });
    }
    pieces
}

/// The shortest contact, as a fraction of the blend's size, that a piece of
/// the band may run along either side when its runs sit past the march's
/// start.
pub(super) const SHORT_PIECE: f64 = 0.05;

/// Whether `runs` leave a piece of the band whose contact on either side is
/// shorter than `min_length`.
pub(super) fn leaves_short_piece(
    runs: &[ExactRun],
    sections: &[CircSection],
    min_length: f64,
) -> bool {
    let contact = |section: &CircSection, k: usize| if k == 0 { section.p1 } else { section.p2 };
    band_pieces(runs, sections.len()).iter().any(|piece| {
        (0..2).any(|k| {
            sections[piece.start..=piece.end]
                .windows(2)
                .map(|pair| (contact(&pair[1], k) - contact(&pair[0], k)).length())
                .sum::<f64>()
                < min_length
        })
    })
}

/// How far, as a fraction of the step to the next station, the column a
/// walked piece gains beside an exact run is carried along the run
/// ([`RunForm::tangent_step`]).
pub(super) const TANGENT_STEP: f64 = 0.01;

/// The largest turn (radians) round a torus's axis of that column. The
/// carried column leaves the torus by about half the turn's square,
/// relative to its size: 5e-9 at most. That bounds the drift relative to
/// the torus only; [`SUPPORT_SHARE`] bounds it absolutely.
pub(super) const TANGENT_TURN: f64 = 1e-4;

/// The share of the linear tolerance a carried column's contact may lie off
/// the run's support it rolls on ([`RunForm::tangent_column`]). The contact
/// edge's pcurve on that support passes through the carried contact, so a
/// contact further off than its tolerance is not on the face it trims.
pub(super) const SUPPORT_SHARE: f64 = 0.1;

/// How many times the rounding of its coordinates (`f64::EPSILON` times
/// their size) a carried column's move must be. The move is the surface's
/// derivative across the shared circle; the rounding of the stored points
/// turns it by about their ratio. The G1 query's threshold, `1 − cos ≤
/// 1e-10`, is a turn of 1.4e-5, and a move 1e8 roundings long turns by
/// under 1.7e-8, about 1e-3 of it.
pub(super) const ROUNDING_HEADROOM: f64 = 1e8;

/// One run of sections, `start..=end`, on a closed form.
#[derive(Debug, Clone, Copy)]
pub(super) struct ExactRun {
    pub start: usize,
    pub end: usize,
    pub form: RunForm,
}

impl RunForm {
    const fn radius(&self) -> f64 {
        match self {
            Self::Cylinder { radius, .. } => *radius,
            Self::Torus { minor, .. } => *minor,
        }
    }

    /// The unit radial direction of `point` from a torus's axis.
    fn radial(center: Point3, axis: Vec3, point: Point3) -> Option<Vec3> {
        let offset = point - center;
        (offset - axis * offset.dot(axis)).normalize().ok()
    }

    /// The point of the centre locus nearest `point`.
    pub(super) fn project(&self, point: Point3) -> Option<Point3> {
        match *self {
            Self::Cylinder { origin, axis, .. } => Some(origin + axis * (point - origin).dot(axis)),
            Self::Torus {
                center,
                axis,
                major,
                ..
            } => Some(center + Self::radial(center, axis, point)? * major),
        }
    }

    /// The contacts, side 0's then side 1's, of the ball centred at
    /// `center` (on the centre locus).
    fn contacts(&self, center: Point3) -> Option<[Point3; 2]> {
        match *self {
            Self::Cylinder {
                radius, normals, ..
            } => Some([center + normals[0] * radius, center + normals[1] * radius]),
            Self::Torus {
                center: hub,
                axis,
                minor,
                wall,
                plane_side,
                plane_normal,
                ..
            } => {
                let on_plane = center + plane_normal * minor;
                let height = axis * (center - hub).dot(axis);
                let on_wall = hub + height + Self::radial(hub, axis, center)? * wall;
                Some(if plane_side == 0 {
                    [on_plane, on_wall]
                } else {
                    [on_wall, on_plane]
                })
            }
        }
    }

    /// The unit normal of the plane of the section centred at `center`.
    pub(super) fn section_normal(&self, center: Point3) -> Option<Vec3> {
        match *self {
            Self::Cylinder { axis, .. } => Some(axis),
            Self::Torus {
                center: hub, axis, ..
            } => axis
                .cross(Self::radial(hub, axis, center)?)
                .normalize()
                .ok(),
        }
    }

    /// The point of the sharp edge the run rounds, level with `center`.
    pub(super) fn corner(&self, center: Point3) -> Option<Point3> {
        match *self {
            Self::Cylinder {
                axis, edge_point, ..
            } => Some(edge_point + axis * (center - edge_point).dot(axis)),
            Self::Torus {
                center: hub,
                axis,
                minor,
                wall,
                plane_normal,
                ..
            } => Some(hub + plane_normal * minor + Self::radial(hub, axis, center)? * wall),
        }
    }

    /// How far along the run `point` lies, as a length: along the axis for
    /// a cylinder, along the centre circle for a torus.
    fn level(&self, point: Point3) -> f64 {
        match *self {
            Self::Cylinder { origin, axis, .. } => (point - origin).dot(axis),
            Self::Torus {
                center,
                axis,
                major,
                reference,
                turn,
                ..
            } => {
                let offset = point - center;
                let offset = offset - axis * offset.dot(axis);
                offset.dot(turn).atan2(offset.dot(reference)) * major
            }
        }
    }

    /// The point of the centre locus at `level`.
    fn at_level(&self, level: f64) -> Point3 {
        match *self {
            Self::Cylinder { origin, axis, .. } => origin + axis * level,
            Self::Torus {
                center,
                major,
                reference,
                turn,
                ..
            } => {
                let angle = level / major;
                center + (reference * angle.cos() + turn * angle.sin()) * major
            }
        }
    }

    /// Put `section` exactly on the form, level with its walked centre.
    pub(super) fn place(&self, section: &mut CircSection) -> bool {
        let Some(center) = self.project(section.center) else {
            return false;
        };
        let Some([p1, p2]) = self.contacts(center) else {
            return false;
        };
        section.center = center;
        section.p1 = p1;
        section.p2 = p2;
        section.radius = self.radius();
        true
    }

    /// Whether `section` lies on the form within `tolerance`, contacts
    /// included.
    fn near(&self, section: &CircSection, tolerance: f64) -> bool {
        let Some(center) = self.project(section.center) else {
            return false;
        };
        let Some([p1, p2]) = self.contacts(center) else {
            return false;
        };
        (section.radius - self.radius()).abs() <= tolerance
            && (section.center - center).length() <= tolerance
            && (section.p1 - p1).length() <= tolerance
            && (section.p2 - p2).length() <= tolerance
    }

    /// Whether `section` is one of the form's circles within `tolerance`:
    /// its centre on the centre locus and both contacts on the circle there.
    /// A contact may sit anywhere on that circle (a handover contact rests
    /// on its seam).
    pub(super) fn holds(&self, section: &CircSection, tolerance: f64) -> bool {
        let (Some(center), Some(normal)) = (
            self.project(section.center),
            self.section_normal(section.center),
        ) else {
            return false;
        };
        (section.center - center).length() <= tolerance
            && [section.p1, section.p2].iter().all(|&contact| {
                let offset = contact - center;
                offset.dot(normal).abs() <= tolerance
                    && (offset.length() - self.radius()).abs() <= tolerance
            })
    }

    /// Centre `section` level with its contact on side `k`, which rests on
    /// a seam, and put the other contact on the circle there; `false` when
    /// the contact is not on that circle.
    pub(super) fn settle(&self, section: &mut CircSection, handing: &[usize]) -> bool {
        let tolerance = remus_math::tolerance::Tolerance::new().linear;
        let contact =
            |section: &CircSection, k: usize| if k == 0 { section.p1 } else { section.p2 };
        let Some(&first) = handing.first() else {
            return true;
        };
        // The ball's centre is level with its contact along a cylinder's
        // axis, and at the contact's angle round a torus's.
        let Some(center) = self.project(contact(section, first)) else {
            return false;
        };
        let Some(normal) = self.section_normal(center) else {
            return false;
        };
        for &k in handing {
            let offset = contact(section, k) - center;
            if offset.dot(normal).abs() > tolerance
                || (offset.length() - self.radius()).abs() > tolerance
            {
                log::debug!(
                    "ridge chain: handover contact {k} is {} off an exact run's end circle",
                    (offset.length() - self.radius()).abs()
                );
                return false;
            }
        }
        let Some(placed) = self.contacts(center) else {
            return false;
        };
        section.center = center;
        if !handing.contains(&0) {
            section.p1 = placed[0];
        }
        if !handing.contains(&1) {
            section.p2 = placed[1];
        }
        true
    }

    /// The band's surface along the run.
    pub(super) fn surface(&self) -> Result<FaceSurface, BlendError> {
        Ok(match *self {
            Self::Cylinder {
                origin,
                axis,
                radius,
                ..
            } => FaceSurface::Cylinder(CylindricalSurface::new(origin, axis, radius)?),
            Self::Torus {
                center,
                axis,
                major,
                minor,
                ..
            } => FaceSurface::Torus(ToroidalSurface::with_axis(center, major, minor, axis)?),
        })
    }

    /// The direction the band's sections sweep along at `point`: a tangent
    /// of the band at every point of every one of its sections, across that
    /// section. It is the cylinder's axis, or for a torus the turn of
    /// `point` round the axis; either is affine in `point`, so it maps a
    /// section's rational arc onto its control points with the arc's
    /// weights (`walked_band`).
    pub(super) fn march_field(&self, point: Point3) -> Vec3 {
        match *self {
            Self::Cylinder { axis, .. } => axis,
            Self::Torus { center, axis, .. } => axis.cross(point - center),
        }
    }

    /// The step along [`Self::march_field`] that carries the section centred
    /// at `center` [`TANGENT_STEP`] of the way toward `toward`, measured
    /// along the field, and round a torus by at most [`TANGENT_TURN`]. `None`
    /// when the field does not run toward `toward` (within 60°) or the move
    /// would be shorter than ten times `linear`, which the mesh does not
    /// resolve: a walk whose next station is that close (a band wrapping a
    /// round barely larger than itself) keeps its chord.
    pub(super) fn tangent_step(&self, center: Point3, toward: Point3, linear: f64) -> Option<f64> {
        let field = self.march_field(center);
        let speed = field.length();
        let chord = toward - center;
        if speed <= 0.0 || !speed.is_finite() {
            return None;
        }
        let along = chord.dot(field) / speed;
        if along.abs() < 0.5 * chord.length() {
            return None;
        }
        let mut step = TANGENT_STEP * along / speed;
        if matches!(self, Self::Torus { .. }) {
            // The field's turn round the axis is the step itself.
            step = step.clamp(-TANGENT_TURN, TANGENT_TURN);
        }
        (step.abs() * speed >= 10.0 * linear).then_some(step)
    }

    /// How far the run's level advances from `from` to `to`, two points
    /// beside it: along the axis for a cylinder, and for a torus the angle
    /// (radians) round its axis, positive in the march's direction. NaN
    /// for a point on a torus's axis.
    pub(super) fn advance(&self, from: Point3, to: Point3) -> f64 {
        match *self {
            Self::Cylinder { axis, .. } => (to - from).dot(axis),
            Self::Torus {
                center,
                axis,
                reference,
                turn,
                ..
            } => {
                // `turn` follows the march round the axis, whichever way
                // the axis points.
                match (
                    Self::radial(center, axis, from),
                    Self::radial(center, axis, to),
                ) {
                    (Some(a), Some(b)) => reference.cross(turn).dot(a.cross(b)).atan2(a.dot(b)),
                    _ => f64::NAN,
                }
            }
        }
    }

    /// How far `point` lies off the support side `k` rolls on: a plane, or a
    /// torus's wall, the cylinder round its axis.
    pub(super) fn support_offset(&self, k: usize, point: Point3) -> f64 {
        match *self {
            Self::Cylinder {
                normals,
                edge_point,
                ..
            } => (point - edge_point).dot(normals[k]).abs(),
            Self::Torus {
                center,
                axis,
                minor,
                wall,
                plane_side,
                plane_normal,
                ..
            } => {
                if k == plane_side {
                    (point - (center + plane_normal * minor))
                        .dot(plane_normal)
                        .abs()
                } else {
                    let offset = point - center;
                    ((offset - axis * offset.dot(axis)).length() - wall).abs()
                }
            }
        }
    }

    /// The control `column` (start, apex, end, with weights) of the section
    /// centred at `center`, carried along [`Self::march_field`] by
    /// [`Self::tangent_step`] toward the next station's column `next`,
    /// centred at `next_center`. `None` keeps the chord to `next`:
    ///
    /// - when the step is `None`;
    /// - when a carried contact lies more than [`SUPPORT_SHARE`] of
    ///   `linear` off the support it rolls on, after the step is halved
    ///   down to the shortest move [`Self::tangent_step`] accepts;
    /// - when a carried contact does not move strictly toward its next
    ///   station's contact (within 60° of it) and less than halfway there,
    ///   measured along that chord: a contact that moves less, or turns
    ///   back, while the centre moves on would double the trimmed boundary
    ///   back on itself;
    /// - when a point's move is shorter than [`ROUNDING_HEADROOM`] times
    ///   the rounding of its coordinates, which would turn the surface's
    ///   derivative across the circle beyond the G1 query's threshold.
    ///
    /// These checks only size the step and turn down what they can judge
    /// cheaply, before a band is built. A column they pass is kept only if
    /// the band built with it passes `join_certificate::certify`.
    pub(super) fn tangent_column(
        &self,
        column: &[(Point3, f64); 3],
        center: Point3,
        next: &[(Point3, f64); 3],
        next_center: Point3,
        linear: f64,
    ) -> Option<[(Point3, f64); 3]> {
        let mut step = self.tangent_step(center, next_center, linear)?;
        let speed = self.march_field(center).length();
        let carried = |step: f64| {
            column.map(|(point, weight)| (point + self.march_field(point) * step, weight))
        };
        let off_support = |moved: &[(Point3, f64); 3]| {
            (0..2).any(|k| self.support_offset(k, moved[2 * k].0) > SUPPORT_SHARE * linear)
        };
        let mut moved = carried(step);
        while off_support(&moved) {
            step *= 0.5;
            if step.abs() * speed < 10.0 * linear {
                return None;
            }
            moved = carried(step);
        }
        for row in [0, 2] {
            let chord = next[row].0 - column[row].0;
            let carry = moved[row].0 - column[row].0;
            let along = carry.dot(chord);
            if !(along > 0.0
                && along >= 0.5 * carry.length() * chord.length()
                && along < 0.5 * chord.length_squared())
            {
                return None;
            }
        }
        let size = |point: Point3| point.0.iter().fold(0.0_f64, |size, x| size.max(x.abs()));
        for (&(from, _), &(to, _)) in column.iter().zip(&moved) {
            let rounding = f64::EPSILON * size(from).max(size(to));
            if (to - from).length() < ROUNDING_HEADROOM * rounding {
                return None;
            }
        }
        Some(moved)
    }

    /// A cylinder run's band cut by the plane `normal · x = offset` across
    /// it, where that plane is not square to the run: the section's two
    /// contacts slid along their rulings onto the plane, side 0's then side
    /// 1's, and the ellipse the plane cuts from the band's cylinder. `None`
    /// for a torus run, or a plane square to the run or along it.
    pub(super) fn oblique_cut(
        &self,
        (normal, offset): (Vec3, f64),
        section: &CircSection,
    ) -> Option<([Point3; 2], Ellipse3D)> {
        let Self::Cylinder {
            origin,
            axis,
            radius,
            ..
        } = *self
        else {
            return None;
        };
        let normal = normal.normalize().ok()?;
        let along = normal.dot(axis);
        if 1.0 - along.abs() <= SQUARE || along.abs() < MIN_ALONG {
            return None;
        }
        let at = |point: Point3| Vec3::new(point.x(), point.y(), point.z());
        let onto = |point: Point3| point + axis * ((offset - normal.dot(at(point))) / along);
        let contacts = [onto(section.p1), onto(section.p2)];
        let minor = axis.cross(normal).normalize().ok()?;
        let major = minor.cross(normal);
        let ellipse = Ellipse3D::with_axes(
            onto(origin),
            normal,
            radius / along.abs(),
            radius,
            major,
            minor,
        )
        .ok()?;
        Some((contacts, ellipse))
    }

    /// The contact edge on side `k` from `from` to `to`, passing `through`
    /// (a contact of the run between them).
    pub(super) fn contact_edge(
        &self,
        topo: &mut Topology,
        k: usize,
        from: VertexId,
        to: VertexId,
        through: Point3,
    ) -> Result<EdgeId, BlendError> {
        match *self {
            // Both sides roll on planes: the contacts are straight.
            Self::Cylinder { .. } => Ok(topo.add_edge(Edge::new(from, to, EdgeCurve::Line))),
            Self::Torus {
                center,
                axis,
                major,
                minor,
                wall,
                plane_side,
                plane_normal,
                ..
            } => {
                let (hub, radius) = if k == plane_side {
                    (center + plane_normal * minor, major)
                } else {
                    (center, wall)
                };
                contact_arc(topo, from, to, hub, axis, radius, through)
            }
        }
    }
}

/// An arc of the circle about `axis` through `hub` from `from` to `to`, the
/// way that passes `through`.
fn contact_arc(
    topo: &mut Topology,
    from: VertexId,
    to: VertexId,
    hub: Point3,
    axis: Vec3,
    radius: f64,
    through: Point3,
) -> Result<EdgeId, BlendError> {
    use remus_math::traits::ParametricCurve;
    const TAU: f64 = std::f64::consts::TAU;
    let (start, end) = (topo.vertex(from)?.point(), topo.vertex(to)?.point());
    let mut best: Option<(f64, Circle3D, f64, f64)> = None;
    for normal in [axis, -axis] {
        let circle = Circle3D::new(hub, normal, radius)?;
        let a0 = circle.project(start);
        let delta = (circle.project(end) - a0).rem_euclid(TAU);
        let miss = (ParametricCurve::evaluate(&circle, a0 + delta / 2.0) - through).length();
        if best.as_ref().is_none_or(|(closest, ..)| miss < *closest) {
            best = Some((miss, circle, a0, delta));
        }
    }
    let (_, circle, a0, delta) = best.ok_or(BlendError::Math(remus_math::MathError::EmptyInput))?;
    add_certified_curve_edge(topo, from, to, EdgeCurve::Circle(circle), (a0, a0 + delta))
}

/// A plane face's outward unit normal and offset (`normal · x = offset`).
fn oriented_plane(topo: &Topology, face: FaceId) -> Result<Option<(Vec3, f64)>, BlendError> {
    let face = topo.face(face)?;
    let FaceSurface::Plane { normal, d } = face.surface() else {
        return Ok(None);
    };
    let (Ok(unit), scale) = (normal.normalize(), normal.length()) else {
        return Ok(None);
    };
    let d = d / scale;
    Ok(Some(if face.is_reversed() {
        (-unit, -d)
    } else {
        (unit, d)
    }))
}

/// The cylinder two planes are filleted on, when the ball touches both, and
/// the levels of the spine's straight edge on their common line that carries
/// `start`.
#[allow(clippy::too_many_arguments)]
fn cylinder_run(
    topo: &Topology,
    faces: [FaceId; 2],
    concave: bool,
    spine_edges: &[EdgeId],
    sections: &[CircSection],
    start: usize,
    radius: f64,
    tolerance: f64,
) -> Result<Option<(RunForm, f64, f64)>, BlendError> {
    let (Some((n0, d0)), Some((n1, d1))) = (
        oriented_plane(topo, faces[0])?,
        oriented_plane(topo, faces[1])?,
    ) else {
        return Ok(None);
    };
    let cross = n0.cross(n1);
    let sin_squared = cross.length_squared();
    if sin_squared < 1e-12 {
        return Ok(None);
    }
    // The point of the line `n0·x = h0, n1·x = h1` closest to the origin.
    let line_point = |h0: f64, h1: f64| {
        Point3::new(0.0, 0.0, 0.0)
            + (n1.cross(cross) * h0 + cross.cross(n0) * h1) * (1.0 / sin_squared)
    };
    let mut axis = cross * (1.0 / sin_squared.sqrt());
    if (sections[start + 1].center - sections[start].center).dot(axis) < 0.0 {
        axis = -axis;
    }
    // A convex ball's centre lies `radius` inside both planes, a concave
    // one's `radius` outside them.
    let (inset, toward) = if concave {
        (-radius, -1.0)
    } else {
        (radius, 1.0)
    };
    let form = RunForm::Cylinder {
        origin: line_point(d0 - inset, d1 - inset),
        axis,
        radius,
        normals: [n0 * toward, n1 * toward],
        edge_point: line_point(d0, d1),
    };
    let here = form.level(sections[start].center);
    for &edge in spine_edges {
        let data = topo.edge(edge)?;
        if !matches!(data.curve(), EdgeCurve::Line) {
            continue;
        }
        let ends = [
            topo.vertex(data.start())?.point(),
            topo.vertex(data.end())?.point(),
        ];
        let mut on_line = true;
        for point in ends {
            let Some(corner) = form.corner(point) else {
                return Ok(None);
            };
            on_line &= (corner - point).length() <= tolerance;
        }
        if !on_line {
            continue;
        }
        let (a, b) = (form.level(ends[0]), form.level(ends[1]));
        let (low, high) = (a.min(b), a.max(b));
        if here >= low - tolerance && here < high - tolerance {
            return Ok(Some((form, low, high)));
        }
    }
    Ok(None)
}

/// The torus a ball touching a plane and a cylinder square to it sweeps,
/// and the levels of the spine's arc of their circle that carries `start`.
#[allow(clippy::too_many_arguments)]
fn torus_run(
    topo: &Topology,
    faces: [FaceId; 2],
    spine_edges: &[EdgeId],
    sections: &[CircSection],
    start: usize,
    radius: f64,
    tolerance: f64,
) -> Result<Option<(RunForm, f64, f64)>, BlendError> {
    let mut plane = None;
    let mut wall = None;
    for (k, &face) in faces.iter().enumerate() {
        match topo.face(face)?.surface() {
            FaceSurface::Plane { .. } => plane = Some((k, oriented_plane(topo, face)?)),
            FaceSurface::Cylinder(cylinder) => wall = Some(cylinder.clone()),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return Ok(None),
        }
    }
    let (Some((plane_side, Some((normal, offset)))), Some(cylinder)) = (plane, wall) else {
        return Ok(None);
    };
    let axis = cylinder.axis();
    let along = axis.dot(normal);
    if 1.0 - along.abs() > SQUARE {
        return Ok(None);
    }
    let origin = cylinder.origin();
    let origin_offset = normal.dot(origin - Point3::new(0.0, 0.0, 0.0));
    let foot = origin + axis * ((offset - origin_offset) / along);
    // A convex ball's centre lies `radius` inside the plane.
    let center = foot - normal * radius;
    let first = sections[start].center;
    let Some(reference) = RunForm::radial(center, axis, first) else {
        return Ok(None);
    };
    let measured = {
        let offset = first - center;
        (offset - axis * offset.dot(axis)).length()
    };
    // The ball touches the wall from inside it or from outside.
    let wall_radius = cylinder.radius();
    let major = [wall_radius - radius, wall_radius + radius]
        .into_iter()
        .min_by(|a, b| (a - measured).abs().total_cmp(&(b - measured).abs()))
        .unwrap_or(measured);
    if major <= tolerance || (major - measured).abs() > tolerance {
        return Ok(None);
    }
    let Ok(mut turn) = axis.cross(reference).normalize() else {
        return Ok(None);
    };
    if (sections[start + 1].center - first).dot(turn) < 0.0 {
        turn = -turn;
    }
    let form = RunForm::Torus {
        center,
        axis,
        major,
        minor: radius,
        wall: wall_radius,
        plane_side,
        plane_normal: normal,
        reference,
        turn,
    };
    let here = form.level(first);
    for &edge in spine_edges {
        let data = topo.edge(edge)?;
        let EdgeCurve::Circle(circle) = data.curve() else {
            continue;
        };
        if (circle.center() - foot).length() > tolerance
            || (circle.radius() - wall_radius).abs() > tolerance
            || 1.0 - circle.normal().dot(axis).abs() > SQUARE
        {
            continue;
        }
        let (a, b) = (
            form.level(topo.vertex(data.start())?.point()),
            form.level(topo.vertex(data.end())?.point()),
        );
        let (low, high) = (a.min(b), a.max(b));
        if here >= low - tolerance && here < high - tolerance {
            return Ok(Some((form, low, high)));
        }
    }
    Ok(None)
}

/// The exact runs of a fillet march, in march order.
///
/// A run starts where the march does or where a side hands over to its next
/// face, while the ball touches two planes along their common straight edge
/// or, on a convex ridge, a plane and a cylinder square to it along their
/// circle. It ends where either side next hands over or where the spine
/// leaves that edge, whichever comes first; when no station lands on the
/// edge's end, one is inserted there and `switches` shifted past it. Every
/// section of a run must lie on its form within `tolerance` (a run that
/// leaves the form before then is not one), and a run never reaches the
/// march's last section. With `from_start_only`, only a run that starts the
/// march is looked for. The caller puts the sections exactly on the forms.
///
/// A concave ridge has a run only with `concave_start` (a leaning upright
/// that its oblique cap cuts), and then only a cylinder run that starts the
/// march; every other concave march is walked throughout, as before.
///
/// # Errors
///
/// Topology read errors.
#[allow(clippy::too_many_arguments)]
pub(super) fn find(
    topo: &Topology,
    ridge: &Ridge,
    spine_edges: &[EdgeId],
    switches: &mut [Vec<usize>; 2],
    sections: &mut Vec<CircSection>,
    radius: f64,
    tolerance: f64,
    from_start_only: bool,
    concave_start: bool,
) -> Result<Vec<ExactRun>, BlendError> {
    let mut runs = Vec::new();
    if ridge.concave && !concave_start {
        return Ok(runs);
    }
    let start_only = from_start_only || ridge.concave;
    let mut cursor = 0;
    while cursor + 2 < sections.len() && !(start_only && cursor > 0) {
        let next = switches
            .iter()
            .flatten()
            .copied()
            .filter(|&at| at > cursor)
            .min()
            .unwrap_or(sections.len() - 1);
        // Each side's face from `cursor` on: past every handover at or
        // before it.
        let face =
            |k: usize| ridge.sides[k].faces[switches[k].iter().filter(|&&at| at <= cursor).count()];
        let faces = [face(0), face(1)];
        let found = match cylinder_run(
            topo,
            faces,
            ridge.concave,
            spine_edges,
            sections,
            cursor,
            radius,
            tolerance,
        )? {
            Some(found) => Some(found),
            // Only a convex ridge has its torus runs here.
            None if ridge.concave => None,
            None => torus_run(
                topo,
                faces,
                spine_edges,
                sections,
                cursor,
                radius,
                tolerance,
            )?,
        };
        let Some((form, _, edge_end)) = found else {
            cursor = next;
            continue;
        };
        match extend(form, edge_end, cursor, next, switches, sections, tolerance) {
            Some(end) => {
                runs.push(ExactRun {
                    start: cursor,
                    end,
                    form,
                });
                cursor = end;
            }
            None => cursor = next,
        }
    }
    Ok(runs)
}

/// The last section of the run of `form` from `start`, up to `limit` or the
/// end of the spine edge carrying it (at level `edge_end`), inserting a
/// section there when none lands on it; `None` when the march leaves the
/// form first.
fn extend(
    form: RunForm,
    edge_end: f64,
    start: usize,
    limit: usize,
    switches: &mut [Vec<usize>; 2],
    sections: &mut Vec<CircSection>,
    tolerance: f64,
) -> Option<usize> {
    if !form.near(&sections[start], tolerance) {
        return None;
    }
    let level = |section: &CircSection| form.level(section.center);
    let mut end = start;
    while end < limit
        && level(&sections[end + 1]) <= edge_end + tolerance
        && form.near(&sections[end + 1], tolerance)
    {
        end += 1;
    }
    if end < limit && (level(&sections[end]) - edge_end).abs() > tolerance {
        // The next station is past the edge's end: a section of its own
        // there, unless the march left the form before it.
        if level(&sections[end + 1]) <= edge_end {
            return None;
        }
        let (before, after) = (&sections[end], &sections[end + 1]);
        let fraction = (edge_end - level(before)) / (level(after) - level(before));
        let mut section = CircSection {
            center: form.at_level(edge_end),
            t: fraction.mul_add(after.t - before.t, before.t),
            ..before.clone()
        };
        if !form.place(&mut section) {
            return None;
        }
        end += 1;
        sections.insert(end, section);
        for at in switches.iter_mut().flatten() {
            if *at >= end {
                *at += 1;
            }
        }
    }
    (end > start && end + 1 < sections.len()).then_some(end)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;

    fn section(center: Point3) -> CircSection {
        CircSection {
            p1: center,
            p2: center,
            center,
            radius: 0.0,
            uv1: (0.0, 0.0),
            uv2: (0.0, 0.0),
            t: 0.0,
        }
    }

    #[test]
    fn pieces_cover_the_band_between_and_after_the_runs() {
        let form = RunForm::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 1.0,
            normals: [Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)],
            edge_point: Point3::new(0.0, -1.0, 1.0),
        };
        let run = |start, end| ExactRun { start, end, form };
        let spans = |pieces: Vec<Piece>| -> Vec<(usize, usize, bool)> {
            pieces
                .iter()
                .map(|piece| (piece.start, piece.end, piece.form.is_some()))
                .collect()
        };
        assert_eq!(
            spans(band_pieces(&[run(0, 3), run(5, 9)], 12)),
            vec![(0, 3, true), (3, 5, false), (5, 9, true), (9, 11, false)]
        );
        // Runs that meet leave no walked piece between them.
        assert_eq!(
            spans(band_pieces(&[run(2, 4), run(4, 7)], 9)),
            vec![(0, 2, false), (2, 4, true), (4, 7, true), (7, 8, false)]
        );
        assert_eq!(spans(band_pieces(&[], 5)), vec![(0, 4, false)]);
    }

    #[test]
    fn a_sliver_between_runs_is_a_short_piece() {
        let form = RunForm::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 1.0,
            normals: [Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)],
            edge_point: Point3::new(0.0, -1.0, 1.0),
        };
        let run = |start, end| ExactRun { start, end, form };
        let sections: Vec<CircSection> = [0.0, 1.0, 1.01, 3.0, 4.0]
            .iter()
            .map(|&x| section(Point3::new(x, 0.0, 0.0)))
            .collect();
        // The walked piece between the runs runs 0.01 along both sides.
        let runs = [run(0, 1), run(2, 3)];
        assert!(leaves_short_piece(&runs, &sections, 0.1));
        assert!(!leaves_short_piece(&runs, &sections, 0.005));
        // Without the second run the walk on from the first is 3 long.
        assert!(!leaves_short_piece(&[run(0, 1)], &sections, 0.1));
    }

    /// A ball of radius 2 inside a convex R4 round standing square on the
    /// plane `y = 0` (outward normal −y), round its axis along +y through
    /// `(26, ·, 14)`: a horn torus of major radius 2.
    fn horn() -> RunForm {
        let axis = Vec3::new(0.0, 1.0, 0.0);
        let center = Point3::new(26.0, 2.0, 14.0);
        let reference = Vec3::new(1.0, 0.0, 0.0);
        RunForm::Torus {
            center,
            axis,
            major: 2.0,
            minor: 2.0,
            wall: 4.0,
            plane_side: 0,
            plane_normal: Vec3::new(0.0, -1.0, 0.0),
            reference,
            turn: axis.cross(reference).normalize().unwrap(),
        }
    }

    #[test]
    fn torus_sections_touch_the_plane_and_the_wall() {
        let form = horn();
        for angle in [0.0f64, 0.3, 0.9, std::f64::consts::FRAC_PI_2] {
            let at = form.at_level(angle * 2.0);
            assert!((form.level(at) - angle * 2.0).abs() < 1e-12);
            // A walked section a little off the form is put exactly on it.
            let mut placed = section(at + Vec3::new(0.0, 1e-6, 1e-6));
            assert!(form.place(&mut placed));
            assert!(form.holds(&placed, 1e-12));
            let radial = (placed.center - Point3::new(26.0, 2.0, 14.0)) * 0.5;
            // On the plane, one radius out of the ball's centre.
            assert!(placed.p1.y().abs() < 1e-12);
            assert!(((placed.p1 - placed.center).length() - 2.0).abs() < 1e-12);
            // On the R4 wall, at the ball's height.
            let wall = placed.p2 - Point3::new(26.0, placed.p2.y(), 14.0);
            assert!((wall.length() - 4.0).abs() < 1e-12);
            assert!((placed.p2.y() - 2.0).abs() < 1e-12);
            assert!((wall.normalize().unwrap() - radial).length() < 1e-9);
            // The sharp edge the run rounds: the wall's circle on the plane.
            let corner = form.corner(placed.center).unwrap();
            assert!(corner.y().abs() < 1e-12);
            assert!(((corner - Point3::new(26.0, 0.0, 14.0)).length() - 4.0).abs() < 1e-12);
        }
    }

    /// The fillet cylinder of the planes `y = −1` and `z = 1` (outward
    /// normals −y and +z), its centre line the x axis.
    fn straight() -> RunForm {
        RunForm::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 1.0,
            normals: [Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)],
            edge_point: Point3::new(0.0, -1.0, 1.0),
        }
    }

    /// `form`'s section level with `center`, then moved by `drift` (a
    /// walked section turning off the run).
    fn walked(form: &RunForm, center: Point3, drift: Vec3) -> CircSection {
        let mut placed = section(center);
        assert!(form.place(&mut placed));
        placed.p1 = placed.p1 + drift;
        placed.p2 = placed.p2 + drift;
        placed.center = placed.center + drift;
        placed
    }

    /// The faces `form` rolls on, side 0's then side 1's: its two planes,
    /// or its plane and its wall.
    fn own_supports(form: &RunForm) -> [FaceSurface; 2] {
        let plane = |normal: Vec3, through: Point3| FaceSurface::Plane {
            normal,
            d: (through - Point3::new(0.0, 0.0, 0.0)).dot(normal),
        };
        match *form {
            RunForm::Cylinder {
                normals,
                edge_point,
                ..
            } => normals.map(|normal| plane(normal, edge_point)),
            RunForm::Torus {
                center,
                axis,
                minor,
                wall,
                plane_side,
                plane_normal,
                ..
            } => {
                let on_plane = plane(plane_normal, center + plane_normal * minor);
                let on_wall =
                    FaceSurface::Cylinder(CylindricalSurface::new(center, axis, wall).unwrap());
                if plane_side == 0 {
                    [on_plane, on_wall]
                } else {
                    [on_wall, on_plane]
                }
            }
        }
    }

    /// [`super::super::walked_band`] of `span`, meeting `form` at the ends
    /// `at` marks, each side trimming the face it rolls on there.
    fn band_beside(
        span: &[CircSection],
        form: &RunForm,
        at: [bool; 2],
        linear: f64,
    ) -> Result<Option<super::super::MeetingBand>, BlendError> {
        band_on(span, form, at, &own_supports(form), linear)
    }

    /// [`band_beside`], with each side trimming `supports` instead.
    fn band_on(
        span: &[CircSection],
        form: &RunForm,
        at: [bool; 2],
        supports: &[FaceSurface; 2],
        linear: f64,
    ) -> Result<Option<super::super::MeetingBand>, BlendError> {
        let join = super::super::Join {
            form,
            supports: [&supports[0], &supports[1]],
        };
        super::super::walked_band(span, at.map(|meets| meets.then_some(join)), linear)
    }

    /// The largest angle (radians) between `surface`'s normal at `v` and
    /// `normal_at` of the point there, over its sections' arc.
    fn worst_turn(
        surface: &remus_math::nurbs::surface::NurbsSurface,
        v: f64,
        normal_at: impl Fn(Point3) -> Vec3,
    ) -> f64 {
        [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]
            .iter()
            .map(|&u| {
                let normal = surface.normal(u, v).unwrap();
                let exact = normal_at(surface.evaluate(u, v)).normalize().unwrap();
                normal.cross(exact).length()
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn a_walked_piece_leaves_a_cylinder_run_along_it() {
        let form = straight();
        // The run ends at x = 0; the walk turns off it after that.
        let span = [
            walked(&form, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)),
            walked(
                &form,
                Point3::new(0.5, 0.0, 0.0),
                Vec3::new(0.0, 0.01, 0.02),
            ),
            walked(
                &form,
                Point3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.04, 0.08),
            ),
        ];
        let radial = |point: Point3| Vec3::new(0.0, point.y(), point.z());
        let linear = crate::walker::approximate_blend_surface_linear_v(&span).unwrap();
        // The chord to the next station creases against the cylinder.
        assert!(worst_turn(&linear, 0.0, radial) > 1e-3);
        let band = band_beside(&span, &form, [true, false], 1e-7)
            .unwrap()
            .unwrap();
        assert_eq!((band.lead, band.columns), (1, 4));
        assert_eq!(
            [0, 1, 2].map(|local| band.station(local).to_bits()),
            [0.0_f64, 2.0 / 3.0, 1.0].map(f64::to_bits)
        );
        // G1 at the shared circle, contacts included.
        assert!(worst_turn(&band.surface, 0.0, radial) < 1e-12);
        // The carried column is the cylinder's own section, a hundredth of
        // the way to the next station, its contacts on the run's planes.
        let rows = band.surface.control_points();
        assert!((rows[0][1] - Point3::new(0.005, -1.0, 0.0)).length() < 1e-15);
        assert!((rows[2][1] - Point3::new(0.005, 0.0, 1.0)).length() < 1e-15);
        assert_eq!(
            band.surface.weights()[1][1].to_bits(),
            band.surface.weights()[1][0].to_bits()
        );
        // The contacts are the surface's boundary rows, through every
        // section at its station.
        for (local, section) in span.iter().enumerate() {
            let at = band.station(local);
            assert!((band.contacts[0].evaluate(at) - section.p1).length() < 1e-15);
            assert!((band.contacts[1].evaluate(at) - section.p2).length() < 1e-15);
        }
        // Without an exact neighbour the piece is built as before.
        assert!(
            band_beside(&span, &form, [false, false], 1e-7)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn a_walked_piece_reaches_a_torus_run_along_it() {
        let form = horn();
        let hub = Point3::new(26.0, 2.0, 14.0);
        let axis = Vec3::new(0.0, 1.0, 0.0);
        // The walk arrives at the run, which starts a quarter turn round.
        let on = |level: f64| form.at_level(level);
        let span = [
            walked(&form, on(2.2), Vec3::new(0.03, -0.01, 0.05)),
            walked(&form, on(2.6), Vec3::new(0.0, 0.0, 0.01)),
            walked(&form, on(3.0), Vec3::new(0.0, 0.0, 0.0)),
        ];
        // The torus's outward normal: away from the tube's centre circle.
        let tube = |point: Point3| {
            let offset = point - hub;
            let radial = (offset - axis * offset.dot(axis)).normalize().unwrap();
            point - (hub + radial * 2.0)
        };
        let band = band_beside(&span, &form, [false, true], 1e-7)
            .unwrap()
            .unwrap();
        assert_eq!((band.lead, band.columns), (0, 4));
        assert_eq!(
            [0, 1, 2].map(|local| band.station(local).to_bits()),
            [0.0_f64, 1.0 / 3.0, 1.0].map(f64::to_bits)
        );
        for (local, section) in span.iter().enumerate() {
            let at = band.station(local);
            assert!((band.contacts[0].evaluate(at) - section.p1).length() < 1e-14);
            assert!((band.contacts[1].evaluate(at) - section.p2).length() < 1e-14);
            assert!((band.surface.evaluate(0.0, at) - section.p1).length() < 1e-14);
        }
        // The last span is 2e-4 long beside coordinates near 30, so its
        // derivative carries their rounding (3.5e-12 measured).
        let turn = worst_turn(&band.surface, 1.0, tube);
        assert!(turn < 1e-10, "{turn}");
        // The carried column turns 1e-4 round the axis at most, so its
        // contacts stay within 1e-8 of the plane and the wall.
        let rows = band.surface.control_points();
        let plane_contact = rows[0][2];
        assert!(plane_contact.y().abs() < 1e-12);
        let wall_contact = rows[2][2] - hub;
        let wall = wall_contact - axis * wall_contact.dot(axis);
        assert!((wall.length() - 4.0).abs() < 1e-7);
        assert!((rows[2][2] - rows[2][3]).length() > 1e-5);
    }

    /// The G1 query's threshold, `1 − cos ≤ 1e-10`, as the sine of the
    /// angle [`worst_turn`] measures.
    const G1_TURN: f64 = 1.414_213_562e-5;

    /// Whether each contact row of `surface` runs on through its columns,
    /// never turning back on itself.
    fn contacts_run_on(surface: &remus_math::nurbs::surface::NurbsSurface) -> bool {
        let rows = surface.control_points();
        [0, 2].iter().all(|&row| {
            rows[row]
                .windows(3)
                .all(|three| (three[1] - three[0]).dot(three[2] - three[1]) > 0.0)
        })
    }

    #[test]
    fn a_contact_that_lags_its_centre_keeps_the_chord() {
        // Review of #2301: the next centre is 0.001 along the cylinder, but
        // its arc tilts 0.057° back round y, so the contact on `z = 1` moves
        // only 5e-6. A column carried 1e-5 would put the contact past it.
        let form = straight();
        let tilt = (0.001 - 5e-6_f64).asin();
        let tilted = |x: f64, turn: f64| {
            let mut section = walked(&form, Point3::new(x, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
            section.p2 = section.center + Vec3::new(-turn.sin(), 0.0, turn.cos());
            section
        };
        let span = [
            tilted(0.0, 0.0),
            tilted(0.001, tilt),
            tilted(0.002, 2.0 * tilt),
        ];
        assert!((span[1].p2 - Point3::new(5e-6, 0.0, 1.0)).length() < 1e-6);
        let column = |section: &CircSection| {
            let (start, apex, end, weight) = crate::walker::section_arc(section);
            [(start, 1.0), (apex, weight), (end, 1.0)]
        };
        // The centre alone would take the step.
        assert!(
            form.tangent_step(span[0].center, span[1].center, 1e-7)
                .is_some()
        );
        assert!(
            form.tangent_column(
                &column(&span[0]),
                span[0].center,
                &column(&span[1]),
                span[1].center,
                1e-7
            )
            .is_none()
        );
        let band = band_beside(&span, &form, [true, false], 1e-7).unwrap();
        if let Some(band) = band {
            assert!(contacts_run_on(&band.surface));
        }
    }

    #[test]
    fn a_column_round_a_wide_torus_stays_on_its_wall() {
        // Review of #2301: round a wall of radius 1000 a 1e-4 turn leaves the
        // carried wall contact 1000 · 1e-8 / 2 = 5e-6 off it, fifty times the
        // linear tolerance.
        let axis = Vec3::new(0.0, 1.0, 0.0);
        let hub = Point3::new(0.0, 2.0, 0.0);
        let reference = Vec3::new(1.0, 0.0, 0.0);
        let form = RunForm::Torus {
            center: hub,
            axis,
            major: 998.0,
            minor: 2.0,
            wall: 1000.0,
            plane_side: 0,
            plane_normal: Vec3::new(0.0, -1.0, 0.0),
            reference,
            turn: axis.cross(reference).normalize().unwrap(),
        };
        // Stations 20 apart along the centre circle, so the hundredth of
        // the way is a 2e-4 turn, capped at 1e-4.
        let on = |level: f64| form.at_level(level);
        let span = [
            walked(&form, on(0.0), Vec3::new(0.0, 0.0, 0.0)),
            walked(&form, on(20.0), Vec3::new(0.0, 0.0, 0.05)),
            walked(&form, on(40.0), Vec3::new(0.0, 0.0, 0.2)),
        ];
        let linear = 1e-7;
        // The step is halved until the wall contact is on the wall, so the
        // join keeps its column.
        let band = band_beside(&span, &form, [true, false], linear)
            .unwrap()
            .expect("a column on the wall");
        assert_eq!(band.lead, 1);
        let rows = band.surface.control_points();
        let carried_plane = rows[0][1];
        let carried_wall = rows[2][1] - hub;
        let radial = carried_wall - axis * carried_wall.dot(axis);
        assert!(carried_plane.y().abs() <= SUPPORT_SHARE * linear);
        let off = (radial.length() - 1000.0).abs();
        assert!(off <= SUPPORT_SHARE * linear, "{off}");
        assert!(contacts_run_on(&band.surface));
        // Still G1 against the torus at the shared circle.
        let tube = |point: Point3| {
            let offset = point - hub;
            let radial = (offset - axis * offset.dot(axis)).normalize().unwrap();
            point - (hub + radial * 998.0)
        };
        let turn = worst_turn(&band.surface, 0.0, tube);
        assert!(turn < 1e-3 * G1_TURN, "{turn}");
    }

    #[test]
    fn a_column_lost_in_the_rounding_keeps_the_chord() {
        // Review of #2301: a cylinder along (0.6, 0.8, 0) far out, stations
        // 1.0997e-4 apart, so the carried column moves 1.0997e-6. Near
        // 1e8 its stored increments are tens of ulps and turn the band's
        // normal by about 0.11°. At 1e7 the support check passes (the
        // contacts' own rounding is under 1e-9), so only the rounding gate
        // keeps the chord.
        for far in [1e7, 1e8] {
            let axis = Vec3::new(0.6, 0.8, 0.0);
            let origin = Point3::new(far, far, 0.0);
            let normals = [Vec3::new(0.0, 0.0, 1.0), Vec3::new(-0.8, 0.6, 0.0)];
            let form = RunForm::Cylinder {
                origin,
                axis,
                radius: 1.0,
                normals,
                edge_point: origin + normals[0] + normals[1],
            };
            let gap = 1.0997e-4;
            let span = [
                walked(&form, origin, Vec3::new(0.0, 0.0, 0.0)),
                walked(&form, origin + axis * gap, Vec3::new(0.0, 0.0, 1e-7)),
                walked(
                    &form,
                    origin + axis * (2.0 * gap),
                    Vec3::new(0.0, 0.0, 4e-7),
                ),
            ];
            let band = band_beside(&span, &form, [true, false], 1e-7).unwrap();
            let Some(band) = band else {
                continue;
            };
            assert!(contacts_run_on(&band.surface));
            let radial = |point: Point3| {
                let offset = point - origin;
                offset - axis * offset.dot(axis)
            };
            let turn = worst_turn(&band.surface, 0.0, radial);
            assert!(turn < G1_TURN, "{far}: {turn}");
        }
    }

    /// `1 − |cos|` of the angle between the band's and `form`'s normals at
    /// the public G1 query's samples of `section`'s circle (a quarter, half
    /// and three quarters along the arc between its contacts), each normal
    /// found as the query finds it: project, then evaluate. It must be at
    /// most 1e-10.
    fn query_misalignment(
        band: &remus_math::nurbs::surface::NurbsSurface,
        form: &RunForm,
        section: &CircSection,
    ) -> f64 {
        let exact = form.surface().unwrap();
        let band = FaceSurface::Nurbs(band.clone());
        let normal_at = |face: &FaceSurface, point: Point3| {
            let (u, v) = face.project_point(point).unwrap();
            face.normal(u, v).normalize().unwrap()
        };
        let from = section.p1 - section.center;
        let to = section.p2 - section.center;
        let sweep = from.cross(to).length().atan2(from.dot(to));
        let axis = from.cross(to).normalize().unwrap();
        [0.25, 0.5, 0.75]
            .iter()
            .map(|&fraction| {
                let angle = sweep * fraction;
                let point = section.center + from * angle.cos() + axis.cross(from) * angle.sin();
                1.0 - normal_at(&exact, point).dot(normal_at(&band, point)).abs()
            })
            .fold(0.0, f64::max)
    }

    /// Whether two plane segments `[a, b]` and `[p, q]` (in `x`, `y`) cross.
    fn crossing(a: (f64, f64), b: (f64, f64), p: (f64, f64), q: (f64, f64)) -> bool {
        let side = |o: (f64, f64), d: (f64, f64), r: (f64, f64)| {
            (d.0 - o.0).mul_add(r.1 - o.1, -((d.1 - o.1) * (r.0 - o.0)))
        };
        side(a, b, p) * side(a, b, q) < 0.0 && side(p, q, a) * side(p, q, b) < 0.0
    }

    #[test]
    fn a_contact_trim_that_would_cross_itself_keeps_the_chord() {
        // Re-check 2 of #2301: in the plane `z = 1` the contacts run (0, 0),
        // (0.55 s, 0.9 s), (1.3 s, −0.9 s) with s = 1e-5, while the centres
        // run on 1e-3 a station, so the column carries the contact to
        // (s, 0). That passes the progress gate (cos 0.521, 0.494 of the
        // chord), but the trim (0, 0) → (s, 0) → (0.55 s, 0.9 s) →
        // (1.3 s, −0.9 s) crosses itself at (0.925 s, 0).
        let form = straight();
        let s = 1e-5;
        let station = |x: f64, contact: (f64, f64)| {
            let mut section = walked(&form, Point3::new(x, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
            section.p2 = Point3::new(contact.0, contact.1, 1.0);
            section
        };
        let span = [
            station(0.0, (0.0, 0.0)),
            station(1e-3, (0.55 * s, 0.9 * s)),
            station(2e-3, (1.3 * s, -0.9 * s)),
        ];
        let column = |section: &CircSection| {
            let (start, apex, end, weight) = crate::walker::section_arc(section);
            [(start, 1.0), (apex, weight), (end, 1.0)]
        };
        // The gates alone take the column.
        let carried = form
            .tangent_column(
                &column(&span[0]),
                span[0].center,
                &column(&span[1]),
                span[1].center,
                1e-7,
            )
            .expect("the gates take the column");
        assert!((carried[2].0 - Point3::new(s, 0.0, 1.0)).length() < 1e-15);
        if let Some(band) = band_beside(&span, &form, [true, false], 1e-7).unwrap() {
            // Kept only if its trim on `z = 1` is simple.
            let row: Vec<(f64, f64)> = band.surface.control_points()[2]
                .iter()
                .map(|point| (point.x(), point.y()))
                .collect();
            for j in 0..row.len() - 1 {
                for i in j + 2..row.len() - 1 {
                    assert!(
                        !crossing(row[j], row[j + 1], row[i], row[i + 1]),
                        "segments {j} and {i} cross"
                    );
                }
            }
        }

        // A turn back round a torus's wall: the wall contacts run, in arc
        // length round the wall and height, (0, 0), (0.55 s, 0.9 s),
        // (1.3 s, −0.9 s) while the centres turn on, so the column carries
        // the wall contact s round.
        let form = horn();
        let (hub, axis) = (Point3::new(26.0, 2.0, 14.0), Vec3::new(0.0, 1.0, 0.0));
        let RunForm::Torus {
            reference, turn, ..
        } = form
        else {
            unreachable!()
        };
        // Stations 100 carried turns apart, so the step is the turn `s / 4`
        // that carries the wall contact s round.
        let carry = 2.5e-6;
        let s = 4.0 * carry;
        let on_wall = |round: f64, height: f64| {
            let angle = round / 4.0;
            Point3::new(hub.x(), hub.y() + height, hub.z())
                + (reference * angle.cos() + turn * angle.sin()) * 4.0
        };
        let station = |level: f64, contact: (f64, f64)| {
            let mut section = walked(&form, form.at_level(level), Vec3::new(0.0, 0.0, 0.0));
            section.p2 = on_wall(contact.0, contact.1);
            section
        };
        // The centres run on the major circle of radius 2: a turn of 100
        // carried steps is a level of 200 · carry.
        let span = [
            station(0.0, (0.0, 0.0)),
            station(200.0 * carry, (0.55 * s, 0.9 * s)),
            station(400.0 * carry, (1.3 * s, -0.9 * s)),
        ];
        let carried = form
            .tangent_column(
                &column(&span[0]),
                span[0].center,
                &column(&span[1]),
                span[1].center,
                1e-7,
            )
            .expect("the gates take the column");
        let unrolled = |point: Point3| {
            let offset = point - hub;
            let radial = offset - axis * offset.dot(axis);
            (
                4.0 * radial.dot(turn).atan2(radial.dot(reference)),
                offset.dot(axis),
            )
        };
        let moved = unrolled(carried[2].0);
        assert!((moved.0 - s).abs() < 1e-3 * s && moved.1.abs() < 1e-12);
        if let Some(band) = band_beside(&span, &form, [true, false], 1e-7).unwrap() {
            let row: Vec<(f64, f64)> = band.surface.control_points()[2]
                .iter()
                .map(|&point| unrolled(point))
                .collect();
            for j in 0..row.len() - 1 {
                for i in j + 2..row.len() - 1 {
                    assert!(
                        !crossing(row[j], row[j + 1], row[i], row[i + 1]),
                        "wall segments {j} and {i} cross"
                    );
                }
            }
        }
    }

    #[test]
    fn a_column_off_the_face_its_trim_hands_over_to_keeps_the_chord() {
        // Re-check 2 of #2301: an R100 fillet along x leaves the plane
        // `z = 100` for an R1000 cylinder tangent to it along the join's
        // contact, its axis tilted 0.1 rad from y toward x. The carried
        // contact stays on the plane, but the walked contact edge trims the
        // cylinder there, and the column carries it 2.59e-6 off that.
        let form = RunForm::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius: 100.0,
            normals: [Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)],
            edge_point: Point3::new(0.0, -100.0, 100.0),
        };
        let tilt = 0.1_f64;
        let wall_axis = Vec3::new(tilt.sin(), tilt.cos(), 0.0);
        let wall_origin = Point3::new(0.0, 0.0, -900.0);
        let wall = CylindricalSurface::new(wall_origin, wall_axis, 1000.0).unwrap();
        // The ball touches `y = −100` and the cylinder: its centre stays in
        // `y = 0`, 900 from the cylinder's axis.
        let station = |x: f64| {
            let reach = x * tilt.cos();
            let center = Point3::new(x, 0.0, (900.0 * 900.0 - reach * reach).sqrt() - 900.0);
            let offset = center - wall_origin;
            let radial = (offset - wall_axis * offset.dot(wall_axis))
                .normalize()
                .unwrap();
            let mut section = walked(&form, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
            section.center = center;
            section.p1 = center + Vec3::new(0.0, -100.0, 0.0);
            section.p2 = center + radial * 100.0;
            section
        };
        let span = [station(0.0), station(7.236), station(14.472)];
        let supports = [own_supports(&form)[0].clone(), FaceSurface::Cylinder(wall)];
        let linear = 1e-7;
        // On the run's own supports the column is kept and G1.
        let own = band_beside(&span, &form, [true, false], linear)
            .unwrap()
            .expect("a column on the plane");
        let carried = own.surface.control_points()[2][1];
        assert!((carried - Point3::new(0.07236, 0.0, 100.0)).length() < 1e-12);
        let off = super::super::join_certificate::segment_deviation(&supports[1], carried, carried)
            .unwrap();
        assert!((off - 2.59e-6).abs() < 1e-8, "{off}");
        // On the face the trim actually runs on, it is kept only if its
        // contacts lie on it.
        if let Some(band) = band_on(&span, &form, [true, false], &supports, linear).unwrap() {
            let rows = band.surface.control_points();
            for (k, row) in [0, 2].into_iter().enumerate() {
                let off = super::super::join_certificate::segment_deviation(
                    &supports[k],
                    rows[row][1],
                    rows[row][1],
                )
                .unwrap();
                assert!(off <= SUPPORT_SHARE * linear, "side {k}: {off}");
            }
        }
    }

    #[test]
    fn a_column_whose_derivative_is_lost_far_out_keeps_the_chord() {
        // Re-check 2 of #2301: a cylinder along x centred at y = 1e8, of
        // radius 2^-14, stations 300 apart. A carry of 3 clears the
        // rounding gate (1e8 roundings of 1e8 is 2.2), but the band's
        // derivative across the circle, evaluated there, turns its normal
        // by 7.6e-5 at u = 0.375, past the query's 1.4e-5.
        let radius = 2.0_f64.powi(-14);
        let origin = Point3::new(0.0, 1e8, 0.0);
        let normals = [Vec3::new(0.0, -1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)];
        let form = RunForm::Cylinder {
            origin,
            axis: Vec3::new(1.0, 0.0, 0.0),
            radius,
            normals,
            edge_point: origin + (normals[0] + normals[1]) * radius,
        };
        let span = [
            walked(&form, origin, Vec3::new(0.0, 0.0, 0.0)),
            walked(
                &form,
                origin + Vec3::new(300.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 0.0),
            ),
            walked(
                &form,
                origin + Vec3::new(600.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 0.0),
            ),
        ];
        let radial = |point: Point3| Vec3::new(0.0, point.y() - 1e8, point.z());
        if let Some(band) = band_beside(&span, &form, [true, false], 1e-7).unwrap() {
            // Kept only if its normal at the circle is the cylinder's,
            // between the query's samples too.
            let turn = (0..=16)
                .map(|i| {
                    let u = f64::from(i) / 16.0;
                    let normal = band.surface.normal(u, 0.0).unwrap();
                    let exact = radial(band.surface.evaluate(u, 0.0)).normalize().unwrap();
                    normal.cross(exact).length()
                })
                .fold(0.0, f64::max);
            assert!(turn < G1_TURN, "{turn}");
            assert!(query_misalignment(&band.surface, &form, &span[0]) <= 1e-10);
        }
    }

    #[test]
    fn a_column_the_g1_query_reads_as_creased_keeps_the_chord() {
        // Re-check 2 of #2301: a ball of radius 0.001 round a wall of radius
        // 4, the walk on from its end section translated 0.08 and 0.16 along
        // the run. The column is taken at a 5e-5 turn, but the query's
        // projection onto the band stops after one Newton step, its
        // residual 2.47e-8 inside 1e-7, with the normal still 2.47e-5 off.
        let axis = Vec3::new(0.0, 1.0, 0.0);
        let reference = Vec3::new(1.0, 0.0, 0.0);
        let minor = 0.001;
        let form = RunForm::Torus {
            center: Point3::new(26.0, minor, 14.0),
            axis,
            major: 4.0 - minor,
            minor,
            wall: 4.0,
            plane_side: 0,
            plane_normal: Vec3::new(0.0, -1.0, 0.0),
            reference,
            turn: axis.cross(reference).normalize().unwrap(),
        };
        let RunForm::Torus { turn, .. } = form else {
            unreachable!()
        };
        let end = walked(&form, form.at_level(0.0), Vec3::new(0.0, 0.0, 0.0));
        let span = [
            end,
            walked(&form, form.at_level(0.0), turn * 0.08),
            walked(&form, form.at_level(0.0), turn * 0.16),
        ];
        let column = |section: &CircSection| {
            let (start, apex, end, weight) = crate::walker::section_arc(section);
            [(start, 1.0), (apex, weight), (end, 1.0)]
        };
        let carried = form
            .tangent_column(
                &column(&span[0]),
                span[0].center,
                &column(&span[1]),
                span[1].center,
                1e-7,
            )
            .expect("the gates take the column");
        // Halved once from the 1e-4 cap: a whole step would carry the wall
        // contact 2e-8 off the wall.
        let swing = form.advance(column(&span[0])[2].0, carried[2].0);
        assert!((swing - 5e-5).abs() < 1e-9, "{swing}");
        if let Some(band) = band_beside(&span, &form, [true, false], 1e-7).unwrap() {
            let misaligned = query_misalignment(&band.surface, &form, &span[0]);
            assert!(misaligned <= 1e-10, "{misaligned}");
        }
    }

    #[test]
    fn a_section_off_the_torus_is_not_on_it() {
        let form = horn();
        let mut off = section(form.at_level(0.5));
        assert!(form.place(&mut off));
        off.p2 = off.p2 + Vec3::new(0.0, 0.0, 1e-4);
        assert!(!form.holds(&off, 1e-7));
        assert!(!form.near(&off, 1e-5));
    }

    /// #2306, finding 2: a column certified on its section's contacts must
    /// also pass the public G1 query on the circle edge assembly builds,
    /// whose end the trimmer may take from a boundary vertex 4e-8 off the
    /// contact. Here the band handed to assembly has its column turned off
    /// the run's tangent, as the query reads a band whose projection
    /// settles elsewhere: the column is dropped, and the contact edges
    /// already built along it take the band's chord.
    #[test]
    fn a_column_failing_on_its_assembled_circle_keeps_the_chord() {
        use remus_topology::Topology;
        use remus_topology::edge::EdgeCurve;
        use remus_topology::vertex::Vertex;

        use crate::builder_utils::add_certified_curve_edge;
        use crate::fillet_builder::{make_end_arc, sections_to_contact_curve};
        use crate::walker::section_arc;

        let form = straight();
        let still = Vec3::new(0.0, 0.0, 0.0);
        // The run's sections, then the walked piece's (as in
        // `a_walked_piece_leaves_a_cylinder_run_along_it`).
        let sections = [
            walked(&form, Point3::new(-1.0, 0.0, 0.0), still),
            walked(&form, Point3::new(-0.5, 0.0, 0.0), still),
            walked(&form, Point3::new(0.0, 0.0, 0.0), still),
            walked(
                &form,
                Point3::new(0.5, 0.0, 0.0),
                Vec3::new(0.0, 0.01, 0.02),
            ),
            walked(
                &form,
                Point3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.04, 0.08),
            ),
        ];
        let pieces = [
            Piece {
                start: 0,
                end: 2,
                form: Some(form),
            },
            Piece {
                start: 2,
                end: 4,
                form: None,
            },
        ];
        let supports = own_supports(&form);
        let join = super::super::Join {
            form: &form,
            supports: [&supports[0], &supports[1]],
        };
        let joins = [[None, None], [Some(join), None]];
        let linear = 1e-7;
        let span = &sections[2..];
        let contacts = [
            sections_to_contact_curve(&sections, |section| section.p1).unwrap(),
            sections_to_contact_curve(&sections, |section| section.p2).unwrap(),
        ];
        // The piece's column as `walked_band` carries it, and the same one
        // with its apex moved 1e-4 off the run.
        let columns: Vec<[(Point3, f64); 3]> = span
            .iter()
            .map(|section| {
                let (start, apex, end, weight) = section_arc(section);
                [(start, 1.0), (apex, weight), (end, 1.0)]
            })
            .collect();
        let carried = form
            .tangent_column(
                &columns[0],
                span[0].center,
                &columns[1],
                span[1].center,
                linear,
            )
            .unwrap();
        let mut turned = carried;
        turned[1].0 = turned[1].0 + Vec3::new(0.0, -1e-4, 1e-4);

        for (band, kept) in [
            (
                super::super::walked_band(span, joins[1], linear).unwrap(),
                true,
            ),
            (
                super::super::meeting_band(&columns, [Some(turned), None], span.len()).unwrap(),
                false,
            ),
        ] {
            let band = band.unwrap();
            assert!(band.carries(0) && !band.carries(1));
            let mut topo = Topology::new();
            // Side 0's vertex on the shared circle is a boundary vertex 4e-8
            // off its contact.
            let shift = Vec3::new(0.0, 0.0, 4e-8);
            let at_join = [
                topo.add_vertex(Vertex::new(span[0].p1 + shift, linear)),
                topo.add_vertex(Vertex::new(span[0].p2, linear)),
            ];
            let at_end = [
                topo.add_vertex(Vertex::new(span[2].p1, linear)),
                topo.add_vertex(Vertex::new(span[2].p2, linear)),
            ];
            let edges = [0, 1].map(|k| {
                add_certified_curve_edge(
                    &mut topo,
                    at_join[k],
                    at_end[k],
                    EdgeCurve::NurbsCurve(band.contacts[k].clone()),
                    (band.station(0), band.station(2)),
                )
                .unwrap()
            });
            let circle = make_end_arc(
                &mut topo,
                at_join[0],
                at_join[1],
                span[0].center,
                form.section_normal(span[0].center).unwrap(),
                span[0].radius,
                form.corner(span[0].center).unwrap(),
            )
            .unwrap()
            .unwrap();
            let circles = std::iter::once((2, circle)).collect();
            let segments = [vec![(2, 4, edges[0])], vec![(2, 4, edges[1])]];
            let mut meeting = [None, Some(band)];
            super::super::settle_assembled_joins(
                &mut topo,
                &pieces,
                &joins,
                &mut meeting,
                &circles,
                &segments,
                &sections,
                &contacts,
                linear,
            )
            .unwrap();
            assert_eq!(meeting[1].is_some(), kept, "kept {kept}");
            for (k, edge) in edges.into_iter().enumerate() {
                let edge = topo.edge(edge).unwrap();
                let curve = if let EdgeCurve::NurbsCurve(curve) = edge.curve() {
                    Some(curve)
                } else {
                    None
                }
                .expect("a contact edge is a NURBS curve");
                // Through the middle section, at its station on the band or
                // on the chord's polyline.
                let (trim, middle) = match &meeting[1] {
                    Some(band) => ((band.station(0), band.station(2)), band.station(1)),
                    None => ((0.5, 1.0), 0.75),
                };
                assert_eq!(edge.trim(), Some(trim));
                let through = if k == 0 { span[1].p1 } else { span[1].p2 };
                assert!((curve.evaluate(middle) - through).length() < 1e-15);
                if meeting[1].is_none() {
                    assert_eq!(curve, &contacts[k]);
                }
            }
        }
    }
}
