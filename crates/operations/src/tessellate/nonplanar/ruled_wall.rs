//! A cylinder wall laid out by its rulings.
//!
//! A cylinder bends one way only. A triangle on it that spans the angle `s`
//! lies within `r (1 - cos(s / 2))` of it however tall it is, so a wall needs
//! about one triangle per chord step around, and none along. The squared
//! parameter box the other walls triangulate in hides that: it stretches the
//! step around and the height to one scale, a Delaunay triangulation there
//! joins samples at like heights across several steps, and holding it back
//! takes as many rows of interior points as the wall has columns. Their
//! number grows with the square of the columns: 66 000 triangles on a 5 mm
//! hole that 250 describe.
//!
//! Here the wall is laid out flat instead (`v` over the radius, so lengths
//! are true) and, where it is tall, flattened along its rulings to a few
//! chord steps. Distances then read around the wall first, the Delaunay
//! triangulation joins samples at like angles, and a few rows of points hold
//! it. What it still leaves too wide is found on the triangles themselves and
//! given a point, round by round ([`RuledWall::supports`]).
//!
//! `tessellate_nonplanar_cdt` takes this layout where the usual box leaves a
//! triangle spanning more than the deflection allows. A sparse display
//! (`WallFill::SparseDisplay`) takes it for every wall whose trim would fill
//! the usual box with rows of points.

use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::Point2;

use super::{segments_for_chord_deviation_a, unrolled_samples_stay_apart};

/// Chord steps the flattened wall is tall at most, and so the rows of cells
/// its interior points make.
const MAX_ROWS: usize = 3;

/// Distance kept between the wall's own rows and its boundary, in chord
/// steps: a point closer makes a needle with the boundary chord beside it.
const CLEARANCE: f64 = 0.4;

/// Distance an added point keeps from the boundary at least, in the widest
/// angles a triangle may span.
const OFF_BOUNDARY: f64 = 0.02;

/// The chart distance within which the CDT takes two points for one.
const MERGED_GAP: f64 = 1e-8;

/// Rounds of added points. Each halves the spans it finds too wide.
pub(super) const MAX_ROUNDS: usize = 12;

/// How a cylinder wall is laid out and filled.
#[derive(Debug, Clone, Copy)]
pub(super) struct RuledWall {
    /// Columns of cells around the wall.
    pub(super) columns: usize,
    /// Rows of cells along it.
    pub(super) rows: usize,
    /// Chart height of a unit length along the rulings.
    pub(super) v_scale: f64,
    /// Distance interior points keep from the boundary, in the chart.
    pub(super) clearance: f64,
    /// The widest angle a triangle may span.
    step: f64,
    /// Angle between columns.
    pitch: f64,
    /// Whether the wall's interior points are its own rows; otherwise only
    /// its spans are watched, in the layout it has.
    pub(super) laid_out: bool,
}

/// One corner of a triangle: its chart point, and its place on the boundary
/// walk with whether the walk arrives there along a curved edge.
#[derive(Debug, Clone, Copy)]
pub(super) struct Corner {
    pub(super) point: Point2,
    pub(super) boundary: Option<(usize, bool)>,
}

impl RuledWall {
    /// The layout of a wall `du` around and `dv` tall bounded by `boundary`
    /// (in `(u, v)`); `None` where two boundary samples would merge in it.
    pub(super) fn plan(
        cylinder: &CylindricalSurface,
        boundary: &[(f64, f64)],
        (du, dv): (f64, f64),
        deflection: f64,
        angular_tol: f64,
    ) -> Option<Self> {
        let radius = cylinder.radius();
        if !(du.is_finite() && du > 0.0 && dv.is_finite() && dv > 0.0 && deflection > 0.0) {
            return None;
        }
        // The angle whose chord sags by the deflection, as the count below
        // reads it.
        let sag = 2.0 * (1.0 - deflection / radius).clamp(0.0, 1.0).acos();
        let step = if angular_tol > 0.0 {
            sag.min(angular_tol)
        } else {
            sag
        };
        let columns =
            segments_for_chord_deviation_a(radius, du, deflection, angular_tol, false).max(2);
        #[allow(clippy::cast_precision_loss)]
        let (pitch, tallest) = (du / columns as f64, MAX_ROWS as f64);
        let v_scale = (1.0 / radius).min(tallest * pitch / dv);
        // A sample the triangulation merges with the one before it, whatever
        // the chart, is no second point here either.
        let mut apart: Vec<(f64, f64)> = Vec::with_capacity(boundary.len());
        for &(u, v) in boundary {
            if apart.last().is_none_or(|last| {
                (u, v) == *last || (u - last.0).hypot((v - last.1) / radius) >= MERGED_GAP
            }) {
                apart.push((u, v));
            }
        }
        if !(step > 0.0 && unrolled_samples_stay_apart(&[&apart], 1.0 / v_scale)) {
            return None;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let rows = ((dv * v_scale / pitch).round() as usize).clamp(1, MAX_ROWS);
        Some(Self {
            columns,
            rows,
            v_scale,
            clearance: CLEARANCE * pitch,
            step,
            pitch,
            laid_out: true,
        })
    }

    /// A wall laid out some other way, `v_scale` tall to a unit along its
    /// rulings, whose spans are to stay within the deflection.
    pub(super) fn watching(radius: f64, v_scale: f64, deflection: f64) -> Option<Self> {
        let step = 2.0 * (1.0 - deflection / radius).clamp(0.0, 1.0).acos();
        (deflection > 0.0 && step > 0.0).then_some(Self {
            columns: 0,
            rows: 0,
            v_scale,
            clearance: 0.0,
            step,
            pitch: step,
            laid_out: false,
        })
    }

    /// Whether a point stands off every chord of the closed `boundary`. One
    /// on a chord would split it for this face alone: the middle of an edge
    /// between two samples of one level rim is on the rim.
    pub(super) fn is_clear(&self, point: Point2, boundary: &[Point2]) -> bool {
        let reach = OFF_BOUNDARY * self.step;
        (0..boundary.len()).all(|i| {
            let (a, b) = (boundary[i], boundary[(i + 1) % boundary.len()]);
            let (along, to) = (b - a, point - a);
            let length_sq = along.dot(along);
            let t = if length_sq > 0.0 {
                (to.dot(along) / length_sq).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (point - (a + along * t)).length() > reach
        })
    }

    /// Chart points `triangle` asks for, pushed onto `wanted`.
    ///
    /// - A triangle that spans more than the step gets the middle of its
    ///   widest inner edge.
    /// - A triangle made of three samples in a row along a curved edge gets a
    ///   point beside each of the two chords. The face across that edge has the
    ///   same samples, and where it makes the same triangle the two coincide.
    pub(super) fn supports(
        &self,
        triangle: [Corner; 3],
        samples: usize,
        counter_clockwise: bool,
        wanted: &mut Vec<Point2>,
    ) {
        let follows = |a: Corner, b: Corner| match (a.boundary, b.boundary) {
            (Some((i, _)), Some((j, curved))) if (i + 1) % samples == j => Some(curved),
            _ => None,
        };
        let edges = [(0, 1), (1, 2), (2, 0)].map(|(i, j)| (triangle[i], triangle[j]));
        let widest = edges
            .iter()
            .filter(|(a, b)| follows(*a, *b).is_none() && follows(*b, *a).is_none())
            .map(|&(a, b)| ((a.point.x() - b.point.x()).abs(), a.point, b.point))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((span, a, b)) = widest
            && span > self.step * (1.0 + 1e-9)
        {
            wanted.push(Point2::new(
                f64::midpoint(a.x(), b.x()),
                f64::midpoint(a.y(), b.y()),
            ));
            return;
        }
        if !self.laid_out {
            return;
        }
        let chords: Vec<(Point2, Point2)> = edges
            .iter()
            .flat_map(|&(a, b)| [(a, b), (b, a)])
            .filter(|&(a, b)| follows(a, b) == Some(true))
            .map(|(a, b)| (a.point, b.point))
            .collect();
        if chords.len() < 2 {
            return;
        }
        for (a, b) in chords {
            let chord = b - a;
            let length = chord.length();
            if length < 1e-12 {
                continue;
            }
            let side = if counter_clockwise { 1.0 } else { -1.0 };
            let offset = side * (0.35 * length).min(self.pitch) / length;
            wanted.push(Point2::new(
                f64::midpoint(a.x(), b.x()) - chord.y() * offset,
                f64::midpoint(a.y(), b.y()) + chord.x() * offset,
            ));
        }
    }
}
