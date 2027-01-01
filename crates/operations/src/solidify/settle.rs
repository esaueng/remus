//! Placing joined corners and strands on the faces they bound.
//!
//! A corner of several faces goes where their surfaces meet, so planes stay
//! planes and their edges stay on them. A strand keeps, of the curves the
//! two faces brought, the one that lies better on both. What still stands
//! off is measured and stated as a tolerance. No face changes: only where it
//! ends does, and by no more than the tolerance it was joined under.

use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;

use super::soup::{LINEAR, Soup, foot};
use super::stitch::{Bundle, Joints};

/// Points at which an edge is held against its faces.
const SAMPLES: u32 = 17;

/// Room over a sampled deviation for what lies between the samples.
const BETWEEN_SAMPLES: f64 = 1.25;

/// How near dependent the planes a corner lies on may be, first where they
/// all count and then where nearly tangent ones only steady each other.
const DAMPING: [f64; 2] = [1e-10, 1e-3];

/// Joined corners whose own places are tried where the faces do not say
/// where to meet. Any more of them lie as near.
const OWN_PLACES: usize = 64;

/// Settle what `joints` and `bundles` joined within `tolerance`. `None`
/// where no point is within the tolerance of all corners that were joined
/// into one.
pub(super) fn settle(
    soup: &mut Soup,
    joints: &Joints,
    bundles: &[Bundle],
    tolerance: f64,
) -> Option<()> {
    let users = soup.patches_of_strands();
    let was: Vec<Point3> = soup.corners.iter().map(|corner| corner.point).collect();
    let roots: Vec<usize> = (0..was.len()).map(|corner| joints.corner(corner)).collect();
    let mut members = vec![Vec::new(); was.len()];
    for (corner, &root) in roots.iter().enumerate() {
        members[root].push(corner);
    }
    let mut around: Vec<Vec<usize>> = vec![Vec::new(); was.len()];
    for (strand, users) in users.iter().enumerate() {
        for end in soup.strands[strand].ends {
            around[roots[end]].extend(users);
        }
    }
    for (root, members) in members.iter().enumerate() {
        let patches = &mut around[root];
        patches.dedup();
        if patches.is_empty() || members.iter().all(|&corner| was[corner] == was[root]) {
            continue;
        }
        let points: Vec<Point3> = members.iter().map(|&corner| was[corner]).collect();
        let place = place(soup, patches, &points, tolerance)?;
        let stated = members
            .iter()
            .map(|&corner| soup.corners[corner].tolerance)
            .fold(LINEAR, f64::max);
        let away = residual(soup, patches, place);
        soup.corners[root].point = place;
        soup.corners[root].tolerance = stated.max(away);
    }

    let mut turned = vec![false; soup.strands.len()];
    for (strand, users) in users.iter().enumerate() {
        let ends = soup.strands[strand].ends;
        soup.strands[strand].ends = ends.map(|end| roots[end]);
        if users.is_empty() {
            continue;
        }
        let moved = ends
            .iter()
            .any(|&end| soup.corners[roots[end]].point != was[end]);
        let others = &bundles[strand].others;
        if !moved && others.is_empty() && soup.strands[strand].untouched {
            continue;
        }
        let mut best = (deviation(soup, strand, users), strand, false);
        for &(other, reversed) in others {
            soup.strands[other].ends = soup.strands[other].ends.map(|end| roots[end]);
            let away = deviation(soup, other, users);
            if away < best.0 {
                best = (away, other, reversed);
            }
        }
        let (_, chosen, reversed) = best;
        let stated = std::iter::once(strand)
            .chain(others.iter().map(|&(other, _)| other))
            .filter_map(|strand| soup.strands[strand].tolerance)
            .fold(None, |most: Option<f64>, one| {
                Some(most.map_or(one, |most| most.max(one)))
            });
        let mut settled = soup.strands[chosen].clone();
        settled.untouched = false;
        settled.tolerance = stated;
        soup.strands[strand] = settled;
        turned[strand] = reversed;
        retrim(soup, strand);

        let away = deviation(soup, strand, users) * BETWEEN_SAMPLES;
        let mut most = away;
        for (end, fraction) in soup.strands[strand].ends.into_iter().zip([0.0, 1.0]) {
            let gap = (soup.at(strand, fraction) - soup.corners[end].point).length();
            let corner = &mut soup.corners[end];
            corner.tolerance = corner.tolerance.max(gap);
            most = most.max(gap);
        }
        if most > stated.unwrap_or(LINEAR) {
            soup.strands[strand].tolerance = Some(most);
        }
    }
    for used in soup
        .patches
        .iter_mut()
        .flat_map(|patch| patch.loops.iter_mut().flatten())
    {
        used.forward ^= turned[used.strand];
    }
    Some(())
}

/// How far `point` stands off the farthest of the surfaces of `patches`.
fn residual(soup: &Soup, patches: &[usize], point: Point3) -> f64 {
    patches
        .iter()
        .filter_map(|&patch| foot(&soup.patches[patch].surface, point))
        .map(|(on, _)| (on - point).length())
        .fold(0.0, f64::max)
}

/// How far `strand` runs off the surfaces of its `patches`.
fn deviation(soup: &Soup, strand: usize, patches: &[usize]) -> f64 {
    (0..=SAMPLES)
        .map(|step| {
            let point = soup.at(strand, f64::from(step) / f64::from(SAMPLES));
            residual(soup, patches, point)
        })
        .fold(0.0, f64::max)
}

/// The point nearest all surfaces of `patches` that is within `tolerance`
/// of all `points`.
fn place(soup: &Soup, patches: &[usize], points: &[Point3], tolerance: f64) -> Option<Point3> {
    // Room for the rounding of the distances that were let through.
    let tolerance = tolerance * (1.0 + 1e-9);
    #[allow(clippy::cast_precision_loss)]
    let share = 1.0 / points.len() as f64;
    let origin = points[0];
    let mean = points
        .iter()
        .fold(origin, |mean, &point| mean + (point - origin) * share);
    DAMPING
        .iter()
        .filter_map(|&damping| meeting_point(soup, patches, mean, damping))
        .chain([mean])
        .chain(points.iter().copied().take(OWN_PLACES))
        .filter(|&place| {
            points
                .iter()
                .all(|&point| (point - place).length() <= tolerance)
        })
        .map(|place| (residual(soup, patches, place), place))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, place)| place)
}

/// Where the surfaces of `patches` meet, the least way from `start`: what
/// they leave open does not move.
fn meeting_point(soup: &Soup, patches: &[usize], start: Point3, damping: f64) -> Option<Point3> {
    let mut point = start;
    for _ in 0..12 {
        let mut rows = [
            Vec3::new(damping, 0.0, 0.0),
            Vec3::new(0.0, damping, 0.0),
            Vec3::new(0.0, 0.0, damping),
        ];
        let mut right = Vec3::new(0.0, 0.0, 0.0);
        for &patch in patches {
            let (on, normal) = foot(&soup.patches[patch].surface, point)?;
            let height = (on - point).dot(normal);
            for (row, share) in rows.iter_mut().zip(normal.0) {
                *row += normal * share;
            }
            right += normal * height;
        }
        let [a, b, c] = rows;
        let determinant = a.dot(b.cross(c));
        // Symmetric, so its rows are its columns.
        let step = Vec3::new(
            right.dot(b.cross(c)),
            a.dot(right.cross(c)),
            a.dot(b.cross(right)),
        ) * determinant.recip();
        if !step.0.iter().all(|value| value.is_finite()) {
            return None;
        }
        point = point + step;
        if step.length() <= 1e-15 * (1.0 + (point - Point3::new(0.0, 0.0, 0.0)).length()) {
            break;
        }
    }
    Some(point)
}

/// Start and end `strand` where its curve passes its corners.
fn retrim(soup: &mut Soup, index: usize) {
    let strand = &soup.strands[index];
    let (from, to) = strand.trim;
    let near = |t: f64, end: usize| {
        let point = soup.corners[strand.ends[end]].point;
        if (soup.evaluate(strand, t) - point).length() <= 1e-12 {
            return t;
        }
        let turn = std::f64::consts::TAU;
        let angle = match &strand.curve {
            EdgeCurve::Line => return t,
            EdgeCurve::Circle(circle) => circle.project(point),
            EdgeCurve::Ellipse(ellipse) => ellipse.project(point),
            EdgeCurve::Hyperbola(curve) => return curve.project(point),
            EdgeCurve::Parabola(curve) => return curve.project(point),
            EdgeCurve::NurbsCurve(curve) => {
                let (low, high) = curve.domain();
                return slide(|t| soup.evaluate(strand, t), point, t, low, high);
            }
        };
        ((t - angle) / turn).round().mul_add(turn, angle)
    };
    let trim = if strand.ends[0] == strand.ends[1] {
        // A ring turns as a whole, or stays where it cannot.
        match strand.curve {
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                let start = near(from, 0);
                (start, start + (to - from))
            }
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => (from, to),
        }
    } else {
        (near(from, 0), near(to, 1))
    };
    if (trim.1 - trim.0) * (to - from) > 0.0 {
        soup.strands[index].trim = trim;
    }
}

/// The parameter near `t` where a curve passes `point`.
fn slide(evaluate: impl Fn(f64) -> Point3, point: Point3, mut t: f64, low: f64, high: f64) -> f64 {
    let step = (high - low) * 1e-6;
    for _ in 0..8 {
        let (before, after) = ((t - step).max(low), (t + step).min(high));
        let along = (evaluate(after) - evaluate(before)) * (after - before).recip();
        let speed = along.dot(along);
        if speed <= 0.0 || !speed.is_finite() {
            break;
        }
        t = (t + (point - evaluate(t)).dot(along) / speed).clamp(low, high);
    }
    t
}
