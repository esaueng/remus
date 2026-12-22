//! Rolling sections for a boss seam crossing a convex round.
//!
//! The boss is parallel to local Z. The convex strip has its axis parallel to
//! local X, at local Y = r, Z = 0. Its rolling-ball offset has radius 2r;
//! the boss offset has radius R+r. Their intersection determines each centre.
//! Unlike rounding the concave seam first and walking a convex ridge over it,
//! this construction keeps the boss as the rail throughout the corner.
//!
//! # Unequal radii
//!
//! The concave seam up the block wall (radius `r_s`), the concave shoulder
//! round the boss on the block top (`r_h`) and the convex round (`r_c`) need
//! not agree. The ball then still rolls on the boss over the convex round,
//! but its radius runs from `r_s` (where the round leaves the wall) to `r_h`
//! (where it reaches the top) by the Hermite ramp `r(t) = r_s + (r_h −
//! r_s)(3t² − 2t³)`, `t` the quarter turn about the round's axis: its centre
//! lies on the boss offset `ρ = R + r(t)` and on the round's offset at
//! `r_c + r(t)`. The patch is the envelope of that sphere family, the
//! surface the rolling ball actually sweeps: each section is the ball's
//! characteristic circle, cut by the plane `(X − c)·c′ = −r r′`. Both
//! contacts lie on it (the boss contact because `d|c_xy|/dt = r′`, the
//! round's because its offset grows at the same rate), so the patch is
//! tangent to the boss and the round along them. `r′` vanishes at both
//! ends, where the section is the seam cylinder's latitude and the shoulder
//! torus's meridian, so it meets both bands G1. (A great circle of each ball
//! through the same contacts, the evolving-radius section of a walked
//! variable fillet, would cut up to a sixth of the radius change into the
//! neighbouring balls on so short a spine.) Equal radii are the special
//! case `r′ ≡ 0`, built exactly as before.

use std::f64::consts::FRAC_PI_2;

use remus_math::compact_sort::CompactSort;
use remus_math::frame::Frame3;
use remus_math::vec::Point3;
use remus_math::vec::Vec3;

use crate::BlendError;
use crate::section::CircSection;

mod fit_memo;
mod smooth_patch;

use remus_math::nurbs::generator::{BossCornerBall, SurfaceGenerator};

use smooth_patch::carrier_target;

#[derive(Clone, Copy)]
pub struct CornerFrame {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl From<Frame3> for CornerFrame {
    fn from(frame: Frame3) -> Self {
        Self {
            origin: frame.origin,
            x: frame.x,
            y: frame.y,
            z: frame.z,
        }
    }
}

/// Circular rolling sections from the vertical seam to the top shoulder.
///
/// `frame.origin` is on the boss axis in the lower tangent plane of the
/// convex strip. X points along that strip into the part, Y points inward
/// from the block wall and Z points toward the block top. The final section
/// lies on the shoulder torus's meridian; the first lies on the vertical
/// seam cylinder's latitude.
pub fn sections(
    frame: CornerFrame,
    boss_radius: f64,
    radius: f64,
    count: usize,
) -> Result<Vec<CircSection>, BlendError> {
    if !boss_radius.is_finite()
        || boss_radius <= 0.0
        || !radius.is_finite()
        || radius <= 0.0
        || !(16..=2048).contains(&count)
    {
        return Err(BlendError::InvalidInput {
            reason: "invalid boss-corner radii or station count".into(),
        });
    }
    let mut sections = Vec::with_capacity(count);
    for index in 0..count {
        #[allow(clippy::cast_precision_loss)]
        let t = index as f64 / (count - 1) as f64;
        sections.push(section_at(frame, boss_radius, radius, t));
    }
    Ok(sections)
}

/// Whether the patch through `sections` folds: somewhere its normal turns
/// against the side the ball is on (a section point's motion from one
/// station to the next reverses against its neighbours').
///
/// The envelope of a growing ball rolled over a tightly bent spine is not
/// regular: when the round is small against the radius change (an R2 seam
/// under an R4 shoulder over a round below about R1.9), the characteristic
/// circles near the shoulder sweep back over themselves and the envelope
/// develops a cusp. No G1 patch rides that; the corner is refused instead.
fn folds(sections: &[CircSection]) -> bool {
    let arc = |section: &CircSection, u: f64| {
        let (cp0, cp1, cp2, w) = crate::walker::section_arc(section);
        let b = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u) * w, u * u];
        let sum = b[0] + b[1] + b[2];
        let o = Point3::new(0.0, 0.0, 0.0);
        o + ((cp0 - o) * b[0] + (cp1 - o) * b[1] + (cp2 - o) * b[2]) * (1.0 / sum)
    };
    let mut sign: Option<bool> = None;
    for pair in sections.windows(2) {
        for k in 1..16 {
            let u = f64::from(k) / 16.0;
            let here = arc(&pair[0], u);
            let along = arc(&pair[0], u + 1e-4) - arc(&pair[0], u - 1e-4);
            let next = arc(&pair[1], u) - here;
            let side = along.cross(next).dot(here - pair[0].center);
            if side.abs() <= f64::MIN_POSITIVE {
                continue;
            }
            match sign {
                None => sign = Some(side > 0.0),
                Some(positive) if positive != (side > 0.0) => return true,
                Some(_) => {}
            }
        }
    }
    false
}

/// The three radii meeting at a boss corner.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CornerRadii {
    /// The convex round the corner rides over (the call's radius).
    pub convex: f64,
    /// The concave seam up the block wall.
    pub seam: f64,
    /// The concave shoulder round the boss on the block top.
    pub shoulder: f64,
}

impl CornerRadii {
    /// All three the same.
    #[must_use]
    pub const fn equal(radius: f64) -> Self {
        Self {
            convex: radius,
            seam: radius,
            shoulder: radius,
        }
    }

    fn is_equal(self) -> bool {
        self.seam.to_bits() == self.convex.to_bits()
            && self.shoulder.to_bits() == self.convex.to_bits()
    }

    /// Ball radius and its derivative at `t`.
    fn ball(self, t: f64) -> (f64, f64) {
        let rise = self.shoulder - self.seam;
        let smooth = t * t * (-2.0f64).mul_add(t, 3.0);
        (rise.mul_add(smooth, self.seam), rise * 6.0 * t * (1.0 - t))
    }
}

/// Circular sections of the corner for any radii: the characteristic
/// circles of the rolling-ball envelope (see the module documentation).
pub fn sections_with_radii(
    frame: CornerFrame,
    boss_radius: f64,
    radii: CornerRadii,
    count: usize,
) -> Result<Vec<CircSection>, BlendError> {
    if radii.is_equal() {
        return sections(frame, boss_radius, radii.convex, count);
    }
    let valid = |r: f64| r.is_finite() && r > 0.0;
    if !valid(boss_radius)
        || !valid(radii.convex)
        || !valid(radii.seam)
        || !valid(radii.shoulder)
        || !(16..=2048).contains(&count)
    {
        return Err(BlendError::InvalidInput {
            reason: "invalid boss-corner radii or station count".into(),
        });
    }
    let mut sections = Vec::with_capacity(count);
    for index in 0..count {
        #[allow(clippy::cast_precision_loss)]
        let t = index as f64 / (count - 1) as f64;
        sections.push(section_with_radii(frame, boss_radius, radii, t)?);
    }
    Ok(sections)
}

/// The ball at corner station `t`: its centre and radius.
#[cfg(test)]
pub fn ball_at(frame: CornerFrame, boss_radius: f64, radii: CornerRadii, t: f64) -> (Point3, f64) {
    let ([x, y, z], _, r, _) = spine_with_radii(boss_radius, radii, t);
    (frame.origin + frame.x * x + frame.y * y + frame.z * z, r)
}

/// The smooth carrier of an equal-radius corner as the builder makes it:
/// refused where the corner folds, its generating record attached.
#[cfg(test)]
pub fn recorded_carrier(
    frame: CornerFrame,
    boss_radius: f64,
    radius: f64,
) -> Result<remus_math::nurbs::surface::NurbsSurface, BlendError> {
    Ok(recorded_patch(frame, boss_radius, radius, None)?.surface)
}

/// The fit alone, with no fold guard and no record: a carrier no builder
/// would have qualified, for the reader's refusals.
#[cfg(test)]
pub fn smooth_carrier(
    frame: CornerFrame,
    boss_radius: f64,
    radius: f64,
) -> Result<remus_math::nurbs::surface::NurbsSurface, BlendError> {
    let section = |t: f64| Ok(rolling_section(frame, boss_radius, radius, t));
    Ok(smooth_patch::fit(
        section,
        &[],
        smooth_target(frame, boss_radius, radius),
        SMOOTH_MAX_SPANS,
    )?
    .surface)
}

/// Local (x, y, z) of the ball centre at `t` and its derivative.
fn spine_with_radii(
    boss_radius: f64,
    radii: CornerRadii,
    t: f64,
) -> ([f64; 3], [f64; 3], f64, f64) {
    let (r, dr) = radii.ball(t);
    let angle = (t - 1.0) * FRAC_PI_2;
    let (sin, cos) = angle.sin_cos();
    let reach = radii.convex + r;
    let y = reach.mul_add(sin, radii.convex);
    let z = reach * cos;
    let dy = dr.mul_add(sin, reach * cos * FRAC_PI_2);
    let dz = dr.mul_add(cos, -reach * sin * FRAC_PI_2);
    let offset = boss_radius + r;
    let x = offset.mul_add(offset, -y * y).sqrt();
    let dx = offset.mul_add(dr, -y * dy) / x;
    ([x, y, z], [dx, dy, dz], r, dr)
}

fn section_with_radii(
    frame: CornerFrame,
    boss_radius: f64,
    radii: CornerRadii,
    t: f64,
) -> Result<CircSection, BlendError> {
    let point = |p: [f64; 3]| frame.origin + frame.x * p[0] + frame.y * p[1] + frame.z * p[2];
    let ([x, y, z], d, r, dr) = spine_with_radii(boss_radius, radii, t);
    if !x.is_finite() || x <= 0.0 {
        return Err(invalid("boss corner spine leaves the boss offset"));
    }
    let angle = (t - 1.0) * FRAC_PI_2;
    let (sin, cos) = angle.sin_cos();
    let boss = boss_radius / (boss_radius + r);
    let centre = point([x, y, z]);
    // The characteristic circle: the ball cut by (X − c)·c′ = −r r′. It
    // exists only while the ball grows slower than its centre moves.
    let speed2 = d[0].mul_add(d[0], d[1].mul_add(d[1], d[2] * d[2]));
    let (center, radius) = if dr == 0.0 {
        (centre, r)
    } else {
        let squared = r * r * (1.0 - dr * dr / speed2);
        if squared <= 0.0 || !squared.is_finite() {
            return Err(invalid(
                "boss corner ball radius changes faster than its spine",
            ));
        }
        let tangent = frame.x * d[0] + frame.y * d[1] + frame.z * d[2];
        (centre - tangent * (r * dr / speed2), squared.sqrt())
    };
    Ok(CircSection {
        p1: point([x * boss, y * boss, z]),
        p2: point([
            x,
            radii.convex.mul_add(sin, radii.convex),
            radii.convex * cos,
        ]),
        center,
        radius,
        uv1: (0.0, 0.0),
        uv2: (0.0, 0.0),
        t,
    })
}

fn section_at(frame: CornerFrame, boss_radius: f64, radius: f64, t: f64) -> CircSection {
    rolling_section(frame, boss_radius, radius, t).0
}

/// The equal-radius section at `t` and the exact rates of its contacts
/// and centre.
fn rolling_section(
    frame: CornerFrame,
    boss_radius: f64,
    radius: f64,
    t: f64,
) -> (CircSection, smooth_patch::SectionRate) {
    let point = |x, y, z| frame.origin + frame.x * x + frame.y * y + frame.z * z;
    let vector = |x: f64, y: f64, z: f64| frame.x * x + frame.y * y + frame.z * z;
    let offset = boss_radius + radius;
    let angle = (t - 1.0) * FRAC_PI_2;
    let (sin, cos) = angle.sin_cos();
    let y = radius.mul_add(2.0 * sin, radius);
    let z = 2.0 * radius * cos;
    let x = offset.mul_add(offset, -y * y).sqrt();
    let boss = boss_radius / offset;
    // The angle turns a quarter turn over the corner.
    let dy = 2.0 * radius * cos * FRAC_PI_2;
    let dz = -2.0 * radius * sin * FRAC_PI_2;
    let dx = -y * dy / x;
    let section = CircSection {
        p1: point(x * boss, y * boss, z),
        p2: point(x, radius.mul_add(sin, radius), radius * cos),
        center: point(x, y, z),
        radius,
        uv1: (0.0, 0.0),
        uv2: (0.0, 0.0),
        t,
    };
    let rate = smooth_patch::SectionRate {
        p1: vector(dx * boss, dy * boss, dz),
        p2: vector(dx, radius * cos * FRAC_PI_2, -radius * sin * FRAC_PI_2),
        center: vector(dx, dy, dz),
    };
    (section, rate)
}

use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, face_vertices, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, Wire};

use crate::body_edit::EditScope;
use crate::builder_utils::add_certified_curve_edge;
use crate::spine::Spine;
use crate::trimmer::{self, CutPiece};
use crate::{BlendEngine, BlendFaceOrigins, BlendResult};

struct Sources {
    top: FaceId,
    wall: FaceId,
    torus: FaceId,
    vertical: FaceId,
    boss: FaceId,
    end: FaceId,
    line: EdgeId,
    joint: VertexId,
    far: VertexId,
    frame: CornerFrame,
    boss_radius: f64,
    radii: CornerRadii,
    far_x: f64,
    mitre: Vec<EdgeId>,
    /// The boss's boundary as one walk, when it is stored as touching
    /// cycles (a unified boss wall: the part beside the block, the seam slit
    /// and the ring above it) that splice into its outer walk; `None` when
    /// the boss is stored as one wire.
    boss_walk: Option<Vec<OrientedEdge>>,
    /// Whether that walk's boss leans off its axis along an edge it shares
    /// with the seam band ([`seam_contacts_axial`]).
    leaning_contact: bool,
}

fn invalid(reason: impl Into<String>) -> BlendError {
    BlendError::InvalidInput {
        reason: reason.into(),
    }
}
fn coord(point: Point3, frame: CornerFrame) -> Vec3 {
    let delta = point - frame.origin;
    Vec3::new(delta.dot(frame.x), delta.dot(frame.y), delta.dot(frame.z))
}

fn detect(
    topo: &Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    spine: &Spine,
    radius: f64,
) -> Result<Option<Sources>, BlendError> {
    let source_faces = solid_faces(topo, solid)?;
    let mut touched = Vec::new();
    for &edge in spine.edges() {
        touched.extend_from_slice(adjacency.faces_for_edge(edge));
    }
    touched.compact_sort_unstable_by_key(|face| face.index());
    touched.dedup();
    // The shoulder and seam bands may have radii of their own (see the
    // module documentation); `radius` is the convex round's.
    let tori: Vec<_> = touched
        .iter()
        .copied()
        .filter(|face| {
            topo.face(*face)
                .is_ok_and(|f| f.is_reversed() && matches!(f.surface(), FaceSurface::Torus(_)))
        })
        .collect();
    let Some(torus) = single_or_equal(topo, &tori, radius)? else {
        return Ok(None);
    };
    let torus = &torus;
    let torus_data = topo.face(*torus)?;
    let FaceSurface::Torus(ts) = torus_data.surface() else {
        return Ok(None);
    };
    let mut found = None;
    for &line in spine.edges() {
        if !matches!(topo.edge(line)?.curve(), EdgeCurve::Line) {
            continue;
        }
        let [a, b] = adjacency.faces_for_edge(line) else {
            continue;
        };
        let (Some(na), Some(nb)) = (
            topo.face(*a)?.effective_plane_normal(),
            topo.face(*b)?.effective_plane_normal(),
        ) else {
            continue;
        };
        let (top, wall, z, y) =
            if na.cross(ts.z_axis()).length() < 1e-10 && na.dot(nb).abs() < 1e-10 {
                (*a, *b, na, -nb)
            } else if nb.cross(ts.z_axis()).length() < 1e-10 && na.dot(nb).abs() < 1e-10 {
                (*b, *a, nb, -na)
            } else {
                continue;
            };
        if found.is_some() {
            return Ok(None);
        }
        found = Some((line, top, wall, z, y));
    }
    let Some((line, top, wall, z, y)) = found else {
        return Ok(None);
    };
    let ts_edges = face_edges(topo, *torus)?;
    let mut verticals = Vec::new();
    for &face in &touched {
        let f = topo.face(face)?;
        if f.is_reversed()
            && matches!(f.surface(),FaceSurface::Cylinder(c) if c.axis().cross(z).length()<1e-10)
            && face_edges(topo, face)?
                .iter()
                .any(|edge| ts_edges.contains(edge))
        {
            verticals.push(face);
        }
    }
    let Some(vertical) = single_or_equal(topo, &verticals, radius)? else {
        return Ok(None);
    };
    let vertical = &vertical;
    let vertical_edges = face_edges(topo, *vertical)?;
    let FaceSurface::Cylinder(vertical_surface) = topo.face(*vertical)?.surface() else {
        return Ok(None);
    };
    let radii = CornerRadii {
        convex: radius,
        seam: vertical_surface.radius(),
        shoulder: ts.minor_radius(),
    };
    // Equal radii, or a seam and shoulder that differ (whatever the round):
    // a round of its own between an equal seam and shoulder rides into the
    // seam band instead (`fillet_into_seam_band`).
    let tolerance = 1e-7;
    let equal =
        (radii.seam - radius).abs() < tolerance && (radii.shoulder - radius).abs() < tolerance;
    if !equal && (radii.seam - radii.shoulder).abs() < tolerance {
        return Ok(None);
    }
    let radii = if equal {
        CornerRadii::equal(radius)
    } else {
        radii
    };
    let boss_radius = ts.major_radius() - radii.shoulder;
    if boss_radius <= 0.0 {
        return Ok(None);
    }
    let bosses:Vec<_>=source_faces.iter().copied().filter(|face|topo.face(*face).is_ok_and(|f|!f.is_reversed()&&matches!(f.surface(),FaceSurface::Cylinder(c) if (c.radius()-boss_radius).abs()<1e-7&&c.axis().cross(z).length()<1e-10))&&face_edges(topo,*face).is_ok_and(|edges|edges.iter().any(|edge|ts_edges.contains(edge))&&edges.iter().any(|edge|vertical_edges.contains(edge)))).collect();
    let [boss] = bosses.as_slice() else {
        return Ok(None);
    };
    let FaceSurface::Cylinder(boss_surface) = topo.face(*boss)?.surface() else {
        return Ok(None);
    };
    if (ts.center() - boss_surface.origin()).cross(z).length() > 1e-7 {
        return Ok(None);
    }
    let on_wall = vertical_surface.origin() - boss_surface.origin() + y * radii.seam;
    let along = on_wall - z * on_wall.dot(z);
    let x = along.normalize()?;
    if x.dot(y).abs() > 1e-10 || x.dot(z).abs() > 1e-10 {
        return Ok(None);
    }
    let edge = topo.edge(line)?;
    let pa = topo.vertex(edge.start())?.point();
    let pb = topo.vertex(edge.end())?.point();
    let h = (pa - boss_surface.origin()).dot(z);
    if (pb - pa).dot(y).abs() > 1e-7 || (pb - pa).dot(z).abs() > 1e-7 {
        return Ok(None);
    }
    let origin = boss_surface.origin() + z * (h - radius);
    let frame = CornerFrame { origin, x, y, z };
    let expected = ((boss_radius + radii.seam).powi(2) - radii.seam * radii.seam).sqrt();
    if (along.length() - expected).abs() > 1e-7
        || ((ts.center() - origin).dot(z) - (radius + radii.shoulder)).abs() > 1e-7
    {
        return Ok(None);
    }
    // Where the patch leaves the top: the round must reach past it.
    let top_reach = ((boss_radius + radii.shoulder).powi(2) - radius * radius).sqrt();
    if !top_reach.is_finite() {
        return Ok(None);
    }
    let (far, far_point) = if coord(pa, frame).x() > coord(pb, frame).x() {
        (edge.start(), pa)
    } else {
        (edge.end(), pb)
    };
    let far_x = coord(far_point, frame).x();
    if far_x <= expected.max(top_reach) + 1e-7 {
        return Ok(None);
    }
    let ends: Vec<_> = source_faces
        .iter()
        .copied()
        .filter(|face| {
            *face != top
                && *face != wall
                && topo.face(*face).is_ok_and(|f| {
                    f.effective_plane_normal()
                        .is_some_and(|n| n.cross(x).length() < 1e-10)
                })
                && face_vertices(topo, *face).is_ok_and(|vertices| vertices.contains(&far))
        })
        .collect();
    let [end] = ends.as_slice() else {
        return Ok(None);
    };
    for face in [top, wall, *torus, *vertical, *end] {
        if !topo.face(face)?.inner_wires().is_empty() {
            return Ok(None);
        }
    }
    let boss_walk = if topo.face(*boss)?.inner_wires().is_empty() {
        None
    } else {
        let Some(walk) = spliced_boss_walk(topo, *boss)? else {
            return Ok(None);
        };
        Some(walk)
    };
    let leaning_contact =
        boss_walk.is_some() && !seam_contacts_axial(topo, *boss, &vertical_edges, z)?;
    let tv = face_vertices(topo, *torus)?;
    let vv = face_vertices(topo, *vertical)?;
    let joints: Vec<_> = face_vertices(topo, *boss)?
        .into_iter()
        .filter(|vertex| tv.contains(vertex) && vv.contains(vertex))
        .collect();
    let [joint] = joints.as_slice() else {
        return Ok(None);
    };
    let mitre = ts_edges
        .into_iter()
        .filter(|edge| vertical_edges.contains(edge))
        .collect::<Vec<_>>();
    if mitre.is_empty() {
        return Ok(None);
    }
    Ok(Some(Sources {
        top,
        wall,
        torus: *torus,
        vertical: *vertical,
        boss: *boss,
        end: *end,
        line,
        joint: *joint,
        far,
        frame,
        boss_radius,
        radii,
        far_x,
        mitre,
        boss_walk,
        leaning_contact,
    }))
}

/// The boss face's boundary as one walk, when its inner wires are touching
/// cycles that all splice into its outer walk: what `unify_faces` leaves of
/// a boss wall that stands beside the block and rises above its top with
/// its seam off the block (the part beside the block, the seam slit and the
/// ring above it; see [`remus_topology::touching_cycles`]). The walk holds
/// the same oriented edges, so it bounds the same region. `None` when any
/// cycle stays a hole.
fn spliced_boss_walk(
    topo: &Topology,
    boss: FaceId,
) -> Result<Option<Vec<OrientedEdge>>, BlendError> {
    let walks = remus_topology::touching_cycles::chart_walks(topo, topo.face(boss)?, true)?;
    Ok((walks.spliced && walks.holes.is_empty()).then_some(walks.outer))
}

/// Whether every edge the boss shares with the seam band is an axial ruling,
/// within the `1e-7` the corner's roots are split at.
///
/// The seam band once welded its boss contact's foot to the boss seam's foot
/// when the seam stood within its touch distance of the contact (a millionth
/// of the band's rail radius), so the contact ran from the seam's foot to its
/// own top: a line leaning off the axis by up to that distance. It now keeps
/// the contact on its ruling (`seam_chain`); a leaning contact that reaches
/// the corner all the same leaves its closed-form contact roots nothing to
/// meet within the split tolerance, so the corner refuses it (see
/// [`blend`]).
fn seam_contacts_axial(
    topo: &Topology,
    boss: FaceId,
    vertical_edges: &[EdgeId],
    z: Vec3,
) -> Result<bool, BlendError> {
    for edge in face_edges(topo, boss)? {
        if !vertical_edges.contains(&edge) {
            continue;
        }
        let data = topo.edge(edge)?;
        if !matches!(data.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
        let pa = topo.vertex(data.start())?.point();
        let pb = topo.vertex(data.end())?.point();
        if (pb - pa).cross(z).length() > 1e-7 {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The one candidate band, or the one of the call's radius among several.
fn single_or_equal(
    topo: &Topology,
    candidates: &[FaceId],
    radius: f64,
) -> Result<Option<FaceId>, BlendError> {
    if let [only] = candidates {
        return Ok(Some(*only));
    }
    let mut equal = Vec::new();
    for &face in candidates {
        let surface = topo.face(face)?.surface();
        let band = if let FaceSurface::Torus(t) = surface {
            t.minor_radius()
        } else if let FaceSurface::Cylinder(c) = surface {
            c.radius()
        } else {
            continue;
        };
        if (band - radius).abs() < 1e-7 {
            equal.push(face);
        }
    }
    Ok(match equal.as_slice() {
        [only] => Some(*only),
        _ => None,
    })
}

fn contact_curve(points: Vec<Point3>) -> Result<NurbsCurve, BlendError> {
    let n = points.len();
    let mut knots = vec![0.0, 0.0];
    for i in 1..n - 1 {
        knots.push(i as f64 / (n - 1) as f64);
    }
    knots.extend([1.0, 1.0]);
    Ok(NurbsCurve::new(1, knots, points, vec![1.0; n])?)
}
/// Most spans the smooth equal-radius carrier may take.
const SMOOTH_MAX_SPANS: usize = 1024;

/// The corner patch's carrier, its contact curves and the sections the
/// rest of the corner is cut along.
struct Carrier {
    surface: remus_math::nurbs::surface::NurbsSurface,
    /// Contact along the boss (the carrier's `u = 0` row).
    boss: NurbsCurve,
    /// Contact along the round (the carrier's `u = 1` row).
    strip: NurbsCurve,
    /// The seam cylinder's latitude section.
    first: CircSection,
    /// The shoulder torus's meridian section.
    last: CircSection,
    /// A section in the middle of the corner (orients the face).
    middle: CircSection,
    /// The boss seam's crossing: its parameter on the boss contact and its
    /// point there.
    seam: Option<(f64, Point3)>,
}

/// Deviation an equal-radius carrier is held to ([`carrier_target`]),
/// from its exact end sections' contacts.
fn smooth_target(frame: CornerFrame, boss_radius: f64, radius: f64) -> f64 {
    let (first, last) = (
        section_at(frame, boss_radius, radius, 0.0),
        section_at(frame, boss_radius, radius, 1.0),
    );
    carrier_target(&[first.p1, first.p2, last.p1, last.p2], radius)
}

/// Largest `r κ (d · N)` over an equal corner's sections: `κ` the spine's
/// curvature, `N` its principal normal, `d` a unit radius from the ball's
/// centre to a point of the section's arc.
///
/// The pipe of radius `r` about a spine is regular where `1 - r κ (d · N)`
/// is positive and turns inside out where it is negative, so the corner
/// folds exactly when this reaches one. Each section lies in the spine's
/// normal plane, so `d · N` over its arc peaks at one where `N` points
/// into the arc and at the nearer contact otherwise. The spine depends only
/// on the two radii; its curvature is taken from the closed form's first and
/// second derivatives, the largest value located on a fine grid in `t` and
/// refined by golden section beside it.
fn equal_fold_measure(boss_radius: f64, radius: f64) -> f64 {
    const GRID: u32 = 2048;
    let measure = |t: f64| fold_measure_at(boss_radius, radius, t);
    let step = 1.0 / f64::from(GRID);
    let mut best = (f64::NEG_INFINITY, 0.0);
    for i in 0..=GRID {
        let t = f64::from(i) * step;
        let value = measure(t);
        if value.is_nan() {
            return f64::INFINITY;
        }
        if value > best.0 {
            best = (value, t);
        }
    }
    let (mut lo, mut hi) = ((best.1 - step).max(0.0), (best.1 + step).min(1.0));
    let phi = 0.5 * (5.0f64.sqrt() - 1.0);
    for _ in 0..60 {
        let (c, d) = (hi - phi * (hi - lo), lo + phi * (hi - lo));
        if measure(c) > measure(d) {
            hi = d;
        } else {
            lo = c;
        }
    }
    best.0.max(measure(f64::midpoint(lo, hi)))
}

/// `r κ (d · N)`'s largest over the equal corner's section at `t`
/// ([`equal_fold_measure`]).
fn fold_measure_at(boss_radius: f64, r: f64, t: f64) -> f64 {
    let w = FRAC_PI_2;
    let (sin, cos) = ((t - 1.0) * w).sin_cos();
    let offset = boss_radius + r;
    let y = r.mul_add(2.0 * sin, r);
    let z = 2.0 * r * cos;
    let x = offset.mul_add(offset, -y * y).sqrt();
    let (dy, dz) = (2.0 * r * cos * w, -2.0 * r * sin * w);
    let dx = -y * dy / x;
    let (ddy, ddz) = (-2.0 * r * sin * w * w, -2.0 * r * cos * w * w);
    // x² + y² = (R + r)², differentiated twice.
    let ddx = -dx.mul_add(dx, dy.mul_add(dy, y * ddy)) / x;
    let (d1, d2) = (Vec3::new(dx, dy, dz), Vec3::new(ddx, ddy, ddz));
    let speed = d1.length();
    let Ok(tangent) = d1.normalize() else {
        return f64::INFINITY;
    };
    let curvature = d1.cross(d2).length() / (speed * speed * speed);
    let Ok(normal) = (d2 - tangent * d2.dot(tangent)).normalize() else {
        // A straight stretch of spine cannot fold.
        return 0.0;
    };
    let centre = Vec3::new(x, y, z);
    let boss = boss_radius / offset;
    let (Ok(a), Ok(b)) = (
        (Vec3::new(x * boss, y * boss, z) - centre).normalize(),
        (Vec3::new(x, r.mul_add(sin, r), r * cos) - centre).normalize(),
    ) else {
        return f64::INFINITY;
    };
    let turn = a.cross(b);
    let inside = a.cross(normal).dot(turn) >= 0.0 && normal.cross(b).dot(turn) >= 0.0;
    let along = if inside {
        1.0
    } else {
        a.dot(normal).max(b.dot(normal))
    };
    r * curvature * along
}

/// The exact rolling section of a recorded corner at `t` (see
/// [`BossCornerBall`]).
pub fn recorded_section(record: &BossCornerBall, t: f64) -> CircSection {
    let frame = CornerFrame {
        origin: record.origin,
        x: record.x,
        y: record.y,
        z: record.z,
    };
    section_at(frame, record.boss_radius, record.radius, t)
}

/// The equal-radius corner's smooth carrier, with the record cap
/// reconstruction regenerates its sections from: refused where the corner
/// folds. A corner asked for again is served from [`fit_memo`].
fn recorded_patch(
    frame: CornerFrame,
    boss_radius: f64,
    radius: f64,
    seam: Option<f64>,
) -> Result<smooth_patch::SmoothPatch, BlendError> {
    fit_memo::patch(fit_memo::Key::new(frame, boss_radius, radius, seam), || {
        fitted_patch(frame, boss_radius, radius, seam)
    })
}

/// [`recorded_patch`], always fitted afresh.
fn fitted_patch(
    frame: CornerFrame,
    boss_radius: f64,
    radius: f64,
    seam: Option<f64>,
) -> Result<smooth_patch::SmoothPatch, BlendError> {
    // A boss small against the ball bends the spine tighter than the
    // ball: the rolling-ball surface itself folds, and no patch through
    // its sections rides it.
    if equal_fold_measure(boss_radius, radius) >= 1.0 {
        return Err(invalid(format!(
            "boss corner envelope folds: an R{radius} ball cannot roll round an R{boss_radius} boss"
        )));
    }
    let section = |t: f64| Ok(rolling_section(frame, boss_radius, radius, t));
    let mut patch = smooth_patch::fit(
        section,
        seam.as_slice(),
        smooth_target(frame, boss_radius, radius),
        SMOOTH_MAX_SPANS,
    )?;
    let record = BossCornerBall {
        origin: frame.origin,
        x: frame.x,
        y: frame.y,
        z: frame.z,
        boss_radius,
        radius,
        target: patch.target,
        stations: patch.stations.clone(),
    };
    patch.surface = patch
        .surface
        .with_generator(SurfaceGenerator::BossCornerBall(record));
    Ok(patch)
}

/// The carrier `record` generates: the builder's Hermite net through the
/// closed form at the record's stations, bit for bit as the builder fitted
/// it in the record's frame. A record whose rolling-ball surface folds is
/// refused, as the builder refuses the corner: restored provenance passes
/// the same guard.
///
/// # Errors
/// [`BlendError::UnrecordedCorner`] for a folding record; a section the
/// closed form refuses.
pub fn regenerated_carrier(
    record: &BossCornerBall,
) -> Result<remus_math::nurbs::surface::NurbsSurface, BlendError> {
    if equal_fold_measure(record.boss_radius, record.radius) >= 1.0 {
        return Err(BlendError::UnrecordedCorner {
            reason: "its record describes a folding corner",
        });
    }
    let frame = CornerFrame {
        origin: record.origin,
        x: record.x,
        y: record.y,
        z: record.z,
    };
    let (boss_radius, radius) = (record.boss_radius, record.radius);
    smooth_patch::assemble_at(
        |t| Ok(rolling_section(frame, boss_radius, radius, t)),
        &record.stations,
    )
}

/// The corner's carrier. Equal radii take the smooth patch (cubic Hermite
/// across exact stations, G1, deviation measured and disclosed); unequal
/// radii keep the sampled degree-(2, 1) band through 513 exact sections,
/// whose stations the blend group reads back as a variable-radius carrier.
fn carrier(source: &Sources, radius: f64, seam: Option<f64>) -> Result<Carrier, BlendError> {
    let (frame, boss_radius) = (source.frame, source.boss_radius);
    if source.radii.is_equal() {
        let patch = recorded_patch(frame, boss_radius, radius, seam)?;
        log::debug!(
            target: "remus_approx",
            "fillet: equal-radius boss corner is a G1 cubic carrier through {} closed-form rolling sections, sampled max deviation {:.3e} (contacts {:.3e}), target {:.3e}",
            patch.stations.len(),
            patch.deviation,
            patch.contact_deviation,
            patch.target
        );
        return Ok(Carrier {
            boss: patch.contact(true)?,
            strip: patch.contact(false)?,
            surface: patch.surface,
            first: section_at(frame, boss_radius, radius, 0.0),
            last: section_at(frame, boss_radius, radius, 1.0),
            middle: section_at(frame, boss_radius, radius, 0.5),
            seam: seam.map(|t| (t, section_at(frame, boss_radius, radius, t).p1)),
        });
    }
    let mut samples = sections_with_radii(frame, boss_radius, source.radii, 513)?;
    if folds(&samples) {
        return Err(invalid(format!(
            "boss corner envelope folds: a ball growing from R{} to R{} cannot ride an R{} round",
            source.radii.seam, source.radii.shoulder, source.radii.convex
        )));
    }
    let seam_station = if let Some(parameter) = seam {
        samples.push(section_with_radii(
            frame,
            boss_radius,
            source.radii,
            parameter,
        )?);
        samples.compact_sort_by(|a, b| a.t.total_cmp(&b.t));
        samples.dedup_by(|a, b| (a.t - b.t).abs() < 1e-12);
        Some(
            samples
                .iter()
                .position(|section| (section.t - parameter).abs() < 1e-12)
                .ok_or_else(|| invalid("boss seam station missing"))?,
        )
    } else {
        None
    };
    log::debug!(target:"remus_approx","fillet: unequal-radius boss corner uses {} closed-form rolling sections and a sampled NURBS band",samples.len());
    #[allow(clippy::cast_precision_loss)]
    let seam =
        seam_station.map(|index| (index as f64 / (samples.len() - 1) as f64, samples[index].p1));
    Ok(Carrier {
        surface: crate::walker::approximate_blend_surface_linear_v(&samples)?,
        boss: contact_curve(samples.iter().map(|section| section.p1).collect())?,
        strip: contact_curve(samples.iter().map(|section| section.p2).collect())?,
        first: samples[0].clone(),
        last: samples[samples.len() - 1].clone(),
        middle: samples[samples.len() / 2].clone(),
        seam,
    })
}
fn minor_arc(
    topo: &mut Topology,
    a: VertexId,
    b: VertexId,
    center: Point3,
    radius: f64,
) -> Result<EdgeId, BlendError> {
    let va = topo.vertex(a)?.point() - center;
    let vb = topo.vertex(b)?.point() - center;
    let axis = va.cross(vb).normalize()?;
    let circle = Circle3D::new_with_ref(center, axis, radius, va)?;
    let angle = circle
        .project(topo.vertex(b)?.point())
        .rem_euclid(std::f64::consts::TAU);
    if angle <= 0.0 || angle >= std::f64::consts::PI {
        return Err(invalid("boss corner requires minor end arcs"));
    }
    add_certified_curve_edge(topo, a, b, EdgeCurve::Circle(circle), (0.0, angle))
}
fn current(map: &remus_math::det_hash::DetHashMap<FaceId, FaceId>, face: FaceId) -> FaceId {
    map.get(&face).copied().unwrap_or(face)
}
fn cut(
    topo: &mut Topology,
    map: &mut remus_math::det_hash::DetHashMap<FaceId, FaceId>,
    face: FaceId,
    a: VertexId,
    b: VertexId,
    edge: EdgeId,
    avoid: &[EdgeId],
) -> Result<(), BlendError> {
    let live = current(map, face);
    let wire = topo.wire(topo.face(live)?.outer_wire())?.edges().to_vec();
    let index = |vertex| {
        wire.iter()
            .position(|oe| {
                topo.edge(oe.edge())
                    .is_ok_and(|e| oe.oriented_start(e) == vertex)
            })
            .ok_or_else(|| invalid("boss-corner cut root missing from source wire"))
    };
    let (from, to) = (index(a)?, index(b)?);
    let image = trimmer::cut_face(
        topo,
        live,
        &wire,
        &[CutPiece {
            from,
            to,
            edges: vec![OrientedEdge::new(edge, true)],
        }],
        avoid,
    )?;
    crate::body_edit::carry_unchanged_uses(topo, live, image)?;
    map.insert(face, image);
    Ok(())
}
fn incident_edges(
    topo: &Topology,
    face: FaceId,
    vertex: VertexId,
) -> Result<Vec<EdgeId>, BlendError> {
    Ok(topo
        .wire(topo.face(face)?.outer_wire())?
        .edges()
        .iter()
        .filter_map(|oe| {
            topo.edge(oe.edge())
                .ok()
                .filter(|e| e.start() == vertex || e.end() == vertex)
                .map(|_| oe.edge())
        })
        .collect())
}
fn anchored_face(
    topo: &mut Topology,
    mut edges: Vec<OrientedEdge>,
    surface: FaceSurface,
    desired: Vec3,
    probe: Point3,
    anchor: EdgeId,
    neighbour: FaceId,
) -> Result<FaceId, BlendError> {
    let uv = surface
        .project_point(probe)
        .ok_or_else(|| invalid("new boss-corner face has no chart"))?;
    let reversed = surface.normal(uv.0, uv.1).dot(desired) < 0.0;
    let adjacent = topo.face(neighbour)?;
    let uses: Vec<_> = topo
        .wire(adjacent.outer_wire())?
        .edges()
        .iter()
        .filter(|oe| oe.edge() == anchor)
        .collect();
    let [use_] = uses.as_slice() else {
        return Err(invalid(
            "new boss-corner anchor is not a unique boundary use",
        ));
    };
    let opposite = use_.is_forward() == adjacent.is_reversed();
    let own = edges
        .iter()
        .find(|oe| oe.edge() == anchor)
        .ok_or_else(|| invalid("new boss-corner anchor is absent"))?;
    if (own.is_forward() != reversed) != opposite {
        edges = edges
            .into_iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
    }
    let wire = topo.add_wire(Wire::new(edges, true)?);
    let mut face = Face::new(wire, vec![], surface);
    face.set_reversed(reversed);
    Ok(topo.add_face(face))
}

/// Equivalent support-first construction for an equal-radius mixed ridge.
/// `None` leaves all other ridge families to their existing builder.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub fn blend(
    topo: &mut Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    spine: &Spine,
    radius: f64,
) -> Result<Option<BlendResult>, BlendError> {
    if !topo.solid(solid)?.inner_shells().is_empty() {
        return Ok(None);
    }
    let Some(source) = detect(topo, solid, adjacency, spine, radius)? else {
        return Ok(None);
    };
    log::debug!(
        "{} boss corner qualified: seam={} shoulder={} convex={} top={} wall={} torus={} vertical={} boss={} end={}",
        if source.radii.is_equal() {
            "equal radius"
        } else {
            "unequal radius"
        },
        source.radii.seam,
        source.radii.shoulder,
        source.radii.convex,
        source.top.index(),
        source.wall.index(),
        source.torus.index(),
        source.vertical.index(),
        source.boss.index(),
        source.end.index()
    );
    let original = solid_faces(topo, solid)?;
    let seam = crossed_seam(topo, adjacency, &source, radius)?;
    // A seam band whose boss contact leans off its ruling leaves the corner
    // no contact to cut within the split tolerance, and a ruled band built
    // over it instead would carry the lean: refuse before anything changes.
    if source.leaning_contact {
        return Err(invalid(if seam.is_some() {
            "boss seam band's contact leans onto a boss seam crossing the corner"
        } else {
            "boss seam band's contact leans off its ruling"
        }));
    }
    let carrier = carrier(&source, radius, seam.map(|(_, _, parameter)| parameter))?;
    let (first, last) = (&carrier.first, &carrier.last);
    let frame = source.frame;
    let ew = frame.origin + frame.x * source.far_x;
    let et = ew + frame.y * radius + frame.z * radius;
    let mut scope = EditScope::new(topo, original.iter().copied())?;
    let mut map = remus_math::det_hash::DetHashMap::default();
    // A boss stored as touching cycles is cut as its one walk: every cut
    // below reads the outer wire, where the cycles holding the contacts and
    // the old joint may not lie. The result keeps the walk, as the
    // merged-boss retry's private body does.
    if let Some(walk) = &source.boss_walk {
        scope
            .edit(&mut map)
            .rewalk_input_face(topo, source.boss, walk.clone())?;
    }
    let mut nodes = Vec::new();
    for (face, point) in [
        (source.wall, first.p2),
        (source.top, last.p2),
        (source.boss, first.p1),
        (source.boss, last.p1),
        (source.end, ew),
        (source.end, et),
    ] {
        let live = current(&map, face);
        let mut edit = scope.edit(&mut map);
        nodes.push(
            trimmer::split_body_boundary_at(topo, &mut edit, live, point, 1e-7)?.ok_or_else(
                || {
                    invalid(format!(
                        "boss-corner root could not be split on face {} at {:?}",
                        face.index(),
                        point
                    ))
                },
            )?,
        );
    }
    let [a, b, c, d, ew, et]: [VertexId; 6] = nodes
        .try_into()
        .map_err(|_| invalid("boss-corner node count"))?;
    let bottom = minor_arc(topo, c, a, first.center, first.radius)?;
    let top = minor_arc(topo, d, b, last.center, last.radius)?;
    let far_center = frame.origin + frame.x * source.far_x + frame.y * radius;
    let end = minor_arc(topo, ew, et, far_center, radius)?;
    let wall = topo.add_edge(Edge::new(a, ew, EdgeCurve::Line));
    let flat = topo.add_edge(Edge::new(b, et, EdgeCurve::Line));
    let boss_curve = carrier.boss;
    let (boss_edges, seam_vertex) = if let Some((parameter, point)) = carrier.seam {
        let vertex = topo.add_vertex(remus_topology::vertex::Vertex::new(point, 1e-7));
        let before = add_certified_curve_edge(
            topo,
            c,
            vertex,
            EdgeCurve::NurbsCurve(boss_curve.clone()),
            (0.0, parameter),
        )?;
        let after = add_certified_curve_edge(
            topo,
            vertex,
            d,
            EdgeCurve::NurbsCurve(boss_curve),
            (parameter, 1.0),
        )?;
        (vec![before, after], Some(vertex))
    } else {
        (
            vec![add_certified_curve_edge(
                topo,
                c,
                d,
                EdgeCurve::NurbsCurve(boss_curve),
                (0.0, 1.0),
            )?],
            None,
        )
    };
    let strip =
        add_certified_curve_edge(topo, a, b, EdgeCurve::NurbsCurve(carrier.strip), (0.0, 1.0))?;
    cut(topo, &mut map, source.wall, a, ew, wall, &[source.line])?;
    cut(topo, &mut map, source.top, b, et, flat, &[source.line])?;
    let avoid = incident_edges(topo, current(&map, source.end), source.far)?;
    cut(topo, &mut map, source.end, ew, et, end, &avoid)?;
    if let (Some((seam, lower, _)), Some(vertex)) = (seam, seam_vertex) {
        replace_boss_boundary_with_seam(
            topo,
            &mut map,
            &source,
            c,
            d,
            &boss_edges,
            seam,
            lower,
            vertex,
        )?;
    } else {
        let avoid = incident_edges(topo, current(&map, source.boss), source.joint)?;
        cut(topo, &mut map, source.boss, c, d, boss_edges[0], &avoid)?;
    }
    cut(topo, &mut map, source.vertical, c, a, bottom, &source.mitre)?;
    cut(topo, &mut map, source.torus, d, b, top, &source.mitre)?;
    let convex = FaceSurface::Cylinder(CylindricalSurface::new(
        frame.origin + frame.y * radius,
        frame.x,
        radius,
    )?);
    let desired = (-frame.y + frame.z).normalize()?;
    let probe = far_center - frame.x * ((source.far_x - coord(first.p2, frame).x()) * 0.5)
        + desired * radius;
    let convex = anchored_face(
        topo,
        vec![
            OrientedEdge::new(wall, true),
            OrientedEdge::new(end, true),
            OrientedEdge::new(flat, false),
            OrientedEdge::new(strip, false),
        ],
        convex,
        desired,
        probe,
        wall,
        current(&map, source.wall),
    )?;
    let surface = FaceSurface::Nurbs(carrier.surface);
    let mid = &carrier.middle;
    let probe = surface
        .evaluate(0.5, 0.5)
        .ok_or_else(|| invalid("boss corner midpoint missing"))?;
    let desired = (mid.center
        - Point3::new(
            (mid.p1.x() + mid.p2.x()) * 0.5,
            (mid.p1.y() + mid.p2.y()) * 0.5,
            (mid.p1.z() + mid.p2.z()) * 0.5,
        ))
    .normalize()?;
    let corner = anchored_face(
        topo,
        boss_edges
            .iter()
            .map(|&edge| OrientedEdge::new(edge, true))
            .chain([
                OrientedEdge::new(top, true),
                OrientedEdge::new(strip, false),
                OrientedEdge::new(bottom, false),
            ])
            .collect(),
        surface,
        desired,
        probe,
        boss_edges[0],
        current(&map, source.boss),
    )?;
    let faces = original
        .iter()
        .map(|&face| current(&map, face))
        .chain([convex, corner])
        .collect();
    let shell = topo.add_shell(Shell::new(faces)?);
    let result = topo.add_solid(Solid::new(shell, vec![]));
    Ok(Some(BlendResult {
        solid: result,
        succeeded: spine.edges().to_vec(),
        failed: vec![],
        is_partial: false,
        skipped: Vec::new(),
        engine: BlendEngine::Walking,
        face_origins: Some(BlendFaceOrigins {
            survived: original
                .iter()
                .map(|&face| (face, current(&map, face)))
                .collect(),
            deleted: vec![],
            created: vec![
                (convex, vec![source.top, source.wall]),
                (
                    corner,
                    vec![
                        source.top,
                        source.wall,
                        source.boss,
                        source.torus,
                        source.vertical,
                    ],
                ),
            ],
            created_unattributed: vec![],
        }),
    }))
}

fn crossed_seam(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    source: &Sources,
    radius: f64,
) -> Result<Option<(EdgeId, VertexId, f64)>, BlendError> {
    let mut found = None;
    let mut seen = std::collections::BTreeSet::new();
    for edge in face_edges(topo, source.boss)? {
        if !seen.insert(edge) {
            continue;
        }
        let faces = adjacency.faces_for_edge(edge);
        if faces.len() != 2 || faces[0] != source.boss || faces[1] != source.boss {
            continue;
        }
        let data = topo.edge(edge)?;
        if !matches!(data.curve(), EdgeCurve::Line) {
            return Err(invalid("boss seam is not an axial ruling"));
        }
        let pa = topo.vertex(data.start())?.point();
        let pb = topo.vertex(data.end())?.point();
        if (pb - pa).cross(source.frame.z).length() > 1e-7 {
            return Err(invalid("boss seam is not parallel to its axis"));
        }
        let local = coord(pa, source.frame);
        if local.x() <= 0.0 {
            continue;
        }
        let t = if source.radii.is_equal() {
            let cy = local.y() * (source.boss_radius + radius) / source.boss_radius;
            if cy <= -radius + 1e-8 || cy >= radius - 1e-8 {
                continue;
            }
            (((cy - radius) / (2.0 * radius)).asin() + FRAC_PI_2) / FRAC_PI_2
        } else {
            let Some(t) = seam_station(source, local.y().atan2(local.x())) else {
                continue;
            };
            t
        };
        let lower = if coord(pa, source.frame).z() < coord(pb, source.frame).z() {
            data.start()
        } else {
            data.end()
        };
        if found.is_some() {
            return Err(invalid("multiple boss seams cross the corner"));
        }
        found = Some((edge, lower, t));
    }
    Ok(found)
}
/// The corner station whose boss contact lies at angle `target` about the
/// boss axis (from the frame's X towards its Y), strictly inside the corner;
/// the contact's angle is the centre's, and rises monotonically.
fn seam_station(source: &Sources, target: f64) -> Option<f64> {
    let angle = |t: f64| {
        let ([x, y, _], _, _, _) = spine_with_radii(source.boss_radius, source.radii, t);
        y.atan2(x)
    };
    let (lo, hi) = (angle(0.0), angle(1.0));
    let margin = 1e-8 / source.boss_radius;
    if !(lo + margin..=hi - margin).contains(&target) {
        return None;
    }
    let (mut a, mut b) = (0.0f64, 1.0f64);
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if angle(m) < target {
            a = m;
        } else {
            b = m;
        }
        if b - a < 1e-15 {
            break;
        }
    }
    Some(0.5 * (a + b))
}

fn boundary_arc(wire: &[OrientedEdge], a: usize, b: usize) -> Vec<OrientedEdge> {
    let mut arc = Vec::new();
    let mut pos = a;
    while pos != b {
        arc.push(wire[pos]);
        pos = (pos + 1) % wire.len();
    }
    arc
}
#[allow(clippy::too_many_arguments)]
fn replace_boss_boundary_with_seam(
    topo: &mut Topology,
    map: &mut remus_math::det_hash::DetHashMap<FaceId, FaceId>,
    source: &Sources,
    c: VertexId,
    d: VertexId,
    contacts: &[EdgeId],
    seam: EdgeId,
    lower: VertexId,
    vertex: VertexId,
) -> Result<(), BlendError> {
    let face_id = current(map, source.boss);
    let face = topo.face(face_id)?;
    let surface = face.surface().clone();
    let reversed = face.is_reversed();
    let inner = face.inner_wires().to_vec();
    let wire = topo.wire(face.outer_wire())?.edges().to_vec();
    let position = |vertex| {
        wire.iter()
            .position(|oe| {
                topo.edge(oe.edge())
                    .is_ok_and(|edge| oe.oriented_start(edge) == vertex)
            })
            .ok_or_else(|| invalid("boss contact root missing from periodic wire"))
    };
    let (pc, pd) = (position(c)?, position(d)?);
    let cd = boundary_arc(&wire, pc, pd);
    let dc = boundary_arc(&wire, pd, pc);
    let has_joint = |arc: &[OrientedEdge]| {
        arc.iter().any(|oe| {
            topo.edge(oe.edge())
                .is_ok_and(|edge| edge.start() == source.joint || edge.end() == source.joint)
        })
    };
    let (mut kept, consumed, forward) = match (has_joint(&cd), has_joint(&dc)) {
        (true, false) => (dc, cd, true),
        (false, true) => (cd, dc, false),
        _ => return Err(invalid("boss corner does not isolate its old joint")),
    };
    let occurrences: Vec<_> = consumed
        .iter()
        .enumerate()
        .filter_map(|(index, oe)| (oe.edge() == seam).then_some(index))
        .collect();
    let [first, last] = occurrences.as_slice() else {
        return Err(invalid("boss cap detour does not contain both seam uses"));
    };
    let old = topo.edge(seam)?;
    let ruling = if old.start() == lower {
        topo.add_edge(Edge::new(vertex, old.end(), EdgeCurve::Line))
    } else {
        topo.add_edge(Edge::new(old.start(), vertex, EdgeCurve::Line))
    };
    let detour = consumed[*first..=*last]
        .iter()
        .map(|oe| {
            OrientedEdge::new(
                if oe.edge() == seam { ruling } else { oe.edge() },
                oe.is_forward(),
            )
        })
        .collect::<Vec<_>>();
    if contacts.len() != 2 {
        return Err(invalid("cross-seam boss contour must have two branches"));
    }
    if forward {
        kept.push(OrientedEdge::new(contacts[0], true));
        kept.extend(detour);
        kept.push(OrientedEdge::new(contacts[1], true));
    } else {
        kept.push(OrientedEdge::new(contacts[1], false));
        kept.extend(detour);
        kept.push(OrientedEdge::new(contacts[0], false));
    }
    let wire = topo.add_wire(Wire::new(kept, true)?);
    let mut face = Face::new(wire, inner, surface);
    face.set_reversed(reversed);
    let image = topo.add_face(face);
    crate::body_edit::carry_unchanged_uses(topo, face_id, image)?;
    map.insert(source.boss, image);
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use remus_math::vec::Vec3;

    fn local(frame: Frame3, p: Point3) -> Vec3 {
        let d = p - frame.origin;
        Vec3::new(d.dot(frame.x), d.dot(frame.y), d.dot(frame.z))
    }

    const UNEQUAL: [(f64, CornerRadii); 4] = [
        (
            6.0,
            CornerRadii {
                convex: 4.0,
                seam: 2.0,
                shoulder: 4.0,
            },
        ),
        (
            6.0,
            CornerRadii {
                convex: 4.0,
                seam: 2.6,
                shoulder: 4.0,
            },
        ),
        (
            6.0,
            CornerRadii {
                convex: 1.9,
                seam: 2.0,
                shoulder: 4.0,
            },
        ),
        (
            0.006,
            CornerRadii {
                convex: 0.004,
                seam: 0.005,
                shoulder: 0.002,
            },
        ),
    ];

    /// Every ball centre is on both offsets at its own radius, both
    /// contacts are on their supports and on the section, each section is
    /// the ball's characteristic circle (on the ball, its plane normal to
    /// the spine), and the end sections are the seam cylinder's latitude and
    /// the shoulder torus's meridian.
    #[test]
    fn unequal_sections_are_characteristic_circles_on_both_offsets() {
        let frame =
            Frame3::from_normal(Point3::new(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, 3.0)).unwrap();
        for (boss_radius, radii) in UNEQUAL {
            let sections = sections_with_radii(frame.into(), boss_radius, radii, 1025).unwrap();
            let scale = radii.convex.max(radii.seam).max(radii.shoulder);
            let tolerance = scale * 1e-10;
            for section in &sections {
                let ([x, y, z], d, r, _) = spine_with_radii(boss_radius, radii, section.t);
                let ball = frame.origin + frame.x * x + frame.y * y + frame.z * z;
                let tangent = (frame.x * d[0] + frame.y * d[1] + frame.z * d[2])
                    .normalize()
                    .unwrap();
                let p = local(frame, section.p1);
                let q = local(frame, section.p2);
                assert!((x.hypot(y) - (boss_radius + r)).abs() < tolerance);
                assert!(((y - radii.convex).hypot(z) - (radii.convex + r)).abs() < tolerance);
                assert!((p.x().hypot(p.y()) - boss_radius).abs() < tolerance);
                assert!(((q.y() - radii.convex).hypot(q.z()) - radii.convex).abs() < tolerance);
                for contact in [section.p1, section.p2] {
                    assert!(
                        ((contact - section.center).length() - section.radius).abs() < tolerance
                    );
                    assert!(((contact - ball).length() - r).abs() < tolerance);
                }
                assert!((section.center - ball).cross(tangent).length() < tolerance);
                let normal = (section.p1 - section.center)
                    .cross(section.p2 - section.center)
                    .normalize()
                    .unwrap();
                assert!(
                    normal.cross(tangent).length() < 1e-9,
                    "{normal:?} {tangent:?}"
                );
            }
            let (first, last) = (&sections[0], &sections[sections.len() - 1]);
            let c = local(frame, first.center);
            assert!((first.radius - radii.seam).abs() < tolerance);
            assert!((c.y() + radii.seam).abs() < tolerance && c.z().abs() < tolerance);
            let c = local(frame, last.center);
            assert!((last.radius - radii.shoulder).abs() < tolerance);
            assert!((c.y() - radii.convex).abs() < tolerance);
            assert!((c.z() - (radii.convex + radii.shoulder)).abs() < tolerance);
            assert!((c.x().hypot(c.y()) - (boss_radius + radii.shoulder)).abs() < tolerance);
        }
    }

    /// The sampled patch through 513 sections stays on the exact sections
    /// between them: midway between two stations it is within `2e-5` of the
    /// radius scale of the exact section there.
    #[test]
    fn unequal_patch_stays_on_the_envelope_between_sections() {
        let frame =
            Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        for (boss_radius, radii) in UNEQUAL {
            let sections = sections_with_radii(frame.into(), boss_radius, radii, 513).unwrap();
            let surface = crate::walker::approximate_blend_surface_linear_v(&sections).unwrap();
            let scale = radii.convex.max(radii.seam).max(radii.shoulder);
            let mut worst = 0.0f64;
            for i in 0..512 {
                let v = (f64::from(i) + 0.5) / 512.0;
                let exact = section_with_radii(frame.into(), boss_radius, radii, v).unwrap();
                let axis = (exact.p1 - exact.center)
                    .cross(exact.p2 - exact.center)
                    .normalize()
                    .unwrap();
                for k in 0..=8 {
                    let point = surface.evaluate(f64::from(k) / 8.0, v);
                    let d = point - exact.center;
                    let height = d.dot(axis);
                    let planar = (d - axis * height).length();
                    worst = worst.max((planar - exact.radius).hypot(height));
                }
            }
            assert!(worst < 2e-5 * scale, "{radii:?}: {worst}");
        }
    }

    /// A growing ball over a small round folds the envelope; the corner
    /// is refused there, and only there.
    #[test]
    fn folding_envelopes_are_detected() {
        let frame =
            Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        for (seam, convex, fold) in [
            (2.0, 4.0, false),
            (2.0, 1.9, false),
            (2.6, 1.6, false),
            (2.6, 4.0, false),
            (6.0, 1.0, false),
            (2.0, 1.6, true),
            (1.0, 1.0, true),
            (2.6, 1.0, true),
        ] {
            let radii = CornerRadii {
                convex,
                seam,
                shoulder: 4.0,
            };
            let sections = sections_with_radii(frame.into(), 6.0, radii, 513).unwrap();
            assert_eq!(folds(&sections), fold, "{radii:?}");
        }
        for radius in [1.0, 4.0] {
            let sections = sections(frame.into(), 6.0, radius, 513).unwrap();
            assert!(!folds(&sections), "equal R{radius}");
        }
    }

    /// An equal ball folds once the boss is small against it: the spine
    /// bends tighter than the ball and the pipe about it turns inside out
    /// where `r κ (d · N)` passes one. On an R1 ball that happens between
    /// an R0.099 boss (1.000084, at t = 0.839) and an R0.1 one (0.999384);
    /// the measure depends only on the radii' ratio. The sampled section
    /// test missed the R0.099 fold, whose normal turns over only between
    /// u = 0.3125 and 0.323.
    #[test]
    fn equal_envelopes_fold_below_a_tenth_of_the_ball() {
        for (boss, radius, fold) in [
            (0.01, 1.0, true),
            (0.05, 1.0, true),
            (0.099, 1.0, true),
            (0.0099, 0.1, true),
            (0.1, 1.0, false),
            (0.11, 1.0, false),
            (0.2, 1.0, false),
            (12.0, 1.0, false),
            (6.0, 4.0, false),
            (0.006, 0.005, false),
            (6000.0, 5000.0, false),
        ] {
            let measure = equal_fold_measure(boss, radius);
            assert_eq!(measure >= 1.0, fold, "R{boss}/r{radius}: {measure}");
        }
        assert!((equal_fold_measure(0.099, 1.0) - 1.000_084).abs() < 1e-6);
        assert!((equal_fold_measure(0.1, 1.0) - 0.999_384).abs() < 1e-6);
    }

    /// Independently of the measure: on the fitted R0.099 / R1 carrier the
    /// surface normal points both with and against the ball's radius near
    /// the shoulder (it folds); on R0.1 / R1 it keeps one side everywhere.
    #[test]
    fn the_fold_threshold_matches_the_carriers_own_normals() {
        let frame =
            Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        for (boss, fold) in [(0.099, true), (0.1, false)] {
            let carrier = smooth_carrier(frame.into(), boss, 1.0).unwrap();
            let (mut with, mut against) = (0_u32, 0_u32);
            for i in 0..=400 {
                let v = 0.1f64.mul_add(f64::from(i) / 400.0, 0.79);
                let centre = section_at(frame.into(), boss, 1.0, v).center;
                for k in 1..400 {
                    let u = f64::from(k) / 400.0;
                    let radial = carrier.evaluate(u, v) - centre;
                    if carrier.normal(u, v).unwrap().dot(radial) > 0.0 {
                        with += 1;
                    } else {
                        against += 1;
                    }
                }
            }
            assert_eq!(
                with > 0 && against > 0,
                fold,
                "R{boss}/r1: {with} with, {against} against"
            );
        }
    }

    /// Equal radii take the original closed form bit for bit.
    #[test]
    fn equal_radii_keep_the_equal_sections() {
        let frame =
            Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let a = sections(frame.into(), 6.0, 4.0, 257).unwrap();
        let b = sections_with_radii(frame.into(), 6.0, CornerRadii::equal(4.0), 257).unwrap();
        for (a, b) in a.iter().zip(&b) {
            assert_eq!((a.p1, a.p2, a.center), (b.p1, b.p2, b.center));
            assert_eq!(a.radius.to_bits(), b.radius.to_bits());
        }
    }

    #[test]
    fn centres_and_contacts_obey_both_analytic_offsets() {
        let frame =
            Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        for (boss_radius, radius) in [(6.0, 5.0), (3.0, 0.4), (0.006, 0.005), (6000.0, 5000.0)] {
            let sections = sections(frame.into(), boss_radius, radius, 257).unwrap();
            let tolerance = radius * 1e-10;
            for section in &sections {
                let local = |p: Point3| {
                    let d = p - frame.origin;
                    Vec3::new(d.dot(frame.x), d.dot(frame.y), d.dot(frame.z))
                };
                let c = local(section.center);
                let p = local(section.p1);
                let q = local(section.p2);
                assert!((c.x().hypot(c.y()) - (boss_radius + radius)).abs() < tolerance);
                assert!(((c.y() - radius).hypot(c.z()) - 2.0 * radius).abs() < tolerance);
                assert!((p.x().hypot(p.y()) - boss_radius).abs() < tolerance);
                assert!(((q.y() - radius).hypot(q.z()) - radius).abs() < tolerance);
                assert!(((section.p1 - section.center).length() - radius).abs() < tolerance);
                assert!(((section.p2 - section.center).length() - radius).abs() < tolerance);
            }
            let first = &sections[0];
            let last = &sections[sections.len() - 1];
            assert!(((first.p1 - frame.origin).dot(frame.z)).abs() < tolerance);
            assert!(((first.p2 - frame.origin).dot(frame.z)).abs() < tolerance);
            assert!(((last.p1 - frame.origin).dot(frame.z) - 2.0 * radius).abs() < tolerance);
            assert!(((last.p2 - frame.origin).dot(frame.z) - radius).abs() < tolerance);
        }
    }

    #[test]
    fn each_contact_is_normal_to_the_rolling_spine() {
        let frame =
            Frame3::from_normal(Point3::new(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, 3.0)).unwrap();
        let sections = sections(frame.into(), 6.0, 5.0, 1025).unwrap();
        for pair in sections.windows(3) {
            let tangent = (pair[2].center - pair[0].center).normalize().unwrap();
            for point in [pair[1].p1, pair[1].p2] {
                assert!(
                    tangent
                        .dot((point - pair[1].center).normalize().unwrap())
                        .abs()
                        < 1e-5
                );
            }
        }
    }
}
