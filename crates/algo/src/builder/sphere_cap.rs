//! Two caps of one ball with crossing rims must meet along the chord of
//! their two base discs. The lens can be too thin to classify its pieces:
//! keeping the whole blank, or selecting a disc from only one of the two
//! operands, then passes closure but loses the cut.

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::surfaces::SphericalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use crate::error::AlgoError;

struct Cap<'a> {
    rim: &'a Circle3D,
    sphere: &'a SphericalSurface,
}

/// One planar disc (possibly split at seams), closed by patches of one sphere.
fn cap(topo: &Topology, solid: SolidId, tol: Tolerance) -> Option<Cap<'_>> {
    let solid = topo.solid(solid).ok()?;
    if !solid.inner_shells().is_empty() {
        return None;
    }
    let mut disc = None;
    let mut sphere: Option<&SphericalSurface> = None;
    for &fid in topo.shell(solid.outer_shell()).ok()?.faces() {
        let face = topo.face(fid).ok()?;
        match face.surface() {
            FaceSurface::Plane { .. } if disc.is_none() => disc = Some(fid),
            FaceSurface::Sphere(s) => {
                if sphere.is_some_and(|other| !same_ball(s, other, tol)) {
                    return None;
                }
                sphere = Some(s);
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Torus(_) => return None,
        }
    }
    let sphere = sphere?;
    let disc = disc?;
    let face = topo.face(disc).ok()?;
    if !face.inner_wires().is_empty() {
        return None;
    }
    let mut rim: Option<&Circle3D> = None;
    let mut turn = 0.0;
    for oe in topo.wire(face.outer_wire()).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        if rim.is_some_and(|r| {
            (r.center() - c.center()).length() > tol.linear
                || (r.radius() - c.radius()).abs() > tol.linear
                || r.normal().cross(c.normal()).length() > tol.angular
        }) {
            return None;
        }
        let (a, b) = edge.strict_domain().ok()?;
        turn += (b - a).abs();
        rim = Some(c);
    }
    let rim = rim?;
    let lift = rim.center() - sphere.center();
    // This is a closure test in model units. At a far placement the
    // independently projected arc ends can differ by ulps of position.
    if (turn - std::f64::consts::TAU).abs() * rim.radius() > tol.linear
        || lift.cross(rim.normal()).length() > tol.linear
        || (lift.length().hypot(rim.radius()) - sphere.radius()).abs() > tol.linear
    {
        return None;
    }
    Some(Cap { rim, sphere })
}

fn same_ball(a: &SphericalSurface, b: &SphericalSurface, tol: Tolerance) -> bool {
    (a.center() - b.center()).length() <= tol.linear
        && (a.radius() - b.radius()).abs() <= tol.linear
}

pub(super) struct Chord {
    ends: [Point3; 2],
    normals: [Vec3; 2],
}

/// All four booleans need both sides of the same chord whenever the two
/// rims cross. A coincident rim, a touch or a nested cap needs no chord.
pub(super) fn chord(topo: &Topology, a: SolidId, b: SolidId, tol: Tolerance) -> Option<Chord> {
    let (a, b) = (cap(topo, a, tol)?, cap(topo, b, tol)?);
    if !same_ball(a.sphere, b.sphere, tol) {
        return None;
    }
    // Test the rims in the ball's own coordinates. Subtracting the two
    // rounded world centres can turn a far, thin lens into a contact. Away
    // from the equator the radius gives a well-conditioned signed height.
    // At the equator use the stored offset directly.
    let radius = a.sphere.radius();
    let height = |rim: &Circle3D| {
        let h = (rim.center() - a.sphere.center()).dot(rim.normal());
        let r = rim.radius();
        if h.abs() > 0.5 * radius && r < radius {
            ((radius - r) * (radius + r)).sqrt().copysign(h)
        } else {
            h
        }
    };
    let c = a.rim;
    let n = b.rim.normal();
    let x = n.dot(c.u_axis());
    let y = n.dot(c.v_axis());
    let amplitude = c.radius() * x.hypot(y);
    let offset = height(b.rim) - height(c) * n.dot(c.normal());
    let round = (16.0 * f64::EPSILON * radius)
        .min(tol.angular * radius)
        .min(tol.linear);
    if amplitude - offset.abs() <= round {
        return None;
    }
    // Use the actual plane for the endpoints when it resolves the chord.
    let world = (b.rim.center() - c.center()).dot(n);
    let distance = if world.abs() < amplitude {
        world
    } else {
        offset
    };
    let phase = y.atan2(x);
    let turn = (distance / amplitude).acos();
    Some(Chord {
        ends: [c.evaluate(phase - turn), c.evaluate(phase + turn)],
        normals: [c.normal(), n],
    })
}

/// Check the assembled faces: cleanup can still remove a selected sliver.
pub(super) fn verify(
    topo: &Topology,
    solids: &[SolidId],
    chord: Option<Chord>,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    let Some(Chord {
        ends: [start, end],
        normals: [na, nb],
    }) = chord
    else {
        return Ok(());
    };
    let axis = (end - start).normalize()?;
    let length = (end - start).length();
    let mut spans = Vec::new();
    for &solid in solids {
        // A shell can carry the entire chord but the complementary
        // sphere patch. Its rim uses then agree with the disc uses.
        let faces = remus_topology::explorer::solid_faces(topo, solid)?;
        if !super::builder_solid::shell_orientation_is_consistent(topo, &faces) {
            return Err(AlgoError::FaceSplitFailed(
                "crossing spherical caps have inconsistent rim orientations".into(),
            ));
        }
        let index = AdjacencyIndex::build_from_faces(topo, &faces)?;
        for (id, faces) in index.edge_faces_iter() {
            let [fa, fb] = faces else { continue };
            let e = topo.edge(id)?;
            if !matches!(e.curve(), EdgeCurve::Line) {
                continue;
            }
            // A spurious split of a single disc also has a line of the
            // right length. It must join portions of *different* discs.
            let (Some(u), Some(v)) = (
                topo.face(*fa)?.effective_plane_normal(),
                topo.face(*fb)?.effective_plane_normal(),
            ) else {
                continue;
            };
            let parallel = |p: Vec3, q: Vec3| p.cross(q).length() <= tol.angular;
            if parallel(u, v)
                || !((parallel(u, na) && parallel(v, nb)) || (parallel(u, nb) && parallel(v, na)))
            {
                continue;
            }
            let a = topo.vertex(e.start())?.point() - start;
            let b = topo.vertex(e.end())?.point() - start;
            if a.cross(axis).length() <= tol.linear && b.cross(axis).length() <= tol.linear {
                let (u, v) = (a.dot(axis), b.dot(axis));
                spans.push((u.min(v), u.max(v)));
            }
        }
    }
    spans.compact_sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut through: f64 = 0.0;
    for (u, v) in spans {
        if u > through + tol.linear {
            break;
        }
        through = through.max(v);
        if through >= length - tol.linear {
            return Ok(());
        }
    }
    Err(AlgoError::FaceSplitFailed(
        "crossing spherical caps lost the chord between their base discs".into(),
    ))
}
