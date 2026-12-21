//! Prismatic features: pockets, through slots and pads.
//!
//! The feature is a planar base (a pocket's or slot's floor, a pad's cap)
//! bounded by straight edges, and the planar walls square to it across
//! those edges. Each edge's convexity is decided by a classified point
//! beside it: concave all round is a pocket floor, convex all round with
//! walls meeting a host face concavely is a pad cap, and a rectangle with
//! two opposite concave sides on facing walls, convex elsewhere, is a slot
//! floor. The walls must meet nothing but the base, each other, the slot's
//! end faces and the host faces parallel to the base at one level, and a
//! point in the feature's volume must classify on the side its material
//! sense says.

use remus_math::compact_sort::CollectBTreeSet;
use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::face::FaceId;

use super::{
    Context, Editability, Feature, FeatureKind, FeatureParameter, FeatureQuality, FeatureReading,
    MaterialSense, NotEditableReason, Parameter, PrismaticFeature, Profile, parallel, position,
    positive, square,
};
use crate::OperationsError;
use crate::classify::PointClassification;

type Read = Result<Result<FeatureReading, String>, OperationsError>;

/// Read `seed` as a prismatic feature; `Ok(Err(reason))` when it is none.
pub(super) fn read(context: &Context<'_>, seed: FaceId) -> Read {
    let Some((normal, _)) = context.plane(seed)? else {
        return Ok(Err(format!(
            "the face is a {}, not a plane",
            context.surface_tag(seed)?
        )));
    };
    // The seed as a floor or cap, then each square planar neighbour.
    let mut candidates = vec![seed];
    for &other in context.adjacency.neighbors_of_face(seed) {
        if let Some((other_normal, _)) = context.plane(other)?
            && square(normal, other_normal)
            && !candidates.contains(&other)
        {
            candidates.push(other);
        }
    }
    let mut first_reason = None;
    for base in candidates {
        match read_base(context, seed, base)? {
            Ok(reading) if reading.faces.contains(&seed) => return Ok(Ok(reading)),
            Ok(_) => {}
            Err(reason) => {
                first_reason.get_or_insert_with(|| format!("as base {}: {reason}", base.index()));
            }
        }
    }
    Ok(Err(first_reason.unwrap_or_else(|| {
        "no pocket, slot or pad holds the face".to_owned()
    })))
}

/// How one base edge meets the face across it.
struct Side {
    other: FaceId,
    concave: bool,
}

/// Read `base` as a pocket or slot floor or a pad cap, preserving the
/// caller's `seed` face on the reading.
#[allow(clippy::too_many_lines)]
fn read_base(context: &Context<'_>, seed: FaceId, base: FaceId) -> Read {
    let topo = context.topo;
    let tol = context.length_tol();
    let Some((normal, level)) = context.plane(base)? else {
        return Ok(Err("not a plane".into()));
    };
    let data = topo.face(base)?;
    if !data.inner_wires().is_empty() {
        return Ok(Err("it has inner wires".into()));
    }
    let mut corners = Vec::new();
    let mut edges = Vec::new();
    for oriented in topo.wire(data.outer_wire())?.edges() {
        let edge = topo.edge(oriented.edge())?;
        if context.line(oriented.edge())?.is_none() {
            return Ok(Err(format!(
                "edge {} is not straight",
                oriented.edge().index()
            )));
        }
        corners.push(topo.vertex(oriented.oriented_start(edge))?.point());
        edges.push(oriented.edge());
    }
    if corners.len() < 3 {
        return Ok(Err("its outline has fewer than three corners".into()));
    }
    let shortest = (0..corners.len())
        .map(|i| (corners[(i + 1) % corners.len()] - corners[i]).length())
        .fold(f64::INFINITY, f64::min);
    let step = context.probe_step(shortest);
    // Each side's neighbour and its convexity.
    let mut neighbours = Vec::new();
    let mut probes = Vec::new();
    for (i, &edge) in edges.iter().enumerate() {
        let across = context.across(edge, base);
        let [other] = across.as_slice() else {
            return Ok(Err(format!("edge {} is not manifold", edge.index())));
        };
        let Some((other_normal, _)) = context.plane(*other)? else {
            return Ok(Err(format!(
                "face {} across edge {} is a {}",
                other.index(),
                edge.index(),
                context.surface_tag(*other)?
            )));
        };
        if !square(normal, other_normal) {
            return Ok(Err(format!(
                "face {} is not square to the base",
                other.index()
            )));
        }
        let middle = corners[i] + (corners[(i + 1) % corners.len()] - corners[i]) * 0.5;
        probes.push(beside(middle, normal, other_normal, step)?);
        neighbours.push(*other);
    }
    let mut sides = Vec::new();
    for (other, class) in neighbours.into_iter().zip(context.classify(&probes)?) {
        let concave = match class {
            PointClassification::Inside => true,
            PointClassification::Outside => false,
            PointClassification::OnBoundary => {
                return Ok(Err("an edge's convexity is undecided".into()));
            }
        };
        sides.push(Side { other, concave });
    }
    let concave: Vec<usize> = (0..sides.len()).filter(|&i| sides[i].concave).collect();
    let n = sides.len();
    let (kind, sense) = if concave.len() == n {
        (FeatureKind::Pocket, MaterialSense::Remove)
    } else if concave.is_empty() {
        (FeatureKind::Pad, MaterialSense::Add)
    } else if n == 4 && concave.len() == 2 && concave[1] == concave[0] + 2 {
        let (a, b) = (sides[concave[0]].other, sides[concave[1]].other);
        let facing = match (context.plane(a)?, context.plane(b)?) {
            (Some((na, _)), Some((nb, _))) => na.dot(nb) < -1.0 + super::ANGLE,
            _ => false,
        };
        if !facing {
            return Ok(Err("its two concave sides are not facing walls".into()));
        }
        (FeatureKind::ThroughSlot, MaterialSense::Remove)
    } else {
        return Ok(Err(
            "its edges are neither all concave, all convex, nor a slot's".into(),
        ));
    };
    let walls: Vec<FaceId> = sides
        .iter()
        .filter(|side| side.concave == (sense == MaterialSense::Remove))
        .map(|side| side.other)
        .collect();
    let ends: Vec<FaceId> = sides
        .iter()
        .filter(|side| side.concave != (sense == MaterialSense::Remove))
        .map(|side| side.other)
        .collect();
    let unique: std::collections::BTreeSet<FaceId> = walls.iter().copied().collect_btree_set();
    if unique.len() != walls.len() || walls.iter().any(|w| ends.contains(w) || *w == base) {
        return Ok(Err("a wall borders the base twice".into()));
    }
    // Each wall meets only the base, other walls, the slot's ends and hosts.
    let mut host_level: Option<f64> = None;
    let mut host_probes = Vec::new();
    for &wall in &walls {
        let Some((wall_normal, _)) = context.plane(wall)? else {
            return Ok(Err(format!("wall {} is not planar", wall.index())));
        };
        let mut hosts = 0usize;
        for edge in remus_topology::explorer::face_edges(topo, wall)? {
            let across = context.across(edge, wall);
            let [other] = across.as_slice() else {
                return Ok(Err(format!("edge {} is not manifold", edge.index())));
            };
            let other = *other;
            if other == base || walls.contains(&other) || ends.contains(&other) {
                continue;
            }
            let Some((other_normal, other_level)) = context.plane(other)? else {
                return Ok(Err(format!(
                    "wall {} meets a {} (face {})",
                    wall.index(),
                    context.surface_tag(other)?,
                    other.index()
                )));
            };
            if other_normal.dot(normal) < 1.0 - super::ANGLE {
                return Ok(Err(format!(
                    "wall {} meets face {}, which is not parallel to the base",
                    wall.index(),
                    other.index()
                )));
            }
            if let Some(known) = host_level
                && (known - other_level).abs() > tol
            {
                return Ok(Err("the walls meet hosts at two levels".into()));
            }
            host_level = Some(other_level);
            let Some((a, b)) = context.line(edge)? else {
                return Ok(Err(format!("edge {} is not straight", edge.index())));
            };
            host_probes.push(beside(a + (b - a) * 0.5, other_normal, wall_normal, step)?);
            hosts += 1;
        }
        if hosts == 0 {
            return Ok(Err(format!("wall {} meets no host face", wall.index())));
        }
    }
    let Some(host_level) = host_level else {
        return Ok(Err("no host face".into()));
    };
    let extent = match sense {
        MaterialSense::Remove => host_level - level,
        MaterialSense::Add => level - host_level,
    };
    if extent <= tol {
        return Ok(Err("the host lies on the wrong side of the base".into()));
    }
    // The walls meet hosts convexly round an opening, concavely at a foot,
    // and an interior point of the profile lies on the side the sense says.
    let Some(interior) = interior_point(&corners, normal, tol) else {
        return Ok(Err("no interior point found in the base polygon".into()));
    };
    let probe = match sense {
        MaterialSense::Remove => interior + normal * (0.5 * extent),
        MaterialSense::Add => interior - normal * (0.5 * extent),
    };
    let mut points = host_probes;
    points.push(probe);
    let classes = context.classify(&points)?;
    let (inside_probe, host_classes) = classes
        .split_last()
        .unwrap_or((&PointClassification::OnBoundary, &[]));
    let host_concave = sense == MaterialSense::Add;
    if host_classes.iter().any(|class| {
        *class
            != if host_concave {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            }
    }) {
        return Ok(Err(
            "the walls do not meet their host faces as the feature's sense needs".into(),
        ));
    }
    let expected = match sense {
        MaterialSense::Remove => PointClassification::Outside,
        MaterialSense::Add => PointClassification::Inside,
    };
    if *inside_probe != expected {
        return Ok(Err(
            "a point in the feature's volume reads on the wrong side".into(),
        ));
    }
    // Profile.
    let profile = rectangle(&corners, kind == FeatureKind::ThroughSlot, &concave).unwrap_or(
        Profile::Polygon {
            corners: corners.len(),
        },
    );
    if kind == FeatureKind::ThroughSlot && !matches!(profile, Profile::Rectangle { .. }) {
        return Ok(Err("the slot floor is not a rectangle".into()));
    }
    let open_sides: Vec<usize> = (0..n)
        .filter(|&i| sides[i].concave != (sense == MaterialSense::Remove))
        .collect();
    let mut twice_area = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..n {
        twice_area += position(corners[i]).cross(position(corners[(i + 1) % n]));
    }
    let area = 0.5 * twice_area.dot(normal).abs();
    let mut parameters = vec![FeatureParameter {
        name: if sense == MaterialSense::Add {
            Parameter::Height
        } else {
            Parameter::Depth
        },
        value: extent,
        editable: Editability::Editable,
    }];
    match profile {
        Profile::Rectangle { length, width, .. } => {
            parameters.push(FeatureParameter {
                name: Parameter::Width,
                value: width,
                editable: Editability::Editable,
            });
            if kind != FeatureKind::ThroughSlot {
                parameters.push(FeatureParameter {
                    name: Parameter::Length,
                    value: length,
                    editable: Editability::Editable,
                });
            }
        }
        Profile::Polygon { .. } => {
            let (width, length) = polygon_extents(&corners, normal);
            parameters.push(FeatureParameter {
                name: Parameter::Width,
                value: width,
                editable: Editability::NotEditable(NotEditableReason::NotRectangular),
            });
            parameters.push(FeatureParameter {
                name: Parameter::Length,
                value: length,
                editable: Editability::NotEditable(NotEditableReason::NotRectangular),
            });
        }
    }
    let mut faces = walls.clone();
    faces.push(base);
    faces.compact_sort_unstable_by_key(|f| f.index());
    Ok(Ok(FeatureReading {
        seed,
        kind,
        deletable: context.deletable(&faces),
        feature: Feature::Prismatic(PrismaticFeature {
            direction: match sense {
                MaterialSense::Remove => -normal,
                MaterialSense::Add => normal,
            },
            sense,
            base,
            walls,
            extent,
            profile,
            outline: corners,
            open_sides,
        }),
        faces,
        parameters,
        quality: FeatureQuality::Exact,
        volume: Some(area * extent),
        probe: Some(probe),
    }))
}

/// A point `step` off the edge at `middle` between faces with outward
/// normals `a` and `b`: inside the material exactly when the edge is
/// concave (it lies outside `a`'s plane, inside `b`'s).
fn beside(middle: Point3, a: Vec3, b: Vec3, step: f64) -> Result<Point3, OperationsError> {
    Ok(middle + (a - b).normalize()? * step)
}

/// A point strictly inside the simple polygon `corners` on the plane square
/// to `normal`, or `None` when none can be placed clear of every edge by
/// `tol`. Tries the vertex average first (exact for convex outlines), then
/// ear-triangle centroids for non-convex L- or U-shaped profiles.
fn interior_point(corners: &[Point3], normal: Vec3, tol: f64) -> Option<Point3> {
    let n = corners.len();
    if n < 3 {
        return None;
    }
    let origin = corners[0];
    let u = (corners[1] - origin).normalize().ok()?;
    let v = normal.cross(u);
    let project = |p: Point3| -> (f64, f64) {
        let d = p - origin;
        (d.dot(u), d.dot(v))
    };
    let pts: Vec<(f64, f64)> = corners.iter().map(|&p| project(p)).collect();
    let mut signed_area = 0.0;
    for i in 0..n {
        let (x0, y0) = pts[i];
        let (x1, y1) = pts[(i + 1) % n];
        signed_area += x0 * y1 - x1 * y0;
    }
    if signed_area.abs() <= tol * tol {
        return None;
    }
    let winding = signed_area.signum();
    let dist_seg_sq = |p: (f64, f64), a: (f64, f64), b: (f64, f64)| -> f64 {
        let (abx, aby) = (b.0 - a.0, b.1 - a.1);
        let len2 = abx * abx + aby * aby;
        if len2 <= 0.0 {
            return (p.0 - a.0).hypot(p.1 - a.1).powi(2);
        }
        let t = (((p.0 - a.0) * abx + (p.1 - a.1) * aby) / len2).clamp(0.0, 1.0);
        let (qx, qy) = (a.0 + t * abx, a.1 + t * aby);
        (p.0 - qx) * (p.0 - qx) + (p.1 - qy) * (p.1 - qy)
    };
    let strictly_inside = |p: (f64, f64)| -> bool {
        let mut inside = false;
        for i in 0..n {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            if dist_seg_sq(p, a, b) <= tol * tol {
                return false;
            }
            if (a.1 > p.1) != (b.1 > p.1) {
                let x_int = a.0 + (p.1 - a.1) * (b.0 - a.0) / (b.1 - a.1);
                if p.0 < x_int {
                    inside = !inside;
                }
            }
        }
        inside
    };
    let lift = |p: (f64, f64)| origin + u * p.0 + v * p.1;
    let avg = (
        pts.iter().map(|p| p.0).sum::<f64>() / n as f64,
        pts.iter().map(|p| p.1).sum::<f64>() / n as f64,
    );
    if strictly_inside(avg) {
        return Some(lift(avg));
    }
    for i in 0..n {
        let a = pts[(i + n - 1) % n];
        let b = pts[i];
        let c = pts[(i + 1) % n];
        let cross = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
        if cross * winding <= tol * tol {
            continue;
        }
        let mid = ((a.0 + b.0 + c.0) / 3.0, (a.1 + b.1 + c.1) / 3.0);
        if strictly_inside(mid) {
            return Some(lift(mid));
        }
    }
    None
}

/// Axis-aligned extents of a non-rectangular polygon along its first edge
/// and the perpendicular in-plane direction, for read-only reporting.
fn polygon_extents(corners: &[Point3], normal: Vec3) -> (f64, f64) {
    let Some(u) = corners
        .get(1)
        .and_then(|&b| (b - corners[0]).normalize().ok())
    else {
        return (0.0, 0.0);
    };
    let v = normal.cross(u);
    let (mut umin, mut umax) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut vmin, mut vmax) = (f64::INFINITY, f64::NEG_INFINITY);
    for &c in corners {
        let d = c - corners[0];
        let x = d.dot(u);
        let y = d.dot(v);
        umin = umin.min(x);
        umax = umax.max(x);
        vmin = vmin.min(y);
        vmax = vmax.max(y);
    }
    let a = (umax - umin).max(0.0);
    let b = (vmax - vmin).max(0.0);
    (a.min(b), a.max(b))
}

/// The rectangle `corners` make, if they make one. A slot's length runs
/// along its walls (the concave sides); otherwise the length is the longer
/// side.
fn rectangle(corners: &[Point3], slot: bool, concave: &[usize]) -> Option<Profile> {
    if corners.len() != 4 {
        return None;
    }
    let sides: Vec<Vec3> = (0..4).map(|i| corners[(i + 1) % 4] - corners[i]).collect();
    let units: Vec<Vec3> = sides.iter().filter_map(|s| s.normalize().ok()).collect();
    if units.len() != 4 || (0..4).any(|i| !square(units[i], units[(i + 1) % 4])) {
        return None;
    }
    if !parallel(units[0], units[2]) || !parallel(units[1], units[3]) {
        return None;
    }
    let (a, b) = (sides[0].length(), sides[1].length());
    let long_first = if slot {
        concave.first().is_some_and(|&i| i % 2 == 0)
    } else {
        a >= b
    };
    let (length, width, along, across) = if long_first {
        (a, b, units[0], units[1])
    } else {
        (b, a, units[1], units[0])
    };
    Some(Profile::Rectangle {
        length,
        width,
        length_direction: positive(along),
        width_direction: positive(across),
    })
}
