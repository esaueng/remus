//! Validate the indexed complex before allocating any topology.
use std::collections::HashMap;

use remus_math::{
    predicates::{orient2d, orient3d},
    tolerance::Tolerance,
    vec::{Point2, Point3},
};

use super::{Boundary, ImportLimits, Result, ensure_limit, invalid};

type Tri = [usize; 3];

fn sides([a, b, c]: Tri) -> [(usize, usize, usize); 3] {
    [(a, b, c), (b, c, a), (c, a, b)]
}

fn manifold(mesh: &Boundary) -> Result<()> {
    // Each oriented use a -> b contributes the arc b -> c in the link
    // of a. All arcs at a must form exactly one cycle.
    let mut uses = HashMap::new();
    let mut links = vec![(0, 0); mesh.points.len()];
    for (i, t) in mesh.triangles.iter().enumerate() {
        for (a, b, c) in sides(t.vertices) {
            if uses.insert((a, b), (i, c)).is_some() {
                return Err(invalid("repeated oriented edge"));
            }
            links[a].0 = b;
            links[a].1 += 1;
        }
    }
    for (a, (start, degree)) in links.into_iter().enumerate() {
        if degree < 3 {
            return Err(invalid("unused point or incomplete vertex fan"));
        }
        let mut b = start;
        for step in 1..=degree {
            b = uses.get(&(a, b)).ok_or_else(|| invalid("open edge"))?.1;
            if (b == start) != (step == degree) {
                return Err(invalid("disconnected vertex fan"));
            }
        }
    }
    let mut seen = vec![false; mesh.triangles.len()];
    let mut stack = vec![0];
    while let Some(i) = stack.pop() {
        if std::mem::replace(&mut seen[i], true) {
            continue;
        }
        for (a, b, _) in sides(mesh.triangles[i].vertices) {
            stack.push(uses.get(&(b, a)).ok_or_else(|| invalid("unpaired edge"))?.0);
        }
    }
    if seen.contains(&false) {
        return Err(invalid("disconnected shell"));
    }
    Ok(())
}

fn project([a, b, c]: [Point3; 3]) -> impl Fn(Point3) -> Point2 {
    let n = (b - a).cross(c - a).0.map(f64::abs);
    let skip = if n[0] >= n[1] && n[0] >= n[2] {
        0
    } else {
        usize::from(n[1] < n[2]) + 1
    };
    move |p| Point2::new(p.0[(skip + 1) % 3], p.0[(skip + 2) % 3])
}

fn same_side(a: f64, b: f64) -> bool {
    (a > 0. && b > 0.) || (a < 0. && b < 0.)
}

fn uniform(values: [f64; 3]) -> bool {
    values.iter().all(|&x| x >= 0.) || values.iter().all(|&x| x <= 0.)
}

fn coplanar(p: Point3, q: Point3, tri: [Point3; 3]) -> bool {
    let flat = project(tri);
    let [p, q, a, b, c] = [p, q, tri[0], tri[1], tri[2]].map(flat);
    let edges = [(a, b), (b, c), (c, a)];
    [p, q]
        .iter()
        .any(|&x| uniform(edges.map(|(l, r)| orient2d(l, r, x))))
        || edges.iter().any(|&(l, r)| {
            (0..2).all(|i| {
                p.0[i].min(q.0[i]) <= l.0[i].max(r.0[i]) && l.0[i].min(r.0[i]) <= p.0[i].max(q.0[i])
            }) && !same_side(orient2d(p, q, l), orient2d(p, q, r))
                && !same_side(orient2d(l, r, p), orient2d(l, r, q))
        })
}

fn pierces(p: Point3, q: Point3, tri: [Point3; 3]) -> bool {
    let [a, b, c] = tri;
    let (x, y) = (orient3d(a, b, c, p), orient3d(a, b, c, q));
    if same_side(x, y) {
        return false;
    }
    if x == 0. && y == 0. {
        return coplanar(p, q, tri);
    }
    uniform([
        orient3d(p, q, a, b),
        orient3d(p, q, b, c),
        orient3d(p, q, c, a),
    ])
}

fn intersects(points: &[Point3], one: Tri, two: Tri) -> bool {
    // A common edge is legitimate unless the triangles fold back onto
    // one another. With just a shared apex, any additional intersection
    // must reach the opposite edge of at least one triangle.
    for (i, j, k) in sides(one) {
        if two.contains(&i) && two.contains(&j) {
            let Some(&other) = two.iter().find(|&&l| l != i && l != j) else {
                return true;
            };
            let [a, b, c, d] = [i, j, k, other].map(|v| points[v]);
            if orient3d(a, b, c, d) != 0. {
                return false;
            }
            let [a, b, c, d] = [a, b, c, d].map(project([a, b, c]));
            return same_side(orient2d(a, b, c), orient2d(a, b, d));
        }
    }
    [(one, two), (two, one)].iter().any(|&(from, to)| {
        sides(from).iter().any(|&(i, j, _)| {
            !to.contains(&i)
                && !to.contains(&j)
                && pierces(points[i], points[j], to.map(|v| points[v]))
        })
    })
}

fn embedded(mesh: &Boundary, limits: ImportLimits) -> Result<()> {
    let mut boxes = Vec::new();
    for t in &mesh.triangles {
        let [a, b, c] = t.vertices.map(|v| mesh.points[v].0);
        let lo = [0, 1, 2].map(|i| a[i].min(b[i]).min(c[i]));
        let hi = [0, 1, 2].map(|i| a[i].max(b[i]).max(c[i]));
        boxes.push((lo, hi, t.vertices));
    }
    boxes.sort_unstable_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    let mut work = 0;
    for (i, &(lo, hi, one)) in boxes.iter().enumerate() {
        for &(l, h, two) in &boxes[i + 1..] {
            if l[0] > hi[0] {
                break;
            }
            work += 1;
            ensure_limit(
                "source facet overlap tests",
                work,
                limits.max_model_entities.saturating_mul(4),
            )?;
            if (1..3).all(|k| l[k] <= hi[k] && lo[k] <= h[k]) && intersects(&mesh.points, one, two)
            {
                return Err(invalid("intersecting triangles"));
            }
        }
    }
    Ok(())
}

pub(super) fn check(mesh: &Boundary, limits: ImportLimits) -> Result<(f64, f64)> {
    if mesh.triangles.len() < 4 {
        return Err(invalid("too few triangles"));
    }
    manifold(mesh)?;
    let origin = mesh.points[0];
    let linear = Tolerance::new().linear;
    let (mut area, mut volume, mut unsigned) = (0., 0., 0.);
    for t in &mesh.triangles {
        let [a, b, c] = t.vertices.map(|i| mesh.points[i]);
        let normal = (b - a).cross(c - a);
        let longest = (b - a).length().max((c - a).length()).max((c - b).length());
        if normal.length() <= linear * longest || normal.normalize().is_err() {
            return Err(invalid("degenerate facet"));
        }
        area += normal.length() / 2.;
        let v = orient3d(a, b, c, origin) / 6.;
        volume += v;
        unsigned += v.abs();
    }
    if !area.is_finite()
        || !volume.is_finite()
        || volume <= unsigned * f64::EPSILON * mesh.triangles.len() as f64
    {
        return Err(invalid("inward or indeterminate signed volume"));
    }
    embedded(mesh, limits)?;
    Ok((area, volume))
}
