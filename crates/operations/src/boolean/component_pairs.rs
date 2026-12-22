//! Ordered triangle scan for the disjoint-component gate.

use remus_math::aabb::Aabb3;
use remus_math::vec::Point3;

use crate::validate::COMPONENT_OVERLAP_MARGIN_MM;
use crate::validate::island::MAX_COMPONENT_TRIANGLE_TESTS;

type Triangle = [Point3; 3];

const EMPTY: Aabb3 = Aabb3 {
    min: Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
    max: Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
};

fn bounds(triangle: Triangle) -> Aabb3 {
    #[cfg(test)]
    tests::BUILDS.set(tests::BUILDS.get() + 1);
    triangle
        .into_iter()
        .fold(EMPTY, |bbox, p| bbox.union(Aabb3 { min: p, max: p }))
}

fn separated(a: &Aabb3, b: &Aabb3) -> bool {
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    a.min.x() > b.max.x() + eps
        || a.max.x() + eps < b.min.x()
        || a.min.y() > b.max.y() + eps
        || a.max.y() + eps < b.min.y()
        || a.min.z() > b.max.z() + eps
        || a.max.z() + eps < b.min.z()
}

/// The first row builds the union from the very boxes tested, without
/// reading past an early exit. A later row that misses the union misses
/// every member: minima only decrease, maxima only increase and addition
/// of the same margin is monotone. Keep the addition on the same side of
/// each comparison, even when the margin rounds away.
fn all_candidates(
    left: &[Triangle],
    right: &[Triangle],
    mut visit: impl FnMut(usize, usize) -> bool,
) -> bool {
    let mut envelope = EMPTY;
    for (i, &a) in left.iter().enumerate() {
        let a_box = bounds(a);
        if i != 0 && separated(&a_box, &envelope) {
            continue;
        }
        for (j, &b) in right.iter().enumerate() {
            let b_box = bounds(b);
            if i == 0 {
                envelope = envelope.union(b_box);
            }
            if !separated(&a_box, &b_box) && !visit(i, j) {
                return false;
            }
        }
    }
    true
}

/// Reject on an intersection away from shared contacts or an exhausted
/// budget at the next candidate. The count spans component pairs.
pub(super) fn surfaces_clear(
    left: &[Triangle],
    right: &[Triangle],
    contacts: &[Point3],
    tests: &mut usize,
) -> bool {
    let eps = COMPONENT_OVERLAP_MARGIN_MM;
    all_candidates(left, right, |i, j| {
        if *tests >= MAX_COMPONENT_TRIANGLE_TESTS {
            return false;
        }
        *tests += 1;
        !crate::mesh_boolean::triangle_surfaces_intersect_off_contacts(
            left[i],
            right[j],
            eps,
            contacts,
            eps * 100.0,
        )
    })
}

#[cfg(test)]
mod tests;
