//! B-splines whose knots their entity name implies.
//!
//! ISO 10303-42 defines `UNIFORM_*`, `QUASI_UNIFORM_*` and `BEZIER_*` curves
//! and surfaces as B-splines that state no knots, because the name fixes them
//! (`default_b_spline_knots`, `default_b_spline_knot_mult`). They are
//! rewritten here as the `*_WITH_KNOTS` entity they stand for, so everything
//! that reads a B-spline reads them.

use std::borrow::Cow;
use std::collections::HashMap;
use std::fmt::Write as _;

use super::{EntityKind, StepEntity, bspline_attr_layout, find_exact_composite_component};

/// How a B-spline's knots follow from its degree and control points.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum KnotRule {
    /// Every knot an integer, once each: the spline does not reach its end
    /// control points.
    Uniform,
    /// Integer knots, repeated to the degree plus one at both ends.
    QuasiUniform,
    /// Polynomial spans one after another, each with control points of its
    /// own between the shared ends.
    Bezier,
}

const RULES: [(KnotRule, &str); 3] = [
    (KnotRule::Uniform, "UNIFORM"),
    (KnotRule::QuasiUniform, "QUASI_UNIFORM"),
    (KnotRule::Bezier, "BEZIER"),
];

/// Rewrite every B-spline with implied knots as the `*_WITH_KNOTS` entity it
/// stands for. One whose control points do not fit its rule is left as it is
/// and refused under its own name where it is used.
pub(super) fn state_implied_knots(entities: &mut HashMap<u64, StepEntity<'_>>) {
    for entity in entities.values_mut() {
        match entity.kind {
            EntityKind::Unknown => {
                let name = entity.type_str().to_ascii_uppercase();
                let Some((rule, surface)) = named_rule(&name) else {
                    continue;
                };
                let attrs = entity.attrs_str().trim_end();
                let attrs = attrs.strip_suffix(')').unwrap_or(attrs);
                if let Some(knots) = knot_attributes(rule, attrs, surface) {
                    entity.attrs = Cow::Owned(format!("{attrs},{knots})"));
                    entity.kind = if surface {
                        EntityKind::BSplineSurfaceWithKnots
                    } else {
                        EntityKind::BSplineCurveWithKnots
                    };
                }
            }
            EntityKind::Complex => {
                let attrs = entity.attrs_str();
                // Cheap: the three names share these two words, and few
                // complex instances hold either.
                if !contains_ignore_case(attrs, "UNIFORM_")
                    && !contains_ignore_case(attrs, "BEZIER_")
                {
                    continue;
                }
                for surface in [false, true] {
                    let kind = if surface { "SURFACE" } else { "CURVE" };
                    let base = format!("B_SPLINE_{kind}");
                    let with_knots = format!("{base}_WITH_KNOTS");
                    let Some((rule, _)) = RULES.iter().find(|(_, word)| {
                        find_exact_composite_component(attrs, &format!("{word}_{kind}")).is_some()
                    }) else {
                        continue;
                    };
                    if find_exact_composite_component(attrs, &with_knots).is_some() {
                        continue;
                    }
                    let Some(knots) = find_exact_composite_component(attrs, &base)
                        .and_then(|inherited| knot_attributes(*rule, inherited, surface))
                    else {
                        continue;
                    };
                    let stated = format!("{with_knots}({knots}) {attrs}");
                    entity.attrs = Cow::Owned(stated);
                    break;
                }
            }
            _ => {}
        }
    }
}

fn contains_ignore_case(text: &str, word: &str) -> bool {
    text.as_bytes()
        .windows(word.len())
        .any(|window| window.eq_ignore_ascii_case(word.as_bytes()))
}

/// The rule a simple entity's name states, and whether it names a surface.
fn named_rule(name: &str) -> Option<(KnotRule, bool)> {
    let (word, surface) = match name.strip_suffix("_CURVE") {
        Some(word) => (word, false),
        None => (name.strip_suffix("_SURFACE")?, true),
    };
    RULES
        .iter()
        .find(|(_, name)| *name == word)
        .map(|&(rule, _)| (rule, surface))
}

/// The multiplicity and knot attributes of a `*_WITH_KNOTS` entity, from the
/// attributes it shares with the B-spline that implies them.
fn knot_attributes(rule: KnotRule, inherited: &str, surface: bool) -> Option<String> {
    let (tokens, groups) = bspline_attr_layout(inherited)?;
    let mut degrees = tokens
        .iter()
        .filter(|token| !token.starts_with('\'') && !token.starts_with('.'))
        .filter_map(|token| token.parse::<usize>().ok());
    let points = groups.first()?;
    let (mut multiplicities, mut knots) = (String::new(), String::new());
    let counts = control_point_counts(points, surface)?;
    for count in counts.into_iter().flatten() {
        let degree = degrees.next()?;
        let (first, values) = implied_knots(rule, degree, count)?;
        let _ = write!(multiplicities, "(");
        let _ = write!(knots, "(");
        for (index, multiplicity) in values.iter().enumerate() {
            let separator = if index == 0 { "" } else { "," };
            let _ = write!(multiplicities, "{separator}{multiplicity}");
            #[allow(clippy::cast_possible_wrap)]
            let knot = first + index as i64;
            let _ = write!(knots, "{separator}{knot}.");
        }
        let _ = write!(multiplicities, "),");
        let _ = write!(knots, "),");
    }
    Some(format!("{multiplicities}{knots}.UNSPECIFIED."))
}

/// Control points of a curve, or of a surface along `u` and along `v`.
fn control_point_counts(points: &str, surface: bool) -> Option<[Option<usize>; 2]> {
    let references = points.bytes().filter(|&byte| byte == b'#').count();
    if !surface {
        return Some([Some(references), None]);
    }
    // One aggregate per `u`, inside the aggregate of them all.
    let rows = points
        .bytes()
        .filter(|&byte| byte == b'(')
        .count()
        .checked_sub(1)
        .filter(|&rows| rows > 0)?;
    (references % rows == 0).then_some([Some(rows), Some(references / rows)])
}

/// The first knot and the multiplicity of it and of each integer after it.
fn implied_knots(rule: KnotRule, degree: usize, points: usize) -> Option<(i64, Vec<usize>)> {
    let spans = points.checked_sub(degree).filter(|&spans| spans > 0)?;
    if degree == 0 {
        return None;
    }
    match rule {
        KnotRule::Uniform => {
            let first = -i64::try_from(degree).ok()?;
            Some((first, vec![1; points.checked_add(degree)?.checked_add(1)?]))
        }
        KnotRule::QuasiUniform => Some((0, clamped(degree, spans, 1))),
        KnotRule::Bezier => {
            let shared = points - 1;
            shared
                .is_multiple_of(degree)
                .then(|| (0, clamped(degree, shared / degree, degree)))
        }
    }
}

fn clamped(degree: usize, spans: usize, inner: usize) -> Vec<usize> {
    let mut multiplicities = vec![inner; spans + 1];
    multiplicities[0] = degree + 1;
    multiplicities[spans] = degree + 1;
    multiplicities
}

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used)]

    use super::{KnotRule, implied_knots, knot_attributes, named_rule};

    #[test]
    fn each_name_states_its_rule() {
        assert_eq!(
            named_rule("QUASI_UNIFORM_SURFACE"),
            Some((KnotRule::QuasiUniform, true))
        );
        assert_eq!(
            named_rule("UNIFORM_CURVE"),
            Some((KnotRule::Uniform, false))
        );
        assert_eq!(named_rule("BEZIER_CURVE"), Some((KnotRule::Bezier, false)));
        assert_eq!(named_rule("OFFSET_SURFACE"), None);
    }

    #[test]
    fn knots_follow_iso_10303_42() {
        // The number of knots counted with multiplicity is always the
        // control points plus the degree plus one.
        for (rule, degree, points, expected) in [
            (KnotRule::Uniform, 3, 6, (-3, vec![1; 10])),
            (KnotRule::QuasiUniform, 3, 6, (0, vec![4, 1, 1, 4])),
            (KnotRule::QuasiUniform, 1, 2, (0, vec![2, 2])),
            (KnotRule::Bezier, 3, 7, (0, vec![4, 3, 4])),
            (KnotRule::Bezier, 2, 3, (0, vec![3, 3])),
        ] {
            let (first, multiplicities) = implied_knots(rule, degree, points).expect("fits");
            assert_eq!((first, multiplicities.clone()), expected);
            assert_eq!(
                multiplicities.iter().sum::<usize>(),
                points + degree + 1,
                "{rule:?}"
            );
        }
        assert_eq!(implied_knots(KnotRule::Bezier, 3, 6), None);
        assert_eq!(implied_knots(KnotRule::QuasiUniform, 3, 3), None);
    }

    #[test]
    fn a_surface_states_knots_along_u_then_v() {
        assert_eq!(
            knot_attributes(
                KnotRule::QuasiUniform,
                "'Face (1)',1,2,((#1,#2,#3,#4),(#5,#6,#7,#8)),.UNSPECIFIED.,.F.,.F.,.U.",
                true
            )
            .as_deref(),
            Some("(2,2),(3,1,3),(0.,1.),(0.,1.,2.),.UNSPECIFIED.")
        );
        // A name left out is no degree.
        assert_eq!(
            knot_attributes(KnotRule::Bezier, "$,2,(#1,#2,#3),.U.,.F.,.F.", false).as_deref(),
            Some("(3,3),(0.,1.),.UNSPECIFIED.")
        );
        // Rows of unequal length are no grid.
        assert_eq!(
            knot_attributes(
                KnotRule::QuasiUniform,
                "'',1,1,((#1,#2),(#3)),.U.,.F.,.F.,.U.",
                true
            ),
            None
        );
    }
}
