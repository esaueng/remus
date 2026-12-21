//! Blend features: a recognized blend group's re-blend stage, or a bounded
//! NURBS rolling-ball band (native builds).

use std::collections::BTreeSet;

use remus_topology::face::{FaceId, FaceSurface};

use super::{
    BlendFeature, Context, Editability, Feature, FeatureKind, FeatureParameter, FeatureQuality,
    FeatureReading, Parameter,
};
use crate::OperationsError;
use crate::blend_cluster::{BlendCluster, BlendMemberForm, recognize_blend_cluster};
use crate::blend_face::{BlendFaceLimits, BlendFaceTier};

/// Read `seed` as a blend; `Ok(Err(reason))` when it is none.
pub(super) fn read(
    context: &Context<'_>,
    seed: FaceId,
) -> Result<Result<FeatureReading, String>, OperationsError> {
    let topo = context.topo;
    let refusal = match recognize_blend_cluster(topo, context.solid, seed) {
        Ok(cluster) if cluster.seed_is_member => {
            return Ok(Ok(from_cluster(context, seed, &cluster)));
        }
        Ok(_) => "the face supports a blend group but is no blend".to_owned(),
        Err(OperationsError::Topology(error)) => return Err(error.into()),
        Err(error) => error.to_string(),
    };
    if !matches!(topo.face(seed)?.surface(), FaceSurface::Nurbs(_)) {
        return Ok(Err(refusal));
    }
    bounded(context, seed, refusal)
}

/// The re-blend stage of `cluster` holding `seed`'s member: the members one
/// radius edit rebuilds together.
fn from_cluster(context: &Context<'_>, seed: FaceId, cluster: &BlendCluster) -> FeatureReading {
    let index = cluster.member_of(seed).unwrap_or(0);
    let members: Vec<usize> = cluster
        .reblend_order
        .iter()
        .find(|step| step.members.contains(&index))
        .map_or_else(|| vec![index], |step| step.members.clone());
    let member = &cluster.members[index];
    let mut faces = BTreeSet::new();
    let mut supports = BTreeSet::new();
    let mut deviation: f64 = 0.0;
    let mut tier = BlendFaceTier::Recognized;
    let mut sources = BTreeSet::new();
    let mut any_bounded = false;
    for &m in &members {
        let Some(other) = cluster.members.get(m) else {
            continue;
        };
        if other.form.is_bounded() {
            any_bounded = true;
        }
        faces.extend(other.faces.iter().copied());
        supports.extend(other.root_supports.iter().copied());
        let bound = match other.form {
            BlendMemberForm::BoundedRollingBall {
                deviation_bound,
                tier: member_tier,
            } => {
                if member_tier == BlendFaceTier::Approximate {
                    tier = BlendFaceTier::Approximate;
                }
                Some(deviation_bound)
            }
            BlendMemberForm::SampledSections { deviation, .. } => {
                if deviation > BlendFaceLimits::for_radius(other.radius).recognized {
                    tier = BlendFaceTier::Approximate;
                }
                Some(deviation)
            }
            BlendMemberForm::Cylinder
            | BlendMemberForm::Torus
            | BlendMemberForm::Sphere
            | BlendMemberForm::Plane
            | BlendMemberForm::Cone => None,
        };
        if let Some(bound) = bound {
            deviation = deviation.max(bound);
            sources.extend(other.faces.iter().copied());
        }
    }
    let faces: Vec<FaceId> = faces.into_iter().collect();
    let chamfer = member.kind.is_chamfer();
    let quality = if sources.is_empty() {
        FeatureQuality::Exact
    } else {
        FeatureQuality::Approximate {
            max_deviation: deviation,
            tier,
            sources: sources.into_iter().collect(),
        }
    };
    FeatureReading {
        seed,
        kind: if chamfer {
            FeatureKind::Chamfer
        } else {
            FeatureKind::Fillet
        },
        feature: Feature::Blend(BlendFeature {
            chamfer,
            radius: member.radius,
            supports: supports.into_iter().collect(),
            convexity: member.convexity,
            bounded: any_bounded,
        }),
        parameters: vec![FeatureParameter {
            name: if chamfer {
                Parameter::Distance
            } else {
                Parameter::Radius
            },
            value: member.radius,
            editable: Editability::Editable,
        }],
        deletable: context.deletable(&faces),
        faces,
        quality,
        volume: None,
        probe: None,
    }
}

/// A NURBS band [`crate::blend_face`] bounds, read with every face of its
/// band as a bounded resize reads it.
#[cfg(not(target_arch = "wasm32"))]
fn bounded(
    context: &Context<'_>,
    seed: FaceId,
    refusal: String,
) -> Result<Result<FeatureReading, String>, OperationsError> {
    use remus_math::compact_sort::CollectBTreeSet;

    let band = match crate::resize_blend::read_bounded_band(context.topo, context.solid, seed) {
        Ok(Some(band)) if !band.is_empty() => band,
        Ok(_) => {
            return Ok(Err(format!(
                "{refusal}; the face does not read as a bounded rolling-ball band"
            )));
        }
        Err(OperationsError::Topology(error)) => return Err(error.into()),
        Err(error) => return Ok(Err(format!("{refusal}; bounded band: {error}"))),
    };
    let faces: BTreeSet<FaceId> = band.iter().map(|reading| reading.face).collect_btree_set();
    let supports: BTreeSet<FaceId> = band
        .iter()
        .flat_map(|reading| reading.supports.iter().flatten().copied())
        .filter(|face| !faces.contains(face))
        .collect_btree_set();
    let faces: Vec<FaceId> = faces.into_iter().collect();
    let radius = band[0].radius;
    let tier = if band
        .iter()
        .any(|reading| reading.tier == BlendFaceTier::Approximate)
    {
        BlendFaceTier::Approximate
    } else {
        BlendFaceTier::Recognized
    };
    let max_deviation = band
        .iter()
        .map(crate::blend_face::BlendFaceReading::bound)
        .fold(0.0, f64::max);
    Ok(Ok(FeatureReading {
        seed,
        kind: FeatureKind::Fillet,
        feature: Feature::Blend(BlendFeature {
            chamfer: false,
            radius,
            supports: supports.into_iter().collect(),
            convexity: if band[0].convex {
                crate::blend_cluster::Convexity::Convex
            } else {
                crate::blend_cluster::Convexity::Concave
            },
            bounded: true,
        }),
        parameters: vec![FeatureParameter {
            name: Parameter::Radius,
            value: radius,
            editable: Editability::Editable,
        }],
        deletable: context.deletable(&faces),
        quality: FeatureQuality::Approximate {
            max_deviation,
            tier,
            sources: faces.clone(),
        },
        faces,
        volume: None,
        probe: None,
    }))
}

/// Bounded reads are not in the browser kernel: the face stays unnamed.
#[cfg(target_arch = "wasm32")]
#[allow(clippy::unnecessary_wraps)] // the native read's signature
fn bounded(
    _context: &Context<'_>,
    _seed: FaceId,
    refusal: String,
) -> Result<Result<FeatureReading, String>, OperationsError> {
    Ok(Err(format!(
        "{refusal}; bounded blend reads are not in the browser kernel"
    )))
}
