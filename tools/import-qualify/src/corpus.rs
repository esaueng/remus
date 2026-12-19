//! The corpus job: one STEP fixture, imported with no history, every face
//! and feature tried.
//!
//! Rows, keyed under `corpus/<file>/`:
//!
//! - `import`: the file reads.
//! - `s<i>/validate`: imported solid `i` passes strict validation. A source
//!   that fails it makes every edit on it fail validation too.
//! - `s<i>/f<j>/recognize`: face `j` of solid `i` (in `solid_faces` order) is
//!   a member of a recognized blend group. Faces recognition reports as
//!   plain (not a blend, no blend beside it) get no row.
//! - `s<i>/f<j>/elementary`: NURBS face `j` reads as a plane, cylinder, cone,
//!   sphere or torus at `1e-6`.
//! - `s<i>/g<k>/remove` and `s<i>/g<k>/resize`: the recognized blend group
//!   whose smallest member face is `k` is removed to its sharp form, and its
//!   first band is resized to 0.8 of its radius.
//! - `s<i>/x<k>/delete`: the heuristic feature (hole, pocket, chamfer) whose
//!   smallest face is `k` is deleted with `defeature`.
//! - `s<i>/x<k>/delete_faces` and `s<i>/g<k>/delete_faces`: the same
//!   feature, or the recognized blend group, deleted with `delete_faces` on
//!   a copy first normalized to elementary carriers (`normalize_to_elementary`
//!   at its default tolerance, all or nothing; when it refuses, the copy is
//!   read as imported). The row's detail says which, the route that built
//!   the result and the independent witness's verdict on a closure result.
//!   A closure result the witness agrees with is `pass`; any other valid
//!   result is `built`.

use std::collections::BTreeMap;
use std::path::Path;
use std::time::Instant;

use remus_geometry::convert::recognize_surface::{RecognizedSurface, recognize_surface};
use remus_io::step::reader::read_step;
use remus_operations::OperationsError;
use remus_operations::blend_cluster::{
    BlendCluster, BlendClusterError, BlendMemberKind, recognize_blend_cluster, remove_blend_cluster,
};
use remus_operations::defeature::defeature;
use remus_operations::delete_faces::{DeleteRoute, WitnessVerdict, delete_faces};
use remus_operations::feature_recognition::{Feature, recognize_features};
use remus_operations::heal::{NormalizeOptions, normalize_to_elementary};
use remus_operations::resize_blend::resize_blend;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::row::{Row, Status};
use crate::{DEFLECTION, judge_built, witness_detail};

/// Tolerance for reading a NURBS face as an elementary surface.
pub const ELEMENTARY_TOLERANCE: f64 = 1e-6;

/// Radius factor of the resize step.
pub const RESIZE_FACTOR: f64 = 0.8;

fn millis(started: Instant) -> f64 {
    started.elapsed().as_secs_f64() * 1000.0
}

/// Every row of one fixture.
#[must_use]
pub fn run_file(path: &Path) -> Vec<Row> {
    let name = path
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    let prefix = format!("corpus/{name}");
    let started = Instant::now();
    let text = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(error) => {
            return vec![
                Row::new(format!("{prefix}/import"), Status::Refused, 0.0)
                    .reason(Some(format!("unreadable: {error}"))),
            ];
        }
    };
    let mut topo = Topology::new();
    let solids = match read_step(&text, &mut topo) {
        Ok(solids) => solids,
        Err(error) => {
            return vec![
                Row::new(format!("{prefix}/import"), Status::Refused, millis(started))
                    .reason(Some(error.to_string())),
            ];
        }
    };
    let mut rows = vec![
        Row::new(format!("{prefix}/import"), Status::Built, millis(started))
            .detail(format!("{} solids", solids.len())),
    ];
    for (index, &solid) in solids.iter().enumerate() {
        rows.extend(run_solid(&topo, solid, &format!("{prefix}/s{index}")));
    }
    rows
}

fn run_solid(topo: &Topology, solid: SolidId, prefix: &str) -> Vec<Row> {
    let Ok(faces) = solid_faces(topo, solid) else {
        return vec![
            Row::new(format!("{prefix}/faces"), Status::Refused, 0.0)
                .reason(Some("solid_faces failed".to_owned())),
        ];
    };
    let ordinal: BTreeMap<FaceId, usize> = faces.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    let started = Instant::now();
    let (status, reason) = judge_built(topo, solid);
    let mut rows = vec![
        Row::new(format!("{prefix}/validate"), status, millis(started))
            .detail(format!("{} faces", faces.len()))
            .reason(reason),
    ];
    let mut groups: BTreeMap<usize, BlendCluster> = BTreeMap::new();
    for (j, &face) in faces.iter().enumerate() {
        let kind = topo
            .face(face)
            .map_or("missing", |f| f.surface().type_tag());
        let started = Instant::now();
        let read = recognize_blend_cluster(topo, solid, face);
        let ms = millis(started);
        let key = format!("{prefix}/f{j}/recognize");
        match read {
            Ok(cluster) if cluster.seed_is_member => {
                rows.push(Row::new(key, Status::Built, ms).detail(kind));
                let smallest = cluster
                    .faces()
                    .iter()
                    .filter_map(|f| ordinal.get(f).copied())
                    .min()
                    .unwrap_or(j);
                groups.entry(smallest).or_insert(cluster);
            }
            Ok(_)
            | Err(OperationsError::BlendCluster(BlendClusterError::NoDependentBlends { .. })) => {}
            Err(error) => rows.push(
                Row::new(key, Status::Refused, ms)
                    .detail(kind)
                    .reason(Some(refusal_class(&error))),
            ),
        }
        if let Some(FaceSurface::Nurbs(surface)) = topo
            .face(face)
            .ok()
            .map(remus_topology::face::Face::surface)
        {
            let started = Instant::now();
            let read = recognize_surface(surface, ELEMENTARY_TOLERANCE);
            let ms = millis(started);
            let degree = format!("nurbs ({}, {})", surface.degree_u(), surface.degree_v());
            let key = format!("{prefix}/f{j}/elementary");
            rows.push(match read {
                RecognizedSurface::NotRecognized => Row::new(key, Status::Refused, ms)
                    .detail(degree)
                    .reason(Some("not an elementary surface".to_owned())),
                other => Row::new(key, Status::Built, ms)
                    .detail(format!("{degree} as {}", elementary_name(&other))),
            });
        }
    }
    for (k, cluster) in &groups {
        rows.push(remove_group(
            topo,
            solid,
            cluster,
            &format!("{prefix}/g{k}/remove"),
        ));
        rows.push(resize_group(
            topo,
            solid,
            cluster,
            &format!("{prefix}/g{k}/resize"),
        ));
        rows.push(delete_faces_row(
            topo,
            solid,
            &cluster.faces(),
            "blend group",
            &format!("{prefix}/g{k}/delete_faces"),
        ));
    }
    rows.extend(delete_features(topo, solid, &ordinal, prefix));
    rows
}

const fn elementary_name(surface: &RecognizedSurface) -> &'static str {
    match surface {
        RecognizedSurface::Plane { .. } => "plane",
        RecognizedSurface::Cylinder { .. } => "cylinder",
        RecognizedSurface::Sphere { .. } => "sphere",
        RecognizedSurface::Cone { .. } => "cone",
        RecognizedSurface::Torus { .. } => "torus",
        RecognizedSurface::NotRecognized => "none",
    }
}

/// A recognition refusal's reason with face indices dropped, so one class
/// reads the same on every face.
fn refusal_class(error: &OperationsError) -> String {
    match error {
        OperationsError::BlendCluster(BlendClusterError::UnrecognizedMember { reason, .. }) => {
            format!("unproven: {reason}")
        }
        OperationsError::BlendCluster(BlendClusterError::NoSharpForm { reason, .. }) => {
            format!("no sharp form: {reason}")
        }
        other => other.to_string(),
    }
}

fn remove_group(topo: &Topology, solid: SolidId, cluster: &BlendCluster, key: &str) -> Row {
    let mut scratch = topo.clone();
    let started = Instant::now();
    let result = remove_blend_cluster(&mut scratch, solid, cluster);
    let ms = millis(started);
    let detail = format!("{} members", cluster.members.len());
    match result {
        Ok(restoration) => {
            let (status, reason) = judge_built(&scratch, restoration.solid);
            Row::new(key.to_owned(), status, ms)
                .detail(detail)
                .reason(reason)
        }
        Err(error) => Row::new(key.to_owned(), Status::Refused, ms)
            .detail(detail)
            .reason(Some(error.to_string())),
    }
}

fn resize_group(topo: &Topology, solid: SolidId, cluster: &BlendCluster, key: &str) -> Row {
    let Some(member) = cluster
        .members
        .iter()
        .find(|m| matches!(m.kind, BlendMemberKind::Band | BlendMemberKind::ChamferBand))
    else {
        return Row::new(key.to_owned(), Status::Refused, 0.0)
            .reason(Some("the group has no band to resize".to_owned()));
    };
    let Some(&face) = member.faces.first() else {
        return Row::new(key.to_owned(), Status::Refused, 0.0)
            .reason(Some("the band has no face".to_owned()));
    };
    let mut scratch = topo.clone();
    let started = Instant::now();
    let to = member.radius * RESIZE_FACTOR;
    let result = resize_blend(&mut scratch, solid, face, member.radius, to);
    let ms = millis(started);
    let detail = format!("{:?} R{:.4} -> R{to:.4}", member.kind, member.radius);
    match result {
        Ok(resized) => {
            let (status, reason) = judge_built(&scratch, resized.solid);
            Row::new(key.to_owned(), status, ms)
                .detail(detail)
                .reason(reason)
        }
        Err(error) => Row::new(key.to_owned(), Status::Refused, ms)
            .detail(detail)
            .reason(Some(error.to_string())),
    }
}

fn delete_features(
    topo: &Topology,
    solid: SolidId,
    ordinal: &BTreeMap<FaceId, usize>,
    prefix: &str,
) -> Vec<Row> {
    let Ok(features) = recognize_features(topo, solid, DEFLECTION) else {
        return vec![
            Row::new(format!("{prefix}/features"), Status::Refused, 0.0)
                .reason(Some("recognize_features failed".to_owned())),
        ];
    };
    let mut seen: BTreeMap<usize, (&'static str, Vec<FaceId>)> = BTreeMap::new();
    for feature in features {
        let (kind, faces) = match feature {
            Feature::Hole { faces, .. } => ("hole", faces),
            Feature::Pocket { floor, mut walls } => {
                walls.push(floor);
                ("pocket", walls)
            }
            Feature::Chamfer { face, .. } => ("chamfer", vec![face]),
            _ => continue,
        };
        let Some(smallest) = faces.iter().filter_map(|f| ordinal.get(f).copied()).min() else {
            continue;
        };
        seen.entry(smallest).or_insert((kind, faces));
    }
    seen.into_iter()
        .flat_map(|(k, (kind, faces))| {
            let key = format!("{prefix}/x{k}/delete");
            let mut scratch = topo.clone();
            let started = Instant::now();
            let result = defeature(&mut scratch, solid, &faces);
            let ms = millis(started);
            let detail = format!("{kind}, {} faces", faces.len());
            let row = match result {
                Ok(result) => {
                    let (status, reason) = judge_built(&scratch, result);
                    Row::new(key, status, ms).detail(detail).reason(reason)
                }
                Err(error) => Row::new(key, Status::Refused, ms)
                    .detail(detail)
                    .reason(Some(error.to_string())),
            };
            [
                row,
                delete_faces_row(
                    topo,
                    solid,
                    &faces,
                    kind,
                    &format!("{prefix}/x{k}/delete_faces"),
                ),
            ]
        })
        .collect()
}

/// Delete `faces` with `delete_faces` on a copy of the import normalized to
/// elementary carriers where the normalization accepts it.
fn delete_faces_row(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    kind: &str,
    key: &str,
) -> Row {
    let mut scratch = topo.clone();
    let started = Instant::now();
    let normalized = normalize_to_elementary(&mut scratch, solid, NormalizeOptions::default())
        .map_or_else(
            |_| "as imported".to_owned(),
            |report| format!("normalized {} faces", report.faces.len()),
        );
    let result = delete_faces(&mut scratch, solid, faces);
    let ms = millis(started);
    let detail = format!("{kind}, {} faces, {normalized}", faces.len());
    match result {
        Ok(result) => {
            let (status, reason) = judge_built(&scratch, result.solid);
            // A closure result its independent witness agrees with is
            // checked against a second construction: a pass.
            let status = if status == Status::Built
                && result.route == DeleteRoute::Closure
                && result.witness == WitnessVerdict::Agreed
            {
                Status::Pass
            } else {
                status
            };
            Row::new(key.to_owned(), status, ms)
                .detail(format!(
                    "{detail}, by {}{}",
                    result.route.as_str(),
                    witness_detail(&result.witness)
                ))
                .reason(reason)
        }
        Err(error) => Row::new(key.to_owned(), Status::Refused, ms)
            .detail(detail)
            .reason(Some(error.to_string())),
    }
}
