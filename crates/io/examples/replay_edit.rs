//! Replay a single direct edit on a local arena solid.
//!
//! cargo run --profile ci-test -p remus-io --example replay_edit -- body.arena edit.json
//!
//! Example edit documents:
//! - `{"op":"resize-cylinder","face":{"type":"cylinder","radius":31},"value":27}`
//! - `{"op":"move-faces","face":{"type":"plane","normal":[0,-1,0],"d":10},"value":5}`
//! - `{"op":"resize-blend","face":{"type":"torus","radius":4},"value":2}`
//! - `{"op":"fillet","edge":{"start":[0,0,0],"end":[0,0,10]},"value":1}`
//!
//! Plane selectors use the outward equation `normal · point = d`. Cylinder
//! and sphere selectors use surface radius; a torus uses its minor radius.
//! Selectors must identify exactly one entity at the kernel's default
//! tolerance, unless the face edit carries `"near": [x, y, z]`: then, among
//! several matching faces, the one with a vertex nearest that point is used
//! (a blend feature with several bands of one radius). A `move-faces` edit
//! with `"all": true` moves every matching face together (a block face the
//! boss split into coplanar pieces). Use `"ambiguous_rim": "chamfer"` or
//! `"ambiguous_rim": "draft"` to resolve a history-free rim band. Edge
//! endpoint order is immaterial. Volume uses the kernel
//! volume query with 0.01 model-unit deflection where tessellation is needed.
//! The output is one JSON record, even for input errors. A refused edit
//! reports the source face and validation counts and a null after-volume.

use std::{env, fs, path::Path, process::ExitCode, time::Instant};

use remus_io::arena_io::deserialize_solid;
use remus_math::{tolerance::Tolerance, vec::Vec3};
use remus_operations::{
    OperationsError, RefusalKind,
    blend_ops::{blend_failure_code, fillet_v2},
    measure::solid_volume,
    push_pull::{
        AmbiguousRimResolution, MoveFacesOptions, move_faces, resize_cylindrical_face,
        with_move_options,
    },
    resize_blend::{resize_blend, resize_blend_failure_code},
    validate::validate_solid,
};
use remus_topology::{
    Topology,
    edge::EdgeId,
    explorer::{face_vertices, solid_edges, solid_faces},
    face::{FaceId, FaceSurface},
    solid::SolidId,
};
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "kebab-case", deny_unknown_fields)]
enum Request {
    ResizeCylinder {
        face: FaceSelector,
        value: f64,
        #[serde(default)]
        near: Option<[f64; 3]>,
    },
    MoveFaces {
        face: FaceSelector,
        value: f64,
        #[serde(default)]
        near: Option<[f64; 3]>,
        #[serde(default)]
        all: bool,
        #[serde(default)]
        ambiguous_rim: Option<String>,
    },
    ResizeBlend {
        face: FaceSelector,
        value: f64,
        #[serde(default)]
        near: Option<[f64; 3]>,
    },
    Fillet {
        edge: EdgeSelector,
        value: f64,
    },
}

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "kebab-case", deny_unknown_fields)]
enum FaceSelector {
    Plane { normal: [f64; 3], d: f64 },
    Cylinder { radius: f64 },
    Sphere { radius: f64 },
    Torus { radius: f64 },
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct EdgeSelector {
    start: [f64; 3],
    end: [f64; 3],
}

impl FaceSelector {
    fn matches(&self, surface: &FaceSurface, reversed: bool, tol: Tolerance) -> bool {
        match (self, surface) {
            (Self::Cylinder { radius }, FaceSurface::Cylinder(surface)) => {
                tol.approx_eq(*radius, surface.radius())
            }
            (Self::Sphere { radius }, FaceSurface::Sphere(surface)) => {
                tol.approx_eq(*radius, surface.radius())
            }
            (Self::Torus { radius }, FaceSurface::Torus(surface)) => {
                tol.approx_eq(*radius, surface.minor_radius())
            }
            (Self::Plane { normal, d }, FaceSurface::Plane { normal: n, d: h }) => {
                let query = Vec3::new(normal[0], normal[1], normal[2]);
                let (Ok(direction), Ok(outward)) = (query.normalize(), n.normalize()) else {
                    return false;
                };
                let sign = if reversed { -1.0 } else { 1.0 };
                direction.dot(outward * sign) >= 1.0 - tol.angular
                    && tol.approx_eq(*d / query.length(), sign * h / n.length())
            }
            _ => false,
        }
    }

    fn select_all(&self, topo: &Topology, solid: SolidId) -> Result<Vec<FaceId>, String> {
        let mut matches = Vec::new();
        for face in solid_faces(topo, solid).map_err(|error| error.to_string())? {
            let data = topo.face(face).map_err(|error| error.to_string())?;
            if self.matches(data.surface(), data.is_reversed(), Tolerance::new()) {
                matches.push(face);
            }
        }
        Ok(matches)
    }

    fn select(
        &self,
        topo: &Topology,
        solid: SolidId,
        near: Option<[f64; 3]>,
    ) -> Result<FaceId, String> {
        let matches = self.select_all(topo, solid)?;
        if let (Some(point), [_, _, ..]) = (near, matches.as_slice()) {
            let target = Vec3::new(point[0], point[1], point[2]);
            let distance = |face: FaceId| -> Result<f64, String> {
                let mut best = f64::INFINITY;
                for vertex in face_vertices(topo, face).map_err(|error| error.to_string())? {
                    let p = topo
                        .vertex(vertex)
                        .map_err(|error| error.to_string())?
                        .point()
                        .0;
                    best = best.min((Vec3::new(p[0], p[1], p[2]) - target).length());
                }
                Ok(best)
            };
            let mut nearest = (f64::INFINITY, matches[0]);
            for &face in &matches {
                let d = distance(face)?;
                if d < nearest.0 {
                    nearest = (d, face);
                }
            }
            return Ok(nearest.1);
        }
        unique(&matches, "face")
    }
}

impl EdgeSelector {
    fn select(&self, topo: &Topology, solid: SolidId) -> Result<EdgeId, String> {
        let tol = Tolerance::new();
        let coincides = |a: [f64; 3], b: [f64; 3]| {
            (Vec3::new(a[0], a[1], a[2]) - Vec3::new(b[0], b[1], b[2])).length() <= tol.linear
        };
        let mut matches = Vec::new();
        for edge in solid_edges(topo, solid).map_err(|error| error.to_string())? {
            let data = topo.edge(edge).map_err(|error| error.to_string())?;
            let start = topo
                .vertex(data.start())
                .map_err(|error| error.to_string())?
                .point()
                .0;
            let end = topo
                .vertex(data.end())
                .map_err(|error| error.to_string())?
                .point()
                .0;
            if (coincides(start, self.start) && coincides(end, self.end))
                || (coincides(start, self.end) && coincides(end, self.start))
            {
                matches.push(edge);
            }
        }
        unique(&matches, "edge")
    }
}

fn unique<T: Copy>(matches: &[T], entity: &str) -> Result<T, String> {
    match matches {
        [id] => Ok(*id),
        _ => Err(format!(
            "{entity} selector matched {} entities; expected one",
            matches.len()
        )),
    }
}

struct Edit {
    result: Result<SolidId, OperationsError>,
    elapsed_ms: f64,
}

impl Request {
    fn run(&self, topo: &mut Topology, solid: SolidId) -> Result<Edit, String> {
        let (start, result) = match self {
            Self::ResizeCylinder { face, value, near } => {
                let face = face.select(topo, solid, *near)?;
                (
                    Instant::now(),
                    resize_cylindrical_face(topo, solid, face, *value),
                )
            }
            Self::MoveFaces {
                face,
                value,
                near,
                all,
                ambiguous_rim,
            } => {
                let faces = if *all {
                    let faces = face.select_all(topo, solid)?;
                    if faces.is_empty() {
                        return Err("face selector matched no entities".into());
                    }
                    faces
                } else {
                    vec![face.select(topo, solid, *near)?]
                };
                let resolution = match ambiguous_rim.as_deref() {
                    None => AmbiguousRimResolution::Refuse,
                    Some("chamfer") => AmbiguousRimResolution::TreatAsChamfer,
                    Some("draft") => AmbiguousRimResolution::TreatAsDraft,
                    Some(_) => return Err("ambiguous_rim must be chamfer or draft".into()),
                };
                let options = MoveFacesOptions::new().with_ambiguous_rim(resolution);
                (
                    Instant::now(),
                    with_move_options(options, || move_faces(topo, solid, &faces, *value)),
                )
            }
            Self::ResizeBlend { face, value, near } => {
                let id = face.select(topo, solid, *near)?;
                let (FaceSelector::Cylinder { radius }
                | FaceSelector::Sphere { radius }
                | FaceSelector::Torus { radius }) = *face
                else {
                    return Err("resize-blend requires a cylinder, sphere or torus selector".into());
                };
                (
                    Instant::now(),
                    resize_blend(topo, solid, id, radius, *value).map(|result| result.solid),
                )
            }
            Self::Fillet { edge, value } => {
                let edge = edge.select(topo, solid)?;
                (
                    Instant::now(),
                    fillet_v2(topo, solid, &[edge], *value).map(|result| result.solid),
                )
            }
        };
        Ok(Edit {
            result,
            elapsed_ms: start.elapsed().as_secs_f64() * 1000.0,
        })
    }

    fn diagnostic<'a>(&self, error: &'a OperationsError) -> (&'static str, Option<&'a str>) {
        // Operations re-exports the public direct-edit error types. Use
        // legacy kernel codes where one exists, with the native size or
        // capability verdict reported independently.
        use remus_operations::OffsetError;
        use remus_operations::blend_cluster::BlendClusterError;

        match error {
            OperationsError::Offset(OffsetError::UnsupportedMoveFace { cause, .. }) => {
                ("unsupported_move_face", Some(cause.code()))
            }
            OperationsError::Offset(OffsetError::TopologyChange { reason, .. }) => {
                ("topology_change", Some(reason))
            }
            OperationsError::BlendCluster(error) => {
                let reason = if let BlendClusterError::DiameterUnbuildable { cause, .. } = error {
                    Some(cause.code())
                } else {
                    None
                };
                (error.code(), reason)
            }
            OperationsError::ResizeBlend(error) => (error.code(), None),
            OperationsError::AmbiguousRimChamfer(_) => ("ambiguous_rim_chamfer", None),
            OperationsError::InvalidInput { reason }
            | OperationsError::EditRefused { reason, .. } => ("invalid_argument", Some(reason)),
            OperationsError::ExactOnlyUnattainable { .. } => ("exact_only_unattainable", None),
            _ => match self {
                Self::ResizeBlend { .. } => (resize_blend_failure_code(error), None),
                Self::Fillet { .. } => (blend_failure_code(error), None),
                _ => ("operation_failed", None),
            },
        }
    }
}

fn replay() -> Result<Value, Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let [arena, edit] = args.as_slice() else {
        return Err("usage: replay_edit <body.arena> <edit.json>".into());
    };
    replay_files(Path::new(arena), Path::new(edit))
}

/// Replay `edit` on the solid in `arena` and return the JSON record.
///
/// # Errors
///
/// Unreadable input or a selector that does not resolve.
pub fn replay_files(arena: &Path, edit: &Path) -> Result<Value, Box<dyn std::error::Error>> {
    let mut topo = Topology::new();
    let source = deserialize_solid(&fs::read(arena)?, &mut topo)?;
    let request: Request = serde_json::from_slice(&fs::read(edit)?)?;
    let before = solid_volume(&topo, source, 0.01).ok();
    let Edit { result, elapsed_ms } = request.run(&mut topo, source)?;
    let inspected = result.as_ref().copied().unwrap_or(source);
    let after = result
        .as_ref()
        .ok()
        .and_then(|&solid| solid_volume(&topo, solid, 0.01).ok());
    let refusal = result.as_ref().err().map(|error| {
        let (code, reason) = request.diagnostic(error);
        json!({"kind": error.refusal_kind().code(), "code": code, "reason": reason, "message": error.to_string()})
    });
    Ok(json!({
        "outcome": if refusal.is_some() { "refused" } else { "built" },
        "refusal": refusal,
        "elapsedMs": elapsed_ms,
        "faceCount": solid_faces(&topo, inspected).ok().map(|faces| faces.len()),
        "validationErrorCount": validate_solid(&topo, inspected).ok().map(|report| report.error_count()),
        "volumeBefore": before,
        "volumeAfter": after,
    }))
}

#[allow(clippy::print_stdout)]
fn main() -> ExitCode {
    match replay() {
        Ok(record) => {
            println!("{record}");
            ExitCode::SUCCESS
        }
        Err(error) => {
            println!(
                "{}",
                json!({
                    "outcome": "error",
                    "refusal": {
                        "kind": RefusalKind::InvalidInput.code(),
                        "code": "invalid_replay_input",
                        "reason": null,
                        "message": error.to_string()
                    },
                    "elapsedMs": null,
                    "faceCount": null,
                    "validationErrorCount": null,
                    "volumeBefore": null,
                    "volumeAfter": null
                })
            );
            ExitCode::FAILURE
        }
    }
}
