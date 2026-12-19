//! The feature matrix: a feature round-tripped through STEP, then deleted
//! and edited.
//!
//! The feature is built natively, written to STEP and read back with no
//! history, then deleted by every route and edited at one dimension. Each
//! result is compared with the volume of the same part built
//! fresh (without the feature for a delete, at the new dimension for an
//! edit).
//!
//! Rows, keyed under `feature/<case>/`: `import` (the round trip kept the
//! feature's faces), `delete/defeature`, `delete/remove_blends`,
//! `delete/blend_cluster`, `delete/delete_faces` and `edit`.

use std::path::{Path, PathBuf};
use std::time::Instant;

use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_cluster::{recognize_blend_cluster, remove_blend_cluster};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::row::{Row, Status};
use crate::{DEFLECTION, judge_built};

type R<T> = Result<T, OperationsError>;

/// Relative volume difference a result may have from its twin.
pub const VOLUME_TOLERANCE: f64 = 1e-6;

/// An axis-aligned region that selects faces and edges by their vertices.
#[derive(Debug, Clone, Copy)]
pub struct Region(pub [f64; 3], pub [f64; 3]);

impl Region {
    fn holds(&self, p: Point3) -> bool {
        let q = [p.x(), p.y(), p.z()];
        (0..3).all(|i| q[i] >= self.0[i] - 1e-6 && q[i] <= self.1[i] + 1e-6)
    }
}

/// The edit a case makes.
#[derive(Debug, Clone, Copy)]
pub enum Edit {
    /// Resize the feature's cylinder of radius `p` to this radius.
    Radius(f64),
    /// Resize the blend from `p` to `p_new` through `resize_blend`.
    Blend,
    /// Move the faces inside the region by this distance.
    Move(Region, f64),
    /// No dimension edit route is tried.
    None,
}

/// Where the case's part comes from.
#[derive(Debug, Clone, Copy)]
pub enum Part {
    /// Built by a function of the feature's dimension.
    Built(fn(&mut Topology, f64) -> R<SolidId>),
    /// The pipe tee fixture filleted on its outer seam at the given radius;
    /// at the radius of `fixture`, that fixture is read instead.
    PipeTee {
        /// A STEP file with the tee filleted at `radius`.
        fixture: &'static str,
        /// Its radius.
        radius: f64,
    },
}

/// One row of the matrix.
#[derive(Debug, Clone, Copy)]
pub struct Case {
    /// Job slug.
    pub slug: &'static str,
    /// The part with the feature at dimension `p`.
    pub part: Part,
    /// The part without the feature.
    pub base: Part,
    /// The base part has no feature: `base` is `part` at this dimension.
    pub base_p: Option<f64>,
    /// The feature's dimension.
    pub p: f64,
    /// The dimension the edit reaches.
    pub p_new: f64,
    /// Selects the feature's faces after the round trip.
    pub region: Region,
    /// Faces wholly inside this region are left out of the selection: a
    /// face of the base part that `region` also holds.
    pub keep: Option<Region>,
    /// The dimension edit.
    pub edit: Edit,
}

fn bx(t: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> R<SolidId> {
    let s = make_box(t, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2])?;
    transform_solid(t, s, &Mat4::translation(lo[0], lo[1], lo[2]))?;
    Ok(s)
}

fn cyl(t: &mut Topology, x: f64, y: f64, z0: f64, z1: f64, r: f64) -> R<SolidId> {
    let s = make_cylinder(t, r, z1 - z0)?;
    transform_solid(t, s, &Mat4::translation(x, y, z0))?;
    Ok(s)
}

fn block(t: &mut Topology, _: f64) -> R<SolidId> {
    bx(t, [0.0, 0.0, 0.0], [100.0, 60.0, 20.0])
}

fn cut(t: &mut Topology, a: SolidId, b: SolidId) -> R<SolidId> {
    boolean(t, BooleanOp::Cut, a, b)
}

fn fuse(t: &mut Topology, a: SolidId, b: SolidId) -> R<SolidId> {
    boolean(t, BooleanOp::Fuse, a, b)
}

fn edge_points(t: &Topology, e: EdgeId) -> Vec<Point3> {
    let Ok(edge) = t.edge(e) else {
        return Vec::new();
    };
    let mut pts: Vec<Point3> = [edge.start(), edge.end()]
        .into_iter()
        .filter_map(|v| t.vertex(v).ok().map(remus_topology::vertex::Vertex::point))
        .collect();
    if let EdgeCurve::Circle(c) = edge.curve() {
        pts.push(c.center());
    }
    pts
}

fn edges_in(t: &Topology, s: SolidId, b: Region) -> R<Vec<EdgeId>> {
    Ok(solid_edges(t, s)?
        .into_iter()
        .filter(|&e| edge_points(t, e).into_iter().all(|p| b.holds(p)))
        .collect())
}

fn face_points(t: &Topology, f: FaceId) -> R<Vec<Point3>> {
    let face = t.face(f)?;
    let mut out = Vec::new();
    for w in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in t.wire(w)?.edges() {
            out.extend(edge_points(t, oe.edge()));
        }
    }
    Ok(out)
}

fn faces_in(t: &Topology, s: SolidId, b: Region) -> R<Vec<FaceId>> {
    let mut out = Vec::new();
    for f in solid_faces(t, s)? {
        if face_points(t, f)?.into_iter().all(|p| b.holds(p)) {
            out.push(f);
        }
    }
    Ok(out)
}

fn fillet(t: &mut Topology, s: SolidId, b: Region, r: f64) -> R<SolidId> {
    let edges = edges_in(t, s, b)?;
    let edges = remus_operations::query::filter_filletable_edges(t, s, &edges)?;
    Ok(remus_operations::blend_ops::fillet_cascade(t, s, &edges, r)?.solid)
}

/// An equal-setback chamfer: the planar re-trim first, then the walking
/// engine, which also bevels a hole's rim (the planar route only re-trims
/// outer boundaries).
fn chamfer(t: &mut Topology, s: SolidId, b: Region, d: f64) -> R<SolidId> {
    let edges = edges_in(t, s, b)?;
    remus_operations::chamfer::chamfer(t, s, &edges, d)
        .or_else(|_| Ok(remus_operations::blend_ops::chamfer_v2(t, s, &edges, d, d)?.solid))
}

fn holed_block(t: &mut Topology) -> R<SolidId> {
    let b = block(t, 0.0)?;
    let c = cyl(t, 30.0, 30.0, -1.0, 21.0, 5.0)?;
    cut(t, b, c)
}

fn bossed_block(t: &mut Topology) -> R<SolidId> {
    let b = block(t, 0.0)?;
    let c = cyl(t, 70.0, 30.0, 20.0, 30.0, 8.0)?;
    fuse(t, b, c)
}

fn read_fixture(t: &mut Topology, path: &Path) -> R<SolidId> {
    let text = std::fs::read_to_string(path).map_err(|e| OperationsError::InvalidInput {
        reason: format!("{}: {e}", path.display()),
    })?;
    let solids = read_step(&text, t).map_err(|e| OperationsError::InvalidInput {
        reason: format!("{}: {e}", path.display()),
    })?;
    solids
        .first()
        .copied()
        .ok_or_else(|| OperationsError::InvalidInput {
            reason: format!("{}: no solid", path.display()),
        })
}

/// The sharp equal-diameter pipe tee every pipe-tee case starts from.
pub const PIPE_TEE: &str = "pipe-tee.step";

fn pipe_tee_fillet(t: &mut Topology, data: &Path, r: f64) -> R<SolidId> {
    let s = read_fixture(t, &data.join(PIPE_TEE))?;
    let edges: Vec<EdgeId> = solid_edges(t, s)?
        .into_iter()
        .filter(|&e| {
            t.edge(e).is_ok_and(|edge| {
                matches!(edge.curve(), EdgeCurve::Ellipse(el) if (el.semi_minor() - 15.0).abs() < 1e-9)
            })
        })
        .collect();
    let edges = remus_operations::query::filter_filletable_edges(t, s, &edges)?;
    Ok(remus_operations::blend_ops::fillet_cascade(t, s, &edges, r)?.solid)
}

impl Part {
    fn build(self, t: &mut Topology, data: &Path, p: f64) -> R<SolidId> {
        match self {
            Self::Built(f) => f(t, p),
            Self::PipeTee { fixture, radius } if (p - radius).abs() < 1e-12 => {
                read_fixture(t, &data.join(fixture))
            }
            Self::PipeTee { .. } if p.abs() < 1e-12 => read_fixture(t, &data.join(PIPE_TEE)),
            Self::PipeTee { .. } => pipe_tee_fillet(t, data, p),
        }
    }
}

const TOP_FRONT_EDGE: Region = Region([-1.0, -0.1, 19.9], [101.0, 0.1, 20.1]);
const HOLE_RIM: Region = Region([24.0, 24.0, 19.9], [36.0, 36.0, 20.1]);
const NO_TEE: Part = Part::PipeTee {
    fixture: PIPE_TEE,
    radius: f64::NAN,
};

/// Every case of the matrix.
#[must_use]
pub fn cases() -> Vec<Case> {
    vec![
        Case {
            slug: "through-hole",
            part: Part::Built(|t, r| {
                let b = block(t, 0.0)?;
                let c = cyl(t, 30.0, 30.0, -1.0, 21.0, r)?;
                cut(t, b, c)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 5.0,
            p_new: 7.0,
            region: Region([24.0, 24.0, -0.1], [36.0, 36.0, 20.1]),
            keep: None,
            edit: Edit::Radius(7.0),
        },
        Case {
            slug: "blind-hole",
            part: Part::Built(|t, d| {
                let b = block(t, 0.0)?;
                let c = cyl(t, 30.0, 30.0, 20.0 - d, 21.0, 5.0)?;
                cut(t, b, c)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 8.0,
            p_new: 11.0,
            region: Region([24.0, 24.0, 11.9], [36.0, 36.0, 20.1]),
            keep: None,
            edit: Edit::Move(Region([24.0, 24.0, 11.9], [36.0, 36.0, 12.1]), -3.0),
        },
        Case {
            slug: "counterbore",
            part: Part::Built(|t, r| {
                let b = block(t, 0.0)?;
                let c = cyl(t, 30.0, 30.0, -1.0, 21.0, 4.0)?;
                let b = cut(t, b, c)?;
                let c = cyl(t, 30.0, 30.0, 15.0, 21.0, r)?;
                cut(t, b, c)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 7.0,
            p_new: 8.0,
            region: Region([22.0, 22.0, -0.1], [38.0, 38.0, 20.1]),
            keep: None,
            edit: Edit::Radius(8.0),
        },
        Case {
            slug: "boss-height",
            part: Part::Built(|t, h| {
                let b = block(t, 0.0)?;
                let c = cyl(t, 70.0, 30.0, 20.0, 20.0 + h, 8.0)?;
                fuse(t, b, c)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 10.0,
            p_new: 15.0,
            region: Region([61.0, 21.0, 19.9], [79.0, 39.0, 30.1]),
            keep: None,
            edit: Edit::Move(Region([61.0, 21.0, 29.9], [79.0, 39.0, 30.1]), 5.0),
        },
        Case {
            slug: "boss-radius",
            part: Part::Built(|t, r| {
                let b = block(t, 0.0)?;
                let c = cyl(t, 70.0, 30.0, 20.0, 30.0, r)?;
                fuse(t, b, c)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 8.0,
            p_new: 10.0,
            region: Region([61.0, 21.0, 19.9], [79.0, 39.0, 30.1]),
            keep: None,
            edit: Edit::Radius(10.0),
        },
        Case {
            slug: "pocket",
            part: Part::Built(|t, d| {
                let b = block(t, 0.0)?;
                let p = bx(t, [35.0, 20.0, 20.0 - d], [65.0, 40.0, 21.0])?;
                cut(t, b, p)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 6.0,
            p_new: 8.0,
            region: Region([35.0, 20.0, 13.9], [65.0, 40.0, 20.1]),
            keep: None,
            edit: Edit::Move(Region([35.0, 20.0, 13.9], [65.0, 40.0, 14.1]), -2.0),
        },
        Case {
            slug: "pad",
            part: Part::Built(|t, h| {
                let b = block(t, 0.0)?;
                let p = bx(t, [40.0, 20.0, 20.0], [60.0, 40.0, 20.0 + h])?;
                fuse(t, b, p)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 8.0,
            p_new: 12.0,
            region: Region([40.0, 20.0, 19.9], [60.0, 40.0, 28.1]),
            keep: None,
            edit: Edit::Move(Region([40.0, 20.0, 27.9], [60.0, 40.0, 28.1]), 4.0),
        },
        Case {
            slug: "through-slot",
            part: Part::Built(|t, w| {
                let b = block(t, 0.0)?;
                let p = bx(t, [-1.0, 25.0, 10.0], [101.0, 25.0 + w, 21.0])?;
                cut(t, b, p)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 10.0,
            p_new: 12.0,
            region: Region([-0.1, 25.0, 9.9], [100.1, 35.0, 20.1]),
            keep: None,
            edit: Edit::Move(Region([-0.1, 34.9, 9.9], [100.1, 35.1, 20.1]), -2.0),
        },
        Case {
            slug: "chamfer-straight-edge",
            part: Part::Built(|t, d| {
                let b = block(t, 0.0)?;
                chamfer(t, b, TOP_FRONT_EDGE, d)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 2.0,
            p_new: 3.0,
            region: Region([-0.1, -0.1, 16.9], [100.1, 3.1, 20.1]),
            keep: None,
            edit: Edit::Blend,
        },
        Case {
            slug: "fillet-straight-edge",
            part: Part::Built(|t, r| {
                let b = block(t, 0.0)?;
                fillet(t, b, TOP_FRONT_EDGE, r)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 3.0,
            p_new: 5.0,
            region: Region([-0.1, -0.1, 14.9], [100.1, 5.1, 20.1]),
            keep: None,
            edit: Edit::Blend,
        },
        Case {
            slug: "fillet-sphere-corner",
            part: Part::Built(|t, r| {
                let b = block(t, 0.0)?;
                fillet(t, b, Region([-1.0, 59.9, -1.0], [100.1, 60.1, 21.0]), r)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 4.0,
            p_new: 6.0,
            region: Region([-0.1, 53.9, -0.1], [100.1, 60.1, 20.1]),
            // The block's back face, which the round trims but did not make.
            keep: Some(Region([3.9, 59.9, 3.9], [96.1, 60.1, 16.1])),
            edit: Edit::Blend,
        },
        Case {
            slug: "fillet-hole-rim",
            part: Part::Built(|t, r| {
                let b = holed_block(t)?;
                fillet(t, b, HOLE_RIM, r)
            }),
            base: Part::Built(|t, _| holed_block(t)),
            base_p: None,
            p: 1.0,
            p_new: 2.0,
            region: Region([22.0, 22.0, 15.9], [38.0, 38.0, 20.1]),
            keep: None,
            edit: Edit::Blend,
        },
        Case {
            slug: "fillet-boss-foot",
            part: Part::Built(|t, r| {
                let b = bossed_block(t)?;
                fillet(t, b, Region([61.0, 21.0, 19.9], [79.0, 39.0, 20.1]), r)
            }),
            base: Part::Built(|t, _| bossed_block(t)),
            base_p: None,
            p: 2.0,
            p_new: 3.0,
            region: Region([57.0, 17.0, 19.9], [83.0, 43.0, 23.1]),
            keep: None,
            edit: Edit::Blend,
        },
        Case {
            slug: "chamfer-hole-rim",
            part: Part::Built(|t, d| {
                let b = holed_block(t)?;
                chamfer(t, b, HOLE_RIM, d)
            }),
            base: Part::Built(|t, _| holed_block(t)),
            base_p: None,
            p: 1.0,
            p_new: 1.5,
            region: Region([22.0, 22.0, 17.9], [38.0, 38.0, 20.1]),
            keep: None,
            edit: Edit::Blend,
        },
        Case {
            slug: "spherical-dimple",
            part: Part::Built(|t, r| {
                let b = block(t, 0.0)?;
                let s = make_sphere(t, r, 8)?;
                transform_solid(t, s, &Mat4::translation(50.0, 30.0, 20.0))?;
                cut(t, b, s)
            }),
            base: Part::Built(block),
            base_p: None,
            p: 8.0,
            p_new: 8.0,
            region: Region([41.0, 21.0, 11.9], [59.0, 39.0, 20.1]),
            keep: None,
            edit: Edit::None,
        },
        Case {
            slug: "pipe-tee-fillet-r4",
            part: NO_TEE,
            base: NO_TEE,
            base_p: Some(0.0),
            p: 4.0,
            p_new: 3.0,
            region: PIPE_TEE_BANDS,
            keep: None,
            edit: Edit::Blend,
        },
        Case {
            slug: "pipe-tee-fillet-r10-fixture",
            part: Part::PipeTee {
                fixture: "pipe-tee-10-mm-fillet.step",
                radius: 10.0,
            },
            base: NO_TEE,
            base_p: Some(0.0),
            p: 10.0,
            p_new: 8.0,
            region: PIPE_TEE_BANDS,
            keep: None,
            edit: Edit::Blend,
        },
    ]
}

/// The outer seam's bands: the run's wall is `|y|, |z| ≤ 15`, and the bands
/// stand off it by at most the radius.
const PIPE_TEE_BANDS: Region = Region([-30.0, -15.1, -15.1], [30.0, 15.1, 30.0]);

fn reimport(t: &Topology, s: SolidId) -> Result<(Topology, SolidId), String> {
    let text = write_step(t, &[s]).map_err(|e| format!("write_step: {e}"))?;
    let mut fresh = Topology::new();
    let solids = read_step(&text, &mut fresh).map_err(|e| format!("read_step: {e}"))?;
    let solid = *solids.first().ok_or("read_step: no solid")?;
    Ok((fresh, solid))
}

fn volume(t: &Topology, s: SolidId) -> f64 {
    solid_volume(t, s, DEFLECTION).unwrap_or(f64::NAN)
}

fn twin_volume(part: Part, data: &Path, p: f64) -> Result<f64, String> {
    let mut t = Topology::new();
    let s = part.build(&mut t, data, p).map_err(|e| e.to_string())?;
    let v = volume(&t, s);
    if v.is_finite() {
        Ok(v)
    } else {
        Err("twin volume is not finite".to_owned())
    }
}

/// Judge one attempted step against its twin's volume.
fn judge(key: String, got: R<SolidId>, t: &Topology, twin: &Result<f64, String>, ms: f64) -> Row {
    match got {
        Err(error) => Row::new(key, Status::Refused, ms).reason(Some(error.to_string())),
        Ok(solid) => {
            let (status, reason) = judge_built(t, solid);
            if status != Status::Built {
                return Row::new(key, status, ms).reason(reason);
            }
            let v = volume(t, solid);
            match twin {
                Ok(expected) => {
                    let rel = (v - expected).abs() / expected.abs();
                    let detail = format!("volume {v:.6}, twin {expected:.6}, rel {rel:.1e}");
                    let status = if rel < VOLUME_TOLERANCE {
                        Status::Pass
                    } else {
                        Status::Wrong
                    };
                    Row::new(key, status, ms).detail(detail)
                }
                // Without a twin the volume goes unchecked: no success.
                Err(error) => Row::new(key, Status::Inconclusive, ms)
                    .reason(Some(format!("no twin: {error}")))
                    .detail(format!("volume {v:.6}")),
            }
        }
    }
}

/// Every row of one case.
#[must_use]
pub fn run_case(case: &Case, data: &Path) -> Vec<Row> {
    let prefix = format!("feature/{}", case.slug);
    let started = Instant::now();
    let mut native = Topology::new();
    let built = case.part.build(&mut native, data, case.p);
    let imported = built
        .map_err(|e| format!("build: {e}"))
        .and_then(|s| reimport(&native, s))
        .and_then(|(t, s)| {
            let mut faces = faces_in(&t, s, case.region).map_err(|e| e.to_string())?;
            if let Some(keep) = case.keep {
                let kept = faces_in(&t, s, keep).map_err(|e| e.to_string())?;
                faces.retain(|f| !kept.contains(f));
            }
            if faces.is_empty() {
                Err("no feature face in the region after the round trip".to_owned())
            } else {
                Ok((t, s, faces))
            }
        });
    let (imported, solid, faces) = match imported {
        Ok(found) => found,
        Err(reason) => {
            return vec![
                Row::new(format!("{prefix}/import"), Status::Refused, 0.0).reason(Some(reason)),
            ];
        }
    };
    let kinds: Vec<&str> = faces
        .iter()
        .filter_map(|&f| imported.face(f).ok().map(|face| face.surface().type_tag()))
        .collect();
    let mut rows = vec![
        Row::new(
            format!("{prefix}/import"),
            Status::Built,
            started.elapsed().as_secs_f64() * 1000.0,
        )
        .detail(format!("feature faces {kinds:?}")),
    ];
    let base = twin_volume(case.base, data, case.base_p.unwrap_or(case.p));
    let deletes: [(&str, DeleteRoute); 4] = [
        ("defeature", |t, s, f| {
            remus_operations::defeature::defeature(t, s, f).map(|s| (s, String::new()))
        }),
        ("remove_blends", |t, s, f| {
            remus_operations::remove_blends::remove_blends(t, s, f)
                .map(|r| (r.solid, String::new()))
        }),
        ("blend_cluster", |t, s, f| {
            let cluster = recognize_blend_cluster(t, s, f[0])?;
            remove_blend_cluster(t, s, &cluster).map(|r| (r.solid, String::new()))
        }),
        ("delete_faces", |t, s, f| {
            remus_operations::delete_faces::delete_faces(t, s, f).map(|r| {
                let detail = format!(
                    "by {}{}",
                    r.route.as_str(),
                    crate::witness_detail(&r.witness)
                );
                (r.solid, detail)
            })
        }),
    ];
    for (route, delete) in deletes {
        let mut t = imported.clone();
        let started = Instant::now();
        let got = delete(&mut t, solid, &faces);
        let ms = started.elapsed().as_secs_f64() * 1000.0;
        let note = got
            .as_ref()
            .map(|(_, note)| note.clone())
            .unwrap_or_default();
        let row = judge(
            format!("{prefix}/delete/{route}"),
            got.map(|(solid, _)| solid),
            &t,
            &base,
            ms,
        );
        rows.push(if note.is_empty() {
            row
        } else {
            row.detail_suffix(&note)
        });
    }
    if matches!(case.edit, Edit::None) {
        return rows;
    }
    let twin = twin_volume(case.part, data, case.p_new);
    let mut t = imported;
    let started = Instant::now();
    let got = edit(&mut t, solid, &faces, case);
    let ms = started.elapsed().as_secs_f64() * 1000.0;
    rows.push(
        judge(format!("{prefix}/edit"), got, &t, &twin, ms)
            .detail_prefix(&format!("{} -> {}", case.p, case.p_new)),
    );
    rows
}

type DeleteRoute = fn(&mut Topology, SolidId, &[FaceId]) -> R<(SolidId, String)>;

fn edit(t: &mut Topology, solid: SolidId, faces: &[FaceId], case: &Case) -> R<SolidId> {
    match case.edit {
        Edit::None => Err(OperationsError::InvalidInput {
            reason: "no edit".to_owned(),
        }),
        Edit::Radius(r) => {
            let face = faces.iter().copied().find(|&f| {
                t.face(f).is_ok_and(|face| {
                    matches!(face.surface(), FaceSurface::Cylinder(c) if (c.radius() - case.p).abs() < 1e-6)
                })
            });
            let face = face.ok_or_else(|| OperationsError::InvalidInput {
                reason: format!("no cylinder of radius {} among the feature faces", case.p),
            })?;
            remus_operations::push_pull::resize_cylindrical_face(t, solid, face, r)
        }
        Edit::Blend => {
            remus_operations::resize_blend::resize_blend(t, solid, faces[0], case.p, case.p_new)
                .map(|r| r.solid)
        }
        Edit::Move(region, d) => {
            let moved = faces_in(t, solid, region)?;
            remus_operations::push_pull::move_faces(t, solid, &moved, d)
        }
    }
}

impl Row {
    fn detail_suffix(mut self, suffix: &str) -> Self {
        self.detail = Some(match self.detail.take() {
            Some(detail) => format!("{detail}, {suffix}"),
            None => suffix.to_owned(),
        });
        self
    }

    fn detail_prefix(mut self, prefix: &str) -> Self {
        self.detail = Some(match self.detail.take() {
            Some(detail) => format!("{prefix}: {detail}"),
            None => prefix.to_owned(),
        });
        self
    }
}

/// The fixture directory: `crates/io/tests/data` under the workspace.
#[must_use]
pub fn default_data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../crates/io/tests/data")
}
