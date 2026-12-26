//! # remus-tetra
//!
//! Fills a closed triangle surface with well-shaped tetrahedra.
//!
//! The surface comes back exactly: the same corners, triangles and tags, with
//! new points only strictly inside. [`tetrahedralize`] either returns a mesh
//! that passed every check of the crate or a [`TetraError`]; it never returns
//! a partial or a wrong mesh. The result depends only on the input.
//!
//! The stages, each in its own module with the papers it follows:
//!
//! 1. a Delaunay mesh of the surface points (`insert`);
//! 2. recovery of missing surface edges (`recover`) and triangles (`facet`)
//!    by flips, also with new points beside the surface (`turn`), and by
//!    helper points on the surface as the last resort; removal of the outside
//!    (`carve`); moving the helper points into the material (`suppress`);
//! 3. inside points at the wanted spacing, from the surface inwards
//!    (`refine`);
//! 4. flips, smoothing and removal of points for quality (`improve`,
//!    `climb`);
//! 5. verification of the finished arrays (`verify`).
//!
//! ```
//! use remus_math::vec::Point3;
//! use remus_tetra::{TetraOptions, TriangleSurface, tetrahedralize};
//!
//! let surface = TriangleSurface {
//!     positions: vec![
//!         Point3::new(0.0, 0.0, 0.0),
//!         Point3::new(1.0, 0.0, 0.0),
//!         Point3::new(0.0, 1.0, 0.0),
//!         Point3::new(0.0, 0.0, 1.0),
//!     ],
//!     triangles: vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
//!     tags: vec![7, 8, 9, 10],
//! };
//! let mesh = tetrahedralize(&surface, &TetraOptions::default())?;
//! assert_eq!(mesh.positions[..4], surface.positions[..]);
//! assert_eq!(mesh.boundary.triangles, surface.triangles);
//! assert_eq!(mesh.boundary.tags, surface.tags);
//! # Ok::<(), remus_tetra::TetraError>(())
//! ```

mod carve;
mod climb;
mod error;
mod exact;
mod facet;
mod flip;
mod geom;
mod improve;
mod insert;
mod mesh;
mod quality;
mod recover;
mod refine;
#[cfg(test)]
mod stage_tests;
mod suppress;
mod surface;
mod turn;
mod verify;

use remus_math::vec::Point3;

pub use error::TetraError;
pub use quality::QualitySummary;
pub use surface::TriangleSurface;

/// How to fill a surface.
#[derive(Debug, Clone, PartialEq)]
pub struct TetraOptions {
    /// Edge length to reach away from the surface. `None`: the mean size of
    /// the surface triangles.
    pub target_size: Option<f64>,
    /// Growth of the edge length per unit of distance, above 0 and at most 1.
    pub grading: f64,
    /// Most tets the result may have.
    pub max_tets: usize,
    /// Most helper points boundary recovery may add.
    pub max_recovery_points: usize,
}

impl Default for TetraOptions {
    fn default() -> Self {
        Self {
            target_size: None,
            grading: 0.3,
            max_tets: 5_000_000,
            max_recovery_points: 100_000,
        }
    }
}

/// The outer faces of a mesh: the input triangles with their tags.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Boundary {
    /// Corner indices, counter-clockwise seen from outside.
    pub triangles: Vec<[u32; 3]>,
    /// Tag of each triangle.
    pub tags: Vec<u32>,
}

/// What happened on the way to a mesh.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TetraReport {
    /// Surface edges the first Delaunay mesh missed.
    pub missing_edges: usize,
    /// Surface triangles missing once the edges were recovered.
    pub missing_triangles: usize,
    /// Helper points of boundary recovery, all inside in the result.
    pub recovery_points: usize,
    /// Attempts at boundary recovery, each with another insertion order.
    pub attempts: usize,
    /// Points added inside.
    pub inside_points: usize,
    /// SICN of the tets.
    pub quality: QualitySummary,
    /// Volume enclosed by the surface.
    pub surface_volume: f64,
    /// Sum of the tet volumes.
    pub volume: f64,
}

/// A verified tetrahedral mesh.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TetMesh {
    /// The input positions, unchanged, then the points added inside.
    pub positions: Vec<Point3>,
    /// Corner indices with positive volume `(b - a) x (c - a) . (d - a)`.
    pub tets: Vec<[u32; 4]>,
    /// The input triangles and tags.
    pub boundary: Boundary,
    /// Counts and quality.
    pub report: TetraReport,
}

/// Fill `surface` with tetrahedra.
///
/// # Errors
///
/// A [`TetraError`] that names the triangle, edge or option at fault. See the
/// [crate docs](self) for what holds when a mesh comes back.
pub fn tetrahedralize(
    surface: &TriangleSurface,
    options: &TetraOptions,
) -> Result<TetMesh, TetraError> {
    let facts = surface.examine()?;
    if options
        .target_size
        .is_some_and(|h| h.is_nan() || h <= 0.0 || h.is_infinite())
    {
        return Err(TetraError::InvalidOption {
            name: "target_size",
        });
    }
    if options.grading.is_nan() || options.grading <= 0.0 || options.grading > 1.0 {
        return Err(TetraError::InvalidOption { name: "grading" });
    }
    let mut report = TetraReport::default();
    let mut last = TetraError::EmptySurface;
    for attempt in 0..4 {
        report.attempts = attempt + 1;
        match bounded_mesh(surface, options, attempt as u64, &mut report) {
            Ok(mut mesh) => {
                fill(&mut mesh, surface, &facts, options)?;
                return finish(surface, &facts, &mesh, report);
            }
            Err(e) => {
                last = e;
                // Another insertion order leads to other flips and points.
                if !matches!(
                    last,
                    TetraError::EdgeNotRecovered { .. }
                        | TetraError::TriangleNotRecovered { .. }
                        | TetraError::HelperPointStuck { .. }
                ) {
                    break;
                }
            }
        }
    }
    Err(last)
}

/// A mesh of the surface points and the helper points, bounded by the input
/// triangles.
fn bounded_mesh(
    surface: &TriangleSurface,
    options: &TetraOptions,
    seed: u64,
    report: &mut TetraReport,
) -> Result<mesh::Mesh, TetraError> {
    let mut rng = geom::Rng::new(seed);
    let (mut m, outer) = insert::delaunay(&surface.positions, &mut rng).map_err(|v| {
        let p = surface.positions[v as usize];
        let twin = (0..surface.positions.len())
            .find(|&i| i != v as usize && surface.positions[i] == p)
            .unwrap_or(v as usize) as u32;
        TetraError::DuplicatePosition {
            first: v.min(twin),
            second: v.max(twin),
        }
    })?;
    let mut recovery = recover::Recovery::new(
        &mut m,
        &surface.triangles,
        seed,
        options.max_recovery_points,
    );
    let done = recovery.run().map_err(|e| confirm(e, surface));
    let (parts, helpers, stats) = (recovery.parts, recovery.helpers, recovery.stats);
    report.missing_edges = stats.missing_edges;
    report.missing_triangles = stats.missing_triangles;
    report.recovery_points = stats.helpers + stats.inside;
    done?;
    carve::carve(&mut m, &parts, outer)?;
    let given = surface.positions.len() as u32;
    if !helpers.is_empty() {
        improve::Improver::new(&m, given, &helpers).relax(&mut m);
    }
    suppress::lift_all(&mut m, &helpers, &mut |m, held| {
        improve::Improver::new(m, given, held).run(m, 2);
    })?;
    Ok(m)
}

/// Recovery reports contacts of the surface as it is with the helper points,
/// which are rounded. Unless the input itself has the contact, the triangle is
/// one that could not be recovered.
fn confirm(e: TetraError, surface: &TriangleSurface) -> TetraError {
    let (triangle, real) = match e {
        TetraError::SelfIntersection { first, second } => (
            first,
            first != second
                && exact::triangles_meet(
                    surface.corners(first as usize),
                    surface.corners(second as usize),
                ),
        ),
        TetraError::VertexOnTriangle { vertex, triangle } => (
            triangle,
            surface
                .positions
                .get(vertex as usize)
                .is_some_and(|&p| exact::point_on_triangle(p, surface.corners(triangle as usize))),
        ),
        e => return e,
    };
    if real {
        e
    } else {
        TetraError::TriangleNotRecovered { triangle }
    }
}

/// Add inside points and improve the mesh.
fn fill(
    mesh: &mut mesh::Mesh,
    surface: &TriangleSurface,
    facts: &surface::SurfaceFacts,
    options: &TetraOptions,
) -> Result<(), TetraError> {
    let given = surface.positions.len() as u32;
    let target = options
        .target_size
        .unwrap_or_else(|| facts.size.iter().sum::<f64>() / facts.size.len().max(1) as f64);
    improve::Improver::new(mesh, given, &[]).flips(mesh, 0.5);
    let mut sizes = refine::Sizes::new(facts.size.clone(), target, options.grading);
    refine::refine(mesh, &mut sizes, surface, options.max_tets)?;
    improve::Improver::new(mesh, given, &[]).run(mesh, 6);
    Ok(())
}

/// Pack the mesh, verify it and add the figures.
fn finish(
    surface: &TriangleSurface,
    facts: &surface::SurfaceFacts,
    mesh: &mesh::Mesh,
    mut report: TetraReport,
) -> Result<TetMesh, TetraError> {
    let given = surface.positions.len();
    let mut number = vec![mesh::NONE; mesh.pos.len()];
    let mut positions = surface.positions.clone();
    for (v, n) in number.iter_mut().enumerate() {
        if v < given {
            *n = v as u32;
        } else if mesh.vertex_tet(v as u32) != mesh::NONE {
            *n = positions.len() as u32;
            positions.push(mesh.p(v as u32));
        }
    }
    let tets: Vec<[u32; 4]> = mesh
        .live_tets()
        .map(|t| mesh.tet(t).map(|v| number[v as usize]))
        .collect();
    report.volume = verify::verify(surface, facts, &positions, &tets)?;
    report.surface_volume = facts.volume;
    report.inside_points = positions.len() - given;
    report.quality = quality::summarize(
        mesh.live_tets()
            .map(|t| quality::tet_sicn(mesh, mesh.tet(t)))
            .collect(),
    );
    Ok(TetMesh {
        positions,
        tets,
        boundary: Boundary {
            triangles: surface.triangles.clone(),
            tags: surface.tags.clone(),
        },
        report,
    })
}
