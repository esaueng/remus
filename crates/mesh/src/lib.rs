//! # remus-mesh
//!
//! Finite-element meshes from exact Remus solids: a sized triangle mesh of the
//! boundary with every node on the exact faces and edges, filled with
//! tetrahedra of four or ten nodes. A prototype for single solids.
//!
//! [`mesh_solid`] either returns a mesh that passed every check or a
//! [`MeshError`]; it never returns a doubtful mesh. The result depends only
//! on the input.
//!
//! ## Stages
//!
//! 1. `seed`: Remus's own watertight triangulation, tagged by face, with every
//!    run of triangle edges between two faces tied to its exact edge.
//! 2. `demand` and `size`: how small the elements must be, from the curvature
//!    of edges and faces, thin walls, narrow strips and short edges, spread
//!    out as a field with limited growth.
//! 3. `remesh` and `work`: local operations turn the triangulation into one of
//!    the wanted size. Edges of the solid are divided first; then face edges
//!    are split, merged, swapped and smoothed, with every new position
//!    projected onto the exact surface (`carrier`).
//! 4. `surface`: checks. Closed, manifold, no crossing triangles (`crossing`),
//!    oriented like the exact faces, on the surface, right volume.
//! 5. `volume`: `remus-tetra` fills the surface without touching it; the
//!    result is checked again here.
//! 6. `quadratic`: middle nodes on the exact surface, with a proof for every
//!    element that it does not fold.
//! 7. `attempt`: the stages again with larger elements where the mesh has more
//!    nodes than the caller allows, or with smaller ones around elements that
//!    would fold. The result says what was changed.
//!
//! A solid of several separate lumps is refused unless
//! [`MeshOptions::separate_lumps`] is set: a support on one of them does not
//! hold the others.
//!
//! Working on the triangulation instead of in the parameter plane of each face
//! means that seams, poles, periodic faces and trimming curves need no special
//! treatment: the kernel has already solved them, and neighbouring faces share
//! their nodes from the start.
//!
//! ## Measured
//!
//! On the 72 test parts of one lump that mesh at sizes 5 and 12, with the
//! default options: the volume of the ten-node mesh is at most 0.4 percent off
//! (a small cone on a hemisphere at size 12; a coarse torus 0.31 percent
//! before the defaults changed), and the check refuses more than 1 percent.
//!
//! Compared with meshes of the same requested size that `OpenFEA` makes with
//! Gmsh in production, 27 parts at both sizes: the median is 1.24 times as
//! many elements, and the worst element is better (SICN) in 50 of 54. The
//! exceptions are a slot 0.01 wide, whose narrow faces the other meshes leave
//! out, a thin shell, and a part they reduce to eleven elements. An earlier
//! comparison, better in all 28 cases, was with other settings of Gmsh than
//! the ones in production.
//!
//! The methods come from the papers named in each module. No code of another
//! mesher was used.
//!
//! ```
//! use remus_mesh::{MeshOptions, mesh_solid};
//! use remus_operations::primitives::make_cylinder;
//! use remus_topology::Topology;
//!
//! let mut topo = Topology::new();
//! let solid = make_cylinder(&mut topo, 5.0, 20.0)?;
//! let mesh = mesh_solid(&topo, solid, &MeshOptions::new(4.0))?;
//! let quadratic = mesh.to_quadratic()?;
//! assert_eq!(quadratic.tets.len(), mesh.tets.len());
//! assert_eq!(quadratic.tags.len(), mesh.surface.triangles.len());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub mod attempt;
pub mod carrier;
pub mod crossing;
pub mod demand;
pub mod error;
pub mod options;
pub mod quadratic;
pub mod remesh;
pub mod seed;
pub mod size;
pub mod surface;
pub mod tree;
pub mod volume;
pub mod work;

pub use attempt::{Coarsening, mesh_quadratic, mesh_solid};
pub use error::*;
pub use options::MeshOptions;
pub use quadratic::{QuadraticMesh, QuadraticReport, Straightened};
pub use surface::{SurfaceMesh, SurfaceReport, mesh_surface};
pub use volume::{SolidMesh, sicn};
