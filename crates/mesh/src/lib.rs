//! Finite-element meshes from exact Remus B-Rep solids.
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
pub use error::*;
pub use options::MeshOptions;
pub use quadratic::{QuadraticMesh, QuadraticReport};
pub use surface::{SurfaceMesh, SurfaceReport, mesh_surface};
pub use volume::{SolidMesh, mesh_solid, sicn};
