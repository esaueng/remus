// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Entity handle resolution and ID conversion helpers.
//!
//! The `resolve_*` methods convert raw `u32` handles from JavaScript
//! into typed arena IDs, returning [`WasmError::InvalidHandle`] on failure.
//! The `*_id_to_u32` functions do the reverse for returning handles to JS.

#![allow(clippy::missing_errors_doc)]

use crate::error::{StructuredWasmError, WasmError};
use crate::kernel::RemusKernel;

// ── resolve_* methods ─────────────────────────────────────────────

impl RemusKernel {
    /// Resolve a `u32` face handle to a typed `FaceId`.
    pub fn resolve_face(&self, handle: u32) -> Result<remus_topology::face::FaceId, WasmError> {
        let index = handle as usize;
        self.topo
            .face_id_from_index(index)
            .ok_or(WasmError::InvalidHandle {
                entity: "face",
                index,
            })
    }

    /// Resolve a `u32` vertex handle to a typed `VertexId`.
    pub fn resolve_vertex(
        &self,
        handle: u32,
    ) -> Result<remus_topology::vertex::VertexId, WasmError> {
        let index = handle as usize;
        self.topo
            .vertex_id_from_index(index)
            .ok_or(WasmError::InvalidHandle {
                entity: "vertex",
                index,
            })
    }

    /// Resolve a `u32` edge handle to a typed `EdgeId`.
    pub fn resolve_edge(&self, handle: u32) -> Result<remus_topology::edge::EdgeId, WasmError> {
        let index = handle as usize;
        self.topo
            .edge_id_from_index(index)
            .ok_or(WasmError::InvalidHandle {
                entity: "edge",
                index,
            })
    }

    /// Resolve a `u32` solid handle to a typed `SolidId`.
    pub fn resolve_solid(&self, handle: u32) -> Result<remus_topology::solid::SolidId, WasmError> {
        let index = handle as usize;
        self.topo
            .solid_id_from_index(index)
            .ok_or(WasmError::InvalidHandle {
                entity: "solid",
                index,
            })
    }

    /// Resolve a `u32` wire handle to a typed `WireId`.
    pub fn resolve_wire(&self, handle: u32) -> Result<remus_topology::wire::WireId, WasmError> {
        let index = handle as usize;
        self.topo
            .wire_id_from_index(index)
            .ok_or(WasmError::InvalidHandle {
                entity: "wire",
                index,
            })
    }

    /// Resolve a `u32` shell handle to a typed `ShellId`.
    pub fn resolve_shell(&self, handle: u32) -> Result<remus_topology::shell::ShellId, WasmError> {
        let index = handle as usize;
        self.topo
            .shell_id_from_index(index)
            .ok_or(WasmError::InvalidHandle {
                entity: "shell",
                index,
            })
    }

    /// Resolve a `u32` compound handle to a typed `CompoundId`.
    pub fn resolve_compound(
        &self,
        handle: u32,
    ) -> Result<remus_topology::compound::CompoundId, WasmError> {
        let index = handle as usize;
        self.topo
            .compound_id_from_index(index)
            .ok_or(WasmError::InvalidHandle {
                entity: "compound",
                index,
            })
    }
}

// ── Structured and plural resolution ──────────────────────────────

/// One out-of-line resolver per handle kind for the structured (batch and
/// detailed) bindings. Each returns exactly the error
/// `StructuredWasmError::from(resolve_*(handle).unwrap_err())` would, but
/// the hundreds of call sites no longer each carry a full-width
/// [`WasmError`] result and its conversion.
macro_rules! structured_resolvers {
    ($($one:ident => $resolve:ident -> $id:ty;)*) => {
        impl RemusKernel {
            $(
                #[inline(never)]
                pub(crate) fn $one(&self, handle: u32) -> Result<$id, StructuredWasmError> {
                    self.$resolve(handle).map_err(StructuredWasmError::from)
                }
            )*
        }
    };
}

structured_resolvers! {
    resolve_face_structured => resolve_face -> remus_topology::face::FaceId;
    resolve_vertex_structured => resolve_vertex -> remus_topology::vertex::VertexId;
    resolve_edge_structured => resolve_edge -> remus_topology::edge::EdgeId;
    resolve_solid_structured => resolve_solid -> remus_topology::solid::SolidId;
    resolve_wire_structured => resolve_wire -> remus_topology::wire::WireId;
    resolve_shell_structured => resolve_shell -> remus_topology::shell::ShellId;
    resolve_compound_structured => resolve_compound -> remus_topology::compound::CompoundId;
}

/// Resolve every handle of one kind in order, out of line: the first
/// invalid handle is the error, as with a `collect` of the single resolver.
macro_rules! plural_resolvers {
    ($($many:ident => $resolve:ident -> $id:ty, $error:ty;)*) => {
        impl RemusKernel {
            $(
                #[inline(never)]
                pub(crate) fn $many(&self, handles: &[u32]) -> Result<Vec<$id>, $error> {
                    let mut ids = Vec::with_capacity(handles.len());
                    for &handle in handles {
                        ids.push(self.$resolve(handle)?);
                    }
                    Ok(ids)
                }
            )*
        }
    };
}

plural_resolvers! {
    resolve_faces => resolve_face -> remus_topology::face::FaceId, WasmError;
    resolve_edges => resolve_edge -> remus_topology::edge::EdgeId, WasmError;
    resolve_solids => resolve_solid -> remus_topology::solid::SolidId, WasmError;
    resolve_wires => resolve_wire -> remus_topology::wire::WireId, WasmError;
    resolve_shells => resolve_shell -> remus_topology::shell::ShellId, WasmError;
    resolve_faces_structured => resolve_face_structured
        -> remus_topology::face::FaceId, StructuredWasmError;
    resolve_edges_structured => resolve_edge_structured
        -> remus_topology::edge::EdgeId, StructuredWasmError;
    resolve_solids_structured => resolve_solid_structured
        -> remus_topology::solid::SolidId, StructuredWasmError;
}

// ── ID-to-u32 converters ──────────────────────────────────────────

/// Convert a `FaceId` to a `u32` handle for JavaScript.
#[allow(clippy::cast_possible_truncation)]
pub const fn face_id_to_u32(id: remus_topology::face::FaceId) -> u32 {
    id.index() as u32
}

/// Convert a `SolidId` to a `u32` handle for JavaScript.
#[allow(clippy::cast_possible_truncation)]
pub const fn solid_id_to_u32(id: remus_topology::solid::SolidId) -> u32 {
    id.index() as u32
}

/// Convert a `VertexId` to a `u32` handle for JavaScript.
#[allow(clippy::cast_possible_truncation)]
pub const fn vertex_id_to_u32(id: remus_topology::vertex::VertexId) -> u32 {
    id.index() as u32
}

/// Convert an `EdgeId` to a `u32` handle for JavaScript.
#[allow(clippy::cast_possible_truncation)]
pub const fn edge_id_to_u32(id: remus_topology::edge::EdgeId) -> u32 {
    id.index() as u32
}

/// Convert a `WireId` to a `u32` handle for JavaScript.
#[allow(clippy::cast_possible_truncation)]
pub const fn wire_id_to_u32(id: remus_topology::wire::WireId) -> u32 {
    id.index() as u32
}

/// Convert a `ShellId` to a `u32` handle for JavaScript.
#[allow(clippy::cast_possible_truncation)]
pub const fn shell_id_to_u32(id: remus_topology::shell::ShellId) -> u32 {
    id.index() as u32
}

/// Convert a `CompoundId` to a `u32` handle for JavaScript.
#[allow(clippy::cast_possible_truncation)]
pub const fn compound_id_to_u32(id: remus_topology::compound::CompoundId) -> u32 {
    id.index() as u32
}
