//! Typed refusals.

use remus_math::vec::Point3;

/// Why a mesh could not be made.
///
/// Every variant is a refusal: the mesher returns one of these instead of a
/// mesh it could not verify.
#[derive(Debug, thiserror::Error)]
pub enum MeshError {
    /// A sizing option is not usable.
    #[error("mesh option {name} is {value}: {reason}")]
    InvalidOption {
        /// Option name.
        name: &'static str,
        /// The rejected value.
        value: f64,
        /// What the option needs to be.
        reason: &'static str,
    },

    /// Remus could not triangulate the solid at all.
    #[error("the starting triangulation failed: {0}")]
    Tessellation(#[from] remus_operations::OperationsError),

    /// A topology handle could not be read.
    #[error(transparent)]
    Topology(#[from] remus_topology::TopologyError),

    /// The starting triangulation has free or overlapping edges, so the
    /// boundary of the solid is not known.
    #[error("the starting triangulation is not closed: {open_edges} unmatched edges")]
    OpenBoundary {
        /// Directed edges without exactly one opposite partner.
        open_edges: usize,
    },

    /// Two sheets of the boundary touch at a point or along an edge.
    #[error("the boundary touches itself at ({}, {}, {})", at.x(), at.y(), at.z())]
    NonManifold {
        /// One touching place.
        at: Point3,
    },

    /// The solid is several separate lumps of material. A load on one of them
    /// does not reach the others, so an analysis must hold each by itself.
    #[error(
        "the solid is {count} separate lumps of material that do not touch; \
         mesh them as solids of their own, or allow separate lumps"
    )]
    SeparateLumps {
        /// How many lumps.
        count: usize,
    },

    /// A mesh edge between two faces could not be matched to an exact edge.
    #[error(
        "no exact edge found between faces {} and {}: nearest is {distance:e} away",
        faces[0],
        faces[1]
    )]
    UnmatchedEdge {
        /// The two face indices.
        faces: [u32; 2],
        /// Distance to the closest candidate, infinite without candidates.
        distance: f64,
    },

    /// A point could not be placed on its exact surface.
    #[error("face {face}: a point could not be placed on the exact surface")]
    Projection {
        /// The face index.
        face: u32,
    },

    /// The size field asks for more triangles than the caller allows.
    #[error("the requested sizes need more than {limit} triangles")]
    TooManyTriangles {
        /// The limit that was hit.
        limit: usize,
    },

    /// The mesh stays above the caller's node limit however large the elements
    /// are made, because small features of the solid need small elements.
    #[error("the solid needs more than {limit} nodes at any usable element size")]
    TooManyNodes {
        /// The limit.
        limit: usize,
    },

    /// The surface mesh failed its own checks.
    #[error("the surface mesh is not usable: {0}")]
    BadSurface(SurfaceDefect),

    /// The inside could not be filled with tetrahedra.
    #[error("the inside could not be filled: {0}")]
    Fill(#[from] remus_tetra::TetraError),

    /// The solid mesh failed its own checks.
    #[error("the solid mesh is not usable: {0}")]
    BadVolume(VolumeDefect),
}

/// What is wrong with a solid mesh.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum VolumeDefect {
    /// A tetrahedron is flat or turned inside out.
    #[error("tetrahedron {tet} is flat or turned")]
    Orientation {
        /// The tetrahedron index.
        tet: u32,
    },
    /// The free faces of the tetrahedra are not the surface mesh.
    #[error("{count} faces of tetrahedra do not match the surface")]
    Boundary {
        /// How many faces differ.
        count: usize,
    },
    /// A surface node was moved.
    #[error("the surface nodes were moved")]
    MovedBoundary,
    /// Nodes that no tetrahedron uses, or two nodes in one place.
    #[error("{count} nodes are unused or duplicated")]
    StrayNodes {
        /// How many.
        count: usize,
    },
    /// The tetrahedra do not add up to the volume inside the surface.
    #[error("the tetrahedra fill {filled}, the surface encloses {enclosed}")]
    Volume {
        /// Sum of the tetrahedra.
        filled: f64,
        /// Volume inside the surface.
        enclosed: f64,
    },
    /// The curved elements miss the solid's volume, because too many of them
    /// had to stay straight.
    #[error("the curved elements fill {filled}, the exact solid {exact}")]
    Inexact {
        /// Sum of the elements.
        filled: f64,
        /// Exact volume.
        exact: f64,
    },
    /// The mesh is not in as many pieces as the solid has lumps.
    #[error("the mesh is in {count} pieces")]
    Pieces {
        /// How many.
        count: usize,
    },
}

/// What is wrong with a surface mesh.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
pub enum SurfaceDefect {
    /// An edge is not shared by exactly two opposite triangles.
    #[error("{count} edges are not shared by exactly two triangles")]
    OpenEdges {
        /// How many directed edges have no unique partner.
        count: usize,
    },
    /// The triangles around a node do not form one fan.
    #[error("node {node} joins separate triangle fans")]
    SplitNode {
        /// The node index.
        node: u32,
    },
    /// Triangles cross or overlap.
    #[error("{count} pairs of triangles cross, first {} and {}", first[0], first[1])]
    SelfIntersection {
        /// Number of crossing pairs.
        count: usize,
        /// The first pair, in index order.
        first: [u32; 2],
    },
    /// A triangle has no area or faces the wrong way.
    #[error("triangle {triangle} on face {face} is flat or faces inward")]
    Orientation {
        /// The triangle index.
        triangle: u32,
        /// Its face index.
        face: u32,
    },
    /// A node is away from the exact surface of a face it belongs to.
    #[error("node {node} is {distance:e} away from face {face}")]
    OffSurface {
        /// The node index.
        node: u32,
        /// The face index.
        face: u32,
        /// How far away it is.
        distance: f64,
    },
    /// The enclosed volume disagrees with the exact solid.
    #[error("the curved surface encloses {enclosed}, the exact solid {exact}")]
    Volume {
        /// Volume enclosed by the surface with curved edges.
        enclosed: f64,
        /// Exact volume.
        exact: f64,
    },
    /// A face of the solid has no triangles.
    #[error("face {face} has no triangles")]
    EmptyFace {
        /// The face index.
        face: u32,
    },
    /// Nodes that no triangle uses, or two nodes in one place.
    #[error("{count} nodes are unused or duplicated")]
    StrayNodes {
        /// How many.
        count: usize,
    },
}
