//! Errors.

/// Why a surface could not be filled. No mesh is returned with any of these.
///
/// Triangles are named by their index in the input and vertices by their
/// index in the input positions.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum TetraError {
    /// The surface has no triangles.
    #[error("the surface has no triangles")]
    EmptySurface,
    /// `tags` and `triangles` have different lengths.
    #[error("{triangles} triangles but {tags} tags")]
    TagCount {
        /// Number of triangles.
        triangles: usize,
        /// Number of tags.
        tags: usize,
    },
    /// An option is out of its range.
    #[error("option `{name}` is out of range")]
    InvalidOption {
        /// Field of the options.
        name: &'static str,
    },
    /// A coordinate is not a finite number.
    #[error("position {vertex} is not finite")]
    NonFinitePosition {
        /// The position.
        vertex: u32,
    },
    /// A triangle names a position that does not exist.
    #[error("triangle {triangle} uses position {vertex}, which does not exist")]
    IndexOutOfRange {
        /// The triangle.
        triangle: u32,
        /// The missing position.
        vertex: u32,
    },
    /// A position belongs to no triangle.
    #[error("position {vertex} belongs to no triangle")]
    UnusedPosition {
        /// The position.
        vertex: u32,
    },
    /// Two positions coincide.
    #[error("positions {first} and {second} coincide")]
    DuplicatePosition {
        /// Lower index.
        first: u32,
        /// Higher index.
        second: u32,
    },
    /// A triangle repeats a corner or has collinear corners.
    #[error("triangle {triangle} has no area")]
    DegenerateTriangle {
        /// The triangle.
        triangle: u32,
    },
    /// An edge of a triangle has no neighbour: the surface is not closed.
    #[error("edge {edge:?} of triangle {triangle} has no neighbour")]
    OpenEdge {
        /// The triangle.
        triangle: u32,
        /// Its edge, in the triangle's direction.
        edge: [u32; 2],
    },
    /// Two triangles run along an edge in the same direction: the surface is
    /// not manifold there or not consistently oriented.
    #[error("edge {edge:?} of triangle {triangle} is used twice in one direction")]
    NonManifoldEdge {
        /// The later triangle.
        triangle: u32,
        /// Its edge, in the triangle's direction.
        edge: [u32; 2],
    },
    /// A shell faces the wrong way: material would be on both sides of the
    /// triangle, or on neither.
    #[error("triangle {triangle} faces the wrong way")]
    WrongOrientation {
        /// A triangle of the shell.
        triangle: u32,
    },
    /// Two parts of the surface cross or touch.
    #[error("triangles {first} and {second} intersect")]
    SelfIntersection {
        /// One triangle.
        first: u32,
        /// The other.
        second: u32,
    },
    /// A vertex lies on an edge or a triangle it is not a corner of.
    #[error("vertex {vertex} touches triangle {triangle}")]
    VertexOnTriangle {
        /// The vertex.
        vertex: u32,
        /// The triangle.
        triangle: u32,
    },
    /// An edge of a triangle could not be made an edge of the mesh.
    #[error("edge {edge:?} of triangle {triangle} could not be recovered")]
    EdgeNotRecovered {
        /// The triangle.
        triangle: u32,
        /// Its edge.
        edge: [u32; 2],
    },
    /// A triangle could not be made a face of the mesh.
    #[error("triangle {triangle} could not be recovered")]
    TriangleNotRecovered {
        /// The triangle.
        triangle: u32,
    },
    /// A helper point on a triangle could not be moved off it.
    #[error("a helper point could not be moved off triangle {triangle}")]
    HelperPointStuck {
        /// The triangle.
        triangle: u32,
    },
    /// The work limits of the options were reached.
    #[error("more than {limit} {what} needed")]
    WorkLimit {
        /// What ran out.
        what: &'static str,
        /// The limit.
        limit: usize,
    },
    /// The finished mesh failed its own check. This is a defect of the
    /// mesher, never of the input.
    #[error("the finished mesh failed the check: {check}")]
    Verification {
        /// The check.
        check: &'static str,
    },
}
