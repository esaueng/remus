//! # remus-io
//!
//! Data exchange for remus: STEP, IGES, 3MF, STL, OBJ, PLY, and glTF import/export.
//!
//! This is layer L3, depending on `remus-math`, `remus-topology`,
//! and `remus-operations`.
//!
//! The format translators sit behind the default `formats` feature. Without
//! it the crate is only the exact arena document codec ([`arena_io`]) and
//! the persistent-reference codec ([`naming_io`]), the two pieces the browser
//! kernel module needs to exchange bodies with the separate translator
//! module.

pub mod arena_io;
#[cfg(feature = "formats")]
pub mod brep;
#[cfg(feature = "formats")]
pub mod gltf;
#[cfg(feature = "formats")]
pub mod iges;
mod json;
pub mod limits;
pub mod naming_io;
#[cfg(feature = "formats")]
pub mod obj;
#[cfg(feature = "formats")]
pub mod ply;
#[cfg(feature = "formats")]
mod polygon_faces;
pub mod snapshot;
#[cfg(feature = "formats")]
pub mod step;
#[cfg(feature = "formats")]
pub mod stl;
#[cfg(feature = "formats")]
pub mod threemf;

pub use limits::{ImportLimits, validate_indexed_mesh_sizes};

/// Drop triangles whose exact cross-product area is zero or non-finite from a
/// tessellated mesh, keeping every finite nonzero-area triangle.
///
/// The STL and 3MF writers apply this before serialization: a boolean or
/// import can leave a face whose tessellation contains collapsed facets
/// (coincident or exactly collinear vertices), and a file whose records
/// carry zero area reads back as an open mesh. The filter never welds or
/// moves vertices and never touches a triangle with any nonzero area, no
/// matter how small (a `1e-15`-height sliver survives).
#[cfg(feature = "formats")]
pub fn retain_nondegenerate_triangles(mesh: &mut remus_operations::tessellate::TriangleMesh) {
    let indices = std::mem::take(&mut mesh.indices);
    mesh.indices.reserve(indices.len());
    for triangle in indices.chunks_exact(3) {
        let a = mesh.positions[triangle[0] as usize];
        let b = mesh.positions[triangle[1] as usize];
        let c = mesh.positions[triangle[2] as usize];
        if triangle_has_area(a, b, c) {
            mesh.indices.extend_from_slice(triangle);
        }
    }
}

/// Test the three signed projected areas without squaring them. The
/// orientation predicate resolves cancellation that can leave a nonzero
/// rounding residue even for exactly collinear vertices. A projected area
/// that overflows to an infinity is still nonzero; only a NaN (an overflowed
/// difference cancelled against another) is undecided, and is decided again
/// on the vertices scaled by an exact power of two.
#[cfg(feature = "formats")]
pub(crate) fn triangle_has_area(
    a: remus_math::vec::Point3,
    b: remus_math::vec::Point3,
    c: remus_math::vec::Point3,
) -> bool {
    use remus_math::predicates::orient2d;
    use remus_math::vec::{Point2, Point3};

    if ![a, b, c]
        .iter()
        .all(|point| point.0.iter().all(|v| v.is_finite()))
    {
        return false;
    }
    let has_area = |scale: f64| {
        let projected_areas = [(1, 2), (2, 0), (0, 1)].map(|(u, v)| {
            let project = |point: Point3| Point2::new(point.0[u] * scale, point.0[v] * scale);
            orient2d(project(a), project(b), project(c))
        });
        if projected_areas.iter().any(|area| area.is_nan()) {
            None
        } else {
            Some(projected_areas.iter().any(|&area| area != 0.0))
        }
    };
    // 2^-600 brings every finite coordinate under 2^424, so no difference
    // or product in the predicate can overflow on the retry.
    has_area(1.0)
        .or_else(|| has_area(2.0_f64.powi(-600)))
        .unwrap_or(false)
}

/// Errors from data exchange operations.
#[derive(Debug, thiserror::Error)]
pub enum IoError {
    /// A configured import resource limit was exceeded.
    #[error("import limit exceeded for {resource}: {actual} > {limit}")]
    LimitExceeded {
        /// The bounded resource (for example, `input bytes` or `mesh entities`).
        resource: &'static str,
        /// Configured maximum value.
        limit: usize,
        /// Observed or declared value.
        actual: usize,
    },

    /// The input file format is invalid or malformed.
    #[error("parse error: {reason}")]
    ParseError {
        /// Description of the parse failure.
        reason: String,
    },

    /// A requested STEP validation-property check found a malformed contract.
    #[error("invalid STEP validation properties ({code}): {reason}")]
    InvalidValidationProperties {
        /// Stable diagnostic code for the refusal.
        code: &'static str,
        /// Human-readable context; not a stable wire contract.
        reason: String,
    },

    /// An unsupported STEP entity was encountered.
    #[error("unsupported STEP entity: {entity}")]
    UnsupportedEntity {
        /// The entity type name.
        entity: String,
    },

    /// The topology is incomplete or inconsistent for export.
    #[error("invalid topology for export: {reason}")]
    InvalidTopology {
        /// Description of the topology issue.
        reason: String,
    },

    /// A topology lookup failed.
    #[error(transparent)]
    Topology(#[from] remus_topology::TopologyError),

    /// An I/O error occurred.
    #[error(transparent)]
    Io(#[from] std::io::Error),

    /// An error from a modeling operation (e.g. tessellation).
    #[error(transparent)]
    Operations(#[from] remus_operations::OperationsError),

    /// An error writing the ZIP archive.
    #[cfg(feature = "formats")]
    #[error(transparent)]
    Zip(#[from] zip::result::ZipError),
}

#[cfg(all(test, feature = "formats"))]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use remus_math::vec::Point3;
    use remus_operations::tessellate::TriangleMesh;

    use super::retain_nondegenerate_triangles;

    #[test]
    fn export_mesh_filter_keeps_finite_cross_products_with_extreme_magnitudes() {
        let mut mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0e200, 0.0),
                Point3::new(0.0, 1.0e-200, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![0, 1, 2, 0, 1, 3],
        };
        // The two cross products are exactly (0, 0, height).
        retain_nondegenerate_triangles(&mut mesh);
        assert_eq!(mesh.indices, vec![0, 1, 2, 0, 1, 3]);
    }

    #[test]
    fn export_mesh_filter_keeps_triangles_whose_differences_overflow() {
        // Measured from `c`, the x difference overflows; the triangle's
        // area (height 1e-10 over a 2e308 base) is nonzero in every vertex
        // order.
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0e308, 0.0, 0.0);
        let c = Point3::new(-1.0e308, 1.0e-10, 0.0);
        for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b], [b, a, c]] {
            assert!(super::triangle_has_area(p, q, r));
        }
        // Exactly collinear vertices spanning more than `f64::MAX` stay
        // degenerate: the overflowed differences cancel into NaN first.
        let p = Point3::new(-1.0e308, -1.0e308, 0.0);
        let q = Point3::new(0.0, 0.0, 0.0);
        let r = Point3::new(1.0e308, 1.0e308, 0.0);
        for [p, q, r] in [[p, q, r], [q, r, p], [r, p, q]] {
            assert!(!super::triangle_has_area(p, q, r));
        }
    }

    #[test]
    fn binary_stl_writes_a_facet_that_narrowing_flattens() {
        use crate::stl::writer::{StlFormat, write_mesh_stl};

        // Collinear in `f32` (2.0000001 rounds to 2), not in `f64`.
        let mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 2.000_000_1, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![0, 1, 2],
        };
        let bytes = write_mesh_stl(&mesh, StlFormat::Binary).unwrap();
        assert_eq!(u32::from_le_bytes(bytes[80..84].try_into().unwrap()), 1);
    }

    #[test]
    fn export_mesh_filter_refuses_an_oblique_collinear_triangle() {
        let mut mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0e-100, 1.0e-100, 0.0),
                Point3::new(2.0e-100, 2.0e-100, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![0, 1, 2],
        };
        retain_nondegenerate_triangles(&mut mesh);
        assert!(mesh.indices.is_empty());
    }

    #[test]
    fn mesh_exports_keep_extreme_facets_when_the_destination_can_represent_them() {
        use crate::stl::writer::{StlFormat, write_mesh_stl};

        for height in [1.0e200, 1.0e-200, 1.125 * 2.0_f64.powi(-537)] {
            let mesh = TriangleMesh {
                positions: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                    Point3::new(0.0, 0.0, height),
                ],
                normals: Vec::new(),
                indices: vec![0, 1, 2],
            };

            let ascii = write_mesh_stl(&mesh, StlFormat::Ascii).unwrap();
            let ascii = std::str::from_utf8(&ascii).unwrap();
            assert_eq!(ascii.matches("facet normal 1 0 0").count(), 1);
            // Binary STL narrows to `f32`: a height past its range is
            // refused, and one below it is still written, as it always was.
            let binary = write_mesh_stl(&mesh, StlFormat::Binary);
            if height > f64::from(f32::MAX) {
                let error = binary.unwrap_err();
                assert!(error.to_string().contains("32-bit STL coordinates"));
            } else {
                let bytes = binary.unwrap();
                assert_eq!(u32::from_le_bytes(bytes[80..84].try_into().unwrap()), 1);
            }

            let bytes =
                crate::threemf::writer::write_mesh_threemf(std::slice::from_ref(&mesh)).unwrap();
            let mut archive = zip::ZipArchive::new(std::io::Cursor::new(bytes)).unwrap();
            let mut model = archive.by_name("3D/3dmodel.model").unwrap();
            let mut xml = String::new();
            std::io::Read::read_to_string(&mut model, &mut xml).unwrap();
            assert!(xml.contains(r#"<triangle v1="0" v2="1" v3="2"/>"#));
            let z: Vec<_> = xml
                .split(" z=\"")
                .skip(1)
                .map(|rest| rest.split('"').next().unwrap().parse::<f64>().unwrap())
                .collect();
            assert_eq!(z, vec![0.0, 0.0, height]);
        }
    }

    #[test]
    fn export_mesh_filter_removes_only_exact_zero_area_triangles() {
        let mut mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 1.0e-15, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![0, 1, 2, 0, 0, 2, 0, 1, 4, 0, 1, 3],
        };

        retain_nondegenerate_triangles(&mut mesh);

        assert_eq!(mesh.indices, vec![0, 1, 2, 0, 1, 3]);
    }
}
