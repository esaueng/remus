//! Sizing options.

use crate::MeshError;

/// How fine the mesh should be.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshOptions {
    /// Largest edge length, in model units.
    pub max_size: f64,
    /// Smallest edge length that curvature or thin walls may ask for. Edges of
    /// the solid shorter than this still get the smaller elements they need,
    /// and so does a bend that would otherwise turn by more than 0.8 radians
    /// across one element.
    pub min_size: f64,
    /// Elements around a full circle of the local radius of curvature.
    pub elements_per_circle: f64,
    /// How much the size may change per unit of distance: neighbouring
    /// elements differ by about this part of their size.
    pub growth: f64,
    /// Largest edge length across a thin wall, as a multiple of the wall
    /// thickness. Zero or less turns wall detection off.
    pub thickness_factor: f64,
    /// Largest edge length on a narrow strip of a face, as a multiple of the
    /// strip width. Zero or less turns strip detection off.
    pub strip_factor: f64,
    /// Most nodes the mesh may have, counted with ten-node elements. When the
    /// sizes above need more, all of them are made larger until the mesh fits,
    /// and [`crate::SolidMesh::coarsened`] says by how much.
    pub max_nodes: Option<usize>,
    /// Mesh a solid that is really several separate lumps of material. Off,
    /// such a solid is refused: a support on one lump does not hold the
    /// others.
    pub separate_lumps: bool,
    /// Refuse rather than exceed this many triangles.
    pub max_triangles: usize,
}

impl MeshOptions {
    /// The defaults for elements of at most `max_size`.
    #[must_use]
    pub fn new(max_size: f64) -> Self {
        Self {
            max_size,
            min_size: max_size / 5.0,
            elements_per_circle: 12.0,
            growth: 0.7,
            thickness_factor: 3.0,
            strip_factor: 3.0,
            max_nodes: None,
            separate_lumps: false,
            max_triangles: 400_000,
        }
    }

    /// The same wishes with every element `factor` times as large, on curved
    /// faces, walls and strips too.
    #[must_use]
    pub fn coarser(&self, factor: f64) -> Self {
        Self {
            max_size: self.max_size * factor,
            min_size: self.min_size * factor,
            elements_per_circle: (self.elements_per_circle / factor).max(3.0),
            thickness_factor: self.thickness_factor * factor,
            strip_factor: self.strip_factor * factor,
            ..*self
        }
    }

    /// Check every field.
    ///
    /// # Errors
    /// Returns [`MeshError::InvalidOption`] naming the first unusable field.
    pub fn validate(&self) -> Result<(), MeshError> {
        let bad = |name, value, reason| {
            Err(MeshError::InvalidOption {
                name,
                value,
                reason,
            })
        };
        if !(self.max_size.is_finite() && self.max_size > 0.0) {
            return bad("max_size", self.max_size, "must be finite and positive");
        }
        if !(self.min_size > 0.0 && self.min_size <= self.max_size) {
            return bad("min_size", self.min_size, "must be in (0, max_size]");
        }
        if !(self.elements_per_circle.is_finite() && self.elements_per_circle >= 3.0) {
            return bad(
                "elements_per_circle",
                self.elements_per_circle,
                "must be at least 3",
            );
        }
        if !(self.growth > 0.0 && self.growth <= 2.0) {
            return bad("growth", self.growth, "must be in (0, 2]");
        }
        if !self.thickness_factor.is_finite() {
            return bad("thickness_factor", self.thickness_factor, "must be finite");
        }
        if !self.strip_factor.is_finite() {
            return bad("strip_factor", self.strip_factor, "must be finite");
        }
        if self.max_nodes == Some(0) {
            return bad("max_nodes", 0.0, "must be positive");
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;

    type Break = fn(&mut MeshOptions);

    #[test]
    fn defaults_are_valid_and_each_bad_field_is_named() {
        MeshOptions::new(5.0).validate().unwrap();
        let cases: [(&str, Break); 7] = [
            ("max_size", |o| o.max_size = 0.0),
            ("min_size", |o| o.min_size = 6.0),
            ("elements_per_circle", |o| o.elements_per_circle = 2.0),
            ("growth", |o| o.growth = 0.0),
            ("thickness_factor", |o| o.thickness_factor = f64::NAN),
            ("strip_factor", |o| o.strip_factor = f64::INFINITY),
            ("max_nodes", |o| o.max_nodes = Some(0)),
        ];
        for (expected, apply) in cases {
            let mut options = MeshOptions::new(5.0);
            apply(&mut options);
            match options.validate() {
                Err(MeshError::InvalidOption { name, .. }) => assert_eq!(name, expected),
                other => panic!("{expected}: {other:?}"),
            }
        }
    }
}
