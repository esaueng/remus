//! Sizing options.

use crate::MeshError;

/// How fine the mesh should be.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshOptions {
    /// Largest edge length, in model units.
    pub max_size: f64,
    /// Smallest edge length that curvature or thin walls may ask for. Edges of
    /// the solid shorter than this still get the smaller elements they need.
    pub min_size: f64,
    /// Elements around a full circle of the local radius of curvature.
    pub elements_per_circle: f64,
    /// How much the size may change per unit of distance. `0.3` lets
    /// neighbouring elements differ by about 30 percent.
    pub growth: f64,
    /// Largest edge length across a thin wall, as a multiple of the wall
    /// thickness. Zero or less turns wall detection off.
    pub thickness_factor: f64,
    /// Largest edge length on a narrow strip of a face, as a multiple of the
    /// strip width. Zero or less turns strip detection off.
    pub strip_factor: f64,
    /// Refuse rather than exceed this many triangles.
    pub max_triangles: usize,
}

impl MeshOptions {
    /// The defaults for elements of at most `max_size`.
    #[must_use]
    pub fn new(max_size: f64) -> Self {
        Self {
            max_size,
            min_size: max_size / 10.0,
            elements_per_circle: 12.0,
            growth: 0.3,
            thickness_factor: 1.5,
            strip_factor: 1.5,
            max_triangles: 400_000,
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
        let cases: [(&str, Break); 6] = [
            ("max_size", |o| o.max_size = 0.0),
            ("min_size", |o| o.min_size = 6.0),
            ("elements_per_circle", |o| o.elements_per_circle = 2.0),
            ("growth", |o| o.growth = 0.0),
            ("thickness_factor", |o| o.thickness_factor = f64::NAN),
            ("strip_factor", |o| o.strip_factor = f64::INFINITY),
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
