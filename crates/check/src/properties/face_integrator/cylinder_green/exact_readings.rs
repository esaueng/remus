//! A cylinder face trimmed only by lines, circles and ellipses is read on its
//! boundary by a rule that does not depend on the requested Gauss order, so
//! a caller that reads the face at two orders (the volume guard's order
//! agreement) computes the same reading twice. Within an operation that asks
//! for it, keep the readings by their exact inputs. No topology handles enter
//! the key, and a face with any fitted trim is always read afresh (its
//! edges have [`super::with_fitted_edge_readings`]).
//!
//! Native only: the shipped browser kernel keeps its code size, and every
//! scope there simply runs its operation.

#[cfg(not(target_arch = "wasm32"))]
pub(super) use native::read;
#[cfg(not(target_arch = "wasm32"))]
pub(super) use native::with_exact_trim_readings;

/// Run `run`: the browser kernel keeps no boundary readings.
#[cfg(target_arch = "wasm32")]
pub(super) fn with_exact_trim_readings<T>(run: impl FnOnce() -> T) -> T {
    run()
}

#[cfg(target_arch = "wasm32")]
#[inline]
pub(super) fn read(
    _topo: &remus_topology::Topology,
    _face: &remus_topology::face::Face,
    _cylinder: &remus_math::surfaces::CylindricalSurface,
    _rule: &super::super::IntegrationRule<'_>,
    _sign: f64,
    _area_only: bool,
    compute: impl FnOnce() -> Result<Option<super::GreenReading>, crate::CheckError>,
) -> Result<Option<super::GreenReading>, crate::CheckError> {
    compute()
}

#[cfg(not(target_arch = "wasm32"))]
mod native {
    use std::cell::RefCell;
    use std::collections::VecDeque;

    use remus_math::surfaces::CylindricalSurface;
    use remus_topology::Topology;
    use remus_topology::edge::EdgeCurve;
    use remus_topology::face::Face;

    use super::super::super::{IntegrationRule, MomentRequest};
    use super::super::GreenReading;
    use crate::CheckError;

    const MAX_ENTRIES: usize = 8;
    // At most 256 KiB of boundary and frame data per active thread.
    const MAX_KEY_WORDS: usize = 4096;

    type Entries = VecDeque<(Vec<u64>, Option<GreenReading>)>;

    thread_local! {
        static ENTRIES: RefCell<Option<Entries>> = const { RefCell::new(None) };
    }

    struct Scope;

    impl Drop for Scope {
        fn drop(&mut self) {
            ENTRIES.with_borrow_mut(|entries| *entries = None);
        }
    }

    /// Share exact-trim cylinder boundary readings during an operation.
    ///
    /// A face trimmed only by lines, circles and ellipses is read once for
    /// every order; each kept reading is bit for bit the one the face would
    /// compute again. Nested calls share the outer scope. The scope also
    /// keeps trims' indexes and certified limits (`prepared_trims`).
    pub fn with_exact_trim_readings<T>(run: impl FnOnce() -> T) -> T {
        if ENTRIES.with_borrow(Option::is_some) {
            return run();
        }
        ENTRIES.with_borrow_mut(|entries| *entries = Some(Entries::new()));
        let _scope = Scope;
        super::super::super::prepared_trims::with_prepared_trims(run)
    }

    fn push_point(key: &mut Vec<u64>, point: [f64; 3]) {
        key.extend(point.map(f64::to_bits));
    }

    /// Everything `integrate_boundary` reads: the request (side, sign,
    /// moments, reference), the cylinder's stored frame, and every edge use
    /// in wire order with its direction, stored domain, end points and exact
    /// curve. `None` for a face it does not keep (a fitted or open-conic
    /// trim, a domain without authority, an unreadable entity, or more than
    /// [`MAX_KEY_WORDS`]).
    pub(super) fn key(
        topo: &Topology,
        face: &Face,
        cylinder: &CylindricalSurface,
        rule: &IntegrationRule<'_>,
        sign: f64,
        area_only: bool,
    ) -> Option<Vec<u64>> {
        let moments = match rule.moments {
            MomentRequest::Full => 0,
            MomentRequest::VolumeAreaAndFlux => 1,
            MomentRequest::SignedVolume => 2,
            MomentRequest::BoundaryArea => 3,
        };
        let mut key = vec![u64::from(area_only), moments, sign.to_bits()];
        key.push(cylinder.radius().to_bits());
        for v in [
            cylinder.origin().0,
            cylinder.axis().0,
            cylinder.x_axis().0,
            cylinder.y_axis().0,
            rule.reference.0,
        ] {
            push_point(&mut key, v);
        }
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            let edges = topo.wire(wire_id).ok()?.edges();
            // Wire boundaries: the edge count of each wire in turn.
            key.push(edges.len() as u64);
            for oriented in edges {
                let edge = topo.edge(oriented.edge()).ok()?;
                let (t0, t1) = edge.strict_domain().ok()?;
                key.extend([u64::from(oriented.is_forward()), t0.to_bits(), t1.to_bits()]);
                push_point(&mut key, topo.vertex(edge.start()).ok()?.point().0);
                push_point(&mut key, topo.vertex(edge.end()).ok()?.point().0);
                match edge.curve() {
                    EdgeCurve::Line => key.push(0),
                    EdgeCurve::Circle(c) => {
                        key.extend([1, c.radius().to_bits()]);
                        for v in [c.center().0, c.normal().0, c.u_axis().0, c.v_axis().0] {
                            push_point(&mut key, v);
                        }
                    }
                    EdgeCurve::Ellipse(e) => {
                        key.extend([2, e.semi_major().to_bits(), e.semi_minor().to_bits()]);
                        for v in [e.center().0, e.normal().0, e.u_axis().0, e.v_axis().0] {
                            push_point(&mut key, v);
                        }
                    }
                    EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                        return None;
                    }
                }
                if key.len() > MAX_KEY_WORDS {
                    return None;
                }
            }
        }
        Some(key)
    }

    /// The face's boundary reading: kept from an earlier read of the same
    /// inputs within the active scope, or `compute`d (and kept when it
    /// succeeds). An error is never kept.
    pub(in super::super) fn read(
        topo: &Topology,
        face: &Face,
        cylinder: &CylindricalSurface,
        rule: &IntegrationRule<'_>,
        sign: f64,
        area_only: bool,
        compute: impl FnOnce() -> Result<Option<GreenReading>, CheckError>,
    ) -> Result<Option<GreenReading>, CheckError> {
        if !ENTRIES.with_borrow(Option::is_some) {
            return compute();
        }
        let Some(key) = key(topo, face, cylinder, rule, sign, area_only) else {
            return compute();
        };
        let hit = ENTRIES.with_borrow_mut(|slot| {
            let entries = slot.as_mut()?;
            let index = entries.iter().position(|(stored, _)| stored == &key)?;
            let entry = entries.remove(index)?;
            let reading = entry.1.clone();
            entries.push_back(entry);
            Some(reading)
        });
        if let Some(reading) = hit {
            return Ok(reading);
        }
        let reading = compute()?;
        ENTRIES.with_borrow_mut(|slot| {
            if let Some(entries) = slot {
                if entries.len() == MAX_ENTRIES {
                    entries.pop_front();
                }
                entries.push_back((key, reading.clone()));
            }
        });
        Ok(reading)
    }

    #[cfg(test)]
    pub(in super::super) fn kept() -> Option<usize> {
        ENTRIES.with_borrow(|entries| entries.as_ref().map(VecDeque::len))
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests;
