//! The edit validates on private copies and the browser reconstructs the
//! same STEP solid for history replay. Each copy has a new cache identity.
//! Reuse only the geometric proof, after finding the current supports again.
//! No face handle, group membership or edit authorization comes from here.

use std::cell::RefCell;
use std::collections::VecDeque;

use super::{Band, BlendFaceReading, Carrier, FaceId};

thread_local! {
    static PROOFS: RefCell<VecDeque<(Vec<u64>, BlendFaceReading)>> = const { RefCell::new(VecDeque::new()) };
}

/// Key all inputs to the whole-domain proof bit for bit, including the
/// orientation and order of the two cylinders. Only small regular nets are
/// eligible. Four 4096-pole nets plus their knots occupy under 1 MiB.
pub(super) fn key(band: &Band<'_>, reversed: bool, radius: f64) -> Option<Vec<u64>> {
    let s = band.surface;
    let rows = s.control_points().len();
    let cols = s.control_points().first()?.len();
    if cols == 0
        || rows > 4096 / cols
        || s.weights().len() != rows
        || s.knots_u().len() > 4096
        || s.knots_v().len() > 4096
    {
        return None;
    }
    let mut bits = vec![
        u64::from(reversed),
        u64::from(band.layout.section_is_u),
        radius.to_bits(),
        s.degree_u() as u64,
        s.degree_v() as u64,
        rows as u64,
        cols as u64,
        s.knots_u().len() as u64,
        s.knots_v().len() as u64,
    ];
    for support in band.layout.supports {
        let Carrier::Cylinder {
            origin,
            axis,
            radius,
        } = support.carrier
        else {
            return None;
        };
        bits.extend(
            [
                origin.x(),
                origin.y(),
                origin.z(),
                axis.x(),
                axis.y(),
                axis.z(),
                radius,
                support.sign,
            ]
            .map(f64::to_bits),
        );
    }
    bits.extend(s.knots_u().iter().chain(s.knots_v()).map(|v| v.to_bits()));
    for (points, weights) in s.control_points().iter().zip(s.weights()) {
        if points.len() != cols || weights.len() != cols {
            return None;
        }
        for (p, w) in points.iter().zip(weights) {
            bits.extend([p.x(), p.y(), p.z(), *w].map(f64::to_bits));
        }
    }
    Some(bits)
}

pub(super) fn find(
    key: &[u64],
    face: FaceId,
    supports: &[Vec<FaceId>; 2],
) -> Option<BlendFaceReading> {
    PROOFS.with_borrow(|entries| {
        let (_, reading) = entries.iter().find(|(k, _)| k == key)?;
        Some(BlendFaceReading {
            face,
            supports: supports.clone(),
            ..reading.clone()
        })
    })
}

pub(super) fn remember(key: Vec<u64>, reading: &BlendFaceReading) {
    PROOFS.with_borrow_mut(|entries| {
        if entries.len() == 4 {
            entries.pop_front();
        }
        entries.push_back((
            key,
            BlendFaceReading {
                supports: [vec![], vec![]],
                ..reading.clone()
            },
        ));
    });
}
