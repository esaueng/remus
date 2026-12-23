//! Where the edges of one body run cleanly through the faces of another, each
//! crossing proven the only one of its stretch, and what no boolean of the two
//! can do without for it.

mod body;
mod bounds;
mod corners;
mod pierce;
mod stray;
mod tangle;
mod trace;

#[cfg(test)]
mod tests;

use std::cell::Cell;

use remus_math::context::OperationContext;

pub(super) use corners::stand as corners_stand;

/// Why a pair of bodies is not read.
#[derive(Debug)]
struct Stop(String);

impl Stop {
    fn new(reason: &str) -> Self {
        Self(reason.to_owned())
    }
}

impl<E: std::error::Error> From<E> for Stop {
    fn from(error: E) -> Self {
        Self(error.to_string())
    }
}

fn stop<T>(reason: &str) -> Result<T, Stop> {
    Err(Stop::new(reason))
}

/// The kernel's linear tolerance: features nearer than this coincide.
const NEAR: f64 = 1e-7;

/// Lengths the reading works to.
#[derive(Clone, Copy, Debug)]
struct Scale {
    /// The smaller body's extent.
    size: f64,
    /// Shapes nearer than this touch, unless they are proven to cross.
    apart: f64,
    /// Below this, two shapes that are neither apart nor cross are touching.
    least: f64,
    /// A crossing this near a vertex is not a clean one.
    near: f64,
}

impl Scale {
    /// For two bodies whose features nearer than `near` coincide.
    fn of(bodies: [&body::Body; 2], near: f64) -> Self {
        let size = bodies
            .map(body::Body::extent)
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        Self {
            size,
            apart: near,
            least: 1e-6 * size,
            near,
        }
    }

    /// How far from a crossing at an angle of this sine two straight shapes
    /// are apart by more than twice what coincides. One that is not so clear
    /// of all else, or bends back before, may cross by no more than that: it
    /// only touches.
    fn run(&self, sine: f64) -> f64 {
        2.5 * self.near / sine
    }
}

/// What is left of the work one reading may do.
struct Work<'a> {
    context: &'a OperationContext,
    most: u64,
    done: Cell<u64>,
}

impl<'a> Work<'a> {
    const fn limited(context: &'a OperationContext, most: u64) -> Self {
        Self {
            context,
            most,
            done: Cell::new(0),
        }
    }

    /// Count one step; no more once the limit is reached or the operation is
    /// cancelled.
    fn step(&self) -> Result<(), Stop> {
        let done = self.done.get() + 1;
        self.done.set(done);
        if done.is_multiple_of(256) {
            self.context.check_cancelled()?;
        }
        if done > self.most {
            return stop("the crossing takes too much work");
        }
        Ok(())
    }
}
