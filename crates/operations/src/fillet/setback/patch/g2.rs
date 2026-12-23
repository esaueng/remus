//! Six orderings of one rational law. See docs/design/fillet-setback-g2.md.

use super::{Net, NurbsSurface, OperationsError, Point3, Side, Vec3, rational_surface};

use crate::fillet::conic::equal_area::SQUARE_U as U;

impl Net {
    fn cube(&self) -> Self {
        self.square().product(self)
    }
}

// The common denominator and the two numerators of 1−F(x,y), 1−F(y,x).
// Factor out the cancelled fourth powers before forming the products.
fn pair(x: &Net, y: &Net) -> [Net; 3] {
    let a = x.add_scaled(y, U);
    let b = y.add_scaled(x, U);
    let xc = x.cube();
    let yc = y.cube();
    let denom = xc.add_scaled(&yc, 1.).product(&a).product(&b);
    let first = xc.product(&a).add_scaled(&yc.product(x), 1.).product(&b);
    let second = yc.product(&b).add_scaled(&xc.product(y), 1.).product(&a);
    [denom, first, second]
}

pub(in super::super) fn charts(
    origin: Point3,
    axes: [Vec3; 3],
    r: f64,
    s: f64,
) -> impl Iterator<Item = Result<(NurbsSurface, [Side; 4]), OperationsError>> {
    // Pairs (1,t), (t,tv) with t cancelled, (tv,1).
    let t = Net(vec![vec![0.], vec![1.]]);
    let v = Net(vec![vec![0., 1.]]);
    let a = Net(vec![vec![1.], vec![1.]]);
    let b = Net(vec![vec![1., 1.]]);
    let tv = t.product(&v);
    let ab = a.product(&b);
    let pairs = [pair(&a, &t), pair(&b, &v), pair(&tv, &ab)];
    let ratios = [tv, a.product(&v), ab];
    let sum = ratios[0]
        .add_scaled(&ratios[1], 1.)
        .add_scaled(&ratios[2], 1.)
        .cube();
    let common = pairs[0][0].product(&pairs[1][0]).product(&pairs[2][0]);
    let denom = common.product(&sum);
    let xyz = std::array::from_fn(|i| {
        let complement = pairs[i][1]
            .product(&pairs[(i + 2) % 3][2])
            .product(&pairs[(i + 1) % 3][0]);
        common
            .add_scaled(&complement, -1.)
            .product(&sum)
            .add_scaled(&common.product(&ratios[i].cube()), (s - r) / r)
    });
    [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ]
    .into_iter()
    .map(move |[x, y, z]| {
        // For (1,t,tv), t=1 ties the first two parameters and v=1
        // ties the last two. Both charts run in the same increasing
        // parameter along the tie. Break ties by axis index, including
        // the six-way diagonal, so both the Bernstein products and the
        // world-space sum round identically on each shared rim.
        let axes_at = |last_t, last_v| {
            match (last_t, last_v) {
                (true, true) => [0, 1, 2],
                (true, false) if x > y => [y, x, z],
                (false, true) if y > z => [x, z, y],
                _ => [x, y, z],
            }
            .map(|i| axes[i])
        };
        let surface = rational_surface(origin, axes_at, r, &xyz, &denom)?;
        Ok((
            surface,
            [Side::Flat(x), Side::Round(z), Side::Inside, Side::Inside],
        ))
    })
}
