# Curvature-continuous sections on parallel prism edges

Tier: native

The section uses the order-two parametric blend of two line segments.
Its length inputs are the rolling-ball offset and the middle curvature
radius. Fit each corner independently, including the wedge angle in the
contact distance. Keep the conic prism checks, convex-hull separation,
transaction, curved cap integral and shell validation.

For unit vectors L and R along the legs, let s = |R - L|/2 and
c = |R + L|/2. Tangent contact is at distance offset c/s. Set u = 1 - w,
where w is the thumbweight. For parameter t and b = 1 - t, the common
denominator of the two leg functions is

    (b³ + t³) (u b + t) (b + u t).

The numerators are u b⁴ (b + u t) and u t⁴ (u b + t). Expansion in degree
five Bernstein form gives six positive weights and control points inside
the triangle of contacts and apex. Each opposite-leg term vanishes to
fourth order, giving zero endpoint curvature. Extrusion preserves both
tangent plane and curvature along the straight joins.

At the midpoint the velocity runs along the chord and the acceleration
along the angle bisector. Differentiating the two ratios gives the radius

    2 offset s u (5 + 3u)² / (16 (1 + u) (2 + u)).

This is strictly increasing for u > 0. For q = 1/(1 + u), the factor
multiplying u is (3 + 2q)²/(16 (1 + q)), between 9/16 and 25/32.
Bisection therefore needs only a factor-of-two bracket. Allow negative
thumbweights, including the equal-area section, whenever the contact,
endpoint jets and middle radius resolve in the stored coordinates.
Reject unresolved fits. No claims for intersecting fronts, partial edge
chains, general curved supports or end conditions beyond the prism caps.
