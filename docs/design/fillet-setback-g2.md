# Curvature-continuous setback at square corners

Tier: native

Construction requires enough precision at the requested placement and
scale to represent the stored geometry. For example, at a translation of
2⁴⁰ model units, adjacent positive coordinates can be 2⁻¹² apart.
If the rounded quintic poles no longer meet the prescribed midpoint
curvature, the operation refuses the blend and preserves the input.

For a rectangular prism in a rigid placement, construct one symmetric
rational patch per selected triple in six regular charts. Require disjoint
trims and refuse two-edge mitres, which would have a crease. With no
triple, use the parallel prism G2 fillet with the equal-area section for each wedge.

## Equal-area square section

For positive u = 1 − w define

    F(x,y) = y³/(x³+y³) · uy/(x+uy).
    A(t) = F(t,1−t), B(t) = F(1−t,t).

The pair (A,B) is the order-two blend section in units of the contact
distance. Its cut area is ∫₀¹ A B′ dt by vertical strips. This increases
strictly with u since both coordinates increase at each interior t and
A decreases as B increases. Solving for 1 − π/4 gives u ≈ 1.52521240458744.
At half parameter the speed is √2 |B′| and the normal acceleration is
√2 |B″|. Differentiating gives a radius in units of the offset of

    √2 u (5+3u)² / (16 (1+u) (2+u)) ≈ 1.38860110957245.

The area and curvature tests measure the resulting rational curve.
In particular this section requires a negative thumbweight.

## The patch

Let (x,y,z) be positive homogeneous parameters and measure coordinates
inward along the edges from the old vertex. For r = radius, d = setback − r,
use cyclic permutations of

    X = r [1 − (1−F(x,y))(1−F(x,z))] + d [yz/(xy+yz+zx)]³.

This law commutes with every permutation. Each coordinate lies between
zero and setback and is at least each corresponding section coordinate,
e.g. X ≥ r F(x,y) and Y ≥ r F(y,x). Thus no point lies outside any of
the three extended stripe boundaries. All trimming occurs in the setback
cube. Strict interior monotonicity gives a single sheet. In log parameters
each row of the derivative sums to zero, with both off-diagonal entries
positive, so every principal two-row minor is positive. The normal has
three components of one sign. Also, between distinct parameter rays, a
coordinate of greatest parameter ratio strictly decreases and a coordinate
of least ratio strictly increases. Thus even projection along the diagonal
is injective.

As z vanishes with x,y positive, X = r F(x,y) + O(z³), likewise Y,
and Z = r+d − 3d(1/x+1/y)z + O(z²). The derivative along the stripe
is nonzero. In coordinates (y/x,Z) both transverse derivatives through
order two therefore agree with the extruded section, including mixed
derivatives. The section itself has fourth-order contact with the planes.

Use six charts (x,y,z) = (1,t,tv) and permutations for 0 ≤ t,v ≤ 1.
Internal joins are changes of parameters of the same rational law.
Cancel t in the y,z pair and the setback ratios, which become
(tv,v,1)/(1+v+tv). At t=0, X = O(t³), while

    Y = r + d [v/(1+v)]³, Z = r + d [1/(1+v)]³.

Thus the flat stops before the rail crossing and the entire second
fundamental form vanishes there. The boundary velocity increases Y
and decreases Z (at v=0 only Z changes). The t derivative strictly
decreases Y and never increases Z, including at v=0, so the chart
stays regular even where three surfaces meet. At v=0, t>0 the stripe
calculation applies. The other boundaries t=1 and v=1 are regular by
the interior argument or these same limits. Homogeneous Bernstein
products give the exact surfaces with positive weights, without a fit.

## Parallel edges without a triple

Use the same prism builder and exact section as the center-specified G2
fillet. For each wedge of angle θ put h = cot(θ/2). The contact distance
is rh. The circular cut comprises two right triangles less a sector, so
its area is r²(h − atan h). To compare with ∫ A B′ dt, divide by the
leg parallelogram area r² h² sin θ. Evaluate the numerator by its series
near zero. The normalized target is

    (1 + h²)(h − atan h)/(2 h³).

Solve independently by monotone bisection. Integrate the symmetric
form (A B′ − B A′)/2 by Gaussian quadrature over two half-intervals.
The order comparison estimates numerical error and is not a rigorous
bound. Refuse an unresolved integral or bracket. Convert to the center
radius with 2 sin(θ/2) replacing √2 in the square formula.
