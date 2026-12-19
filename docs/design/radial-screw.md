# Radial screw with an absolute construction tolerance

Tier: native

`remus_operations::helix::radial_screw` takes a planar face in place,
an origin, an axis direction and a perpendicular positive radial direction.
A positive turn count rotates the profile right-handed about the axis.
Signed pitch gives the axial displacement per turn. Accuracy is a positive
absolute distance in model units. The existing in-place sweep keeps its
pitch-relative setting.

## Qualification

Start with a valid planar region bounded by lines and circular arcs.
Check the plane, closed wires, explicit curve domains and every boundary,
including holes. Positive rational weights put the entire profile boundary
inside the hull of its controls. Bound signed radius, departure from the
radial plane and axial extent over this hull, allowing for arithmetic and
endpoint displacement. These linear bounds also enclose the interior.
A conservative hull can refuse a valid arc. Reject unresolved bounds,
negative radii and axial extent greater than the pitch magnitude even
on a partial turn. Retain the independent coil clearance check. A pitch
equal to the height can still cause contact at a reachable turn.

A single polygon in a coordinate plane can have one vertex exactly on
the axis. This point traces one shared rail with strictly monotone rise.
Every other vertex must have resolved positive radius. Require the pitch
to clear the entire axial span plus the construction margin, so points
off the axis cannot coincide over successive turns. Start the cap
orientation test at a vertex off the axis. Other profiles must stay
strictly away from the axis.

## Accuracy and limits

Use the existing rational quadratic screw spans. At the angle of the ideal
rational arc the axial approximation error of a span rising h through an
angle a is bounded by 1.07 |h| a² / (72 √3). Reserve part of the absolute
budget for circular conversion and endpoint adjustment, placement, frame
arithmetic, rotation phase and total rise. Compare circular controls to
their closed form, including the tangent intersection at the middle angle
scaled by the reciprocal middle weight. Positive normalized weights bound
the point displacement by the largest control displacement. Compute each
row from the initial profile so errors do not accumulate from row to row.

Plan spans against the remaining budget, with no tolerance floor.
The distance target applies to the constructed geometry at corresponding
profile and motion parameters. It does not specify a downstream meshing,
intersection or integration tolerance. Refuse unresolved scales, costs
above the existing span, control or clearance limits, and unsupported
geometry. Use the in-place sweep's transaction so failure preserves the
source and all other live topology.

## Floating-point allowance

Let S bound the placement norm, local control lengths, circle centre
norm plus radius, and one model unit. Let R be the greatest signed radial
control coordinate, H the total absolute rise and Φ the total angle.
The implementation reserves the measured maximum arc control discrepancy
plus `f64::EPSILON × (1024 S + 256 H + 32 Φ R)`. It refuses if this alone
exceeds the kernel linear tolerance or leaves no positive rise budget.

The allowance assumes ordinary double-precision arithmetic and elementary
functions accurate to a few ulps. The scale term covers the frame and
profile checks, control construction and positive rational evaluation.
Circle parameters are limited to four turns in magnitude. Both quadratic
directions have weights of at least 0.7, so the tensor-product denominator
is at least 0.49 in exact arithmetic. Each span is a Bézier patch and
uses at most nine controls. No sum over the whole turn count enters this
bound. The H term covers pitch multiplication, multiplication by the row
fraction, axial placement and evaluation. The Φ R term covers rounding
the angle constant, total angle, row fraction and product before taking
sine and cosine. This allowance is an engineering bound under those
assumptions. Other math libraries would need separate qualification.

For a polygon and a coordinate axis, compare the stored extreme coordinates
by an error-free difference. This admits exact height equality on a short
turn and catches a pitch smaller by less than a rounded subtraction can
show. Other profiles use a padded projection interval. For clearance use
the radial chart only, adding both sections' rise and arithmetic allowances
even when a whole turn happens to span an integer number of knots.
