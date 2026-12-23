# Solid interference

Tier: native

`remus_operations::distance::solid_interference` reads two closed, oriented
solids in their current placement and returns `(shared_volume, material_gap)`.
Cavities exclude material. Contact alone gives two zeroes. A body inside
material contributes its volume even when the boundaries are apart.

The distance layer handles complete balls and straight-edged planar bodies
with disjoint boundaries directly. A positive boundary minimum makes
membership in the other body constant on each boundary component. Integrate
the faces in the other material from both bodies, preserving cavity signs.
If there are no such faces, the boundary minimum is the material gap.

The crate facade also exposes the boolean layer's exact intersection path
through the distance module. It copies only the operands to a private
topology and measures all retained regions with the qualified face integrals.
Curved measurements inherit their quadrature and trim accuracy. A failed
construction, empty regularized result without a contact proof, unsupported
minimum or declined integral returns an error. No mesh fallback is enabled.
