# Betti numbers of a material solid

Tier: native

The read-only query accepts a valid solid with an embedded orientable boundary.
Every face represents a disk with its recorded inner loops removed. An edge
may be a periodic seam used twice on the same face. The two directed uses
must oppose each other and the face corners around a vertex must form one
fan per boundary component.

For each connected boundary component the Euler characteristic is
`V - E + F - inner loops`. Its genus is half of `2 - characteristic`.
For a compact regular solid in three-dimensional space the sum of boundary
genera counts material tunnels. Each connected inner shell component bounds
one void. This requires the normal shell representation with explicit voids.
Geometric validity, including placement of voids, is a precondition, just as
for other queries on an existing solid.

Multiple outer components need a separate contact test. A strict gap between
conservative bounds proves separation. A singleton intersection of two bounds
at a vertex of each component proves point contact. Distinct such contacts
give a graph whose connected components count pieces and whose independent
cycles add tunnels. If several pieces use the same point, connect them through
that point once. Never count the pairwise clique as a cycle. Refuse other
overlapping bounds until contact topology can be established.

The query uses stored topology and closed-set incidences. It needs no
triangulation, arbitrary weld distance, solid reconstruction or Boolean call.
