# Direct-edit refusal inventory

This baseline covers the edit routes that move or push/pull a solid face,
replace its carrier, resize a cylindrical wall or blend band, or reapply a
blend group during a move, resize, fillet, or draft. It includes the prepared
and multi-face routes. References point to the constructor or the concrete
call to a shared constructor. A row with multiple classifications is one site
with an evidence-dependent verdict. An inherited classification follows the
underlying error.

A propagated lower-layer error keeps its typed classification at the public
error boundary. Seam relocation and optional blend routes can decline with
`Ok(None)`, leaving the caller's existing verdict in place. Those declines
and generic error propagation are excluded from the construction-site counts.
The separate sheet offset operation has its own contract.

In structured WASM results, `details.refusalKind` is independent of the
existing `category`, `code`, and `details.reason`. A former
`unclassified` reason can carry a named `UnsupportedMoveCause`. The
legacy diameter reasons identify the failed step. Read `refusalKind` for
the evidence behind `wall_meets_face`.

## Baseline

| Classification | Sites |
| --- | ---: |
| `limit` | 9 |
| `unproven` | 401 |
| `unsupported` | 96 |
| `invalid_input` | 96 |
| Evidence-dependent | 10 |
| Inherited | 4 |
| **Total** | **616** |

## [offset/src/move_faces/multi.rs](../../crates/offset/src/move_faces/multi.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 162 | `OffsetError::InvalidInput` | move-face requires at least one selected face | `invalid_input` | The source or arguments fail a request precondition. |
| 167 | `OffsetError::InvalidInput` | multi-face move accepts at most {MAX_MULTI_MOVE_FACES} faces, got {} | `invalid_input` | The source or arguments fail a request precondition. |
| 175 | `OffsetError::InvalidInput` | multi-face move needs one distance or one per face ({} faces), got {} | `invalid_input` | The source or arguments fail a request precondition. |
| 193 | `OffsetError::InvalidInput` | move-face distance for face {} must be non-zero and finite | `invalid_input` | The source or arguments fail a request precondition. |
| 209 | `OffsetError::FaceNotInSolid` | face {face:?} is not part of solid {solid:?} | `invalid_input` | The source or arguments fail a request precondition. |
| 212 | `OffsetError::InvalidInput` | move-face selection contains face {} more than once | `invalid_input` | The source or arguments fail a request precondition. |
| 389 | `OffsetError::TopologyChange` | move inverts source edge {index}: its ends pass each other, so the faces it bounds fold over | `limit` | The endpoints change order along a rebuilt straight edge. |

## [offset/src/move_faces/partial_cylinder.rs](../../crates/offset/src/move_faces/partial_cylinder.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 280 | `OffsetError::UnsupportedMoveFace` (`wall_source_surface`) | partial-wall source is not cylindrical | `unsupported` | This geometry or selection is outside the implemented route. |
| 316 | `OffsetError::UnsupportedMoveFace` (`wall_side_curve`) | partial-wall side edges must be axial lines | `unsupported` | The construction only handles axial lines along the wall. |
| 331 | `OffsetError::UnsupportedMoveFace` (`partial_wall_rim_alignment`) | partial-wall rims must be coaxial circles on the wall | `unsupported` | The construction requires the stated coaxial circular rim geometry. |
| 343 | `OffsetError::UnsupportedMoveFace` (`wall_boundary_curve`) | partial-wall boundaries must be lines and circles | `unsupported` | This geometry or selection is outside the implemented route. |
| 359 | `OffsetError::UnsupportedMoveFace` (`wall_edge_adjacency`) | partial-wall edge has no adjacency | `invalid_input` | The source or arguments fail a request precondition. |
| 385 | `OffsetError::UnsupportedMoveFace` (`wall_axial_span`) | partial-wall has no axial span | `invalid_input` | The source or arguments fail a request precondition. |
| 392 | `OffsetError::UnsupportedMoveFace` (`wall_support_count`) | partial-wall has no supporting faces | `unsupported` | This geometry or selection is outside the implemented route. |
| 408 | `OffsetError::UnsupportedMoveFace` (`wall_support_surface`) | partial-wall supports must be planar | `unsupported` | This geometry or selection is outside the implemented route. |
| 422 | `OffsetError::UnsupportedMoveFace` (`wall_support_alignment`) | partial-wall sides must lie on planes parallel to its axis and rims on planes perpendicular to it | `unsupported` | This geometry or selection is outside the implemented route. |
| 431 | `OffsetError::UnsupportedMoveFace` (`partial_wall_side_tangency`) | partial-wall side plane does not cut the wall clear of tangency | `unproven` | The tangency margin prevents a branch-continuity certificate. |
| 438 | `OffsetError::TopologyChange` | resized partial wall no longer cuts its side plane | `limit / unproven` | Loss of intersection is proven at or below the axis offset. The positive clearance margin is conservative. |
| 481 | `OffsetError::UnsupportedMoveFace` (`partial_wall_side_tangency`) | partial-wall side plane does not cut the wall clear of tangency | `unproven` | The tangency margin prevents a branch-continuity certificate. |
| 513 | `OffsetError::TopologyChange` | partial-wall sides off the axis would cross as they slide | `unproven` | The swept strips meet within a tolerance. This test does not certify simultaneous contact. |
| 534 | `OffsetError::TopologyChange` | source edge is unavailable | `invalid_input` | The required entity or support could not be recovered. |
| 585 | `OffsetError::TopologyChange` | partial-wall vertex does not slide along an outward edge that clears the sweep | `unproven` | The attempted construction failed to establish a valid result. |
| 595 | `OffsetError::TopologyChange` | partial-wall clearance requires line and circle edges | `unsupported` | This geometry or selection is outside the implemented route. |
| 603 | `OffsetError::TopologyChange` | partial-wall sweep may contact a source edge | `unproven` | An enclosing sweep overlaps the obstacle bound. |
| 620 | `OffsetError::TopologyChange` | partial-wall clearance currently requires planar nonadjacent faces | `unsupported` | This geometry or selection is outside the implemented route. |
| 629 | `OffsetError::TopologyChange` | partial-wall sweep may contact a nonadjacent source face | `unproven` | An enclosing sweep overlaps the obstacle bound. |

## [offset/src/move_faces/quarter_cylinder.rs](../../crates/offset/src/move_faces/quarter_cylinder.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 32 | `OffsetError::UnsupportedMoveFace` (`wall_source_surface`) | quarter-wall source is not cylindrical | `unsupported` | This geometry or selection is outside the implemented route. |
| 40 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_boundary_layout`) | quarter-wall replacement requires two circular rims and two axial sides | `unsupported` | This geometry or selection is outside the implemented route. |
| 55 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_rim_trim`) | quarter-wall rims require authoritative trims | `unproven` | The attempted construction failed to establish a valid result. |
| 68 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_rim_shape`) | quarter-wall rims must be coaxial quarter circles | `unsupported` | The construction requires the stated coaxial circular rim geometry. |
| 77 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_rim_sector`) | quarter-wall rim sectors disagree | `unproven` | The attempted construction failed to establish a valid result. |
| 92 | `OffsetError::UnsupportedMoveFace` (`wall_side_curve`) | quarter-wall side edges must be axial | `unsupported` | The construction only handles axial lines along the wall. |
| 100 | `OffsetError::UnsupportedMoveFace` (`wall_boundary_curve`) | quarter-wall boundaries must be lines and circles | `unsupported` | This geometry or selection is outside the implemented route. |
| 108 | `OffsetError::UnsupportedMoveFace` (`wall_edge_adjacency`) | quarter-wall edge has no adjacency | `invalid_input` | The source or arguments fail a request precondition. |
| 121 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_rim_shape`) | quarter-wall has no circular rims | `unsupported` | This geometry or selection is outside the implemented route. |
| 128 | `OffsetError::UnsupportedMoveFace` (`wall_support_count`) | quarter-wall requires four distinct planar supports | `unsupported` | This geometry or selection is outside the implemented route. |
| 136 | `OffsetError::UnsupportedMoveFace` (`wall_axial_span`) | quarter-wall has no axial span | `invalid_input` | The source or arguments fail a request precondition. |
| 146 | `OffsetError::UnsupportedMoveFace` (`wall_support_surface`) | quarter-wall supports must be planar | `unsupported` | This geometry or selection is outside the implemented route. |
| 164 | `OffsetError::UnsupportedMoveFace` (`wall_support_alignment`) | quarter-wall sides must be radial planes and caps must be perpendicular to its axis | `unsupported` | This geometry or selection is outside the implemented route. |
| 178 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_support_layout`) | quarter-wall supports do not bound one quarter-sector prism | `unsupported` | This geometry or selection is outside the implemented route. |
| 199 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_obstacle_surface`) | quarter-wall clearance currently requires planar nonadjacent faces | `unsupported` | This geometry or selection is outside the implemented route. |
| 212 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_obstacle_boundary`) | quarter-wall clearance requires straight boundaries on nonadjacent planar faces | `unsupported` | This geometry or selection is outside the implemented route. |
| 226 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_obstacle_coordinates`) | quarter-wall clearance requires finite geometry | `invalid_input` | The source or arguments fail a request precondition. |
| 240 | `OffsetError::UnsupportedMoveFace` (`quarter_wall_obstacle_boundary`) | quarter-wall clearance requires nonempty face boundaries | `unsupported` | This geometry or selection is outside the implemented route. |
| 258 | `OffsetError::TopologyChange` | quarter-wall sweep may contact a nonadjacent source face | `unproven` | An enclosing sweep overlaps the obstacle bound. |

## [offset/src/move_faces.rs](../../crates/offset/src/move_faces.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 188 | `OffsetError::FaceNotInSolid` | face {face:?} is not part of solid {solid:?} | `invalid_input` | The source or arguments fail a request precondition. |
| 193 | `OffsetError::InvalidInput` | replacement surface for face {} is unchanged | `invalid_input` | The source or arguments fail a request precondition. |
| 264 | `OffsetError::InvalidInput` | move-face distance must be non-zero and finite | `invalid_input` | The source or arguments fail a request precondition. |
| 269 | `OffsetError::InvalidInput` | move-face requires at least one selected face | `invalid_input` | The source or arguments fail a request precondition. |
| 279 | `OffsetError::FaceNotInSolid` | face {face:?} is not part of solid {solid:?} | `invalid_input` | The source or arguments fail a request precondition. |
| 282 | `OffsetError::InvalidInput` | move-face selection contains face {} more than once | `invalid_input` | The source or arguments fail a request precondition. |
| 296 | `OffsetError::MoveGroupMismatch` | selected faces do not have the same outward normal | `unsupported` | This single-group move can translate only one planar normal. |
| 303 | `OffsetError::MoveGroupMismatch` | selected faces are parallel but not coplanar | `unsupported` | This single-group route requires one support plane. |
| 470 | `OffsetError::TopologyChange` | first support surface is unavailable | `unproven` | The required entity or support could not be recovered. |
| 478 | `OffsetError::TopologyChange` | second support surface is unavailable | `unproven` | The required entity or support could not be recovered. |
| 518 | `OffsetError::TopologyChange` | conical cap reaches or crosses its support apex | `limit / unproven` | An apex hit or a change of nappe proves the limit. A positive same-nappe section inside the radius tolerance leaves clearance unproven. |
| 538 | `OffsetError::TopologyChange` | source conical rim has no parameter authority: {error} | `invalid_input` | The source or arguments fail a request precondition. |
| 604 | `OffsetError::TopologyChange` | source edge has no valid parameter authority: {error} | `invalid_input` | The source or arguments fail a request precondition. |
| 695 | `OffsetError::TopologyChange` | support intersection or parameter authority did not certify the rebuilt boundary | `unproven` | The attempted construction failed to establish a valid result. |
| 707 | `OffsetError::TopologyChange` | changed intersection curve has no exact parameter projector | `unsupported` | This geometry or selection is outside the implemented route. |
| 717 | `OffsetError::TopologyChange` | changed intersection curve end has no exact parameter projector | `unsupported` | This geometry or selection is outside the implemented route. |
| 734 | `OffsetError::TopologyChange` | changed intersection curve has no finite non-zero trim | `unproven` | The attempted construction failed to establish a valid result. |
| 753 | `OffsetError::TopologyChange` | changed intersection curve has invalid trim authority: {error} | `unproven` | The attempted construction failed to establish a valid result. |
| 817 | `OffsetError::TopologyChange` | support intersection or parameter authority did not certify the rebuilt boundary | `unproven` | The attempted construction failed to establish a valid result. |
| 830 | `OffsetError::TopologyChange` | plane-cylinder intersection has no line branch | `unproven` | The attempted construction failed to establish a valid result. |
| 870 | `OffsetError::TopologyChange` | support intersection or parameter authority did not certify the rebuilt boundary | `unproven` | The attempted construction failed to establish a valid result. |
| 879 | `OffsetError::TopologyChange` | source analytic edge midpoint parameter is not finite | `invalid_input` | The source or arguments fail a request precondition. |
| 894 | `OffsetError::TopologyChange` | source analytic edge {label} misses its parameter authority by {residual} (tolerance {vertex_tolerance}) | `invalid_input` | The source or arguments fail a request precondition. |
| 926 | `OffsetError::TopologyChange` | projected analytic edge {label} is not finite | `unproven` | The attempted construction failed to establish a valid result. |
| 940 | `OffsetError::TopologyChange` | projected analytic edge has invalid parameter authority: {error} | `unproven` | The attempted construction failed to establish a valid result. |
| 1001 | `OffsetError::TopologyChange` | support-surface intersection produced {} replacement edges | `unproven` | The attempted construction failed to establish a valid result. |
| 1097 | `OffsetError::TopologyChange` | move collapsed a non-degenerate source edge | `limit` | A nondegenerate source edge collapses at its reconstructed endpoints. |
| 1216 | `OffsetError::TopologyChange` | rebuilt analytic edge has no endpoint projector | `unsupported` | This geometry or selection is outside the implemented route. |
| 1233 | `OffsetError::TopologyChange` | rebuilt analytic edge lost its source trim branch | `unproven` | The attempted construction failed to establish a valid result. |
| 1246 | `OffsetError::TopologyChange` | support intersection or parameter authority did not certify the rebuilt boundary | `unproven` | The attempted construction failed to establish a valid result. |
| 1256 | `OffsetError::TopologyChange` | rebuilt analytic edge endpoint misses its carrier | `unproven` | The attempted construction failed to establish a valid result. |
| 1266 | `OffsetError::TopologyChange` | rebuilt analytic edge has invalid trim authority: {error} | `unproven` | The attempted construction failed to establish a valid result. |
| 1305 | `OffsetError::InvalidInput` | replacement plane has a zero or non-finite normal | `invalid_input` | The source or arguments fail a request precondition. |
| 1316 | `OffsetError::UnsupportedMoveFace` (`vertex_projection_surface`) | replacement vertex projection supports planes and cylinders only | `unsupported` | This geometry or selection is outside the implemented route. |
| 1399 | `OffsetError::TopologyChange` | moved source vertex {} does not lie on every rebuilt incident edge | `unproven` | The attempted construction failed to establish a valid result. |
| 1532 | `OffsetError::TopologyChange` | move-face vertex reconstruction does not approximate NURBS edges | `unsupported` | This geometry or selection is outside the implemented route. |
| 1574 | `OffsetError::UnsupportedMoveFace` (`vertex_support_surface`) | surface constrains moved source vertex {} | `unsupported` | This geometry or selection is outside the implemented route. |
| 1589 | `OffsetError::TopologyChange` | moved source vertex {} misses its support surface by {residual} | `unproven` | The attempted construction failed to establish a valid result. |
| 1611 | `OffsetError::UnsupportedMoveFace` (`non_planar_selection`) | phase 4.1 moves planar faces only | `unsupported` | This geometry or selection is outside the implemented route. |
| 1641 | `OffsetError::InvalidInput` | replacement plane must be finite | `invalid_input` | The source or arguments fail a request precondition. |
| 1647 | `OffsetError::InvalidInput` | replacement plane normal must be non-zero | `invalid_input` | The source or arguments fail a request precondition. |
| 1654 | `OffsetError::UnsupportedMoveFace` (`replacement_plane_orientation`) | plane / replacement plane reverses or turns through the source face | `unsupported` | This geometry or selection is outside the implemented route. |
| 1676 | `OffsetError::InvalidInput` | replacement cylinder must be finite with a positive radius | `invalid_input` | The source or arguments fail a request precondition. |
| 1681 | `OffsetError::UnsupportedMoveFace` (`replacement_cylinder_axis_direction`) | cylinder / qualified replacement cylinders preserve the source axis direction | `unsupported` | This geometry or selection is outside the implemented route. |
| 1692 | `OffsetError::UnsupportedMoveFace` (`replacement_cylinder_axis_offset`) | cylinder / qualified replacement cylinders are coaxial with the source | `unsupported` | This geometry or selection is outside the implemented route. |
| 1701 | `OffsetError::UnsupportedMoveFace` (`replacement_surface_pair`) | qualified replace-surface does not change {} to {} | `unsupported` | This geometry or selection is outside the implemented route. |
| 1721 | `OffsetError::TopologyChange` | replacement face has no boundary vertices | `invalid_input` | The source or arguments fail a request precondition. |
| 1767 | `OffsetError::TopologyChange` | source edge {edge_index} is unavailable | `invalid_input` | The required entity or support could not be recovered. |
| 1822 | `OffsetError::TopologyChange` | cannot prove replacement-plane clearance against a nonadjacent {} edge | `unproven` | The clearance routine cannot certify the obstacle curve. |
| 1842 | `OffsetError::TopologyChange` | cannot prove replacement-bore clearance against a nonadjacent {} edge | `unproven` | The clearance routine cannot certify the obstacle curve. |
| 1856 | `OffsetError::TopologyChange` | replacement surface crosses a nonadjacent source boundary | `unproven` | The plane or radial clearance test rejects the source boundary. Its envelope does not certify a trim contact. |
| 1933 | `OffsetError::UnsupportedMoveFace` (`non_planar_selection`) | phase 4.1 moves planar faces only | `unsupported` | This geometry or selection is outside the implemented route. |
| 1972 | `OffsetError::TopologyChange` | source edge {edge_index} is unavailable | `invalid_input` | The required entity or support could not be recovered. |
| 1979 | `OffsetError::TopologyChange` | source edge has {} face uses, expected 2 | `invalid_input` | The source or arguments fail a request precondition. |
| 2014 | `OffsetError::UnsupportedMoveFace` (`unsupported_neighbor`) | face is adjacent to selected move boundary edge {} | `unsupported` | This geometry or selection is outside the implemented route. |
| 2063 | `OffsetError::TopologyChange` | conical cap lost its source edge | `invalid_input` | The source or arguments fail a request precondition. |
| 2075 | `OffsetError::TopologyChange` | conical cap reaches or crosses its support apex | `limit / unproven` | Zero signed height or reversal of its sign proves the apex limit. A positive cap radius inside the clearance margin remains unproven. |
| 2098 | `OffsetError::TopologyChange` | source edge {edge_index} is unavailable | `invalid_input` | The required entity or support could not be recovered. |
| 2114 | `OffsetError::TopologyChange` | support-surface intersection produced {} records and {} replacement edges | `unproven` | The attempted construction failed to establish a valid result. |
| 2135 | `OffsetError::TopologyChange` | intersection curve changed from {source_kind} to {replacement_kind} | `unproven` | The attempted construction failed to establish a valid result. |
| 2155 | `OffsetError::TopologyChange` | support-surface intersections did not form a closed face | `unproven` | The reconstructed intersections failed to close a loop. |
| 2168 | `OffsetError::TopologyChange` | wire edge counts changed from {expected:?} to {actual:?} | `unproven` | Loop census rejected the attempted reconstruction. |
| 2187 | `OffsetError::TopologyChange` | entity counts changed from {source_counts:?} to {result_counts:?} (F, E, V) | `unproven` | The reconstructed result failed the expected topology census. |
| 2198 | `OffsetError::TopologyChange` | shell face counts changed from {source_shell_sizes:?} to {result_shell_sizes:?} | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/blend_cluster/draft_route.rs](../../crates/operations/src/blend_cluster/draft_route.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 67 | `OperationsError::Unsupported` | draft | `unsupported` | This geometry or selection is outside the implemented route. |
| 74 | `OperationsError::UnsupportedEdit` | draft | `inherited` | The wrapper retains the verdict of the failed underlying step. |
| 183 | `OperationsError::UnsupportedEdit` | a blend on a face the draft re-trims has to be removed and re-applied, and it does not remove to its sharp edges: {error} | `inherited` | The wrapper retains the verdict of the failed underlying step. |
| 201 | `OperationsError::Unsupported` | a drafted face is itself a chamfer of the blend group the draft has to remove | `unsupported` | This geometry or selection is outside the implemented route. |
| 226 | `OperationsError::Unsupported` | removing a second blend group consumed a sharp edge the first one restored; the groups cannot be re-applied apart | `unsupported` | This geometry or selection is outside the implemented route. |
| 284 | `OperationsError::UnsupportedEdit` | with the blends in the way removed to their sharp edges the body still does not draft (faces and corners are those of the sharp body): {} | `inherited` | The wrapper retains the verdict of the failed underlying step. |
| 384 | `OperationsError::UnsupportedEdit` | a sharp edge restored for the draft has no parameter range to find it again by on the drafted body | `unproven` | The attempted construction failed to establish a valid result. |
| 403 | `OperationsError::UnsupportedEdit` | a sharp edge restored for the draft has more than one image on the drafted body | `unproven` | The history mapping is ambiguous at the expected sharp edge. |
| 411 | `OperationsError::UnsupportedEdit` | a sharp edge a blend was removed from does not survive the draft, so the blend has nothing to be re-applied to | `unproven` | The attempted construction failed to establish a valid result. |
| 573 | `OperationsError::Unsupported` | the sharp body drafts, but its blends cannot be re-applied to it: the taper leaves the re-filleted edges meeting at corners that are no longer square, and the fillet engines do not blend the vertex where stripes meet there (unsupported vertex blend; {reason}) | `unsupported` | This geometry or selection is outside the implemented route. |
| 580 | `OperationsError::UnsupportedEdit` | the sharp body drafts, but the blends removed for it cannot be re-applied at their recorded radii: {reason} | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/blend_cluster/edit.rs](../../crates/operations/src/blend_cluster/edit.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 162 | `BlendClusterError::ReblendFailed` | the edited wall did not survive the group removal | `unproven` | The attempted construction failed to establish a valid result. |
| 190 | `BlendClusterError::ReblendFailed` | group cannot be re-filleted in any attempted order | `unproven` | The attempted construction failed to establish a valid result. |
| 191 | `BlendClusterError::ReblendFailed` | {reason}; with the restored arcs cut below a half turn: {again} | `unproven` | The attempted construction failed to establish a valid result. |
| 290 | `ResizeBlendError::RadiusMismatch` | expected radius {expected} mm, but the exact band radius is {actual} mm | `invalid_input` | The source or arguments fail a request precondition. |
| 323 | `BlendClusterError::InvalidReblend` | band radius must be finite and positive, got {new_radius} | `invalid_input` | The source or arguments fail a request precondition. |
| 485 | `BlendClusterError::ReblendFailed` | restored sharp edge {} has no image through the sharp edit | `unproven` | The attempted construction failed to establish a valid result. |
| 492 | `BlendClusterError::ReblendFailed` | restored sharp edge {}'s image {index} is not in the arena | `unproven` | The attempted construction failed to establish a valid result. |
| 1123 | `BlendClusterError::ReblendFailed` | the group's seed face has no source on the edited solid | `unproven` | The attempted construction failed to establish a valid result. |
| 1446 | `BlendClusterError::DiameterUnbuildable` | diameter cannot be built with the existing supports and blends | `inherited` | The sharp-wall verdict survives the diameter wrapper. Re-fillet failures are unproven. |
| 1541 | `BlendClusterError::ReblendFailed` | group cannot be re-filleted in any attempted order | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/blend_cluster/joined_cap.rs](../../crates/operations/src/blend_cluster/joined_cap.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 166 | `BlendClusterError::ReblendFailed` | the lifted cap has no unique image on the edited body | `unproven` | The attempted construction failed to establish a valid result. |
| 176 | `BlendClusterError::ReblendFailed` | the edited body's cap does not come back down into its shoulder: {error} | `unproven` | The attempted construction failed to establish a valid result. |
| 280 | `OperationsError::EditRefused` | joined cap has no vertex | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/blend_cluster/prepared.rs](../../crates/operations/src/blend_cluster/prepared.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 170 | `BlendClusterError::NotPrepared` | expected_radius must be finite and positive | `invalid_input` | The source or arguments fail a request precondition. |
| 176 | `BlendClusterError::NotPrepared` | the face is not a band of a recognized blend group that removes to sharp | `unsupported` | This geometry or selection is outside the implemented route. |
| 215 | `BlendClusterError::NotPrepared` | the face is not cylindrical | `invalid_input` | The source or arguments fail a request precondition. |
| 222 | `BlendClusterError::NotPrepared` | the face carries no recognized blend group that removes to sharp | `unsupported` | This geometry or selection is outside the implemented route. |
| 390 | `OperationsError::InvalidInput` | prepared group edit is stale: solid {} changed since it was prepared | `invalid_input` | The source or arguments fail a request precondition. |
| 527 | `OperationsError::InvalidInput` | solid {} has missing entities | `invalid_input` | The source or arguments fail a request precondition. |

## [operations/src/blend_cluster/reblend.rs](../../crates/operations/src/blend_cluster/reblend.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 174 | `BlendClusterError::InvalidReblend` | member {member} is not a removed band of the group | `invalid_input` | The source or arguments fail a request precondition. |
| 179 | `BlendClusterError::InvalidReblend` | radius {radius} for member {member} is not finite and positive | `invalid_input` | The source or arguments fail a request precondition. |
| 199 | `BlendClusterError::InvalidReblend` | fillet member {member} rolls on chamfer member {other}; chamfers are rebuilt after fillets | `invalid_input` | The source or arguments fail a request precondition. |
| 266 | `BlendClusterError::InvalidReblend` | no removed band has a sharp edge to re-fillet | `invalid_input` | The source or arguments fail a request precondition. |
| 285 | `BlendClusterError::InvalidReblend` | chamfer corner {member} has no removed stripe to re-cut it from | `invalid_input` | The source or arguments fail a request precondition. |
| 441 | `BlendClusterError::InvalidReblend` | no re-fillet plan | `invalid_input` | The source or arguments fail a request precondition. |
| 448 | `BlendClusterError::InvalidReblend` | sharp edge {index} (edge {}) is not a line or a circle | `invalid_input` | The source or arguments fail a request precondition. |
| 466 | `BlendClusterError::InvalidReblend` | a stage names sharp edges {:?} the body does not carry | `invalid_input` | The source or arguments fail a request precondition. |
| 488 | `BlendClusterError::ReblendFailed` | ; | `unproven` | The attempted construction failed to establish a valid result. |
| 497 | `BlendClusterError::InvalidReblend` | underlying invalid reblend diagnostic | `invalid_input` | The source or arguments fail a request precondition. |
| 552 | `BlendClusterError::ReblendFailed` | sharp edge {index} has no surviving edge after stage {position} | `unproven` | The attempted construction failed to establish a valid result. |
| 588 | `BlendClusterError::ReblendFailed` | stage {position} at {} built only part of its edges | `unproven` | The attempted construction failed to establish a valid result. |
| 855 | `BlendClusterError::ReblendFailed` | the re-filleted preview has an open outer shell | `unproven` | The attempted construction failed to establish a valid result. |
| 883 | `BlendClusterError::ReblendFailed` | the re-filleted body fails validation with {} error(s): {detail} | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/blend_cluster/remove.rs](../../crates/operations/src/blend_cluster/remove.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 291 | `BlendClusterError::InvalidRemoval` | underlying invalid removal diagnostic | `invalid_input` | The source or arguments fail a request precondition. |
| 298 | `BlendClusterError::AmbiguousSharp` | underlying ambiguous sharp diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 305 | `BlendClusterError::SharpRebuildFailed` | underlying sharp rebuild failed diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 333 | `BlendClusterError::InvalidRemoval` | no blend members selected | `invalid_input` | The source or arguments fail a request precondition. |
| 336 | `BlendClusterError::InvalidRemoval` | member {bad} is outside the cluster's {} members | `invalid_input` | The source or arguments fail a request precondition. |
| 344 | `BlendClusterError::InvalidRemoval` | solid has {} cavity shell(s); only single-shell solids are qualified | `invalid_input` | The source or arguments fail a request precondition. |
| 365 | `BlendClusterError::InvalidRemoval` | the cluster names face {}, which is not part of the solid | `invalid_input` | The source or arguments fail a request precondition. |
| 377 | `BlendClusterError::InvalidRemoval` | the cluster does not describe the solid's current blends; recognize it again | `invalid_input` | The source or arguments fail a request precondition. |
| 416 | `BlendClusterError::DependentMembers` | blend members {requested:?} cannot be removed without {required:?} | `limit` | The guard detects the limit directly. |
| 438 | `BlendClusterError::UnsupportedSupport` | only plane and cylinder blend supports extend | `unsupported` | This geometry or selection is outside the implemented route. |
| 518 | `BlendClusterError::SharpRebuildFailed` | the private copy lost a face | `unproven` | The attempted construction failed to establish a valid result. |
| 524 | `BlendClusterError::InvalidRemoval` | cluster face {} is not in the solid | `invalid_input` | The source or arguments fail a request precondition. |
| 643 | `BlendClusterError::AmbiguousSharp` | sharp edge {index} has coincident ends | `unproven` | The attempted construction failed to establish a valid result. |
| 672 | `BlendClusterError::AmbiguousSharp` | sharp arc {index} has no extent | `unproven` | The attempted construction failed to establish a valid result. |
| 698 | `BlendClusterError::AmbiguousSharp` | sharp line {index} has no ends | `unproven` | The attempted construction failed to establish a valid result. |
| 823 | `BlendClusterError::AmbiguousSharp` | the retained boundary at {point:?} has {} sharp images | `unproven` | The attempted construction failed to establish a valid result. |
| 886 | `BlendClusterError::AmbiguousSharp` | the retained boundary at {point:?} has no sharp image | `unproven` | The attempted construction failed to establish a valid result. |
| 889 | `BlendClusterError::AmbiguousSharp` | the retained boundary at {point:?} reaches {} closed sharp edges | `unproven` | The attempted construction failed to establish a valid result. |
| 919 | `BlendClusterError::AmbiguousSharp` | a removed rim has no retained contact | `unproven` | The attempted construction failed to establish a valid result. |
| 924 | `BlendClusterError::AmbiguousSharp` | a removed rim's contact lies on its axis | `unproven` | The attempted construction failed to establish a valid result. |
| 983 | `BlendClusterError::AmbiguousSharp` | face {} loses a whole boundary loop | `unproven` | The attempted construction failed to establish a valid result. |
| 998 | `BlendClusterError::AmbiguousSharp` | sharp edge {edge} was not built | `unproven` | The attempted construction failed to establish a valid result. |
| 1112 | `BlendClusterError::AmbiguousSharp` | the rebuilt loop of face {} does not close | `unproven` | The attempted construction failed to establish a valid result. |
| 1164 | `BlendClusterError::AmbiguousSharp` | two retained edges land on one point of a sharp arc | `unproven` | The attempted construction failed to establish a valid result. |
| 1237 | `BlendClusterError::AmbiguousSharp` | two retained edges land on one point of a rim | `unproven` | The attempted construction failed to establish a valid result. |
| 1310 | `BlendClusterError::AmbiguousSharp` | retained edge {} is degenerate | `unproven` | The attempted construction failed to establish a valid result. |
| 1319 | `BlendClusterError::AmbiguousSharp` | retained {} edge {} would have to be re-trimmed | `unproven` | The attempted construction failed to establish a valid result. |
| 1342 | `BlendClusterError::AmbiguousSharp` | retained edge {} cannot reach its sharp image {point:?} | `unproven` | The attempted construction failed to establish a valid result. |
| 1349 | `BlendClusterError::AmbiguousSharp` | retained edge {} collapses onto one sharp vertex | `unproven` | The attempted construction failed to establish a valid result. |
| 1359 | `BlendClusterError::AmbiguousSharp` | retained edge {} would reverse or vanish | `unproven` | The attempted construction failed to establish a valid result. |
| 1368 | `BlendClusterError::AmbiguousSharp` | retained closed circle {} touches the group | `unproven` | The attempted construction failed to establish a valid result. |
| 1374 | `BlendClusterError::AmbiguousSharp` | retained arc {} has no parameter authority: {error} | `unproven` | The attempted construction failed to establish a valid result. |
| 1385 | `BlendClusterError::AmbiguousSharp` | retained arc {} would reverse or wrap | `unproven` | The attempted construction failed to establish a valid result. |
| 1394 | `BlendClusterError::AmbiguousSharp` | retained {} edge {} would have to be re-trimmed | `unproven` | The attempted construction failed to establish a valid result. |
| 1414 | `BlendClusterError::AmbiguousSharp` | a contact edge has no parameter authority: {error} | `unproven` | The attempted construction failed to establish a valid result. |
| 1424 | `BlendClusterError::AmbiguousSharp` | a contact edge has no tangent | `unproven` | The attempted construction failed to establish a valid result. |
| 1435 | `BlendClusterError::AmbiguousSharp` | a sharp line has no direction | `unproven` | The attempted construction failed to establish a valid result. |
| 1440 | `BlendClusterError::AmbiguousSharp` | a contact edge lies on its sharp circle's axis | `unproven` | The attempted construction failed to establish a valid result. |
| 1444 | `BlendClusterError::AmbiguousSharp` | a contact edge does not run along its sharp edge | `unproven` | The attempted construction failed to establish a valid result. |
| 1469 | `BlendClusterError::SharpRebuildFailed` | the sharp body fails validation with {} error(s): {detail} | `unproven` | The attempted construction failed to establish a valid result. |
| 1475 | `BlendClusterError::SharpRebuildFailed` | the sharp body encloses no volume | `unproven` | The attempted construction failed to establish a valid result. |
| 1489 | `BlendClusterError::SharpRebuildFailed` | the sharp body lost an entity in its final copy | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/blend_cluster.rs](../../crates/operations/src/blend_cluster.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 444 | `BlendClusterError::InvalidSeed` | face {} is not part of solid {} | `invalid_input` | The source or arguments fail a request precondition. |
| 1502 | `BlendClusterError::UnrecognizedMember` | underlying unrecognized member diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 1533 | `BlendClusterError::UnrecognizedMember` | underlying unrecognized member diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 1552 | `BlendClusterError::UnrecognizedMember` | underlying unrecognized member diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 1557 | `BlendClusterError::NoDependentBlends` | face {seed} supports no blend and is not one | `unsupported` | This geometry or selection is outside the implemented route. |
| 1570 | `BlendClusterError::UnrecognizedMember` | underlying unrecognized member diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 1576 | `BlendClusterError::UnrecognizedMember` | underlying unrecognized member diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 1581 | `BlendClusterError::UnrecognizedMember` | underlying unrecognized member diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 1755 | `BlendClusterError::UnrecognizedMember` | underlying unrecognized member diagnostic | `unproven` | The attempted construction failed to establish a valid result. |
| 1826 | `BlendClusterError::NoSharpForm` | faces of one band round opposite sides | `unproven` | Recognition could not establish a unique sharp feature. |
| 1931 | `BlendClusterError::NoSharpForm` | the band rolls on {count} non-blend supports | `unsupported` | The recognizer has no sharp representation for this configuration. |
| 1941 | `BlendClusterError::NoSharpForm` | support {} has no closed-form carrier | `unsupported` | The recognizer has no sharp representation for this configuration. |
| 1951 | `BlendClusterError::NoSharpForm` | underlying no sharp form diagnostic | `unproven` | Recognition could not establish a unique sharp feature. |
| 1953 | `BlendClusterError::NoSharpForm` | the band lies on its section's axis | `unproven` | Recognition could not establish a unique sharp feature. |
| 1987 | `BlendClusterError::NoSharpForm` | underlying no sharp form diagnostic | `unproven` | Recognition could not establish a unique sharp feature. |
| 1992 | `BlendClusterError::NoSharpForm` | its sharp edge misses face {} | `unproven` | Recognition could not establish a unique sharp feature. |
| 2010 | `BlendClusterError::NoSharpForm` | the corner collapses to two different sharp vertices | `unproven` | Recognition could not establish a unique sharp feature. |
| 2031 | `BlendClusterError::NoSharpForm` | its sharp arc's ends coincide | `unproven` | Recognition could not establish a unique sharp feature. |
| 2044 | `BlendClusterError::NoSharpForm` | its sharp edge has {} predicted ends | `unproven` | Recognition could not establish a unique sharp feature. |
| 2079 | `BlendClusterError::NoSharpForm` | no band ends at the corner, so its sharp vertex is unknown | `unproven` | Recognition could not establish a unique sharp feature. |
| 2088 | `BlendClusterError::NoSharpForm` | support {} has no closed-form carrier | `unsupported` | The recognizer has no sharp representation for this configuration. |
| 2095 | `BlendClusterError::NoSharpForm` | the corner's sharp vertex is off its support {} | `unproven` | Recognition could not establish a unique sharp feature. |
| 2149 | `BlendClusterError::NoSharpForm` | a band whose ball radius varies has no one radius to re-fillet at | `unsupported` | The recognizer has no sharp representation for this configuration. |
| 2238 | `BlendClusterError::NoSharpForm` | the band has no contact edge | `unproven` | Recognition could not establish a unique sharp feature. |
| 2313 | `BlendClusterError::NoSharpForm` | the member shares no edge with its neighbour | `unproven` | Recognition could not establish a unique sharp feature. |

## [operations/src/face_move_quality.rs](../../crates/operations/src/face_move_quality.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 68 | `OperationsError::AmbiguousRimChamfer` | rim can be read as either chamfer or draft | `unproven` | The attempted construction failed to establish a valid result. |
| 116 | `OperationsError::InvalidInput` | cap reconstruction requires 16..=2048 stations | `invalid_input` | The source or arguments fail a request precondition. |
| 144 | `OperationsError::EditRefused` | cap reconstruction has incomplete construction ancestry | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/multi_move.rs](../../crates/operations/src/multi_move.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 302 | `OffsetError::TopologyChange` | this face ends on nonadjacent fixed face {}: the two would share a face patch | `unproven` | Near-opposed planar faces pass the plane and box overlap tests, which do not prove trim contact. |
| 320 | `OffsetError::TopologyChange` | the region the moves sweep at this face reaches nonadjacent fixed face {}: its clearance is not certified | `unproven` | The attempted construction failed to establish a valid result. |
| 339 | `OffsetError::TopologyChange` | the regions swept by this face and moved face {} overlap: their clearance is not certified | `unproven` | The final trim bounds or swept boxes overlap. Neither predicate proves that the trims meet. |
| 514 | `OperationsError::InvalidInput` | multi-face move weights must be finite, one per face ({} faces), got {} | `invalid_input` | The source or arguments fail a request precondition. |

## [operations/src/prepared_move.rs](../../crates/operations/src/prepared_move.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 123 | `OperationsError::InvalidInput` | solid {} has missing entities | `invalid_input` | The source or arguments fail a request precondition. |
| 178 | `OperationsError::InvalidInput` | solid {} has missing entities | `invalid_input` | The source or arguments fail a request precondition. |
| 281 | `OperationsError::InvalidInput` | prepared face move is stale: solid {} changed since it was prepared | `invalid_input` | The source or arguments fail a request precondition. |
| 365 | `OperationsError::AmbiguousRimChamfer` | rim can be read as either chamfer or draft | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/push_pull/radial_clearance.rs](../../crates/operations/src/push_pull/radial_clearance.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 627 | `OperationsError::InvalidInput` | radial clearance requires a nonzero move direction | `invalid_input` | The source or arguments fail a request precondition. |

## [operations/src/push_pull/sphere_rim_resize.rs](../../crates/operations/src/push_pull/sphere_rim_resize.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 165 | `OffsetError::TopologyChange` | sphere-rimmed resize validation failed with {} error(s) | `unproven` | The attempted construction failed to establish a valid result. |
| 459 | `OffsetError::TopologyChange` | resized wall would reach the sphere support's silhouette | `limit / unproven` | An analytic sphere bound with a safety margin may reject a valid radius. |
| 488 | `OffsetError::TopologyChange` | swept region leaves a sphere support | `limit` | The sampled generator has no valid sphere intersection. |
| 524 | `OffsetError::TopologyChange` | resized wall collapses between its rims | `limit / unproven` | The first inter-rim refusal keeps its diagnostic; it is `limit` only when a refused azimuth's gap, recomputed in the wall frame (carrier translated to the wall origin first) as `c_t ± sqrt((R − s)(R + s))`, has opposite signs at the old and sampled radii, each clearing `2E + linear`, inside spheres certified to contain the swept annulus. `E` is the forward rounding bound of that arithmetic (`γ_n = nu/(1 − nu)` per chained rounding; `E_D = E_m(|q| + E_q) + |m|E_q + γ_1|D̂| + 3.2η·R²` on `D̂ = fl(m·q)`, `m = R − ŝ`, `q = R + ŝ`, η the frame's orthonormality defect; `min(E_D/√D̂, √E_D)` through the root; floor stations divide by `n·a` bounded from zero), so roundoff such as the `R² − ρ²` cancellation on large spheres, clearance-margin overlap and exact contact stay `unproven`. |
| 546 | `OffsetError::TopologyChange` | resized wall sweeps across a source edge outside its boundary | `unproven` | A sample and its widened spacing margin enter the swept enclosure. |
| 873 | `OperationsError::EditRefused` | swept sleeve leaves a sphere support | `limit` | The guard detects the limit directly. |
| 898 | `OffsetError::TopologyChange` | copied solid lost a wall boundary edge | `unproven` | The attempted construction failed to establish a valid result. |
| 908 | `OffsetError::TopologyChange` | copied solid lost a wall boundary vertex | `unproven` | The attempted construction failed to establish a valid result. |
| 917 | `OffsetError::TopologyChange` | copied solid lost the selected wall | `unproven` | The attempted construction failed to establish a valid result. |
| 961 | `OffsetError::TopologyChange` | wall vertex is unavailable | `unproven` | The required entity or support could not be recovered. |
| 975 | `OffsetError::TopologyChange` | rim vertex leaves its sphere support | `limit` | The selected cylinder generator no longer intersects the supporting sphere. |
| 994 | `OffsetError::TopologyChange` | disk rim is not a circle | `unsupported` | This geometry or selection is outside the implemented route. |
| 1020 | `OffsetError::TopologyChange` | coaxial rim is not a circle | `unsupported` | This geometry or selection is outside the implemented route. |
| 1030 | `OffsetError::TopologyChange` | rim leaves its sphere support | `limit` | The selected cylinder generator no longer intersects the supporting sphere. |
| 1088 | `OffsetError::TopologyChange` | copied solid lost a rim support | `unproven` | The attempted construction failed to establish a valid result. |
| 1129 | `OffsetError::TopologyChange` | rebuilt rim is off its carriers by {:.3e} | `unproven` | The reconstructed curve exceeds the incidence residual allowed on its carriers. |
| 1162 | `OffsetError::TopologyChange` | rim leaves its sphere support | `limit` | The selected cylinder generator no longer intersects the supporting sphere. |
| 1194 | `OffsetError::TopologyChange` | re-intersected rim fit deviates by {worst:.3e} | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/push_pull.rs](../../crates/operations/src/push_pull.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 265 | `OperationsError::AmbiguousRimChamfer` | rim can be read as either chamfer or draft | `unproven` | The attempted construction failed to establish a valid result. |
| 275 | `OffsetError::UnsupportedMoveFace` (`cylindrical_move_classification_changed`) | cylindrical move classification changed before replacement | `unproven` | The attempted construction failed to establish a valid result. |
| 300 | `OffsetError::TopologyChange` | radial move changed entity counts from {source_counts:?} to {result_counts:?} (F, E, V) | `unproven` | The attempted construction failed to establish a valid result. |
| 373 | `OffsetError::TopologyChange` | support intersection or parameter authority did not certify the rebuilt boundary | `unproven` | The attempted construction failed to establish a valid result. |
| 394 | `OffsetError::TopologyChange` | strict validation failed with {} error(s): {summary} | `unproven` | The proposed result failed strict validation. |
| 422 | `OperationsError::EditRefused` | {what} left an open shell: {error} | `unproven` | The attempted result failed shell closure. |
| 522 | `OperationsError::AmbiguousRimChamfer` | rim can be read as either chamfer or draft | `unproven` | The attempted construction failed to establish a valid result. |
| 583 | `OffsetError::TopologyChange` | volume is {actual}, expected {expected} | `unproven` | The attempted construction failed to establish a valid result. |
| 628 | `OffsetError::TopologyChange` | move-face construction map is not total and one-to-one | `unproven` | The attempted construction failed to establish a valid result. |
| 663 | `OffsetError::FaceNotInSolid` | face {face:?} is not part of solid {solid:?} | `invalid_input` | The source or arguments fail a request precondition. |
| 677 | `OffsetError::InvalidInput` | move-face distance must be non-zero and finite | `invalid_input` | The source or arguments fail a request precondition. |
| 686 | `OffsetError::FaceNotInSolid` | face {face:?} is not part of solid {solid:?} | `invalid_input` | The source or arguments fail a request precondition. |
| 689 | `OffsetError::InvalidInput` | move-face selection contains face {} more than once | `invalid_input` | The source or arguments fail a request precondition. |
| 699 | `OffsetError::MoveGroupMismatch` | a radial move requires exactly one cylindrical bore face | `unsupported` | This geometry or selection is outside the implemented route. |
| 707 | `OffsetError::UnsupportedMoveFace` (`radial_move_outward_wall`) | radial move supports an outward wall only as a full turn between two circles on planes square to its axis | `unsupported` | A full-turn boss wall moves to radius `r + distance`; a partial, trimmed or cross-drilled outward wall is outside the implemented route. |
| 716 | `OffsetError::UnsupportedMoveFace` (`bore_inner_trim`) | a moved bore wall cannot carry inner trim wires | `unsupported` | This geometry or selection is outside the implemented route. |
| 728 | `OffsetError::TopologyChange` | radial move collapses the {bore or boss}: radius {} {- or +} distance {distance} <= {} | `limit / unproven` | A nonpositive radius collapses the bore or boss. A positive radius inside the tolerance is unproven. |
| 765 | `OffsetError::TopologyChange` | bore boundary edge has no solid adjacency record | `invalid_input` | The source or arguments fail a request precondition. |
| 773 | `OffsetError::TopologyChange` | bore boundary edge has {} face uses, expected 2 | `invalid_input` | The source or arguments fail a request precondition. |
| 792 | `OffsetError::TopologyChange` | bore rim does not identify a distinct support face | `invalid_input` | The source or arguments fail a request precondition. |
| 800 | `OffsetError::UnsupportedMoveFace` (`unsupported_neighbor`) | face bounds cylindrical bore rim edge {} | `unsupported` | This geometry or selection is outside the implemented route. |
| 813 | `OffsetError::UnsupportedMoveFace` (`bore_support_alignment`) | bore support plane is not perpendicular to the cylinder axis | `unsupported` | This geometry or selection is outside the implemented route. |
| 825 | `OffsetError::UnsupportedMoveFace` (`bore_rim_curve`) | bore rim edge {} is not an exact circle | `unsupported` | This geometry or selection is outside the implemented route. |
| 837 | `OffsetError::UnsupportedMoveFace` (`bore_rim_count`) | bore wall has {rim_count} supported circular rims, expected 2 | `unsupported` | This geometry or selection is outside the implemented route. |
| 1254 | `OffsetError::TopologyChange` | no rebuilt face to check for offset clearance | `unproven` | The attempted construction failed to establish a valid result. |
| 1274 | `OffsetError::TopologyChange` | re-limited face reaches nonadjacent face {} before completing the move | `unproven` | The widening-cap sweep certificate cannot establish clearance. |
| 1351 | `OffsetError::TopologyChange` | swept face reaches nonadjacent face {} before completing the move | `unproven` | A swept bound overlaps and the clearance exemptions do not establish a separation. One face's move is still built when separating planes prove its sweep clear (`push_pull/hull_sweep.rs`). The plain `move_faces` also builds a move that ends flush with the face it reaches, within `1e-7` (`push_pull/move_boolean/flush.rs`); past it, with anything in the way, and on every route that returns a history, the refusal stands. |
| 1366 | `OffsetError::TopologyChange` | swept face reaches nonadjacent face {} before completing the move (it moves with the selection) | `unproven` | A swept bound overlaps and the clearance exemptions do not establish a separation. |
| 1446 | `OperationsError::InvalidInput` | push/pull distance must be finite, got {distance} | `invalid_input` | The source or arguments fail a request precondition. |
| 1451 | `OperationsError::InvalidInput` | push/pull distance must be non-zero, got {distance} | `invalid_input` | The source or arguments fail a request precondition. |
| 1466 | `OperationsError::InvalidInput` | push/pull requires a planar face, face {} is {} | `invalid_input` | The source or arguments fail a request precondition. |
| 1577 | `OperationsError::EditRefused` | push/pull distance {distance} would collapse cylinder height {height} | `limit / unproven` | Nonpositive height collapses the cylinder. A positive height inside the margin cannot be certified. |
| 1709 | `OperationsError::ExactOnlyUnattainable` | exact-only policy rejects the approximate result | `unsupported` | This geometry or selection is outside the implemented route. |
| 1760 | `OperationsError::EditRefused` | copied solid lost cylindrical face {} | `unproven` | The attempted construction failed to establish a valid result. |
| 1766 | `OperationsError::EditRefused` | copied cylindrical face {local_face_index} is unavailable | `unproven` | The required entity or support could not be recovered. |
| 1783 | `OperationsError::InvalidInput` | cylinder radius must be positive, got {radius} | `invalid_input` | A nonfinite or nonpositive radius is malformed input, on the variant native callers already match. |
| 1788 | `OperationsError::EditRefused` | cylinder radius must be positive, got {radius} | `unproven` | A positive radius inside the linear tolerance is below the qualification tolerance. |
| 1811 | `OperationsError::InvalidInput` | resize requires a cylindrical face, face {} is {} | `invalid_input` | The source or arguments fail a request precondition. |
| 1821 | `OperationsError::InvalidInput` | cylinder radius is already {} | `invalid_input` | The source or arguments fail a request precondition. |
| 1850 | `OffsetError::UnsupportedMoveFace` (`partial_reversed_wall`) | cylinder / partial-cylinder resize currently requires an outward wall with radial planar sides | `unsupported` | This geometry or selection is outside the implemented route. |
| 1935 | `OperationsError::EditRefused` | cylindrical resize copy lost its selected face | `unproven` | The attempted construction failed to establish a valid result. |
| 1965 | `OperationsError::EditRefused` | cylindrical resize history names a boundary outside its copied source | `unproven` | The attempted construction failed to establish a valid result. |
| 1983 | `OperationsError::EditRefused` | cylindrical resize history names a face outside its copied source | `unproven` | The attempted construction failed to establish a valid result. |
| 2133 | `OperationsError::EditRefused` | partial-cylinder side supports must be planar | `unsupported` | This geometry or selection is outside the implemented route. |
| 2148 | `OperationsError::EditRefused` | partial-cylinder side plane must be parallel to the axis and cut the wall at both radii | `unproven` | The attempted construction failed to establish a valid result. |
| 2157 | `OperationsError::EditRefused` | partial-cylinder side plane is tangent to the wall | `unproven` | The attempted construction failed to establish a valid result. |
| 2187 | `OperationsError::EditRefused` | partial-cylinder footprint requires axial side lines | `unsupported` | This geometry or selection is outside the implemented route. |
| 2199 | `OperationsError::EditRefused` | partial-cylinder footprint requires trimmed rims | `unproven` | The attempted construction failed to establish a valid result. |
| 2220 | `OperationsError::EditRefused` | partial-cylinder footprint requires line and circle edges | `unsupported` | This geometry or selection is outside the implemented route. |
| 2235 | `OperationsError::EditRefused` | partial-cylinder wall has no footprint | `unproven` | The attempted construction failed to establish a valid result. |
| 2256 | `OffsetError::UnsupportedMoveFace` (`partial_reversed_wall`) | cylinder / partial-cylinder resize currently requires an outward wall with radial planar sides | `unsupported` | This geometry or selection is outside the implemented route. |
| 2321 | `OperationsError::InvalidInput` | resize requires a cylindrical face, face {} is {} | `invalid_input` | The source or arguments fail a request precondition. |
| 2334 | `OperationsError::InvalidInput` | cylinder radius is already {old_radius} | `invalid_input` | The source or arguments fail a request precondition. |
| 2350 | `OperationsError::InvalidInput` | cylindrical face {} has no axial extent | `invalid_input` | The source or arguments fail a request precondition. |
| 3037 | `OperationsError::EditRefused` | cylindrical resize left the old radius {old_radius} over the edited span | `unproven` | The attempted construction failed to establish a valid result. |
| 3061 | `OperationsError::EditRefused` | cylindrical resize did not preserve an analytic radius {new_radius} wall over height {height}; coaxial spans: {requested:?}; cylinders: {seen:?} | `unproven` | The attempted construction failed to establish a valid result. |
| 3208 | `OperationsError::EditRefused` | cylindrical resize produced an ambiguous shell orientation defect | `unproven` | The attempted construction failed to establish a valid result. |
| 3221 | `OperationsError::EditRefused` | cylindrical resize lost a rim during orientation repair | `unproven` | The attempted construction failed to establish a valid result. |
| 3234 | `OperationsError::EditRefused` | cylindrical resize left {} shell orientation issue(s) | `unproven` | The attempted construction failed to establish a valid result. |
| 3284 | `OperationsError::EditRefused` | {what} produced volume {actual}, expected {expected} | `unproven` | The attempted construction failed to establish a valid result. |
| 3359 | `OperationsError::InvalidInput` | face {} is not part of solid {} | `invalid_input` | The source or arguments fail a request precondition. |
| 3396 | `OperationsError::EditRefused` | {what} left an open shell: {} / ; | `unproven` | The attempted result failed shell closure. |
| 3432 | `OperationsError::InvalidInput` | cylindrical face {} has no vertices | `invalid_input` | The source or arguments fail a request precondition. |
| 3465 | `OperationsError::EditRefused` | cylindrical face {} has no seam direction | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/remove_blends.rs](../../crates/operations/src/remove_blends.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 161 | `ResizeBlendError::InvalidInput` | at least one blend seed is required | `invalid_input` | An empty selection fails the native remove-blend precondition. The journaled batch result carries that verdict. |

## [operations/src/replace_surface.rs](../../crates/operations/src/replace_surface.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 66 | `OffsetError::TopologyChange` | replace-surface validation failed with {} error(s) | `unproven` | The attempted construction failed to establish a valid result. |
| 218 | `OffsetError::TopologyChange` | result edge has no trim authority: {error} | `unproven` | The attempted construction failed to establish a valid result. |

## [operations/src/resize_blend/axial_clearance.rs](../../crates/operations/src/resize_blend/axial_clearance.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 46 | `OffsetError::TopologyChange` | moving blend reaches fixed rim face {} before completing the move | `limit / unproven` | Exact axial gaps prove contact at the gap. Curve hulls and margin-only overlap give an unproven refusal. |

## [operations/src/resize_blend/axial_rim_join.rs](../../crates/operations/src/resize_blend/axial_rim_join.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 62 | `ResizeBlendError::ReconstructionFailed` | translation lost a required cap face | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 117 | `ResizeBlendError::ReconstructionFailed` | restored shoulder changed carrier | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 120 | `ResizeBlendError::ReconstructionFailed` | restored cap changed carrier | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 196 | `ResizeBlendError::ReconstructionFailed` | cap reconstruction has inconsistent volume change | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 216 | `ResizeBlendError::ReconstructionFailed` | cap reconstruction omitted face origins | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 227 | `ResizeBlendError::ReconstructionFailed` | cap origin is outside the translated source | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 318 | `ResizeBlendError::ReconstructionFailed` | cap reconstruction requires one reached fixed rim | `unsupported` | The reconstruction has no route for this input pattern. |
| 324 | `ResizeBlendError::ReconstructionFailed` | fixed rim is not toroidal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 341 | `ResizeBlendError::ReconstructionFailed` | fixed rim does not have one parallel planar cap | `unsupported` | The reconstruction has no route for this input pattern. |
| 349 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 419 | `ResizeBlendError::ReconstructionFailed` | joined cap edits require one planar shoulder | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 425 | `ResizeBlendError::ReconstructionFailed` | selected shoulder is outside the source | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 430 | `ResizeBlendError::ReconstructionFailed` | joined shoulder must be planar | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 449 | `ResizeBlendError::ReconstructionFailed` | selected shoulder has no qualified section radius | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 453 | `ResizeBlendError::ReconstructionFailed` | selected shoulder has mixed or unsupported section radii | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 485 | `ResizeBlendError::ReconstructionFailed` | joined shoulder levels require planes | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 541 | `ResizeBlendError::ReconstructionFailed` | joined shoulder does not have one qualified cap group | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 584 | `ResizeBlendError::ReconstructionFailed` | joined shoulder {current:?} reaches unqualified support {face:?} across {edge:?}; radius {:?}; tangency {:?} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 623 | `ResizeBlendError::ReconstructionFailed` | moving shoulder has a fixed non-invariant boundary | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 636 | `ResizeBlendError::ReconstructionFailed` | moving shoulder would stretch a retained curved boundary | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 646 | `ResizeBlendError::ReconstructionFailed` | joined shoulder would pass its cap's plane | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 736 | `ResizeBlendError::ReconstructionFailed` | descending cap reconstruction requires one planar cap | `unsupported` | The reconstruction has no route for this input pattern. |
| 743 | `ResizeBlendError::ReconstructionFailed` | descending cap is outside the source | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 748 | `ResizeBlendError::ReconstructionFailed` | descending cap must be planar | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 774 | `ResizeBlendError::ReconstructionFailed` | descending cap band is outside the axial circular-section family | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 777 | `ResizeBlendError::ReconstructionFailed` | descending cap bands have mixed radii | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 780 | `ResizeBlendError::ReconstructionFailed` | descending cap has no rim | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 804 | `ResizeBlendError::ReconstructionFailed` | descending cap reconstruction requires its rim to reach fixed partial blends | `unsupported` | The reconstruction has no route for this input pattern. |
| 811 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 816 | `ResizeBlendError::ReconstructionFailed` | descending cap translates faces outside its band group | `unproven` | The local reconstruction or its postcondition could not certify the result. |

## [operations/src/resize_blend/fillet_reorder.rs](../../crates/operations/src/resize_blend/fillet_reorder.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 175 | `ResizeBlendError::ReconstructionFailed` | fillet stage did not report construction face origins | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 310 | `ResizeBlendError::ReconstructionFailed` | rebuilt blend supports {} and {} share {} sharp edges; expected {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |

## [operations/src/resize_blend/radial_resize/profile.rs](../../crates/operations/src/resize_blend/radial_resize/profile.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 181 | `ResizeBlendError::ReconstructionFailed` | radial profile rim: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 201 | `ResizeBlendError::ReconstructionFailed` | radial profile seam: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 268 | `ResizeBlendError::ReconstructionFailed` | radial resize collapses a meridian segment | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 317 | `ResizeBlendError::ReconstructionFailed` | radial adjacency lost its edge | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 330 | `ResizeBlendError::ReconstructionFailed` | radial resize intersects nonincident meridian boundaries {first} and {second} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 338 | `ResizeBlendError::ReconstructionFailed` | radial profile has no positive finite volume | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 352 | `ResizeBlendError::ReconstructionFailed` | radial resize volume {actual} differs from exact meridian integral {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 370 | `ResizeBlendError::ReconstructionFailed` | radial profile has no construction source | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 374 | `ResizeBlendError::ReconstructionFailed` | radial profile has no construction successor | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 377 | `ResizeBlendError::ReconstructionFailed` | radial resize reverses a meridian segment | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 381 | `ResizeBlendError::ReconstructionFailed` | radial profile construction map is incomplete | `unproven` | The local reconstruction or its postcondition could not certify the result. |

## [operations/src/resize_blend/radial_resize.rs](../../crates/operations/src/resize_blend/radial_resize.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 121 | `ResizeBlendError::ReconstructionFailed` | radial band has no other support | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 134 | `ResizeBlendError::ReconstructionFailed` | radial resize collapses a torus ring | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 174 | `ResizeBlendError::ReconstructionFailed` | radial result lost its meridian profile | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 189 | `ResizeBlendError::ReconstructionFailed` | radial strip failed validation: {:?} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 237 | `ResizeBlendError::ReconstructionFailed` | radial band requires circular rims and meridian seam | `unsupported` | The reconstruction has no route for this input pattern. |
| 252 | `ResizeBlendError::ReconstructionFailed` | radial meridian seam has no radial center | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 262 | `ResizeBlendError::ReconstructionFailed` | radial rim has no parameter authority: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 269 | `ResizeBlendError::ReconstructionFailed` | radial rim transports disagree at a shared vertex | `unproven` | The local reconstruction or its postcondition could not certify the result. |

## [operations/src/resize_blend/rim_chamfer.rs](../../crates/operations/src/resize_blend/rim_chamfer.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 138 | `ResizeBlendError::ReconstructionFailed` | rim chamfer has {} faces, above the carry limit of {MAX_BAND_FACES} | `unproven` | The local reconstruction or its postcondition could not certify the result. |

## [operations/src/resize_blend/sphere_seam.rs](../../crates/operations/src/resize_blend/sphere_seam.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 552 | `ResizeBlendError::ReconstructionFailed` | seam band contact has no normal angle | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 584 | `ResizeBlendError::ReconstructionFailed` | seam band contact does not run once around the wall axis | `unsupported` | The reconstruction has no route for this input pattern. |
| 607 | `ResizeBlendError::ReconstructionFailed` | cylinder/sphere reconstruction does not edit cavity shells | `unsupported` | The reconstruction has no route for this input pattern. |
| 612 | `ResizeBlendError::ReconstructionFailed` | cylinder/sphere reconstruction requires exactly two supports | `unsupported` | The reconstruction has no route for this input pattern. |
| 625 | `ResizeBlendError::ReconstructionFailed` | support classification changed during heal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 628 | `ResizeBlendError::ReconstructionFailed` | cylinder support has a degenerate axis | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 637 | `ResizeBlendError::ReconstructionFailed` | face {} was not copied | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 665 | `ResizeBlendError::ReconstructionFailed` | closed seam band needs one contact on each support; found {} and {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 672 | `ResizeBlendError::ReconstructionFailed` | cylinder/sphere support contacts are not full closed loops | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 678 | `ResizeBlendError::ReconstructionFailed` | sphere contact straddles the sphere's silhouette | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 684 | `ResizeBlendError::ReconstructionFailed` | sphere contact loop contains more than the band contact edge | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 702 | `ResizeBlendError::ReconstructionFailed` | a seam band contact vertex is shared outside the band | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 711 | `ResizeBlendError::ReconstructionFailed` | closed cylinder support has {} seam edges on the band contact; exactly one is required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 720 | `ResizeBlendError::ReconstructionFailed` | cylinder seam is not on the wall boundary | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 726 | `ResizeBlendError::ReconstructionFailed` | wall seam azimuth leaves the sphere silhouette | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 740 | `ResizeBlendError::ReconstructionFailed` | invalid sharp seam direction: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 747 | `ResizeBlendError::ReconstructionFailed` | sharp circle construction failed: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 761 | `ResizeBlendError::ReconstructionFailed` | sharp seam leaves the sphere silhouette | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 949 | `ResizeBlendError::ReconstructionFailed` | resized solid has {} walls on the source axis at radius {radius} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 979 | `ResizeBlendError::ReconstructionFailed` | resized wall meets {} faces of its sphere support; exactly one is required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1019 | `OperationsError::InvalidInput` | cylinder radius must be positive, got {new_radius} | `invalid_input` | A nonpositive finite radius is a size limit. Nonfinite input is malformed, and a small positive radius is below the qualification tolerance. |
| 1024 | `OperationsError::InvalidInput` | face {} is not part of solid {} | `invalid_input` | The source or arguments fail a request precondition. |
| 1037 | `OperationsError::ExactOnlyUnattainable` | exact-only policy rejects the approximate result | `unsupported` | This geometry or selection is outside the implemented route. |
| 1055 | `ResizeBlendError::ReconstructionFailed` | seam band supports changed during the edit | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1071 | `ResizeBlendError::ReconstructionFailed` | removing the seam band did not change the volume | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1079 | `ResizeBlendError::ReconstructionFailed` | sharp seam reconstruction lost the wall | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1091 | `OperationsError::PartialResult` | seam re-blend | `unproven` | The attempted construction failed to establish a valid result. |
| 1108 | `OperationsError::ExactOnlyUnattainable` | exact-only policy rejects the approximate result | `unsupported` | This geometry or selection is outside the implemented route. |
| 1115 | `ResizeBlendError::ReconstructionFailed` | the rebuilt seam blend is not a recognized rolling-ball band | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1118 | `ResizeBlendError::ReconstructionFailed` | rebuilt seam blend measures radius {} mm; the source band is {radius} mm | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1144 | `ResizeBlendError::ReconstructionFailed` | rebuilt seam blend deviates {result:.3e} mm from its rolling-ball envelope with a {result_angle:.3e} rad contact angle; the source band measures {source:.3e} mm and {source_angle:.3e} rad | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1161 | `OperationsError::ExactOnlyUnattainable` | exact-only policy rejects the approximate result | `unsupported` | This geometry or selection is outside the implemented route. |
| 1173 | `ResizeBlendError::ReconstructionFailed` | rebuilt seam blend changes the volume by {result_effect}; the source band changed it by {source_effect} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1179 | `ResizeBlendError::ReconstructionFailed` | seam re-blend changed (faces, edges, vertices) from {source_counts:?} to {final_counts:?} | `unproven` | The local reconstruction or its postcondition could not certify the result. |

## [operations/src/resize_blend.rs](../../crates/operations/src/resize_blend.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 225 | `ResizeBlendError::ReconstructionFailed` | journaled resize requires one cylindrical band, two planar supports and a zero or supported positive radius | `invalid_input / unsupported` | A negative or nonfinite target radius is malformed. The remaining cases are outside the scope of journaled reconstruction. |
| 263 | `ResizeBlendError::ReconstructionFailed` | resized band has no unique construction successor | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 279 | `ResizeBlendError::ReconstructionFailed` | resized band does not have total one-to-one face history | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 294 | `ResizeBlendError::ReconstructionFailed` | resized band has ambiguous face history | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 297 | `ResizeBlendError::ReconstructionFailed` | resized band has ambiguous boundary history | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 319 | `ResizeBlendError::InvalidInput` | expected_radius must be finite and positive | `invalid_input` | The source or arguments fail a request precondition. |
| 322 | `ResizeBlendError::InvalidInput` | blend face is not part of the input solid | `invalid_input` | The source or arguments fail a request precondition. |
| 325 | `ResizeBlendError::RadiusMismatch` | expected radius {expected} mm, but the exact band radius is {actual} mm | `invalid_input` | The source or arguments fail a request precondition. |
| 338 | `ResizeBlendError::ReconstructionFailed` | blend removal has no construction boundary history | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 351 | `ResizeBlendError::ReconstructionFailed` | blend removal has incomplete surviving face history | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 381 | `ResizeBlendError::ReconstructionFailed` | blend removal has incomplete or ambiguous boundary history | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 402 | `ResizeBlendError::InvalidInput` | expected_radius must be finite and positive | `invalid_input` | The source or arguments fail a request precondition. |
| 405 | `ResizeBlendError::InvalidInput` | new_radius must be finite and non-negative | `invalid_input` | The source or arguments fail a request precondition. |
| 408 | `ResizeBlendError::InvalidInput` | face {} is not part of solid {} | `invalid_input` | The source or arguments fail a request precondition. |
| 418 | `ResizeBlendError::RadiusMismatch` | expected radius {expected} mm, but the exact band radius is {actual} mm | `invalid_input` | The source or arguments fail a request precondition. |
| 496 | `ResizeBlendError::ReconstructionFailed` | delete-face selection must contain exactly the complete analytic blend band | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 530 | `ResizeBlendError::ReconstructionFailed` | delete-face selection must contain exactly the complete analytic blend band | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 565 | `ResizeBlendError::UnsupportedSupportPair` | unsupported analytic support pair {first} x {second} | `unsupported` | This geometry or selection is outside the implemented route. |
| 571 | `ResizeBlendError::ReconstructionFailed` | blend region has unsupported support surfaces {support_types:?}; expected all planes or one supported analytic pair | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 592 | `OperationsError::PartialResult` | resize blend | `unproven` | The attempted construction failed to establish a valid result. |
| 607 | `ResizeBlendError::RadiusTooLarge` | radius {radius} mm does not fit on the recovered sharp feature | `limit / unproven` | Carry the fillet verdict through the legacy radius code. A cap radius still positive inside the clearance margin is unproven. |
| 615 | `ResizeBlendError::RadiusTooLarge` | radius {radius} mm does not fit on the recovered sharp feature | `unproven` | The attempted construction failed to establish a valid result. |
| 621 | `ResizeBlendError::ReconstructionFailed` | fillet reconstruction at {new_radius} mm failed: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 673 | `ResizeBlendError::ReconstructionFailed` | cylinder/cone torus major radius {major} does not prove either reconstruction branch around cylinder radius {cylinder} and blend radius {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 680 | `ResizeBlendError::InvalidInput` | underlying invalid input diagnostic | `invalid_input` | The source or arguments fail a request precondition. |
| 687 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 695 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unsupported` | The reconstruction has no route for this input pattern. |
| 888 | `ResizeBlendError::InvalidInput` | face {} is not part of solid {} | `invalid_input` | The source or arguments fail a request precondition. |
| 896 | `ResizeBlendError::BandNotAnalytic` | selected face is not an analytic torus/cylinder/sphere blend | `unsupported` | This geometry or selection is outside the implemented route. |
| 932 | `ResizeBlendError::ReconstructionFailed` | blend region has {} tangent support faces; at least two are required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 959 | `ResizeBlendError::BandTouchesFreeform` | blend band touches a freeform face | `unsupported` | This geometry or selection is outside the implemented route. |
| 1179 | `ResizeBlendError::ReconstructionFailed` | a resized wall's rim blend stopped qualifying after a removal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1197 | `ResizeBlendError::ReconstructionFailed` | removed {} rim blends from the resized wall; {band_count} were recognized | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1215 | `ResizeBlendError::ReconstructionFailed` | resized wall meets its cap along {} sharp edges; expected {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1240 | `ResizeBlendError::ReconstructionFailed` | blend-aware cylindrical resize changed (faces, edges, vertices) from {source_counts:?} to {final_counts:?} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1332 | `ResizeBlendError::ReconstructionFailed` | resized wall has a degenerate axis | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1351 | `ResizeBlendError::ReconstructionFailed` | resized solid has {} walls at radius {radius}; exactly one is required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1386 | `ResizeBlendError::ReconstructionFailed` | resized wall meets {} faces on its rim blend's cap plane; exactly one is required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1417 | `ResizeBlendError::InvalidInput` | recognized blend removal requires at least one face | `invalid_input` | The source or arguments fail a request precondition. |
| 1428 | `ResizeBlendError::InvalidInput` | recognized blend removal contains a face outside the input solid | `invalid_input` | The source or arguments fail a request precondition. |
| 1435 | `ResizeBlendError::ReconstructionFailed` | face {} is not constant-radius analytic blend geometry | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1444 | `ResizeBlendError::ReconstructionFailed` | recognized blend union has {} tangent supports; at least two are required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1451 | `ResizeBlendError::ReconstructionFailed` | mixed-radius recognized blend groups are not qualified | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1464 | `ResizeBlendError::ReconstructionFailed` | recognized blend union has no construction boundary history | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1513 | `ResizeBlendError::ReconstructionFailed` | remove/rebuild could not derive a removable incident blend region | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1531 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1585 | `ResizeBlendError::ReconstructionFailed` | remove/rebuild failed ({remove_rebuild}); exact prismatic blend translation failed ({translation}) | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1641 | `ResizeBlendError::ReconstructionFailed` | remove/rebuild could not derive a removable incident blend region | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1682 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1805 | `ResizeBlendError::ReconstructionFailed` | blend-aware planar move requires a prismatic sharp support neighborhood | `unsupported` | The reconstruction has no route for this input pattern. |
| 1895 | `ResizeBlendError::ReconstructionFailed` | blend reconstruction did not report construction face origins | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 1916 | `ResizeBlendError::ReconstructionFailed` | blend-aware planar move changed (faces, edges, vertices) from {source_counts:?} to {final_counts:?} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2119 | `ResizeBlendError::ReconstructionFailed` | boundary correspondence omitted a wire edge | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2309 | `OperationsError::AmbiguousRimChamfer` | rim can be read as either chamfer or draft | `unproven` | The attempted construction failed to establish a valid result. |
| 2310 | `OperationsError::Unsupported` | move_faces_multi | `unsupported` | This geometry or selection is outside the implemented route. |
| 2483 | `ResizeBlendError::ReconstructionFailed` | the cap's rim mixes a chamfer with sloped face {} that is not one ({reason}); the move cannot carry one and re-limit the other | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2500 | `ResizeBlendError::ReconstructionFailed` | no translation-dependent analytic blend region bounds the selected plane | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2533 | `ResizeBlendError::ReconstructionFailed` | blend face {} {NON_INVARIANT_SUPPORT} {} support face {} across edge {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2640 | `ResizeBlendError::ReconstructionFailed` | translated face {} has no image | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2863 | `ResizeBlendError::ReconstructionFailed` | face {} has an empty outer wire | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2881 | `OffsetError::InvalidInput` | move-face distance must be non-zero and finite | `invalid_input` | The source or arguments fail a request precondition. |
| 2938 | `OffsetError::TopologyChange` | line edge {} with one moving end would {reason}: a move of {distance} against a fixed-to-moving extent of {} | `limit` | The signed motion consumes or reverses the measured straight edge. |
| 2961 | `OffsetError::InvalidInput` | move-face requires at least one selected face | `invalid_input` | The source or arguments fail a request precondition. |
| 2969 | `OffsetError::FaceNotInSolid` | face {face:?} is not part of solid {solid:?} | `invalid_input` | The source or arguments fail a request precondition. |
| 2984 | `ResizeBlendError::ReconstructionFailed` | selected planar face has no effective normal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 2992 | `OffsetError::UnsupportedMoveFace` (`non_planar_selection`) | blend-aware translation requires planar selected faces | `unsupported` | This geometry or selection is outside the implemented route. |
| 3003 | `OffsetError::UnsupportedMoveFace` (`non_planar_selection`) | blend-aware translation requires planar selected faces | `unsupported` | This geometry or selection is outside the implemented route. |
| 3014 | `ResizeBlendError::ReconstructionFailed` | selected planar face has no effective normal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3020 | `OffsetError::MoveGroupMismatch` | selected faces are not coplanar with the same outward normal | `unsupported` | This geometry or selection is outside the implemented route. |
| 3214 | `ResizeBlendError::ReconstructionFailed` | blend translation copy has no image of edge {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3244 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3281 | `ResizeBlendError::ReconstructionFailed` | blend translation changed (faces, edges, vertices) from {source_counts:?} to {result_counts:?} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3379 | `ResizeBlendError::ReconstructionFailed` | blend-aware move changed volume by {volume_change}, inconsistent with distance {distance} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3404 | `ResizeBlendError::ReconstructionFailed` | translation-invariant blend move does not close: its mesh at deflection {deflection} has {} boundary and {} non-manifold edges | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3419 | `ResizeBlendError::ReconstructionFailed` | {label} face {} did not survive exact reconstruction | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3491 | `ResizeBlendError::ReconstructionFailed` | face {} disappeared without a construction record | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3595 | `ResizeBlendError::ReconstructionFailed` | blend support face {} did not survive exact reconstruction | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3601 | `ResizeBlendError::ReconstructionFailed` | blend support face {} did not survive exact reconstruction | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3625 | `ResizeBlendError::ReconstructionFailed` | sharp blend edge {} has {} adjacent faces; exactly two are required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3632 | `ResizeBlendError::ReconstructionFailed` | sharp blend edge {} is not bounded by the recognized supports | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3668 | `ResizeBlendError::ReconstructionFailed` | moved blend supports {} and {} share {} sharp edges; expected {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3692 | `ResizeBlendError::ReconstructionFailed` | {label} volume is {actual}, expected {expected} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3736 | `ResizeBlendError::ReconstructionFailed` | invalid plane normal: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3739 | `ResizeBlendError::ReconstructionFailed` | degenerate plane normal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3749 | `ResizeBlendError::ReconstructionFailed` | support face lost its plane | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3781 | `ResizeBlendError::ReconstructionFailed` | edge {} does not span the requested corners | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3880 | `ResizeBlendError::ReconstructionFailed` | split spring chain contains a non-line edge | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3890 | `ResizeBlendError::ReconstructionFailed` | exact reconstruction refused with the underlying explanation | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3954 | `ResizeBlendError::ReconstructionFailed` | degenerate spring chain: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3958 | `ResizeBlendError::ReconstructionFailed` | spring-chain proof lost its cylindrical band | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 3965 | `ResizeBlendError::ReconstructionFailed` | invalid blend cylinder axis: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4123 | `ResizeBlendError::ReconstructionFailed` | accepted surgical face did not survive exact copy | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4144 | `ResizeBlendError::ReconstructionFailed` | surgical boundary history lost its result | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4179 | `ResizeBlendError::ReconstructionFailed` | face {} was not copied | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4248 | `ResizeBlendError::ReconstructionFailed` | split spring chain terminals do not meet exactly one end contact | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4278 | `OperationsError::Unsupported` | unsupported configuration for the stated operation | `unsupported` | This geometry or selection is outside the implemented route. |
| 4324 | `OperationsError::Unsupported` | unsupported configuration for the stated operation | `unsupported` | This geometry or selection is outside the implemented route. |
| 4329 | `OperationsError::Unsupported` | unsupported configuration for the stated operation | `unsupported` | This geometry or selection is outside the implemented route. |
| 4344 | `ResizeBlendError::ReconstructionFailed` | compound R8 end needs exactly one R8 contact edge, found {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4352 | `ResizeBlendError::ReconstructionFailed` | compound R8 contact edge is a closed loop | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4376 | `ResizeBlendError::ReconstructionFailed` | compound R8 end needs exactly one oblique contact edge, found {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4384 | `ResizeBlendError::ReconstructionFailed` | compound oblique contact edge is a closed loop | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4392 | `ResizeBlendError::ReconstructionFailed` | compound contacts share no band vertex | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4396 | `ResizeBlendError::ReconstructionFailed` | compound R8 contact is degenerate | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4400 | `ResizeBlendError::ReconstructionFailed` | compound oblique contact is degenerate | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4402 | `ResizeBlendError::ReconstructionFailed` | compound end contacts share both band vertices | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4421 | `ResizeBlendError::ReconstructionFailed` | compound end spring incidence is not one spring at A, none at B | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4426 | `ResizeBlendError::ReconstructionFailed` | compound end spring incidence is not one spring at D | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4485 | `ResizeBlendError::ReconstructionFailed` | compound end needs exactly one kept R8/support generatrix at A, found {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4496 | `ResizeBlendError::ReconstructionFailed` | kept generatrix lost its support | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4514 | `ResizeBlendError::ReconstructionFailed` | compound end needs exactly one kept R8/oblique generatrix at B, found {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4532 | `ResizeBlendError::ReconstructionFailed` | compound end needs exactly one kept oblique/support line at D, found {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4543 | `ResizeBlendError::ReconstructionFailed` | compound end supports coincide | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4547 | `ResizeBlendError::ReconstructionFailed` | compound R8 face lost its cylinder | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4554 | `ResizeBlendError::ReconstructionFailed` | invalid R8 axis: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4559 | `ResizeBlendError::ReconstructionFailed` | degenerate {label}: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4561 | `ResizeBlendError::ReconstructionFailed` | {label} is not an R8 generatrix; the compound end is not transverse | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4570 | `ResizeBlendError::ReconstructionFailed` | {label} leaves the R8 carrier; the compound end is not exact | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4584 | `ResizeBlendError::ReconstructionFailed` | compound supports are parallel: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4590 | `ResizeBlendError::ReconstructionFailed` | degenerate kept generatrix: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4592 | `ResizeBlendError::ReconstructionFailed` | sharp line runs parallel to the kept generatrix | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4605 | `ResizeBlendError::ReconstructionFailed` | compound strip needs exactly one plane-capped end | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4611 | `ResizeBlendError::ReconstructionFailed` | compound west cap is parallel to the supports | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4616 | `ResizeBlendError::ReconstructionFailed` | sharp line misses the kept generatrix | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4623 | `ResizeBlendError::ReconstructionFailed` | sharp/generatrix solve is skewed; no exact piercing | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4632 | `ResizeBlendError::ReconstructionFailed` | sharp/R8 piercing misses the R8 carrier by {r8_residual:.3e} mm | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4643 | `ResizeBlendError::ReconstructionFailed` | degenerate oblique generatrix: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4645 | `ResizeBlendError::ReconstructionFailed` | kept R8/oblique generatrix runs parallel to the support plane | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4650 | `ResizeBlendError::ReconstructionFailed` | generatrix misses the support plane | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4663 | `ResizeBlendError::ReconstructionFailed` | recovered Q* misses {label} by {residual:.3e} mm | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4669 | `ResizeBlendError::ReconstructionFailed` | compound end corners coincide; the strip has no R8 boundary | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4676 | `ResizeBlendError::ReconstructionFailed` | support plane is not transverse to the R8 axis | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4694 | `ResizeBlendError::ReconstructionFailed` | kept line at D joins faces {:?}, not the oblique/support pair | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4744 | `ResizeBlendError::ReconstructionFailed` | compound end disappeared | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4812 | `ResizeBlendError::ReconstructionFailed` | compound end vertex {} maps to two corners | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4911 | `OperationsError::Unsupported` | wound-neighbor face {} is a {} surface; extending the shell to close the gap is only implemented for planar wound neighbors | `unsupported` | This geometry or selection is outside the implemented route. |
| 4949 | `ResizeBlendError::ReconstructionFailed` | wound vertex {} has no recovered corner | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4959 | `ResizeBlendError::ReconstructionFailed` | recovered corner has no vertex | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4967 | `ResizeBlendError::ReconstructionFailed` | recovered corner matches no end face | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4985 | `ResizeBlendError::ReconstructionFailed` | compound R8 face lost its cylinder | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4993 | `ResizeBlendError::ReconstructionFailed` | invalid R8 axis: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 4996 | `ResizeBlendError::ReconstructionFailed` | support plane is parallel to the R8 axis | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5006 | `ResizeBlendError::ReconstructionFailed` | R8 piercing coincides with the circle center | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5011 | `ResizeBlendError::ReconstructionFailed` | sharp circle failed: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5018 | `ResizeBlendError::ReconstructionFailed` | R8 boundary arc is antipodal; the minor arc is ambiguous | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5027 | `ResizeBlendError::ReconstructionFailed` | R8 boundary arc is antipodal; the minor arc is ambiguous | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5041 | `ResizeBlendError::ReconstructionFailed` | R8 boundary arc has no exportable domain: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5118 | `ResizeBlendError::ReconstructionFailed` | compound R8 arc missing | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5125 | `ResizeBlendError::ReconstructionFailed` | sharp chain has no far corner | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5163 | `ResizeBlendError::ReconstructionFailed` | compound R8 arc missing | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5179 | `ResizeBlendError::ReconstructionFailed` | compound R8 contact does not span P2 to Q* | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5256 | `ResizeBlendError::ReconstructionFailed` | invalid cylinder axis: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5303 | `ResizeBlendError::ReconstructionFailed` | rebuilt wires still reference superseded vertex {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5369 | `ResizeBlendError::ReconstructionFailed` | split spring lost compound end | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5408 | `ResizeBlendError::ReconstructionFailed` | rebuilt wires still reference superseded vertex {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5439 | `OperationsError::Unsupported` | blend end face {} is a {surface} surface; exact removal of a band ending on curved geometry needs a curved-carrier sharp termination (line-surface piercing plus curved wire re-cut), which is not implemented | `unsupported` | This geometry or selection is outside the implemented route. |
| 5496 | `ResizeBlendError::ReconstructionFailed` | planar support heal failed: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5507 | `ResizeBlendError::ReconstructionFailed` | support face {} was consumed by planar heal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5540 | `ResizeBlendError::ReconstructionFailed` | healed planar region produced {} sharp edges for {expected_edges} edge-band faces | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5551 | `ResizeBlendError::ReconstructionFailed` | setback cap face {} survived the planar support heal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5672 | `ResizeBlendError::ReconstructionFailed` | face {} lost contact edge {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5696 | `ResizeBlendError::ReconstructionFailed` | face {} lost wire {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5755 | `ResizeBlendError::ReconstructionFailed` | sharp circle seam has invalid tolerance {vertex_tolerance} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5770 | `ResizeBlendError::ReconstructionFailed` | sharp circle {label} misses its exact oracle by {residual} mm (tolerance {tolerance} mm) | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5785 | `ResizeBlendError::ReconstructionFailed` | sharp circle does not have an exportable full-turn domain: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5799 | `ResizeBlendError::ReconstructionFailed` | plane/cylinder reconstruction requires one closed analytic band face | `unsupported` | The reconstruction has no route for this input pattern. |
| 5804 | `ResizeBlendError::ReconstructionFailed` | plane/cylinder reconstruction does not edit cavity shells | `unsupported` | The reconstruction has no route for this input pattern. |
| 5847 | `ResizeBlendError::ReconstructionFailed` | support classification changed during heal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5861 | `ResizeBlendError::ReconstructionFailed` | face {} was not copied | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5872 | `ResizeBlendError::ReconstructionFailed` | closed rim needs one contact on each support; found {} and {} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5879 | `ResizeBlendError::ReconstructionFailed` | plane/cylinder support contacts are not full closed loops | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5886 | `ResizeBlendError::ReconstructionFailed` | plane contact loop contains more than the analytic rim edge | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5903 | `ResizeBlendError::ReconstructionFailed` | plane support lost its surface | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5915 | `ResizeBlendError::ReconstructionFailed` | cylinder support lost its surface | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5921 | `ResizeBlendError::ReconstructionFailed` | invalid cylinder axis: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5924 | `ResizeBlendError::ReconstructionFailed` | invalid plane normal: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5927 | `ResizeBlendError::UnsupportedSupportPair` | oblique-plane / cylinder | `unsupported` | This geometry or selection is outside the implemented route. |
| 5942 | `ResizeBlendError::ReconstructionFailed` | invalid cylinder seam: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5957 | `ResizeBlendError::ReconstructionFailed` | plane contact is not an exact circle | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5966 | `ResizeBlendError::ReconstructionFailed` | sharp circle construction failed: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 5993 | `ResizeBlendError::ReconstructionFailed` | closed cylinder support has {} seam edges on the band contact; exactly one is required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6004 | `ResizeBlendError::ReconstructionFailed` | cylinder seam does not terminate on the band contact | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6108 | `ResizeBlendError::ReconstructionFailed` | support face {} has band contacts on {} wires; exactly one is required | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6121 | `ResizeBlendError::ReconstructionFailed` | support face {} does not carry every band contact edge | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6146 | `ResizeBlendError::ReconstructionFailed` | periodic support has no opposite circular boundary | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6171 | `ResizeBlendError::ReconstructionFailed` | invalid periodic rim: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6209 | `ResizeBlendError::ReconstructionFailed` | support seams have no common analytic radial direction | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6234 | `ResizeBlendError::ReconstructionFailed` | opposite circular boundary cannot be ordered from the selected seam | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6243 | `ResizeBlendError::ReconstructionFailed` | opposite circular boundary is not one closed analytic cycle | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6257 | `ResizeBlendError::ReconstructionFailed` | support contact is empty | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6261 | `ResizeBlendError::ReconstructionFailed` | support contact is not circular | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6334 | `ResizeBlendError::ReconstructionFailed` | cylinder/cone reconstruction requires one closed analytic band face | `unsupported` | The reconstruction has no route for this input pattern. |
| 6339 | `ResizeBlendError::ReconstructionFailed` | cylinder/cone reconstruction does not edit cavity shells | `unsupported` | The reconstruction has no route for this input pattern. |
| 6375 | `ResizeBlendError::ReconstructionFailed` | support classification changed during heal | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6389 | `ResizeBlendError::ReconstructionFailed` | face {} was not copied | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6401 | `ResizeBlendError::ReconstructionFailed` | cylinder/cone band has no exact contact on one support | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6415 | `ResizeBlendError::ReconstructionFailed` | cylinder support lost its surface | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6426 | `ResizeBlendError::ReconstructionFailed` | cone support lost its surface | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6432 | `ResizeBlendError::ReconstructionFailed` | invalid cylinder axis: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6436 | `ResizeBlendError::ReconstructionFailed` | invalid cone axis: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6438 | `ResizeBlendError::UnsupportedSupportPair` | non-coaxial-cylinder / cone | `unsupported` | This geometry or selection is outside the implemented route. |
| 6452 | `ResizeBlendError::UnsupportedSupportPair` | non-coaxial-cylinder / cone | `unsupported` | This geometry or selection is outside the implemented route. |
| 6462 | `ResizeBlendError::ReconstructionFailed` | cone contact disappeared | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6466 | `ResizeBlendError::ReconstructionFailed` | cone contact lies at the cone apex | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6470 | `ResizeBlendError::ReconstructionFailed` | cone support has no radial slope | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6486 | `ResizeBlendError::ReconstructionFailed` | sharp circle failed: {error} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6598 | `ResizeBlendError::ReconstructionFailed` | {label} failed validation with {} error(s): {detail} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6612 | `ResizeBlendError::ReconstructionFailed` | resized blend encloses no positive volume | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6621 | `ResizeBlendError::ReconstructionFailed` | resized blend moved material to the opposite side of the sharp feature | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6631 | `ResizeBlendError::ReconstructionFailed` | shrinking the radius from {old_radius} to {new_radius} mm increased the blend's volume effect from {old_magnitude} to {new_magnitude} | `unproven` | The local reconstruction or its postcondition could not certify the result. |
| 6639 | `ResizeBlendError::ReconstructionFailed` | growing the radius from {old_radius} to {new_radius} mm decreased the blend's volume effect from {old_magnitude} to {new_magnitude} | `unproven` | The local reconstruction or its postcondition could not certify the result. |

## [operations/src/seam_relocation.rs](../../crates/operations/src/seam_relocation.rs)

| Line | Error variant | Message or payload | Kind | Evidence |
| ---: | --- | --- | --- | --- |
| 488 | `OperationsError::Math` | underlying circle parameter construction error | `unproven` | The replacement seam curve could not establish its parameter domain. |
