---
row: B263
---
Metre scale ([#2142](https://github.com/esaueng/remus/issues/2142),
2026-12-04): the boss/bore probe classified its two points, set `1e-3` of
the smaller of radius and thread depth off the face, with an absolute `1e-6`
on-boundary band, so on a part modelled in metres (M6: points `5.4e-7` off)
both read as on the face and every thread refused with
`thread:not-a-boss-or-bore`. The band is now a tenth of the probe offset,
capped at the old `1e-6` so millimetre and larger parts pick exactly as
before (review: an uncapped band refused a face `8e-5` long and cut an
external thread inside a groove whose wall sat `2.5e-5` past the probe;
`short_faces_still_pick_boss_or_bore`, `a_wall_just_past_the_probe_still_refuses`).
Tests: `thread/tests.rs::m6_threads_are_scale_invariant` (the `iso_m6_*`
boss and bore at a thousandth of their size: same faces, volume times
`1e-9` to `1e-6`, valid and closed at a scaled deflection) and
`metre_scale_m6_threads_at_the_default_tolerance` (the issue's M6 × 20 at
the default tolerance against the millimetre body at the same fraction of
its pitch). A thousand times larger stays refused by design: the absolute
`DEFAULT_MAX_ENTITY_TOLERANCE` cap on stored edge tolerances.
