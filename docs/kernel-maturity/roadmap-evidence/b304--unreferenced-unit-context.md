---
row: B304
---
Unit conflicts (`nist_ftc_07_asme1_rd.stp`): contexts that disagree are compared again without the ones no entity references, so an unused millimetre context beside the inch geometry context no longer refuses the file; contexts in use that disagree are still refused, now naming both (`crates/io/tests/step_unit_contexts.rs`). The NIST AP203 file imports as one valid solid of 1 726 632 mm³, within 0.02% of its AP242 edition.
