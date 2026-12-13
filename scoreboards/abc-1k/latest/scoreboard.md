# Remus gauntlet scoreboard

Models: 166 passed / 1000 total (16.60%).

| Stage | Passed | Failed | Pass rate |
| --- | ---: | ---: | ---: |
| read | 192 | 808 | 19.20% |
| validate | 192 | 808 | 19.20% |
| boolean | 167 | 833 | 16.70% |
| tessellate | 166 | 834 | 16.60% |
| round_trip | 166 | 834 | 16.60% |

## Boolean quality

- Exact: 653
- Approximate: 50

## Failure taxonomy

- `invalid_input`: 775
- `invalid_topology`: 8
- `resource_limit`: 11
- `tolerance_violation`: 1
- `unsupported`: 39

## First failure codes

- `boolean` / `operation_invalid_input`: 17
- `boolean` / `operation_invalid_topology`: 8
- `read` / `import_limit_exceeded`: 10
- `read` / `model_wall_clock_budget_exceeded`: 1
- `read` / `step_contains_no_solids`: 10
- `read` / `step_parse_error`: 748
- `read` / `unsupported_step_entity`: 39
- `tessellate` / `tessellation_not_watertight`: 1

## Import failure families (heuristic)

Triage hints only; these do not establish whether an input is valid.

- `resource_limit`: 11
- `endpoint_authority`: 39
- `unsupported_entity`: 39
- `no_solids`: 10
- `unknown`: 709
