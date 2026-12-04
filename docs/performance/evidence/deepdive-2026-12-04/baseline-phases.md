# Baseline phase medians

Per-phase medians (ms) of the timed samples in the kickoff baseline run
(`scripts/performance/run.py`, source `a0640f4c`, warm-up samples excluded).

## `native_bool_fuse_50`

| Phase | Median ms |
| --- | ---: |
| kernel | 0.218 |
| serialization | 0.626 |
| setup | 0.551 |
| snapshot | 0.001 |
| teardown | 0.037 |
| validation | 0.034 |

## `native_bool_refused_50`

| Phase | Median ms |
| --- | ---: |
| kernel | 0.228 |
| serialization | 0.664 |
| setup | 0.572 |
| snapshot | 0.001 |
| teardown | 0.036 |
| validation | 0.029 |

## `wasm_bool_fuse_50`

| Phase | Median ms |
| --- | ---: |
| setup | 1.208 |
| snapshot | 0.003 |
| kernel | 0.110 |
| validation | 0.074 |
| serialization | 1.114 |
| teardown | 0.100 |

## `wasm_bool_refused_50`

| Phase | Median ms |
| --- | ---: |
| setup | 1.148 |
| snapshot | 0.002 |
| kernel | 0.516 |
| validation | 0.069 |
| serialization | 1.080 |
| teardown | 0.099 |

## `native_bool_fuse_200`

| Phase | Median ms |
| --- | ---: |
| kernel | 0.843 |
| serialization | 2.340 |
| setup | 2.199 |
| snapshot | 0.001 |
| teardown | 0.121 |
| validation | 0.035 |

## `native_bool_refused_200`

| Phase | Median ms |
| --- | ---: |
| kernel | 0.535 |
| serialization | 2.551 |
| setup | 2.508 |
| snapshot | 0.001 |
| teardown | 0.120 |
| validation | 0.030 |

## `wasm_bool_fuse_200`

| Phase | Median ms |
| --- | ---: |
| setup | 3.573 |
| snapshot | 0.003 |
| kernel | 0.216 |
| validation | 0.075 |
| serialization | 3.111 |
| teardown | 0.324 |

## `wasm_bool_refused_200`

| Phase | Median ms |
| --- | ---: |
| setup | 3.512 |
| snapshot | 0.003 |
| kernel | 0.526 |
| validation | 0.072 |
| serialization | 2.994 |
| teardown | 0.314 |

## `native_bool_fuse_400`

| Phase | Median ms |
| --- | ---: |
| kernel | 1.647 |
| serialization | 4.546 |
| setup | 5.161 |
| snapshot | 0.001 |
| teardown | 0.235 |
| validation | 0.036 |

## `native_bool_refused_400`

| Phase | Median ms |
| --- | ---: |
| kernel | 1.053 |
| serialization | 5.067 |
| setup | 5.080 |
| snapshot | 0.001 |
| teardown | 0.234 |
| validation | 0.031 |

## `wasm_bool_fuse_400`

| Phase | Median ms |
| --- | ---: |
| setup | 6.600 |
| snapshot | 0.005 |
| kernel | 0.464 |
| validation | 0.095 |
| serialization | 5.976 |
| teardown | 0.532 |

## `wasm_bool_refused_400`

| Phase | Median ms |
| --- | ---: |
| setup | 5.906 |
| snapshot | 0.005 |
| kernel | 0.695 |
| validation | 0.080 |
| serialization | 5.914 |
| teardown | 0.522 |

## `native_warm_measure`

| Phase | Median ms |
| --- | ---: |
| areas_cold | 16.260 |
| areas_warm | 0.003 |
| validate_cold | 296.272 |
| validate_copy | 4.025 |
| validate_warm | 1.502 |
| volume_cold | 142.710 |
| volume_warm | 0.000 |

## `native_warm_edit`

| Phase | Median ms |
| --- | ---: |
| mesh_cold | 64.869 |
| mesh_moved | 14.674 |
| mesh_warm | 13.066 |
| move | 309.060 |
| move_retick | 36.026 |
| recognize_moved | 15.807 |
| recognize_source | 78.409 |
| relations_moved | 17.303 |
| relations_source | 59.233 |
| validate_moved | 1.600 |

## `native_warm_cuts`

| Phase | Median ms |
| --- | ---: |
| cut_hole | 18.518 |
| cut_slot | 36.661 |
| cut_slot_repeat | 26.127 |

## `native_warm_plate_12`

| Phase | Median ms |
| --- | ---: |
| drill | 47.112 |
| slot_first | 27.576 |
| slots_rest | 136.346 |

## `wasm_warm_measure`

| Phase | Median ms |
| --- | ---: |
| validate_cold | 401.700 |
| validate_warm | 2.575 |
| validate_copy | 7.110 |
| areas_cold | 27.089 |
| areas_warm | 0.036 |
| volume_cold | 217.369 |
| volume_warm | 0.003 |

## `wasm_warm_edit`

| Phase | Median ms |
| --- | ---: |
| mesh_cold | 89.107 |
| mesh_warm | 17.954 |
| relations_source | 97.677 |
| recognize_source | 128.746 |
| move | 414.442 |
| move_retick | 35.489 |
| mesh_moved | 21.359 |
| relations_moved | 30.014 |
| recognize_moved | 27.387 |
| validate_moved | 2.624 |

## `wasm_warm_cuts`

| Phase | Median ms |
| --- | ---: |
| cut_slot | 60.352 |
| cut_hole | 31.327 |
| cut_slot_repeat | 42.826 |

## `wasm_warm_plate_12`

| Phase | Median ms |
| --- | ---: |
| drill | 59.005 |
| slot_first | 46.708 |
| slots_rest | 228.249 |

