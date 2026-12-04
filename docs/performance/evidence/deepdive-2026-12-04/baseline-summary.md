# Performance baseline

All selected correctness checks passed. Timings are diagnostic, not release gates.

| Case | Samples | Median ms | Min ms | Max ms |
| --- | ---: | ---: | ---: | ---: |
| native_validate | 15 | 292.9097 | 292.2298 | 301.4991 |
| native_mass_properties | 15 | 667.7851 | 666.6835 | 670.0018 |
| native_transform_direct_50 | 15 | 0.6562 | 0.6446 | 0.7478 |
| native_transform_direct_200 | 15 | 0.6516 | 0.6421 | 0.6929 |
| native_transform_direct_400 | 15 | 0.6576 | 0.6495 | 0.6691 |
| native_transform_batch_50 | 15 | 1.0272 | 1.0161 | 1.1328 |
| native_transform_batch_200 | 15 | 1.0316 | 1.0161 | 1.1909 |
| native_transform_batch_400 | 15 | 1.0330 | 1.0250 | 1.0701 |
| wasm_transform_direct_50 | 15 | 1.9262 | 1.5804 | 2.8983 |
| wasm_transform_direct_200 | 15 | 1.8184 | 1.5600 | 2.0285 |
| wasm_transform_direct_400 | 15 | 1.8593 | 1.5516 | 2.2538 |
| wasm_transform_batch_50 | 15 | 2.3135 | 2.1401 | 3.1371 |
| wasm_transform_batch_200 | 15 | 2.3060 | 1.9885 | 2.7367 |
| wasm_transform_batch_400 | 15 | 2.2459 | 1.9914 | 3.6452 |
| native_bool_fuse_50 | 15 | 0.9163 | 0.8939 | 1.1095 |
| native_bool_refused_50 | 15 | 0.9651 | 0.9354 | 0.9933 |
| wasm_bool_fuse_50 | 15 | 1.3975 | 1.2177 | 2.0455 |
| wasm_bool_refused_50 | 15 | 1.7705 | 1.5411 | 2.7012 |
| native_bool_fuse_200 | 15 | 3.2926 | 3.1613 | 3.6613 |
| native_bool_refused_200 | 15 | 3.2418 | 3.2237 | 3.5143 |
| wasm_bool_fuse_200 | 15 | 3.7480 | 3.4794 | 5.2653 |
| wasm_bool_refused_200 | 15 | 3.8992 | 3.7129 | 6.6064 |
| native_bool_fuse_400 | 15 | 6.3763 | 6.1555 | 6.5525 |
| native_bool_refused_400 | 15 | 6.3852 | 6.2348 | 6.5154 |
| wasm_bool_fuse_400 | 15 | 7.0723 | 6.6297 | 9.2436 |
| wasm_bool_refused_400 | 15 | 7.2438 | 6.8777 | 8.0903 |
| native_chain_128 | 15 | 0.0823 | 0.0818 | 0.1000 |
| native_chain_512 | 15 | 0.3879 | 0.3841 | 0.4034 |
| native_chain_2048 | 15 | 1.5745 | 1.5535 | 1.6965 |
| native_warm_measure | 15 | 460.8101 | 460.4852 | 461.3613 |
| native_warm_edit | 15 | 610.7459 | 608.5165 | 614.3990 |
| native_warm_cuts | 15 | 81.3794 | 81.2124 | 81.6732 |
| native_warm_plate_12 | 15 | 210.8312 | 201.6670 | 214.2914 |
| wasm_warm_measure | 15 | 655.6655 | 653.4287 | 661.2814 |
| wasm_warm_edit | 15 | 865.5454 | 859.4380 | 916.2736 |
| wasm_warm_cuts | 15 | 134.6065 | 133.2549 | 141.6967 |
| wasm_warm_plate_12 | 15 | 334.3174 | 331.2590 | 339.8576 |
