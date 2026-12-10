# Disturbed Chain-Mass State-Dimension Crossover Report (`NX = 9 -> 27`)

Date: 2026-12-10

## Provenance & Fairness Contract

- `nmpc-bench`: `8a83fd7`
- `MiniSolver`: `e7b0c54` (`third_party/MiniSolver`)
- `acados`: `47b961b` (`/home/quyaonan/workspace/nmpc-bench/third_party/acados`)
- Horizon & discretization: `N = 40`, `dt = 0.2 s` (`Tf = 8.0 s`), `25` closed-loop disturbed steps/episode.
- Sample size: `2` warmup episodes (`50` untimed solves) + `10` measured episodes (`250` timed solves per row).
- Plant & disturbance parity: Every solver at a given `n_mass` starts from the exact same 5-step RK4 pulled-back initial state `x0` and experiences the exact same pre-sampled ellipsoid disturbance table and RK4 physical plant step.
- Compiler flags: Both MiniSolver (`c++`) and acados (`cc`) benchmark runners are compiled with `-O3 -DNDEBUG -march=native`.
- Binary `.text` footprint note: MiniSolver binaries are self-contained static headers (zero external solver `.so`). For `acados`, `Gen .text KiB` counts only the problem-specific `main` + `libacados_ocp_solver_*.so`; linking at runtime additionally requires `4481.2 KiB` of shared `.text` across `libacados.so` + `libhpipm.so` + `libblasfeo.so`.

## 1. Closed-Loop Latency & Control Quality (`NX = 9, 15, 21, 27`)

| `n_mass` (`NX`, `NU`, `NC`) | Solver Variant | Status / Success | Avg Iters | Median ms | P95 ms | P99 ms | Max ms | Min Wall Dist | Max Hard Viol | Final `||x-x_ref||_2` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` (`9`, `3`, `8`) | `minisolver_fused_custom` | 1.000 | 3.20 | 0.125 | 0.146 | 0.299 | 0.318 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_fused_eigen` | 1.000 | 3.20 | 0.124 | 0.151 | 0.305 | 0.329 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_unfused_custom` | 1.000 | 3.20 | 0.127 | 0.158 | 0.317 | 0.344 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_unfused_eigen` | 1.000 | 3.20 | 0.137 | 0.184 | 0.334 | 0.351 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `acados_erk4_balance` | 1.000 | 1.28 | 0.320 | 0.618 | 1.185 | 1.213 | 0.04666 | 0.00e+00 | 0.01035 |
| `3` (`9`, `3`, `8`) | `acados_erk4_speed` | 1.000 | 1.28 | 0.240 | 0.474 | 0.850 | 0.919 | 0.04665 | 0.00e+00 | 0.01036 |
| `3` (`9`, `3`, `8`) | `acados_irk_official` | 1.000 | 1.60 | 1.080 | 3.108 | 4.430 | 4.566 | 0.04615 | 0.00e+00 | 0.01042 |
| `4` (`15`, `3`, `9`) | `minisolver_fused_custom` | 1.000 | 3.28 | 0.322 | 0.436 | 0.797 | 0.800 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_fused_eigen` | 1.000 | 3.28 | 0.328 | 0.440 | 0.821 | 0.873 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_unfused_custom` | 1.000 | 3.28 | 0.252 | 0.334 | 0.621 | 0.676 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_unfused_eigen` | 1.000 | 3.28 | 0.271 | 0.362 | 0.665 | 0.675 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_erk4_balance` | 1.000 | 1.44 | 0.495 | 0.915 | 1.641 | 1.694 | 0.04001 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_erk4_speed` | 1.000 | 1.44 | 0.384 | 0.696 | 1.228 | 1.263 | 0.03998 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_irk_official` | 1.000 | 2.28 | 2.897 | 5.048 | 6.117 | 6.177 | 0.04293 | 0.00e+00 | 0.01415 |
| `5` (`21`, `3`, `10`) | `minisolver_fused_custom` | 1.000 | 3.52 | 0.649 | 1.250 | 1.812 | 1.831 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_fused_eigen` | 1.000 | 3.52 | 0.631 | 1.232 | 1.742 | 1.773 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_unfused_custom` | 1.000 | 3.52 | 0.729 | 1.406 | 2.026 | 2.040 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_unfused_eigen` | 1.000 | 3.52 | 0.401 | 0.763 | 1.074 | 1.080 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `acados_erk4_balance` | 1.000 | 1.40 | 0.737 | 1.478 | 2.060 | 2.094 | 0.00144 | 0.00e+00 | 0.02614 |
| `5` (`21`, `3`, `10`) | `acados_erk4_speed` | 1.000 | 1.40 | 0.593 | 1.164 | 1.491 | 1.532 | 0.00139 | 0.00e+00 | 0.02614 |
| `5` (`21`, `3`, `10`) | `acados_irk_official` | 1.000 | 2.48 | 4.610 | 8.374 | 9.905 | 9.939 | 0.01069 | 0.00e+00 | 0.02783 |
| `6` (`27`, `3`, `11`) | `minisolver_fused_custom` | 1.000 | 3.80 | 1.101 | 1.746 | 3.741 | 3.782 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_fused_eigen` | 1.000 | 3.80 | 1.068 | 1.712 | 3.640 | 3.655 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_unfused_custom` | 1.000 | 3.80 | 1.186 | 1.897 | 4.050 | 4.066 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_unfused_eigen` | 1.000 | 3.80 | 0.634 | 0.970 | 2.023 | 2.066 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `acados_erk4_balance` | 1.000 | 1.52 | 1.276 | 2.482 | 3.488 | 3.598 | -0.01432 | 0.00e+00 | 0.03070 |
| `6` (`27`, `3`, `11`) | `acados_erk4_speed` | 1.000 | 1.56 | 0.901 | 1.659 | 2.839 | 2.936 | -0.01433 | 0.00e+00 | 0.03072 |
| `6` (`27`, `3`, `11`) | `acados_irk_official` | 1.000 | 2.44 | 7.456 | 11.055 | 16.310 | 17.044 | -0.00603 | 0.00e+00 | 0.03162 |

## 2. Codegen Time, Generated Source Size, Compile Time & `.text` Footprint

| `n_mass` (`NX`) | Solver Variant | Matrix Backend | Codegen s | Generated Source KiB | C/C++ Compile s | Problem `.text` KiB | Total `.text` incl. Shared Runtime KiB |
|---|---|---|---:|---:|---:|---:|---:|
| `3` (`9`) | `minisolver_fused_custom` | `MiniMatrix` | 2.74 | 93.1 | 9.53 | 388.1 | 388.1 |
| `3` (`9`) | `minisolver_fused_eigen` | `Eigen` | 2.74 | 93.1 | 19.09 | 398.3 | 398.3 |
| `3` (`9`) | `minisolver_unfused_custom` | `MiniMatrix` | 2.26 | 65.0 | 9.49 | 367.1 | 367.1 |
| `3` (`9`) | `minisolver_unfused_eigen` | `Eigen` | 2.26 | 65.0 | 23.04 | 368.2 | 368.2 |
| `3` (`9`) | `acados_erk4_balance` | `BLASFEO` | 0.75 | 120.4 | 0.59 | 52.6 | 4533.9 |
| `3` (`9`) | `acados_erk4_speed` | `BLASFEO` | 0.68 | 119.4 | 0.63 | 52.5 | 4533.8 |
| `3` (`9`) | `acados_irk_official` | `BLASFEO` | 1.93 | 132.1 | 0.65 | 62.0 | 4543.2 |
| `4` (`15`) | `minisolver_fused_custom` | `MiniMatrix` | 7.37 | 236.9 | 14.18 | 629.2 | 629.2 |
| `4` (`15`) | `minisolver_fused_eigen` | `Eigen` | 7.37 | 236.9 | 22.46 | 592.9 | 592.9 |
| `4` (`15`) | `minisolver_unfused_custom` | `MiniMatrix` | 7.33 | 125.0 | 16.00 | 523.5 | 523.5 |
| `4` (`15`) | `minisolver_unfused_eigen` | `Eigen` | 7.33 | 125.0 | 17.11 | 467.1 | 467.1 |
| `4` (`15`) | `acados_erk4_balance` | `BLASFEO` | 0.68 | 147.9 | 0.57 | 66.1 | 4547.3 |
| `4` (`15`) | `acados_erk4_speed` | `BLASFEO` | 0.65 | 147.0 | 0.53 | 65.9 | 4547.1 |
| `4` (`15`) | `acados_irk_official` | `BLASFEO` | 0.65 | 148.8 | 0.51 | 71.7 | 4553.0 |
| `5` (`21`) | `minisolver_fused_custom` | `MiniMatrix` | 17.29 | 449.7 | 19.11 | 712.6 | 712.6 |
| `5` (`21`) | `minisolver_fused_eigen` | `Eigen` | 17.29 | 449.7 | 25.70 | 752.2 | 752.2 |
| `5` (`21`) | `minisolver_unfused_custom` | `MiniMatrix` | 10.99 | 190.3 | 7.98 | 452.5 | 452.5 |
| `5` (`21`) | `minisolver_unfused_eigen` | `Eigen` | 10.99 | 190.3 | 14.62 | 491.5 | 491.5 |
| `5` (`21`) | `acados_erk4_balance` | `BLASFEO` | 0.64 | 184.3 | 0.69 | 85.2 | 4566.4 |
| `5` (`21`) | `acados_erk4_speed` | `BLASFEO` | 0.64 | 183.3 | 0.70 | 85.1 | 4566.3 |
| `5` (`21`) | `acados_irk_official` | `BLASFEO` | 0.66 | 164.8 | 0.53 | 82.1 | 4563.3 |
| `6` (`27`) | `minisolver_fused_custom` | `MiniMatrix` | 21.17 | 715.5 | 32.51 | 963.0 | 963.0 |
| `6` (`27`) | `minisolver_fused_eigen` | `Eigen` | 21.17 | 715.5 | 37.17 | 990.0 | 990.0 |
| `6` (`27`) | `minisolver_unfused_custom` | `MiniMatrix` | 16.13 | 255.9 | 8.71 | 517.2 | 517.2 |
| `6` (`27`) | `minisolver_unfused_eigen` | `Eigen` | 16.13 | 255.9 | 15.36 | 549.2 | 549.2 |
| `6` (`27`) | `acados_erk4_balance` | `BLASFEO` | 0.69 | 229.8 | 1.04 | 109.3 | 4590.5 |
| `6` (`27`) | `acados_erk4_speed` | `BLASFEO` | 0.69 | 228.9 | 1.06 | 109.1 | 4590.3 |
| `6` (`27`) | `acados_irk_official` | `BLASFEO` | 0.68 | 181.0 | 0.56 | 93.7 | 4574.9 |

## 3. Pairwise Crossover Summary (`Median ms`)

| `n_mass` (`NX`) | Best MiniSolver Variant | Best MiniSolver Median ms | `acados_erk4_balance` Median ms | `acados_erk4_speed` Median ms | `MiniMatrix / Eigen` (Unfused) | `Fused / Unfused` (Best Backend) | `acados_erk4_speed / Best MiniSolver` |
|---|---|---:|---:|---:|---:|---:|---:|
| `3` (`9`) | `minisolver_fused_eigen` | 0.124 | 0.320 | 0.240 | 0.92x | 0.98x | **1.93x** |
| `4` (`15`) | `minisolver_unfused_custom` | 0.252 | 0.495 | 0.384 | 0.93x | 1.28x | **1.53x** |
| `5` (`21`) | `minisolver_unfused_eigen` | 0.401 | 0.737 | 0.593 | 1.82x | 1.57x | **1.48x** |
| `6` (`27`) | `minisolver_unfused_eigen` | 0.634 | 1.276 | 0.901 | 1.87x | 1.68x | **1.42x** |

## Files

- Benchmark orchestrator: `scripts/run_dimension_crossover.py`
- MiniSolver C++ driver: `targets/minisolver/src/chain_mass_crossover_benchmark.cpp`
- Raw per-step CSVs: `results/dimension_crossover_raw/`
- Structured JSON/CSV: `results/dimension_crossover.json`, `results/dimension_crossover.csv`
