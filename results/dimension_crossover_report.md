# Disturbed Chain-Mass State-Dimension Crossover Report (`NX = 9 -> 27`)

Date: 2026-12-09

## Provenance & Fairness Contract

- `nmpc-bench`: `a9440c9`
- `MiniSolver`: `6f9e950` (`/home/quyaonan/workspace/nmpc-bench/third_party/MiniSolver`)
- `acados`: `47b961b` (`/home/quyaonan/workspace/nmpc-bench/third_party/acados`)
- Horizon & discretization: `N = 40`, `dt = 0.2 s` (`Tf = 8.0 s`), `25` closed-loop disturbed steps/episode.
- Sample size: `2` warmup episodes (`50` untimed solves) + `10` measured episodes (`250` timed solves per row).
- Plant & disturbance parity: Every solver at a given `n_mass` starts from the exact same 5-step RK4 pulled-back initial state `x0` and experiences the exact same pre-sampled ellipsoid disturbance table and RK4 physical plant step.
- Compiler flags: Both MiniSolver (`c++`) and acados (`cc`) benchmark runners are compiled with `-O3 -DNDEBUG -march=native`.
- Binary `.text` footprint note: MiniSolver binaries are self-contained static headers (zero external solver `.so`). For `acados`, `Gen .text KiB` counts only the problem-specific `main` + `libacados_ocp_solver_*.so`; linking at runtime additionally requires `4481.2 KiB` of shared `.text` across `libacados.so` + `libhpipm.so` + `libblasfeo.so`.

## 1. Closed-Loop Latency & Control Quality (`NX = 9, 15, 21, 27`)

| `n_mass` (`NX`, `NU`, `NC`) | Solver Variant | Status / Success | Avg Iters | Median ms | P95 ms | P99 ms | Max ms | Min Wall Dist | Max Hard Viol | Final `||x-x_ref||_2` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` (`9`, `3`, `8`) | `minisolver_fused_custom` | 1.000 | 3.20 | 0.199 | 0.241 | 0.492 | 0.515 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_fused_eigen` | 1.000 | 3.20 | 0.235 | 0.327 | 0.609 | 0.749 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_unfused_custom` | 1.000 | 3.20 | 0.219 | 0.272 | 0.541 | 0.559 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_unfused_eigen` | 1.000 | 3.20 | 0.346 | 0.377 | 0.869 | 0.883 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `acados_erk4_balance` | 1.000 | 1.28 | 0.434 | 0.852 | 1.412 | 1.677 | 0.04666 | 0.00e+00 | 0.01035 |
| `3` (`9`, `3`, `8`) | `acados_erk4_speed` | 1.000 | 1.28 | 0.377 | 0.703 | 1.265 | 1.278 | 0.04665 | 0.00e+00 | 0.01036 |
| `3` (`9`, `3`, `8`) | `acados_irk_official` | 1.000 | 1.60 | 1.385 | 3.640 | 5.663 | 6.426 | 0.04615 | 0.00e+00 | 0.01042 |
| `4` (`15`, `3`, `9`) | `minisolver_fused_custom` | 1.000 | 3.28 | 0.715 | 0.946 | 1.777 | 1.788 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_fused_eigen` | 1.000 | 3.28 | 0.749 | 0.984 | 1.870 | 1.906 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_unfused_custom` | 1.000 | 3.28 | 0.543 | 0.796 | 1.385 | 1.405 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_unfused_eigen` | 1.000 | 3.28 | 0.786 | 1.079 | 1.997 | 2.124 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_erk4_balance` | 1.000 | 1.44 | 0.723 | 1.610 | 2.109 | 2.684 | 0.04001 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_erk4_speed` | 1.000 | 1.44 | 0.526 | 0.937 | 1.703 | 1.747 | 0.03998 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_irk_official` | 1.000 | 2.28 | 3.845 | 6.610 | 8.467 | 8.654 | 0.04293 | 0.00e+00 | 0.01415 |
| `5` (`21`, `3`, `10`) | `minisolver_fused_custom` | 1.000 | 3.52 | 1.170 | 2.254 | 3.278 | 3.306 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_fused_eigen` | 1.000 | 3.52 | 1.688 | 3.726 | 4.756 | 6.966 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_unfused_custom` | 1.000 | 3.52 | 1.528 | 2.812 | 3.862 | 4.732 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_unfused_eigen` | 1.000 | 3.52 | 1.101 | 2.254 | 3.367 | 3.423 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `acados_erk4_balance` | 1.000 | 1.40 | 0.949 | 1.780 | 2.225 | 2.913 | 0.00144 | 0.00e+00 | 0.02614 |
| `5` (`21`, `3`, `10`) | `acados_erk4_speed` | 1.000 | 1.40 | 0.745 | 1.461 | 1.914 | 1.943 | 0.00139 | 0.00e+00 | 0.02614 |
| `5` (`21`, `3`, `10`) | `acados_irk_official` | 1.000 | 2.48 | 5.626 | 10.228 | 12.194 | 12.355 | 0.01069 | 0.00e+00 | 0.02783 |
| `6` (`27`, `3`, `11`) | `minisolver_fused_custom` | 1.000 | 3.80 | 2.106 | 3.414 | 7.198 | 7.237 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_fused_eigen` | 1.000 | 3.80 | 2.218 | 3.526 | 7.589 | 7.644 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_unfused_custom` | 1.000 | 3.80 | 2.939 | 4.990 | 9.812 | 11.000 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_unfused_eigen` | 1.000 | 3.80 | 1.672 | 2.615 | 5.514 | 5.527 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `acados_erk4_balance` | 1.000 | 1.52 | 1.603 | 2.832 | 3.960 | 4.153 | -0.01432 | 0.00e+00 | 0.03070 |
| `6` (`27`, `3`, `11`) | `acados_erk4_speed` | 1.000 | 1.56 | 1.167 | 2.169 | 3.557 | 3.742 | -0.01433 | 0.00e+00 | 0.03072 |
| `6` (`27`, `3`, `11`) | `acados_irk_official` | 1.000 | 2.44 | 8.762 | 13.111 | 19.064 | 19.508 | -0.00603 | 0.00e+00 | 0.03162 |

## 2. Codegen Time, Generated Source Size, Compile Time & `.text` Footprint

| `n_mass` (`NX`) | Solver Variant | Matrix Backend | Codegen s | Generated Source KiB | C/C++ Compile s | Problem `.text` KiB | Total `.text` incl. Shared Runtime KiB |
|---|---|---|---:|---:|---:|---:|---:|
| `3` (`9`) | `minisolver_fused_custom` | `MiniMatrix` | 2.99 | 89.6 | 7.35 | 355.2 | 355.2 |
| `3` (`9`) | `minisolver_fused_eigen` | `Eigen` | 2.99 | 89.6 | 16.41 | 361.2 | 361.2 |
| `3` (`9`) | `minisolver_unfused_custom` | `MiniMatrix` | 2.66 | 62.6 | 8.77 | 331.8 | 331.8 |
| `3` (`9`) | `minisolver_unfused_eigen` | `Eigen` | 2.66 | 62.6 | 18.75 | 329.5 | 329.5 |
| `3` (`9`) | `acados_erk4_balance` | `BLASFEO` | 0.81 | 120.4 | 0.54 | 52.6 | 4533.9 |
| `3` (`9`) | `acados_erk4_speed` | `BLASFEO` | 0.74 | 119.4 | 0.56 | 52.5 | 4533.8 |
| `3` (`9`) | `acados_irk_official` | `BLASFEO` | 0.82 | 132.1 | 0.60 | 62.0 | 4543.2 |
| `4` (`15`) | `minisolver_fused_custom` | `MiniMatrix` | 8.07 | 229.9 | 13.06 | 551.3 | 551.3 |
| `4` (`15`) | `minisolver_fused_eigen` | `Eigen` | 8.07 | 229.9 | 22.00 | 531.9 | 531.9 |
| `4` (`15`) | `minisolver_unfused_custom` | `MiniMatrix` | 7.08 | 120.5 | 10.99 | 437.3 | 437.3 |
| `4` (`15`) | `minisolver_unfused_eigen` | `Eigen` | 7.08 | 120.5 | 19.06 | 403.5 | 403.5 |
| `4` (`15`) | `acados_erk4_balance` | `BLASFEO` | 0.76 | 147.9 | 0.64 | 66.1 | 4547.3 |
| `4` (`15`) | `acados_erk4_speed` | `BLASFEO` | 0.78 | 147.0 | 0.59 | 65.9 | 4547.1 |
| `4` (`15`) | `acados_irk_official` | `BLASFEO` | 0.79 | 148.8 | 0.57 | 71.7 | 4553.0 |
| `5` (`21`) | `minisolver_fused_custom` | `MiniMatrix` | 16.33 | 438.5 | 16.89 | 627.3 | 627.3 |
| `5` (`21`) | `minisolver_fused_eigen` | `Eigen` | 16.33 | 438.5 | 28.55 | 677.8 | 677.8 |
| `5` (`21`) | `minisolver_unfused_custom` | `MiniMatrix` | 13.54 | 183.7 | 8.77 | 377.1 | 377.1 |
| `5` (`21`) | `minisolver_unfused_eigen` | `Eigen` | 13.54 | 183.7 | 19.45 | 414.1 | 414.1 |
| `5` (`21`) | `acados_erk4_balance` | `BLASFEO` | 0.80 | 184.3 | 0.80 | 85.2 | 4566.4 |
| `5` (`21`) | `acados_erk4_speed` | `BLASFEO` | 0.78 | 183.3 | 0.84 | 85.1 | 4566.3 |
| `5` (`21`) | `acados_irk_official` | `BLASFEO` | 0.78 | 164.8 | 0.55 | 82.1 | 4563.3 |
| `6` (`27`) | `minisolver_fused_custom` | `MiniMatrix` | 25.43 | 699.8 | 28.33 | 805.1 | 805.1 |
| `6` (`27`) | `minisolver_fused_eigen` | `Eigen` | 25.43 | 699.8 | 40.31 | 898.4 | 898.4 |
| `6` (`27`) | `minisolver_unfused_custom` | `MiniMatrix` | 18.84 | 247.1 | 9.11 | 384.5 | 384.5 |
| `6` (`27`) | `minisolver_unfused_eigen` | `Eigen` | 18.84 | 247.1 | 20.41 | 465.4 | 465.4 |
| `6` (`27`) | `acados_erk4_balance` | `BLASFEO` | 0.82 | 229.8 | 1.20 | 109.3 | 4590.5 |
| `6` (`27`) | `acados_erk4_speed` | `BLASFEO` | 0.83 | 228.9 | 1.26 | 109.1 | 4590.3 |
| `6` (`27`) | `acados_irk_official` | `BLASFEO` | 0.72 | 181.0 | 0.60 | 93.7 | 4574.9 |

## 3. Pairwise Crossover Summary (`Median ms`)

| `n_mass` (`NX`) | Best MiniSolver Variant | Best MiniSolver Median ms | `acados_erk4_balance` Median ms | `acados_erk4_speed` Median ms | `MiniMatrix / Eigen` (Unfused) | `Fused / Unfused` (Best Backend) | `acados_erk4_speed / Best MiniSolver` |
|---|---|---:|---:|---:|---:|---:|---:|
| `3` (`9`) | `minisolver_fused_custom` | 0.199 | 0.434 | 0.377 | 0.63x | 0.91x | **1.90x** |
| `4` (`15`) | `minisolver_unfused_custom` | 0.543 | 0.723 | 0.526 | 0.69x | 1.32x | **0.97x** |
| `5` (`21`) | `minisolver_unfused_eigen` | 1.101 | 0.949 | 0.745 | 1.39x | 1.06x | **0.68x** |
| `6` (`27`) | `minisolver_unfused_eigen` | 1.672 | 1.603 | 1.167 | 1.76x | 1.26x | **0.70x** |

## Files

- Benchmark orchestrator: `scripts/run_dimension_crossover.py`
- MiniSolver C++ driver: `targets/minisolver/src/chain_mass_crossover_benchmark.cpp`
- Raw per-step CSVs: `results/dimension_crossover_raw/`
- Structured JSON/CSV: `results/dimension_crossover.json`, `results/dimension_crossover.csv`
