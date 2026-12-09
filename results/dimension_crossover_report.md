# Disturbed Chain-Mass State-Dimension Crossover Report (`NX = 9 -> 27`)

Date: 2026-12-10

## Provenance & Fairness Contract

- `nmpc-bench`: `83da406`
- `MiniSolver`: `70afed6` (`/home/quyaonan/workspace/MiniSolver`)
- `acados`: `47b961b` (`/home/quyaonan/workspace/nmpc-bench/third_party/acados`)
- Horizon & discretization: `N = 40`, `dt = 0.2 s` (`Tf = 8.0 s`), `25` closed-loop disturbed steps/episode.
- Sample size: `2` warmup episodes (`50` untimed solves) + `10` measured episodes (`250` timed solves per row).
- Plant & disturbance parity: Every solver at a given `n_mass` starts from the exact same 5-step RK4 pulled-back initial state `x0` and experiences the exact same pre-sampled ellipsoid disturbance table and RK4 physical plant step.
- Compiler flags: Both MiniSolver (`c++`) and acados (`cc`) benchmark runners are compiled with `-O3 -DNDEBUG -march=native`.
- Binary `.text` footprint note: MiniSolver binaries are self-contained static headers (zero external solver `.so`). For `acados`, `Gen .text KiB` counts only the problem-specific `main` + `libacados_ocp_solver_*.so`; linking at runtime additionally requires `4481.2 KiB` of shared `.text` across `libacados.so` + `libhpipm.so` + `libblasfeo.so`.

## 1. Closed-Loop Latency & Control Quality (`NX = 9, 15, 21, 27`)

| `n_mass` (`NX`, `NU`, `NC`) | Solver Variant | Status / Success | Avg Iters | Median ms | P95 ms | P99 ms | Max ms | Min Wall Dist | Max Hard Viol | Final `||x-x_ref||_2` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` (`9`, `3`, `8`) | `minisolver_fused_custom` | 1.000 | 3.20 | 0.145 | 0.200 | 0.354 | 0.372 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_fused_eigen` | 1.000 | 3.20 | 0.146 | 0.228 | 0.368 | 0.468 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_unfused_custom` | 1.000 | 3.20 | 0.155 | 0.172 | 0.384 | 0.386 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `minisolver_unfused_eigen` | 1.000 | 3.20 | 0.157 | 0.194 | 0.404 | 0.417 | 0.04660 | 0.00e+00 | 0.01037 |
| `3` (`9`, `3`, `8`) | `acados_erk4_balance` | 1.000 | 1.28 | 0.295 | 0.575 | 1.094 | 1.141 | 0.04666 | 0.00e+00 | 0.01035 |
| `3` (`9`, `3`, `8`) | `acados_erk4_speed` | 1.000 | 1.28 | 0.238 | 0.471 | 0.848 | 0.869 | 0.04665 | 0.00e+00 | 0.01036 |
| `3` (`9`, `3`, `8`) | `acados_irk_official` | 1.000 | 1.60 | 1.053 | 3.014 | 4.269 | 4.350 | 0.04615 | 0.00e+00 | 0.01042 |
| `4` (`15`, `3`, `9`) | `minisolver_fused_custom` | 1.000 | 3.28 | 0.379 | 0.500 | 0.941 | 0.965 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_fused_eigen` | 1.000 | 3.28 | 0.358 | 0.493 | 0.896 | 1.047 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_unfused_custom` | 1.000 | 3.28 | 0.303 | 0.423 | 0.739 | 0.852 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `minisolver_unfused_eigen` | 1.000 | 3.28 | 0.352 | 0.568 | 0.993 | 1.181 | 0.03991 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_erk4_balance` | 1.000 | 1.44 | 0.733 | 1.449 | 2.559 | 2.727 | 0.04001 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_erk4_speed` | 1.000 | 1.44 | 0.402 | 0.737 | 1.319 | 1.342 | 0.03998 | 0.00e+00 | 0.01446 |
| `4` (`15`, `3`, `9`) | `acados_irk_official` | 1.000 | 2.28 | 3.868 | 6.588 | 8.259 | 9.298 | 0.04293 | 0.00e+00 | 0.01415 |
| `5` (`21`, `3`, `10`) | `minisolver_fused_custom` | 1.000 | 3.52 | 0.777 | 1.500 | 2.133 | 2.328 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_fused_eigen` | 1.000 | 3.52 | 0.756 | 1.434 | 2.100 | 2.336 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_unfused_custom` | 1.000 | 3.52 | 0.799 | 1.981 | 2.826 | 2.970 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `minisolver_unfused_eigen` | 1.000 | 3.52 | 0.645 | 1.232 | 1.638 | 1.788 | 0.00082 | 0.00e+00 | 0.02613 |
| `5` (`21`, `3`, `10`) | `acados_erk4_balance` | 1.000 | 1.40 | 0.978 | 2.007 | 2.721 | 2.884 | 0.00144 | 0.00e+00 | 0.02614 |
| `5` (`21`, `3`, `10`) | `acados_erk4_speed` | 1.000 | 1.40 | 0.684 | 1.447 | 1.647 | 1.999 | 0.00139 | 0.00e+00 | 0.02614 |
| `5` (`21`, `3`, `10`) | `acados_irk_official` | 1.000 | 2.48 | 5.624 | 9.780 | 12.050 | 12.404 | 0.01069 | 0.00e+00 | 0.02783 |
| `6` (`27`, `3`, `11`) | `minisolver_fused_custom` | 1.000 | 3.80 | 1.266 | 2.013 | 4.261 | 4.317 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_fused_eigen` | 1.000 | 3.80 | 1.346 | 2.179 | 4.481 | 4.698 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_unfused_custom` | 1.000 | 3.80 | 1.255 | 1.982 | 4.265 | 4.287 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `minisolver_unfused_eigen` | 1.000 | 3.80 | 0.946 | 1.457 | 3.054 | 3.149 | -0.01432 | 0.00e+00 | 0.03069 |
| `6` (`27`, `3`, `11`) | `acados_erk4_balance` | 1.000 | 1.52 | 1.504 | 3.028 | 3.932 | 4.316 | -0.01432 | 0.00e+00 | 0.03070 |
| `6` (`27`, `3`, `11`) | `acados_erk4_speed` | 1.000 | 1.56 | 1.246 | 2.219 | 2.877 | 3.514 | -0.01433 | 0.00e+00 | 0.03072 |
| `6` (`27`, `3`, `11`) | `acados_irk_official` | 1.000 | 2.44 | 8.815 | 14.027 | 19.124 | 20.466 | -0.00603 | 0.00e+00 | 0.03162 |

## 2. Codegen Time, Generated Source Size, Compile Time & `.text` Footprint

| `n_mass` (`NX`) | Solver Variant | Matrix Backend | Codegen s | Generated Source KiB | C/C++ Compile s | Problem `.text` KiB | Total `.text` incl. Shared Runtime KiB |
|---|---|---|---:|---:|---:|---:|---:|
| `3` (`9`) | `minisolver_fused_custom` | `MiniMatrix` | 3.13 | 92.9 | 9.23 | 397.5 | 397.5 |
| `3` (`9`) | `minisolver_fused_eigen` | `Eigen` | 3.13 | 92.9 | 17.69 | 406.4 | 406.4 |
| `3` (`9`) | `minisolver_unfused_custom` | `MiniMatrix` | 2.77 | 64.8 | 8.76 | 378.2 | 378.2 |
| `3` (`9`) | `minisolver_unfused_eigen` | `Eigen` | 2.77 | 64.8 | 14.87 | 377.5 | 377.5 |
| `3` (`9`) | `acados_erk4_balance` | `BLASFEO` | 0.66 | 120.4 | 0.51 | 52.6 | 4533.9 |
| `3` (`9`) | `acados_erk4_speed` | `BLASFEO` | 0.63 | 119.4 | 0.50 | 52.5 | 4533.8 |
| `3` (`9`) | `acados_irk_official` | `BLASFEO` | 0.70 | 132.1 | 0.52 | 62.0 | 4543.2 |
| `4` (`15`) | `minisolver_fused_custom` | `MiniMatrix` | 8.62 | 236.7 | 13.71 | 617.4 | 617.4 |
| `4` (`15`) | `minisolver_fused_eigen` | `Eigen` | 8.62 | 236.7 | 22.56 | 608.4 | 608.4 |
| `4` (`15`) | `minisolver_unfused_custom` | `MiniMatrix` | 7.28 | 124.8 | 11.52 | 507.9 | 507.9 |
| `4` (`15`) | `minisolver_unfused_eigen` | `Eigen` | 7.28 | 124.8 | 19.51 | 473.5 | 473.5 |
| `4` (`15`) | `acados_erk4_balance` | `BLASFEO` | 0.86 | 147.9 | 0.60 | 66.1 | 4547.3 |
| `4` (`15`) | `acados_erk4_speed` | `BLASFEO` | 0.75 | 147.0 | 0.64 | 65.9 | 4547.1 |
| `4` (`15`) | `acados_irk_official` | `BLASFEO` | 0.78 | 148.8 | 0.56 | 71.7 | 4553.0 |
| `5` (`21`) | `minisolver_fused_custom` | `MiniMatrix` | 16.63 | 449.5 | 19.30 | 718.7 | 718.7 |
| `5` (`21`) | `minisolver_fused_eigen` | `Eigen` | 16.63 | 449.5 | 30.99 | 764.1 | 764.1 |
| `5` (`21`) | `minisolver_unfused_custom` | `MiniMatrix` | 13.73 | 190.1 | 9.68 | 458.7 | 458.7 |
| `5` (`21`) | `minisolver_unfused_eigen` | `Eigen` | 13.73 | 190.1 | 18.83 | 503.6 | 503.6 |
| `5` (`21`) | `acados_erk4_balance` | `BLASFEO` | 0.73 | 184.3 | 0.79 | 85.2 | 4566.4 |
| `5` (`21`) | `acados_erk4_speed` | `BLASFEO` | 0.80 | 183.3 | 0.76 | 85.1 | 4566.3 |
| `5` (`21`) | `acados_irk_official` | `BLASFEO` | 0.77 | 164.8 | 0.57 | 82.1 | 4563.3 |
| `6` (`27`) | `minisolver_fused_custom` | `MiniMatrix` | 25.98 | 715.3 | 38.38 | 968.1 | 968.1 |
| `6` (`27`) | `minisolver_fused_eigen` | `Eigen` | 25.98 | 715.3 | 47.95 | 1006.7 | 1006.7 |
| `6` (`27`) | `minisolver_unfused_custom` | `MiniMatrix` | 21.28 | 255.7 | 11.78 | 525.2 | 525.2 |
| `6` (`27`) | `minisolver_unfused_eigen` | `Eigen` | 21.28 | 255.7 | 19.34 | 563.5 | 563.5 |
| `6` (`27`) | `acados_erk4_balance` | `BLASFEO` | 0.86 | 229.8 | 1.29 | 109.3 | 4590.5 |
| `6` (`27`) | `acados_erk4_speed` | `BLASFEO` | 0.89 | 228.9 | 1.22 | 109.1 | 4590.3 |
| `6` (`27`) | `acados_irk_official` | `BLASFEO` | 0.78 | 181.0 | 0.59 | 93.7 | 4574.9 |

## 3. Pairwise Crossover Summary (`Median ms`)

| `n_mass` (`NX`) | Best MiniSolver Variant | Best MiniSolver Median ms | `acados_erk4_balance` Median ms | `acados_erk4_speed` Median ms | `MiniMatrix / Eigen` (Unfused) | `Fused / Unfused` (Best Backend) | `acados_erk4_speed / Best MiniSolver` |
|---|---|---:|---:|---:|---:|---:|---:|
| `3` (`9`) | `minisolver_fused_custom` | 0.145 | 0.295 | 0.238 | 0.99x | 0.94x | **1.64x** |
| `4` (`15`) | `minisolver_unfused_custom` | 0.303 | 0.733 | 0.402 | 0.86x | 1.18x | **1.33x** |
| `5` (`21`) | `minisolver_unfused_eigen` | 0.645 | 0.978 | 0.684 | 1.24x | 1.17x | **1.06x** |
| `6` (`27`) | `minisolver_unfused_eigen` | 0.946 | 1.504 | 1.246 | 1.33x | 1.34x | **1.32x** |

## Files

- Benchmark orchestrator: `scripts/run_dimension_crossover.py`
- MiniSolver C++ driver: `targets/minisolver/src/chain_mass_crossover_benchmark.cpp`
- Raw per-step CSVs: `results/dimension_crossover_raw/`
- Structured JSON/CSV: `results/dimension_crossover.json`, `results/dimension_crossover.csv`
