# Latest Official Compatibility Report

Date: 2026-12-10

This report covers official acados-derived compatibility/reference cases. It is not the default headline ranking report.

For same-asset, same-model-family, same-`dt`, same-horizon, same-requested-step comparisons, use `results/asset_benchmark_report.md`.

## Provenance

- `nmpc-bench`: `8a83fd7a2e9de87a6ca1e28af350235c9a2d3171`
- `acados`: `third_party/acados` at `47b961bcaf493de59048918ffaa585181466ea65`
- `MiniSolver`: `third_party/MiniSolver` at `e7b0c54951cbd2b98f793b42f209c1bd00881abd`
  - branch: `detached`

## Summary

| Backend | Case | Steps | Success | Median ms | P95 ms | Max ms | Extra |
|---|---:|---:|---:|---:|---:|---:|---|
| `minisolver` | `pendulum_on_cart` | 100 | 1 | 0.014805 | 0.0169737 | 0.028284 | `avg_iterations=1`, `max_constraint_violation=0`, `final_theta_abs=0.0008111` |
| `minisolver_native` | `pendulum_on_cart` | 100 | 1 | 0.0135335 | 0.0163322 | 0.0429 | `avg_iterations=1`, `max_constraint_violation=0`, `final_theta_abs=0.000429734` |
| `acados` | `pendulum_on_cart` | 100 | 1 | 0.5495 | 0.8693 | 1.485 | `avg_iterations=1`, `final_theta_abs=0.0247401` |
| `casadi` | `pendulum_on_cart` | 100 | 0.98 | 1.70865 | 278.006 | 1619.77 | `avg_iterations=2.89796`, `final_theta_abs=0.0016704` |
| `minisolver` | `race_cars` | 264 | 1 | 1.16365 | 2.45792 | 5.4618 | `avg_iterations=6.83333`, `max_constraint_violation=0.0141448`, `avg_speed=1.40085` |
| `minisolver_native` | `race_cars` | 264 | 1 | 1.13658 | 2.41572 | 5.39061 | `avg_iterations=6.83333`, `max_constraint_violation=0.0141448`, `avg_speed=1.40085` |
| `acados` | `race_cars` | 344 | 1 | 0.724 | 0.92685 | 2.129 | `avg_iterations=10.593`, `avg_speed=1.35207` |
| `casadi` | `race_cars` | 500 | 0 | 2.4517 | 2.51766 | 2851.95 | `avg_speed=nan` |
| `minisolver` | `quadrotor_nav` | 1566 | 1 | 0.839577 | 0.880634 | 2.05781 | `avg_iterations=2.00192`, `max_constraint_violation=0`, `avg_abs_n=0.000126642`, `avg_abs_b=1.54714e-05` |
| `minisolver_native` | `quadrotor_nav` | 1566 | 1 | 0.46233 | 0.504112 | 1.17475 | `avg_iterations=2.00192`, `max_constraint_violation=0`, `avg_abs_n=0.000126642`, `avg_abs_b=1.54714e-05` |
| `acados` | `quadrotor_nav` | 1566 | 1 | 2.5 | 2.6305 | 3.597 | `avg_abs_n=5.49982e-05`, `avg_abs_b=1.654e-05` |
| `casadi` | `quadrotor_nav` | 1566 | 1 | 277.058 | 285.742 | 504.462 | `avg_iterations=1.00702`, `avg_abs_n=4.41991e-05`, `avg_abs_b=1.51695e-05` |
| `minisolver` | `chain_mass` | 25 | 1 | 1.14897 | 1.67587 | 2.94948 | `avg_iterations=3.44`, `max_constraint_violation=0`, `min_wall_dist=0.00112159` |
| `minisolver_native` | `chain_mass` | 25 | 1 | 0.715095 | 0.998187 | 1.86712 | `avg_iterations=3.44`, `max_constraint_violation=0`, `min_wall_dist=0.00112159` |
| `acados` | `chain_mass` | 25 | 1 | 5.974 | 9.4886 | 9.653 | `min_wall_dist=-0.00841888` |
| `casadi` | `chain_mass` | 25 | 1 | 360.629 | 387.148 | 408.922 | `avg_iterations=2.32`, `min_wall_dist=-0.000475765` |

## Fairness Notes

- This official-case report is compatibility/reference evidence. Use `results/asset_benchmark_report.md` for the current same-condition, end-to-end solver ranking.
- `acados` is benchmarked through official Python export plus compiled C runtime. Python codegen is not included in runtime timings.
- Backend labels come from raw result directories. `acados_tuned`, `minisolver_native`, and `minisolver_speed` are supported when corresponding official-case raw rows exist; use `results/asset_benchmark_report.md` for the current same-asset comparison.
- `acados_tuned` uses HPIPM `SPEED` mode with partial-condensing horizon `floor(N/2)` for generated official-case solvers.
- `minisolver` is benchmarked as a native in-process C++ target, not through an adapter layer. `minisolver_native` is the same target built with `NMPC_BENCH_MINISOLVER_NATIVE_ARCH=ON`.
- `CasADi` is benchmarked through a pre-built `nlpsol('sqpmethod')` graph with `qrqp` as the QP backend. Model construction is excluded from the per-step timings; the timed region is the repeated SQP solve call in the closed loop.
- `pendulum_on_cart`, `quadrotor_nav`, and `race_cars` keep the acados `SQP_RTI` profile. `race_cars` uses a quality-first MiniSolver `ACCEPTABLE_NMPC` multi-iteration profile with `tol_con=tol_dual=1e-4` and rollout globalization.
- `chain_mass` uses full SQP-style solves on both sides.
- `race_cars` and `quadrotor_nav` contain piecewise track functions. MiniSolver runs them through generated C++ models with dcol-style model-update callbacks. `race_cars` refreshes a local ppoly segment window so RK substeps evaluate the track at their current state; `quadrotor_nav` refreshes smooth local spline jets.
- `race_cars` and `quadrotor_nav` are official closed-loop cases with solver-dependent early termination. `steps` therefore measure executed closed-loop steps, not a fixed common horizon count.

## Pairwise Comparison

- `pendulum_on_cart`: `acados/MiniSolver` latency ratio is `median 37.12x`, `p95 51.21x`.
- `pendulum_on_cart`: success is `MiniSolver 100.00%` vs `acados 100.00%`.
- `pendulum_on_cart`: `CasADi/MiniSolver` latency ratio is `median 115.41x`, `p95 16378.61x`.
- `pendulum_on_cart`: success is `MiniSolver 100.00%` vs `CasADi 98.00%`.
- `race_cars`: `acados/MiniSolver` latency ratio is `median 0.62x`, `p95 0.38x`.
- `race_cars`: success is `MiniSolver 100.00%` vs `acados 100.00%`.
- `race_cars`: `CasADi/MiniSolver` latency ratio is `median 2.11x`, `p95 1.02x`.
- `race_cars`: success is `MiniSolver 100.00%` vs `CasADi 0.00%`.
- `quadrotor_nav`: `acados/MiniSolver` latency ratio is `median 2.98x`, `p95 2.99x`.
- `quadrotor_nav`: success is `MiniSolver 100.00%` vs `acados 100.00%`.
- `quadrotor_nav`: `CasADi/MiniSolver` latency ratio is `median 330.00x`, `p95 324.47x`.
- `quadrotor_nav`: success is `MiniSolver 100.00%` vs `CasADi 100.00%`.
- `chain_mass`: `acados/MiniSolver` latency ratio is `median 5.20x`, `p95 5.66x`.
- `chain_mass`: success is `MiniSolver 100.00%` vs `acados 100.00%`.
- `chain_mass`: `CasADi/MiniSolver` latency ratio is `median 313.87x`, `p95 231.01x`.
- `chain_mass`: success is `MiniSolver 100.00%` vs `CasADi 100.00%`.

## Files

- Raw data: `results/raw/`
- Aggregate CSV: `results/summary.csv`
- Aggregate JSON: `results/summary.json`
