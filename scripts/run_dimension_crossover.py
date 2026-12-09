#!/usr/bin/env python3
"""
Parameterized chain-mass state-dimension crossover benchmark (n_mass in {3, 4, 5, 6} -> NX in {9, 15, 21, 27}).

Compares:
  - MiniSolver Fused Riccati   x {MiniMatrix, Eigen}  (-O3 -march=native, RK4, tol=1e-4)
  - MiniSolver Unfused Riccati x {MiniMatrix, Eigen}  (-O3 -march=native, RK4, tol=1e-4)
  - acados SQP + ERK4 (HPIPM BALANCE, cond_N=40, tol=1e-4, matched L2 soft wall)
  - acados SQP + ERK4 (HPIPM SPEED,   cond_N=20, tol=1e-4, matched L2 soft wall)
  - acados SQP + IRK2 (Official chain_mass reference: HPIPM BALANCE, cond_N=40, tol=1e-5)

All variants solve from the exact same initial pulled-back state x0 and experience the
exact same pre-sampled 25-step ellipsoid disturbance sequence and RK4 plant dynamics.
"""
from __future__ import annotations

import argparse
import csv
import ctypes
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import date
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MINISOLVER_DIR = ROOT / "third_party" / "MiniSolver"
DEFAULT_ACADOS_DIR = ROOT / "third_party" / "acados"

MASS = 0.033
SPRING = 1.0
REST_LENGTH = 0.033
GRAVITY = 9.81
Y_POS_WALL = -0.05
TS = 0.2
HORIZON = 40
STEPS = 25
PERTURB_SCALE = 1e-2
SEED = 50
U_INIT = (-1.0, 1.0, 1.0)


def configure_acados_env(acados_repo: Path) -> dict[str, str]:
    acados_repo = acados_repo.resolve()
    template_root = acados_repo / "interfaces" / "acados_template"
    if str(template_root) not in sys.path:
        sys.path.insert(0, str(template_root))
    lib_path = acados_repo / "lib"
    include_path = acados_repo / "include"

    env = os.environ.copy()
    env["ACADOS_SOURCE_DIR"] = str(acados_repo)
    env["ACADOS_LIB_PATH"] = str(lib_path)
    env["ACADOS_INCLUDE_PATH"] = str(include_path)
    ld_parts = [str(lib_path)]
    if env.get("LD_LIBRARY_PATH"):
        ld_parts.append(env["LD_LIBRARY_PATH"])
    env["LD_LIBRARY_PATH"] = ":".join(ld_parts)
    os.environ.update(env)

    for shared_lib in ("libblasfeo.so", "libhpipm.so", "libacados.so"):
        ctypes.CDLL(str(lib_path / shared_lib), mode=ctypes.RTLD_GLOBAL)
    return env


def chain_rhs(x: np.ndarray, u: np.ndarray, dist: np.ndarray, m_inter: int) -> np.ndarray:
    import numpy as np

    nx = 6 * m_inter + 3
    pos_dim = 3 * (m_inter + 1)
    f = np.zeros(nx, dtype=float)
    for i in range(m_inter):
        f[3 * i : 3 * i + 3] = x[pos_dim + 3 * i : pos_dim + 3 * i + 3]
    f[3 * m_inter : 3 * m_inter + 3] = u
    for i in range(m_inter):
        acc = f[pos_dim + 3 * i : pos_dim + 3 * i + 3]
        acc[0] = dist[3 * i + 0]
        acc[1] = dist[3 * i + 1]
        acc[2] = -GRAVITY + dist[3 * i + 2]

    k_over_m = SPRING / MASS
    for seg in range(m_inter + 1):
        right = x[3 * seg : 3 * seg + 3]
        if seg == 0:
            dvec = right.copy()
        else:
            left = x[3 * (seg - 1) : 3 * (seg - 1) + 3]
            dvec = right - left
        norm = math.sqrt(float(np.dot(dvec, dvec)) + 1e-12)
        force = k_over_m * (1.0 - REST_LENGTH / norm) * dvec
        if seg < m_inter:
            f[pos_dim + 3 * seg : pos_dim + 3 * seg + 3] -= force
        if seg > 0:
            f[pos_dim + 3 * (seg - 1) : pos_dim + 3 * (seg - 1) + 3] += force
    return f


def rk4_step(x: np.ndarray, u: np.ndarray, dist: np.ndarray, dt: float, m_inter: int) -> np.ndarray:
    k1 = chain_rhs(x, u, dist, m_inter)
    k2 = chain_rhs(x + 0.5 * dt * k1, u, dist, m_inter)
    k3 = chain_rhs(x + 0.5 * dt * k2, u, dist, m_inter)
    k4 = chain_rhs(x + dt * k3, u, dist, m_inter)
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def sample_ellipsoid_table(steps: int, dim: int, scale: float, seed: int) -> np.ndarray:
    import numpy as np

    rng = np.random.default_rng(seed + dim * 101)
    out = np.zeros((steps, dim), dtype=float)
    for s in range(steps):
        direction = rng.standard_normal(dim)
        norm = max(float(np.linalg.norm(direction)), 1e-12)
        radius = float(rng.random()) ** (1.0 / float(dim))
        out[s] = (direction / norm) * radius * math.sqrt(scale)
    return out


def prepare_case_data(acados_repo: Path, n_mass: int) -> dict:
    import numpy as np

    example_root = acados_repo / "examples" / "acados_python" / "chain_mass"
    if str(example_root) not in sys.path:
        sys.path.insert(0, str(example_root))
    from utils import compute_steady_state

    m_inter = n_mass - 2
    nx = 6 * m_inter + 3
    nu = 3
    nc = 6 + (m_inter + 1)
    np_total = 3 * m_inter + 2 * nx + nu

    x_pos_first = np.zeros((3, 1))
    x_end_ref = np.zeros((3, 1))
    x_end_ref[0] = REST_LENGTH * (m_inter + 1) * 6.0
    xrest = compute_steady_state(n_mass, MASS, SPRING, REST_LENGTH, x_pos_first, x_end_ref).flatten()

    x0 = xrest.copy()
    u_init_arr = np.array(U_INIT, dtype=float)
    zero_dist = np.zeros(3 * m_inter, dtype=float)
    for _ in range(5):
        x0 = rk4_step(x0, u_init_arr, zero_dist, TS, m_inter)

    disturbances = sample_ellipsoid_table(STEPS, 3 * m_inter, PERTURB_SCALE, SEED)
    return {
        "n_mass": n_mass,
        "m_inter": m_inter,
        "nx": nx,
        "nu": nu,
        "nc": nc,
        "np_total": np_total,
        "xrest": xrest.tolist(),
        "x0": x0.tolist(),
        "disturbances": disturbances.tolist(),
    }


def c_list(vals: list[float]) -> str:
    return ", ".join(f"{float(v):.17g}" for v in vals)


def write_cpp_case_header(case_data: dict, header_path: Path) -> None:
    dist_rows = ",\n    ".join(f"{{{c_list(row)}}}" for row in case_data["disturbances"])
    text = f"""#pragma once
#include <array>

namespace minisolver_crossover {{

inline constexpr int kNMass = {case_data["n_mass"]};
inline constexpr int kM = {case_data["m_inter"]};
inline constexpr int kNX = {case_data["nx"]};
inline constexpr int kNU = {case_data["nu"]};
inline constexpr int kNC = {case_data["nc"]};
inline constexpr int kNP = {case_data["np_total"]};
inline constexpr int kHorizon = {HORIZON};
inline constexpr int kSteps = {STEPS};
inline constexpr double kTs = {TS:.17g};
inline constexpr double kYPosWall = {Y_POS_WALL:.17g};

inline constexpr std::array<double, kNX> kXRest = {{{c_list(case_data["xrest"])}}};
inline constexpr std::array<double, kNX> kX0 = {{{c_list(case_data["x0"])}}};

inline constexpr std::array<std::array<double, 3 * kM>, kSteps> kDisturbances = {{{{
    {dist_rows}
}}}};

}}  // namespace minisolver_crossover
"""
    header_path.parent.mkdir(parents=True, exist_ok=True)
    header_path.write_text(text, encoding="utf-8")


MINISOLVER_CODEGEN_WORKER = r"""
import json, os, sys, time
import sympy as sp
from sympy.printing.c import C99CodePrinter

minisolver_dir = sys.argv[1]
n_mass = int(sys.argv[2])
use_fused = sys.argv[3] == "1"
output_dir = sys.argv[4]

sys.path.insert(0, os.path.join(minisolver_dir, "python"))
from minisolver.MiniModel import Dot, OptimalControlModel

_NORM_EPS = 1e-12
class _Norm3(sp.Function):
    nargs = 3
    @classmethod
    def eval(cls, a, b, c):
        return None
    def fdiff(self, argindex):
        return self.args[argindex - 1] / self
    def _sympystr(self, printer):
        return f"_Norm3({', '.join(str(a) for a in self.args)})"

_orig_ccode = C99CodePrinter._print_Function
def _ccode_with_norm3(self, expr):
    if isinstance(expr, _Norm3):
        a, b, c = (self._print(arg) for arg in expr.args)
        return f"sqrt(({a})*({a}) + ({b})*({b}) + ({c})*({c}) + {_NORM_EPS})"
    return _orig_ccode(self, expr)
C99CodePrinter._print_Function = _ccode_with_norm3

M = n_mass - 2
NX = 6 * M + 3
NU = 3
MASS = 0.033
SPRING = 1.0
REST_LENGTH = 0.033
Y_POS_WALL = -0.05
GRAVITY = 9.81

t0 = time.perf_counter()
model = OptimalControlModel("ChainMassModel")
pos_syms = [model.state(f"p{ax}{i}") for i in range(M + 1) for ax in "xyz"]
vel_syms = [model.state(f"v{ax}{i}") for i in range(M) for ax in "xyz"]
ctrl_syms = [model.control(f"u{ax}") for ax in "xyz"]
dist_syms = [model.parameter(f"w{ax}{i}") for i in range(M) for ax in "xyz"]
xref_syms = [model.parameter(f"xref{i}") for i in range(NX)]
wx_syms = [model.parameter(f"wstate{i}") for i in range(NX)]
wu_syms = [model.parameter(f"wctrl{i}") for i in range(NU)]

def mass_pos(i):
    return [pos_syms[3 * i + a] for a in range(3)]

force = [[dist_syms[3 * i + 0], dist_syms[3 * i + 1], -GRAVITY + dist_syms[3 * i + 2]] for i in range(M)]
k_over_m = SPRING / MASS
for seg in range(M + 1):
    right = mass_pos(seg)
    dvec = list(right) if seg == 0 else [right[a] - mass_pos(seg - 1)[a] for a in range(3)]
    norm = _Norm3(dvec[0], dvec[1], dvec[2])
    scale = k_over_m * (1 - REST_LENGTH / norm)
    F = [scale * d for d in dvec]
    if seg < M:
        for a in range(3):
            force[seg][a] = force[seg][a] - F[a]
    if seg > 0:
        for a in range(3):
            force[seg - 1][a] = force[seg - 1][a] + F[a]

for i in range(M):
    for a in range(3):
        model.subject_to(Dot(pos_syms[3 * i + a]) == vel_syms[3 * i + a])
for a in range(3):
    model.subject_to(Dot(pos_syms[3 * M + a]) == ctrl_syms[a])
for i in range(M):
    for a in range(3):
        model.subject_to(Dot(vel_syms[3 * i + a]) == force[i][a])

state_flat = pos_syms + vel_syms
for i in range(NX):
    diff = state_flat[i] - xref_syms[i]
    model.minimize(sp.Rational(1, 2) * wx_syms[i] * diff * diff)
for j in range(NU):
    model.minimize(sp.Rational(1, 2) * wu_syms[j] * ctrl_syms[j] * ctrl_syms[j])

for j in range(NU):
    model.subject_to(ctrl_syms[j] - 1 <= 0)
    model.subject_to(-ctrl_syms[j] - 1 <= 0)
for i in range(M + 1):
    model.subject_to(Y_POS_WALL - pos_syms[3 * i + 1] <= 0, weight=1e3, loss="L2")

model.generate(output_dir, use_fused_riccati=use_fused, integrator_type="RUNGE_KUTTA_4")
elapsed = time.perf_counter() - t0
header_path = os.path.join(output_dir, "chainmassmodel.h")
print("CODEGEN_RESULT:" + json.dumps({"codegen_s": elapsed, "header_bytes": os.path.getsize(header_path)}))
"""


def get_elf_text_bytes(path: Path) -> int:
    out = subprocess.check_output(["size", "-B", str(path)], text=True)
    lines = [line.strip() for line in out.strip().splitlines() if line.strip()]
    if len(lines) >= 2:
        parts = lines[-1].split()
        if parts and parts[0].isdigit():
            return int(parts[0])
    return 0


def find_cxx_compiler() -> str:
    for candidate in (os.environ.get("CXX"), shutil.which("c++"), shutil.which("g++")):
        if candidate:
            return candidate
    raise RuntimeError("No C++ compiler found")


def find_c_compiler() -> str:
    for candidate in (os.environ.get("CC"), shutil.which("cc"), shutil.which("gcc")):
        if candidate:
            return candidate
    raise RuntimeError("No C compiler found")


def run_minisolver_variants_for_nmass(
    minisolver_dir: Path,
    case_data: dict,
    work_root: Path,
    raw_dir: Path,
    codegen_timeout_s: int,
    warmup_episodes: int,
    episodes: int,
) -> list[dict]:
    n_mass = case_data["n_mass"]
    nx = case_data["nx"]
    nu = case_data["nu"]
    nc = case_data["nc"]
    cxx = find_cxx_compiler()
    driver_cpp = ROOT / "targets" / "minisolver" / "src" / "chain_mass_crossover_benchmark.cpp"
    results: list[dict] = []

    for use_fused in (True, False):
        fused_tag = "fused" if use_fused else "unfused"
        gen_dir = work_root / f"nmass_{n_mass}" / f"minisolver_{fused_tag}"
        gen_dir.mkdir(parents=True, exist_ok=True)
        write_cpp_case_header(case_data, gen_dir / "chain_mass_crossover_case.h")

        print(f"[MiniSolver] n_mass={n_mass} (NX={nx}) {fused_tag}: running SymPy codegen...", flush=True)
        t_cg0 = time.perf_counter()
        try:
            proc = subprocess.run(
                [
                    sys.executable,
                    "-c",
                    MINISOLVER_CODEGEN_WORKER,
                    str(minisolver_dir),
                    str(n_mass),
                    "1" if use_fused else "0",
                    str(gen_dir),
                ],
                capture_output=True,
                text=True,
                timeout=codegen_timeout_s,
                check=True,
            )
            cg_meta = None
            for line in proc.stdout.splitlines():
                if line.startswith("CODEGEN_RESULT:"):
                    cg_meta = json.loads(line.split("CODEGEN_RESULT:", 1)[1])
            if cg_meta is None:
                raise RuntimeError(f"Missing CODEGEN_RESULT in stdout:\n{proc.stdout}\n{proc.stderr}")
            codegen_s = float(cg_meta["codegen_s"])
            header_kb = float(cg_meta["header_bytes"]) / 1024.0
        except subprocess.TimeoutExpired:
            elapsed = time.perf_counter() - t_cg0
            print(f"  -> TIMEOUT after {elapsed:.1f}s (limit {codegen_timeout_s}s)", flush=True)
            for matrix_tag in ("custom", "eigen"):
                results.append(
                    {
                        "solver": f"minisolver_{fused_tag}_{matrix_tag}",
                        "family": "minisolver",
                        "riccati": fused_tag,
                        "matrix_backend": "MiniMatrix" if matrix_tag == "custom" else "Eigen",
                        "n_mass": n_mass,
                        "nx": nx,
                        "nu": nu,
                        "nc": nc,
                        "status": f"codegen_timeout>{codegen_timeout_s}s",
                        "codegen_s": elapsed,
                    }
                )
            continue

        print(f"  -> codegen done in {codegen_s:.2f}s (header={header_kb:.1f} KiB)", flush=True)

        for matrix_tag, matrix_flag, matrix_label in (
            ("custom", "-DUSE_CUSTOM_MATRIX", "MiniMatrix"),
            ("eigen", "-DUSE_EIGEN", "Eigen"),
        ):
            solver_name = f"minisolver_{fused_tag}_{matrix_tag}"
            binary_path = gen_dir / f"bench_{solver_name}"
            compile_cmd = [
                cxx,
                "-std=c++17",
                "-O3",
                "-DNDEBUG",
                "-march=native",
                matrix_flag,
                f"-I{gen_dir}",
                f"-I{minisolver_dir / 'include'}",
                "-I/usr/include/eigen3",
                str(driver_cpp),
                "-o",
                str(binary_path),
                "-lm",
            ]
            print(f"  -> compiling {solver_name}...", flush=True)
            t_c0 = time.perf_counter()
            subprocess.run(compile_cmd, check=True)
            compile_s = time.perf_counter() - t_c0
            text_kb = get_elf_text_bytes(binary_path) / 1024.0

            csv_out = raw_dir / f"{solver_name}_nmass{n_mass}.csv"
            run_proc = subprocess.run(
                [
                    str(binary_path),
                    "--warmup-episodes",
                    str(warmup_episodes),
                    "--episodes",
                    str(episodes),
                    "--output",
                    str(csv_out),
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            metrics = json.loads(run_proc.stdout.strip().splitlines()[-1])
            record = {
                "solver": solver_name,
                "family": "minisolver",
                "riccati": fused_tag,
                "matrix_backend": matrix_label,
                "n_mass": n_mass,
                "nx": nx,
                "nu": nu,
                "nc": nc,
                "status": "ok",
                "codegen_s": codegen_s,
                "generated_kb": header_kb,
                "compile_s": compile_s,
                "text_kb": text_kb,
                **metrics,
            }
            print(
                f"     {solver_name}: compile={compile_s:.2f}s text={text_kb:.1f}KiB "
                f"median={record['median_ms']:.3f}ms p95={record['p95_ms']:.3f}ms "
                f"iters={record['avg_iterations']:.2f} success={record['success_rate']:.2f}",
                flush=True,
            )
            results.append(record)
    return results


def build_acados_c_runner_source(model_name: str, case_data: dict) -> str:
    model_upper = model_name.upper()
    m_inter = case_data["m_inter"]
    nx = case_data["nx"]
    dist_rows = ",\n    ".join(f"{{{c_list(row)}}}" for row in case_data["disturbances"])
    return f"""#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "acados_c/ocp_nlp_interface.h"
#include "acados_solver_{model_name}.h"

#define NX {model_upper}_NX
#define NU {model_upper}_NU
#define NP {model_upper}_NP
#define M_INTER {m_inter}
#define HORIZON {HORIZON}
#define STEPS {STEPS}

static const double kTs = {TS:.17g};
static const double kYPosWall = {Y_POS_WALL:.17g};
static const double kXRest[NX] = {{{c_list(case_data["xrest"])}}};
static const double kX0[NX] = {{{c_list(case_data["x0"])}}};
static const double kDist[STEPS][3 * M_INTER] = {{
    {dist_rows}
}};

static int cmp_double(const void *a, const void *b) {{
    const double da = *(const double *)a;
    const double db = *(const double *)b;
    return (da > db) - (da < db);
}}

static double percentile(const double *values, int n, double frac) {{
    if (n <= 0) return 0.0;
    double *tmp = (double *)malloc((size_t)n * sizeof(double));
    memcpy(tmp, values, (size_t)n * sizeof(double));
    qsort(tmp, (size_t)n, sizeof(double), cmp_double);
    const double idx = frac * (double)(n - 1);
    const int lo = (int)floor(idx);
    const int hi = (int)ceil(idx);
    const double w = idx - (double)lo;
    const double out = tmp[lo] * (1.0 - w) + tmp[hi] * w;
    free(tmp);
    return out;
}}

static void chain_rhs(const double *x, const double *u, const double *dist, double *f) {{
    const int pos_dim = 3 * (M_INTER + 1);
    for (int i = 0; i < NX; ++i) f[i] = 0.0;
    for (int i = 0; i < M_INTER; ++i) {{
        for (int a = 0; a < 3; ++a) f[3 * i + a] = x[pos_dim + 3 * i + a];
    }}
    for (int a = 0; a < 3; ++a) f[3 * M_INTER + a] = u[a];
    for (int i = 0; i < M_INTER; ++i) {{
        f[pos_dim + 3 * i + 0] = dist[3 * i + 0];
        f[pos_dim + 3 * i + 1] = dist[3 * i + 1];
        f[pos_dim + 3 * i + 2] = -{GRAVITY:.17g} + dist[3 * i + 2];
    }}
    const double k_over_m = {SPRING / MASS:.17g};
    for (int seg = 0; seg <= M_INTER; ++seg) {{
        double dvec[3];
        for (int a = 0; a < 3; ++a) {{
            dvec[a] = (seg == 0) ? x[3 * seg + a] : (x[3 * seg + a] - x[3 * (seg - 1) + a]);
        }}
        const double norm = sqrt(dvec[0]*dvec[0] + dvec[1]*dvec[1] + dvec[2]*dvec[2] + 1e-12);
        const double scale = k_over_m * (1.0 - {REST_LENGTH:.17g} / norm);
        if (seg < M_INTER) {{
            for (int a = 0; a < 3; ++a) f[pos_dim + 3 * seg + a] -= scale * dvec[a];
        }}
        if (seg > 0) {{
            for (int a = 0; a < 3; ++a) f[pos_dim + 3 * (seg - 1) + a] += scale * dvec[a];
        }}
    }}
}}

static void rk4_plant_step(double *x, const double *u, const double *dist, double dt) {{
    double k1[NX], k2[NX], k3[NX], k4[NX], xt[NX];
    chain_rhs(x, u, dist, k1);
    for (int i = 0; i < NX; ++i) xt[i] = x[i] + 0.5 * dt * k1[i];
    chain_rhs(xt, u, dist, k2);
    for (int i = 0; i < NX; ++i) xt[i] = x[i] + 0.5 * dt * k2[i];
    chain_rhs(xt, u, dist, k3);
    for (int i = 0; i < NX; ++i) xt[i] = x[i] + dt * k3[i];
    chain_rhs(xt, u, dist, k4);
    for (int i = 0; i < NX; ++i) {{
        x[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }}
}}

static void reset_solver_guess(
    ocp_nlp_config *nlp_config,
    ocp_nlp_dims *nlp_dims,
    ocp_nlp_in *nlp_in,
    ocp_nlp_out *nlp_out,
    const double *x0) {{
    double x_stage[NX];
    double u_zero[NU] = {{0.0, 0.0, 0.0}};
    double zero_dist[3 * M_INTER];
    for (int i = 0; i < 3 * M_INTER; ++i) zero_dist[i] = 0.0;
    memcpy(x_stage, x0, sizeof(x_stage));
    for (int k = 0; k < HORIZON; ++k) {{
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, nlp_in, k, "x", x_stage);
        ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, nlp_in, k, "u", u_zero);
        rk4_plant_step(x_stage, u_zero, zero_dist, kTs);
    }}
    ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, nlp_in, HORIZON, "x", x_stage);
}}

int main(int argc, char **argv) {{
    int warmup_episodes = 2;
    int episodes = 10;
    const char *output_csv = NULL;
    for (int i = 1; i < argc; ++i) {{
        if (!strcmp(argv[i], "--warmup-episodes") && i + 1 < argc) {{
            warmup_episodes = atoi(argv[++i]);
        }} else if (!strcmp(argv[i], "--episodes") && i + 1 < argc) {{
            episodes = atoi(argv[++i]);
        }} else if (!strcmp(argv[i], "--output") && i + 1 < argc) {{
            output_csv = argv[++i];
        }} else {{
            fprintf(stderr, "Unknown arg: %s\\n", argv[i]);
            return 2;
        }}
    }}

    {model_name}_solver_capsule *capsule = {model_name}_acados_create_capsule();
    if ({model_name}_acados_create(capsule) != 0) {{
        fprintf(stderr, "acados_create failed\\n");
        return 1;
    }}
    ocp_nlp_config *nlp_config = {model_name}_acados_get_nlp_config(capsule);
    ocp_nlp_dims *nlp_dims = {model_name}_acados_get_nlp_dims(capsule);
    ocp_nlp_in *nlp_in = {model_name}_acados_get_nlp_in(capsule);
    ocp_nlp_out *nlp_out = {model_name}_acados_get_nlp_out(capsule);
    ocp_nlp_solver *nlp_solver = {model_name}_acados_get_nlp_solver(capsule);

    const int total_samples = episodes * STEPS;
    double *times = (double *)calloc((size_t)total_samples, sizeof(double));
    int *statuses = (int *)calloc((size_t)total_samples, sizeof(int));
    int *sqp_iters = (int *)calloc((size_t)total_samples, sizeof(int));
    double *wall_dists = (double *)calloc((size_t)total_samples, sizeof(double));
    double *max_viols = (double *)calloc((size_t)total_samples, sizeof(double));
    double *state_errs = (double *)calloc((size_t)total_samples, sizeof(double));

    int idx = 0;
    for (int ep = -warmup_episodes; ep < episodes; ++ep) {{
        {model_name}_acados_reset(capsule, 1);
        double xcur[NX];
        memcpy(xcur, kX0, sizeof(xcur));
        reset_solver_guess(nlp_config, nlp_dims, nlp_in, nlp_out, xcur);

        for (int step = 0; step < STEPS; ++step) {{
            ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, 0, "lbx", xcur);
            ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, 0, "ubx", xcur);

            struct timespec t0, t1;
            clock_gettime(CLOCK_MONOTONIC, &t0);
            const int status = {model_name}_acados_solve(capsule);
            clock_gettime(CLOCK_MONOTONIC, &t1);
            const double wall_ms =
                (double)(t1.tv_sec - t0.tv_sec) * 1000.0 + (double)(t1.tv_nsec - t0.tv_nsec) * 1e-6;

            int sqp_iter = 0;
            ocp_nlp_get(nlp_solver, "sqp_iter", &sqp_iter);

            double max_u_viol = 0.0;
            double u_stage[NU];
            for (int k = 0; k < HORIZON; ++k) {{
                ocp_nlp_out_get(nlp_config, nlp_dims, nlp_out, k, "u", u_stage);
                for (int j = 0; j < NU; ++j) {{
                    const double v = fabs(u_stage[j]) - 1.0;
                    if (v > max_u_viol) max_u_viol = v;
                }}
            }}

            double u0[NU];
            ocp_nlp_out_get(nlp_config, nlp_dims, nlp_out, 0, "u", u0);
            rk4_plant_step(xcur, u0, kDist[step], kTs);

            // Shift primal guess forward by 1 step for fair warm-start parity
            double x_next[NX], u_next[NU];
            for (int k = 0; k < HORIZON; ++k) {{
                ocp_nlp_out_get(nlp_config, nlp_dims, nlp_out, k + 1, "x", x_next);
                ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, nlp_in, k, "x", x_next);
                if (k < HORIZON - 1) {{
                    ocp_nlp_out_get(nlp_config, nlp_dims, nlp_out, k + 1, "u", u_next);
                    ocp_nlp_out_set(nlp_config, nlp_dims, nlp_out, nlp_in, k, "u", u_next);
                }}
            }}

            if (ep >= 0) {{
                double min_wall = 1e12;
                for (int m = 0; m <= M_INTER; ++m) {{
                    const double d = xcur[3 * m + 1] - kYPosWall;
                    if (d < min_wall) min_wall = d;
                }}
                double err_sq = 0.0;
                for (int j = 0; j < NX; ++j) {{
                    const double diff = xcur[j] - kXRest[j];
                    err_sq += diff * diff;
                }}
                times[idx] = wall_ms;
                statuses[idx] = status;
                sqp_iters[idx] = sqp_iter;
                wall_dists[idx] = min_wall;
                max_viols[idx] = max_u_viol;
                state_errs[idx] = sqrt(err_sq);
                ++idx;
            }}
        }}
    }}

    if (output_csv) {{
        FILE *f = fopen(output_csv, "w");
        if (f) {{
            fprintf(f, "episode,step,status,iterations,time_ms,max_constraint_violation,wall_dist,state_err_l2\\n");
            for (int i = 0; i < total_samples; ++i) {{
                fprintf(f, "%d,%d,%d,%d,%.9f,%.9f,%.9f,%.9f\\n",
                        i / STEPS, i % STEPS, statuses[i], sqp_iters[i],
                        times[i], max_viols[i], wall_dists[i], state_errs[i]);
            }}
            fclose(f);
        }}
    }}

    int success_count = 0;
    double iter_sum = 0.0, time_sum = 0.0, max_ms = 0.0, min_wall = 1e12, max_viol = 0.0, final_err_sum = 0.0;
    int final_err_count = 0;
    for (int i = 0; i < total_samples; ++i) {{
        if (statuses[i] == 0 || statuses[i] == 2) ++success_count;
        iter_sum += (double)sqp_iters[i];
        time_sum += times[i];
        if (times[i] > max_ms) max_ms = times[i];
        if (wall_dists[i] < min_wall) min_wall = wall_dists[i];
        if (max_viols[i] > max_viol) max_viol = max_viols[i];
        if ((i % STEPS) == (STEPS - 1)) {{
            final_err_sum += state_errs[i];
            ++final_err_count;
        }}
    }}

    printf("{{\\"n_mass\\":%d,\\"nx\\":%d,\\"nu\\":%d,\\"nc\\":%d,\\"samples\\":%d,"
           "\\"success_rate\\":%.9f,\\"avg_iterations\\":%.9f,\\"mean_ms\\":%.9f,"
           "\\"median_ms\\":%.9f,\\"p95_ms\\":%.9f,\\"p99_ms\\":%.9f,\\"max_ms\\":%.9f,"
           "\\"min_wall_dist\\":%.9f,\\"max_hard_violation\\":%.9f,\\"final_state_err_l2\\":%.9f}}\\n",
           {case_data["n_mass"]}, NX, NU, {case_data["nc"]}, total_samples,
           total_samples > 0 ? (double)success_count / (double)total_samples : 0.0,
           total_samples > 0 ? iter_sum / (double)total_samples : 0.0,
           total_samples > 0 ? time_sum / (double)total_samples : 0.0,
           percentile(times, total_samples, 0.50),
           percentile(times, total_samples, 0.95),
           percentile(times, total_samples, 0.99),
           max_ms, min_wall, max_viol,
           final_err_count > 0 ? final_err_sum / (double)final_err_count : 0.0);

    free(times);
    free(statuses);
    free(sqp_iters);
    free(wall_dists);
    free(max_viols);
    free(state_errs);
    {model_name}_acados_free(capsule);
    {model_name}_acados_free_capsule(capsule);
    return 0;
}}
"""


def run_acados_variants_for_nmass(
    acados_repo: Path,
    env: dict[str, str],
    case_data: dict,
    work_root: Path,
    raw_dir: Path,
    warmup_episodes: int,
    episodes: int,
) -> list[dict]:
    import numpy as np
    import scipy.linalg
    from acados_template import AcadosOcp, AcadosOcpSolver

    example_root = acados_repo / "examples" / "acados_python" / "chain_mass"
    if str(example_root) not in sys.path:
        sys.path.insert(0, str(example_root))
    from export_disturbed_chain_mass_model import export_disturbed_chain_mass_model

    n_mass = case_data["n_mass"]
    m_inter = case_data["m_inter"]
    nx = case_data["nx"]
    nu = case_data["nu"]
    nc = case_data["nc"]
    ny = nx + nu
    xrest = np.array(case_data["xrest"], dtype=float)
    cc = find_c_compiler()

    variants = [
        ("acados_erk4_balance", "ERK", 4, 1, "BALANCE", HORIZON, 1e-4, 0.0),
        ("acados_erk4_speed", "ERK", 4, 1, "SPEED", HORIZON // 2, 1e-4, 0.0),
        ("acados_irk_official", "IRK", 2, 2, "BALANCE", HORIZON, 1e-5, 1.0),
    ]

    results: list[dict] = []
    for solver_name, int_type, num_stages, num_steps, hpipm_mode, cond_n, tol, l1_zl in variants:
        v_dir = work_root / f"nmass_{n_mass}" / solver_name
        gen_dir = v_dir / "c_generated_code"
        if v_dir.exists():
            shutil.rmtree(v_dir)
        v_dir.mkdir(parents=True, exist_ok=True)

        print(f"[acados] n_mass={n_mass} (NX={nx}) {solver_name}: generating C code...", flush=True)
        t_cg0 = time.perf_counter()
        ocp = AcadosOcp()
        model = export_disturbed_chain_mass_model(n_mass, MASS, SPRING, REST_LENGTH)
        model.name = f"chain_nm{n_mass}_{solver_name}"
        ocp.model = model
        ocp.solver_options.N_horizon = HORIZON
        ocp.cost.cost_type = "LINEAR_LS"
        ocp.cost.cost_type_e = "LINEAR_LS"

        q_diag = np.ones((nx, 1))
        strong_penalty = m_inter + 1
        q_diag[3 * m_inter : 3 * m_inter + 3] = strong_penalty
        q = 2.0 * np.diagflat(q_diag)
        r = 2.0 * np.diagflat(1e-2 * np.ones((nu, 1)))
        ocp.cost.W = scipy.linalg.block_diag(q, r)
        ocp.cost.W_e = q

        vx = np.zeros((ny, nx))
        vx[:nx, :nx] = np.eye(nx)
        vu = np.zeros((ny, nu))
        vu[nx : nx + nu, :] = np.eye(nu)
        ocp.cost.Vx = vx
        ocp.cost.Vu = vu
        ocp.cost.Vx_e = np.eye(nx)
        ocp.cost.yref = np.concatenate([xrest, np.zeros(nu)])
        ocp.cost.yref_e = xrest.copy()

        umax = np.ones((nu,))
        ocp.constraints.lbu = -umax
        ocp.constraints.ubu = umax
        ocp.constraints.idxbu = np.arange(nu)
        ocp.constraints.x0 = np.array(case_data["x0"], dtype=float)
        ocp.parameter_values = np.zeros((3 * m_inter,))

        nbx = m_inter + 1
        jbx = np.zeros((nbx, nx))
        for i in range(nbx):
            jbx[i, 3 * i + 1] = 1.0
        ocp.constraints.Jbx = jbx
        ocp.constraints.lbx = Y_POS_WALL * np.ones((nbx,))
        ocp.constraints.ubx = 1e9 * np.ones((nbx,))
        ocp.constraints.Jsbx = np.eye(nbx)
        ocp.cost.Zl = 1e3 * np.ones((nbx,))
        ocp.cost.Zu = 1e3 * np.ones((nbx,))
        ocp.cost.zl = l1_zl * np.ones((nbx,))
        ocp.cost.zu = l1_zl * np.ones((nbx,))

        ocp.solver_options.qp_solver = "PARTIAL_CONDENSING_HPIPM"
        ocp.solver_options.hessian_approx = "GAUSS_NEWTON"
        ocp.solver_options.integrator_type = int_type
        ocp.solver_options.nlp_solver_type = "SQP"
        ocp.solver_options.nlp_solver_max_iter = 60
        ocp.solver_options.sim_method_num_stages = num_stages
        ocp.solver_options.sim_method_num_steps = num_steps
        ocp.solver_options.qp_solver_cond_N = cond_n
        ocp.solver_options.hpipm_mode = hpipm_mode
        ocp.solver_options.qp_tol = tol
        ocp.solver_options.tol = tol
        ocp.solver_options.tf = HORIZON * TS

        json_file = v_dir / f"acados_ocp_{model.name}.json"
        ocp.code_export_directory = str(gen_dir)
        AcadosOcpSolver.generate(ocp, json_file=str(json_file))
        codegen_s = time.perf_counter() - t_cg0

        generated_bytes = sum(
            p.stat().st_size for p in gen_dir.rglob("*") if p.is_file() and p.suffix in {".c", ".h"}
        )
        generated_kb = generated_bytes / 1024.0

        runner_c = gen_dir / "main_crossover.c"
        runner_c.write_text(build_acados_c_runner_source(model.name, case_data), encoding="utf-8")

        t_c0 = time.perf_counter()
        subprocess.run(["make", "-C", str(gen_dir), "ocp_shared_lib", "-j"], env=env, check=True, stdout=subprocess.DEVNULL)
        ocp_so = gen_dir / f"libacados_ocp_solver_{model.name}.so"
        binary_path = gen_dir / "bench_crossover"
        subprocess.run(
            [
                cc,
                "-O3",
                "-DNDEBUG",
                "-march=native",
                str(runner_c),
                f"-I{gen_dir}",
                f"-I{acados_repo / 'include'}",
                f"-I{acados_repo / 'include' / 'blasfeo' / 'include'}",
                f"-I{acados_repo / 'include' / 'hpipm' / 'include'}",
                f"-L{gen_dir}",
                f"-L{acados_repo / 'lib'}",
                f"-Wl,-rpath,{gen_dir}",
                f"-Wl,-rpath,{acados_repo / 'lib'}",
                f"-lacados_ocp_solver_{model.name}",
                "-lacados",
                "-lhpipm",
                "-lblasfeo",
                "-lm",
                "-o",
                str(binary_path),
            ],
            env=env,
            check=True,
        )
        compile_s = time.perf_counter() - t_c0
        text_kb = (get_elf_text_bytes(binary_path) + get_elf_text_bytes(ocp_so)) / 1024.0

        csv_out = raw_dir / f"{solver_name}_nmass{n_mass}.csv"
        run_proc = subprocess.run(
            [
                str(binary_path),
                "--warmup-episodes",
                str(warmup_episodes),
                "--episodes",
                str(episodes),
                "--output",
                str(csv_out),
            ],
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        metrics = json.loads(run_proc.stdout.strip().splitlines()[-1])
        record = {
            "solver": solver_name,
            "family": "acados",
            "riccati": f"hpipm_{hpipm_mode.lower()}_cond{cond_n}",
            "matrix_backend": "BLASFEO",
            "n_mass": n_mass,
            "nx": nx,
            "nu": nu,
            "nc": nc,
            "status": "ok",
            "codegen_s": codegen_s,
            "generated_kb": generated_kb,
            "compile_s": compile_s,
            "text_kb": text_kb,
            **metrics,
        }
        print(
            f"     {solver_name}: codegen={codegen_s:.2f}s compile={compile_s:.2f}s "
            f"gen_text={text_kb:.1f}KiB (+shared libs) median={record['median_ms']:.3f}ms "
            f"p95={record['p95_ms']:.3f}ms sqp_iters={record['avg_iterations']:.2f}",
            flush=True,
        )
        results.append(record)
    return results


def shared_acados_libs_text_kb(acados_repo: Path) -> float:
    total = 0
    for lib in ("libacados.so", "libhpipm.so", "libblasfeo.so"):
        path = acados_repo / "lib" / lib
        if path.exists():
            total += get_elf_text_bytes(path)
    return total / 1024.0


def fmt(val: object | None, digits: int = 3) -> str:
    if val is None:
        return "-"
    return f"{float(val):.{digits}f}"


def write_crossover_report(
    records: list[dict],
    report_path: Path,
    minisolver_dir: Path,
    acados_repo: Path,
    episodes: int,
    warmup_episodes: int,
) -> None:
    def git_rev(path: Path) -> str:
        try:
            return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=path, text=True).strip()
        except Exception:
            return "unknown"

    shared_libs_kb = shared_acados_libs_text_kb(acados_repo)
    by_key = {(r["n_mass"], r["solver"]): r for r in records}
    nmass_values = sorted({int(r["n_mass"]) for r in records})

    solver_order = [
        "minisolver_fused_custom",
        "minisolver_fused_eigen",
        "minisolver_unfused_custom",
        "minisolver_unfused_eigen",
        "acados_erk4_balance",
        "acados_erk4_speed",
        "acados_irk_official",
    ]

    lines = [
        "# Disturbed Chain-Mass State-Dimension Crossover Report (`NX = 9 -> 27`)",
        "",
        f"Date: {date.today().isoformat()}",
        "",
        "## Provenance & Fairness Contract",
        "",
        f"- `nmpc-bench`: `{git_rev(ROOT)}`",
        f"- `MiniSolver`: `{git_rev(minisolver_dir)}` (`{minisolver_dir}`)",
        f"- `acados`: `{git_rev(acados_repo)}` (`{acados_repo}`)",
        f"- Horizon & discretization: `N = {HORIZON}`, `dt = {TS} s` (`Tf = {HORIZON * TS:.1f} s`), `{STEPS}` closed-loop disturbed steps/episode.",
        f"- Sample size: `{warmup_episodes}` warmup episodes (`{warmup_episodes * STEPS}` untimed solves) + `{episodes}` measured episodes (`{episodes * STEPS}` timed solves per row).",
        "- Plant & disturbance parity: Every solver at a given `n_mass` starts from the exact same 5-step RK4 pulled-back initial state `x0` and experiences the exact same pre-sampled ellipsoid disturbance table and RK4 physical plant step.",
        "- Compiler flags: Both MiniSolver (`c++`) and acados (`cc`) benchmark runners are compiled with `-O3 -DNDEBUG -march=native`.",
        f"- Binary `.text` footprint note: MiniSolver binaries are self-contained static headers (zero external solver `.so`). For `acados`, `Gen .text KiB` counts only the problem-specific `main` + `libacados_ocp_solver_*.so`; linking at runtime additionally requires `{shared_libs_kb:.1f} KiB` of shared `.text` across `libacados.so` + `libhpipm.so` + `libblasfeo.so`.",
        "",
        "## 1. Closed-Loop Latency & Control Quality (`NX = 9, 15, 21, 27`)",
        "",
        "| `n_mass` (`NX`, `NU`, `NC`) | Solver Variant | Status / Success | Avg Iters | Median ms | P95 ms | P99 ms | Max ms | Min Wall Dist | Max Hard Viol | Final `||x-x_ref||_2` |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]

    for nm in nmass_values:
        for sname in solver_order:
            r = by_key.get((nm, sname))
            if r is None:
                continue
            dim_label = f"`{nm}` (`{r['nx']}`, `{r['nu']}`, `{r['nc']}`)"
            if r["status"] != "ok":
                lines.append(
                    f"| {dim_label} | `{sname}` | `{r['status']}` | - | - | - | - | - | - | - | - |"
                )
                continue
            lines.append(
                f"| {dim_label} | `{sname}` | {r['success_rate']:.3f} | {r['avg_iterations']:.2f} | "
                f"{r['median_ms']:.3f} | {r['p95_ms']:.3f} | {r['p99_ms']:.3f} | {r['max_ms']:.3f} | "
                f"{r['min_wall_dist']:.5f} | {r['max_hard_violation']:.2e} | {r['final_state_err_l2']:.5f} |"
            )

    lines.extend(
        [
            "",
            "## 2. Codegen Time, Generated Source Size, Compile Time & `.text` Footprint",
            "",
            "| `n_mass` (`NX`) | Solver Variant | Matrix Backend | Codegen s | Generated Source KiB | C/C++ Compile s | Problem `.text` KiB | Total `.text` incl. Shared Runtime KiB |",
            "|---|---|---|---:|---:|---:|---:|---:|",
        ]
    )

    for nm in nmass_values:
        for sname in solver_order:
            r = by_key.get((nm, sname))
            if r is None:
                continue
            dim_label = f"`{nm}` (`{r['nx']}`)"
            if r["status"] != "ok":
                lines.append(
                    f"| {dim_label} | `{sname}` | `{r['matrix_backend']}` | `{r['status']}` ({r['codegen_s']:.1f}s) | - | - | - | - |"
                )
                continue
            total_text = r["text_kb"] + (shared_libs_kb if r["family"] == "acados" else 0.0)
            lines.append(
                f"| {dim_label} | `{sname}` | `{r['matrix_backend']}` | {r['codegen_s']:.2f} | "
                f"{r['generated_kb']:.1f} | {r['compile_s']:.2f} | {r['text_kb']:.1f} | {total_text:.1f} |"
            )

    lines.extend(
        [
            "",
            "## 3. Pairwise Crossover Summary (`Median ms`)",
            "",
            "| `n_mass` (`NX`) | Best MiniSolver Variant | Best MiniSolver Median ms | `acados_erk4_balance` Median ms | `acados_erk4_speed` Median ms | `MiniMatrix / Eigen` (Unfused) | `Fused / Unfused` (Best Backend) | `acados_erk4_speed / Best MiniSolver` |",
            "|---|---|---:|---:|---:|---:|---:|---:|",
        ]
    )

    for nm in nmass_values:
        nx = by_key[(nm, "acados_erk4_balance")]["nx"]
        mini_candidates = [
            by_key[(nm, s)]
            for s in (
                "minisolver_fused_custom",
                "minisolver_fused_eigen",
                "minisolver_unfused_custom",
                "minisolver_unfused_eigen",
            )
            if (nm, s) in by_key and by_key[(nm, s)]["status"] == "ok"
        ]
        best_mini = min(mini_candidates, key=lambda r: float(r["median_ms"]))
        aca_bal = by_key[(nm, "acados_erk4_balance")]
        aca_spd = by_key[(nm, "acados_erk4_speed")]
        uf_c = by_key.get((nm, "minisolver_unfused_custom"))
        uf_e = by_key.get((nm, "minisolver_unfused_eigen"))
        fu_best_list = [
            by_key[(nm, s)]
            for s in ("minisolver_fused_custom", "minisolver_fused_eigen")
            if (nm, s) in by_key and by_key[(nm, s)]["status"] == "ok"
        ]
        uf_best = min(
            [r for r in (uf_c, uf_e) if r and r["status"] == "ok"],
            key=lambda r: float(r["median_ms"]),
        )
        custom_over_eigen = (
            f"{float(uf_c['median_ms']) / float(uf_e['median_ms']):.2f}x"
            if uf_c and uf_e and uf_c["status"] == "ok" and uf_e["status"] == "ok"
            else "-"
        )
        if fu_best_list:
            fu_best = min(fu_best_list, key=lambda r: float(r["median_ms"]))
            fused_over_unfused = f"{float(fu_best['median_ms']) / float(uf_best['median_ms']):.2f}x"
        else:
            fused_over_unfused = "codegen-cutoff"

        spd_over_mini = float(aca_spd["median_ms"]) / float(best_mini["median_ms"])
        lines.append(
            f"| `{nm}` (`{nx}`) | `{best_mini['solver']}` | {best_mini['median_ms']:.3f} | "
            f"{aca_bal['median_ms']:.3f} | {aca_spd['median_ms']:.3f} | "
            f"{custom_over_eigen} | {fused_over_unfused} | **{spd_over_mini:.2f}x** |"
        )

    lines.extend(
        [
            "",
            "## Files",
            "",
            "- Benchmark orchestrator: `scripts/run_dimension_crossover.py`",
            "- MiniSolver C++ driver: `targets/minisolver/src/chain_mass_crossover_benchmark.cpp`",
            "- Raw per-step CSVs: `results/dimension_crossover_raw/`",
            "- Structured JSON/CSV: `results/dimension_crossover.json`, `results/dimension_crossover.csv`",
        ]
    )

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Run disturbed chain-mass state-dimension crossover benchmark.")
    parser.add_argument("--minisolver-dir", type=Path, default=DEFAULT_MINISOLVER_DIR)
    parser.add_argument("--acados-repo", type=Path, default=DEFAULT_ACADOS_DIR)
    parser.add_argument("--nmass", type=int, nargs="+", default=[3, 4, 5, 6])
    parser.add_argument("--codegen-timeout", type=int, default=90)
    parser.add_argument("--warmup-episodes", type=int, default=2)
    parser.add_argument("--episodes", type=int, default=10)
    args = parser.parse_args()

    env = configure_acados_env(args.acados_repo)
    work_root = ROOT / ".build" / "dimension_crossover"
    raw_dir = ROOT / "results" / "dimension_crossover_raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    all_records: list[dict] = []
    for n_mass in args.nmass:
        print(f"\n==================== n_mass={n_mass} (NX={6*(n_mass-2)+3}) ====================", flush=True)
        case_data = prepare_case_data(args.acados_repo, n_mass)
        all_records.extend(
            run_minisolver_variants_for_nmass(
                args.minisolver_dir,
                case_data,
                work_root,
                raw_dir,
                args.codegen_timeout,
                args.warmup_episodes,
                args.episodes,
            )
        )
        all_records.extend(
            run_acados_variants_for_nmass(
                args.acados_repo,
                env,
                case_data,
                work_root,
                raw_dir,
                args.warmup_episodes,
                args.episodes,
            )
        )

    json_path = ROOT / "results" / "dimension_crossover.json"
    csv_path = ROOT / "results" / "dimension_crossover.csv"
    report_path = ROOT / "results" / "dimension_crossover_report.md"

    json_path.write_text(json.dumps(all_records, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    fieldnames = sorted({k for r in all_records for k in r.keys()})
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_records)

    write_crossover_report(
        all_records,
        report_path,
        args.minisolver_dir,
        args.acados_repo,
        args.episodes,
        args.warmup_episodes,
    )
    print(f"\nwrote {json_path}")
    print(f"wrote {csv_path}")
    print(f"wrote {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
