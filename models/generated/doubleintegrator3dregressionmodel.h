#pragma once
#include "minisolver/core/error_policy.h"
#include "minisolver/core/solver_options.h"
#include "minisolver/core/types.h"
#include "minisolver/integrator/numerical_jacobian.h"
#include "minisolver/matrix/matrix_defs.h"
#include <array>
#include <cmath>
#include <cstdint>

namespace minisolver {

struct DoubleIntegrator3DRegressionModel {
    // --- Constants ---
    static const int NX=6;
    static const int NU=3;
    static const int NC=6;
    static const int NC_BOX=6;
    static const int NC_GEN=0;
    static const int NP=6;

    static constexpr std::uint64_t model_fingerprint = 0xdeee1a3a53988cc5ull;

    static constexpr IntegratorType generated_integrator = IntegratorType::RUNGE_KUTTA_4;

    static constexpr std::array<bool, NC> constraint_has_l1 = {false, false, false, false, false, false};
    static constexpr std::array<bool, NC> constraint_has_l2 = {false, false, false, false, false, false};
    static constexpr bool any_l1_constraints = false;
    static constexpr bool any_l2_constraints = false;
    static constexpr std::array<ConstraintRowMeta, NC> constraint_row_meta = {{
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 0, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 0, -1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 1, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 1, -1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 2, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 2, -1.0}
    }};


    // --- Name Arrays ---
    static constexpr std::array<const char*, NX> state_names = {
        "x",
        "y",
        "z",
        "vx",
        "vy",
        "vz",
    };

    static constexpr std::array<const char*, NU> control_names = {
        "ax",
        "ay",
        "az",
    };

    static constexpr std::array<const char*, NP> param_names = {
        "x_ref",
        "y_ref",
        "z_ref",
        "vx_ref",
        "vy_ref",
        "vz_ref",
    };


    // --- Continuous Dynamics ---
    template<typename T>
    static MSVec<T, NX> dynamics_continuous(
        const MSVec<T, NX>& x_in,
        const MSVec<T, NU>& u_in,
        const MSVec<T, NP>& p_in)
    {
        T vx = x_in(3);
        T vy = x_in(4);
        T vz = x_in(5);
        T ax = u_in(0);
        T ay = u_in(1);
        T az = u_in(2);
        (void)p_in;

        MSVec<T, NX> xdot;
        xdot(0) = vx;
        xdot(1) = vy;
        xdot(2) = vz;
        xdot(3) = ax;
        xdot(4) = ay;
        xdot(5) = az;
        return xdot;

    }

    // --- Continuous Dynamics Jacobians (for implicit integrators) ---
    template<typename T>
    static ContinuousJacobians<T, NX, NU> jacobian_continuous(
        const MSVec<T, NX>& x_in,
        const MSVec<T, NU>& u_in,
        const MSVec<T, NP>& p_in)
    {
        (void)x_in;
        (void)u_in;
        (void)p_in;

        ContinuousJacobians<T, NX, NU> jac;

        // Clear continuous Jacobian packets; nonzero entries are assigned below.
        jac.Jx.setZero();
        jac.Ju.setZero();

        // Jx = df/dx
        jac.Jx(0,3) = 1;
        jac.Jx(1,4) = 1;
        jac.Jx(2,5) = 1;

        // Ju = df/du
        jac.Ju(3,0) = 1;
        jac.Ju(4,1) = 1;
        jac.Ju(5,2) = 1;

        return jac;

    }

    // --- Standalone Integrator Interface ---
    template<typename T>
    static MSVec<T, NX> integrate(
        const MSVec<T, NX>& x_in,
        const MSVec<T, NU>& u_in,
        const MSVec<T, NP>& p_in,
        double dt,
        IntegratorType type)
    {
        switch(type) {
            case IntegratorType::EULER_EXPLICIT:
                return x_in + dynamics_continuous(x_in, u_in, p_in) * dt;

            case IntegratorType::RUNGE_KUTTA_2:
            {
               auto k1 = dynamics_continuous(x_in, u_in, p_in);
               auto k2 = dynamics_continuous<T>(x_in + k1 * (0.5 * dt), u_in, p_in);
               return x_in + k2 * dt;
            }

            case IntegratorType::EULER_IMPLICIT:
            case IntegratorType::GAUSS_LEGENDRE_2:
            case IntegratorType::GAUSS_LEGENDRE_4:
                detail::reject_invalid_argument(
                    "Implicit integrators require minisolver::detail::dispatch_integrate");

            case IntegratorType::RUNGE_KUTTA_4:
            {
               auto k1 = dynamics_continuous(x_in, u_in, p_in);
               auto k2 = dynamics_continuous<T>(x_in + k1 * (0.5 * dt), u_in, p_in);
               auto k3 = dynamics_continuous<T>(x_in + k2 * (0.5 * dt), u_in, p_in);
               auto k4 = dynamics_continuous<T>(x_in + k3 * dt, u_in, p_in);
               return x_in + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (dt / 6.0);
            }

            case IntegratorType::DISCRETE:
                detail::reject_invalid_argument(
                    "DISCRETE integrator requires Next(state) dynamics");
        }
        detail::reject_invalid_argument("Unsupported integrator type");

    }

    // --- Update Soft Constraint Weights ---
    template<typename T>
    static void update_soft_constraint_weights(StageProblemData<T, NC, NP>& ms_prob) {
        (void)ms_prob;
    }


    // --- 1. Value-Only Evaluation (Stage & Terminal) ---
    template<typename T>
    static void eval_stage_values(
        StageIterate<T, NX, NU, NC>& ms_iter,
        const StageProblemData<T, NC, NP>& ms_prob)
    {
        (void)ms_prob;
        T x = ms_iter.x(0);
        T y = ms_iter.x(1);
        T z = ms_iter.x(2);
        T vx = ms_iter.x(3);
        T vy = ms_iter.x(4);
        T vz = ms_iter.x(5);
        T ax = ms_iter.u(0);
        T ay = ms_iter.u(1);
        T az = ms_iter.u(2);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T z_ref = ms_prob.p(2);
        T vx_ref = ms_prob.p(3);
        T vy_ref = ms_prob.p(4);
        T vz_ref = ms_prob.p(5);

        ms_iter.cost_unscaled = 0.050000000000000003*pow(ax, 2) + 0.050000000000000003*pow(ay, 2) + 0.050000000000000003*pow(az, 2) + 2.5*pow(vx - vx_ref, 2) + 2.5*pow(vy - vy_ref, 2) + 2.5*pow(vz - vz_ref, 2) + 15.0*pow(x - x_ref, 2) + 15.0*pow(y - y_ref, 2) + 15.0*pow(z - z_ref, 2);
        ms_iter.cost = ms_iter.cost_unscaled;

        // g_unscaled
        ms_iter.g_unscaled(0,0) = ax - 12.0;
        ms_iter.g_unscaled(1,0) = -ax - 12.0;
        ms_iter.g_unscaled(2,0) = ay - 12.0;
        ms_iter.g_unscaled(3,0) = -ay - 12.0;
        ms_iter.g_unscaled(4,0) = az - 12.0;
        ms_iter.g_unscaled(5,0) = -az - 12.0;
        ms_iter.g_true = ms_iter.g_unscaled;
        ms_iter.g_val = ms_iter.g_unscaled;

    }

    template<typename T>
    static void eval_terminal_values(
        StageIterate<T, NX, NU, NC>& ms_iter,
        const StageProblemData<T, NC, NP>& ms_prob)
    {
        (void)ms_prob;
        T x = ms_iter.x(0);
        T y = ms_iter.x(1);
        T z = ms_iter.x(2);
        T vx = ms_iter.x(3);
        T vy = ms_iter.x(4);
        T vz = ms_iter.x(5);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T z_ref = ms_prob.p(2);
        T vx_ref = ms_prob.p(3);
        T vy_ref = ms_prob.p(4);
        T vz_ref = ms_prob.p(5);

        ms_iter.cost_unscaled = 2.5*pow(vx - vx_ref, 2) + 2.5*pow(vy - vy_ref, 2) + 2.5*pow(vz - vz_ref, 2) + 15.0*pow(x - x_ref, 2) + 15.0*pow(y - y_ref, 2) + 15.0*pow(z - z_ref, 2);
        ms_iter.cost = ms_iter.cost_unscaled;

        // g_unscaled
        ms_iter.g_unscaled(0,0) = -12.0;
        ms_iter.g_unscaled(1,0) = -12.0;
        ms_iter.g_unscaled(2,0) = -12.0;
        ms_iter.g_unscaled(3,0) = -12.0;
        ms_iter.g_unscaled(4,0) = -12.0;
        ms_iter.g_unscaled(5,0) = -12.0;
        ms_iter.g_true = ms_iter.g_unscaled;
        ms_iter.g_val = ms_iter.g_unscaled;
        ms_iter.f_resid.setZero();

    }

    // --- 1.5 SOC Trial Constraint Residuals ---
    template<typename T>
    static void compute_soc_constraints(
        const StageIterate<T, NX, NU, NC>& ms_active,
        const StageProblemData<T, NC, NP>& ms_prob,
        StageIterate<T, NX, NU, NC>& ms_trial)
    {
        eval_stage_values<T>(ms_trial, ms_prob);
        (void)ms_active;

    }

    // --- 2. Discrete Dynamics Linearization & Combined Evaluation (f_resid, A, B) ---
    template<typename T, bool WriteResidual>
    static void eval_dynamics_impl(
        const StageIterate<T, NX, NU, NC>& ms_iter,
        StageIterate<T, NX, NU, NC>* ms_out_iter,
        const StageProblemData<T, NC, NP>& ms_prob,
        IntegratorType type,
        double dt,
        StageLinearization<T, NX, NU, NC, NC_GEN>& ms_lin)
    {
        (void)ms_out_iter;
        (void)ms_iter;
        (void)ms_prob;
        (void)ms_lin;
        (void)dt;
        T x = ms_iter.x(0);
        T y = ms_iter.x(1);
        T z = ms_iter.x(2);
        T vx = ms_iter.x(3);
        T vy = ms_iter.x(4);
        T vz = ms_iter.x(5);
        T ax = ms_iter.u(0);
        T ay = ms_iter.u(1);
        T az = ms_iter.u(2);

        switch(type) {
            case IntegratorType::EULER_EXPLICIT:
            {
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = dt*vx + x;
                    ms_out_iter->f_resid(1) = dt*vy + y;
                    ms_out_iter->f_resid(2) = dt*vz + z;
                    ms_out_iter->f_resid(3) = ax*dt + vx;
                    ms_out_iter->f_resid(4) = ay*dt + vy;
                    ms_out_iter->f_resid(5) = az*dt + vz;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,3) = dt;
                ms_lin.A(1,1) = 1;
                ms_lin.A(1,4) = dt;
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,5) = dt;
                ms_lin.A(3,3) = 1;
                ms_lin.A(4,4) = 1;
                ms_lin.A(5,5) = 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(3,0) = dt;
                ms_lin.B(4,1) = dt;
                ms_lin.B(5,2) = dt;
                return;
            }
            case IntegratorType::RUNGE_KUTTA_2:
            {
                T tmp_d0 = ax*dt;
                T tmp_d1 = ay*dt;
                T tmp_d2 = az*dt;
                T tmp_d3 = 0.5*pow(dt, 2);
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = dt*(0.5*tmp_d0 + vx) + x;
                    ms_out_iter->f_resid(1) = dt*(0.5*tmp_d1 + vy) + y;
                    ms_out_iter->f_resid(2) = dt*(0.5*tmp_d2 + vz) + z;
                    ms_out_iter->f_resid(3) = tmp_d0 + vx;
                    ms_out_iter->f_resid(4) = tmp_d1 + vy;
                    ms_out_iter->f_resid(5) = tmp_d2 + vz;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,3) = dt;
                ms_lin.A(1,1) = 1;
                ms_lin.A(1,4) = dt;
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,5) = dt;
                ms_lin.A(3,3) = 1;
                ms_lin.A(4,4) = 1;
                ms_lin.A(5,5) = 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(0,0) = tmp_d3;
                ms_lin.B(1,1) = tmp_d3;
                ms_lin.B(2,2) = tmp_d3;
                ms_lin.B(3,0) = dt;
                ms_lin.B(4,1) = dt;
                ms_lin.B(5,2) = dt;
                return;
            }
            case IntegratorType::RUNGE_KUTTA_4:
            {
                T tmp_d0 = 3.0*dt;
                T tmp_d1 = 0.16666666666666666*dt;
                T tmp_d2 = 1.0*dt;
                T tmp_d3 = 0.5*pow(dt, 2);
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = tmp_d1*(ax*tmp_d0 + 6*vx) + x;
                    ms_out_iter->f_resid(1) = tmp_d1*(ay*tmp_d0 + 6*vy) + y;
                    ms_out_iter->f_resid(2) = tmp_d1*(az*tmp_d0 + 6*vz) + z;
                    ms_out_iter->f_resid(3) = ax*tmp_d2 + vx;
                    ms_out_iter->f_resid(4) = ay*tmp_d2 + vy;
                    ms_out_iter->f_resid(5) = az*tmp_d2 + vz;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,3) = tmp_d2;
                ms_lin.A(1,1) = 1;
                ms_lin.A(1,4) = tmp_d2;
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,5) = tmp_d2;
                ms_lin.A(3,3) = 1;
                ms_lin.A(4,4) = 1;
                ms_lin.A(5,5) = 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(0,0) = tmp_d3;
                ms_lin.B(1,1) = tmp_d3;
                ms_lin.B(2,2) = tmp_d3;
                ms_lin.B(3,0) = tmp_d2;
                ms_lin.B(4,1) = tmp_d2;
                ms_lin.B(5,2) = tmp_d2;
                return;
            }
            case IntegratorType::EULER_IMPLICIT:
            case IntegratorType::GAUSS_LEGENDRE_2:
            case IntegratorType::GAUSS_LEGENDRE_4:
                detail::reject_invalid_argument("Implicit integrators require minisolver::detail::dispatch_dynamics_linearization");
            case IntegratorType::DISCRETE:
                detail::reject_invalid_argument("DISCRETE integrator requires Next(state) dynamics");
        }
        detail::reject_invalid_argument("Unsupported integrator type");
    }

    template<typename T>
    static void eval_dynamics_linearization(
        const StageIterate<T, NX, NU, NC>& ms_iter,
        const StageProblemData<T, NC, NP>& ms_prob,
        IntegratorType type,
        double dt,
        StageLinearization<T, NX, NU, NC, NC_GEN>& ms_lin)
    {
        eval_dynamics_impl<T, false>(ms_iter, nullptr, ms_prob, type, dt, ms_lin);
    }

    template<typename T>
    static void eval_dynamics_combined(
        StageIterate<T, NX, NU, NC>& ms_iter,
        const StageProblemData<T, NC, NP>& ms_prob,
        IntegratorType type,
        double dt,
        StageLinearization<T, NX, NU, NC, NC_GEN>& ms_lin)
    {
        eval_dynamics_impl<T, true>(ms_iter, &ms_iter, ms_prob, type, dt, ms_lin);
    }

    // --- 3. Stage & Terminal Cost + Constraint Linearization (q, r, Q, R, H, C, D) ---
    template<typename T, int Mode>
    static void eval_stage_linearization(
        const StageIterate<T, NX, NU, NC>& ms_iter,
        const StageProblemData<T, NC, NP>& ms_prob,
        StageLinearization<T, NX, NU, NC, NC_GEN>& ms_lin)
    {
        (void)ms_iter;
        (void)ms_prob;
        T x = ms_iter.x(0);
        T y = ms_iter.x(1);
        T z = ms_iter.x(2);
        T vx = ms_iter.x(3);
        T vy = ms_iter.x(4);
        T vz = ms_iter.x(5);
        T ax = ms_iter.u(0);
        T ay = ms_iter.u(1);
        T az = ms_iter.u(2);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T z_ref = ms_prob.p(2);
        T vx_ref = ms_prob.p(3);
        T vy_ref = ms_prob.p(4);
        T vz_ref = ms_prob.p(5);

        // q
        ms_lin.q(0,0) = 30.0*x - 30.0*x_ref;
        ms_lin.q(1,0) = 30.0*y - 30.0*y_ref;
        ms_lin.q(2,0) = 30.0*z - 30.0*z_ref;
        ms_lin.q(3,0) = 5.0*vx - 5.0*vx_ref;
        ms_lin.q(4,0) = 5.0*vy - 5.0*vy_ref;
        ms_lin.q(5,0) = 5.0*vz - 5.0*vz_ref;

        // r
        ms_lin.r(0,0) = 0.10000000000000001*ax;
        ms_lin.r(1,0) = 0.10000000000000001*ay;
        ms_lin.r(2,0) = 0.10000000000000001*az;

        // Clear Hessian packets; nonzero entries are assigned below.
        ms_lin.Q.setZero();
        ms_lin.R.setZero();
        ms_lin.H.setZero();

        // Q (Mode 0=GN)
        ms_lin.Q(0,0) = 30.0;
        ms_lin.Q(1,1) = 30.0;
        ms_lin.Q(2,2) = 30.0;
        ms_lin.Q(3,3) = 5.0;
        ms_lin.Q(4,4) = 5.0;
        ms_lin.Q(5,5) = 5.0;

        // R (Mode 0=GN)
        ms_lin.R(0,0) = 0.10000000000000001;
        ms_lin.R(1,1) = 0.10000000000000001;
        ms_lin.R(2,2) = 0.10000000000000001;

        // H (Mode 0=GN)
    }

    template<typename T, int Mode>
    static void eval_terminal_linearization(
        const StageIterate<T, NX, NU, NC>& ms_iter,
        const StageProblemData<T, NC, NP>& ms_prob,
        StageLinearization<T, NX, NU, NC, NC_GEN>& ms_lin)
    {
        (void)ms_iter;
        (void)ms_prob;
        T x = ms_iter.x(0);
        T y = ms_iter.x(1);
        T z = ms_iter.x(2);
        T vx = ms_iter.x(3);
        T vy = ms_iter.x(4);
        T vz = ms_iter.x(5);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T z_ref = ms_prob.p(2);
        T vx_ref = ms_prob.p(3);
        T vy_ref = ms_prob.p(4);
        T vz_ref = ms_prob.p(5);

        // Terminal stage has no outgoing dynamics transition.
        ms_lin.A.setZero();
        ms_lin.B.setZero();

        // Clear generated output packets; nonzero entries are assigned below.
        ms_lin.r.setZero();

        // q
        ms_lin.q(0,0) = 30.0*x - 30.0*x_ref;
        ms_lin.q(1,0) = 30.0*y - 30.0*y_ref;
        ms_lin.q(2,0) = 30.0*z - 30.0*z_ref;
        ms_lin.q(3,0) = 5.0*vx - 5.0*vx_ref;
        ms_lin.q(4,0) = 5.0*vy - 5.0*vy_ref;
        ms_lin.q(5,0) = 5.0*vz - 5.0*vz_ref;

        // r

        // Clear Hessian packets; nonzero entries are assigned below.
        ms_lin.Q.setZero();
        ms_lin.R.setZero();
        ms_lin.H.setZero();

        // terminal Q (Mode 0=GN)
        ms_lin.Q(0,0) = 30.0;
        ms_lin.Q(1,1) = 30.0;
        ms_lin.Q(2,2) = 30.0;
        ms_lin.Q(3,3) = 5.0;
        ms_lin.Q(4,4) = 5.0;
        ms_lin.Q(5,5) = 5.0;

        // terminal R (Mode 0=GN)

        // terminal H (Mode 0=GN)
    }

    // --- 4. Sparse Kernels (Generated) ---

    // --- 5. Fused Riccati Kernel (Generated) ---
    // Accumulates A^T*Vxx*A, B^T*Vxx*B, B^T*Vxx*A, A^T*Vx, B^T*Vx into ms_ric.
    template<typename T>
    static void compute_fused_riccati_step(
        const MSMat<T, NX, NX>& Vxx,
        const MSVec<T, NX>& Vx,
        const StageLinearization<T, NX, NU, NC, NC_GEN>& ms_lin,
        StageRiccatiWorkspace<T, NX, NU, NC>& ms_ric)
    {
        (void)Vxx;
        (void)Vx;
        (void)ms_lin;
        (void)ms_ric;
        T P_0_0 = Vxx(0,0);
        T P_0_1 = Vxx(0,1);
        T P_0_2 = Vxx(0,2);
        T P_0_3 = Vxx(0,3);
        T P_0_4 = Vxx(0,4);
        T P_0_5 = Vxx(0,5);
        T P_1_1 = Vxx(1,1);
        T P_1_2 = Vxx(1,2);
        T P_1_3 = Vxx(1,3);
        T P_1_4 = Vxx(1,4);
        T P_1_5 = Vxx(1,5);
        T P_2_2 = Vxx(2,2);
        T P_2_3 = Vxx(2,3);
        T P_2_4 = Vxx(2,4);
        T P_2_5 = Vxx(2,5);
        T P_3_3 = Vxx(3,3);
        T P_3_4 = Vxx(3,4);
        T P_3_5 = Vxx(3,5);
        T P_4_4 = Vxx(4,4);
        T P_4_5 = Vxx(4,5);
        T P_5_5 = Vxx(5,5);
        T p_0 = Vx(0);
        T p_1 = Vx(1);
        T p_2 = Vx(2);
        T p_3 = Vx(3);
        T p_4 = Vx(4);
        T p_5 = Vx(5);
        T A_0_0 = ms_lin.A(0,0);
        T A_0_3 = ms_lin.A(0,3);
        T A_1_1 = ms_lin.A(1,1);
        T A_1_4 = ms_lin.A(1,4);
        T A_2_2 = ms_lin.A(2,2);
        T A_2_5 = ms_lin.A(2,5);
        T A_3_3 = ms_lin.A(3,3);
        T A_4_4 = ms_lin.A(4,4);
        T A_5_5 = ms_lin.A(5,5);
        T B_0_0 = ms_lin.B(0,0);
        T B_1_1 = ms_lin.B(1,1);
        T B_2_2 = ms_lin.B(2,2);
        T B_3_0 = ms_lin.B(3,0);
        T B_4_1 = ms_lin.B(4,1);
        T B_5_2 = ms_lin.B(5,2);

        // CSE Intermediate Variables
        T tmp_ric0 = A_0_0*P_0_1;
        T tmp_ric1 = A_0_0*P_0_2;
        T tmp_ric2 = A_0_3*P_0_0;
        T tmp_ric3 = A_3_3*P_0_3;
        T tmp_ric4 = A_1_1*P_1_2;
        T tmp_ric5 = A_0_3*P_0_1;
        T tmp_ric6 = A_3_3*P_1_3;
        T tmp_ric7 = A_1_4*P_1_1;
        T tmp_ric8 = A_4_4*P_1_4;
        T tmp_ric9 = A_0_3*P_0_2;
        T tmp_ric10 = A_3_3*P_2_3;
        T tmp_ric11 = A_1_4*P_1_2;
        T tmp_ric12 = A_4_4*P_2_4;
        T tmp_ric13 = A_2_5*P_2_2;
        T tmp_ric14 = A_5_5*P_2_5;
        T tmp_ric15 = B_0_0*P_0_0 + B_3_0*P_0_3;
        T tmp_ric16 = B_0_0*P_0_3 + B_3_0*P_3_3;
        T tmp_ric17 = B_0_0*P_0_1 + B_3_0*P_1_3;
        T tmp_ric18 = B_0_0*P_0_4 + B_3_0*P_3_4;
        T tmp_ric19 = B_0_0*P_0_2 + B_3_0*P_2_3;
        T tmp_ric20 = B_0_0*P_0_5 + B_3_0*P_3_5;
        T tmp_ric21 = B_1_1*P_1_1 + B_4_1*P_1_4;
        T tmp_ric22 = B_1_1*P_1_4 + B_4_1*P_4_4;
        T tmp_ric23 = B_1_1*P_1_2 + B_4_1*P_2_4;
        T tmp_ric24 = B_1_1*P_1_5 + B_4_1*P_4_5;
        T tmp_ric25 = B_2_2*P_2_2 + B_5_2*P_2_5;
        T tmp_ric26 = B_2_2*P_2_5 + B_5_2*P_5_5;
        T tmp_ric27 = B_1_1*P_0_1 + B_4_1*P_0_4;
        T tmp_ric28 = B_2_2*P_0_2 + B_5_2*P_0_5;
        T tmp_ric29 = B_2_2*P_1_2 + B_5_2*P_1_5;

        // Accumulate Results
        ms_ric.Q_bar(0,0) += pow(A_0_0, 2)*P_0_0;
        ms_ric.Q_bar(0,1) += A_1_1*tmp_ric0;
        ms_ric.Q_bar(0,2) += A_2_2*tmp_ric1;
        ms_ric.Q_bar(0,3) += A_0_0*tmp_ric2 + A_0_0*tmp_ric3;
        ms_ric.Q_bar(0,4) += A_0_0*A_4_4*P_0_4 + A_1_4*tmp_ric0;
        ms_ric.Q_bar(0,5) += A_0_0*A_5_5*P_0_5 + A_2_5*tmp_ric1;
        ms_ric.Q_bar(1,1) += pow(A_1_1, 2)*P_1_1;
        ms_ric.Q_bar(1,2) += A_2_2*tmp_ric4;
        ms_ric.Q_bar(1,3) += A_1_1*tmp_ric5 + A_1_1*tmp_ric6;
        ms_ric.Q_bar(1,4) += A_1_1*tmp_ric7 + A_1_1*tmp_ric8;
        ms_ric.Q_bar(1,5) += A_1_1*A_5_5*P_1_5 + A_2_5*tmp_ric4;
        ms_ric.Q_bar(2,2) += pow(A_2_2, 2)*P_2_2;
        ms_ric.Q_bar(2,3) += A_2_2*tmp_ric10 + A_2_2*tmp_ric9;
        ms_ric.Q_bar(2,4) += A_2_2*tmp_ric11 + A_2_2*tmp_ric12;
        ms_ric.Q_bar(2,5) += A_2_2*tmp_ric13 + A_2_2*tmp_ric14;
        ms_ric.Q_bar(3,3) += A_0_3*(tmp_ric2 + tmp_ric3) + A_3_3*(A_0_3*P_0_3 + A_3_3*P_3_3);
        ms_ric.Q_bar(3,4) += A_1_4*(tmp_ric5 + tmp_ric6) + A_4_4*(A_0_3*P_0_4 + A_3_3*P_3_4);
        ms_ric.Q_bar(3,5) += A_2_5*(tmp_ric10 + tmp_ric9) + A_5_5*(A_0_3*P_0_5 + A_3_3*P_3_5);
        ms_ric.Q_bar(4,4) += A_1_4*(tmp_ric7 + tmp_ric8) + A_4_4*(A_1_4*P_1_4 + A_4_4*P_4_4);
        ms_ric.Q_bar(4,5) += A_2_5*(tmp_ric11 + tmp_ric12) + A_5_5*(A_1_4*P_1_5 + A_4_4*P_4_5);
        ms_ric.Q_bar(5,5) += A_2_5*(tmp_ric13 + tmp_ric14) + A_5_5*(A_2_5*P_2_5 + A_5_5*P_5_5);
        ms_ric.R_bar(0,0) += B_0_0*tmp_ric15 + B_3_0*tmp_ric16;
        ms_ric.R_bar(0,1) += B_1_1*tmp_ric17 + B_4_1*tmp_ric18;
        ms_ric.R_bar(0,2) += B_2_2*tmp_ric19 + B_5_2*tmp_ric20;
        ms_ric.R_bar(1,1) += B_1_1*tmp_ric21 + B_4_1*tmp_ric22;
        ms_ric.R_bar(1,2) += B_2_2*tmp_ric23 + B_5_2*tmp_ric24;
        ms_ric.R_bar(2,2) += B_2_2*tmp_ric25 + B_5_2*tmp_ric26;
        ms_ric.H_bar(0,0) += A_0_0*tmp_ric15;
        ms_ric.H_bar(0,1) += A_1_1*tmp_ric17;
        ms_ric.H_bar(0,2) += A_2_2*tmp_ric19;
        ms_ric.H_bar(0,3) += A_0_3*tmp_ric15 + A_3_3*tmp_ric16;
        ms_ric.H_bar(0,4) += A_1_4*tmp_ric17 + A_4_4*tmp_ric18;
        ms_ric.H_bar(0,5) += A_2_5*tmp_ric19 + A_5_5*tmp_ric20;
        ms_ric.H_bar(1,0) += A_0_0*tmp_ric27;
        ms_ric.H_bar(1,1) += A_1_1*tmp_ric21;
        ms_ric.H_bar(1,2) += A_2_2*tmp_ric23;
        ms_ric.H_bar(1,3) += A_0_3*tmp_ric27 + A_3_3*(B_1_1*P_1_3 + B_4_1*P_3_4);
        ms_ric.H_bar(1,4) += A_1_4*tmp_ric21 + A_4_4*tmp_ric22;
        ms_ric.H_bar(1,5) += A_2_5*tmp_ric23 + A_5_5*tmp_ric24;
        ms_ric.H_bar(2,0) += A_0_0*tmp_ric28;
        ms_ric.H_bar(2,1) += A_1_1*tmp_ric29;
        ms_ric.H_bar(2,2) += A_2_2*tmp_ric25;
        ms_ric.H_bar(2,3) += A_0_3*tmp_ric28 + A_3_3*(B_2_2*P_2_3 + B_5_2*P_3_5);
        ms_ric.H_bar(2,4) += A_1_4*tmp_ric29 + A_4_4*(B_2_2*P_2_4 + B_5_2*P_4_5);
        ms_ric.H_bar(2,5) += A_2_5*tmp_ric25 + A_5_5*tmp_ric26;
        ms_ric.q_bar(0,0) += A_0_0*p_0;
        ms_ric.q_bar(1,0) += A_1_1*p_1;
        ms_ric.q_bar(2,0) += A_2_2*p_2;
        ms_ric.q_bar(3,0) += A_0_3*p_0 + A_3_3*p_3;
        ms_ric.q_bar(4,0) += A_1_4*p_1 + A_4_4*p_4;
        ms_ric.q_bar(5,0) += A_2_5*p_2 + A_5_5*p_5;
        ms_ric.r_bar(0,0) += B_0_0*p_0 + B_3_0*p_3;
        ms_ric.r_bar(1,0) += B_1_1*p_1 + B_4_1*p_4;
        ms_ric.r_bar(2,0) += B_2_2*p_2 + B_5_2*p_5;

        // Fill Lower Triangles (Symmetry)
        ms_ric.Q_bar(1,0) = ms_ric.Q_bar(0,1);
        ms_ric.Q_bar(2,0) = ms_ric.Q_bar(0,2);
        ms_ric.Q_bar(3,0) = ms_ric.Q_bar(0,3);
        ms_ric.Q_bar(4,0) = ms_ric.Q_bar(0,4);
        ms_ric.Q_bar(5,0) = ms_ric.Q_bar(0,5);
        ms_ric.Q_bar(2,1) = ms_ric.Q_bar(1,2);
        ms_ric.Q_bar(3,1) = ms_ric.Q_bar(1,3);
        ms_ric.Q_bar(4,1) = ms_ric.Q_bar(1,4);
        ms_ric.Q_bar(5,1) = ms_ric.Q_bar(1,5);
        ms_ric.Q_bar(3,2) = ms_ric.Q_bar(2,3);
        ms_ric.Q_bar(4,2) = ms_ric.Q_bar(2,4);
        ms_ric.Q_bar(5,2) = ms_ric.Q_bar(2,5);
        ms_ric.Q_bar(4,3) = ms_ric.Q_bar(3,4);
        ms_ric.Q_bar(5,3) = ms_ric.Q_bar(3,5);
        ms_ric.Q_bar(5,4) = ms_ric.Q_bar(4,5);
        ms_ric.R_bar(1,0) = ms_ric.R_bar(0,1);
        ms_ric.R_bar(2,0) = ms_ric.R_bar(0,2);
        ms_ric.R_bar(2,1) = ms_ric.R_bar(1,2);

    }

};

} // namespace minisolver
