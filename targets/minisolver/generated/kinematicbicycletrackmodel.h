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

struct KinematicBicycleTrackModel {
    // --- Constants ---
    static const int NX=5;
    static const int NU=2;
    static const int NC=10;
    static const int NC_BOX=8;
    static const int NC_GEN=2;
    static const int NP=10;

    static constexpr std::uint64_t model_fingerprint = 0xb1edb92e9b91eb18ull;

    static constexpr IntegratorType generated_integrator = IntegratorType::RUNGE_KUTTA_4;

    static constexpr std::array<bool, NC> constraint_has_l1 = {false, false, false, false, false, false, false, false, false, false};
    static constexpr std::array<bool, NC> constraint_has_l2 = {false, false, false, false, false, false, false, false, false, false};
    static constexpr bool any_l1_constraints = false;
    static constexpr bool any_l2_constraints = false;
    static constexpr std::array<ConstraintRowMeta, NC> constraint_row_meta = {{
        ConstraintRowMeta{ConstraintRowKind::GENERAL, 0, 0.0},
        ConstraintRowMeta{ConstraintRowKind::GENERAL, 1, 0.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_STATE, 3, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_STATE, 3, -1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_STATE, 4, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_STATE, 4, -1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 0, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 0, -1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 1, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 1, -1.0}
    }};


    // --- Name Arrays ---
    static constexpr std::array<const char*, NX> state_names = {
        "x",
        "y",
        "psi",
        "v",
        "delta",
    };

    static constexpr std::array<const char*, NU> control_names = {
        "a",
        "delta_rate",
    };

    static constexpr std::array<const char*, NP> param_names = {
        "x_ref",
        "y_ref",
        "psi_ref",
        "v_ref",
        "n_x",
        "n_y",
        "w_left",
        "w_right",
        "wheelbase",
        "delta_max",
    };


    // --- Continuous Dynamics ---
    template<typename T>
    static MSVec<T, NX> dynamics_continuous(
        const MSVec<T, NX>& x_in,
        const MSVec<T, NU>& u_in,
        const MSVec<T, NP>& p_in)
    {
        T psi = x_in(2);
        T v = x_in(3);
        T delta = x_in(4);
        T a = u_in(0);
        T delta_rate = u_in(1);
        T wheelbase = p_in(8);

        MSVec<T, NX> xdot;
        xdot(0) = v*cos(psi);
        xdot(1) = v*sin(psi);
        xdot(2) = v*tan(delta)/wheelbase;
        xdot(3) = a;
        xdot(4) = delta_rate;
        return xdot;

    }

    // --- Continuous Dynamics Jacobians (for implicit integrators) ---
    template<typename T>
    static ContinuousJacobians<T, NX, NU> jacobian_continuous(
        const MSVec<T, NX>& x_in,
        const MSVec<T, NU>& u_in,
        const MSVec<T, NP>& p_in)
    {
        T psi = x_in(2);
        T v = x_in(3);
        T delta = x_in(4);
        (void)u_in;
        T wheelbase = p_in(8);

        ContinuousJacobians<T, NX, NU> jac;
        T tmp_jc0 = sin(psi);
        T tmp_jc1 = cos(psi);
        T tmp_jc2 = tan(delta);
        T tmp_jc3 = 1.0/wheelbase;

        // Clear continuous Jacobian packets; nonzero entries are assigned below.
        jac.Jx.setZero();
        jac.Ju.setZero();

        // Jx = df/dx
        jac.Jx(0,2) = -tmp_jc0*v;
        jac.Jx(0,3) = tmp_jc1;
        jac.Jx(1,2) = tmp_jc1*v;
        jac.Jx(1,3) = tmp_jc0;
        jac.Jx(2,3) = tmp_jc2*tmp_jc3;
        jac.Jx(2,4) = tmp_jc3*v*(pow(tmp_jc2, 2) + 1);

        // Ju = df/du
        jac.Ju(3,0) = 1;
        jac.Ju(4,1) = 1;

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
        T psi = ms_iter.x(2);
        T v = ms_iter.x(3);
        T delta = ms_iter.x(4);
        T a = ms_iter.u(0);
        T delta_rate = ms_iter.u(1);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T psi_ref = ms_prob.p(2);
        T v_ref = ms_prob.p(3);
        T n_x = ms_prob.p(4);
        T n_y = ms_prob.p(5);
        T w_left = ms_prob.p(6);
        T w_right = ms_prob.p(7);
        T delta_max = ms_prob.p(9);

        T tmp_v0 = x - x_ref;
        T tmp_v1 = y - y_ref;
        T tmp_v2 = psi - psi_ref;
        T tmp_v3 = n_x*tmp_v0 + n_y*tmp_v1;
        ms_iter.cost_unscaled = 0.025000000000000001*pow(a, 2) + 0.25*pow(delta, 2) + 0.025000000000000001*pow(delta_rate, 2) + 10.0*pow(tmp_v0, 2) + 10.0*pow(tmp_v1, 2) + pow(v - v_ref, 2) + 2.5*pow(atan2(sin(tmp_v2), cos(tmp_v2)), 2);
        ms_iter.cost = ms_iter.cost_unscaled;

        // g_unscaled
        ms_iter.g_unscaled(0,0) = tmp_v3 - w_left;
        ms_iter.g_unscaled(1,0) = -tmp_v3 - w_right;
        ms_iter.g_unscaled(2,0) = v - 12.0;
        ms_iter.g_unscaled(3,0) = 0.10000000000000001 - v;
        ms_iter.g_unscaled(4,0) = delta - delta_max;
        ms_iter.g_unscaled(5,0) = -delta - delta_max;
        ms_iter.g_unscaled(6,0) = a - 15.0;
        ms_iter.g_unscaled(7,0) = -a - 15.0;
        ms_iter.g_unscaled(8,0) = delta_rate - 6.0;
        ms_iter.g_unscaled(9,0) = -delta_rate - 6.0;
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
        T psi = ms_iter.x(2);
        T v = ms_iter.x(3);
        T delta = ms_iter.x(4);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T psi_ref = ms_prob.p(2);
        T v_ref = ms_prob.p(3);
        T n_x = ms_prob.p(4);
        T n_y = ms_prob.p(5);
        T w_left = ms_prob.p(6);
        T w_right = ms_prob.p(7);
        T delta_max = ms_prob.p(9);

        T tmp_v0 = x - x_ref;
        T tmp_v1 = y - y_ref;
        T tmp_v2 = psi - psi_ref;
        T tmp_v3 = n_x*tmp_v0 + n_y*tmp_v1;
        ms_iter.cost_unscaled = 0.25*pow(delta, 2) + 10.0*pow(tmp_v0, 2) + 10.0*pow(tmp_v1, 2) + pow(v - v_ref, 2) + 2.5*pow(atan2(sin(tmp_v2), cos(tmp_v2)), 2);
        ms_iter.cost = ms_iter.cost_unscaled;

        // g_unscaled
        ms_iter.g_unscaled(0,0) = tmp_v3 - w_left;
        ms_iter.g_unscaled(1,0) = -tmp_v3 - w_right;
        ms_iter.g_unscaled(2,0) = v - 12.0;
        ms_iter.g_unscaled(3,0) = 0.10000000000000001 - v;
        ms_iter.g_unscaled(4,0) = delta - delta_max;
        ms_iter.g_unscaled(5,0) = -delta - delta_max;
        ms_iter.g_unscaled(6,0) = -15.0;
        ms_iter.g_unscaled(7,0) = -15.0;
        ms_iter.g_unscaled(8,0) = -6.0;
        ms_iter.g_unscaled(9,0) = -6.0;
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
        T psi = ms_iter.x(2);
        T v = ms_iter.x(3);
        T delta = ms_iter.x(4);
        T a = ms_iter.u(0);
        T delta_rate = ms_iter.u(1);
        T wheelbase = ms_prob.p(8);

        switch(type) {
            case IntegratorType::EULER_EXPLICIT:
            {
                T tmp_d0 = dt*cos(psi);
                T tmp_d1 = tmp_d0*v;
                T tmp_d2 = dt*sin(psi);
                T tmp_d3 = tmp_d2*v;
                T tmp_d4 = tan(delta);
                T tmp_d5 = dt/wheelbase;
                T tmp_d6 = tmp_d4*tmp_d5;
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = tmp_d1 + x;
                    ms_out_iter->f_resid(1) = tmp_d3 + y;
                    ms_out_iter->f_resid(2) = psi + tmp_d6*v;
                    ms_out_iter->f_resid(3) = a*dt + v;
                    ms_out_iter->f_resid(4) = delta + delta_rate*dt;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,2) = -tmp_d3;
                ms_lin.A(0,3) = tmp_d0;
                ms_lin.A(1,1) = 1;
                ms_lin.A(1,2) = tmp_d1;
                ms_lin.A(1,3) = tmp_d2;
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,3) = tmp_d6;
                ms_lin.A(2,4) = tmp_d5*v*(pow(tmp_d4, 2) + 1);
                ms_lin.A(3,3) = 1;
                ms_lin.A(4,4) = 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(3,0) = dt;
                ms_lin.B(4,1) = dt;
                return;
            }
            case IntegratorType::RUNGE_KUTTA_2:
            {
                T tmp_d0 = a*dt;
                T tmp_d1 = 0.5*tmp_d0 + v;
                T tmp_d2 = tan(delta);
                T tmp_d3 = 1.0/wheelbase;
                T tmp_d4 = dt*tmp_d3;
                T tmp_d5 = psi + 0.5*tmp_d2*tmp_d4*v;
                T tmp_d6 = cos(tmp_d5);
                T tmp_d7 = dt*tmp_d1*tmp_d6;
                T tmp_d8 = sin(tmp_d5);
                T tmp_d9 = dt*tmp_d8;
                T tmp_d10 = tmp_d1*tmp_d9;
                T tmp_d11 = delta_rate*dt;
                T tmp_d12 = tan(delta + 0.5*tmp_d11);
                T tmp_d13 = tmp_d12*tmp_d4;
                T tmp_d14 = 0.5*pow(dt, 2);
                T tmp_d15 = tmp_d14*tmp_d8;
                T tmp_d16 = tmp_d1*tmp_d3;
                T tmp_d17 = tmp_d16*tmp_d2;
                T tmp_d18 = tmp_d16*v*(pow(tmp_d2, 2) + 1);
                T tmp_d19 = tmp_d14*tmp_d6;
                T tmp_d20 = tmp_d1*(pow(tmp_d12, 2) + 1);
                T tmp_d21 = tmp_d14*tmp_d3;
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = tmp_d7 + x;
                    ms_out_iter->f_resid(1) = tmp_d10 + y;
                    ms_out_iter->f_resid(2) = psi + tmp_d1*tmp_d13;
                    ms_out_iter->f_resid(3) = tmp_d0 + v;
                    ms_out_iter->f_resid(4) = delta + tmp_d11;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,2) = -tmp_d10;
                ms_lin.A(0,3) = dt*tmp_d6 - tmp_d15*tmp_d17;
                ms_lin.A(0,4) = -tmp_d15*tmp_d18;
                ms_lin.A(1,1) = 1;
                ms_lin.A(1,2) = tmp_d7;
                ms_lin.A(1,3) = tmp_d17*tmp_d19 + tmp_d9;
                ms_lin.A(1,4) = tmp_d18*tmp_d19;
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,3) = tmp_d13;
                ms_lin.A(2,4) = tmp_d20*tmp_d4;
                ms_lin.A(3,3) = 1;
                ms_lin.A(4,4) = 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(0,0) = tmp_d19;
                ms_lin.B(1,0) = tmp_d15;
                ms_lin.B(2,0) = tmp_d12*tmp_d21;
                ms_lin.B(2,1) = tmp_d20*tmp_d21;
                ms_lin.B(3,0) = dt;
                ms_lin.B(4,1) = dt;
                return;
            }
            case IntegratorType::RUNGE_KUTTA_4:
            {
                T tmp_d0 = cos(psi);
                T tmp_d1 = a*dt;
                T tmp_d2 = 0.5*tmp_d1 + v;
                T tmp_d3 = tan(delta);
                T tmp_d4 = 1.0/wheelbase;
                T tmp_d5 = tmp_d3*tmp_d4;
                T tmp_d6 = tmp_d5*v;
                T tmp_d7 = 0.5*dt*tmp_d6 + psi;
                T tmp_d8 = cos(tmp_d7);
                T tmp_d9 = 2*tmp_d8;
                T tmp_d10 = tmp_d1 + v;
                T tmp_d11 = delta_rate*dt;
                T tmp_d12 = tan(delta + 0.5*tmp_d11);
                T tmp_d13 = tmp_d12*tmp_d4;
                T tmp_d14 = dt*tmp_d13;
                T tmp_d15 = tmp_d14*tmp_d2;
                T tmp_d16 = psi + tmp_d15;
                T tmp_d17 = cos(tmp_d16);
                T tmp_d18 = tmp_d10*tmp_d17;
                T tmp_d19 = psi + 0.5*tmp_d15;
                T tmp_d20 = cos(tmp_d19);
                T tmp_d21 = 2*tmp_d20;
                T tmp_d22 = 0.16666666666666666*dt;
                T tmp_d23 = tmp_d22*(tmp_d0*v + tmp_d18 + tmp_d2*tmp_d21 + tmp_d2*tmp_d9);
                T tmp_d24 = sin(psi);
                T tmp_d25 = sin(tmp_d7);
                T tmp_d26 = 2*tmp_d25;
                T tmp_d27 = sin(tmp_d16);
                T tmp_d28 = tmp_d10*tmp_d27;
                T tmp_d29 = sin(tmp_d19);
                T tmp_d30 = 2*tmp_d29;
                T tmp_d31 = tmp_d2*tmp_d26 + tmp_d2*tmp_d30 + tmp_d24*v + tmp_d28;
                T tmp_d32 = tan(delta + tmp_d11);
                T tmp_d33 = tmp_d32*tmp_d4;
                T tmp_d34 = 4*tmp_d13;
                T tmp_d35 = 1.0*dt;
                T tmp_d36 = tmp_d25*tmp_d35;
                T tmp_d37 = tmp_d2*tmp_d5;
                T tmp_d38 = tmp_d29*tmp_d35;
                T tmp_d39 = tmp_d13*tmp_d2;
                T tmp_d40 = tmp_d4*v*(pow(tmp_d3, 2) + 1);
                T tmp_d41 = tmp_d2*tmp_d40;
                T tmp_d42 = tmp_d4*(pow(tmp_d12, 2) + 1);
                T tmp_d43 = pow(tmp_d2, 2)*tmp_d42;
                T tmp_d44 = tmp_d2*tmp_d42;
                T tmp_d45 = dt*tmp_d44;
                T tmp_d46 = tmp_d35*tmp_d8;
                T tmp_d47 = tmp_d20*tmp_d35;
                T tmp_d48 = tmp_d10*tmp_d4*(pow(tmp_d32, 2) + 1);
                T tmp_d49 = 0.5*pow(dt, 2);
                T tmp_d50 = tmp_d13*tmp_d49;
                T tmp_d51 = tmp_d29*tmp_d49;
                T tmp_d52 = tmp_d44*tmp_d49;
                T tmp_d53 = tmp_d20*tmp_d49;
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = tmp_d23 + x;
                    ms_out_iter->f_resid(1) = tmp_d22*tmp_d31 + y;
                    ms_out_iter->f_resid(2) = psi + tmp_d22*(tmp_d10*tmp_d33 + tmp_d2*tmp_d34 + tmp_d6);
                    ms_out_iter->f_resid(3) = 1.0*tmp_d1 + v;
                    ms_out_iter->f_resid(4) = delta + 1.0*tmp_d11;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,2) = -tmp_d22*tmp_d31;
                ms_lin.A(0,3) = tmp_d22*(tmp_d0 - tmp_d14*tmp_d28 + tmp_d17 + tmp_d21 - tmp_d36*tmp_d37 - tmp_d38*tmp_d39 + tmp_d9);
                ms_lin.A(0,4) = tmp_d22*(-tmp_d28*tmp_d45 - tmp_d36*tmp_d41 - tmp_d38*tmp_d43);
                ms_lin.A(1,1) = 1;
                ms_lin.A(1,2) = tmp_d23;
                ms_lin.A(1,3) = tmp_d22*(tmp_d14*tmp_d18 + tmp_d24 + tmp_d26 + tmp_d27 + tmp_d30 + tmp_d37*tmp_d46 + tmp_d39*tmp_d47);
                ms_lin.A(1,4) = tmp_d22*(tmp_d18*tmp_d45 + tmp_d41*tmp_d46 + tmp_d43*tmp_d47);
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,3) = tmp_d22*(tmp_d33 + tmp_d34 + tmp_d5);
                ms_lin.A(2,4) = tmp_d22*(tmp_d40 + 4*tmp_d44 + tmp_d48);
                ms_lin.A(3,3) = 1;
                ms_lin.A(4,4) = 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(0,0) = tmp_d22*(dt*tmp_d17 - tmp_d28*tmp_d50 - tmp_d39*tmp_d51 + tmp_d46 + tmp_d47);
                ms_lin.B(0,1) = tmp_d22*(-tmp_d28*tmp_d52 - tmp_d43*tmp_d51);
                ms_lin.B(1,0) = tmp_d22*(dt*tmp_d27 + tmp_d18*tmp_d50 + tmp_d36 + tmp_d38 + tmp_d39*tmp_d53);
                ms_lin.B(1,1) = tmp_d22*(tmp_d18*tmp_d52 + tmp_d43*tmp_d53);
                ms_lin.B(2,0) = tmp_d22*(dt*tmp_d33 + 2.0*tmp_d14);
                ms_lin.B(2,1) = tmp_d22*(dt*tmp_d48 + 2.0*tmp_d45);
                ms_lin.B(3,0) = tmp_d35;
                ms_lin.B(4,1) = tmp_d35;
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
        T psi = ms_iter.x(2);
        T v = ms_iter.x(3);
        T delta = ms_iter.x(4);
        T a = ms_iter.u(0);
        T delta_rate = ms_iter.u(1);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T psi_ref = ms_prob.p(2);
        T v_ref = ms_prob.p(3);
        T n_x = ms_prob.p(4);
        T n_y = ms_prob.p(5);

        T tmp_l0 = psi - psi_ref;
        T tmp_l1 = sin(tmp_l0);
        T tmp_l2 = cos(tmp_l0);
        T tmp_l3 = pow(tmp_l1, 2);
        T tmp_l4 = pow(tmp_l2, 2);
        T tmp_l5 = 1.0/(tmp_l3 + tmp_l4);
        T tmp_l6 = tmp_l3*tmp_l5;
        T tmp_l7 = tmp_l4*tmp_l5;
        T tmp_l8 = 5.0*tmp_l6 + 5.0*tmp_l7;

        // Clear generated output packets; nonzero entries are assigned below.
        ms_lin.C.setZero();
        ms_lin.D.setZero();

        // q
        ms_lin.q(0,0) = 20.0*x - 20.0*x_ref;
        ms_lin.q(1,0) = 20.0*y - 20.0*y_ref;
        ms_lin.q(2,0) = tmp_l8*atan2(tmp_l1, tmp_l2);
        ms_lin.q(3,0) = 2*v - 2*v_ref;
        ms_lin.q(4,0) = 0.5*delta;

        // r
        ms_lin.r(0,0) = 0.050000000000000003*a;
        ms_lin.r(1,0) = 0.050000000000000003*delta_rate;

        // C
        ms_lin.C(0,0) = n_x;
        ms_lin.C(0,1) = n_y;
        ms_lin.C(1,0) = -n_x;
        ms_lin.C(1,1) = -n_y;

        // D

        // Clear Hessian packets; nonzero entries are assigned below.
        ms_lin.Q.setZero();
        ms_lin.R.setZero();
        ms_lin.H.setZero();

        // Q (Mode 0=GN)
        ms_lin.Q(0,0) = 20.0;
        ms_lin.Q(1,1) = 20.0;
        ms_lin.Q(2,2) = tmp_l8*(tmp_l6 + tmp_l7);
        ms_lin.Q(3,3) = 2;
        ms_lin.Q(4,4) = 0.5;

        // R (Mode 0=GN)
        ms_lin.R(0,0) = 0.050000000000000003;
        ms_lin.R(1,1) = 0.050000000000000003;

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
        T psi = ms_iter.x(2);
        T v = ms_iter.x(3);
        T delta = ms_iter.x(4);
        T x_ref = ms_prob.p(0);
        T y_ref = ms_prob.p(1);
        T psi_ref = ms_prob.p(2);
        T v_ref = ms_prob.p(3);
        T n_x = ms_prob.p(4);
        T n_y = ms_prob.p(5);

        T tmp_l0 = psi - psi_ref;
        T tmp_l1 = sin(tmp_l0);
        T tmp_l2 = cos(tmp_l0);
        T tmp_l3 = pow(tmp_l1, 2);
        T tmp_l4 = pow(tmp_l2, 2);
        T tmp_l5 = 1.0/(tmp_l3 + tmp_l4);
        T tmp_l6 = tmp_l3*tmp_l5;
        T tmp_l7 = tmp_l4*tmp_l5;
        T tmp_l8 = 5.0*tmp_l6 + 5.0*tmp_l7;

        // Terminal stage has no outgoing dynamics transition.
        ms_lin.A.setZero();
        ms_lin.B.setZero();

        // Clear generated output packets; nonzero entries are assigned below.
        ms_lin.r.setZero();
        ms_lin.C.setZero();
        ms_lin.D.setZero();

        // q
        ms_lin.q(0,0) = 20.0*x - 20.0*x_ref;
        ms_lin.q(1,0) = 20.0*y - 20.0*y_ref;
        ms_lin.q(2,0) = tmp_l8*atan2(tmp_l1, tmp_l2);
        ms_lin.q(3,0) = 2*v - 2*v_ref;
        ms_lin.q(4,0) = 0.5*delta;

        // r

        // C
        ms_lin.C(0,0) = n_x;
        ms_lin.C(0,1) = n_y;
        ms_lin.C(1,0) = -n_x;
        ms_lin.C(1,1) = -n_y;

        // D

        // Clear Hessian packets; nonzero entries are assigned below.
        ms_lin.Q.setZero();
        ms_lin.R.setZero();
        ms_lin.H.setZero();

        // terminal Q (Mode 0=GN)
        ms_lin.Q(0,0) = 20.0;
        ms_lin.Q(1,1) = 20.0;
        ms_lin.Q(2,2) = tmp_l8*(tmp_l6 + tmp_l7);
        ms_lin.Q(3,3) = 2;
        ms_lin.Q(4,4) = 0.5;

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
        T P_1_1 = Vxx(1,1);
        T P_1_2 = Vxx(1,2);
        T P_1_3 = Vxx(1,3);
        T P_1_4 = Vxx(1,4);
        T P_2_2 = Vxx(2,2);
        T P_2_3 = Vxx(2,3);
        T P_2_4 = Vxx(2,4);
        T P_3_3 = Vxx(3,3);
        T P_3_4 = Vxx(3,4);
        T P_4_4 = Vxx(4,4);
        T p_0 = Vx(0);
        T p_1 = Vx(1);
        T p_2 = Vx(2);
        T p_3 = Vx(3);
        T p_4 = Vx(4);
        T A_0_0 = ms_lin.A(0,0);
        T A_0_2 = ms_lin.A(0,2);
        T A_0_3 = ms_lin.A(0,3);
        T A_0_4 = ms_lin.A(0,4);
        T A_1_1 = ms_lin.A(1,1);
        T A_1_2 = ms_lin.A(1,2);
        T A_1_3 = ms_lin.A(1,3);
        T A_1_4 = ms_lin.A(1,4);
        T A_2_2 = ms_lin.A(2,2);
        T A_2_3 = ms_lin.A(2,3);
        T A_2_4 = ms_lin.A(2,4);
        T A_3_3 = ms_lin.A(3,3);
        T A_4_4 = ms_lin.A(4,4);
        T B_0_0 = ms_lin.B(0,0);
        T B_0_1 = ms_lin.B(0,1);
        T B_1_0 = ms_lin.B(1,0);
        T B_1_1 = ms_lin.B(1,1);
        T B_2_0 = ms_lin.B(2,0);
        T B_2_1 = ms_lin.B(2,1);
        T B_3_0 = ms_lin.B(3,0);
        T B_4_1 = ms_lin.B(4,1);

        // CSE Intermediate Variables
        T tmp_ric0 = A_0_2*P_0_0;
        T tmp_ric1 = A_1_2*P_0_1;
        T tmp_ric2 = A_2_2*P_0_2;
        T tmp_ric3 = A_0_3*P_0_0;
        T tmp_ric4 = A_1_3*P_0_1;
        T tmp_ric5 = A_2_3*P_0_2;
        T tmp_ric6 = A_3_3*P_0_3;
        T tmp_ric7 = A_0_4*P_0_0;
        T tmp_ric8 = A_1_4*P_0_1;
        T tmp_ric9 = A_2_4*P_0_2;
        T tmp_ric10 = A_4_4*P_0_4;
        T tmp_ric11 = A_0_2*P_0_1;
        T tmp_ric12 = A_1_2*P_1_1;
        T tmp_ric13 = A_2_2*P_1_2;
        T tmp_ric14 = A_0_3*P_0_1;
        T tmp_ric15 = A_1_3*P_1_1;
        T tmp_ric16 = A_2_3*P_1_2;
        T tmp_ric17 = A_3_3*P_1_3;
        T tmp_ric18 = A_0_4*P_0_1;
        T tmp_ric19 = A_1_4*P_1_1;
        T tmp_ric20 = A_2_4*P_1_2;
        T tmp_ric21 = A_4_4*P_1_4;
        T tmp_ric22 = tmp_ric0 + tmp_ric1 + tmp_ric2;
        T tmp_ric23 = tmp_ric11 + tmp_ric12 + tmp_ric13;
        T tmp_ric24 = A_0_2*P_0_2 + A_1_2*P_1_2 + A_2_2*P_2_2;
        T tmp_ric25 = tmp_ric3 + tmp_ric4 + tmp_ric5 + tmp_ric6;
        T tmp_ric26 = tmp_ric14 + tmp_ric15 + tmp_ric16 + tmp_ric17;
        T tmp_ric27 = A_0_3*P_0_2 + A_1_3*P_1_2 + A_2_3*P_2_2 + A_3_3*P_2_3;
        T tmp_ric28 = B_0_0*P_0_0 + B_1_0*P_0_1 + B_2_0*P_0_2 + B_3_0*P_0_3;
        T tmp_ric29 = B_0_0*P_0_1 + B_1_0*P_1_1 + B_2_0*P_1_2 + B_3_0*P_1_3;
        T tmp_ric30 = B_0_0*P_0_2 + B_1_0*P_1_2 + B_2_0*P_2_2 + B_3_0*P_2_3;
        T tmp_ric31 = B_0_0*P_0_3 + B_1_0*P_1_3 + B_2_0*P_2_3 + B_3_0*P_3_3;
        T tmp_ric32 = B_0_0*P_0_4 + B_1_0*P_1_4 + B_2_0*P_2_4 + B_3_0*P_3_4;
        T tmp_ric33 = B_0_1*P_0_0 + B_1_1*P_0_1 + B_2_1*P_0_2 + B_4_1*P_0_4;
        T tmp_ric34 = B_0_1*P_0_1 + B_1_1*P_1_1 + B_2_1*P_1_2 + B_4_1*P_1_4;
        T tmp_ric35 = B_0_1*P_0_2 + B_1_1*P_1_2 + B_2_1*P_2_2 + B_4_1*P_2_4;
        T tmp_ric36 = B_0_1*P_0_4 + B_1_1*P_1_4 + B_2_1*P_2_4 + B_4_1*P_4_4;

        // Accumulate Results
        ms_ric.Q_bar(0,0) += pow(A_0_0, 2)*P_0_0;
        ms_ric.Q_bar(0,1) += A_0_0*A_1_1*P_0_1;
        ms_ric.Q_bar(0,2) += A_0_0*tmp_ric0 + A_0_0*tmp_ric1 + A_0_0*tmp_ric2;
        ms_ric.Q_bar(0,3) += A_0_0*tmp_ric3 + A_0_0*tmp_ric4 + A_0_0*tmp_ric5 + A_0_0*tmp_ric6;
        ms_ric.Q_bar(0,4) += A_0_0*tmp_ric10 + A_0_0*tmp_ric7 + A_0_0*tmp_ric8 + A_0_0*tmp_ric9;
        ms_ric.Q_bar(1,1) += pow(A_1_1, 2)*P_1_1;
        ms_ric.Q_bar(1,2) += A_1_1*tmp_ric11 + A_1_1*tmp_ric12 + A_1_1*tmp_ric13;
        ms_ric.Q_bar(1,3) += A_1_1*tmp_ric14 + A_1_1*tmp_ric15 + A_1_1*tmp_ric16 + A_1_1*tmp_ric17;
        ms_ric.Q_bar(1,4) += A_1_1*tmp_ric18 + A_1_1*tmp_ric19 + A_1_1*tmp_ric20 + A_1_1*tmp_ric21;
        ms_ric.Q_bar(2,2) += A_0_2*tmp_ric22 + A_1_2*tmp_ric23 + A_2_2*tmp_ric24;
        ms_ric.Q_bar(2,3) += A_0_3*tmp_ric22 + A_1_3*tmp_ric23 + A_2_3*tmp_ric24 + A_3_3*(A_0_2*P_0_3 + A_1_2*P_1_3 + A_2_2*P_2_3);
        ms_ric.Q_bar(2,4) += A_0_4*tmp_ric22 + A_1_4*tmp_ric23 + A_2_4*tmp_ric24 + A_4_4*(A_0_2*P_0_4 + A_1_2*P_1_4 + A_2_2*P_2_4);
        ms_ric.Q_bar(3,3) += A_0_3*tmp_ric25 + A_1_3*tmp_ric26 + A_2_3*tmp_ric27 + A_3_3*(A_0_3*P_0_3 + A_1_3*P_1_3 + A_2_3*P_2_3 + A_3_3*P_3_3);
        ms_ric.Q_bar(3,4) += A_0_4*tmp_ric25 + A_1_4*tmp_ric26 + A_2_4*tmp_ric27 + A_4_4*(A_0_3*P_0_4 + A_1_3*P_1_4 + A_2_3*P_2_4 + A_3_3*P_3_4);
        ms_ric.Q_bar(4,4) += A_0_4*(tmp_ric10 + tmp_ric7 + tmp_ric8 + tmp_ric9) + A_1_4*(tmp_ric18 + tmp_ric19 + tmp_ric20 + tmp_ric21) + A_2_4*(A_0_4*P_0_2 + A_1_4*P_1_2 + A_2_4*P_2_2 + A_4_4*P_2_4) + A_4_4*(A_0_4*P_0_4 + A_1_4*P_1_4 + A_2_4*P_2_4 + A_4_4*P_4_4);
        ms_ric.R_bar(0,0) += B_0_0*tmp_ric28 + B_1_0*tmp_ric29 + B_2_0*tmp_ric30 + B_3_0*tmp_ric31;
        ms_ric.R_bar(0,1) += B_0_1*tmp_ric28 + B_1_1*tmp_ric29 + B_2_1*tmp_ric30 + B_4_1*tmp_ric32;
        ms_ric.R_bar(1,1) += B_0_1*tmp_ric33 + B_1_1*tmp_ric34 + B_2_1*tmp_ric35 + B_4_1*tmp_ric36;
        ms_ric.H_bar(0,0) += A_0_0*tmp_ric28;
        ms_ric.H_bar(0,1) += A_1_1*tmp_ric29;
        ms_ric.H_bar(0,2) += A_0_2*tmp_ric28 + A_1_2*tmp_ric29 + A_2_2*tmp_ric30;
        ms_ric.H_bar(0,3) += A_0_3*tmp_ric28 + A_1_3*tmp_ric29 + A_2_3*tmp_ric30 + A_3_3*tmp_ric31;
        ms_ric.H_bar(0,4) += A_0_4*tmp_ric28 + A_1_4*tmp_ric29 + A_2_4*tmp_ric30 + A_4_4*tmp_ric32;
        ms_ric.H_bar(1,0) += A_0_0*tmp_ric33;
        ms_ric.H_bar(1,1) += A_1_1*tmp_ric34;
        ms_ric.H_bar(1,2) += A_0_2*tmp_ric33 + A_1_2*tmp_ric34 + A_2_2*tmp_ric35;
        ms_ric.H_bar(1,3) += A_0_3*tmp_ric33 + A_1_3*tmp_ric34 + A_2_3*tmp_ric35 + A_3_3*(B_0_1*P_0_3 + B_1_1*P_1_3 + B_2_1*P_2_3 + B_4_1*P_3_4);
        ms_ric.H_bar(1,4) += A_0_4*tmp_ric33 + A_1_4*tmp_ric34 + A_2_4*tmp_ric35 + A_4_4*tmp_ric36;
        ms_ric.q_bar(0,0) += A_0_0*p_0;
        ms_ric.q_bar(1,0) += A_1_1*p_1;
        ms_ric.q_bar(2,0) += A_0_2*p_0 + A_1_2*p_1 + A_2_2*p_2;
        ms_ric.q_bar(3,0) += A_0_3*p_0 + A_1_3*p_1 + A_2_3*p_2 + A_3_3*p_3;
        ms_ric.q_bar(4,0) += A_0_4*p_0 + A_1_4*p_1 + A_2_4*p_2 + A_4_4*p_4;
        ms_ric.r_bar(0,0) += B_0_0*p_0 + B_1_0*p_1 + B_2_0*p_2 + B_3_0*p_3;
        ms_ric.r_bar(1,0) += B_0_1*p_0 + B_1_1*p_1 + B_2_1*p_2 + B_4_1*p_4;

        // Fill Lower Triangles (Symmetry)
        ms_ric.Q_bar(1,0) = ms_ric.Q_bar(0,1);
        ms_ric.Q_bar(2,0) = ms_ric.Q_bar(0,2);
        ms_ric.Q_bar(3,0) = ms_ric.Q_bar(0,3);
        ms_ric.Q_bar(4,0) = ms_ric.Q_bar(0,4);
        ms_ric.Q_bar(2,1) = ms_ric.Q_bar(1,2);
        ms_ric.Q_bar(3,1) = ms_ric.Q_bar(1,3);
        ms_ric.Q_bar(4,1) = ms_ric.Q_bar(1,4);
        ms_ric.Q_bar(3,2) = ms_ric.Q_bar(2,3);
        ms_ric.Q_bar(4,2) = ms_ric.Q_bar(2,4);
        ms_ric.Q_bar(4,3) = ms_ric.Q_bar(3,4);
        ms_ric.R_bar(1,0) = ms_ric.R_bar(0,1);

    }

};

} // namespace minisolver
