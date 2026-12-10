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

struct PendulumModel {
    // --- Constants ---
    static const int NX=4;
    static const int NU=1;
    static const int NC=2;
    static const int NC_BOX=2;
    static const int NC_GEN=0;
    static const int NP=0;

    static constexpr std::uint64_t model_fingerprint = 0x5e545d394511769bull;

    static constexpr IntegratorType generated_integrator = IntegratorType::RUNGE_KUTTA_4;

    static constexpr std::array<bool, NC> constraint_has_l1 = {false, false};
    static constexpr std::array<bool, NC> constraint_has_l2 = {false, false};
    static constexpr bool any_l1_constraints = false;
    static constexpr bool any_l2_constraints = false;
    static constexpr std::array<ConstraintRowMeta, NC> constraint_row_meta = {{
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 0, 1.0},
        ConstraintRowMeta{ConstraintRowKind::BOX_CONTROL, 0, -1.0}
    }};


    // --- Name Arrays ---
    static constexpr std::array<const char*, NX> state_names = {
        "x",
        "theta",
        "v",
        "omega",
    };

    static constexpr std::array<const char*, NU> control_names = {
        "force",
    };

    static constexpr std::array<const char*, NP> param_names = {
    };


    // --- Continuous Dynamics ---
    template<typename T>
    static MSVec<T, NX> dynamics_continuous(
        const MSVec<T, NX>& x_in,
        const MSVec<T, NU>& u_in,
        const MSVec<T, NP>& p_in)
    {
        T theta = x_in(1);
        T v = x_in(2);
        T omega = x_in(3);
        T force = u_in(0);
        (void)p_in;

        T tmp_fc0 = cos(theta);
        T tmp_fc1 = pow(tmp_fc0, 2);
        T tmp_fc2 = sin(theta);
        T tmp_fc3 = tmp_fc0*tmp_fc2;
        T tmp_fc4 = 0.080000000000000016*pow(omega, 2);

        MSVec<T, NX> xdot;
        xdot(0) = v;
        xdot(1) = omega;
        xdot(2) = (force - tmp_fc2*tmp_fc4 + 0.98100000000000009*tmp_fc3)/(1.1000000000000001 - 0.10000000000000001*tmp_fc1);
        xdot(3) = (force*tmp_fc0 + 10.791000000000002*tmp_fc2 - tmp_fc3*tmp_fc4)/(0.88000000000000012 - 0.080000000000000016*tmp_fc1);
        return xdot;

    }

    // --- Continuous Dynamics Jacobians (for implicit integrators) ---
    template<typename T>
    static ContinuousJacobians<T, NX, NU> jacobian_continuous(
        const MSVec<T, NX>& x_in,
        const MSVec<T, NU>& u_in,
        const MSVec<T, NP>& p_in)
    {
        T theta = x_in(1);
        T omega = x_in(3);
        T force = u_in(0);
        (void)p_in;

        ContinuousJacobians<T, NX, NU> jac;
        T tmp_jc0 = cos(theta);
        T tmp_jc1 = pow(tmp_jc0, 2);
        T tmp_jc2 = 1.1000000000000001 - 0.10000000000000001*tmp_jc1;
        T tmp_jc3 = 1.0/tmp_jc2;
        T tmp_jc4 = sin(theta);
        T tmp_jc5 = pow(tmp_jc4, 2);
        T tmp_jc6 = pow(omega, 2);
        T tmp_jc7 = 0.080000000000000016*tmp_jc6;
        T tmp_jc8 = tmp_jc0*tmp_jc7;
        T tmp_jc9 = tmp_jc0*tmp_jc4;
        T tmp_jc10 = 0.16000000000000003*omega*tmp_jc4;
        T tmp_jc11 = 0.080000000000000016*tmp_jc1;
        T tmp_jc12 = 0.88000000000000012 - tmp_jc11;
        T tmp_jc13 = 1.0/tmp_jc12;
        T tmp_jc14 = tmp_jc0*tmp_jc13;

        // Clear continuous Jacobian packets; nonzero entries are assigned below.
        jac.Jx.setZero();
        jac.Ju.setZero();

        // Jx = df/dx
        jac.Jx(0,2) = 1;
        jac.Jx(1,3) = 1;
        jac.Jx(2,1) = tmp_jc3*(0.98100000000000009*tmp_jc1 - 0.98100000000000009*tmp_jc5 - tmp_jc8) - 0.20000000000000001*tmp_jc9*(force - tmp_jc4*tmp_jc7 + 0.98100000000000009*tmp_jc9)/pow(tmp_jc2, 2);
        jac.Jx(2,3) = -tmp_jc10*tmp_jc3;
        jac.Jx(3,1) = tmp_jc13*(-force*tmp_jc4 + 10.791000000000002*tmp_jc0 - tmp_jc11*tmp_jc6 + 0.080000000000000016*tmp_jc5*tmp_jc6) - 0.16000000000000003*tmp_jc9*(force*tmp_jc0 - tmp_jc4*tmp_jc8 + 10.791000000000002*tmp_jc4)/pow(tmp_jc12, 2);
        jac.Jx(3,3) = -tmp_jc10*tmp_jc14;

        // Ju = df/du
        jac.Ju(2,0) = tmp_jc3;
        jac.Ju(3,0) = tmp_jc14;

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
        T theta = ms_iter.x(1);
        T v = ms_iter.x(2);
        T omega = ms_iter.x(3);
        T force = ms_iter.u(0);

        ms_iter.cost_unscaled = 0.02*pow(force, 2) + 0.02*pow(omega, 2) + 2000.0*pow(theta, 2) + 0.02*pow(v, 2) + 2000.0*pow(x, 2);
        ms_iter.cost = ms_iter.cost_unscaled;

        // g_unscaled
        ms_iter.g_unscaled(0,0) = force - 80.0;
        ms_iter.g_unscaled(1,0) = -force - 80.0;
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
        T theta = ms_iter.x(1);
        T v = ms_iter.x(2);
        T omega = ms_iter.x(3);

        ms_iter.cost_unscaled = 0.02*pow(omega, 2) + 2000.0*pow(theta, 2) + 0.02*pow(v, 2) + 2000.0*pow(x, 2);
        ms_iter.cost = ms_iter.cost_unscaled;

        // g_unscaled
        ms_iter.g_unscaled(0,0) = -80.0;
        ms_iter.g_unscaled(1,0) = -80.0;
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
        T theta = ms_iter.x(1);
        T v = ms_iter.x(2);
        T omega = ms_iter.x(3);
        T force = ms_iter.u(0);

        switch(type) {
            case IntegratorType::EULER_EXPLICIT:
            {
                T tmp_d0 = dt*omega;
                T tmp_d1 = sin(theta);
                T tmp_d2 = cos(theta);
                T tmp_d3 = tmp_d1*tmp_d2;
                T tmp_d4 = pow(omega, 2);
                T tmp_d5 = 0.080000000000000016*tmp_d4;
                T tmp_d6 = force - tmp_d1*tmp_d5 + 0.98100000000000009*tmp_d3;
                T tmp_d7 = pow(tmp_d2, 2);
                T tmp_d8 = 1.1000000000000001 - 0.10000000000000001*tmp_d7;
                T tmp_d9 = 1.0/tmp_d8;
                T tmp_d10 = dt*tmp_d9;
                T tmp_d11 = force*tmp_d2 + 10.791000000000002*tmp_d1 - tmp_d3*tmp_d5;
                T tmp_d12 = 0.080000000000000016*tmp_d7;
                T tmp_d13 = 0.88000000000000012 - tmp_d12;
                T tmp_d14 = 1.0/tmp_d13;
                T tmp_d15 = dt*tmp_d14;
                T tmp_d16 = pow(tmp_d1, 2);
                T tmp_d17 = dt*tmp_d3;
                T tmp_d18 = 0.16000000000000003*tmp_d0;
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = dt*v + x;
                    ms_out_iter->f_resid(1) = theta + tmp_d0;
                    ms_out_iter->f_resid(2) = tmp_d10*tmp_d6 + v;
                    ms_out_iter->f_resid(3) = omega + tmp_d11*tmp_d15;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,2) = dt;
                ms_lin.A(1,1) = 1;
                ms_lin.A(1,3) = dt;
                ms_lin.A(2,1) = tmp_d10*(-0.98100000000000009*tmp_d16 - tmp_d2*tmp_d5 + 0.98100000000000009*tmp_d7) - 0.20000000000000001*tmp_d17*tmp_d6/pow(tmp_d8, 2);
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,3) = -tmp_d1*tmp_d18*tmp_d9;
                ms_lin.A(3,1) = -0.16000000000000003*tmp_d11*tmp_d17/pow(tmp_d13, 2) + tmp_d15*(-force*tmp_d1 - tmp_d12*tmp_d4 + 0.080000000000000016*tmp_d16*tmp_d4 + 10.791000000000002*tmp_d2);
                ms_lin.A(3,3) = -tmp_d14*tmp_d18*tmp_d3 + 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(2,0) = tmp_d10;
                ms_lin.B(3,0) = tmp_d15*tmp_d2;
                return;
            }
            case IntegratorType::RUNGE_KUTTA_2:
            {
                T tmp_d0 = sin(theta);
                T tmp_d1 = cos(theta);
                T tmp_d2 = tmp_d0*tmp_d1;
                T tmp_d3 = pow(omega, 2);
                T tmp_d4 = 0.080000000000000016*tmp_d3;
                T tmp_d5 = force - tmp_d0*tmp_d4 + 0.98100000000000009*tmp_d2;
                T tmp_d6 = pow(tmp_d1, 2);
                T tmp_d7 = 1.1000000000000001 - 0.10000000000000001*tmp_d6;
                T tmp_d8 = 1.0/tmp_d7;
                T tmp_d9 = 0.5*dt;
                T tmp_d10 = tmp_d8*tmp_d9;
                T tmp_d11 = force*tmp_d1 + 10.791000000000002*tmp_d0 - tmp_d2*tmp_d4;
                T tmp_d12 = 0.080000000000000016*tmp_d6;
                T tmp_d13 = 0.88000000000000012 - tmp_d12;
                T tmp_d14 = 1.0/tmp_d13;
                T tmp_d15 = tmp_d14*tmp_d9;
                T tmp_d16 = omega + tmp_d11*tmp_d15;
                T tmp_d17 = dt*tmp_d16;
                T tmp_d18 = omega*tmp_d9 + theta;
                T tmp_d19 = sin(tmp_d18);
                T tmp_d20 = cos(tmp_d18);
                T tmp_d21 = tmp_d19*tmp_d20;
                T tmp_d22 = pow(tmp_d16, 2);
                T tmp_d23 = 0.080000000000000016*tmp_d22;
                T tmp_d24 = force - tmp_d19*tmp_d23 + 0.98100000000000009*tmp_d21;
                T tmp_d25 = pow(tmp_d20, 2);
                T tmp_d26 = 1.1000000000000001 - 0.10000000000000001*tmp_d25;
                T tmp_d27 = 1.0/tmp_d26;
                T tmp_d28 = dt*tmp_d27;
                T tmp_d29 = force*tmp_d20 + 10.791000000000002*tmp_d19 - tmp_d21*tmp_d23;
                T tmp_d30 = 0.080000000000000016*tmp_d25;
                T tmp_d31 = 0.88000000000000012 - tmp_d30;
                T tmp_d32 = dt/tmp_d31;
                T tmp_d33 = dt*tmp_d2;
                T tmp_d34 = pow(tmp_d0, 2);
                T tmp_d35 = pow(dt, 2);
                T tmp_d36 = 0.080000000000000016*omega;
                T tmp_d37 = tmp_d11*tmp_d33/pow(tmp_d13, 2);
                T tmp_d38 = -force*tmp_d0 + 10.791000000000002*tmp_d1 - tmp_d12*tmp_d3 + 0.080000000000000016*tmp_d3*tmp_d34;
                T tmp_d39 = dt*tmp_d14;
                T tmp_d40 = tmp_d2*tmp_d39;
                T tmp_d41 = dt*tmp_d21;
                T tmp_d42 = tmp_d24/pow(tmp_d26, 2);
                T tmp_d43 = pow(tmp_d19, 2);
                T tmp_d44 = -0.16000000000000003*tmp_d37 + 1.0*tmp_d38*tmp_d39;
                T tmp_d45 = 0.080000000000000016*tmp_d16;
                T tmp_d46 = tmp_d19*tmp_d45;
                T tmp_d47 = tmp_d21*tmp_d35;
                T tmp_d48 = 0.040000000000000008*tmp_d22;
                T tmp_d49 = -0.16000000000000003*omega*tmp_d40 + 2;
                T tmp_d50 = tmp_d29/pow(tmp_d31, 2);
                T tmp_d51 = force*tmp_d19;
                T tmp_d52 = tmp_d21*tmp_d45;
                T tmp_d53 = 0.5*tmp_d35;
                T tmp_d54 = tmp_d1*tmp_d14;
                T tmp_d55 = 0.080000000000000016*tmp_d17*tmp_d54;
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = dt*(tmp_d10*tmp_d5 + v) + x;
                    ms_out_iter->f_resid(1) = theta + tmp_d17;
                    ms_out_iter->f_resid(2) = tmp_d24*tmp_d28 + v;
                    ms_out_iter->f_resid(3) = omega + tmp_d29*tmp_d32;
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,1) = dt*(tmp_d10*(-tmp_d1*tmp_d4 - 0.98100000000000009*tmp_d34 + 0.98100000000000009*tmp_d6) - 0.10000000000000001*tmp_d33*tmp_d5/pow(tmp_d7, 2));
                ms_lin.A(0,2) = dt;
                ms_lin.A(0,3) = -tmp_d0*tmp_d35*tmp_d36*tmp_d8;
                ms_lin.A(1,1) = dt*(tmp_d15*tmp_d38 - 0.080000000000000016*tmp_d37) + 1;
                ms_lin.A(1,3) = dt*(-tmp_d36*tmp_d40 + 1);
                ms_lin.A(2,1) = tmp_d28*(-tmp_d20*tmp_d23 + 0.98100000000000009*tmp_d25 - 0.98100000000000009*tmp_d43 - tmp_d44*tmp_d46) - 0.20000000000000001*tmp_d41*tmp_d42;
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,3) = dt*tmp_d27*(-dt*tmp_d20*tmp_d48 + 0.49050000000000005*dt*tmp_d25 - 0.49050000000000005*dt*tmp_d43 - tmp_d46*tmp_d49) - 0.10000000000000001*tmp_d42*tmp_d47;
                ms_lin.A(3,1) = tmp_d32*(10.791000000000002*tmp_d20 - tmp_d22*tmp_d30 + 0.080000000000000016*tmp_d22*tmp_d43 - tmp_d44*tmp_d52 - tmp_d51) - 0.16000000000000003*tmp_d41*tmp_d50;
                ms_lin.A(3,3) = tmp_d32*(5.3955000000000011*dt*tmp_d20 + 0.040000000000000008*dt*tmp_d22*tmp_d43 - dt*tmp_d25*tmp_d48 - tmp_d49*tmp_d52 - tmp_d51*tmp_d9) - 0.080000000000000016*tmp_d47*tmp_d50 + 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(0,0) = tmp_d53*tmp_d8;
                ms_lin.B(1,0) = tmp_d53*tmp_d54;
                ms_lin.B(2,0) = tmp_d28*(-tmp_d19*tmp_d55 + 1);
                ms_lin.B(3,0) = tmp_d32*(tmp_d20 - tmp_d21*tmp_d55);
                return;
            }
            case IntegratorType::RUNGE_KUTTA_4:
            {
                T tmp_d0 = cos(theta);
                T tmp_d1 = pow(tmp_d0, 2);
                T tmp_d2 = 1.1000000000000001 - 0.10000000000000001*tmp_d1;
                T tmp_d3 = 1.0/tmp_d2;
                T tmp_d4 = sin(theta);
                T tmp_d5 = tmp_d0*tmp_d4;
                T tmp_d6 = pow(omega, 2);
                T tmp_d7 = 0.080000000000000016*tmp_d6;
                T tmp_d8 = force - tmp_d4*tmp_d7 + 0.98100000000000009*tmp_d5;
                T tmp_d9 = tmp_d3*tmp_d8;
                T tmp_d10 = 1.0*dt;
                T tmp_d11 = 0.5*dt;
                T tmp_d12 = omega*tmp_d11 + theta;
                T tmp_d13 = sin(tmp_d12);
                T tmp_d14 = cos(tmp_d12);
                T tmp_d15 = tmp_d13*tmp_d14;
                T tmp_d16 = 0.080000000000000016*tmp_d1;
                T tmp_d17 = 0.88000000000000012 - tmp_d16;
                T tmp_d18 = 1.0/tmp_d17;
                T tmp_d19 = force*tmp_d0;
                T tmp_d20 = tmp_d19 + 10.791000000000002*tmp_d4 - tmp_d5*tmp_d7;
                T tmp_d21 = tmp_d18*tmp_d20;
                T tmp_d22 = omega + tmp_d11*tmp_d21;
                T tmp_d23 = pow(tmp_d22, 2);
                T tmp_d24 = 0.080000000000000016*tmp_d23;
                T tmp_d25 = force - tmp_d13*tmp_d24 + 0.98100000000000009*tmp_d15;
                T tmp_d26 = pow(tmp_d14, 2);
                T tmp_d27 = 1.1000000000000001 - 0.10000000000000001*tmp_d26;
                T tmp_d28 = 1.0/tmp_d27;
                T tmp_d29 = tmp_d10*tmp_d28;
                T tmp_d30 = theta + tmp_d11*tmp_d22;
                T tmp_d31 = cos(tmp_d30);
                T tmp_d32 = pow(tmp_d31, 2);
                T tmp_d33 = 1.1000000000000001 - 0.10000000000000001*tmp_d32;
                T tmp_d34 = 1.0/tmp_d33;
                T tmp_d35 = sin(tmp_d30);
                T tmp_d36 = tmp_d31*tmp_d35;
                T tmp_d37 = 0.080000000000000016*tmp_d26;
                T tmp_d38 = 0.88000000000000012 - tmp_d37;
                T tmp_d39 = 1.0/tmp_d38;
                T tmp_d40 = force*tmp_d14 + 10.791000000000002*tmp_d13 - tmp_d15*tmp_d24;
                T tmp_d41 = tmp_d39*tmp_d40;
                T tmp_d42 = omega + tmp_d11*tmp_d41;
                T tmp_d43 = pow(tmp_d42, 2);
                T tmp_d44 = 0.080000000000000016*tmp_d43;
                T tmp_d45 = force - tmp_d35*tmp_d44 + 0.98100000000000009*tmp_d36;
                T tmp_d46 = tmp_d34*tmp_d45;
                T tmp_d47 = 0.16666666666666666*dt;
                T tmp_d48 = 0.080000000000000016*tmp_d32;
                T tmp_d49 = 0.88000000000000012 - tmp_d48;
                T tmp_d50 = 1.0/tmp_d49;
                T tmp_d51 = force*tmp_d31 + 10.791000000000002*tmp_d35 - tmp_d36*tmp_d44;
                T tmp_d52 = tmp_d50*tmp_d51;
                T tmp_d53 = dt*tmp_d52;
                T tmp_d54 = 2*tmp_d28;
                T tmp_d55 = dt*tmp_d42;
                T tmp_d56 = theta + tmp_d55;
                T tmp_d57 = cos(tmp_d56);
                T tmp_d58 = pow(tmp_d57, 2);
                T tmp_d59 = 1.1000000000000001 - 0.10000000000000001*tmp_d58;
                T tmp_d60 = 1.0/tmp_d59;
                T tmp_d61 = sin(tmp_d56);
                T tmp_d62 = tmp_d57*tmp_d61;
                T tmp_d63 = omega + tmp_d53;
                T tmp_d64 = pow(tmp_d63, 2);
                T tmp_d65 = 0.080000000000000016*tmp_d64;
                T tmp_d66 = force - tmp_d61*tmp_d65 + 0.98100000000000009*tmp_d62;
                T tmp_d67 = 2*tmp_d39;
                T tmp_d68 = 0.080000000000000016*tmp_d58;
                T tmp_d69 = 0.88000000000000012 - tmp_d68;
                T tmp_d70 = 1.0/tmp_d69;
                T tmp_d71 = force*tmp_d57 + 10.791000000000002*tmp_d61 - tmp_d62*tmp_d65;
                T tmp_d72 = 0.20000000000000001*tmp_d5*tmp_d8/pow(tmp_d2, 2);
                T tmp_d73 = pow(tmp_d4, 2);
                T tmp_d74 = tmp_d3*(-tmp_d0*tmp_d7 + 0.98100000000000009*tmp_d1 - 0.98100000000000009*tmp_d73);
                T tmp_d75 = tmp_d15*tmp_d25/pow(tmp_d27, 2);
                T tmp_d76 = 0.20000000000000001*dt;
                T tmp_d77 = tmp_d75*tmp_d76;
                T tmp_d78 = pow(tmp_d13, 2);
                T tmp_d79 = tmp_d20*tmp_d5/pow(tmp_d17, 2);
                T tmp_d80 = 0.16000000000000003*tmp_d79;
                T tmp_d81 = tmp_d18*(-force*tmp_d4 + 10.791000000000002*tmp_d0 - tmp_d16*tmp_d6 + 0.080000000000000016*tmp_d6*tmp_d73);
                T tmp_d82 = -dt*tmp_d80 + tmp_d10*tmp_d81;
                T tmp_d83 = 0.080000000000000016*tmp_d22;
                T tmp_d84 = tmp_d13*tmp_d83;
                T tmp_d85 = -tmp_d14*tmp_d24 + 0.98100000000000009*tmp_d26 - 0.98100000000000009*tmp_d78 - tmp_d82*tmp_d84;
                T tmp_d86 = 0.080000000000000016*dt;
                T tmp_d87 = tmp_d11*(tmp_d11*tmp_d81 - tmp_d79*tmp_d86) + 1;
                T tmp_d88 = tmp_d36*tmp_d87;
                T tmp_d89 = tmp_d45/pow(tmp_d33, 2);
                T tmp_d90 = tmp_d88*tmp_d89;
                T tmp_d91 = pow(tmp_d35, 2);
                T tmp_d92 = tmp_d15*tmp_d40/pow(tmp_d38, 2);
                T tmp_d93 = 0.16000000000000003*dt;
                T tmp_d94 = tmp_d92*tmp_d93;
                T tmp_d95 = force*tmp_d13;
                T tmp_d96 = tmp_d15*tmp_d83;
                T tmp_d97 = 10.791000000000002*tmp_d14 - tmp_d23*tmp_d37 + 0.080000000000000016*tmp_d23*tmp_d78 - tmp_d82*tmp_d96 - tmp_d95;
                T tmp_d98 = tmp_d10*tmp_d39;
                T tmp_d99 = -tmp_d94 + tmp_d97*tmp_d98;
                T tmp_d100 = 0.080000000000000016*tmp_d42;
                T tmp_d101 = tmp_d100*tmp_d35;
                T tmp_d102 = -tmp_d101*tmp_d99 - tmp_d31*tmp_d44*tmp_d87 + 0.98100000000000009*tmp_d32*tmp_d87 - 0.98100000000000009*tmp_d87*tmp_d91;
                T tmp_d103 = dt*tmp_d34;
                T tmp_d104 = omega*tmp_d4;
                T tmp_d105 = 0.16000000000000003*tmp_d104;
                T tmp_d106 = tmp_d105*tmp_d3;
                T tmp_d107 = pow(dt, 2);
                T tmp_d108 = 0.10000000000000001*tmp_d107;
                T tmp_d109 = 0.49050000000000005*dt;
                T tmp_d110 = 0.040000000000000008*tmp_d23;
                T tmp_d111 = tmp_d0*tmp_d18;
                T tmp_d112 = tmp_d105*tmp_d111;
                T tmp_d113 = dt*tmp_d112;
                T tmp_d114 = 2 - tmp_d113;
                T tmp_d115 = -dt*tmp_d110*tmp_d14 + 0.49050000000000005*dt*tmp_d26 - tmp_d109*tmp_d78 - tmp_d114*tmp_d84;
                T tmp_d116 = -tmp_d104*tmp_d111*tmp_d86 + 1;
                T tmp_d117 = tmp_d116*tmp_d36;
                T tmp_d118 = dt*tmp_d116;
                T tmp_d119 = 0.040000000000000008*tmp_d43;
                T tmp_d120 = tmp_d107*tmp_d92;
                T tmp_d121 = 0.080000000000000016*tmp_d120;
                T tmp_d122 = -dt*tmp_d110*tmp_d26 + 5.3955000000000011*dt*tmp_d14 + 0.040000000000000008*dt*tmp_d23*tmp_d78 - tmp_d11*tmp_d95 - tmp_d114*tmp_d96;
                T tmp_d123 = -tmp_d121 + tmp_d122*tmp_d98 + 2;
                T tmp_d124 = 0.49050000000000005*dt*tmp_d116*tmp_d32 - tmp_d101*tmp_d123 - tmp_d109*tmp_d116*tmp_d91 - tmp_d118*tmp_d119*tmp_d31;
                T tmp_d125 = force*tmp_d35;
                T tmp_d126 = tmp_d100*tmp_d36;
                T tmp_d127 = -tmp_d125*tmp_d87 - tmp_d126*tmp_d99 + 10.791000000000002*tmp_d31*tmp_d87 - tmp_d43*tmp_d48*tmp_d87 + 0.080000000000000016*tmp_d43*tmp_d87*tmp_d91;
                T tmp_d128 = dt*tmp_d50;
                T tmp_d129 = tmp_d127*tmp_d128;
                T tmp_d130 = tmp_d51/pow(tmp_d49, 2);
                T tmp_d131 = tmp_d130*tmp_d88;
                T tmp_d132 = 0.080000000000000016*tmp_d130;
                T tmp_d133 = tmp_d107*tmp_d117;
                T tmp_d134 = 5.3955000000000011*dt*tmp_d116*tmp_d31 + 0.040000000000000008*dt*tmp_d116*tmp_d43*tmp_d91 - tmp_d11*tmp_d116*tmp_d125 - tmp_d118*tmp_d119*tmp_d32 - tmp_d123*tmp_d126;
                T tmp_d135 = 2*tmp_d34;
                T tmp_d136 = tmp_d11*tmp_d39;
                T tmp_d137 = dt*(tmp_d136*tmp_d97 - tmp_d86*tmp_d92) + 1;
                T tmp_d138 = tmp_d137*tmp_d62;
                T tmp_d139 = tmp_d66/pow(tmp_d59, 2);
                T tmp_d140 = 0.20000000000000001*tmp_d139;
                T tmp_d141 = pow(tmp_d61, 2);
                T tmp_d142 = 0.32000000000000006*tmp_d131;
                T tmp_d143 = -dt*tmp_d142 + 2*tmp_d129;
                T tmp_d144 = 0.080000000000000016*tmp_d63;
                T tmp_d145 = tmp_d144*tmp_d61;
                T tmp_d146 = tmp_d118*tmp_d36;
                T tmp_d147 = -0.040000000000000008*tmp_d120 + tmp_d122*tmp_d136 + 1;
                T tmp_d148 = dt*tmp_d147;
                T tmp_d149 = tmp_d148*tmp_d62;
                T tmp_d150 = 0.16000000000000003*tmp_d130;
                T tmp_d151 = 2*tmp_d128*tmp_d134 - tmp_d133*tmp_d150 + 2;
                T tmp_d152 = 2*tmp_d50;
                T tmp_d153 = tmp_d71/pow(tmp_d69, 2);
                T tmp_d154 = 0.16000000000000003*tmp_d153;
                T tmp_d155 = force*tmp_d61;
                T tmp_d156 = tmp_d64*tmp_d68;
                T tmp_d157 = tmp_d144*tmp_d62;
                T tmp_d158 = dt*tmp_d111;
                T tmp_d159 = -tmp_d158*tmp_d84 + 1;
                T tmp_d160 = tmp_d36*tmp_d89;
                T tmp_d161 = pow(dt, 3)*tmp_d111;
                T tmp_d162 = tmp_d107*tmp_d111;
                T tmp_d163 = 0.020000000000000004*tmp_d43;
                T tmp_d164 = tmp_d14 - tmp_d158*tmp_d96;
                T tmp_d165 = tmp_d164*tmp_d39;
                T tmp_d166 = 0.080000000000000016*tmp_d165*tmp_d55;
                T tmp_d167 = 0.24525000000000002*tmp_d0*tmp_d107*tmp_d18*tmp_d32 - tmp_d162*tmp_d163*tmp_d31 - 0.24525000000000002*tmp_d162*tmp_d91 - tmp_d166*tmp_d35 + 1;
                T tmp_d168 = tmp_d161*tmp_d36;
                T tmp_d169 = 2.6977500000000005*tmp_d0*tmp_d107*tmp_d18*tmp_d31 + 0.020000000000000004*tmp_d0*tmp_d107*tmp_d18*tmp_d43*tmp_d91 - 0.25*tmp_d107*tmp_d18*tmp_d19*tmp_d35 - tmp_d162*tmp_d163*tmp_d32 - tmp_d166*tmp_d36 + tmp_d31;
                T tmp_d170 = tmp_d107*tmp_d165;
                T tmp_d171 = tmp_d170*tmp_d62;
                T tmp_d172 = 0.040000000000000008*tmp_d64;
                T tmp_d173 = 2*dt*tmp_d169*tmp_d50 - tmp_d132*tmp_d168;
                if constexpr (WriteResidual) {
                    ms_out_iter->f_resid(0) = tmp_d47*(dt*tmp_d46 + tmp_d10*tmp_d9 + tmp_d25*tmp_d29 + 6*v) + x;
                    ms_out_iter->f_resid(1) = theta + tmp_d47*(6*omega + tmp_d10*tmp_d21 + tmp_d10*tmp_d41 + tmp_d53);
                    ms_out_iter->f_resid(2) = tmp_d47*(tmp_d25*tmp_d54 + 2*tmp_d46 + tmp_d60*tmp_d66 + tmp_d9) + v;
                    ms_out_iter->f_resid(3) = omega + tmp_d47*(tmp_d21 + tmp_d40*tmp_d67 + 2*tmp_d52 + tmp_d70*tmp_d71);
                }

                // Clear dynamics Jacobian A; nonzero entries are assigned below.
                ms_lin.A.setZero();
                ms_lin.A(0,0) = 1;
                ms_lin.A(0,1) = tmp_d47*(-dt*tmp_d72 + tmp_d10*tmp_d74 + tmp_d102*tmp_d103 + tmp_d29*tmp_d85 - tmp_d76*tmp_d90 - tmp_d77);
                ms_lin.A(0,2) = tmp_d10;
                ms_lin.A(0,3) = tmp_d47*(-dt*tmp_d106 + 1.0*dt*tmp_d115*tmp_d28 + dt*tmp_d124*tmp_d34 - tmp_d108*tmp_d117*tmp_d89 - tmp_d108*tmp_d75);
                ms_lin.A(1,1) = tmp_d47*(tmp_d129 - tmp_d131*tmp_d93 + tmp_d82 + tmp_d99) + 1;
                ms_lin.A(1,3) = tmp_d47*(1.0*dt*tmp_d122*tmp_d39 + dt*tmp_d134*tmp_d50 - tmp_d113 - tmp_d121 - tmp_d132*tmp_d133 + 6);
                ms_lin.A(2,1) = tmp_d47*(tmp_d102*tmp_d135 - tmp_d138*tmp_d140 + tmp_d54*tmp_d85 + tmp_d60*(-0.98100000000000009*tmp_d137*tmp_d141 - tmp_d137*tmp_d57*tmp_d65 + 0.98100000000000009*tmp_d137*tmp_d58 - tmp_d143*tmp_d145) - tmp_d72 + tmp_d74 - 0.40000000000000002*tmp_d75 - 0.40000000000000002*tmp_d90);
                ms_lin.A(2,2) = 1;
                ms_lin.A(2,3) = tmp_d47*(-tmp_d106 + 2*tmp_d115*tmp_d28 + 2*tmp_d124*tmp_d34 - tmp_d140*tmp_d149 - 0.20000000000000001*tmp_d146*tmp_d89 + tmp_d60*(0.98100000000000009*dt*tmp_d147*tmp_d58 - 0.98100000000000009*tmp_d141*tmp_d148 - tmp_d145*tmp_d151 - tmp_d148*tmp_d57*tmp_d65) - tmp_d77);
                ms_lin.A(3,1) = tmp_d47*(tmp_d127*tmp_d152 - tmp_d138*tmp_d154 - tmp_d142 + tmp_d67*tmp_d97 + tmp_d70*(0.080000000000000016*tmp_d137*tmp_d141*tmp_d64 - tmp_d137*tmp_d155 - tmp_d137*tmp_d156 + 10.791000000000002*tmp_d137*tmp_d57 - tmp_d143*tmp_d157) - tmp_d80 + tmp_d81 - 0.32000000000000006*tmp_d92);
                ms_lin.A(3,3) = tmp_d47*(-tmp_d112 + 2*tmp_d122*tmp_d39 + 2*tmp_d134*tmp_d50 - tmp_d146*tmp_d150 - tmp_d149*tmp_d154 + tmp_d70*(0.080000000000000016*dt*tmp_d141*tmp_d147*tmp_d64 + 10.791000000000002*dt*tmp_d147*tmp_d57 - tmp_d148*tmp_d155 - tmp_d148*tmp_d156 - tmp_d151*tmp_d157) - tmp_d94) + 1;

                // Clear dynamics Jacobian B; nonzero entries are assigned below.
                ms_lin.B.setZero();
                ms_lin.B(0,0) = tmp_d47*(tmp_d10*tmp_d3 + tmp_d103*tmp_d167 + tmp_d159*tmp_d29 - 0.050000000000000003*tmp_d160*tmp_d161);
                ms_lin.B(1,0) = tmp_d47*(tmp_d10*tmp_d111 + tmp_d128*tmp_d169 - 0.040000000000000008*tmp_d130*tmp_d168 + tmp_d164*tmp_d98);
                ms_lin.B(2,0) = tmp_d47*(tmp_d135*tmp_d167 - 0.10000000000000001*tmp_d139*tmp_d171 + tmp_d159*tmp_d54 - 0.10000000000000001*tmp_d160*tmp_d162 + tmp_d3 + tmp_d60*(0.49050000000000005*tmp_d107*tmp_d164*tmp_d39*tmp_d58 - 0.49050000000000005*tmp_d141*tmp_d170 - tmp_d145*tmp_d173 - tmp_d170*tmp_d172*tmp_d57 + 1));
                ms_lin.B(3,0) = tmp_d47*(tmp_d111 - tmp_d132*tmp_d162*tmp_d36 + tmp_d152*tmp_d169 - 0.080000000000000016*tmp_d153*tmp_d171 + tmp_d164*tmp_d67 + tmp_d70*(0.040000000000000008*tmp_d107*tmp_d141*tmp_d164*tmp_d39*tmp_d64 + 5.3955000000000011*tmp_d107*tmp_d164*tmp_d39*tmp_d57 - 0.5*tmp_d155*tmp_d170 - tmp_d157*tmp_d173 - tmp_d170*tmp_d172*tmp_d58 + tmp_d57));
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
        T theta = ms_iter.x(1);
        T v = ms_iter.x(2);
        T omega = ms_iter.x(3);
        T force = ms_iter.u(0);

        // q
        ms_lin.q(0,0) = 4000.0*x;
        ms_lin.q(1,0) = 4000.0*theta;
        ms_lin.q(2,0) = 0.040000000000000001*v;
        ms_lin.q(3,0) = 0.040000000000000001*omega;

        // r
        ms_lin.r(0,0) = 0.040000000000000001*force;

        // Clear Hessian packets; nonzero entries are assigned below.
        ms_lin.Q.setZero();
        ms_lin.R.setZero();
        ms_lin.H.setZero();

        // Q (Mode 0=GN)
        ms_lin.Q(0,0) = 4000.0;
        ms_lin.Q(1,1) = 4000.0;
        ms_lin.Q(2,2) = 0.040000000000000001;
        ms_lin.Q(3,3) = 0.040000000000000001;

        // R (Mode 0=GN)
        ms_lin.R(0,0) = 0.040000000000000001;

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
        T theta = ms_iter.x(1);
        T v = ms_iter.x(2);
        T omega = ms_iter.x(3);

        // Terminal stage has no outgoing dynamics transition.
        ms_lin.A.setZero();
        ms_lin.B.setZero();

        // Clear generated output packets; nonzero entries are assigned below.
        ms_lin.r.setZero();

        // q
        ms_lin.q(0,0) = 4000.0*x;
        ms_lin.q(1,0) = 4000.0*theta;
        ms_lin.q(2,0) = 0.040000000000000001*v;
        ms_lin.q(3,0) = 0.040000000000000001*omega;

        // r

        // Clear Hessian packets; nonzero entries are assigned below.
        ms_lin.Q.setZero();
        ms_lin.R.setZero();
        ms_lin.H.setZero();

        // terminal Q (Mode 0=GN)
        ms_lin.Q(0,0) = 4000.0;
        ms_lin.Q(1,1) = 4000.0;
        ms_lin.Q(2,2) = 0.040000000000000001;
        ms_lin.Q(3,3) = 0.040000000000000001;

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
        T P_1_1 = Vxx(1,1);
        T P_1_2 = Vxx(1,2);
        T P_1_3 = Vxx(1,3);
        T P_2_2 = Vxx(2,2);
        T P_2_3 = Vxx(2,3);
        T P_3_3 = Vxx(3,3);
        T p_0 = Vx(0);
        T p_1 = Vx(1);
        T p_2 = Vx(2);
        T p_3 = Vx(3);
        T A_0_0 = ms_lin.A(0,0);
        T A_0_1 = ms_lin.A(0,1);
        T A_0_2 = ms_lin.A(0,2);
        T A_0_3 = ms_lin.A(0,3);
        T A_1_1 = ms_lin.A(1,1);
        T A_1_3 = ms_lin.A(1,3);
        T A_2_1 = ms_lin.A(2,1);
        T A_2_2 = ms_lin.A(2,2);
        T A_2_3 = ms_lin.A(2,3);
        T A_3_1 = ms_lin.A(3,1);
        T A_3_3 = ms_lin.A(3,3);
        T B_0_0 = ms_lin.B(0,0);
        T B_1_0 = ms_lin.B(1,0);
        T B_2_0 = ms_lin.B(2,0);
        T B_3_0 = ms_lin.B(3,0);

        // CSE Intermediate Variables
        T tmp_ric0 = A_0_1*P_0_0;
        T tmp_ric1 = A_1_1*P_0_1;
        T tmp_ric2 = A_2_1*P_0_2;
        T tmp_ric3 = A_3_1*P_0_3;
        T tmp_ric4 = A_0_2*P_0_0;
        T tmp_ric5 = A_2_2*P_0_2;
        T tmp_ric6 = A_0_3*P_0_0;
        T tmp_ric7 = A_1_3*P_0_1;
        T tmp_ric8 = A_2_3*P_0_2;
        T tmp_ric9 = A_3_3*P_0_3;
        T tmp_ric10 = tmp_ric0 + tmp_ric1 + tmp_ric2 + tmp_ric3;
        T tmp_ric11 = A_0_1*P_0_1 + A_1_1*P_1_1 + A_2_1*P_1_2 + A_3_1*P_1_3;
        T tmp_ric12 = A_0_1*P_0_2 + A_1_1*P_1_2 + A_2_1*P_2_2 + A_3_1*P_2_3;
        T tmp_ric13 = A_0_1*P_0_3 + A_1_1*P_1_3 + A_2_1*P_2_3 + A_3_1*P_3_3;
        T tmp_ric14 = tmp_ric4 + tmp_ric5;
        T tmp_ric15 = A_0_2*P_0_2 + A_2_2*P_2_2;
        T tmp_ric16 = B_0_0*P_0_0 + B_1_0*P_0_1 + B_2_0*P_0_2 + B_3_0*P_0_3;
        T tmp_ric17 = B_0_0*P_0_1 + B_1_0*P_1_1 + B_2_0*P_1_2 + B_3_0*P_1_3;
        T tmp_ric18 = B_0_0*P_0_2 + B_1_0*P_1_2 + B_2_0*P_2_2 + B_3_0*P_2_3;
        T tmp_ric19 = B_0_0*P_0_3 + B_1_0*P_1_3 + B_2_0*P_2_3 + B_3_0*P_3_3;

        // Accumulate Results
        ms_ric.Q_bar(0,0) += pow(A_0_0, 2)*P_0_0;
        ms_ric.Q_bar(0,1) += A_0_0*tmp_ric0 + A_0_0*tmp_ric1 + A_0_0*tmp_ric2 + A_0_0*tmp_ric3;
        ms_ric.Q_bar(0,2) += A_0_0*tmp_ric4 + A_0_0*tmp_ric5;
        ms_ric.Q_bar(0,3) += A_0_0*tmp_ric6 + A_0_0*tmp_ric7 + A_0_0*tmp_ric8 + A_0_0*tmp_ric9;
        ms_ric.Q_bar(1,1) += A_0_1*tmp_ric10 + A_1_1*tmp_ric11 + A_2_1*tmp_ric12 + A_3_1*tmp_ric13;
        ms_ric.Q_bar(1,2) += A_0_2*tmp_ric10 + A_2_2*tmp_ric12;
        ms_ric.Q_bar(1,3) += A_0_3*tmp_ric10 + A_1_3*tmp_ric11 + A_2_3*tmp_ric12 + A_3_3*tmp_ric13;
        ms_ric.Q_bar(2,2) += A_0_2*tmp_ric14 + A_2_2*tmp_ric15;
        ms_ric.Q_bar(2,3) += A_0_3*tmp_ric14 + A_1_3*(A_0_2*P_0_1 + A_2_2*P_1_2) + A_2_3*tmp_ric15 + A_3_3*(A_0_2*P_0_3 + A_2_2*P_2_3);
        ms_ric.Q_bar(3,3) += A_0_3*(tmp_ric6 + tmp_ric7 + tmp_ric8 + tmp_ric9) + A_1_3*(A_0_3*P_0_1 + A_1_3*P_1_1 + A_2_3*P_1_2 + A_3_3*P_1_3) + A_2_3*(A_0_3*P_0_2 + A_1_3*P_1_2 + A_2_3*P_2_2 + A_3_3*P_2_3) + A_3_3*(A_0_3*P_0_3 + A_1_3*P_1_3 + A_2_3*P_2_3 + A_3_3*P_3_3);
        ms_ric.R_bar(0,0) += B_0_0*tmp_ric16 + B_1_0*tmp_ric17 + B_2_0*tmp_ric18 + B_3_0*tmp_ric19;
        ms_ric.H_bar(0,0) += A_0_0*tmp_ric16;
        ms_ric.H_bar(0,1) += A_0_1*tmp_ric16 + A_1_1*tmp_ric17 + A_2_1*tmp_ric18 + A_3_1*tmp_ric19;
        ms_ric.H_bar(0,2) += A_0_2*tmp_ric16 + A_2_2*tmp_ric18;
        ms_ric.H_bar(0,3) += A_0_3*tmp_ric16 + A_1_3*tmp_ric17 + A_2_3*tmp_ric18 + A_3_3*tmp_ric19;
        ms_ric.q_bar(0,0) += A_0_0*p_0;
        ms_ric.q_bar(1,0) += A_0_1*p_0 + A_1_1*p_1 + A_2_1*p_2 + A_3_1*p_3;
        ms_ric.q_bar(2,0) += A_0_2*p_0 + A_2_2*p_2;
        ms_ric.q_bar(3,0) += A_0_3*p_0 + A_1_3*p_1 + A_2_3*p_2 + A_3_3*p_3;
        ms_ric.r_bar(0,0) += B_0_0*p_0 + B_1_0*p_1 + B_2_0*p_2 + B_3_0*p_3;

        // Fill Lower Triangles (Symmetry)
        ms_ric.Q_bar(1,0) = ms_ric.Q_bar(0,1);
        ms_ric.Q_bar(2,0) = ms_ric.Q_bar(0,2);
        ms_ric.Q_bar(3,0) = ms_ric.Q_bar(0,3);
        ms_ric.Q_bar(2,1) = ms_ric.Q_bar(1,2);
        ms_ric.Q_bar(3,1) = ms_ric.Q_bar(1,3);
        ms_ric.Q_bar(3,2) = ms_ric.Q_bar(2,3);

    }

};

} // namespace minisolver
