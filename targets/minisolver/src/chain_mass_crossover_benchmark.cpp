#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "chain_mass_crossover_case.h"
#include "chainmassmodel.h"
#include "minisolver/solver/solver.h"

using namespace minisolver;

namespace {

using namespace minisolver_crossover;

static_assert(ChainMassModel::NX == kNX, "ChainMassModel::NX mismatch");
static_assert(ChainMassModel::NU == kNU, "ChainMassModel::NU mismatch");
static_assert(ChainMassModel::NC == kNC, "ChainMassModel::NC mismatch");
static_assert(ChainMassModel::NP == kNP, "ChainMassModel::NP mismatch");

constexpr int kPDist = 0;
constexpr int kPXRef = 3 * kM;
constexpr int kPWX = 3 * kM + kNX;
constexpr int kPWU = 3 * kM + 2 * kNX;

double percentile(std::vector<double> values, double frac) {
    if (values.empty()) {
        return 0.0;
    }
    std::sort(values.begin(), values.end());
    const double idx = frac * static_cast<double>(values.size() - 1);
    const auto lo = static_cast<size_t>(std::floor(idx));
    const auto hi = static_cast<size_t>(std::ceil(idx));
    const double w = idx - static_cast<double>(lo);
    return values[lo] * (1.0 - w) + values[hi] * w;
}

bool is_success(SolverStatus status) {
    return status == SolverStatus::OPTIMAL || status == SolverStatus::FEASIBLE;
}

template <size_t N>
MSVec<double, static_cast<int>(N)> to_msvec(const std::array<double, N>& values) {
    MSVec<double, static_cast<int>(N)> out;
    for (size_t i = 0; i < N; ++i) {
        out(static_cast<int>(i)) = values[i];
    }
    return out;
}

template <int N>
std::array<double, static_cast<size_t>(N)> to_array(const MSVec<double, N>& values) {
    std::array<double, static_cast<size_t>(N)> out{};
    for (int i = 0; i < N; ++i) {
        out[static_cast<size_t>(i)] = values(i);
    }
    return out;
}

void set_chain_cost_parameters(MiniSolver<ChainMassModel, 64>& solver) {
    std::array<double, kNX> stage_wx{};
    stage_wx.fill(2.0);
    const double strong_penalty = static_cast<double>(kM + 1);
    stage_wx[3 * kM + 0] = 2.0 * strong_penalty;
    stage_wx[3 * kM + 1] = 2.0 * strong_penalty;
    stage_wx[3 * kM + 2] = 2.0 * strong_penalty;

    const std::array<double, kNU> stage_wu = {0.02, 0.02, 0.02};
    const std::array<double, kNU> terminal_wu = {0.0, 0.0, 0.0};

    for (int k = 0; k <= kHorizon; ++k) {
        for (int i = 0; i < 3 * kM; ++i) {
            solver.set_parameter(k, kPDist + i, 0.0);
        }
        for (int i = 0; i < kNX; ++i) {
            solver.set_parameter(k, kPXRef + i, kXRest[static_cast<size_t>(i)]);
            solver.set_parameter(k, kPWX + i, stage_wx[static_cast<size_t>(i)]);
        }
        const auto& wu = (k < kHorizon) ? stage_wu : terminal_wu;
        for (int i = 0; i < kNU; ++i) {
            solver.set_parameter(k, kPWU + i, wu[static_cast<size_t>(i)]);
        }
    }
}

void shift_primal_guess(MiniSolver<ChainMassModel, 64>& solver) {
    const int N = solver.get_horizon();
    for (int k = 0; k < N; ++k) {
        for (int i = 0; i < kNX; ++i) {
            solver.set_state_guess(k, i, solver.get_state(k + 1, i));
        }
    }
    for (int k = 0; k < N - 1; ++k) {
        for (int i = 0; i < kNU; ++i) {
            solver.set_control_guess(k, i, solver.get_control(k + 1, i));
        }
    }
    for (int i = 0; i < kNU; ++i) {
        solver.set_control_guess(N - 1, i, solver.get_control(N - 1, i));
    }
}

double compute_total_cost(const MiniSolver<ChainMassModel, 64>& solver) {
    double total = 0.0;
    for (int k = 0; k <= kHorizon; ++k) {
        total += solver.get_stage_cost(k);
    }
    return total;
}

double compute_max_hard_violation(const MiniSolver<ChainMassModel, 64>& solver) {
    double max_v = 0.0;
    // First 6 constraints are hard control bounds |u_j| <= 1; remaining kM+1 are L2 soft wall constraints.
    for (int k = 0; k < kHorizon; ++k) {
        for (int c = 0; c < 6; ++c) {
            max_v = std::max(max_v, std::max(0.0, solver.get_constraint_val(k, c)));
        }
    }
    return max_v;
}

double compute_wall_distance(const std::array<double, kNX>& state) {
    double min_dist = std::numeric_limits<double>::infinity();
    for (int i = 0; i <= kM; ++i) {
        min_dist = std::min(min_dist, state[static_cast<size_t>(3 * i + 1)] - kYPosWall);
    }
    return min_dist;
}

double compute_state_error_l2(const std::array<double, kNX>& state) {
    double sum_sq = 0.0;
    for (int i = 0; i < kNX; ++i) {
        const double d = state[static_cast<size_t>(i)] - kXRest[static_cast<size_t>(i)];
        sum_sq += d * d;
    }
    return std::sqrt(sum_sq);
}

struct StepRecord {
    int episode = 0;
    int step = 0;
    SolverStatus status = SolverStatus::UNSOLVED;
    int iterations = 0;
    double time_ms = 0.0;
    double total_cost = 0.0;
    double max_hard_violation = 0.0;
    double wall_dist = 0.0;
    double state_err_l2 = 0.0;
};

}  // namespace

int main(int argc, char** argv) {
    int warmup_episodes = 2;
    int episodes = 10;
    std::string output_csv;
    std::string profile = "default";

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--warmup-episodes" && i + 1 < argc) {
            warmup_episodes = std::stoi(argv[++i]);
        } else if (arg == "--episodes" && i + 1 < argc) {
            episodes = std::stoi(argv[++i]);
        } else if (arg == "--output" && i + 1 < argc) {
            output_csv = argv[++i];
        } else if (arg == "--profile" && i + 1 < argc) {
            profile = argv[++i];
        } else {
            std::cerr << "Unknown argument: " << arg << "\n";
            return 2;
        }
    }

    SolverConfig config;
    config.print_level = PrintLevel::NONE;
    config.integrator = IntegratorType::RUNGE_KUTTA_4;
    config.barrier_strategy = BarrierStrategy::MEHROTRA;
    config.line_search_type = (profile == "speed") ? LineSearchType::NONE : LineSearchType::FILTER;
    config.termination_profile =
        (profile == "speed") ? TerminationProfile::ACCEPTABLE_NMPC : TerminationProfile::STRICT_KKT;
    config.max_iters = 60;
    config.tol_con = 1e-4;
    config.tol_dual = 1e-4;
    config.tol_mu = 1e-4;
    config.enable_profiling = false;

    MiniSolver<ChainMassModel, 64> solver(kHorizon, Backend::CPU_SERIAL, config);

    std::vector<StepRecord> records;
    records.reserve(static_cast<size_t>(episodes * kSteps));

    for (int ep = -warmup_episodes; ep < episodes; ++ep) {
        solver.reset(ResetOption::FULL);
        solver.set_dt(kTs);
        std::array<double, kNX> current_state = kX0;
        solver.set_initial_state(std::vector<double>(current_state.begin(), current_state.end()));
        for (int k = 0; k < kHorizon; ++k) {
            for (int j = 0; j < kNU; ++j) {
                solver.set_control_guess(k, j, 0.0);
            }
        }
        set_chain_cost_parameters(solver);
        solver.rollout_dynamics();
        set_chain_cost_parameters(solver);

        for (int step = 0; step < kSteps; ++step) {
            const auto t0 = std::chrono::steady_clock::now();
            const SolverStatus status = solver.solve();
            const auto t1 = std::chrono::steady_clock::now();
            const double elapsed_ms =
                std::chrono::duration<double, std::milli>(t1 - t0).count();

            MSVec<double, kNU> u0;
            for (int j = 0; j < kNU; ++j) {
                u0(j) = solver.get_control(0, j);
            }

            MSVec<double, kNP> plant_p;
            plant_p.setZero();
            for (int j = 0; j < 3 * kM; ++j) {
                plant_p(j) = kDisturbances[static_cast<size_t>(step)][static_cast<size_t>(j)];
            }

            const auto next_state = ChainMassModel::integrate(
                to_msvec(current_state), u0, plant_p, kTs, IntegratorType::RUNGE_KUTTA_4);
            current_state = to_array(next_state);

            if (ep >= 0) {
                StepRecord rec;
                rec.episode = ep;
                rec.step = step;
                rec.status = status;
                rec.iterations = solver.get_iteration_count();
                rec.time_ms = elapsed_ms;
                rec.total_cost = compute_total_cost(solver);
                rec.max_hard_violation = compute_max_hard_violation(solver);
                rec.wall_dist = compute_wall_distance(current_state);
                rec.state_err_l2 = compute_state_error_l2(current_state);
                records.push_back(rec);
            }

            shift_primal_guess(solver);
            solver.set_initial_state(std::vector<double>(current_state.begin(), current_state.end()));
            solver.reset(ResetOption::ALG_STATE);
        }
    }

    if (!output_csv.empty()) {
        std::filesystem::path out_path(output_csv);
        std::filesystem::create_directories(out_path.parent_path());
        std::ofstream out(out_path);
        out << "episode,step,status,iterations,time_ms,total_cost,max_constraint_violation,wall_dist,state_err_l2\n";
        out << std::setprecision(12);
        for (const auto& r : records) {
            out << r.episode << ',' << r.step << ',' << status_to_string(r.status) << ','
                << r.iterations << ',' << r.time_ms << ',' << r.total_cost << ','
                << r.max_hard_violation << ',' << r.wall_dist << ',' << r.state_err_l2 << '\n';
        }
    }

    std::vector<double> times;
    times.reserve(records.size());
    int success_count = 0;
    double iter_sum = 0.0;
    double min_wall = std::numeric_limits<double>::infinity();
    double max_viol = 0.0;
    double final_err_sum = 0.0;
    int final_err_count = 0;

    for (const auto& r : records) {
        times.push_back(r.time_ms);
        if (is_success(r.status)) {
            ++success_count;
        }
        iter_sum += static_cast<double>(r.iterations);
        min_wall = std::min(min_wall, r.wall_dist);
        max_viol = std::max(max_viol, r.max_hard_violation);
        if (r.step == kSteps - 1) {
            final_err_sum += r.state_err_l2;
            ++final_err_count;
        }
    }

    const double n_samples = static_cast<double>(records.size());
    std::cout << std::setprecision(9)
              << "{\"n_mass\":" << kNMass
              << ",\"nx\":" << kNX
              << ",\"nu\":" << kNU
              << ",\"nc\":" << kNC
              << ",\"samples\":" << records.size()
              << ",\"success_rate\":" << (records.empty() ? 0.0 : success_count / n_samples)
              << ",\"avg_iterations\":" << (records.empty() ? 0.0 : iter_sum / n_samples)
              << ",\"mean_ms\":" << (records.empty() ? 0.0 : std::accumulate(times.begin(), times.end(), 0.0) / n_samples)
              << ",\"median_ms\":" << percentile(times, 0.50)
              << ",\"p95_ms\":" << percentile(times, 0.95)
              << ",\"p99_ms\":" << percentile(times, 0.99)
              << ",\"max_ms\":" << (times.empty() ? 0.0 : *std::max_element(times.begin(), times.end()))
              << ",\"min_wall_dist\":" << min_wall
              << ",\"max_hard_violation\":" << max_viol
              << ",\"final_state_err_l2\":" << (final_err_count > 0 ? final_err_sum / final_err_count : 0.0)
              << "}\n";
    return (success_count == static_cast<int>(records.size())) ? 0 : 1;
}
