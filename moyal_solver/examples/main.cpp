#include "moyal_solver.hpp"
#include "potentials.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

Params* Params::_instance = nullptr;

// ── konwersje SI -> jednostki atomowe ─────────────────────────────────────────
namespace au {
constexpr double TIME_S         = 2.4188843265857e-17;  // 1 a.u. czasu [s]
constexpr double FIELD_V_PER_NM = 514.220675;           // 1 a.u. pola [V/nm]
inline double field_from_Vnm(double E) { return E / FIELD_V_PER_NM; }
inline double freq_from_THz(double nu) { return nu * 1e12 * TIME_S; }  // ν[a.u.] = ν[Hz]·t_au
}  // namespace au

int main(int argc, char* argv[]) {
    if (argc != 3 && argc != 4) {
        std::cerr << "usage: " << argv[0] << " <E0 [V/nm]> <nu [THz]> [n_periods]\n";
        return 1;
    }

    double E0_SI, nu_SI, n_periods = 0.0;
    try {
        E0_SI = std::stod(argv[1]);
        nu_SI = std::stod(argv[2]);
        if (argc == 4) n_periods = std::stod(argv[3]);
    } catch (const std::invalid_argument&) {
        std::cerr << "E0, nu (and n_periods) must be numbers\n";
        return 1;
    } catch (const std::out_of_range&) {
        std::cerr << "E0, nu or n_periods outside the supported range\n";
        return 1;
    }
    if (E0_SI < 0.0 || nu_SI < 0.0 || n_periods < 0.0) {
        std::cerr << "E0, nu and n_periods must be non-negative\n";
        return 1;
    }

    // jednostki atomowe używane w całym solverze
    Params* p = Params::get_instance();
    p->E0 = au::field_from_Vnm(E0_SI);
    p->nu = au::freq_from_THz(nu_SI);

    MoyalConfig config;

    // opcjonalnie: czas symulacji = n_periods okresów pola
    if (n_periods > 0.0 && p->nu > 0.0) {
        const double period = 1.0 / p->nu;  // [a.u.]
        const int steps = static_cast<int>(std::ceil(n_periods * period / config.dt));
        config.timeSteps = std::max(config.timeSteps, steps);
    }

    // folder w jednostkach SI: output_E0_<V/nm>_nu_<THz>/
    std::ostringstream outputDir;
    outputDir << "./output_E0_" << std::setprecision(8) << E0_SI << "_nu_" << nu_SI;
    config.outputDir = outputDir.str() + "/";
    std::filesystem::create_directories(config.outputDir);

    std::cout << "=== Moyal Equation Solver ===\n";
    std::cout << "E0 = " << E0_SI << " V/nm = " << p->E0 << " a.u.\n";
    std::cout << "nu = " << nu_SI << " THz = " << p->nu << " a.u.\n";
    std::cout << "Grid: " << config.gridX << " x " << config.gridP << "\n";
    std::cout << "Time steps: " << config.timeSteps << ", dt = " << config.dt
              << " (t_max = " << config.timeSteps * config.dt * au::TIME_S * 1e12 << " ps)\n";
    std::cout << "Initial conditions: x0 = " << config.x_init
              << ", p0 = " << config.p_init << "\n\n";

    auto potential = std::make_unique<GodbeerElectric>();

    // maksimum bariery (współrzędna v), bez pola: t = 0 -> sin(0) = 0
    {
        double best = -1e300, xb = 0.0;
        for (int i = 0; i <= 30000; ++i) {
            double v = -1.5 + 3.0 * i / 30000;
            double u = (*potential)(v, 0.0);
            if (u > best) { best = u; xb = v; }
        }
        config.x_barrier = xb;   // wymaga pola x_barrier w MoyalConfig
        std::cout << "x_barrier = " << xb << "\n";
    }

    MoyalSolver solver(config, std::move(potential));
    solver.setInitialGaussian(config.x_init, config.p_init, config.sigma_x, config.sigma_p);

    std::cout << "Initial state set. Starting evolution...\n";
    solver.evolve();
    return 0;
}
