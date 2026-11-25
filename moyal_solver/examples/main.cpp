#include "moyal_solver.hpp"
#include "potentials.hpp"
#include <iostream>
#include <filesystem>

Params* Params::_instance = nullptr;
// 1 a.u. = 514 V / nm
// atomic units [0.00053479, 0.011104192, 0.021673594, 0.032242996, 0.042812398, 0.05284701]
// in V/nm: [0.27488206000000004, 5.707554688, 11.140227316, 16.572899944000003, 22.005572572000002, 27.16336314]

int main() {
        Params* p = Params::get_instance();
        p->E0 = 0.05284701; //0, 0.00053479, 0.011104192, 0.021673594, 0.032242996, 0.042812398, 0.05284701
        p-> omega = 0.00024189;

        std::filesystem::create_directories("./output");

        MoyalConfig config;

        std::cout << "=== Moyal Equation Solver ===\n";
        std::cout << "Grid: " << config.gridX << " x " << config.gridP << "\n";
        std::cout << "Time steps: " << config.timeSteps << ", dt = " << config.dt << "\n";
        std::cout << "Initial conditions: x0 = " << config.x_init
                  << ", p0 = " << config.p_init << "\n\n";

        auto potential = std::make_unique<GodbeerElectric>();

        MoyalSolver solver(config, std::move(potential));

        solver.setInitialGaussian(config.x_init, config.p_init,
                                 config.sigma_x, config.sigma_p);

        std::cout << "Initial state set. Starting evolution...\n";

        solver.evolve();



    return 0;
}
