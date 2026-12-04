#include "moyal_solver.hpp"
#include "potentials.hpp"
#include <iostream>
#include<iomanip>
#include <stdexcept>
#include<string>
#include<sstream>
#include <filesystem>

Params* Params::_instance = nullptr;
// 1 a.u. = 514 V / nm
// atomic units [0.00053479, 0.011104192, 0.021673594, 0.032242996, 0.042812398, 0.05284701]
// in V/nm: [0.27488206, 5.707554688, 11.140227316, 16.572899944, 22.005572572, 27.16336314]

int main(int argc, char* argv[]) {
    if (argc != 3){
        std::cerr << "usage: " << argv[0] << "<E0> <nu>\n";
        return 1;
    }

        Params* p = Params::get_instance();
        try{
            p->E0 = std::stod(argv[1]);
            p->nu = std::stod(argv[2]);
        } catch (const std::invalid_argument&){
            std::cerr << "E0 and nu must be numbers\n";
            return 1;
        } catch (const std::out_of_range&){
            std::cerr << "E0 or nu outside the supprted range\n";
            return 1;
        }
        // p->E0 = 0.00053479; //0, 0.00053479, 0.011104192, 0.021673594, 0.032242996, 0.042812398, 0.05284701
        // p-> nu = 7.2566529797592e-5; //7.256652979759199e-6, 7.2566529797592e-5, 0.00012094421632931999, 0.000193510746126912, 0.00024188843265863998, 0.000290266119190368, 0.00048377686531727996, 0.0009675537306345599, 0.00145133059595184, 0.0019351074612691198, 0.0024188843265864, 0.00290266119190368, 0.0036283264898796, 0.0048377686531728, 0.006047210816466, 0.0072566529797592, 0.0084660951430524, 0.009312704657357639
        // [2.4188840000000002e-6, 3.628326e-6, 4.837768e-6, 6.04721e-6, 7.256652e-6, 8.466094e-6, 9.675536000000001e-6, 1.0884978e-5, 1.209442e-5, 2.418884e-5, 4.837768e-5, 7.256652e-5, 0.0001209442, 0.00019351072, 0.0002418884, 0.00029026608, 0.00033864376, 0.0003628326, 0.00038702144, 0.00041121028, 0.0004837768, 0.0009675536, 0.0014513304, 0.0019351072, 0.002418884, 0.0029026608, 0.0036283260000000003, 0.004837768, 0.00604721, 0.007256652000000001, 0.008466094, 0.0093127034]

        MoyalConfig config;
        std::ostringstream outputDir;
        outputDir << "./output_E0_" << std::setprecision(8) << p->E0 << "_nu_" << p->nu;
        config.outputDir = outputDir.str() + "/";

        std::filesystem::create_directories(config.outputDir);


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
