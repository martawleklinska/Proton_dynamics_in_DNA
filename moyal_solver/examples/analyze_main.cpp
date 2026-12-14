#include "analysis.hpp"
#include "potentials.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>

Params* Params::_instance = nullptr;

namespace au {
constexpr double TIME_S = 2.4188843265857e-17;   // 1 a.u. czasu [s]
}

// usage: ./analyze <E0 [V/nm]> <nu [THz]> [t_max [a.u.]]
int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::cerr << "usage: " << argv[0] << " <E0 [V/nm]> <nu [THz]> [t_max [a.u.]]\n";
        return 1;
    }
    const double E0_SI = std::stod(argv[1]);   // V/nm
    const double nu_SI = std::stod(argv[2]);   // THz
    const double t_max = (argc > 3) ? std::stod(argv[3]) : -1.0;   // <=0: cały przebieg

    // identyczne nazewnictwo jak w main.cpp (wartości SI)
    std::ostringstream dir, tag;
    dir << "./output_E0_" << std::setprecision(8) << E0_SI << "_nu_" << nu_SI << "/";
    tag << "E0_" << std::setprecision(8) << E0_SI << "_nu_" << nu_SI;

    MoyalConfig cfg;   // potrzebne tylko do hbar, masy, x_init, p_init, sigma_x

    // ten sam potencjał co w symulacji; przy t = 0 człon pola znika, ale Params muszą być ustawione
    Params* p = Params::get_instance();
    p->E0 = 0.0;
    p->nu = 0.0;
    GodbeerElectric Ub;
    const double xb = Analysis::findBarrierTop(Ub, -1.5, 1.5);   // ok. 0.374
    std::cout << "x_b = " << xb << "\n";

    Analysis an(cfg, xb, "./analysis/");
    TimeSeries ts = an.loadTransmission(dir.str(), tag.str());

    // wyniki zapisywane w jednostkach SI (nu w THz, E0 w V/nm)
    double mean = an.meanProbability(ts, E0_SI, nu_SI, t_max);
    auto [pmax, tpmax] = an.maxProbability(ts, E0_SI, nu_SI, t_max);
    std::cout << "<P> = " << mean << ", Pmax = " << pmax << " at t = " << tpmax << " a.u.\n";

    // zakres widma: do 60 THz, ale nie powyżej Nyquista wynikającego z próbkowania P(t)
    const double dt_out = ts.t[1] - ts.t[0];
    const double omega_nyq = M_PI / dt_out;
    const double omega_60THz = 2.0 * M_PI * 60e12 * au::TIME_S;
    const double omega_max = std::min(omega_nyq, omega_60THz);
    an.powerSpectrum(ts, omega_max, 4000, tag.str(), t_max, /*subtract_mean=*/false);

#ifdef WITH_EIGEN
    if (E0_SI == 0.0) {   // wzór analityczny dotyczy układu bez pola
        const double T = (t_max > 0) ? t_max : ts.t.back();
        an.analyticSpectrum(Ub, cfg.x_init, cfg.p_init, cfg.sigma_x, T, omega_max, 4000,
                            /*n_states=*/40, -8.0, 8.0, 800, tag.str());
    }
#endif
    return 0;
}
