#pragma once
#include "moyal_setup.hpp"
#include <string>
#include <vector>
#include <utility>

struct TimeSeries {
    std::vector<double> t;   ///< czas [a.u.]
    std::vector<double> P;   ///< P(t)
};

struct Spectrum {
    std::vector<double> omega, re, im, amp;   ///< amp = |Pi(omega)|
};

/**
 * @brief Analiza wyników równania Moyala: P(t), <P>(nu), P_max, widmo Pi(omega).
 * Wyniki zapisywane w out_root (domyślnie ./analysis/).
 */
class Analysis {
public:
    Analysis(const MoyalConfig& cfg, double x_barrier, std::string out_root = "./analysis/");

    /// P(t) = int dp int_{x_b}^inf dx Re W, z plików wigner_*.dat w dir
    TimeSeries transmission(const std::string& dir, const std::string& tag) const;
    /// P(t) z transmission.dat zapisanego online przez solver (pełna siatka, bez obcięcia)
    TimeSeries loadTransmission(const std::string& dir, const std::string& tag) const;

    /// <P> = 1/(t_max - t_0) int P dt (trapezy); dopisuje "nu <P>" do meanP_E0_<E0>.dat
    double meanProbability(const TimeSeries& ts, double E0, double nu, double t_max = -1) const;

    /// max_t P(t), t <= t_max; dopisuje "nu Pmax t_at_max" do Pmax_E0_<E0>.dat
    std::pair<double, double> maxProbability(const TimeSeries& ts, double E0, double nu,
                                             double t_max = -1) const;

    /// Pi(omega) = int_0^{t_max} P(t) e^{-i omega t} dt, liczone numerycznie z P(t)
    Spectrum powerSpectrum(const TimeSeries& ts, double omega_max, int n_omega,
                           const std::string& tag, double t_max = -1,
                           bool subtract_mean = false) const;

#ifdef WITH_EIGEN
    /// Widmo analityczne (wzór z pracy) dla STATYCZNEGO Ub: diagonalizacja H, a_k, P_kl, omega_kl
    Spectrum analyticSpectrum(const Potential& Ub, double x0, double p0, double sigma_x,
                              double t_max, double omega_max, int n_omega, int n_states,
                              double xmin, double xmax, int N, const std::string& tag) const;
#endif

    /// Położenie maksimum bariery (argmax potencjału w [a,b])
    static double findBarrierTop(const Potential& V, double a, double b, int n = 20000);

private:
    double transmissionFromFile(const std::string& path) const;
    MoyalConfig cfg_;
    double xb_;
    std::string out_;
};
