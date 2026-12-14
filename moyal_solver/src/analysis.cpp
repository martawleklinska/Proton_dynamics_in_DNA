#include "analysis.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace fs = std::filesystem;

namespace {
void writeColumns(const std::string& path, const std::string& header,
                  const std::vector<const std::vector<double>*>& cols, bool append = false) {
    std::ofstream f(path, append ? std::ios::app : std::ios::trunc);
    if (!f) throw std::runtime_error("Cannot open " + path);
    f << std::setprecision(12);
    if (!append) f << "# " << header << "\n";
    for (size_t i = 0; i < cols[0]->size(); ++i) {
        for (size_t c = 0; c < cols.size(); ++c) f << (*cols[c])[i] << (c + 1 < cols.size() ? " " : "\n");
    }
}
std::string num(double v) { std::ostringstream s; s << std::setprecision(8) << v; return s.str(); }

double sinc(double x) { return std::abs(x) < 1e-12 ? 1.0 : std::sin(x) / x; }

/// indeks końca (włącznie) próbek z t <= t_max
size_t lastIndex(const TimeSeries& ts, double t_max) {
    if (ts.t.empty()) throw std::runtime_error("empty time series");
    if (t_max <= 0) return ts.t.size() - 1;
    size_t n = 0;
    while (n + 1 < ts.t.size() && ts.t[n + 1] <= t_max + 1e-9) ++n;
    return n;
}
}  // namespace

Analysis::Analysis(const MoyalConfig& cfg, double x_barrier, std::string out_root)
    : cfg_(cfg), xb_(x_barrier), out_(std::move(out_root)) {
    if (!out_.empty() && out_.back() != '/') out_ += '/';
    fs::create_directories(out_);
}

double Analysis::findBarrierTop(const Potential& V, double a, double b, int n) {
    double best = a, vbest = V(a);
    for (int i = 1; i <= n; ++i) {
        double x = a + (b - a) * i / n, v = V(x);
        if (v > vbest) { vbest = v; best = x; }
    }
    return best;
}

double Analysis::transmissionFromFile(const std::string& path) const {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open " + path);
    const double dx = cfg_.ampX / cfg_.gridX, dp = cfg_.ampP / cfg_.gridP;
    double x, p, re, im, sum = 0.0;
    while (f >> x >> p >> re >> im) {
        // ułamkowa waga komórki [x-dx/2, x+dx/2] leżącej na x_b
        double w = std::clamp((x + 0.5 * dx - xb_) / dx, 0.0, 1.0);
        sum += w * re;
    }
    return sum * dx * dp;
}

TimeSeries Analysis::transmission(const std::string& dir, const std::string& tag) const {
    std::vector<std::pair<long long, std::string>> files;
    for (const auto& e : fs::directory_iterator(dir)) {
        const std::string name = e.path().filename().string();
        if (name.rfind("wigner_", 0) == 0 && e.path().extension() == ".dat")
            files.emplace_back(std::stoll(name.substr(7)), e.path().string());
    }
    if (files.empty()) throw std::runtime_error("No wigner_*.dat in " + dir);
    std::sort(files.begin(), files.end());

    TimeSeries ts;
    ts.t.resize(files.size());
    ts.P.resize(files.size());
#pragma omp parallel for schedule(dynamic)
    for (long i = 0; i < (long)files.size(); ++i) {
        ts.t[i] = files[i].first * cfg_.dt;           // krok -> czas
        ts.P[i] = transmissionFromFile(files[i].second);
    }
    writeColumns(out_ + "P_t_" + tag + ".dat", "t[a.u.] P(t)", {&ts.t, &ts.P});
    return ts;
}

double Analysis::meanProbability(const TimeSeries& ts, double E0, double nu, double t_max) const {
    size_t n = lastIndex(ts, t_max);
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) s += 0.5 * (ts.P[i] + ts.P[i + 1]) * (ts.t[i + 1] - ts.t[i]);
    double mean = (n > 0) ? s / (ts.t[n] - ts.t[0]) : ts.P[0];

    std::vector<double> a{nu}, b{mean};
    writeColumns(out_ + "meanP_E0_" + num(E0) + ".dat", "nu[a.u.] <P>", {&a, &b}, fs::exists(out_ + "meanP_E0_" + num(E0) + ".dat"));
    return mean;
}

std::pair<double, double> Analysis::maxProbability(const TimeSeries& ts, double E0, double nu,
                                                   double t_max) const {
    size_t n = lastIndex(ts, t_max), imax = 0;
    for (size_t i = 0; i <= n; ++i) if (ts.P[i] > ts.P[imax]) imax = i;

    std::vector<double> a{nu}, b{ts.P[imax]}, c{ts.t[imax]};
    std::string path = out_ + "Pmax_E0_" + num(E0) + ".dat";
    writeColumns(path, "nu[a.u.] Pmax t_at_max[a.u.]", {&a, &b, &c}, fs::exists(path));
    return {ts.P[imax], ts.t[imax]};
}

Spectrum Analysis::powerSpectrum(const TimeSeries& ts, double omega_max, int n_omega,
                                 const std::string& tag, double t_max, bool subtract_mean) const {
    size_t n = lastIndex(ts, t_max);
    double mean = 0.0;
    if (subtract_mean) {   // usuwa dominujący pik w ω=0, żeby było widać resztę
        for (size_t i = 0; i < n; ++i) mean += 0.5 * (ts.P[i] + ts.P[i + 1]) * (ts.t[i + 1] - ts.t[i]);
        mean /= (ts.t[n] - ts.t[0]);
    }
    Spectrum S;
    S.omega.resize(n_omega); S.re.resize(n_omega); S.im.resize(n_omega); S.amp.resize(n_omega);
#pragma omp parallel for
    for (int k = 0; k < n_omega; ++k) {
        double w = omega_max * k / (n_omega - 1);
        std::complex<double> acc = 0.0;
        for (size_t i = 0; i < n; ++i) {
            std::complex<double> f0 = (ts.P[i] - mean) * std::exp(std::complex<double>(0, -w * ts.t[i]));
            std::complex<double> f1 = (ts.P[i + 1] - mean) * std::exp(std::complex<double>(0, -w * ts.t[i + 1]));
            acc += 0.5 * (f0 + f1) * (ts.t[i + 1] - ts.t[i]);
        }
        S.omega[k] = w; S.re[k] = acc.real(); S.im[k] = acc.imag(); S.amp[k] = std::abs(acc);
    }
    writeColumns(out_ + "spectrum_" + tag + ".dat", "omega[a.u.] Re Im |Pi|", {&S.omega, &S.re, &S.im, &S.amp});
    return S;
}

#ifdef WITH_EIGEN
#include <Eigen/Dense>
Spectrum Analysis::analyticSpectrum(const Potential& Ub, double x0, double p0, double sigma_x,
                                    double T, double omega_max, int n_omega, int n_states,
                                    double xmin, double xmax, int N, const std::string& tag) const {
    using namespace Eigen;
    const double hb = cfg_.hbar, m = cfg_.mass, dx = (xmax - xmin) / (N + 1);
    std::vector<double> x(N);
    for (int i = 0; i < N; ++i) x[i] = xmin + (i + 1) * dx;

    MatrixXd H = MatrixXd::Zero(N, N);
    const double kin = hb * hb / (2 * m * dx * dx);
    for (int i = 0; i < N; ++i) {
        H(i, i) = 2 * kin + Ub(x[i], 0.0);
        if (i + 1 < N) H(i, i + 1) = H(i + 1, i) = -kin;
    }
    SelfAdjointEigenSolver<MatrixXd> es(H);
    const VectorXd E = es.eigenvalues();
    MatrixXd phi = es.eigenvectors() / std::sqrt(dx);   // ∫φ_kφ_l dx = δ_kl

    // stan początkowy odpowiadający Wignerowi exp(-x²/2σ² - 2σ²p²/ħ²)
    VectorXcd psi(N);
    for (int i = 0; i < N; ++i)
        psi(i) = std::pow(2 * M_PI * sigma_x * sigma_x, -0.25) *
                 std::exp(-(x[i] - x0) * (x[i] - x0) / (4 * sigma_x * sigma_x)) *
                 std::exp(std::complex<double>(0, p0 * x[i] / hb));

    const int K = std::min(n_states, N);
    VectorXcd a(K);
    double norm = 0;
    for (int k = 0; k < K; ++k) { a(k) = (phi.col(k).cast<std::complex<double>>().dot(psi)) * dx; norm += std::norm(a(k)); }
    std::cout << "sum |a_k|^2 (K=" << K << ") = " << norm << " (powinno być ~1)\n";

    MatrixXd Pkl = MatrixXd::Zero(K, K);
    for (int i = 0; i < N; ++i) {
        double w = std::clamp((x[i] + 0.5 * dx - xb_) / dx, 0.0, 1.0);
        if (w == 0) continue;
        for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) Pkl(k, l) += w * phi(i, k) * phi(i, l) * dx;
    }

    Spectrum S;
    S.omega.resize(n_omega); S.re.resize(n_omega); S.im.resize(n_omega); S.amp.resize(n_omega);
    const std::complex<double> I(0, 1);
#pragma omp parallel for
    for (int s = 0; s < n_omega; ++s) {
        double w = omega_max * s / (n_omega - 1);
        std::complex<double> diag = 0, off = 0;
        for (int k = 0; k < K; ++k) diag += std::norm(a(k)) * Pkl(k, k);
        diag *= sinc(w * T / 2);
        for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) {
            if (k == l) continue;
            double wkl = (E(k) - E(l)) / hb;
            off += std::conj(a(k)) * a(l) * Pkl(k, l) * std::exp(I * (wkl * T / 2)) * sinc((wkl - w) * T / 2);
        }
        std::complex<double> Pi = T * std::exp(-I * (w * T / 2)) * (diag + off);
        S.omega[s] = w; S.re[s] = Pi.real(); S.im[s] = Pi.imag(); S.amp[s] = std::abs(Pi);
    }
    writeColumns(out_ + "spectrum_analytic_" + tag + ".dat", "omega[a.u.] Re Im |Pi|", {&S.omega, &S.re, &S.im, &S.amp});

    // lista częstości Bohra z istotnymi wagami – do porównania z pikami
    std::vector<double> wk, wl, wv;
    for (int k = 0; k < K; ++k) for (int l = k + 1; l < K; ++l) {
        double wt = std::abs(std::conj(a(k)) * a(l) * Pkl(k, l));
        if (wt > 1e-6) { wk.push_back(k); wl.push_back(l); wv.push_back((E(k) - E(l)) / hb); }
    }
    std::vector<double> wt2(wv.size());
    for (size_t i = 0; i < wv.size(); ++i) wt2[i] = std::abs(std::conj(a((int)wk[i])) * a((int)wl[i]) * Pkl((int)wk[i], (int)wl[i]));
    writeColumns(out_ + "bohr_" + tag + ".dat", "k l omega_kl[a.u.] |a_k* a_l P_kl|", {&wk, &wl, &wv, &wt2});
    return S;
}
#endif

TimeSeries Analysis::loadTransmission(const std::string& dir, const std::string& tag) const {
    const std::string path = dir + "transmission.dat";
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open " + path);

    TimeSeries ts;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        double t, P;
        if (ss >> t >> P) { ts.t.push_back(t); ts.P.push_back(P); }
    }
    if (ts.t.size() < 2) throw std::runtime_error("Too few samples in " + path);

    writeColumns(out_ + "P_t_" + tag + ".dat", "t[a.u.] P(t)", {&ts.t, &ts.P});
    return ts;
}
