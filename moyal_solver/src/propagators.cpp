#include"propagators.hpp"
#include<cmath>

KineticPropagator::KineticPropagator(const PhaseSpace& phase_space, double mass)
    : Propagator(phase_space), mass_(mass) {
}

void KineticPropagator::computePropagator(double dt) {
}

void KineticPropagator::apply(ComplexMatrix& wigner, double dt, double time){
    const auto& KX = phase_space_.KX();  // lambda - częstotliwości po FFT_x
    const auto& P  = phase_space_.P();   // rzeczywisty pęd

    // computePropagator(dt);

    int nx = phase_space_.gridX();
    int np = phase_space_.gridP();
    #pragma omp parallel for
    for (int i = 0; i < nx; i++){
        for (int j = 0; j < np; j++){
            double phase = dt * P[i][j] * KX[i][j] / mass_;
            // propagator_matrix_[i][j] = std::exp(Complex(0.0, phase));
            double phase_sin;
            double phase_cos;
            sincos(phase, &phase_sin, &phase_cos);

            double wdf_real = wigner[i][j].real() * phase_cos - wigner[i][j].imag() * phase_sin;
            double wdf_imag = wigner[i][j].imag() * phase_cos + wigner[i][j].real() * phase_sin;
            wigner[i][j].real(wdf_real);
            wigner[i][j].imag(wdf_imag);

            // wigner[i][j] *= propagator_matrix_[i][j];
        }
    }
}

PotentialPropagator::PotentialPropagator(const PhaseSpace& phase_space,
                    std::unique_ptr<Potential> potential,
                    double hbar)
    : Propagator(phase_space), potential_(std::move(potential)), hbar_(hbar){

    }

void PotentialPropagator::computePropagator(double /* dt*/){

}
void PotentialPropagator::apply(ComplexMatrix& wigner, double dt, double time){
    computeMoyalBracket(wigner, dt, time);
}
void PotentialPropagator::computeMoyalBracket(ComplexMatrix& wigner, double dt, double t){
    const auto& X = phase_space_.X();
    const auto& KP = phase_space_.KP();

    int nx = phase_space_.gridX();
    int np = phase_space_.gridP();
    #pragma omp parallel for
    for (int i = 0; i < nx; i++){
        for (int j = 0; j < np; j++){
            double x = X[i][j];
            double theta = 0.5 * hbar_ * KP[i][j];

            double V_plus = (*potential_)(x + theta, t+dt/2);
            double V_minus = (*potential_)(x - theta, t+dt/2);
            double potential_diff = V_plus - V_minus;

            double phase_sin;
            double phase_cos;
            sincos(-dt * potential_diff, &phase_sin, &phase_cos);
            // Complex phase_factor = std::exp(Complex(0, -dt * potential_diff / hbar_));

            // propagator_matrix_[i][j] = phase_factor;
            double wdf_real = wigner[i][j].real() * phase_cos - wigner[i][j].imag() * phase_sin;
            double wdf_imag = wigner[i][j].imag() * phase_cos + wigner[i][j].real() * phase_sin;
            wigner[i][j].real(wdf_real);
            wigner[i][j].imag(wdf_imag);
        }
    }
}
