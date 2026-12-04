#include "phase_space.hpp"
#include <cmath>
#include <iostream>
#include "omp.h"
#include <stdexcept>


PhaseSpace::PhaseSpace(const MoyalConfig& config) : config_(config) {
    initializeGrids();
    createMeshgrids();
    setupFFT();

    omp_set_num_threads(FFTW_N_THREADS);
    int nthreads = omp_get_max_threads();
    std::cout << "using " << nthreads << " threads" << std::endl;
}

PhaseSpace::~PhaseSpace() {
    for (int i = 0; i < FFTW_N_THREADS; i++) {
        if (fft_context[i].fft_x_forward_)
            fftw_destroy_plan(fft_context[i].fft_x_forward_);
        if (fft_context[i].fft_x_backward_)
            fftw_destroy_plan(fft_context[i].fft_x_backward_);
        if (fft_context[i].fft_p_forward_)
            fftw_destroy_plan(fft_context[i].fft_p_forward_);
        if (fft_context[i].fft_p_backward_)
            fftw_destroy_plan(fft_context[i].fft_p_backward_);
        if (fft_context[i].work_x_in)
            fftw_free(fft_context[i].work_x_in);
        if (fft_context[i].work_p_in)
            fftw_free(fft_context[i].work_p_in);
        if (fft_context[i].work_x_out)
            fftw_free(fft_context[i].work_x_out);
        if (fft_context[i].work_p_out)
            fftw_free(fft_context[i].work_p_out);
    }
}

void PhaseSpace::initializeGrids() {
    x_vec_.resize(config_.gridX);
    dx_ = config_.ampX / config_.gridX;
    for (int i = 0; i < config_.gridX; ++i) {
        x_vec_[i] = -config_.ampX/2.0 + i * dx_;
    }

    p_vec_.resize(config_.gridP);
    dp_ = config_.ampP / config_.gridP;
    for (int i = 0; i < config_.gridP; ++i) {
        p_vec_[i] = -config_.ampP/2.0 + i * dp_;
    }

    kx_vec_.resize(config_.gridX);
    kp_vec_.resize(config_.gridP);

    for (int i = 0; i < config_.gridX; ++i) {
        int n = (i < config_.gridX/2) ? i : i - config_.gridX;
        kx_vec_[i] = 2.0 * M_PI * n / (config_.gridX * dx_);
    }

    for (int i = 0; i < config_.gridP; ++i) {
        int n = (i < config_.gridP/2) ? i : i - config_.gridP;
        kp_vec_[i] = 2.0 * M_PI * n / (config_.gridP * dp_);
    }
}

void PhaseSpace::createMeshgrids() {
    X_.resize(config_.gridX, std::vector<double>(config_.gridP));
    P_.resize(config_.gridX, std::vector<double>(config_.gridP));
    KX_.resize(config_.gridX, std::vector<double>(config_.gridP));
    KP_.resize(config_.gridX, std::vector<double>(config_.gridP));

    for (int i = 0; i < config_.gridX; ++i) {
        for (int j = 0; j < config_.gridP; ++j) {
            X_[i][j] = x_vec_[i];
            P_[i][j] = p_vec_[j];
            KX_[i][j] = kx_vec_[i];
            KP_[i][j] = kp_vec_[j];
        }
    }
}

void PhaseSpace::setupFFT() {
    // int res = fftw_init_threads();
    // if (res == 0){
    //     throw std::runtime_error("FFTW thread init failed");
    // }

    for (int i = 0; i < FFTW_N_THREADS; i++) {
        fft_context[i].work_x_in = fftw_alloc_complex(config_.gridX);
        fft_context[i].work_p_in = fftw_alloc_complex(config_.gridP);

        fft_context[i].work_x_out = fftw_alloc_complex(config_.gridX);
        fft_context[i].work_p_out = fftw_alloc_complex(config_.gridP);
        if (!fft_context[i].work_x_in || !fft_context[i].work_p_in ||
            !fft_context[i].work_x_out || !fft_context[i].work_p_out) {
            throw std::runtime_error("Failed to allocate FFTW memory");
        }
        // fftw_plan_with_nthreads(FFTW_N_THREADS);
        fft_context[i].fft_x_forward_ = fftw_plan_dft_1d(
            config_.gridX, fft_context[i].work_x_in, fft_context[i].work_x_out, FFTW_FORWARD, FFTW_MEASURE);
        // fftw_plan_with_nthreads(FFTW_N_THREADS);
        fft_context[i].fft_x_backward_ = fftw_plan_dft_1d(
            config_.gridX, fft_context[i].work_x_in, fft_context[i].work_x_out, FFTW_BACKWARD, FFTW_MEASURE);

        // fftw_plan_with_nthreads(FFTW_N_THREADS);
        fft_context[i].fft_p_forward_ = fftw_plan_dft_1d(
            config_.gridP, fft_context[i].work_p_in, fft_context[i].work_p_out, FFTW_FORWARD, FFTW_MEASURE);
        // fftw_plan_with_nthreads(FFTW_N_THREADS);
        fft_context[i].fft_p_backward_ = fftw_plan_dft_1d(
            config_.gridP, fft_context[i].work_p_in, fft_context[i].work_p_out, FFTW_BACKWARD, FFTW_MEASURE);
    }
}

void PhaseSpace::fft_x(ComplexMatrix &data, bool forward) {
#pragma omp parallel for
    for (int j = 0; j < config_.gridP; ++j) {

        int thread_id = omp_get_thread_num();

        for (int i = 0; i < config_.gridX; ++i) {
            fft_context[thread_id].work_x_in[i][0] = data[i][j].real();
            fft_context[thread_id].work_x_in[i][1] = data[i][j].imag();
        }

        if (forward) {
            fftw_execute(fft_context[thread_id].fft_x_forward_);
        } else {
            fftw_execute(fft_context[thread_id].fft_x_backward_);
            for (int i = 0; i < config_.gridX; ++i) {
                fft_context[thread_id].work_x_out[i][0] /= config_.gridX;
                fft_context[thread_id].work_x_out[i][1] /= config_.gridX;
            }
        }

        for (int i = 0; i < config_.gridX; ++i) {
            data[i][j].real(fft_context[thread_id].work_x_out[i][0]);
            data[i][j].imag(fft_context[thread_id].work_x_out[i][1]);
        }
    }
}

void PhaseSpace::fft_p(ComplexMatrix &data, bool forward) {
#pragma omp parallel for
    for (int i = 0; i < config_.gridX; ++i) {
        int thread_id = omp_get_thread_num();

        for (int j = 0; j < config_.gridP; ++j) {
            fft_context[thread_id].work_p_in[j][0] = data[i][j].real();
            fft_context[thread_id].work_p_in[j][1] = data[i][j].imag();
        }

        if (forward) {
            fftw_execute(fft_context[thread_id].fft_p_forward_);
        } else {
            fftw_execute(fft_context[thread_id].fft_p_backward_);
            for (int j = 0; j < config_.gridP; ++j) {
                fft_context[thread_id].work_p_out[j][0] /= config_.gridP;
                fft_context[thread_id].work_p_out[j][1] /= config_.gridP;
            }
        }

        for (int j = 0; j < config_.gridP; ++j) {
            data[i][j].real(fft_context[thread_id].work_p_out[j][0]);
            data[i][j].imag(fft_context[thread_id].work_p_out[j][1]);
        }
    }
}

void PhaseSpace::fftshift_x(ComplexMatrix& data) {
    ComplexMatrix temp = data;
    int nx = config_.gridX;
    int np = config_.gridP;

    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < np; ++j) {
            int new_i = (i + nx/2) % nx;
            data[new_i][j] = temp[i][j];
        }
    }
}

void PhaseSpace::fftshift_p(ComplexMatrix& data) {
    ComplexMatrix temp = data;
    int nx = config_.gridX;
    int np = config_.gridP;

    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < np; ++j) {
            int new_j = (j + np/2) % np;
            data[i][new_j] = temp[i][j];
        }
    }
}
