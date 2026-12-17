#pragma once
#include<vector>
#include<complex>
#include <string>
#include<memory>

using Complex = std::complex<double>;
using ComplexMatrix = std::vector<std::vector<Complex>>;
using RealMatrix = std::vector<std::vector<double>>;

/**
 * @brief Abstract Potential functions class
 * destructor must be virtual
 */
class Potential {
    public:
        virtual ~Potential() = default;
        virtual double operator()(double x, double t = 0.0) const = 0;
        virtual std::unique_ptr<Potential> clone() const = 0;
};

/**
 * @brief config params for Moyal eqn solver
 */

struct MoyalConfig {

    int gridX = 2048;
    int gridP = 2048;
    double ampX = 60.0;
    double ampP = 260.0;

    double hbar = 1.0;
    double mass = 1836.0;

    double dt = 10.;
    int timeSteps = 40000;

    double x_init  = -1.92693211;
    double p_init  = 0.0;
    double sigma_x = 0.22;
    double sigma_p = 1.0;

    int outputEvery = 50;
    std::string outputDir = "./output/";
    double x_barrier = 0.0;
    int transmissionEvery = 10;
};


class Params {
public:
    ~Params() = delete;
    static Params* get_instance(){
        if (_instance == nullptr){
            _instance = new Params();
        }
        return _instance;
    }
    double E0, nu;
private:
    Params() = default;
    static Params* _instance;

};
