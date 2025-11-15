#include <iostream>
#include <armadillo>
#include <fstream>
#include <string>
#include <vector>
#include <sstream>
#include <thread>
#include "PenningTrap.hpp"
#include "Particle.hpp"
#include "utils.hpp"

/*
This program simulates multiple particles inside a Penning trap to explore
resonance phenomena for 100 randomly initialized particles.
The trap now has a time dependent electric field.
All simulations are run for 500 μs and n=40 000 discretization steps.
*/

int main()
{   
    bool interactions = false;
    double omega_V_min = 0.2;   // [µs^-1]
    double omega_V_max = 2.6;   // [µs^-1]
    double domega = 0.02;       // [µs^-1]

    // simply three threads for each amplitude f
    std::thread f01(run_frequency_analysis_simulation, 0.1, interactions, omega_V_min, omega_V_max, domega, "output/particle_vs_omega_f0.1.txt");
    std::thread f04(run_frequency_analysis_simulation, 0.4, interactions, omega_V_min, omega_V_max, domega, "output/particle_vs_omega_f0.4.txt");
    std::thread f07(run_frequency_analysis_simulation, 0.7, interactions, omega_V_min, omega_V_max, domega, "output/particle_vs_omega_f0.7.txt");

    if (f01.joinable()) {
        f01.join();
    }
    if (f04.joinable()) {
        f04.join();
    }
    if (f07.joinable()) {        
        f07.join();
    }

    return 0;
}