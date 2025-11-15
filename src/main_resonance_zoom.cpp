#include <iostream>
#include <iomanip>
#include <armadillo>
#include <fstream>
#include <string>
#include <vector>
#include <sstream>
#include <thread>
#include <vector>
#include "PenningTrap.hpp"
#include "Particle.hpp"
#include "utils.hpp"

/*
This program simulates multiple particles inside a Penning trap to explore
resonance phenomena for 100 randomly initialized particles both with and without interactions.
Here we explore the frequency range around 	ω_z = 1.39MHz, where we
previously found resonance.
*/

int main()
{
    double frequency_ranges[3][3] = {
        {0.1, 1.286, 1.434},    // f=0.1, 1.286 <= omega_V <= 1.434
        {0.4, 1.146, 1.566},    // f=0.4, 1.146 <= omega_V <= 1.566
        {0.7, 1.028, 1.692},    // f=0.7, 1.028 <= omega_V <= 1.692
    };


    std::vector<std::thread> threads;
    for (int i = 0; i < 3; ++i) {
        double f = frequency_ranges[i][0];
        double omega_V_min = frequency_ranges[i][1];
        double omega_V_max = frequency_ranges[i][2];
        double domega = 0.002;       // [µs^-1]
        
        
        std::stringstream ss;
        ss << "output/zoomed_particle_vs_omega_f" << f;
        std::string filename = ss.str();
        
        std::thread without_int(run_frequency_analysis_simulation, f, false, omega_V_min, omega_V_max, domega, filename+".txt");
        std::thread with_int(run_frequency_analysis_simulation, f, true, omega_V_min, omega_V_max, domega, filename+"_interactions.txt");

        threads.push_back(std::move(without_int));
        threads.push_back(std::move(with_int));
    }


    for (auto& th : threads) {
        if (th.joinable()) {
            th.join();
        }
    }

    return 0;
}