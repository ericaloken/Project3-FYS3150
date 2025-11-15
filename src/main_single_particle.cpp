#include <iostream>
#include <armadillo>
#include <fstream>
#include <string>
#include <vector>
#include "PenningTrap.hpp"
#include "Particle.hpp"
#include "utils.hpp"

/*
This program simulates a single particle inside a Penning trap:
- simulate single particle using RK4 to compare analytical z(t) to numerical z(t)
- simulate single particle using RK4 and FE for different n-values

All simulations are run for 50 μs. The first simulation has n = 16000 discretization steps (dt = 0.01 μs).
In the second simulation we run the simuation with 4 differen n-values using RK4 and FE (in total 8 simulations)
to compare RK4 and FE. 
*/

int main()
{    
    // trap and particle parameters
    double B0 = 9.65e1;                      // magnetic field [u/(μs·e)]
    double V0 = 2.41e6;                      // potential [u·(μm)^2/(μs)^2·e]
    double d = 500.0;                        // dimension [μm]
    double q = 1.0;                          // charge [e]
    double m = 40.078;                       // mass of Ca+ [u]

    // simulation parameters
    double t_end = 50.0;                     // simulation time [μs]
    int n_steps = 16000;                     // discretization steps
    std::string RK4 = "RK4";
    std::string FE = "FE";
    
    // Initial conditions
    arma::vec r = {20.0, 0.0, 20.0};        // [μm]
    arma::vec v = {0.0, 25.0, 0.0};         // [μm/μs]

    // --------- Single particle simulation (RK4)---------
    {
    Particle p(q, m, r, v);
    PenningTrap trap1(B0, V0, d);     // static trap
    trap1.add_particle(p);
    run_simulation(trap1, n_steps, t_end, "output/single_particle_pos_RK4.txt", "", RK4);
    }

     // --------- Single particle simulation (FE)---------
    {
    Particle p(q, m, r, v);
    PenningTrap trap1(B0, V0, d);     // static trap
    trap1.add_particle(p);
    run_simulation(trap1, n_steps, t_end, "output/single_particle_pos_FE.txt", "", FE);
    }


    // --------- Single particle simulation with different n-values (RK4 and FE) ---------
    {
    std::vector<int> nvals = {4000, 8000, 16000, 32000};

    // simulate using RK4 and compute analytical solution
    for (int n_steps : nvals) {
        Particle p(q, m, r, v);
        PenningTrap trap4(B0, V0, d);  // static trap
        trap4.add_particle(p);
        std::string filename_pos = "output/single_particle_RK4_pos_n" + std::to_string(n_steps) + ".txt";
        run_simulation(trap4, n_steps, t_end, filename_pos, "", RK4);
        analytical_solution(n_steps, t_end, q, m, V0, d, B0);
    }

    // simulate using FE and compute analytical solution
    for (int n_steps : nvals) {
        Particle p(q, m, r, v);
        PenningTrap trap4(B0, V0, d);  // static trap
        trap4.add_particle(p);
        std::string filename_pos = "output/single_particle_FE_pos_n" + std::to_string(n_steps) + ".txt";
        run_simulation(trap4, n_steps, t_end, filename_pos, "", FE);
        analytical_solution(n_steps, t_end, q, m, V0, d, B0);
    }
    }
    return 0;
}