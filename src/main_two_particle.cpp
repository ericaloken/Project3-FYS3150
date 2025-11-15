#include <iostream>
#include <armadillo>
#include <fstream>
#include <string>
#include <vector>
#include "PenningTrap.hpp"
#include "Particle.hpp"
#include "utils.hpp"

/*
This program simulates two particles inside a Penning trap:
- without interaction using RK4
- with interaction using RK4

All simulations are run for 50 μs with n = 16000 discretization steps (dt = 0.01 μs).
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
    
    // Initial conditions particle 1 and 2
    arma::vec r1 = {20.0, 0.0, 20.0};        // [μm]
    arma::vec r2 = {25.0, 25.0, 0.0};        // [μm]
    arma::vec v1 = {0.0, 25.0, 0.0};         // [μm/μs]
    arma::vec v2 = {0.0, 40.0, 5.0};         // [μm/μs]

    // --------- Two-particle simulation without interaction (RK4) ---------
    {
    Particle p1(q, m, r1, v1);
    Particle p2(q, m, r2, v2);
    PenningTrap trap2(B0, V0, d);   // static trap
    trap2.add_particle(p1);
    trap2.add_particle(p2);
    run_simulation(trap2, n_steps, t_end, "output/two_particle_pos.txt", "output/two_particle_vel.txt", RK4);
    }

    // --------- Two-particle simulation with interaction (RK4) ---------
    {
    Particle p1(q, m, r1, v1);
    Particle p2(q, m, r2, v2);
    PenningTrap trap3(B0, V0, d);   // static trap
    trap3.set_interactions();
    trap3.add_particle(p1);
    trap3.add_particle(p2);
    run_simulation(trap3, n_steps, t_end, "output/two_particle_interaction_pos.txt", "output/two_particle_interaction_vel.txt", RK4);
    }

    return 0;
}