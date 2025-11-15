#pragma once
#include <armadillo>
#include <string>
#include "PenningTrap.hpp"
#include "Particle.hpp"

// Run simulation for desired time and number of particles using
// method "method" and write to file "filename"
void run_simulation(PenningTrap& trap, int n_steps, double t_end, 
                    const std::string& filename_pos, 
                    const std::string& filename_vel,
                    const std::string& method);

                    
// Run frequency analysis simulation for given amplitude f, with optional interactions, for frequency range
// omega_V_min to omega_V_max with step domega. Results are written to file.
void run_frequency_analysis_simulation(double f, bool interactions, double omega_V_min, double omega_V_max, double domega, const std::string& filename);

// computes analytical (x,y,z) for a single particle and writes to file
void analytical_solution(int n_steps, double t_end, double q, double m, double V0, double d, double B0);


// Writes one std::vectors<double> and one std::vector<int> into a file in a scientific format
void write_to_file(std::vector<double>& doubleVec, std::vector<int>& intVec, const std::string& filename);
