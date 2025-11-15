#include "utils.hpp"
#include <fstream>
#include <iostream>
#include <cmath>
#include <armadillo>
#include <iomanip>

// function that runs simulatioon with desired method for N particles and writes to file
void run_simulation(PenningTrap& trap, int n_steps, double t_end, 
                    const std::string& filename_pos, const std::string& filename_vel,
                    const std::string& method)
{
    // number of particles in trap
    int N = trap.num_particles();

    // time steps
    double dt = t_end / n_steps;
    arma::vec t(n_steps, arma::fill::zeros);

    // matrices for positions, velocities (each particle gets 3 rows for x,y,z, col=timestep)
    arma::mat R(3 * N, n_steps, arma::fill::zeros);
    arma::mat V(3 * N, n_steps, arma::fill::zeros);

    for (int i = 0; i < n_steps; ++i) {
        for (int j = 0; j < N; ++j) {
            // save current state of particle j
            arma::vec r = trap.get_position(j);
            arma::vec v = trap.get_velocity(j);
            R.rows(3*j, 3*j+2).col(i) = r;
            V.rows(3*j, 3*j+2).col(i) = v;
        } 

        // evolve system one timestep
        if (method == "RK4") {
            trap.evolve_RK4(dt);
        } 
        else if (method == "FE") {
            trap.evolve_forward_Euler(dt);
        } 
        else {
            std::cerr << "Error: Unknown method, choose 'RK4' or 'FE'\n" << std::endl;
        }
        trap.remove_escaped_particles();

        t(i) = i*dt;
    }

    // write positions to file if filename is not empty
    if (filename_pos != "") {
        std::ofstream ofile1(filename_pos);
        ofile1 << std::scientific << std::setprecision(12);
        ofile1 << "t [μs]";
        for (int j = 0; j < N; ++j) {
            // header (t x1 y1 z1 x2 y2 z2 ...)
            ofile1 << " x" << j+1 << " y" << j+1 << " z" << j+1;
        }
        ofile1 << "[μm]\n";

        for (int i = 0; i < n_steps; ++i) {
            ofile1 << t(i);
            for (int j = 0; j < N; ++j) {
                ofile1 << " " << R(3*j, i) << " " << R(3*j+1,i) << " " << R(3*j+2,i);
            }
            ofile1 << "\n";
        }
        ofile1.close();
    }

    // write velocities to file if filename is not empty
    if (filename_vel != "") {
        std::ofstream ofile2(filename_vel);
        ofile2 << std::scientific << std::setprecision(12);
        ofile2 << "t [μs]";
        for (int j = 0; j < N; ++j) {
            // header (t vx1 vy1 vz1 vx2 vy2 vz2 ...)
            ofile2 << " vx" << j+1 << " vy" << j+1 << " vz" << j+1;
        }
        ofile2 << " [μm/μs]\n";

        for (int i = 0; i < n_steps; ++i) {
            ofile2 << t(i);
            for (int j = 0; j < N; ++j) {
                ofile2 << " " << V(3*j, i) << " " << V(3*j+1,i) << " " << V(3*j+2,i);
            }
            ofile2 << "\n";
        }
        ofile2.close();
        }

    // std::cout << "--------------------------------------------------------------------\n";
    // std::cout << "Simulation (" << method << ") with " << N << " particles completed.\n";
    if (filename_pos != "") std::cout << "  -> Positions saved to " << filename_pos << "\n";
    if (filename_vel != "") std::cout << "  -> Velocities saved to " << filename_vel << "\n";
}

void run_frequency_analysis_simulation(double f, bool interactions, double omega_V_min, double omega_V_max, double domega, const std::string& filename) {
    std::vector<double> omega_V_results;
    std::vector<int> particles_inside;

    // trap and particle parameters
    double B0 = 9.65e1;                      // magnetic field [u/(μs·e)]
    double V0 = 2.41e6;                      // potential [u·(μm)^2/(μs)^2·e]
    double d = 500.0;    

    // simulation parameters
    double t_end = 500.0;                    // [μs]
    int n_steps = 40000;                     // discretization steps
    double dt = t_end / n_steps;

    for (double omega_V = omega_V_min; omega_V <= omega_V_max; omega_V += domega) {
        // make trap with time dependence and interactions on/off
        PenningTrap trap(B0, V0, d, f, omega_V);
        trap.set_timedependence(true);
        trap.set_interactions(interactions);

        // fill with 100 random particles
        arma::arma_rng::set_seed(67);
        trap.add_random_particle(100);

        for (int step = 0; step < n_steps; ++step) {
            // evolve one timestep
            trap.evolve_RK4(dt);

            // remove escaped particles
            trap.remove_escaped_particles();

            // break early if all have escaped
            if (trap.num_particles() == 0) break;
        }

        omega_V_results.push_back(omega_V);
        particles_inside.push_back(trap.count_trapped_particles());

        // printing progress
        std::cout   << "Interactions " << (interactions ? "on" : "off" ) << " - Amplitude f = " << f << ", ω_V = " << omega_V 
                    << " , particles remaining: " << trap.count_trapped_particles() << std::endl;
    }

    // filename for results
    // std::stringstream ss;
    // ss << "zoomed_particle_vs_omega_f" << f << (interactions ? "_interactions" : "") << ".txt";
    // std::string filename = ss.str();
    write_to_file(omega_V_results, particles_inside, filename);
    std::cout << "\nSimulation for " << f <<" with" << (interactions ? "" : "out") << " interactions complete. \n" << std::endl;
}


// compute analytical solution (x,y,z) for a single particle
void analytical_solution(int n_steps, double t_end,
                         double q, double m, double V0, double d, double B0)
{
    // frequencies
    double omega_z = std::sqrt(2*q*V0 / (m*d*d));
    double omega_0 = q * B0 / m;
    double omega_plus = 0.5 * (omega_0 + std::sqrt(omega_0*omega_0 - 2*omega_z*omega_z ));
    double omega_minus = 0.5 * (omega_0 - std::sqrt(omega_0*omega_0 - 2*omega_z*omega_z ));

    // initial coditions r1 = (x0,0,z0), v1=(0,v0,0)
    arma::vec r1 = {20.0, 0.0, 20.0};
    arma::vec v1 = {0.0, 25.0, 0.0};
    double x0 = r1(0);
    double z0 = r1(2);
    double v0 = v1(1);

    // constants for f(t)
    double A_plus =  (v0 + omega_minus * x0) / (omega_minus - omega_plus);
    double A_minus = -(v0 + omega_plus * x0) / (omega_minus - omega_plus);

    
    // vectors for holding solution
    arma::vec tvals = arma::linspace(0.0, t_end, n_steps+1);
    arma::vec x(n_steps+1);
    arma::vec y(n_steps+1);
    arma::vec z(n_steps+1);


    // Compute analytical trajectory
    for (int i = 0; i < n_steps+1; ++i)
    {
        double t = tvals(i);

        // Motion in x–y plane
        x(i) =   A_plus * std::cos(omega_plus * t) + A_minus * std::cos(omega_minus * t);
        y(i) = - A_plus * std::sin(omega_plus * t) - A_minus * std::sin(omega_minus * t);

        // Motion in z direction
        z(i) = z0 * std::cos(omega_z * t);
    }

    // (Optional) Print or write to file
    std::string filename = "output/analytical_solution_single_n" + std::to_string(n_steps) + ".txt";
    std::ofstream ofile(filename);
    ofile << std::scientific << std::setprecision(12);
    ofile << "t [μs]   x   y   z [μm]\n";
    for (int i = 0; i < n_steps+1; ++i)
        ofile << tvals(i) << " " << x(i) << " " << y(i) << " " << z(i) << "\n";
    ofile.close();
}


// Writes one std::vectors<double> and one std::vector<int> into a file in a scientific format
void write_to_file(std::vector<double>& doubleVec, std::vector<int>& intVec, const std::string& filename)
{
    // Creating and readying output file
    std::string file = filename;
    std::ofstream outfile;
    outfile.open(file);
    
    // Choosing the format of the output file
    int width = 15; 
    int digits = 5;
    
    // To ensure they print the same number of elements, it will always run for the lowest n-value of the two
    if (doubleVec.size() <= intVec.size()){
        for (std::vector<int>::size_type i = 0; i < doubleVec.size(); i++) {      
            outfile << std::setw(width) << std::setprecision(digits) << std::scientific << doubleVec[i]
            << std::setw(width) << std::setprecision(digits) << std::scientific << intVec[i]
            << "\n";
        } 
    // The scenario where the if-test fails
    } else {
        for (std::vector<int>::size_type i = 0; i < intVec.size(); i++) {      
            outfile << std::setw(width) << std::setprecision(digits) << std::scientific << doubleVec[i]
            << std::setw(width) << std::setprecision(digits) << std::scientific << intVec[i]
            << "\n";
        }
    }

    // Closing output file
    outfile.close();
}