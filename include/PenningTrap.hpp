#ifndef PenningTrap_hpp
#define PenningTrap_hpp
#include <iostream>
#include <armadillo>
#include <vector>
#include "Particle.hpp"

// Defines the Penning trap class representing a PenningTrap
// Stores list of particles and trap parameters
// Computes fields, forces and evolves the system in time
// E-field can be static or time dependent depending on value of f_
// t=0.0 is default value for static field

class PenningTrap
{
    private:
        double d_;                          // characteristic dimension
        double B0_;                         // magnetic field strength
        double V0_;                         // applied potential
        double f_;                          // amplitude of time-dependent potential
        double omega_V_;                    // frequency of time-dependent potential
        bool interactions_= false;          // interactions are default off
        bool timedependent_ = false;        // timedependency is default off
        double t_ = 0.0;                    // current time
        
    public:
        // list holding all particles inside trap
        std::vector<Particle> particles;

        // constructors
        PenningTrap(double B0_in, double V0_in, double d_in);                                   // static trap
        PenningTrap(double B0_in, double V0_in, double d_in, double f_in, double omega_V_in);   // timedependent trap

        // particle management
        void add_particle(const Particle& p_in);
        void add_random_particle(int N);                              // add N random particles
        void remove_escaped_particles();                              // remove particles outside trap


        // External fields
        arma::vec external_E_field(const arma::vec& r) const;         // Electric field at point r=(x,y,z) (stativ/time dependent)
        arma::vec external_B_field(const arma::vec& r) const;         // External magnetic field at point r=(x,y,z)
        
        // Forces
        std::vector<arma::vec> external_force() const;                             // External force on particle_i
        std::vector<arma::vec> interaction_force() const;             // Interaction forces between all particles
        std::vector<arma::vec> total_force() const;                   // Total forces on all particles at a time step
        
        // Time evolution
        void evolve_RK4(double dt);                                   // Runge-Kutta 4th order
        void evolve_forward_Euler(double dt);                         // Forward Euler
   
        // getters
        double get_d() const;
        double get_B0() const;
        double get_V0() const;
        double get_f() const;
        double get_omega_V() const;
        double get_time() const;
        int num_particles() const;
        arma::vec get_position(int i) const;
        arma::vec get_velocity(int i) const;

        // setters
        void set_d(double d);
        void set_B0(double B0);
        void set_V0(double V0);
        void set_f(double f);
        void set_omega_V(double omega_V);
        void set_timedependence(bool timedependent=true);
        void set_interactions(bool interactions=true);

        // helper functions
        bool inside_trap(const arma::vec& r) const;             // check if |r| < d
        int count_trapped_particles() const;                    // counts particles with |r| < d
    };

#endif