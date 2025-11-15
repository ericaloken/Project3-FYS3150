#pragma once
#include <iostream>
#include <armadillo>

// Defines the Particle class representing a charged particle in a Penning trap.
// Stores charge, mass, position and velocity.

class PenningTrap;

class Particle
{
    private:
        double q_;       // charge
        double m_;       // mass
        arma::vec r_;    // position
        arma::vec v_;    // velocity
    
    public:
        friend class PenningTrap;
        
        // constructor
        Particle(double q_in, double m_in, arma::vec r_in, arma::vec v_in);

        // getters
        double get_mass() const;
        double get_charge() const;
    };


