#include <armadillo> 
#include <iostream>
#include "Particle.hpp"


Particle::Particle(double q_in, double m_in, arma::vec r_in, arma::vec v_in) {
    q_ = q_in;
    m_ = m_in;
    r_ = r_in;
    v_  = v_in;
}


// getters

double Particle::get_mass() const {
    return m_;
}

double Particle::get_charge() const {
    return q_;
}
