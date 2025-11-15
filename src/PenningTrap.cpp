#include "PenningTrap.hpp"
#include <iostream>
#include <armadillo>
#include <vector>
#include <cmath>


// ------------------ Constructors  ------------------

// static trap
PenningTrap::PenningTrap(double B0_in, double V0_in, double d_in)
{
    B0_ = B0_in;
    V0_ = V0_in;
    d_ = d_in;
    f_  = 0.0;
    omega_V_ = 0.0;
}

// time dependent trap
PenningTrap::PenningTrap(double B0_in, double V0_in, double d_in, double f_in, double omega_V_in) 
{
    B0_ = B0_in;
    V0_ = V0_in;
    d_ = d_in;
    f_ = f_in;
    omega_V_ = omega_V_in;
}



// ------------------ Particle management  ------------------

void PenningTrap::add_particle(const Particle& p_in)
{
    particles.push_back(p_in);
}


// random initial conditions
void PenningTrap::add_random_particle(int N)
{
    double q = 1.0;
    double m = 40.078;
    for (int i = 0; i < N; ++i) {
        arma::vec r = arma::vec(3).randn() * 0.1 * d_;  // random position
        arma::vec v = arma::vec(3).randn() * 0.1 * d_;  // random velocity
        Particle p(q, m, r, v);
        particles.push_back(p);
    }
}


// Remove particles that are outside the trap
void PenningTrap::remove_escaped_particles()
{
    for (int i=0; i < particles.size(); i++) {
        if (!inside_trap(particles[i].r_)) {
            particles.erase(particles.begin() + i); // erase particle
            i--;    // adjust index after erasing
        }
    }
}



// ------------------ External fields  ------------------

// Static external electric field E(r)
arma::vec PenningTrap::external_E_field(const arma::vec& r) const 
{   
    // set field to 0 outside trap
    if (!inside_trap(r)) { return arma::zeros(3); }

    double V0;
    if (!timedependent_) {
        V0 = V0_;
    } else {
        V0 = V0_ * (1.0 + f_ * std::cos(omega_V_ * t_));
    }

    double V0_d_d = V0 / (d_*d_);
    double Ex =  V0_d_d * r(0);
    double Ey =  V0_d_d * r(1);
    double Ez = -(2 * V0_d_d) * r(2);
    
    return {Ex, Ey, Ez};
}


// External magnetic field
arma::vec PenningTrap::external_B_field(const arma::vec& r) const 
{
    // set field to 0 outside trap
    if (!inside_trap(r)) { return arma::zeros(3); }

    return arma::vec({0.0, 0.0, B0_});
}



//  ------------------ Forces  ------------------

// Force on all particles from external fields
std::vector<arma::vec> PenningTrap::external_force() const 
{
    const int N = num_particles();
    std::vector<arma::vec> F_ext(N, arma::vec(3, arma::fill::zeros));

    // loop over all particles
    for (int i = 0; i < N; ++i) {
        double q_i = particles[i].q_;
        arma::vec r_i = particles[i].r_;
        arma::vec v_i = particles[i].v_;
        arma::vec E = external_E_field(r_i);
        arma::vec B = external_B_field(r_i);
        F_ext[i] = q_i * (E + arma::cross(v_i, B));
    }

    return F_ext;
}



// Interaction forces for all particles
std::vector<arma::vec> PenningTrap::interaction_force() const 
{
    const double k = 1.38935333e5;
    const int N = num_particles();

    // Initialize list for forces
    std::vector<arma::vec> F(N, arma::vec(3, arma::fill::zeros));

     // Iterating over all particles, takes same form as an triangular matrix, to avoid computing twice
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            arma::vec r = particles[i].r_ - particles[j].r_;
            double R2 = arma::dot(r, r);    // |r_i - r_j|^2 

            // Avoid division by zero
            if (R2 == 0.0) continue;

            double qi = particles[i].q_;
            double qj = particles[j].q_;
            
           double R3 = (R2 * std::sqrt(R2));

           // Coulomb force
           arma::vec F_ij = k * qi * qj * r / R3;
            F[i] += F_ij;       // Newton's 3rd law
            F[j] -= F_ij;
        }
    }
    return F;
}


// Total force on all particles at a time step
std::vector<arma::vec> PenningTrap::total_force() const
{
    // vector holding forces on all particles
    int N = num_particles();

    // External forces
    std::vector<arma::vec> F_tot{external_force()};

    // Add Coulomb forces if interacting
    arma::uword count{0};
    if (interactions_) {
        for (arma::vec& i : interaction_force()) {
            F_tot[count] += i;
            count++;
        }
    }
    return F_tot;
}



//  ------------------ Time Evolution ------------------

// Evolve system one time step (dt) using RK4
void PenningTrap::evolve_RK4(double dt)
{
    int N = num_particles();

    // copy of initial state of each particle
    std::vector<arma::vec> r0(N), v0(N);

    for (int i = 0; i < N; ++i) {
        r0[i] = particles[i].r_;
        v0[i] = particles[i].v_;
    }

    // store k-values
    std::vector<arma::vec> k1r(N), k2r(N), k3r(N), k4r(N);
    std::vector<arma::vec> k1v(N), k2v(N), k3v(N), k4v(N);

    // ------------ k1 ------------
    std::vector<arma::vec> F1 = total_force();
    for (int i = 0; i < N; ++i) {
        k1r[i] = dt * v0[i];
        k1v[i] = dt * F1[i] / particles[i].m_;
    }

    // ------------ k2 ------------
    // half-step update using k1
    for (int i = 0; i < N; ++i) {
        particles[i].r_ = r0[i] + 0.5 * k1r[i];
        particles[i].v_ = v0[i] + 0.5 * k1v[i];
    }

    std::vector<arma::vec> F2 = total_force();
    for (int i = 0; i < N; ++i) {
        k2r[i] = dt * particles[i].v_;
        k2v[i] = dt * F2[i] / particles[i].m_;
    }
    

    // ------------ k3 ------------
    // half-step update using k2
    for (int i = 0; i < N; ++i) {
        particles[i].r_ = r0[i] + 0.5 * k2r[i];
        particles[i].v_ = v0[i] + 0.5 * k2v[i];
    }

    std::vector<arma::vec> F3 = total_force();
    for (int i = 0; i < N; ++i) {
        k3r[i] = dt * particles[i].v_;
        k3v[i] = dt * F3[i] / particles[i].m_;
    }
    

    // ------------ k4 ------------
    // full-step update using k3
    for (int i = 0; i < N; ++i) {
        particles[i].r_ = r0[i] + k3r[i];
        particles[i].v_ = v0[i] + k3v[i];
    }

    std::vector<arma::vec> F4 = total_force();
    for (int i = 0; i < N; ++i) {
        k4r[i] = dt * particles[i].v_;
        k4v[i] = dt * F4[i] / particles[i].m_;
    }

    // final RK4 update using original position and velocity
    for (int i = 0; i < N; ++i) {
        particles[i].r_ = r0[i] + (1.0/6.0) * (k1r[i] + 2*k2r[i] + 2*k3r[i] + k4r[i]);
        particles[i].v_ = v0[i] + (1.0/6.0) * (k1v[i] + 2*k2v[i] + 2*k3v[i] + k4v[i]);
    }

    // update trap-time
    t_ += dt;
}



// Evovle system one time step (dt) using Forward Euler
void PenningTrap::evolve_forward_Euler(double dt)
{
    // total forces at current state
    std::vector<arma::vec> F = total_force();

    for (int i = 0; i < num_particles(); ++i) {
        Particle& p = particles[i];

        // acceleration
        arma::vec a = F[i] / p.m_;

        // update velocity and position
        p.r_ += p.v_ * dt;
        p.v_ += a * dt;
    }

    // update trap-time
    t_ += dt;
}





//  ------------------ Getters ------------------

double PenningTrap::get_d() const
{
    return d_;
}


double PenningTrap::get_B0() const
{
    return B0_;
}

double PenningTrap::get_V0() const
{
    return V0_;
}

double PenningTrap::get_f() const
{
    return f_;
}

double PenningTrap::get_omega_V() const
{
    return omega_V_;
}

double PenningTrap::get_time() const
{
    return t_;
}


int PenningTrap::num_particles() const
{
    return static_cast<int>(particles.size()); 
}


arma::vec PenningTrap::get_position(int i) const
{
    return particles[i].r_;
}

arma::vec PenningTrap::get_velocity(int i) const
{
    return particles[i].v_;
}




//  ------------------ Setters ------------------

void PenningTrap::set_d(double d) 
{
    this->d_ = d;
}


void PenningTrap::set_B0(double B0) 
{
    this->B0_ = B0;
}


void PenningTrap::set_V0(double V0) 
{
    this->V0_ = V0;
}

void PenningTrap::set_f(double f) 
{
    this->f_ = f;
}

void PenningTrap::set_omega_V(double omega_V) 
{
    this->omega_V_ = omega_V;
}

void PenningTrap::set_timedependence(bool timedependent)
{
    this->timedependent_ = timedependent;
}

void PenningTrap::set_interactions(bool interactions)
{
    this->interactions_ = interactions;
}





//  ------------------ Helper functions ------------------


// check if particle is inside trap (boolean)
bool PenningTrap::inside_trap(const arma::vec& r) const
{
    return arma::dot(r, r) < d_ * d_; // compare squared norms to avoid doing expensive sqrt
}



// count number of particles inside trap
int PenningTrap::count_trapped_particles() const
{
    int count = 0;
    for (const Particle& p : particles) {
        if (inside_trap(p.r_)) count++;
    }
    return count;
}




