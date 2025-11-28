#pragma once
#include <vector>
#include "Grid.hpp"

struct SandField {

    Grid* grid;
    float g = 9.8f;
    float dt = 0.01f;

    // ----------------------------
    // Material parameters
    // ----------------------------
    float mu_friction = 0.5f;      // ground friction coefficient
    float rho_s = 1500.0f;         // sand density

    // Elastic material parameters
    float E_s = 2000.0f;           // Young modulus (stiffness)
    float nu_s = 0.3f;             // Poisson ratio

    // Lame parameters (computed once)
    float lambda_s = 0.0f;
    float mu_elastic = 0.0f;

    // ----------------------------
    // Constructor
    // ----------------------------
    SandField(Grid* gptr, float dt_) : grid(gptr), dt(dt_) 
    {
        // Compute Lamé parameters
        mu_elastic = E_s / (2.0f * (1.0f + nu_s));
        lambda_s = (E_s * nu_s) / ((1.0f + nu_s) * (1.0f - 2.0f * nu_s));
    }

    // ----------------------------
    // Simulation steps
    // ----------------------------

    // Step 1 — height (mass) integration
    void integrateHeight();

    // Step 2 — velocity = gravity + internal elastic forces
    void integrateVelocity();

    // Step 3 — deformation gradient evolution
    void integrateDeformationGradient();

    // Step 4 — main timestep
    void step();

    // Step 5 — advect velocity field
    void advectVelocity();

    // Internal elastic acceleration
    void computeInternalAcceleration(std::vector<float>& ax,
                                     std::vector<float>& ay);

    // Friction force
    void applyFriction();
};
