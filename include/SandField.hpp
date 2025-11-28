#pragma once
#include "Grid.hpp"

struct SandField {

    Grid* grid;
    float g = 9.8f;
    float dt = 0.01f;

    void applyFriction();
    float mu = 0.5f;    // friction coefficient
    float rho_s = 1500.0f; // sand density (arbitrary for now)

    SandField(Grid* gptr, float dt_) : grid(gptr), dt(dt_) {}

    // Step 1 — update sand height by conservative upwinding (Eq.7)
    void integrateHeight();

    // Step 2 — update sand velocity by gravity gradient term
    void integrateVelocity();

    // Step 3 — main timestep
    void step();

    // Step 4 — advection of velocity
    void advectVelocity();

};
