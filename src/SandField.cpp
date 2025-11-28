#include "SandField.hpp"
#include <algorithm>
#include <cmath>

// ------------------------
// 1. Height integration
// ------------------------
void SandField::integrateHeight() {
    Grid& G = *grid;

    std::vector<float> new_h = G.h_s;

    for (int j = 0; j < G.Ny; j++) {
        for (int i = 0; i < G.Nx; i++) {

            float h = G.h_s[G.idx(i,j)];

            // Advection flux from left/right
            float fluxL = 0.0f;
            float fluxR = 0.0f;

            float uL = G.u_s[G.idx_u(i, j)];
            float uR = G.u_s[G.idx_u(i+1, j)];

            float hL = (i > 0)      ? G.h_s[G.idx(i-1, j)] : h;
            float hR = (i < G.Nx-1) ? G.h_s[G.idx(i+1, j)] : h;

            fluxL = (uL > 0 ? uL * hL : uL * h);
            fluxR = (uR > 0 ? uR * h  : uR * hR);

            // Advection flux from bottom/top
            float fluxB = 0.0f;
            float fluxT = 0.0f;

            float vB = G.v_s[G.idx_v(i, j)];
            float vT = G.v_s[G.idx_v(i, j+1)];

            float hB = (j > 0)      ? G.h_s[G.idx(i, j-1)] : h;
            float hT = (j < G.Ny-1) ? G.h_s[G.idx(i, j+1)] : h;

            fluxB = (vB > 0 ? vB * hB : vB * h);
            fluxT = (vT > 0 ? vT * h  : vT * hT);

            float dh = -(dt / G.dx) * ((fluxR - fluxL) + (fluxT - fluxB));

            new_h[G.idx(i,j)] += dh;
            if (new_h[G.idx(i,j)] < 0.0f)
                new_h[G.idx(i,j)] = 0.0f;
        }
    }

    G.h_s = new_h;
}

void SandField::advectVelocity()
{
    Grid& G = *grid;

    std::vector<float> new_u = G.u_s;
    std::vector<float> new_v = G.v_s;

    // Advect u_s (face-centered)
    for (int j = 0; j < G.Ny; j++) {
        for (int i = 0; i < G.Nx+1; i++) {

            // Face center world pos
            float x = i * G.dx;
            float y = (j + 0.5f) * G.dx;

            // Backtrace
            float vx = 0.0f;
            float vy = 0.0f;

            // Approximate velocity at face center
            vx = G.u_s[G.idx_u(i,j)];
            vy = 0.5f * (G.v_s[G.idx_v(std::max(i-1,0), j)] +
                         G.v_s[G.idx_v(std::min(i,G.Nx-1), j)]);

            float px = x - vx * dt;
            float py = y - vy * dt;

            // Clamp
            px = std::max(0.0f, std::min(px, (float)G.Nx * G.dx));
            py = std::max(0.0f, std::min(py, (float)G.Ny * G.dx));

            // Convert to grid coords
            int ii = std::min((int)(px / G.dx), G.Nx);
            int jj = std::min((int)(py / G.dx), G.Ny-1);

            new_u[G.idx_u(i,j)] = G.u_s[G.idx_u(ii,jj)];
        }
    }

    // Advect v_s (symmetrically)
    for (int j = 0; j < G.Ny+1; j++) {
        for (int i = 0; i < G.Nx; i++) {

            float x = (i + 0.5f) * G.dx;
            float y = j * G.dx;

            float vx = 0.0f;
            float vy = 0.0f;

            vx = 0.5f * (G.u_s[G.idx_u(i, std::max(j-1,0))] +
                         G.u_s[G.idx_u(i, std::min(j,G.Ny-1))]);

            vy = G.v_s[G.idx_v(i,j)];

            float px = x - vx * dt;
            float py = y - vy * dt;

            px = std::max(0.0f, std::min(px, (float)G.Nx * G.dx));
            py = std::max(0.0f, std::min(py, (float)G.Ny * G.dx));

            int ii = std::min((int)(px / G.dx), G.Nx-1);
            int jj = std::min((int)(py / G.dx), G.Ny);

            new_v[G.idx_v(i,j)] = G.v_s[G.idx_v(ii,jj)];
        }
    }

    G.u_s = new_u;
    G.v_s = new_v;
}


// ------------------------
// 2. Velocity integration (only gravity term for now)
// ------------------------
void SandField::integrateVelocity() {
    Grid& G = *grid;

    for (int j = 0; j < G.Ny; j++) {
        for (int i = 0; i < G.Nx+1; i++) {
            G.u_s[G.idx_u(i,j)] += 0.0f; // no gravity in x direction
        }
    }

    for (int j = 0; j < G.Ny+1; j++) {
        for (int i = 0; i < G.Nx; i++) {
            G.v_s[G.idx_v(i,j)] += -g * dt; // downward velocity
        }
    }
}

void SandField::applyFriction()
{
    Grid& G = *grid;

    for (int j = 0; j < G.Ny; j++) {
        for (int i = 0; i < G.Nx+1; i++) {

            float hs = 0.0f;

            if (i > 0 && i < G.Nx)
                hs = 0.5f * (G.h_s[G.idx(i-1,j)] + G.h_s[G.idx(i,j)]);
            else
                hs = (i==0 ? G.h_s[G.idx(0,j)] : G.h_s[G.idx(G.Nx-1,j)]);

            float normalForce = rho_s * hs * g;
            float frictionAcc = mu * normalForce / (rho_s * hs + 1e-6f);

            float& u = G.u_s[G.idx_u(i,j)];
            float sign = (u > 0 ? 1.0f : -1.0f);
            float friction = -sign * frictionAcc * dt;

            if (std::abs(friction) > std::abs(u))
                u = 0.0f;
            else
                u += friction;
        }
    }
}



// ------------------------
// 3. Master step
// ------------------------
void SandField::step() {
    advectVelocity();
    integrateHeight();
    integrateVelocity();
    applyFriction();
}
