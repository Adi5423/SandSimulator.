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

            // -----------------------------
            // Horizontal flux (left / right)
            // -----------------------------
            float fluxL = 0.0f;
            float fluxR = 0.0f;

            float uL = G.u_s[G.idx_u(i, j)];
            float uR = G.u_s[G.idx_u(i+1, j)];

            float hL = (i > 0)      ? G.h_s[G.idx(i-1, j)] : h;
            float hR = (i < G.Nx-1) ? G.h_s[G.idx(i+1, j)] : h;

            fluxL = (uL > 0 ? uL * hL : uL * h);
            fluxR = (uR > 0 ? uR * h  : uR * hR);

            // -----------------------------
            // Vertical flux (bottom / top)
            // -----------------------------
            float fluxB = 0.0f;
            float fluxT = 0.0f;

            float vB = 0.0f;
            float vT = 0.0f;

            float hB = 0.0f;
            float hT = 0.0f;

            // TOP face: always inside domain
            vT = G.v_s[G.idx_v(i, j+1)];
            hT = (j < G.Ny-1) ? G.h_s[G.idx(i, j+1)] : h;
            fluxT = (vT > 0 ? vT * h  : vT * hT);

            // BOTTOM face: need to enforce a "solid" ground
            if (j == 0) {
                // NO FLUX through bottom boundary
                vB = 0.0f;
                fluxB = 0.0f;
            } else {
                vB = G.v_s[G.idx_v(i, j)];
                hB = G.h_s[G.idx(i, j-1)];
                fluxB = (vB > 0 ? vB * hB : vB * h);
            }

            // -----------------------------
            // Conservative height update
            // -----------------------------
            float dh = -(dt / G.dx) * ((fluxR - fluxL) + (fluxT - fluxB));

            new_h[G.idx(i,j)] += dh;
            if (new_h[G.idx(i,j)] < 0.0f)
                new_h[G.idx(i,j)] = 0.0f;
        }
    }

    // Just to be extra safe: clamp ground row non-negative
    for (int i = 0; i < G.Nx; i++) {
        if (new_h[G.idx(i,0)] < 0.0f)
            new_h[G.idx(i,0)] = 0.0f;
    }

    G.h_s = new_h;
}

// ------------------------
// Velocity advection
// ------------------------
void SandField::advectVelocity()
{
    Grid& G = *grid;

    std::vector<float> new_u = G.u_s;
    std::vector<float> new_v = G.v_s;

    // Advect u_s (face-centered, vertical faces)
    for (int j = 0; j < G.Ny; j++) {
        for (int i = 0; i < G.Nx+1; i++) {

            // Face center world pos
            float x = i * G.dx;
            float y = (j + 0.5f) * G.dx;

            // Approximate velocity at face center
            float vx = G.u_s[G.idx_u(i,j)];
            float vy = 0.5f * (
                G.v_s[G.idx_v(std::max(i-1,0), j)] +
                G.v_s[G.idx_v(std::min(i,G.Nx-1), j)]
            );

            // Backtrace
            float px = x - vx * dt;
            float py = y - vy * dt;

            // Clamp to domain
            px = std::max(0.0f, std::min(px, (float)G.Nx * G.dx));
            py = std::max(0.0f, std::min(py, (float)G.Ny * G.dx));

            // Convert to grid coords
            int ii = std::min((int)(px / G.dx), G.Nx);
            int jj = std::min((int)(py / G.dx), G.Ny-1);

            new_u[G.idx_u(i,j)] = G.u_s[G.idx_u(ii,jj)];
        }
    }

    // Advect v_s (face-centered, horizontal faces)
    for (int j = 0; j < G.Ny+1; j++) {
        for (int i = 0; i < G.Nx; i++) {

            float x = (i + 0.5f) * G.dx;
            float y = j * G.dx;

            float vx = 0.5f * (
                G.u_s[G.idx_u(i, std::max(j-1,0))] +
                G.u_s[G.idx_u(i, std::min(j,G.Ny-1))]
            );
            float vy = G.v_s[G.idx_v(i,j)];

            float px = x - vx * dt;
            float py = y - vy * dt;

            px = std::max(0.0f, std::min(px, (float)G.Nx * G.dx));
            py = std::max(0.0f, std::min(py, (float)G.Ny * G.dx));

            int ii = std::min((int)(px / G.dx), G.Nx-1);
            int jj = std::min((int)(py / G.dx), G.Ny);

            new_v[G.idx_v(i,j)] = G.v_s[G.idx_v(ii,jj)];
        }
    }

    // Enforce ground: no downward vertical velocity at bottom faces
    for (int i = 0; i < G.Nx; ++i) {
        int id_bottom = G.idx_v(i, 0); // face between outside and first row
        if (new_v[id_bottom] < 0.0f) {
            new_v[id_bottom] = 0.0f;
        }
    }

    G.u_s = new_u;
    G.v_s = new_v;
}

// ------------------------
// Deformation gradient evolution
// ------------------------
void SandField::integrateDeformationGradient()
{
    Grid& G = *grid;

    std::vector<Mat2> newF = G.F_s;

    for (int j = 1; j < G.Ny - 1; ++j) {
        for (int i = 1; i < G.Nx - 1; ++i) {

            int idx_c = G.idx(i, j);

            // Approximate velocity gradient at cell center

            // du/dx
            float uL = G.u_s[G.idx_u(i,   j)];
            float uR = G.u_s[G.idx_u(i+1, j)];
            float du_dx = (uR - uL) / G.dx;

            // dv/dy
            float vB = G.v_s[G.idx_v(i,   j)];
            float vT = G.v_s[G.idx_v(i,   j+1)];
            float dv_dy = (vT - vB) / G.dx;

            // du/dy
            float uB = G.u_s[G.idx_u(i,   j-1)];
            float uT = G.u_s[G.idx_u(i,   j+1)];
            float du_dy = (uT - uB) / (2.0f * G.dx);

            // dv/dx
            float vL = G.v_s[G.idx_v(i-1, j)];
            float vR2= G.v_s[G.idx_v(i+1, j)];
            float dv_dx = (vR2 - vL) / (2.0f * G.dx);

            Mat2 gradV(du_dx, du_dy,
                       dv_dx, dv_dy);

            Mat2 F = G.F_s[idx_c];

            Mat2 gradV_F(
                gradV.m00 * F.m00 + gradV.m01 * F.m10,
                gradV.m00 * F.m01 + gradV.m01 * F.m11,
                gradV.m10 * F.m00 + gradV.m11 * F.m10,
                gradV.m10 * F.m01 + gradV.m11 * F.m11
            );

            newF[idx_c] = F + gradV_F * dt;
        }
    }

    G.F_s = newF;
}

// ------------------------
// Internal elastic acceleration
// ------------------------
void SandField::computeInternalAcceleration(std::vector<float>& ax,
                                            std::vector<float>& ay)
{
    Grid& G = *grid;

    ax.assign(G.Nx * G.Ny, 0.0f);
    ay.assign(G.Nx * G.Ny, 0.0f);

    for (int j = 1; j < G.Ny - 1; ++j) {
        for (int i = 1; i < G.Nx - 1; ++i) {

            int id = G.idx(i, j);
            float hs = G.h_s[id];
            if (hs <= 0.0f) continue;

            Mat2 F = G.F_s[id];

            // Strain E = 0.5 (F + F^T) - I
            float exx = F.m00 - 1.0f;
            float eyy = F.m11 - 1.0f;
            float exy = 0.5f * (F.m01 + F.m10);

            float traceE = exx + eyy;

            // Stress σ = 2μ E + λ tr(E) I
            float sxx = 2.0f * mu_elastic * exx + lambda_s * traceE;
            float syy = 2.0f * mu_elastic * eyy + lambda_s * traceE;
            float sxy = 2.0f * mu_elastic * exy;
            float syx = sxy;

            auto hs_sigma_xx = [&](int ii, int jj) {
                int id2 = G.idx(ii, jj);
                float hs2 = G.h_s[id2];
                return hs2 * sxx;
            };
            auto hs_sigma_xy = [&](int ii, int jj) {
                int id2 = G.idx(ii, jj);
                float hs2 = G.h_s[id2];
                return hs2 * sxy;
            };
            auto hs_sigma_yx = [&](int ii, int jj) {
                int id2 = G.idx(ii, jj);
                float hs2 = G.h_s[id2];
                return hs2 * syx;
            };
            auto hs_sigma_yy = [&](int ii, int jj) {
                int id2 = G.idx(ii, jj);
                float hs2 = G.h_s[id2];
                return hs2 * syy;
            };

            float d_hs_sxx_dx = (hs_sigma_xx(i+1,j) - hs_sigma_xx(i-1,j)) / (2.0f * G.dx);
            float d_hs_sxy_dy = (hs_sigma_xy(i,j+1) - hs_sigma_xy(i,j-1)) / (2.0f * G.dx);

            float d_hs_syx_dx = (hs_sigma_yx(i+1,j) - hs_sigma_yx(i-1,j)) / (2.0f * G.dx);
            float d_hs_syy_dy = (hs_sigma_yy(i,j+1) - hs_sigma_yy(i,j-1)) / (2.0f * G.dx);

            float fx = d_hs_sxx_dx + d_hs_sxy_dy;
            float fy = d_hs_syx_dx + d_hs_syy_dy;

            ax[id] = fx / (rho_s * hs);
            ay[id] = fy / (rho_s * hs);
        }
    }
}

// ------------------------
// 2. Velocity integration
// ------------------------
void SandField::integrateVelocity() {
    Grid& G = *grid;

    // 1) Compute internal acceleration at cell centers
    std::vector<float> ax, ay;
    computeInternalAcceleration(ax, ay);

    // 2) Update u_s (x-velocity on vertical faces)
    for (int j = 0; j < G.Ny; j++) {
        for (int i = 0; i < G.Nx+1; i++) {

            float ax_face = 0.0f;
            if (i == 0) {
                ax_face = ax[G.idx(0, j)];
            } else if (i == G.Nx) {
                ax_face = ax[G.idx(G.Nx-1, j)];
            } else {
                ax_face = 0.5f * (ax[G.idx(i-1,j)] + ax[G.idx(i,j)]);
            }

            G.u_s[G.idx_u(i,j)] += ax_face * dt;
        }
    }

    // 3) Update v_s (y-velocity on horizontal faces)
    for (int j = 0; j < G.Ny+1; j++) {
        for (int i = 0; i < G.Nx; i++) {

            float ay_face = 0.0f;
            if (j == 0) {
                ay_face = ay[G.idx(i, 0)];
            } else if (j == G.Ny) {
                ay_face = ay[G.idx(i, G.Ny-1)];
            } else {
                ay_face = 0.5f * (ay[G.idx(i,j-1)] + ay[G.idx(i,j)]);
            }

            // Add gravity + internal acceleration
            G.v_s[G.idx_v(i,j)] += (-g + ay_face) * dt;

            // Enforce ground: no downward vertical velocity
            if (j == 0 && G.v_s[G.idx_v(i,j)] < 0.0f) {
                G.v_s[G.idx_v(i,j)] = 0.0f;
            }
        }
    }
}

// ------------------------
// Friction on ground
// ------------------------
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
            float frictionAcc = mu_friction * normalForce / (rho_s * hs + 1e-6f);

            float& u = G.u_s[G.idx_u(i,j)];
            if (u == 0.0f) continue;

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
    advectVelocity();              // move velocities with flow
    integrateHeight();             // conservative height update
    integrateVelocity();           // gravity + internal elastic forces
    integrateDeformationGradient();// update F from ∇v
    applyFriction();               // ground friction in x
}
