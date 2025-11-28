#pragma once
#include <vector>
#include <cmath>
#include "Math.hpp"

struct Grid {
    int Nx, Ny;          // resolution
    float dx;            // cell size

    // Cell-centered sand height
    std::vector<float> h_s;

    // Face-centered velocities:
    // u_s: (Nx+1) * Ny  (stored on vertical faces)
    // v_s: Nx * (Ny+1)
    std::vector<float> u_s;
    std::vector<float> v_s;
    
    // Deformation gradient per cell (2x2 matrix)
    std::vector<Mat2> F_s;

    Grid(int Nx_, int Ny_, float dx_)
        : Nx(Nx_), Ny(Ny_), dx(dx_)
    {
        h_s.resize(Nx * Ny, 0.0f);
        u_s.resize((Nx+1) * Ny, 0.0f);
        v_s.resize(Nx * (Ny+1), 0.0f);

        // Initialize deformation gradient to identity in every cell
        F_s.resize(Nx * Ny, Mat2::identity());
    }

    inline int idx(int i, int j) const {
        return j * Nx + i;
    }

    inline int idx_u(int i, int j) const {
        return j * (Nx+1) + i;
    }

    inline int idx_v(int i, int j) const {
        return j * Nx + i;
    }
};
