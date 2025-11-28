#pragma once
#include <vector>
#include "Particle.hpp"

struct Grid {
    int W, H;
    std::vector<std::vector<Particle*>> cells;

    Grid(int w, int h)
        : W(w), H(h),
          cells(h, std::vector<Particle*>(w, nullptr)) {}
};
