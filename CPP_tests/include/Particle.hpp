#pragma once
struct Particle {
    int x, y;
    bool falling;
    Particle(int px, int py): x(px), y(py), falling(true) {}
};
