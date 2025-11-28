#include <iostream>
#include <thread>
#include <chrono>
#include <cmath>
#include "Grid.hpp"
#include "SandField.hpp"

void printHeightASCII(Grid& G)
{
    int Nx = G.Nx;
    int Ny = G.Ny;

    for (int j = Ny - 1; j >= 0; j -= 4)
    {
        for (int i = 0; i < Nx; i += 4)
        {
            float h = G.h_s[G.idx(i,j)];

            if (h > 1.0f) std::cout << "#";
            else if (h > 0.5f) std::cout << "+";
            else if (h > 0.1f) std::cout << ".";
            else std::cout << " ";
        }
        std::cout << "\n";
    }
    std::cout << "=============================\n";
}

int main() 
{
    std::cout << "Sand Simulation Starting...\n";

    Grid grid(100, 100, 1.0f);
    SandField sand(&grid, 0.01f);

    // Create a cone-shaped sand pile in the center
    int cx = 50;   // center x
    int cy = 50;   // center y
    float radius = 25.0f;

    for (int j = 0; j < grid.Ny; j++) {
        for (int i = 0; i < grid.Nx; i++) {

            float dx = i - cx;
            float dy = j - cy;
            float dist = std::sqrt(dx*dx + dy*dy);

            if (dist < radius) {
                // Height decreases linearly from center outward
                float h = 1.5f * (1.0f - dist / radius);
                if (h < 0.0f) h = 0.0f;

                grid.h_s[grid.idx(i,j)] = h;
            }
        }
    }


    // REAL-TIME LOOP (runs forever)
    int frame = 0;
    while (frame < 450)
    {
        sand.step();

        if (frame % 10 == 0)
        {
            std::cout << "Frame: " << frame << "\n";
            printHeightASCII(grid);
        }

        // Slow down so we can see updates
        std::this_thread::sleep_for(std::chrono::milliseconds(50));

        frame++;
    }

    std::cout << "Simulation finished.\n";
    return 0;
}
