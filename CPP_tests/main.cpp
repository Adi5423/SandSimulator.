#include <glad/glad.h>
#include <GLFW/glfw3.h>
#include <iostream>
#include <cstdlib>
#include <ctime>

#include "Grid.hpp"
#include "Particle.hpp"
#include "Shader.hpp"

const int GRID_W = 15;
const int GRID_H = 20;
const int CELL = 32;

// Global grid
Grid grid(GRID_W, GRID_H);
std::vector<Particle*> particles;

bool systemSettling = false;
int particlesToSpawn = 0;

// -------------------------------------------------------------
// Shaders
// -------------------------------------------------------------
const char* vs_src = R"(
#version 330 core
layout (location = 0) in vec2 aPos;

uniform mat4 uProj;
uniform vec2 uOffset;
uniform vec2 uScale;

void main(){
    vec2 worldPos = aPos * uScale + uOffset;
    gl_Position = uProj * vec4(worldPos, 0.0, 1.0);
}
)";

const char* fs_src = R"(
#version 330 core
out vec4 FragColor;
uniform vec3 uColor;
void main(){
    FragColor = vec4(uColor, 1.0);
}
)";

// -------------------------------------------------------------
// Ortho Matrix
// -------------------------------------------------------------
void makeOrtho(float L, float R, float B, float T, float* m){
    for (int i=0;i<16;i++) m[i]=0;
    m[0] = 2/(R-L);
    m[5] = 2/(T-B);
    m[10] = -1;
    m[12] = -(R+L)/(R-L);
    m[13] = -(T+B)/(T-B);
    m[15] = 1;
}

// -------------------------------------------------------------
// Quad VBO for particles
// -------------------------------------------------------------
unsigned int quadVAO, quadVBO;

void initQuad(){
    float verts[] = {
        0,0, 1,0, 1,1,
        0,0, 1,1, 0,1
    };
    glGenVertexArrays(1, &quadVAO);
    glGenBuffers(1, &quadVBO);

    glBindVertexArray(quadVAO);
    glBindBuffer(GL_ARRAY_BUFFER, quadVBO);
    glBufferData(GL_ARRAY_BUFFER, sizeof(verts), verts, GL_STATIC_DRAW);

    glVertexAttribPointer(0,2,GL_FLOAT,GL_FALSE,2*sizeof(float),(void*)0);
    glEnableVertexAttribArray(0);
}

// -------------------------------------------------------------
// SPAWN
// -------------------------------------------------------------
void spawnParticles() {

    // If particles are falling — do NOT spawn new ones
    if (systemSettling) return;

    // If nothing spawned yet — choose 4–8 particles to spawn next
    if (particlesToSpawn == 0) {
        particlesToSpawn = 4 + rand() % 5;  // 4–8 particles
    }

    // Spawn 1 particle per frame only
    if (particlesToSpawn > 0) {

        int x = rand() % GRID_W;
        int y = 0;

        if (!grid.cells[y][x]) {
            Particle* p = new Particle(x, y);
            grid.cells[y][x] = p;
            particles.push_back(p);
            particlesToSpawn--;
        }

        // Once we spawned everything — mark as falling mode
        if (particlesToSpawn == 0) {
            systemSettling = true;
        }
    }
}


// -------------------------------------------------------------
// PYTHON LOGIC EXACTLY
// -------------------------------------------------------------
void updateParticles(){
    for (int y=GRID_H-1; y>=0; y--){
        for (int x=0; x<GRID_W; x++){
            Particle* p = grid.cells[y][x];
            if (!p) continue;

            if (!p->falling) continue;

            int ny = y + 1;

            if (ny >= GRID_H){
                p->falling = false;
                continue;
            }

            Particle* below = grid.cells[ny][x];

            if (!below){
                grid.cells[y][x] = nullptr;
                p->y++;
                grid.cells[p->y][p->x] = p;
                continue;
            }

            if (!below->falling){
                p->falling = false;
                continue;
            }

            // else falling-but-blocked → wait
        }
    }
}

// -------------------------------------------------------------
// RENDER
// -------------------------------------------------------------
void drawScene(Shader& shader){
    glClear(GL_COLOR_BUFFER_BIT);

    shader.use();

    // Ortho
    float proj[16];
    makeOrtho(0, GRID_W*CELL, GRID_H*CELL, 0, proj);
    glUniformMatrix4fv(glGetUniformLocation(shader.id,"uProj"),1,GL_FALSE,proj);

    glBindVertexArray(quadVAO);

    int locOffset = glGetUniformLocation(shader.id,"uOffset");
    int locScale  = glGetUniformLocation(shader.id,"uScale");
    int locColor  = glGetUniformLocation(shader.id,"uColor");

    // Draw particles (yellow)
    glUniform3f(locColor, 1,1,0);

    for (auto* p : particles){
        float ox = p->x * CELL;
        float oy = p->y * CELL;

        glUniform2f(locOffset, ox, oy);
        glUniform2f(locScale, CELL, CELL);

        glDrawArrays(GL_TRIANGLES, 0, 6);
    }

    // Draw grid (white lines)
    glUniform3f(locColor, 1,1,1);
    glUniform2f(locScale, 1,1);

    // vertical lines
    for (int x=0; x<=GRID_W; x++){
        glUniform2f(locOffset, x*CELL, 0);
        glDrawArrays(GL_LINES, 0, 2);
    }
}

bool allStopped(){
    for (auto* p : particles){
        if (p->falling) return false;
    }
    return true;
}


int main(){
    srand(time(0));

    glfwInit();
    GLFWwindow* win = glfwCreateWindow(GRID_W*CELL, GRID_H*CELL, "Sand Pixel Modern", NULL, NULL);
    glfwMakeContextCurrent(win);
    gladLoadGL();

    Shader shader(vs_src, fs_src);
    initQuad();

    glClearColor(0,0,0,1);

    while (!glfwWindowShouldClose(win)){
        spawnParticles();
        updateParticles();
        // When everything stops — allow next batch of particles
        if (systemSettling && allStopped()) {
            systemSettling = false;
        }

        drawScene(shader);

        glfwSwapBuffers(win);
        glfwPollEvents();
        glfwWaitEventsTimeout(0.05);   // slow down falling (50 ms)

    }

    glfwTerminate();
    return 0;
}
