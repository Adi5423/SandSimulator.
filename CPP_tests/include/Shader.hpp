#pragma once
#include <glad/glad.h>

struct Shader {
    unsigned int id;

    Shader(const char* vs, const char* fs) {
        unsigned int v = glCreateShader(GL_VERTEX_SHADER);
        glShaderSource(v, 1, &vs, NULL);
        glCompileShader(v);

        unsigned int f = glCreateShader(GL_FRAGMENT_SHADER);
        glShaderSource(f, 1, &fs, NULL);
        glCompileShader(f);

        id = glCreateProgram();
        glAttachShader(id, v);
        glAttachShader(id, f);
        glLinkProgram(id);

        glDeleteShader(v);
        glDeleteShader(f);
    }

    void use() { glUseProgram(id); }
};
