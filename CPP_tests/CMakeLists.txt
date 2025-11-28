cmake_minimum_required(VERSION 3.20)
project(SandPixelTest LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)

add_subdirectory(vendor/glfw)
add_library(glad STATIC vendor/glad/src/glad.c)
target_include_directories(glad PUBLIC vendor/glad/include)

add_executable(SandPixelTest
    main.cpp
)

target_include_directories(SandPixelTest PUBLIC include)

target_link_libraries(SandPixelTest
    glfw
    glad
    opengl32
)
