cmake_minimum_required(VERSION 3.20)
project(PaperSandWater VERSION 0.1 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Build type default
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Sources
file(GLOB_RECURSE SRC_FILES ${CMAKE_SOURCE_DIR}/src/*.cpp)

add_executable(PaperSandWater ${SRC_FILES})

target_include_directories(PaperSandWater PRIVATE ${CMAKE_SOURCE_DIR}/include)
