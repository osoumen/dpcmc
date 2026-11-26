cmake_minimum_required(VERSION 3.18...3.31)

project(dpcmc C CXX)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(DPCMC_BUILD_GUI "Build the GUI version (dpcmc-gui). Dependencies are downloaded at configure time." ON)

if (MSVC)
add_definitions(-D_USE_MATH_DEFINES)
add_definitions(-D_CRT_SECURE_NO_WARNINGS)
add_definitions("/wd4309")
endif ()
add_definitions(-D__LITTLE_ENDIAN__)
set(CMAKE_SUPPRESS_REGENERATION true)
set(CMAKE_CONFIGURATION_TYPES "Debug;Release")

# CLI版とGUI版で共有する変換処理
add_library(dpcmc_core STATIC
    dpcm_core.cpp
    fft/fft4g.c
    stk/FileRead.cpp
    stk/FileWrite.cpp
    stk/Stk.cpp
)
target_include_directories(dpcmc_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} stk)

add_executable(dpcmc main.cpp)
target_link_libraries(dpcmc PRIVATE dpcmc_core)

if (DPCMC_BUILD_GUI)
    add_subdirectory(gui)
endif ()
