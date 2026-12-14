cmake_minimum_required(VERSION 3.12)
project(StructuredMoyalSolver)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(WITH_EIGEN "Enable Eigen support for analytical spectrum" ON)

# Find required packages
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
find_package(PkgConfig REQUIRED)
find_package(OpenMP REQUIRED COMPONENTS CXX)
find_package(FFTW3 REQUIRED COMPONENTS double threads)
# pkg_check_modules(FFTW REQUIRED fftw3)

if(WITH_EIGEN)
    find_package(Eigen3 3.3 QUIET NO_MODULE)
    if(NOT TARGET Eigen3::Eigen)
        message(WARNING "WITH_EIGEN is ON, but Eigen3 was not found. Building without WITH_EIGEN.")
        set(WITH_EIGEN OFF)
    endif()
endif()

# Include directories
include_directories(include)
include_directories(${FFTW_INCLUDE_DIRS})

# Source files
set(SOURCES
    src/phase_space.cpp
    src/wigner_df.cpp
    src/propagators.cpp
    src/moyal_solver.cpp
    src/analysis.cpp
)

# Headers
set(HEADERS
    include/moyal_setup.hpp
    include/phase_space.hpp
    include/wigner_df.hpp
    include/propagators.hpp
    include/moyal_solver.hpp
    include/potentials.hpp
    include/analysis.hpp
)

# Create library
add_library(moyal_solver ${SOURCES} ${HEADERS})
target_link_libraries(moyal_solver ${FFTW3_LIBRARIES} OpenMP::OpenMP_CXX)
target_compile_options(moyal_solver PRIVATE ${FFTW_CFLAGS_OTHER})

if(WITH_EIGEN)
    target_link_libraries(moyal_solver Eigen3::Eigen)
    target_compile_definitions(moyal_solver PRIVATE WITH_EIGEN)
endif()

# Example executable
add_executable(main examples/main.cpp)
target_link_libraries(main moyal_solver)
add_executable(analyze examples/analyze_main.cpp src/analysis.cpp)
target_include_directories(analyze PRIVATE include)
target_link_libraries(analyze moyal_solver OpenMP::OpenMP_CXX)
target_compile_options(analyze PRIVATE -Wall -Wextra -O3)
if(WITH_EIGEN)
    target_link_libraries(analyze Eigen3::Eigen)
    target_compile_definitions(analyze PRIVATE WITH_EIGEN)
endif()
# Installation
install(TARGETS moyal_solver main
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)

install(DIRECTORY include/
        DESTINATION include/moyal_solver
        FILES_MATCHING PATTERN "*.hpp")

# Optional: Add testing
enable_testing()

# Compiler flags
target_compile_options(moyal_solver PRIVATE -Wall -Wextra -O3 -ffast-math)

# Print configuration info
message(STATUS "FFTW3 found: ${FFTW_FOUND}")
message(STATUS "FFTW3 libraries: ${FFTW3_LIBRARIES}")
message(STATUS "FFTW3 include dirs: ${FFTW3_INCLUDE_DIRS}")
message(STATUS "WITH_EIGEN: ${WITH_EIGEN}")
