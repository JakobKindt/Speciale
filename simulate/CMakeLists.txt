cmake_minimum_required(VERSION 3.28.3)
project(atom1D)

set(CMAKE_CXX_STANDARD 20)


add_executable(atom1D main.cpp
        Types.h
        Potential.h
        Diagonalizer.h
        Propagator.h
        Propagator_realtime_propagator.cpp
        Propagator_helper_functions.cpp
        Propagator_imaginarytime_propagator.cpp
        Save_files.h
        Save_files.cpp)

# Find BLAS and LAPACK
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
find_package(OpenMP REQUIRED)

# If LAPACKE is provided separately, try to find it
find_library(LAPACKE_LIB lapacke)

# Link everything
if(LAPACKE_LIB)
    target_link_libraries(atom1D PRIVATE ${LAPACKE_LIB} ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} OpenMP::OpenMP_CXX)
else()
    target_link_libraries(atom1D PRIVATE lapacke ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} OpenMP::OpenMP_CXX)
endif()

message(STATUS "LAPACKE_LIB = ${LAPACKE_LIB}")


