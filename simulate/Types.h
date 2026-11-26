//
// Created by ralle on 18-09-2025.
//
#pragma once
#ifndef CN1D_V3_TYPES_H
#define CN1D_V3_TYPES_H

#include <cmath>
#include <complex>
#include <vector>

// define custom names for complex numbers and vectors
// These are just stolen from Mads, so we have a little congruency
using Cdouble = std::complex<double>;
using dMat = std::vector<std::vector<double>>;
using dVec = std::vector<double>;
using cdVec = std::vector<Cdouble>;
using cdMat = std::vector<cdVec>;

// Define pi, cause i can't be bothered to find it in a package
inline double pi = 3.14159265358979323846;
inline std::complex<double> comp_i(0., 1.);


#endif //CN1D_V3_TYPES_H