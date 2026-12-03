#pragma once
#ifndef CN1D_V3_HF_H
#define CN1D_V3_HF_H
#include<functional>
#include<limits>
#include<complex>
#include<string>
#include"Types.h"

template <typename T> inline T integrate_trapezoid(std::vector<T>& phi, double dx) // Is templated such that it can integrate both complex and doubles
{
    // double h =(b - a)/(N - 1);
    int N = phi.size();
    T sum = phi[0]/2. + phi[N - 1]/2.;
    for (int i = 1; i < N - 1; ++i){
        sum += phi[i];
    }
    return sum*dx;
};

std::string double_to_string(double &d, int number_of_decimals);

std::complex<double> integrate_C(const std::function<std::complex<double>(double)>& f, double a, double b, int N);
std::complex<double> integrate_CC(const std::function<std::complex<double>(std::complex<double>)>& f, double a1, double b1, double a2, double b2, int N, int M);

std::vector<double> antiderivative_trapezoid(std::vector<double>& phi, double dx);
std::complex<double> integrate_trapezoid(std::function<std::complex<double>(double)> f, double a, double b, int N = 5e4); // NaN indicates first call

bool approx(double a, double b, double acc = 1e-9, double eps = 1e-9);
bool approx(const dVec& v, const dVec& w, double acc = 1e-6, double eps = 1e-6);
dVec arange(const double xmin, const double xmax, const double dx);
dVec linspace(const double xmin, const double xmax, const int size);
#endif //CN1D_V3_HF_H