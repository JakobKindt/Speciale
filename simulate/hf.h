#pragma once
#ifndef CN1D_V3_HF_H
#define CN1D_V3_HF_H


template <typename T> inline T integrate_trapezoid(std::vector<T>& phi, double dx) // NaN indicates first call
{
    // double h =(b - a)/(N - 1);
    int N = phi.size();
    T sum = phi[0]/2. + phi[N - 1]/2.;
    for (int i = 1; i < N - 1; ++i){
        sum += phi[i];
    }
    return sum*dx;
};

inline std::vector<double> integrate_trapezoid_vector(std::vector<double>& phi, double dx) // NaN indicates first call
{
    int N = phi.size();
    std::vector<double> result(N);
    result[0] = 0;
    for (int i = 0; i < N - 1; ++i){
        result[i + 1] = result[i] + (phi[i]/2. + phi[i + 1]/2.)*dx;
    }
    return result;
};

inline bool approx(double a, double b, double acc = 1e-9, double eps = 1e-9) {
        double diff = std::abs(a - b);
        if (diff <= acc) return true;  // absolute tolerance
        double max_ab = std::max(std::abs(a), std::abs(b));
        return diff <= eps * max_ab;   // relative tolerance
}

inline bool approx(const dVec& v, const dVec& w, double acc = 1e-6, double eps = 1e-6){
    long unsigned int n = v.size();
    if (n != w.size()) {throw std::runtime_error("Dimensions mismatches");}
    for (long unsigned int i = 0; i < n;++i){if(!approx(v[i], w[i], acc, eps)) return false;}
    return true;
}

inline dVec arange(const double xmin, const double xmax, const double dx){
    int size = int((xmax - xmin)/dx) + 1;
    if (approx((float) size, (xmax - xmin)/dx)){size += 1;}
    dVec v(size);
    for (int i = 0; i < size; ++i){
        v[i] = xmin + i * dx;
    }
    return v;
}

inline dVec linspace(const double xmin, const double xmax, const int size){
    double dx = (xmax - xmin)/size;
    dVec v(size);
    for (int i = 0; i < size; ++i){
        v[i] = xmin + i * dx;
    }
    return v;
}
#endif //CN1D_V3_HF_H