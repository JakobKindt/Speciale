#include"hf.h"
#include<iomanip>

// Function for converting doubles to strings, used for naming files
std::string double_to_string(double &d,int number_of_decimals) {
    std::ostringstream oss;
    oss <<std::setprecision(number_of_decimals)<<std::fixed<<d;
    std::string str = oss.str();
    return str;
}

std::complex<double> integrate_trapezoid(std::function<std::complex<double>(double)> f, double a, double b, int N) // NaN indicates first call
{
    double h =(b - a)/(N - 1);
    std::vector<double> xs = linspace(a, b, N);
    std::complex<double> f1, f2, sum = f(xs[0])/2. + f(xs[N - 1])/2.;
    for (int i = 1; i < N - 1; ++i){
        sum += f(xs[i]);
    }
    return sum*h;
};

std::complex<double> integrate_C(const std::function<std::complex<double>(double)>& f, double a, double b, int N){
    if (std::isinf(a) && a < 0 && std::isinf(b) && b > 0){ // eq. 62
        auto F = [=](double t){
            if (t == 0){return std::complex<double>{};}
            double value = (1. - t)/t;
            return (f(value) + f(-value))/t/t;
        };
        return integrate_C(F, 0., 1., N);
    }
    if (std::isinf(a) && a < 0){ // eq. 66
        auto F = [=](double t){
            if (t == 0){return std::complex<double>{};}
            double value = (1. - t)/t;
            return f(b - value)/t/t;
        };
        return integrate_C(F, 0., 1., N);
    }
    if (std::isinf(b) && b > 0){ // eq. 64
        auto F = [=](double t){
            if (t == 0){return std::complex<double>{};}
            double value = (1. - t)/t;
            return f(a + value)/t/t;
        };
        return integrate_C(F, 0., 1., N);
    }
    auto F = [=](double theta){
        double value = (a + b)/2. + (b - a)/2.*std::cos(theta);
        return f(value)*std::sin(theta)*(b - a)/2.;
    };
    return integrate_trapezoid(F, 0., pi, N);
};

std::complex<double> integrate_CC(const std::function<std::complex<double>(std::complex<double>)>& f, double a1, double b1, double a2, double b2, int N, int M){
    auto inner = [&] (double x){
        auto F = [&] (double y){return f(std::complex<double>{x, y});};
        return integrate_C(F, a2, b2, M);
    };
    return integrate_C(inner, a1, b1, N);
}

std::vector<double> antiderivative_trapezoid(std::vector<double>& phi, double dx) // NaN indicates first call
{
    int N = phi.size();
    std::vector<double> result(N);
    result[0] = 0;
    for (int i = 0; i < N - 1; ++i){
        result[i + 1] = result[i] + (phi[i]/2. + phi[i + 1]/2.)*dx;
    }
    return result;
};

bool approx(double a, double b, double acc, double eps) {
        double diff = std::abs(a - b);
        if (diff <= acc) return true;  // absolute tolerance
        double max_ab = std::max(std::abs(a), std::abs(b));
        return diff <= eps * max_ab;   // relative tolerance
}

bool approx(const dVec& v, const dVec& w, double acc, double eps){
    long unsigned int n = v.size();
    if (n != w.size()) {throw std::runtime_error("Dimensions mismatches");}
    for (long unsigned int i = 0; i < n;++i){if(!approx(v[i], w[i], acc, eps)) return false;}
    return true;
}

dVec arange(const double xmin, const double xmax, const double dx){
    int size = int((xmax - xmin)/dx) + 1;
    if (approx((float) size, (xmax - xmin)/dx)){size += 1;}
    dVec v(size);
    for (int i = 0; i < size; ++i){
        v[i] = xmin + i * dx;
    }
    return v;
}

dVec linspace(const double xmin, const double xmax, const int size){
    double dx = (xmax - xmin)/size;
    dVec v(size);
    for (int i = 0; i < size; ++i){
        v[i] = xmin + i * dx;
    }
    return v;
}