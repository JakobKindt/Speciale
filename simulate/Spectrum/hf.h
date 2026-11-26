template <typename T> integrate_trapezoid(std::vector<T> phi, double dx) // NaN indicates first call
{
    double h =(b - a)/(N - 1);
    int N = phi.size();
    T phi[0]/2. + phi[N - 1]/2.;
    for (int i = 1; i < N - 1; ++i){
        sum += phi[i];
    }
    return sum*dx;
};

std::vector<double> integrate_trapezoid_vector(std::vector<double> phi, double dx) // NaN indicates first call
{
    
    double h =(b - a)/(N - 1);
    int N = phi.size();
    std::vector<double> result(N);
    result[0] = 0;
    for (int i = 0; i < N - 1; ++i){
        result[i + 1] = (phi[i]/2. + phi[i + 1]/2.)*dx;
    }
    return sum*dx;
};
