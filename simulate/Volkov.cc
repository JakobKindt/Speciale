#include"Volkov.h"
#include"Fields.h"
#include"Types.h"
#include"Save_files.h"
#include"hf.h"


#include<string>

cdVec Volkov(double k, double x, Fields_RABBIT& E_field, double& dt, double& env_param1, double& env_param2, double& env_param3, double& env_param4, int N_after){
    dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    int A_size = A_int.size();
    dVec A_squared(A_size);
    for (int i = 0; i < A_size; ++i){
        A_squared[i] = A[i]*A[i];
    }
    dVec int_A_squared = integrate_trapezoid_vector(A_squared, dt);

    int N = A_int.size();
    double C = 1/std::sqrt(2*pi);
    cdVec volkov_func(N);
    for (int i = 0; i < N; ++i){
        volkov_func[i] = C*std::exp(comp_i*(k*(x - A_int[i]) - dt*(double)N*k*k/2. - A_squared[i]/2.));
    }
    return volkov_func;
}


dVec P_RABBIT(dVec& ks, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after){
    int N = ks.size();
    dVec spectrum(N);
    
    cdVec wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
    cdVec wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
    cdVec d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
    cdVec d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");

    dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    int A_size = A_int.size();
    dVec A_squared(A_size);
    for (int i = 0; i < A_size; ++i){
        A_squared[i] = A[i]*A[i];
    }
    dVec int_A_squared = integrate_trapezoid_vector(A_squared, dt);
    double C = 1/std::sqrt(2*pi);

    int M = wavefunctions_l.size();
    cdVec total_vec_r(M), total_vec_l(M);

    std::complex<double> volkov_phase_l, volkov_phase_r, common;
    double kx;
    double t = 0;
    for (int i = 0; i < N; ++i){
        kx = ks[i];
        // Note that the two volkovs only differ by a constant global factor so one can simply calculate the exponential factor once 
        // and multiply the global phase difference at the end.
        volkov_phase_l = std::exp(-comp_i*kx*x_l); 
        volkov_phase_r = std::exp(-comp_i*kx*x_r);
        for (int j = 0; j < M; ++j){
                t = j*dt;
                common = C*std::exp(comp_i*(t*kx*kx/2. + kx*A_int[j] + int_A_squared[j]/2.));// I HAVE taken the complex conjugate directly. Maybe this can be made more efficient such that Volkov does not need to be recalculated for each kx.
                total_vec_l[j] = -common*((kx/2. + A[j])*wavefunctions_l[j] - comp_i/2.*d_wavefunctions_l[j]);
                total_vec_r[j] = common*((kx/2. + A[j])*wavefunctions_r[j] - comp_i/2.*d_wavefunctions_r[j]);
            }
        std::complex<double> b1 = volkov_phase_r*integrate_trapezoid(total_vec_r, dt);
        std::complex<double> b2 = volkov_phase_l*integrate_trapezoid(total_vec_l, dt);
        spectrum[i] = std::norm(b1 + b2);
    }
    return spectrum;
}

double P_RABBIT_Singular_Value(double kx, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after){
    dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    int A_size = A_int.size();
    dVec A_squared(A_size);
    for (int i = 0; i < A_size; ++i){
        A_squared[i] = A[i]*A[i];
    }
    dVec int_A_squared = integrate_trapezoid_vector(A_squared, dt);
    cdVec wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
    cdVec wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
    cdVec d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
    cdVec d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");

    int M = wavefunctions_l.size();
    cdVec total_vec_r(M), total_vec_l(M);
    double C = 1/std::sqrt(2*pi);
    std::complex<double> volkov_phase_l = std::exp(-comp_i*kx*x_l), volkov_phase_r = std::exp(-comp_i*kx*x_r);
    std::complex<double> common;
    double t;
    for (int i = 0; i < M; ++i){
        t = i*dt;
        common = C*std::exp(comp_i*(t*kx*kx/2. + kx*A_int[i] + int_A_squared[i]/2.));// I HAVE taken the complex conjugate directly. Maybe this can be made more efficient such that Volkov does not need to be recalculated for each kx.
        total_vec_l[i] = -common*((kx/2. + A[i])*wavefunctions_l[i] - comp_i/2.*d_wavefunctions_l[i]);
        total_vec_r[i] = common*((kx/2. + A[i])*wavefunctions_r[i] - comp_i/2.*d_wavefunctions_r[i]);
    }
    std::complex<double> b1 = volkov_phase_r*integrate_trapezoid(total_vec_r, dt);
    std::complex<double> b2 = volkov_phase_l*integrate_trapezoid(total_vec_l, dt);
    return std::norm(b1 + b2);
}




// double P_RABBIT_Singular_Value(double kx, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after){
//     dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     cdVec volkov_l = Volkov(kx, x_l, E_field, dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     cdVec volkov_r = Volkov(kx, x_r, E_field, dt, env_param1, env_param2, env_param3, env_param4, N_after);

//     cdVec wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
//     cdVec wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
//     cdVec d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
//     cdVec d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");

//     int M = wavefunctions_l.size();
//     cdVec total_vec_r(M), total_vec_l(M);
//     for (int i = 0; i < M; ++i){
//         total_vec_l[i] = -std::conj(volkov_r[i])*((kx/2. + A[i])*wavefunctions_l[i] - comp_i/2.*d_wavefunctions_l[i]);
//         total_vec_r[i] = std::conj(volkov_r[i])*((kx/2. + A[i])*wavefunctions_r[i] - comp_i/2.*d_wavefunctions_r[i]);
//     }
//     std::complex<double> b1 = integrate_trapezoid(total_vec_r, dt);
//     std::complex<double> b2 = integrate_trapezoid(total_vec_l, dt);
//     return std::norm(b1 + b2);
// }