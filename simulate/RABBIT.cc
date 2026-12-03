#include"RABBIT.h"
#include"Fields.h"
#include"Types.h"
#include"Save_files.h"
#include"hf.h"

#include<string>

cdVec RABBIT::Volkov(double k, double x){
    dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    int A_size = A_int.size();
    dVec A_squared(A_size);
    for (int i = 0; i < A_size; ++i){
        A_squared[i] = A[i]*A[i];
    }
    dVec int_A_squared = antiderivative_trapezoid(A_squared, dt);

    int N = A_int.size();
    double C = 1/std::sqrt(2*pi);
    cdVec volkov_func(N);
    for (int i = 0; i < N; ++i){
        volkov_func[i] = C*std::exp(comp_i*(k*(x - A_int[i]) - dt*(double)N*k*k/2. - A_squared[i]/2.));
    }
    return volkov_func;
}


dVec RABBIT::P_RABBIT(dVec& ks){
    int N = ks.size();
    dVec spectrum(N);
    cdVec wavefunctions_l, wavefunctions_r, d_wavefunctions_l, d_wavefunctions_r;
    try{
        wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
        wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
        d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
        d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");
    }
    catch(...){
        RABBIT_realtime_propagator();
        wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
        wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
        d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
        d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");
    }

    dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    int A_size = A_int.size();
    dVec A_squared(A_size);
    for (int i = 0; i < A_size; ++i){
        A_squared[i] = A[i]*A[i];
    }
    dVec int_A_squared = antiderivative_trapezoid(A_squared, dt);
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

double RABBIT::P_RABBIT_Singular_Value(double k){
    cdVec wavefunctions_l, wavefunctions_r, d_wavefunctions_l, d_wavefunctions_r;
    try{
        wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
        wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
        d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
        d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");
    }
    catch(...){
        RABBIT_realtime_propagator();
        wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
        wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
        d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
        d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");
    }
    // 
    // if (propagate){RABBIT_realtime_propagator();}
    dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    int A_size = A_int.size();
    dVec A_squared(A_size);
    for (int i = 0; i < A_size; ++i){
        A_squared[i] = A[i]*A[i];
    }
    dVec int_A_squared = antiderivative_trapezoid(A_squared, dt);

    int M = wavefunctions_l.size();
    cdVec total_vec_r(M), total_vec_l(M);
    double C = 1/std::sqrt(2*pi);
    std::complex<double> volkov_phase_l = std::exp(-comp_i*k*x_l), volkov_phase_r = std::exp(-comp_i*k*x_r);
    std::complex<double> common;
    double t;
    for (int i = 0; i < M; ++i){
        t = i*dt;
        common = C*std::exp(comp_i*(t*k*k/2. + k*A_int[i] + int_A_squared[i]/2.));// I HAVE taken the complex conjugate directly. Maybe this can be made more efficient such that Volkov does not need to be recalculated for each k.
        total_vec_l[i] = -common*((k/2. + A[i])*wavefunctions_l[i] - comp_i/2.*d_wavefunctions_l[i]); // Add +-k
        total_vec_r[i] = common*((k/2. + A[i])*wavefunctions_r[i] - comp_i/2.*d_wavefunctions_r[i]);
    }
    std::complex<double> b1 = volkov_phase_r*integrate_trapezoid(total_vec_r, dt);
    std::complex<double> b2 = volkov_phase_l*integrate_trapezoid(total_vec_l, dt);
    return std::norm(b1 + b2);
}

double RABBIT::P_RABBIT_Double_Value(double k){ // P_RABBIT_Double_Value(k) = P_RABBIT_singular_Value(k) + P_RABBIT_singular_Value(-k)
    cdVec wavefunctions_l, wavefunctions_r, d_wavefunctions_l, d_wavefunctions_r;
    try{
        wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
        wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
        d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
        d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");
    }
    catch(...){
        RABBIT_realtime_propagator();
        wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
        wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
        d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
        d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");
    }
    // if (propagate){RABBIT_realtime_propagator();}
    dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
    int A_size = A_int.size();
    dVec A_squared(A_size);
    for (int i = 0; i < A_size; ++i){
        A_squared[i] = A[i]*A[i];
    }
    dVec int_A_squared = antiderivative_trapezoid(A_squared, dt);

    int M = wavefunctions_l.size();
    cdVec total_vec_r_1(M), total_vec_l_1(M), total_vec_r_2(M), total_vec_l_2(M);
    double C = 1/std::sqrt(2*pi);
    std::complex<double> volkov_phase_l_1 = std::exp(-comp_i*k*x_l), volkov_phase_r_1 = std::exp(-comp_i*k*x_r), volkov_phase_l_2 = std::exp(comp_i*k*x_l), volkov_phase_r_2 = std::exp(comp_i*k*x_r);
    std::complex<double> common_1, common_2; // Two is for "-k" and one is for "k".
    double t;
    std::complex<double> w_l, w_r, d_w_l, d_w_r;
    double a, a_int, int_a_squared; // These are used such that vector elements are only accessed once per iteration below in the hope to optimize slightly.
    for (int i = 0; i < M; ++i){
        t = i*dt;
        a = A[i]; a_int = A_int[i]; int_a_squared = int_A_squared[i];
        w_l = wavefunctions_l[i]; w_r = wavefunctions_r[i]; d_w_l = d_wavefunctions_l[i]; d_w_r = d_wavefunctions_r[i];
        common_1 = C*std::exp(comp_i*(t*k*k/2. + k*a_int + int_a_squared/2.));// I HAVE taken the complex conjugate directly. Maybe this can be made more efficient such that Volkov does not need to be recalculated for each k.
        common_2 = C*std::exp(comp_i*(t*k*k/2. - k*a_int + int_a_squared/2.));
        total_vec_l_1[i] = -common_1*((k/2. + a)*w_l - comp_i/2.*d_w_l);
        total_vec_r_1[i] = common_1*((k/2. + a)*w_r - comp_i/2.*d_w_r);
        total_vec_l_2[i] = -common_2*((-k/2. + a)*w_l - comp_i/2.*d_w_l);
        total_vec_r_2[i] = common_2*((-k/2. + a)*w_r - comp_i/2.*d_w_r);
    }
    std::complex<double> b1 = volkov_phase_r_1*integrate_trapezoid(total_vec_r_1, dt);
    std::complex<double> b2 = volkov_phase_l_1*integrate_trapezoid(total_vec_l_1, dt);
    std::complex<double> c1 = volkov_phase_r_2*integrate_trapezoid(total_vec_r_2, dt);
    std::complex<double> c2 = volkov_phase_l_2*integrate_trapezoid(total_vec_l_2, dt);
    return std::norm(b1 + b2) + std::norm(c1 + c2);
}

void RABBIT::P_RABBIT_phis(double k, dVec& phis){
    double phi_original = phi;
    Ps.clear();
    std::string name_original = name;
    for (int s = 0; s < (int)phis.size(); ++s){
        name = name_original;
        wavefunctions = wavefunctions_copy;
        phi = phis[s];
        name += "phi" + double_to_string(phi, 4) + "k" +  double_to_string(k, 3);
        // E_field = E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);
        E_field = Fields_RABBIT(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega);
        // do realtime propagation.
        std::cout << "Beginning propagation for phi = " << phi << "\n";
        // cdMat currents = propagator.realtime_propagator(wavefunctions, Es, dt, how_often_save, true, currents_name);
        RABBIT_realtime_propagator();
        std::cout << "Propagation finished \n \n";
        
        double P = P_RABBIT_Double_Value(k);
        Ps.push_back(P);
    }
    std::string Ps_name = "Ps_phis"; // Only the name has to change
    save_vector_to_txt(Ps, Ps_name);
    phi = phi_original;
    name = name_original;
}


void RABBIT::P_RABBIT_amps(double k, dVec& amps){
    double amp_original = amp;
    Ps.clear();
    for (int s = 0; s < (int)amps.size(); ++s){
        wavefunctions = wavefunctions_copy;
        amp = amps[s];
        std::string currents_name = "Change later";
        // E_field = E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);
        E_field = Fields_RABBIT(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega);

        // do realtime propagation.
        std::cout << "Beginning propagation for amp = " << amp << "\n";
        // cdMat currents = propagator.realtime_propagator(wavefunctions, Es, dt, how_often_save, true, currents_name);
        RABBIT_realtime_propagator(); // Only the name has to change
        std::cout << "Propagation finished \n \n";
        
        double P_l = P_RABBIT_Singular_Value(-k);
        double P_r = P_RABBIT_Singular_Value(k);
        Ps.push_back(P_l + P_r);
    }
    std::string Ps_name = "Ps_amps"; // Only the name has to change
    save_vector_to_txt(Ps, Ps_name);
    amp = amp_original;
}


double RABBIT::intensity(double k){ // One should be able to determine what the squeezing and displacement of the IR field is when calling this function of something.
    std::complex<double> zeta{0., 1.}; 
    double r = std::abs(zeta); 
    double theta = std::arg(zeta);
    std::complex alpha_0{0., 0.};
    
    // double su = 1/std::sqrt(1 + tanh_r), sv = 1/std::sqrt(1 - tanh_r); // susv = su*sv = cosh(r), so prefactor*cosh(r) = 1/pi which is more nummerical stable;
    double su = std::sqrt(0.5*(std::exp(-2.0*r) + 1.0)), sv = std::sqrt(0.5*(std::exp(2.0*r) + 1.0));
    std::complex<double> re, im;
    double cos_2 = std::cos(theta/2), sin_2 = std::sin(theta/2);

    int N1 = 1e3; // 1e4
    double L = 10, M = 10;
    auto Q = [&](std::complex<double> beta){
        return std::exp(-std::norm(beta))/pi;
    };
    auto func_I = [&](std::complex<double> z){ // Consider used BSV and not just vacuum.
        wavefunctions = wavefunctions_copy;
        re = std::real(z); im = std::imag(z);
        std::complex<double> beta = alpha_0 + (su*cos_2*re - sv*sin_2*im) + comp_i*(su*sin_2*re + sv*cos_2*im);
        // E_field = E_field(omega_0, beta, phi, m, N_XUV, amp_XUV_times_omega/N_XUV); // The electric field has to be different.
        E_field = Fields_RABBIT(omega_0, std::abs(beta), phi, m, N_XUV, amp_XUV_times_omega); // The electric field has to be different.
        std::cout << "Beginning propagation for beta = " << beta << "\n";
        RABBIT_realtime_propagator(); // Only the name has to change
        std::cout << "Propagation finished \n \n";
        return Q(z)*P_RABBIT_Double_Value(k);};
        
    double I = std::real(integrate_CC(func_I, -M, M, -L, L, N1, N1));
    // E_field = E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);
    E_field = Fields_RABBIT(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega);
    return I;
}


void RABBIT::RABBIT_realtime_propagator(){
    wavefunctions = wavefunctions_copy;
    Es = E_field.compute_E_field(dt, env, env_param1, env_param2, env_param3, env_param4, N_after);
    // save_vector_to_txt(Es, name + "Es XUV");
    cdMat currents = propagator.realtime_propagator(wavefunctions, Es, dt, how_often_save, true, name); // Only the name has to change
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


// #include"Volkov.h"
// #include"Fields.h"
// #include"Types.h"
// #include"Save_files.h"
// #include"hf.h"


// #include<string>

// cdVec RABBIT::Volkov(double k, double x, Fields_RABBIT& E_field, double& dt, double& env_param1, double& env_param2, double& env_param3, double& env_param4, int N_after){
//     dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     int A_size = A_int.size();
//     dVec A_squared(A_size);
//     for (int i = 0; i < A_size; ++i){
//         A_squared[i] = A[i]*A[i];
//     }
//     dVec int_A_squared = antiderivative_trapezoid(A_squared, dt);

//     int N = A_int.size();
//     double C = 1/std::sqrt(2*pi);
//     cdVec volkov_func(N);
//     for (int i = 0; i < N; ++i){
//         volkov_func[i] = C*std::exp(comp_i*(k*(x - A_int[i]) - dt*(double)N*k*k/2. - A_squared[i]/2.));
//     }
//     return volkov_func;
// }


// dVec RABBIT::P_RABBIT(dVec& ks, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after){
//     int N = ks.size();
//     dVec spectrum(N);
    
//     cdVec wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
//     cdVec wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
//     cdVec d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
//     cdVec d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");

//     dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     int A_size = A_int.size();
//     dVec A_squared(A_size);
//     for (int i = 0; i < A_size; ++i){
//         A_squared[i] = A[i]*A[i];
//     }
//     dVec int_A_squared = antiderivative_trapezoid(A_squared, dt);
//     double C = 1/std::sqrt(2*pi);

//     int M = wavefunctions_l.size();
//     cdVec total_vec_r(M), total_vec_l(M);

//     std::complex<double> volkov_phase_l, volkov_phase_r, common;
//     double kx;
//     double t = 0;
//     for (int i = 0; i < N; ++i){
//         kx = ks[i];
//         // Note that the two volkovs only differ by a constant global factor so one can simply calculate the exponential factor once 
//         // and multiply the global phase difference at the end.
//         volkov_phase_l = std::exp(-comp_i*kx*x_l); 
//         volkov_phase_r = std::exp(-comp_i*kx*x_r);
//         for (int j = 0; j < M; ++j){
//                 t = j*dt;
//                 common = C*std::exp(comp_i*(t*kx*kx/2. + kx*A_int[j] + int_A_squared[j]/2.));// I HAVE taken the complex conjugate directly. Maybe this can be made more efficient such that Volkov does not need to be recalculated for each kx.
//                 total_vec_l[j] = -common*((kx/2. + A[j])*wavefunctions_l[j] - comp_i/2.*d_wavefunctions_l[j]);
//                 total_vec_r[j] = common*((kx/2. + A[j])*wavefunctions_r[j] - comp_i/2.*d_wavefunctions_r[j]);
//             }
//         std::complex<double> b1 = volkov_phase_r*integrate_trapezoid(total_vec_r, dt);
//         std::complex<double> b2 = volkov_phase_l*integrate_trapezoid(total_vec_l, dt);
//         spectrum[i] = std::norm(b1 + b2);
//     }
//     return spectrum;
// }

// double RABBIT::P_RABBIT_Singular_Value(double kx, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after){
//     dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     dVec A_int = E_field.int_A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
//     int A_size = A_int.size();
//     dVec A_squared(A_size);
//     for (int i = 0; i < A_size; ++i){
//         A_squared[i] = A[i]*A[i];
//     }
//     dVec int_A_squared = antiderivative_trapezoid(A_squared, dt);
//     cdVec wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
//     cdVec wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
//     cdVec d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
//     cdVec d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");

//     int M = wavefunctions_l.size();
//     cdVec total_vec_r(M), total_vec_l(M);
//     double C = 1/std::sqrt(2*pi);
//     std::complex<double> volkov_phase_l = std::exp(-comp_i*kx*x_l), volkov_phase_r = std::exp(-comp_i*kx*x_r);
//     std::complex<double> common;
//     double t;
//     for (int i = 0; i < M; ++i){
//         t = i*dt;
//         common = C*std::exp(comp_i*(t*kx*kx/2. + kx*A_int[i] + int_A_squared[i]/2.));// I HAVE taken the complex conjugate directly. Maybe this can be made more efficient such that Volkov does not need to be recalculated for each kx.
//         total_vec_l[i] = -common*((kx/2. + A[i])*wavefunctions_l[i] - comp_i/2.*d_wavefunctions_l[i]);
//         total_vec_r[i] = common*((kx/2. + A[i])*wavefunctions_r[i] - comp_i/2.*d_wavefunctions_r[i]);
//     }
//     std::complex<double> b1 = volkov_phase_r*integrate_trapezoid(total_vec_r, dt);
//     std::complex<double> b2 = volkov_phase_l*integrate_trapezoid(total_vec_l, dt);
//     return std::norm(b1 + b2);
// }




// // double P_RABBIT_Singular_Value(double kx, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after){
// //     dVec A = E_field.A_sin_squared(dt, env_param1, env_param2, env_param3, env_param4, N_after);
// //     cdVec volkov_l = Volkov(kx, x_l, E_field, dt, env_param1, env_param2, env_param3, env_param4, N_after);
// //     cdVec volkov_r = Volkov(kx, x_r, E_field, dt, env_param1, env_param2, env_param3, env_param4, N_after);

// //     cdVec wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFl");
// //     cdVec wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFr");
// //     cdVec d_wavefunctions_l = read_complex_vector_from_binary(name + "tSURFFdl");
// //     cdVec d_wavefunctions_r = read_complex_vector_from_binary(name + "tSURFFdr");

// //     int M = wavefunctions_l.size();
// //     cdVec total_vec_r(M), total_vec_l(M);
// //     for (int i = 0; i < M; ++i){
// //         total_vec_l[i] = -std::conj(volkov_r[i])*((kx/2. + A[i])*wavefunctions_l[i] - comp_i/2.*d_wavefunctions_l[i]);
// //         total_vec_r[i] = std::conj(volkov_r[i])*((kx/2. + A[i])*wavefunctions_r[i] - comp_i/2.*d_wavefunctions_r[i]);
// //     }
// //     std::complex<double> b1 = integrate_trapezoid(total_vec_r, dt);
// //     std::complex<double> b2 = integrate_trapezoid(total_vec_l, dt);
// //     return std::norm(b1 + b2);
// // }