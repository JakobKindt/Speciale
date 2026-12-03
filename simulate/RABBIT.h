#pragma once
#ifndef CN1D_V3_VOLKOV_H
#define CN1D_V3_VOLKOV_H

#include"Fields.h"
#include"Types.h"
#include"Propagator.h"
#include"hf.h"

class RABBIT{
public:
    double x_l, x_r, dt, env_param1, env_param2, env_param3, env_param4, omega_0, m, amp, amp_XUV_times_omega, phi;
    Propagator propagator;
    Fields_RABBIT E_field;
    std::string name;
    int N_after, N_XUV;
    dVec Ps, Es;
    cdVec wavefunctions;
    const cdVec wavefunctions_copy;
    double conversion_factor_for_intensity = 3.51e16;
    int how_often_save = 10000000;
    std::string env = "sin";
    
    RABBIT(const double dt_, const Propagator& propagator_, const double& env_param1_, const double& env_param2_, const double& env_param3_, const double& env_param4_, const cdVec& wavefunctions_copy_, const std::string& name_, const double amp_, const double amp_XUV_times_omega_, const double& omega_0_ = 0.054755, const int m_ = 9, const int N_XUV_ = 9, const int N_after_ = 0, double phi_ = 0):propagator(propagator_), E_field(omega_0_, amp_, phi_, m_, N_XUV_, amp_XUV_times_omega_), wavefunctions_copy(wavefunctions_copy_){
        dt = dt_; env_param1 = env_param1_; env_param2 = env_param2_; env_param3 = env_param3_; env_param4 = env_param4_; phi = phi_;
        // const dVec wavefunctions_copy = wavefunctions_; // Can I have something like const wavefunctions_copy = wavefunctions? Is that saved after instantiasion? Would be nice.
        name = name_; N_after = N_after_;
        dVec xs = propagator.xs;
        int mask_first_index = propagator.mask_first_index, mask_final_index = propagator.mask_final_index;
        x_l = xs[mask_first_index], x_r = xs[mask_final_index];
        m = m_; omega_0 = omega_0_; amp = amp_; N_XUV = N_XUV_; // m is the first order, N_XUV is how many XUV orders there are, omega_0 is frequency of IR and amp its amplitude
        // amp_XUV_times_omega = amp; // CHANGE THIS LATER!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        amp_XUV_times_omega = amp_XUV_times_omega_; // CHANGE THIS LATER!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
    }

    cdVec Volkov(double k, double x);
    dVec P_RABBIT(dVec& ks);
    double P_RABBIT_Singular_Value(double k);
    double P_RABBIT_Double_Value(double k); // Singular value for +-k
    void P_RABBIT_phis(double k, dVec& phis); // k = 2.93; // Corresponds to an energy of 4.29245 where a peak occurs 
    void P_RABBIT_amps(double k, dVec& amps);
    double intensity(double k);
    void RABBIT_realtime_propagator();
};

#endif //CN1D_V3_VOLKOV_H





















// #pragma once
// #ifndef CN1D_V3_VOLKOV_H
// #define CN1D_V3_VOLKOV_H

// #include"Fields.h"
// #include"Types.h"
// #include"Propagator.h"
// #include"hf.h"

// class RABBIT{
// public:
//     double x_l, x_r, dt, env_param1, env_param2, env_param3, env_param4, omega_0, m, amp, amp_XUV_times_omega, phi;
//     Propagator propagator;
//     Fields_RABBIT E_field;
//     std::string name;
//     int N_after, N_XUV;
//     dVec Ps;
//     cdVec wavefunctions_copy;
//     double conversion_factor_for_intensity = 3.51e16;
//     int how_often_save = 10000000;
//     RABBIT(const double dt_, const Propagator& propagator_, const double& env_param1_, const double& env_param2_, const double& env_param3_, const double& env_param4_, const dVec& wavefunctions, const std::string& name_, const double amp_, const double amp_XUV_times_omega_, const double& omega_0_ = 0.057, const int m = 9, const int N_XUV_ = 9, const int N_after_ = 0){
//         dt = dt_; propagator = propgator_; env_param1 = env_param1_; env_param2 = env_param2_; env_param3 = env_param3_; env_param4 = env_param4_; wavefunctions_copy = wavefunctions; name = name_; N_after = N_after_;
//         dVec xs = propgator.xs;
//         int mask_first_index = propagator.mask_first_index, mask_final_index = propagator.mask_final_index;
//         x_l = xs[mask_first_index], x_r = xs[mask_final_index];
//         m = m_; omega_0 = omega_0_; amp = amp_; N_XUV = N_XUV_; // m is the first order, N_XUV is how many XUV orders there are, omega_0 is frequency of IR and amp its amplitude
//         // amp_XUV_times_omega = amp; // CHANGE THIS LATER!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
//         amp_XUV_times_omega = amp_XUV_times_omega_; // CHANGE THIS LATER!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

//         // // Some parameters from Busto
//         // double omega_0 = 0.057;
//         // double n = 1e16, varepsilon_0 = 0.5, epsilon_0 = 1, V = omega_0/(2*epsilon_0*1e-24); // roughly 800 nm
//         // std::function<double(double)> f = [&](double omega){return std::sqrt(omega/(2*epsilon_0*V));};
//         // double omega_a = m*omega_0, omega_e = omega_a + 2*omega_0, fa = f(omega_a), fe = f(omega_e), f0 = f(omega_0);


//         // Some parameters from Busto
        
        
//         // amp = 1e9/conversion_factor_for_intensity/omega_0; // This is not exact
//         // double amp_XUV_times_omega = 1e7/conversion_factor_for_intensity;
        
        

//         // Vector potential amplitude
//         // double A_amp = amp/omega_0;
        
//     }

//     cdVec Volkov(double k, double x);
//     dVec P_RABBIT(dVec& ks);
//     double P_RABBIT_Singular_Value(double kx);


//     double k = 2.93; // Corresponds to an energy of 4.29245 where a peak occurs 

//     dVec phis = linspace(0, 2*pi, 100);
    
//     dVec wavefunctions;
//     Ps.clear();
//     wavefunctions = wavefunctions_copy;
//     phi = phis[0];
//     std::string currents_name = "Change later";

//     E_field = E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);
//     // Compute vector of electric field
//     dVec Es = E_field.compute_E_field(dt, env, env_param1, env_param2, env_param3, env_param4, N_after);

//     // do realtime propagation.
//     std::cout << "Beginning propagation for phi = " << phi << "\n";
//     cdMat currents = propagator.realtime_propagator(wavefunctions, Es, dt, how_often_save, true, currents_name);
//     std::cout << "Propagation finished \n \n";
    
//     double P_l = P_RABBIT_Singular_Value(-k);
//     double P_r = P_RABBIT_Singular_Value(k);
//     Ps.push_back(P_l + P_r);
//     std::string Ps_name = "Ps";
//     save_vector_to_txt(Ps, Ps_name);
//     // for (int s = 0; s < (int)phis.size(); ++s){
//     //     wavefunctions = wavefunctions_copy;
//     //     phi = phis[s];
//     //     std::string currents_name = "Change later";
//     //     E_field = E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);

//     //     // Compute vector of electric field
//     //     dVec Es = E_field.compute_E_field(dt, env, env_param1, env_param2, env_param3, env_param4, 0);

//     //     // do realtime propagation.
//     //     std::cout << "Beginning propagation for phi = " << phi << "\n";
//     //     int how_often_save = 1000000;
//     //     cdMat currents = propagator.realtime_propagator(wavefunctions, Es, dt, how_often_save, true, currents_name);
//     //     std::cout << "Propagation finished \n \n";
        
//     //     double P_l = P_RABBIT_Singular_Value(-k, x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name);
//     //     double P_r = P_RABBIT_Singular_Value(k, x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name);
//     //     Ps.push_back(P_l + P_r);
//     // }
//     // std::string Ps_name = "Ps";
//     // save_vector_to_txt(Ps, Ps_name);

// }

// #endif //CN1D_V3_VOLKOV_H


// #pragma once
// #ifndef CN1D_V3_VOLKOV_H
// #define CN1D_V3_VOLKOV_H

// #include"Fields.h"
// #include"Types.h"

// class RABBIT{
//     double x_l, x_r, dt, env_param1, env_param2, env_param3, env_param4;
//     Fields_RABBIT E_field;
//     std::string name;
//     int N_after;
//     RABBIT(const double x_l_, const double x_r_, const double dt_, const Fields_RABBIT& E_field_, const double& env_param1_, const double& env_param2_, const double& env_param3_, const double& env_param4_, const std::string& name_, const int N_after_ = 0){
//         x_l = x_l_; x_r = x_r_; dt = dt_; E_field = E_field_; env_param1 = env_param1_; env_param2 = env_param2_; env_param3 = env_param3_; env_param4 = env_param4_; name = name_; N_after = N_after_;
//     }
// }
// cdVec Volkov(double k, double x, Fields_RABBIT& E_field, double& dt, double& env_param1, double& env_param2, double& env_param3, double& env_param4, int N_after = 0);
// dVec P_RABBIT(dVec& ks, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after = 0);
// double P_RABBIT_Singular_Value(double kx, double x_l, double x_r, double& dt, Fields_RABBIT& E_field, double& env_param1, double& env_param2, double& env_param3, double& env_param4, std::string name, int N_after = 0);

// #endif //CN1D_V3_VOLKOV_H