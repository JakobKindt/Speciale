// import c++ libraries for writing to terminal and files
#include <fstream>
#include <iostream>
#include <string>
#include <iomanip>
#include <sstream>
#include<functional>

// import classes from header files
#include "Fields.h"
#include "Types.h"
#include "Diagonalizer.h"
#include "Potential.h"
#include "Propagator.h"
#include "Save_files.h"
#include "hf.h"
#include "Volkov.h"

// Flag for saving eigenfunctions after computation, if no file is found
bool save_wavefuncs = false;

// Function for converting doubles to strings, used for naming files
std::string double_to_string(double &d,int number_of_decimals) {
    std::ostringstream oss;
    oss <<std::setprecision(number_of_decimals)<<std::fixed<<d;
    std::string str = oss.str();
    return str;
}

// declare parameters, which will be imported.
// instantiated with default values
std::string env = "sin";
double amp = 0.053;
double omega = 0.057;
double env_param1 = 20;
double env_param2 = 0;

int N_wavefunctions = 1;

double dt = 0.1;
int how_often_save = 2e9;
double epsilon = 0.816;
double x_max = 100.;
int N_points = 2000;
double mask_start = 0.1;

int N_after_pulse = 0;

// Begin main function
int main(int argc,char *argv[]) {

	// import parameters from commandline
    // argc denotes the number of given parameters +1
    // argv holds the parameters as char (basically strings). argv[0] is the program name, given parameters start from argv[1]
    // atof converts char to double, and atoi converts char to int

    // If no params are given, use standard parameters
    if (argc==1) {
        // do nothing
    }
    // If 5 parameters are given in the console, we let the parameters be:
    // envelope_name, electric_field_amplitude, laser_omega, envelope_parameter_1, envelope_parameter_2
    else if (argc==6) {
        env = argv[1];
        amp = atof(argv[2]);
        omega = atof(argv[3]);
        env_param1 = atof(argv[4]);
        env_param2 = atof(argv[5]);
    }
    // If 6 parameters are given in the console, we let the parameters be:
    // envelope_name, electric_field_amplitude, laser_omega, envelope_parameter_1, envelope_parameter_2, number_of_wavefunctions
    else if (argc==7) {
        env = argv[1];
        amp = atof(argv[2]);
        omega = atof(argv[3]);
        env_param1 = atof(argv[4]);
        env_param2 = atof(argv[5]);

        N_wavefunctions = atoi(argv[6]);
    }
    // If 12 parameters are given in the console, we let the parameters be:
    // envelope_name, electric_field_amplitude, laser_omega, envelope_parameter_1, envelope_parameter_2, number_of_wavefunctions, dt, how_often_save_currents, potential_softening_parameter_epsilon, x_max, N_x_points, mask_top_percentage
    else if (argc==13) {
        env = argv[1];
        amp = atof(argv[2]);
        omega = atof(argv[3]);
        env_param1 = atof(argv[4]);
        env_param2 = atof(argv[5]);

        N_wavefunctions = atoi(argv[6]);

        dt = atof(argv[7]);
        how_often_save = atoi(argv[8]);
        epsilon = atof(argv[9]);
        x_max = atof(argv[10]);
        N_points = atoi(argv[11]);
        mask_start = atof(argv[12]);
    }
    else if (argc==14) {
        env = argv[1];
        amp = atof(argv[2]);
        omega = atof(argv[3]);
        env_param1 = atof(argv[4]);
        env_param2 = atof(argv[5]);

        N_wavefunctions = atoi(argv[6]);

        dt = atof(argv[7]);
        how_often_save = atoi(argv[8]);
        epsilon = atof(argv[9]);
        x_max = atof(argv[10]);
        N_points = atoi(argv[11]);
        mask_start = atof(argv[12]);

        N_after_pulse = atoi(argv[13]);
    }
    else {
        // If an invalid number of arguments is
        throw std::invalid_argument("Invalid number of arguments");
    }


    env = "sin";
    amp = 0.053;
    omega = 0.054755;
    env_param1 = 5;
    env_param2 = 30;
    double env_param3 = 3;
    double env_param4 = 8;
    dt = 0.02;

    // Print paramters if succesful in importing
    std::cout << "Parameters_imported: \n";
    std::cout << "Envelope: " << env << "\n";
    std::cout << "E_amp: " << amp << "\n";
    std::cout << "omega_laser: " << omega << "\n";
    std::cout << "envelope_parameter_1: " << env_param1 << "\n";
    std::cout << "envelope_parameter_2: " << env_param2 << "\n";
    std::cout << "N_wavefunctions: " << N_wavefunctions << "\n";
    std::cout << "dt: " << dt << "\n";
    std::cout << "How_often_save_current: " << how_often_save << "\n";
    std::cout << "epsilon: " << epsilon << "\n";
    std::cout << "x_max: " << x_max << "\n";
    std::cout << "N_points: " << N_points << "\n";
    std::cout << "mask_start: " << mask_start << "\n \n";
    std::cout << "N_cycles_after: " << N_after_pulse << "\n \n";

    
    
    // x_grid params
    double x_min = -x_max;
    double dx = (x_max-x_min)/(N_points-1.);
    // Create x-vector
    dVec xs(N_points,0.);
    for (int i=0; i<N_points; i++) {
        xs[i] = x_min + i*dx;
    }

    // instantiate potential calculator object
    Potential potential(xs,epsilon); 

    // compute potential vector. Modified is to force it smoothly to exactly 0.
    dVec V0 = potential.get_potential_real_modified(0.9); // Jakob changed it from dVec V0 = potential.get_potential_real_asymetric();

    
    // Name for saving all eigenfunctions and eigenvalues. Displays x_max and number of points and epsilon
    std::string wave_func_filename = "all_wavefuncs_xmax"+std::to_string(x_max)+"_N"+std::to_string(N_points)+"_eps"+std::to_string(epsilon)+"_Nwav"+std::to_string(N_wavefunctions);
    std::string energies_filename = "all_energies_xmax"+std::to_string(x_max)+"_N"+std::to_string(N_points)+"_eps"+std::to_string(epsilon)+"_Nwav"+std::to_string(N_wavefunctions);

    // Check if file exists
    bool wavefuncs_calculated = file_exist_check(wave_func_filename,".bin");

    // Declare wavefunctions array
    cdVec wavefunctions;
    dVec energies;

    if (wavefuncs_calculated) {
        std::cout << "Eigenfunctions file found \n";
        // Import eigenfunctions from file, if file exists
        wavefunctions = import_wavefunctions_from_binary(wave_func_filename,N_points,N_wavefunctions);
        // energies = read_vector_from_binary(energies_filename);

        std::cout << "Eigenfunctions imported \n";
    }
    else {
        // If file does not exist, we diagonalize
        std::cout << "Eigenfunctions file not found, computing eigenfunctions \n";
        // Instantiate diagonalizer object
        Diagonalizer diagonalizer(xs,V0);

        // Get eigen functions. If not already computed, these will be computed here
        wavefunctions = diagonalizer.get_eigenvectors(N_wavefunctions);
        energies = diagonalizer.get_eigenvalues(N_wavefunctions);

        std:: cout << "Eigenfunctions computed \n";

        if (save_wavefuncs) {
            // Generate wavefuncs and save all to binary
            save_complex_vector_to_binary(wavefunctions,wave_func_filename);
            save_vector_to_binary(energies,energies_filename);

            std::cout << "Eigenfunctions saved to file \n";
        }

        // Clear all the eigenfunctions stored in diagonalizer object to save on memory
        diagonalizer.clear_eigenfunctions();
    }

    // instantiate propagator object
    Propagator propagator(xs, V0, N_wavefunctions, mask_start);



    // // Used for RABBIT
    // int mask_first_index = propagator.mask_first_index, mask_final_index = propagator.mask_final_index;
    // double x_l = xs[mask_first_index], x_r = xs[mask_final_index];
    // // instantiate an electric field calculator object
    // int m = 7;

    // // Some parameters from Busto
    // double omega_0 = 0.057;
    // double n = 1e16, varepsilon_0 = 0.5, epsilon_0 = 1, V = omega_0/(2*epsilon_0*1e-24); // roughly 800 nm
    // std::function<double(double)> f = [&](double omega){return std::sqrt(omega/(2*epsilon_0*V));};
    // double omega_a = m*omega_0, omega_e = omega_a + 2*omega_0, fa = f(omega_a), fe = f(omega_e), f0 = f(omega_0);


    // // Some parameters from Busto
    // double omega_0 = 0.057;
    // double conversion_factor_for_intensity = 3.51e16;
    // // amp = 1e9/conversion_factor_for_intensity/omega_0; // This is not exact
    // // double amp_XUV_times_omega = 1e7/conversion_factor_for_intensity;
    // amp = 0.053;
    // // amp = 0;
    // double amp_XUV_times_omega = amp;
    

    // // Vector potential amplitude
	// // double A_amp = amp/omega_0;
    // // CEP just 0
    // int N_XUV = 9; // How many XUV orders there are
    // double k = 2.93; // Corresponds to an energy of 4.29245 where a peak occurs 

    // dVec phis = linspace(0, 2*pi, 100);
    // double phi;
    // dVec Ps;
    // cdVec wavefunctions_copy = wavefunctions;
    // for (int s = 0; s < (int)phis.size(); ++s){
    //     wavefunctions = wavefunctions_copy;
    //     phi = phis[s];
    //     // Save currents to file called "currents"
    //     std::string currents_name = "j_env" + env
    //                                 + "F" + double_to_string(amp,3)
    //                                 + "w" + double_to_string(omega,3) + "paramA" + double_to_string(env_param1,0)
    //                                 + "paramB" + double_to_string(env_param2,0) + "Nwav" + std::to_string(N_wavefunctions)
    //                                 + "dt" + double_to_string(dt,3) + "save" + std::to_string(how_often_save)
    //                                 + "eps" + double_to_string(epsilon,3) + "xmax" + double_to_string(x_max,0)
    //                                 + "Nx" + std::to_string(N_points) + "mask" + double_to_string(mask_start,2)
    //                                 + "m" + std::to_string(m) + "phi" + double_to_string(phi, 4)
    //                                 + "N_XUV" + std::to_string(N_XUV) + "k" + double_to_string(k, 3);
    //     if (N_after_pulse!= 0) currents_name = currents_name+"Nafter"+std::to_string(N_after_pulse);

    //     Fields_RABBIT E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);

    //     // Compute vector of electric field
    //     dVec Es = E_field.compute_E_field(dt, env, env_param1, env_param2, env_param3, env_param4, 0);

    //     // do realtime propagation.
    //     std::cout << "Beginning propagation for phi = " << phi << "\n";
    //     cdMat currents = propagator.realtime_propagator(wavefunctions, Es, dt, how_often_save, true, currents_name);
    //     std::cout << "Propagation finished \n \n";





    amp = 0.053;
    // amp = 0;
    double amp_XUV_times_omega = amp;
    std::string name = "Files/j_env" + env
                                + "F" + double_to_string(amp,3)
                                + "w" + double_to_string(omega,3) + "paramA" + double_to_string(env_param1,0)
                                + "paramB" + double_to_string(env_param2,0) + "Nwav" + std::to_string(N_wavefunctions)
                                + "dt" + double_to_string(dt,3) + "save" + std::to_string(how_often_save)
                                + "eps" + double_to_string(epsilon,3) + "xmax" + double_to_string(x_max,0)
                                + "Nx" + std::to_string(N_points) + "mask" + double_to_string(mask_start,2);

    RABBIT rabbit(dt, propagator, env_param1, env_param2, env_param3, env_param4, wavefunctions, name, amp, amp_XUV_times_omega); //, N_after_ = 0)


    double k = 2.93; // Corresponds to an energy of 4.29245 where a peak occurs 
    double ab = rabbit.P_RABBIT_Double_Value(k), a = rabbit.P_RABBIT_Singular_Value(k), b = rabbit.P_RABBIT_Singular_Value(-k);
    std::cout << "ab = " << ab << ", a = " << a << ", b = " << b << ", ab - (a + b) = " << ab - (a + b) << ".\n";
    // double a = rabbit.P_RABBIT_Singular_Value(k), b = rabbit.P_RABBIT_Singular_Value(-k);
    // std::cout << "a = " << a << ", b = " << b << ".\n";
    // double ab = rabbit.P_RABBIT_Double_Value(k), a = rabbit.P_RABBIT_Singular_Value(k), b = rabbit.P_RABBIT_Singular_Value(-k);
    // std::cout << "ab = " << ab << ", a = " << a << ", b = " << b << "ab - (a + b) = " << ab - (a + b) << ".\n";
    // double ab = rabbit.P_RABBIT_Double_Value(k, true);
    // std::cout << "ab = " << ab << ".\n";

    // // From here on is RABBIT


    // // Used for RABBIT
    // int mask_first_index = propagator.mask_first_index, mask_final_index = propagator.mask_final_index;
    // double x_l = xs[mask_first_index], x_r = xs[mask_final_index];
    // // instantiate an electric field calculator object
    // int m = 7;

    // // // Some parameters from Busto
    // // double omega_0 = 0.057;
    // // double n = 1e16, varepsilon_0 = 0.5, epsilon_0 = 1, V = omega_0/(2*epsilon_0*1e-24); // roughly 800 nm
    // // std::function<double(double)> f = [&](double omega){return std::sqrt(omega/(2*epsilon_0*V));};
    // // double omega_a = m*omega_0, omega_e = omega_a + 2*omega_0, fa = f(omega_a), fe = f(omega_e), f0 = f(omega_0);


    // // Some parameters from Busto
    // double omega_0 = 0.057;
    // double conversion_factor_for_intensity = 3.51e16;
    // // amp = 1e9/conversion_factor_for_intensity/omega_0; // This is not exact
    // // double amp_XUV_times_omega = 1e7/conversion_factor_for_intensity;
    // amp = 0.053;
    // // amp = 0;
    // double amp_XUV_times_omega = amp;
    

    // // Vector potential amplitude
	// // double A_amp = amp/omega_0;
    // // CEP just 0
    // int N_XUV = 9; // How many XUV orders there are
    // double k = 2.93; // Corresponds to an energy of 4.29245 where a peak occurs 

    // dVec phis = linspace(0, 2*pi, 100);
    // double phi;
    // dVec Ps;
    // cdVec wavefunctions_copy = wavefunctions;
    // for (int s = 0; s < (int)phis.size(); ++s){
    //     wavefunctions = wavefunctions_copy;
    //     phi = phis[s];
    //     // Save currents to file called "currents"
    //     std::string currents_name = "j_env" + env
    //                                 + "F" + double_to_string(amp,3)
    //                                 + "w" + double_to_string(omega,3) + "paramA" + double_to_string(env_param1,0)
    //                                 + "paramB" + double_to_string(env_param2,0) + "Nwav" + std::to_string(N_wavefunctions)
    //                                 + "dt" + double_to_string(dt,3) + "save" + std::to_string(how_often_save)
    //                                 + "eps" + double_to_string(epsilon,3) + "xmax" + double_to_string(x_max,0)
    //                                 + "Nx" + std::to_string(N_points) + "mask" + double_to_string(mask_start,2)
    //                                 + "m" + std::to_string(m) + "phi" + double_to_string(phi, 4)
    //                                 + "N_XUV" + std::to_string(N_XUV) + "k" + double_to_string(k, 3);
    //     if (N_after_pulse!= 0) currents_name = currents_name+"Nafter"+std::to_string(N_after_pulse);

    //     Fields_RABBIT E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);

    //     // Compute vector of electric field
    //     dVec Es = E_field.compute_E_field(dt, env, env_param1, env_param2, env_param3, env_param4, 0);

    //     // do realtime propagation.
    //     std::cout << "Beginning propagation for phi = " << phi << "\n";
    //     cdMat currents = propagator.realtime_propagator(wavefunctions, Es, dt, how_often_save, true, currents_name);
    //     std::cout << "Propagation finished \n \n";
        
    //     double P_l = P_RABBIT_Singular_Value(-k, x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name);
    //     double P_r = P_RABBIT_Singular_Value(k, x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name);
    //     Ps.push_back(P_l + P_r);
    // }
    // std::string Ps_name = "Ps";
    // save_vector_to_txt(Ps, Ps_name);
    
    // // // get final normalization factors and write to a file
    // // // dVec final_normalizations = propagator.get_normalization((wavefunctions));
    // // // save_vector_to_binary(final_normalizations,"normalizations");
// return zero if nothing went wrong (standard c++)
return 0;
}


// // Begin main function
// int main(int argc,char *argv[]) {

// 	// import parameters from commandline
//     // argc denotes the number of given parameters +1
//     // argv holds the parameters as char (basically strings). argv[0] is the program name, given parameters start from argv[1]
//     // atof converts char to double, and atoi converts char to int

//     // If no params are given, use standard parameters
//     if (argc==1) {
//         // do nothing
//     }
//     // If 5 parameters are given in the console, we let the parameters be:
//     // envelope_name, electric_field_amplitude, laser_omega, envelope_parameter_1, envelope_parameter_2
//     else if (argc==6) {
//         env = argv[1];
//         amp = atof(argv[2]);
//         omega = atof(argv[3]);
//         env_param1 = atof(argv[4]);
//         env_param2 = atof(argv[5]);
//     }
//     // If 6 parameters are given in the console, we let the parameters be:
//     // envelope_name, electric_field_amplitude, laser_omega, envelope_parameter_1, envelope_parameter_2, number_of_wavefunctions
//     else if (argc==7) {
//         env = argv[1];
//         amp = atof(argv[2]);
//         omega = atof(argv[3]);
//         env_param1 = atof(argv[4]);
//         env_param2 = atof(argv[5]);

//         N_wavefunctions = atoi(argv[6]);
//     }
//     // If 12 parameters are given in the console, we let the parameters be:
//     // envelope_name, electric_field_amplitude, laser_omega, envelope_parameter_1, envelope_parameter_2, number_of_wavefunctions, dt, how_often_save_currents, potential_softening_parameter_epsilon, x_max, N_x_points, mask_top_percentage
//     else if (argc==13) {
//         env = argv[1];
//         amp = atof(argv[2]);
//         omega = atof(argv[3]);
//         env_param1 = atof(argv[4]);
//         env_param2 = atof(argv[5]);

//         N_wavefunctions = atoi(argv[6]);

//         dt = atof(argv[7]);
//         how_often_save = atoi(argv[8]);
//         epsilon = atof(argv[9]);
//         x_max = atof(argv[10]);
//         N_points = atoi(argv[11]);
//         mask_start = atof(argv[12]);
//     }
//     else if (argc==14) {
//         env = argv[1];
//         amp = atof(argv[2]);
//         omega = atof(argv[3]);
//         env_param1 = atof(argv[4]);
//         env_param2 = atof(argv[5]);

//         N_wavefunctions = atoi(argv[6]);

//         dt = atof(argv[7]);
//         how_often_save = atoi(argv[8]);
//         epsilon = atof(argv[9]);
//         x_max = atof(argv[10]);
//         N_points = atoi(argv[11]);
//         mask_start = atof(argv[12]);

//         N_after_pulse = atoi(argv[13]);
//     }
//     else {
//         // If an invalid number of arguments is
//         throw std::invalid_argument("Invalid number of arguments");
//     }


//     env = "sin";
//     amp = 0.053;
//     omega = 0.054755;
//     env_param1 = 5;
//     env_param2 = 30;
//     double env_param3 = 3;
//     double env_param4 = 8;
//     dt = 0.02;

//     // Print paramters if succesful in importing
//     std::cout << "Parameters_imported: \n";
//     std::cout << "Envelope: " << env << "\n";
//     std::cout << "E_amp: " << amp << "\n";
//     std::cout << "omega_laser: " << omega << "\n";
//     std::cout << "envelope_parameter_1: " << env_param1 << "\n";
//     std::cout << "envelope_parameter_2: " << env_param2 << "\n";
//     std::cout << "N_wavefunctions: " << N_wavefunctions << "\n";
//     std::cout << "dt: " << dt << "\n";
//     std::cout << "How_often_save_current: " << how_often_save << "\n";
//     std::cout << "epsilon: " << epsilon << "\n";
//     std::cout << "x_max: " << x_max << "\n";
//     std::cout << "N_points: " << N_points << "\n";
//     std::cout << "mask_start: " << mask_start << "\n \n";
//     std::cout << "N_cycles_after: " << N_after_pulse << "\n \n";

    

    
//     // instantiate an electric field calculator object
//     int m = 7;

//     // // Some parameters from Busto
//     // double omega_0 = 0.057;
//     // double n = 1e16, varepsilon_0 = 0.5, epsilon_0 = 1, V = omega_0/(2*epsilon_0*1e-24); // roughly 800 nm
//     // std::function<double(double)> f = [&](double omega){return std::sqrt(omega/(2*epsilon_0*V));};
//     // double omega_a = m*omega_0, omega_e = omega_a + 2*omega_0, fa = f(omega_a), fe = f(omega_e), f0 = f(omega_0);


//     // Some parameters from Busto
//     double omega_0 = 0.057;
//     double conversion_factor_for_intensity = 3.51e16;
//     // amp = 1e9/conversion_factor_for_intensity/omega_0; // This is not exact
//     // double amp_XUV_times_omega = 1e7/conversion_factor_for_intensity;
//     amp = 0.053;
//     // amp = 0;
//     double amp_XUV_times_omega = amp;
    

//     // Vector potential amplitude
// 	// double A_amp = amp/omega_0;
//     // CEP just 0
//     double phi = 0;
//     int N_XUV = 9;
//     Fields_RABBIT E_field(omega_0, amp, phi, m, N_XUV, amp_XUV_times_omega/N_XUV);

//     // Compute vector of electric field
//     dVec Es = E_field.compute_E_field(dt, env, env_param1, env_param2, env_param3, env_param4, 0);

    
//     // x_grid params
//     double x_min = -x_max;
//     double dx = (x_max-x_min)/(N_points-1.);
//     // Create x-vector
//     dVec xs(N_points,0.);
//     for (int i=0; i<N_points; i++) {
//         xs[i] = x_min + i*dx;
//     }

//     // instantiate potential calculator object
//     Potential potential(xs,epsilon); 

//     // compute potential vector. Modified is to force it smoothly to exactly 0.
//     dVec V0 = potential.get_potential_real_modified(0.9); // Jakob changed it from dVec V0 = potential.get_potential_real_asymetric();

    
//         // Name for saving all eigenfunctions and eigenvalues. Displays x_max and number of points and epsilon
//     std::string wave_func_filename = "all_wavefuncs_xmax"+std::to_string(x_max)+"_N"+std::to_string(N_points)+"_eps"+std::to_string(epsilon)+"_Nwav"+std::to_string(N_wavefunctions);
//     std::string energies_filename = "all_energies_xmax"+std::to_string(x_max)+"_N"+std::to_string(N_points)+"_eps"+std::to_string(epsilon)+"_Nwav"+std::to_string(N_wavefunctions);

//     // Check if file exists
//     bool wavefuncs_calculated = file_exist_check(wave_func_filename,".bin");

//     // Declare wavefunctions array
//     cdVec wavefunctions;
//     dVec energies;

//     if (wavefuncs_calculated) {
//         std::cout << "Eigenfunctions file found \n";
//         // Import eigenfunctions from file, if file exists
//         wavefunctions = import_wavefunctions_from_binary(wave_func_filename,N_points,N_wavefunctions);
//         // energies = read_vector_from_binary(energies_filename);

//         std::cout << "Eigenfunctions imported \n";
//     }
//     else {
//         // If file does not exist, we diagonalize
//         std::cout << "Eigenfunctions file not found, computing eigenfunctions \n";
//         // Instantiate diagonalizer object
//         Diagonalizer diagonalizer(xs,V0);

//         // Get eigen functions. If not already computed, these will be computed here
//         wavefunctions = diagonalizer.get_eigenvectors(N_wavefunctions);
//         energies = diagonalizer.get_eigenvalues(N_wavefunctions);

//         std:: cout << "Eigenfunctions computed \n";

//         if (save_wavefuncs) {
//             // Generate wavefuncs and save all to binary
//             save_complex_vector_to_binary(wavefunctions,wave_func_filename);
//             save_vector_to_binary(energies,energies_filename);

//             std::cout << "Eigenfunctions saved to file \n";
//         }

//         // Clear all the eigenfunctions stored in diagonalizer object to save on memory
//         diagonalizer.clear_eigenfunctions();
//     }

//     // instantiate propagator object
//     Propagator propagator(xs, V0, N_wavefunctions, mask_start);


//     // Save currents to file called "currents"
//     std::string currents_name = "j_env" + env
//                                 + "F" + double_to_string(amp,3)
//                                 + "w" + double_to_string(omega,3) + "paramA" + double_to_string(env_param1,0)
//                                 + "paramB" + double_to_string(env_param2,0) + "Nwav" + std::to_string(N_wavefunctions)
//                                 + "dt" + double_to_string(dt,3) + "save" + std::to_string(how_often_save)
//                                 + "eps" + double_to_string(epsilon,3) + "xmax" + double_to_string(x_max,0)
//                                 + "Nx" + std::to_string(N_points) + "mask" + double_to_string(mask_start,2)
//                                 ;
//     if (N_after_pulse!= 0) currents_name = currents_name+"Nafter"+std::to_string(N_after_pulse);

    
//     // do realtime propagation.
//     std::cout << "Beginning propagation \n";
//     cdMat currents = propagator.realtime_propagator(wavefunctions,Es,dt,how_often_save, true, currents_name);
//     std::cout << "Propagation finished \n \n";
    
//     std::vector<double> ks = arange(-5, 5, 0.01);
//     int mask_first_index = propagator.mask_first_index, mask_final_index = propagator.mask_final_index;
//     double x_l = xs[mask_first_index], x_r = xs[mask_final_index];
//     int test_index_one = 912, test_index_two = 8392, test_index_three = 5298;
//     std::vector<double> spectrum = P_RABBIT(ks, x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name);
//     double test_value_one = P_RABBIT_Singular_Value(ks[test_index_one], x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name), test_value_two = P_RABBIT_Singular_Value(ks[test_index_two], x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name), test_value_three = P_RABBIT_Singular_Value(ks[test_index_three], x_l, x_r, dt, E_field, env_param1, env_param2, env_param3, env_param4, currents_name);
//     std::string ks_name = "ks";
//     std::string spectrum_name = "spectrum";
//     for (int i = 0; i < (int)ks.size(); ++i){
//         std::cout << "kx = " << ks[i] << ", b_norm = " << spectrum[i] << "\n";
//     }
//     save_vector_to_txt(ks, ks_name);
//     save_vector_to_txt(spectrum, spectrum_name);
    
//     save_complex_matrix_to_binary(currents,currents_name);
//     std::cout << "Currents saved to file with name: " + currents_name + "\n \n";

//     // get final normalization factors and write to a file
//     // dVec final_normalizations = propagator.get_normalization((wavefunctions));
//     // save_vector_to_binary(final_normalizations,"normalizations");

//     // 
//     std::string final_wavefuncs_name = "finfunc_env" + env
//                                 + "F" + double_to_string(amp,3)
//                                 + "w" + double_to_string(omega,3) + "paramA" + double_to_string(env_param1,0)
//                                 + "paramB" + double_to_string(env_param2,0) + "Nwav" + std::to_string(N_wavefunctions)
//                                 + "dt" + double_to_string(dt,3) + "save" + std::to_string(how_often_save)
//                                 + "eps" + double_to_string(epsilon,3) + "xmax" + double_to_string(x_max,0)
//                                 + "Nx" + std::to_string(N_points) + "mask" + double_to_string(mask_start,2)
//                                 ;
//     save_complex_vector_to_binary(wavefunctions,final_wavefuncs_name);
//     double norm = 0;
//     for (int i = 0; i < (int)wavefunctions.size(); ++i){
//         norm += std::norm(wavefunctions[i])*dx;
//     }

//     std::cout << "1 - norm = " << 1 - norm << "\n";
//     std::cout << "test values. One = " << test_value_one << ". Two = " << test_value_two << ". " << " Three = " << test_value_three << ". " << "\n";
//     std::cout << "At. One = " << ks[test_index_one] << ". Two = " << ks[test_index_two] << ". " << " Three = " << ks[test_index_three] << ". " << "\n";
//     // return zero if nothing went wrong (standard c++)
//     return 0;
// }