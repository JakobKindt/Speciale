//
// Created by ralle on 18-09-2025.
// Modified by Jakob on 19-11-2026.
//

#ifndef CN1D_V3_FIELDS_H
#define CN1D_V3_FIELDS_H

#include "Types.h"
#include <string>


// Fields class
class Fields {

    public:
        // Laser parameters
        double omega;
        double A_amp;
        double amp;
        double phi;
        double T;

        

        // Instantiate with field variables frequency, vector potential amplitude and phase
        Fields(double omega_, double A_amp_, double phi_) {
            omega = omega_;
            A_amp = A_amp_;
            phi = phi_;
            amp = A_amp*omega;
            T = 2*pi/omega;
        }

    // method for computing electric field given dt, a name of an envelope, and the envelope parameters
    dVec compute_E_field(double &dt,std::string &env_name,double &env_param1,double &env_param2,int N_after=0) {
            dVec Es;
            if (env_name == "sin") {
                // sin^2 turnon envelope
                // env_param1 = number_of_turnon_cycles, env_param2 = number_of_top_cycles
                double total_time = (2*env_param1+env_param2+N_after)*T;
                int N_time = static_cast<int>( total_time/dt+1);
                Es = E_sin_squared(dt,N_time,env_param1,env_param2);
            }
            else if (env_name == "gauss") {
                // Gaussian envelope
                // env_param1 = mean/T, env_param2 is not used
                // Pulse is taken from 0 to 2*mean
                // standard deviation is set to mean/3 such that we simulate from μ-3σ = 0 to μ+3σ = 2μ
                // ikke blevet testet
                double mu = env_param1*T;
                double sigma = env_param1/3*T;
                double total_time =2*mu+N_after*T;
                int N_time = static_cast<int>( total_time/dt+1);
                Es = E_gauss(dt,N_time,mu,sigma);
            }
            else if (env_name == "lin") {
                // linear turnon envelope
                // env_param1 = number_of_turnon_cycles, env_param2 = number_of_top_cycles
                double total_time = (2*env_param1+env_param2+N_after)*T;
                int N_time = static_cast<int>( total_time/dt+1);
                Es = E_lin(dt,N_time,env_param1,env_param2);
            }
            else throw std::invalid_argument("Envelope name not recognized");

            return Es;
        }

    // E=-dA/dt computed analytically with sin^2 plateau pulse
    dVec E_sin_squared(double &dt,int &N_time,double &N_on,double &N_top) {
            dVec result(N_time);

            for (int i = 0; i < N_time; i++) {
                double t = (i+0.5)*dt;
                if (t<N_on*T) {
                    result[i] = -A_amp*(
                                pi/(N_on*T)*sin(pi/(2*N_on*T)*t)*cos(pi/(2*N_on*T)*t)*sin(omega*t+phi)
                                +omega*pow(sin(pi/(2*N_on*T)*t),2)*cos(omega*t+phi)
                                );
                }
                else if (t<(N_top+N_on)*T) {
                    result[i] = -A_amp*omega*cos(omega*t+phi);
                }
                else if (t<(2*N_on+N_top)*T) {
                    result[i] = -A_amp*(
                                pi/(N_on*T)*sin(pi/(2*N_on*T)*t+pi/2*(1-(N_on+N_top)/N_on))*cos(pi/(2*N_on*T)*t+pi/2*(1-(N_on+N_top)/N_on))*sin(omega*t+phi)
                                +omega*pow(sin(pi/(2*N_on*T)*t+pi/2*(1-(N_on+N_top)/N_on)),2)*cos(omega*t+phi)
                                );
                }
                else result[i] = 0.;
            }
            return result;
        }

    // E=-dA/dt computed analytically with  gauss pulse
    dVec E_gauss(double &dt,int &N_time,double & mu, double & sigma) {
            dVec result(N_time);

            for (int i = 0; i < N_time; i++) {
                double t = (i+0.5)*dt;
                result[i] = -A_amp/(sigma*sqrt(2*pi))*exp(-0.5*pow(t-mu,2)/pow(sigma,2))*(
                            -(t-mu)/pow(sigma,2)*sin(omega*t+phi) + omega*cos(omega*t+phi)
                        )
                                ;
            }
            return result;
        }

    // E(t) computed with linear plateau puls
    dVec E_lin(double &dt,int &N_time,double &N_on,double &N_top) {
            dVec result(N_time);

            for (int i = 0; i < N_time; i++) {
                double t = (i+0.5)*dt;
                if (t<N_on*T) {
                    result[i] = amp*sin(omega*t+phi)*t/(N_on*T);
                }
                else if (t<(N_top+N_on)*T) {
                    result[i] = amp*sin(omega*t+phi);
                }
                else if (t<(2*N_on+N_top)*T) {
                    result[i] = amp*sin(omega*t+phi)*(-t/(N_on*T)+(2*N_on+N_top)/N_on);
                }
                else result[i] = 0.;
            }
            return result;
        }

};


// Fields class for RABBIT
class Fields_RABBIT {

    public:
        // Laser parameters
        double omega;
        double A_amp;
        double amp;
        double phi;
        double T;
        double tau;
        int N_XUV;
        dVec omegas; // Contains values for XUVs
        dVec A_amps;
        dVec amps;
        dVec Ts;

        // Instantiate with field variables frequency, vector potential amplitude and phase
        Fields_RABBIT(double omega_, double A_amp_, double phi_, int order_l, int N_XUV_, double A_amp_XUV_) {
            omega = omega_;
            A_amp = A_amp_;
            phi = phi_;
            amp = A_amp*omega;
            T = 2*pi/omega;
            tau = phi/omega; // Relative timedelay between IR pulse and XUV

            // Parameters for XUV with l for the lower energy XUV, i.e. the absorbing XUV
            N_XUV = N_XUV_;
            double omega_XUV, A_amp_XUV, amp_XUV = A_amp_XUV_, T_XUV;
            for (int i = 0; i < N_XUV; ++i){
                omega_XUV = omega*(order_l + 2*i);
                A_amp_XUV = A_amp_XUV_/omega_XUV;
                T_XUV = 2*pi/omega_XUV;
                omegas.push_back(omega_XUV);
                A_amps.push_back(A_amp_XUV);
                amps.push_back(amp_XUV);
                Ts.push_back(T_XUV);
            }
            
            
        }

    // method for computing electric field given dt, a name of an envelope, and the envelope parameters
    dVec compute_E_field(double &dt,std::string &env_name, double &env_param1, double &env_param2, double &env_param3, double &env_param4, int N_after = 0) {
            dVec Es;
            if (env_name == "sin") {
                // sin^2 turnon envelope
                // env_param1 = number_of_turnon_cycles for IR, env_param2 = number_of_top_cycles for IR
                // env_param3 = number_of_turnon_cycles for XUV, env_param4 = number_of_top_cycles for XUV
                double total_time = (2*env_param1 + env_param2 + N_after)*T;
                int N_time = static_cast<int>( total_time/dt + 1);
                Es = E_sin_squared(dt, N_time, env_param1, env_param2, env_param3, env_param4);
                // double total_time_XUV_l = (2*env_param3 + env_param4)*T_l;
                // int N_time_XUV_l = static_cast<int>( total_time_XUV_l/dt + 1);
                // double total_time_XUV_u = (2*env_param3 + env_param4)*T_u;
                // int N_time_XUV_u = static_cast<int>( total_time_XUV_u/dt + 1);
                // Es = E_sin_squared(dt, N_time, N_time_XUV_l, N_time_XUV_u, env_param1, env_param2, env_param3, env_param4);
            }
            // else if (env_name == "gauss") {
            //     // Gaussian envelope
            //     // env_param1 = mean/T, env_param2 is not used
            //     // Pulse is taken from 0 to 2*mean
            //     // standard deviation is set to mean/3 such that we simulate from μ-3σ = 0 to μ+3σ = 2μ
            //     // ikke blevet testet
            //     double mu = env_param1*T;
            //     double sigma = env_param1/3*T;
            //     double mu_XUV = env_param3*T; // FIX THIS LATER - Not T !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            //     double sigma_XUV = env_param1/3*T;
            //     double total_time =2*mu+N_after*T;
            //     int N_time = static_cast<int>( total_time/dt+1);
            //     Es = E_gauss(dt, N_time, mu, sigma, mu_XUV, sigma_XUV);
            // }
            // else if (env_name == "lin") {
            //     // linear turnon envelope
            //     // env_param1 = number_of_turnon_cycles, env_param2 = number_of_top_cycles
            //     double total_time = (2*env_param1+env_param2+N_after)*T;
            //     int N_time = static_cast<int>( total_time/dt+1);
            //     Es = E_lin(dt, N_time, env_param1, env_param2);
            // }
            else throw std::invalid_argument("Envelope name not recognized");

            return Es;
        }

    // E=-dA/dt computed analytically with sin^2 plateau pulse
    // dVec E_sin_squared(double &dt, int &N_time, int& N_time_XUV_l, int& N_time_XUV_u, double &N_on, double &N_top, double& N_on_XUV, double& N_top_XUV) {
    dVec E_sin_squared(double &dt, int &N_time, double &N_on, double &N_top, double& N_on_XUV, double& N_top_XUV) {
            dVec result(N_time);
            double N_center = N_top/2 + N_on;
            for (int i = 0; i < N_time; i++) {
                double t = (i + 0.5)*dt;
                for (int j = 0; j <= N_XUV; ++j){
                    double t_0 = N_center*T - (N_on_XUV + N_top_XUV/2.)*Ts[j] + tau;
                    if (t - tau < N_center*T - (N_on_XUV + N_top_XUV/2.)*Ts[j]){}
                    else if (t - tau < N_center*T - N_top_XUV*Ts[j]/2.){ // Adjust this later to be something like t - t_0
                        result[i] += -A_amps[j]*(
                                pi/(N_on_XUV*Ts[j])*sin(pi/(2*N_on_XUV*Ts[j])*(t - t_0))*cos(pi/(2*N_on_XUV*Ts[j])*(t - t_0))*sin(omegas[j]*(t - t_0))
                                + omegas[j]*pow(sin(pi/(2*N_on_XUV*Ts[j])*(t - t_0)), 2)*cos(omegas[j]*(t - t_0))
                                );
                    }
                    else if (t  - tau < N_center*T + N_top_XUV*Ts[j]/2.){
                        result[i] += -A_amps[j]*omegas[j]*cos(omegas[j]*(t - t_0));
                    }
                    else if (t  - tau < N_center*T + N_top_XUV*Ts[j]/2. + N_on_XUV*Ts[j]) {
                    double value = pi/2.*(1 - (N_on_XUV + N_top_XUV)/N_on_XUV); // pi - 2*pi*(N_top_XUV/2. + N_on_XUV); // pi/2.*(1 - (N_on_XUV + N_top_XUV)/N_on_XUV); 
                    result[i] += -A_amps[j]*(
                                pi/(N_on_XUV*Ts[j])*sin(pi/(2*N_on_XUV*Ts[j])*(t - t_0) + value)*cos(pi/(2*N_on_XUV*Ts[j])*(t - t_0) + value)*sin(omegas[j]*(t - t_0))
                                + omegas[j]*pow(sin(pi/(2*N_on_XUV*Ts[j])*(t - t_0) + value), 2)*cos(omegas[j]*(t - t_0))
                                );
                    }
                    // else {result[i] = 0;}
                }

                if (t < N_on*T) {
                    result[i] += -A_amp*(
                                pi/(N_on*T)*sin(pi/(2*N_on*T)*t)*cos(pi/(2*N_on*T)*t)*sin(omega*t + phi)
                                + omega*pow(sin(pi/(2*N_on*T)*t), 2)*cos(omega*t + phi)
                                );
                }
                else if (t < (N_top + N_on)*T) {
                    result[i] += -A_amp*omega*cos(omega*t + phi);
                }
                else if (t < (2*N_on + N_top)*T) {
                    result[i] += -A_amp*(
                                pi/(N_on*T)*sin(pi/(2*N_on*T)*t + pi/2*(1 - (N_on + N_top)/N_on))*cos(pi/(2*N_on*T)*t + pi/2*(1 - (N_on + N_top)/N_on))*sin(omega*t + phi)
                                + omega*pow(sin(pi/(2*N_on*T)*t + pi/2*(1 - (N_on + N_top)/N_on)), 2)*cos(omega*t + phi));
                }
                else result[i] = 0.;
            }
            return result;
        }

    // A(t) computed analytically with sin^2 plateau pulse
    dVec A_sin_squared(double &dt, double &N_on, double &N_top, double& N_on_XUV, double& N_top_XUV, int N_after = 0) {
            double total_time = (2*N_on + N_top + N_after)*T;
            int N_time = static_cast<int>( total_time/dt + 1);
            dVec result(N_time);
            double N_center = N_top/2 + N_on;
            for (int i = 0; i < N_time; i++) {
                double t = (i + 0.5)*dt;
                for (int j = 0; j <= N_XUV; ++j){
                    double t_0 = N_center*T - (N_on_XUV + N_top_XUV/2.)*Ts[j] + tau; // Beginning of XUV, right?
                    if (t - tau < N_center*T - (N_on_XUV + N_top_XUV/2.)*Ts[j]){}
                    else if (t - tau < N_center*T - N_top_XUV*Ts[j]/2.){
                        result[i] += -A_amps[j]*pow(sin(pi/(2*N_on_XUV*Ts[j])*(t - t_0)), 2)*sin(omegas[j]*(t - t_0));
                    }
                    else if (t  - tau < N_center*T + N_top_XUV*Ts[j]/2.){
                        result[i] += -A_amps[j]*sin(omegas[j]*(t - t_0));
                    }
                    else if (t  - tau < N_center*T + N_top_XUV*Ts[j]/2. + N_on_XUV*Ts[j]) {
                    double value = pi/2.*(1 - (N_on_XUV + N_top_XUV)/N_on_XUV); // pi - 2*pi*(N_top_XUV/2. + N_on_XUV); // pi/2.*(1 - (N_on_XUV + N_top_XUV)/N_on_XUV); 
                    result[i] += -A_amps[j]*pow(sin(pi/(2*N_on_XUV*Ts[j])*(t - t_0) + value), 2)*sin(omegas[j]*(t - t_0));
                    }
                    // else {result[i] = 0;}
                }

                if (t < N_on*T) {
                    result[i] += -A_amp*pow(sin(pi/(2*N_on*T)*t), 2)*sin(omega*t + phi);
                }
                else if (t < (N_top + N_on)*T) {
                    result[i] += -A_amp*sin(omega*t + phi);
                }
                else if (t < (2*N_on + N_top)*T) {
                    result[i] += -A_amp*pow(sin(pi/(2*N_on*T)*t + pi/2*(1 - (N_on + N_top)/N_on)), 2)*sin(omega*t + phi);
                }
                else result[i] = 0.;
            }
            return result;
        }

    // Integral of A computed analytically
    dVec int_A_sin_squared(double &dt, double &N_on, double &N_top, double& N_on_XUV, double& N_top_XUV, int N_after = 0) {
        double total_time = (2*N_on + N_top + N_after)*T;
        int N_time = static_cast<int>( total_time/dt + 1);
        dVec result(N_time);
        double N_center = N_top/2 + N_on;
        for (int i = 0; i < N_time; i++) { // Sum has to start at i = 1 and then calculate first value manually
            double t = (i + 0.5)*dt;
            for (int j = 0; j <= N_XUV; ++j){
                double t_0 = N_center*T - (N_on_XUV + N_top_XUV/2.)*Ts[j] + tau;
                double w = pi/(2*N_on_XUV*Ts[j]);

                double A1 = 1/(4*omegas[j]*(1/(2.*N_on_XUV) - 1));
                double A2 = 1/(4*omegas[j]*(1/(2.*N_on_XUV) + 1));
                double C0 = -A_amps[j]/(2*omegas[j])*(1 + 1/(1/(4*N_on_XUV*N_on_XUV) - 1)); // Ensures the antiderivative for first part starts at 0
                double C1 = 2*C0; // Ensures the antiderivative for second part starts at 0 and contains integral of first part
                double C2 = C0; //-A_amps[j]/(2*omegas[j])*(3 + 1/(1/(4*N_on_XUV*N_on_XUV) - 1)); // Ensures the antiderivative for third part starts at 0 and contains integral of first two parts
                if (t - tau < N_center*T - (N_on_XUV + N_top_XUV/2.)*Ts[j]){}
                else if (t - tau < N_center*T - N_top_XUV*Ts[j]/2.){
                    result[i] += -A_amps[j]*(- cos(omegas[j]*(t - t_0))/(2*omegas[j]) - cos((2*w - omegas[j])*(t - t_0))*A1 + cos((2*w + omegas[j])*(t - t_0))*A2) + C0;
                }
                else if (t  - tau < N_center*T + N_top_XUV*Ts[j]/2.){
                    result[i] += A_amps[j]*cos(omegas[j]*(t - t_0))/omegas[j] + C1;
                }
                else if (t  - tau < N_center*T + N_top_XUV*Ts[j]/2. + N_on_XUV*Ts[j]) {
                double value = pi/2.*(1 - (N_on_XUV + N_top_XUV)/N_on_XUV);
                result[i] += -A_amps[j]*(-cos(omegas[j]*(t - t_0))/(2*omegas[j]) - cos((2*w - omegas[j])*(t - t_0) + 2*value)*A1 + cos((2*w + omegas[j])*(t - t_0) + 2*value)*A2) + C2;
                }
                // else {result[i] = 0;}
            }


            
            double w = pi/(2*N_on*T);
            double A1 = 1/(4*omega*(1/(2.*N_on) - 1));
            double A2 = 1/(4*omega*(1/(2.*N_on) + 1));
            double C0 = -cos(phi)*A_amp/(2*omega)*(1 + 1/(1/(4*N_on*N_on) - 1)); // Ensures the antiderivative for first part starts at 0
            double C1 = 2*C0; // Ensures the antiderivative for second part starts at 0 and contains integral of first part
            double C2 = C0; //-cos(phi)*A_amp/(2*omega)*(3 + 1/(1/(4*N_on*N_on) - 1)); // Ensures the antiderivative for third part starts at 0 and contains integral of first two parts
                

            if (t < N_on*T) {
                result[i] += -A_amp*(-cos(omega*t + phi)/(2*omega) - cos((2*w - omega)*t - phi)*A1 + cos((2*w + omega)*t + phi)*A2) + C0;
            }
            else if (t < (N_top + N_on)*T) {
                result[i] += A_amp*cos(omega*t + phi)/omega + C1;
            }
            else if (t < (2*N_on + N_top)*T) {
                double value = pi/2.*(1 - (N_on + N_top)/N_on);
                result[i] += -A_amp*(-cos(omega*t + phi)/(2*omega) - cos((2*w - omega)*t + 2*value - phi)*A1 + cos((2*w + omega)*t + 2*value + phi)*A2) + C2;
            }
            else result[i] = 0.;
        }
        return result;
    }

    // // E=-dA/dt computed analytically with  gauss pulse
    // dVec E_gauss(double &dt, int &N_time, double & mu, double & sigma, double& mu_XUV, double& sigma_XUV) {
    //         dVec result(N_time);

    //         for (int i = 0; i < N_time; i++) {
    //             double t = (i + 0.5)*dt;
    //             result[i] = -A_amp/(sigma*sqrt(2*pi))*exp(-0.5*pow(t - mu, 2)/pow(sigma, 2))*(
    //                         - (t - mu)/pow(sigma, 2)*sin(omega*t + phi) + omega*cos(omega*t + phi));
    //                         // -A_amp_l/(sigma_XUV*sqrt(2*pi))*exp(-0.5*pow(t - mu_XUV, 2)/pow(sigma_XUV, 2))*(
    //                         // - (t - mu_XUV)/pow(sigma_XUV, 2)*sin(omega_l*t) + omega_l*cos(omega_l*t))
    //                         // -A_amp_u/(sigma_XUV*sqrt(2*pi))*exp(-0.5*pow(t - mu_XUV, 2)/pow(sigma_XUV, 2))*(
    //                         // - (t - mu_XUV)/pow(sigma_XUV, 2)*sin(omega_u*t) + omega_u*cos(omega_u*t));
    //         }
    //         return result;
    //     }

    // // E(t) computed with linear plateau puls
    // dVec E_lin(double &dt, int &N_time, double &N_on, double &N_top) {
    //         dVec result(N_time);

    //         for (int i = 0; i < N_time; i++) {
    //             double t = (i + 0.5)*dt;
    //             if (t < N_on*T) {
    //                 result[i] = amp*sin(omega*t + phi)*t/(N_on*T);
    //             }
    //             else if (t < (N_top + N_on)*T) {
    //                 result[i] = amp*sin(omega*t + phi);
    //             }
    //             else if (t < (2*N_on + N_top)*T) {
    //                 result[i] = amp*sin(omega*t + phi)*(-t/(N_on*T)+(2*N_on + N_top)/N_on);
    //             }
    //             else result[i] = 0.;
    //         }
    //         return result;
    //     }
};


#endif //CN1D_V3_FIELDS_H