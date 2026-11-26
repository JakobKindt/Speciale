//
// Created by ralle on 18-09-2025.
//

#ifndef CN1D_V3_PROPAGATOR_H
#define CN1D_V3_PROPAGATOR_H

#include "Types.h"
#include <iostream>
#include <fstream>
#include <numeric>


class Propagator {

    public:
    // Define buncha shit

    // x and V0 vectors, number of x-points, number of wavefunctions, dx, the index right after and before the mask begins/ends.
    dVec xs;
    dVec V0;
    int N_points;
    int N_wavefunctions;
    double dx;
    int mask_first_index, mask_final_index; // Added by Jakob on 18-11-2026

    // Declare doubles for diagonal and off-diagonal elements
    // of differential operator D and that other Crank Nickelson operator M = I + dx^2/12 D
    double D_diagonal_element;
    double D_offdiagonal_element;
    double M_diagonal_element;
    double M_offdiagonal_element;

    // Declare real vector for mask, which is applied at end of each propagation step
    // This is done to avoid hitting and reflecting off boundaries
    dVec mask;

    // Declare vectors for all the matrix diagonals and off-diagonals
    // Notation:
    // d: diagonal, du: upper diagonal, dl: lower diagonal

    // Product of M matrix and V0 matrix
    dVec MV0_d;
    dVec MV0_du;
    dVec MV0_dl;

    // 1/2*i*dt times the product of the M matrix and x matrix,
    // which is used for the length gauge interaction
    cdVec i_half_dt_Mx_d;
    cdVec i_half_dt_Mx_du;
    cdVec i_half_dt_Mx_dl;

    // Forward propagation step matrix
    cdVec Aplus_d;
    cdVec Aplus_du;
    cdVec Aplus_dl;

    // Backward propagation step matrix
    cdVec Aminus_d;
    cdVec Aminus_du;
    cdVec Aminus_dl;

    // Declare complex vector for temporary work arrays used during propagation
    cdVec work_vec_rhs;
    cdVec work_vec_d;

    // Define imaginary unit i for convenience
    Cdouble comp_i ={0,1.};

    // Initialization method
    Propagator(dVec& xs_,dVec& potential,int N_wavefunctions_,double mask_start = 0.1) {

        // Import stuff
        xs = xs_;
        V0 = potential;
        N_wavefunctions = N_wavefunctions_;
        N_points = xs.size();
        dx = xs[1]-xs[0];

        // Initialize M matrix elements
        // These are independent of x and potential
        M_diagonal_element = 5./6.;
        M_offdiagonal_element = 1./12.;

        // // Other values, used in M2 matrix, used for radial solution,
        // // idk ask mads, han bruger disse, men tror ikke de virker ordentligt for dette problem
        // // just ignore, this was just for testing
        // M_diagonal_element = -10./6;
        // M_offdiagonal_element = -1./6;

        // Initialize D matrix elements
        D_diagonal_element = -2./(dx*dx);
        D_offdiagonal_element = 1./(dx*dx);

        // Give matrix diagonal and off diagonals, the right length
        // Will be populated later on
        MV0_d.assign(N_points,0);
        MV0_du.assign(N_points-1,0);
        MV0_dl.assign(N_points-1,0);

        i_half_dt_Mx_d.assign(N_points,{0,0});
        i_half_dt_Mx_du.assign(N_points-1,{0,0});
        i_half_dt_Mx_dl.assign(N_points-1,{0,0});

        Aplus_d.assign(N_points,{0,0});
        Aplus_du.assign(N_points-1,{0,0});
        Aplus_dl.assign(N_points-1,{0,0});

        Aminus_d.assign(N_points,{0,0});
        Aminus_du.assign(N_points-1,{0,0});
        Aminus_dl.assign(N_points-1,{0,0});

        // Populate diagonals of M*V0 matrix
        for (int i=0;i<N_points;i++) {
            MV0_d[i] = M_diagonal_element*V0[i];
        }

        // Populate offdiagonals of M*V0 matrix
        for (int i=0;i<N_points-1;i++) {
            MV0_du[i] = M_offdiagonal_element*V0[i+1];
            MV0_dl[i] = M_offdiagonal_element*V0[i];
        }

        // Assign length of work arrays as length of a single wavefunction
        // *** Should probably be changed to N_points*N_wavefunctions,   ***
        // *** and propagators changed accordingly, when we parallelize, ***
        // *** otherwise we will most likely have overwriting issues     ***
        // work_vec_d.assign(N_points,{0,0});
        // work_vec_rhs.assign(N_points,{0,0});

        // Now its good
        work_vec_d.assign(N_points*N_wavefunctions,{0,0});
        work_vec_rhs.assign(N_points*N_wavefunctions,{0,0});

        // Assign the correct length for mask vector
        mask.assign(N_points,0);

        // Create mask using method of this class
        // mask_first_index and is the index right after the mask = 1 starts 
        // and mask_final_index is right before mask = 1 ends - added by Jakob on 18-11-2026
        make_mask(mask_start, mask_first_index, mask_final_index); 
        

        // Create file and print mask to it
        std::ofstream file_mask("mask.txt");
        for (int i=0;i<N_points;i++) {
            file_mask << mask[i] << " ";
        }
    };

    // Method for time propagation.
    // Takes rowmajor flattened matrix of wave-functions, real vector of electric field and dt
    // Currents name is being used to save t-SURFF names and has been added by Jakob on 18-11-2026 
    cdMat realtime_propagator(cdVec & wavefunctions,const dVec & E_field,const double dt,int how_often_save_current = 10, bool use_t_SURFF = false, const std::string currents_name = "");

    // Method for imaginary time propagation, if you couldn't guess from the name
    // Takes wavefunction, number of iterations and dt
    // Right now only propagates the first wavefunction (which is usually the ground state),
    // cause im scared it would mess up the exited states, if they are not perfectly orthogonal on the true groundstate.
    // We could come back to this to apply Gram-schmidt type shit, if this is needed.
    void imaginarytime_propagator(cdVec & wavefunctions,int N_imag_time,const double dt) ;

    // Builds mask for absorbing boundary
    // mask_first_index and is the index right after the mask = 1 starts 
    // and mask_final_index is right before mask = 1 ends both used for t-SURFF - added by Jakob on 18-11-2026
    void make_mask(double & mask_start, int& mask_first_index, int& mask_final_index); 

    // method for calculating current and printing to a file
    void save_current(const cdVec & wavefunction,cdMat & current) ;

    // Same shit but dipole matrix element instead of current.
    // This was mostly made for testing purposes, but can be used if needed
    void save_dipole(const cdVec & wavefunction,cdMat & dipole) ;

    // Method to normalize wavefunctions.
    // Uses a workarray, which I think should make it more efficient
    void normalize_wavefunctions(cdVec & wavefunctions,dVec & work_array) ;

    // returns normalization factors for all wavefunctions
    dVec get_normalization(cdVec & wavefunctions);

};

#endif //CN1D_V3_PROPAGATOR_H