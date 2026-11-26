//
// Created by ralle on 24-09-2025.
// Modified by Jakob on 20-11-2026
//

#include "Propagator.h"
#include "Types.h"
#include "Save_files.h" // Used for t-SURFF - Added by Jakob on 18-11-2026
#include <iostream>
#include <fstream>
#include <omp.h>

// currents_name and use_t_SURFF has been added by Jakob on 18-11-2026
cdMat Propagator::realtime_propagator(cdVec & wavefunctions,const dVec & E_field,const double dt,int how_often_save_current, bool use_t_SURFF, const std::string currents_name) {

        // declare matrix which will hold the currents
        cdMat currents;

        // Declare vectors which will hold the wavefunction and its derivatives at barriers for t-SURFF. r for right barrier and l for left barrier
        // Added by Jakob on 18-11-2026
        // if (use_t_SURFF){
        cdVec wavefunctions_r, wavefunctions_l, d_wavefunctions_r, d_wavefunctions_l;
        // }

        // Initialize propagation matrices and interaction term 1/2*i*dt*M*x*E(t)
        // Diagonals
        for (int i=0;i<N_points;i++) {
            i_half_dt_Mx_d[i] = 0.5*comp_i*dt*M_diagonal_element*xs[i];
            Aplus_d[i] = M_diagonal_element-0.5*comp_i*dt*(-0.5*D_diagonal_element + MV0_d[i]);
            Aminus_d[i] = M_diagonal_element+0.5*comp_i*dt*(-0.5*D_diagonal_element + MV0_d[i]);
        }


        // Off-diagonals
        for (int i=0;i<N_points-1;i++) {
            i_half_dt_Mx_du[i] = 0.5*comp_i*dt*M_offdiagonal_element*xs[i+1];
            i_half_dt_Mx_dl[i] = 0.5*comp_i*dt*M_offdiagonal_element*xs[i];
            Aplus_du[i] = M_offdiagonal_element - 0.5*comp_i*dt*(-0.5*D_offdiagonal_element + MV0_du[i]);
            Aplus_dl[i] = M_offdiagonal_element - 0.5*comp_i*dt*(-0.5*D_offdiagonal_element + MV0_dl[i]);
            Aminus_du[i] = M_offdiagonal_element + 0.5*comp_i*dt*(-0.5*D_offdiagonal_element + MV0_du[i]);
            Aminus_dl[i] = M_offdiagonal_element + 0.5*comp_i*dt*(-0.5*D_offdiagonal_element + MV0_dl[i]);
        }

        // Declare complex number, used as temperary value in computation
        cdVec m(N_wavefunctions,{0.,0.});

        // Declare and assign length for real vector used as temperary when normalizing
        dVec work_array(wavefunctions.size(),0);

        // Normalize wavefunctions before propagation
        normalize_wavefunctions(wavefunctions,work_array);

        int N_time = E_field.size();

        // Loop over all time points
        for (int n=0;n<N_time;n++) {

            // For simplicity declare current electric field value as double
            double E = E_field[n];

            // print to terminal number of iteration every thousands iteration for tracking
            if (n%1000==0)std::cout << n  << "/" << N_time << "\n";

            // Doing t-SURFF - Added by Jakob 18/11 - 2026
            if (use_t_SURFF){
                wavefunctions_r.push_back(wavefunctions[mask_final_index]);
                wavefunctions_l.push_back(wavefunctions[mask_first_index]);
                d_wavefunctions_r.push_back((wavefunctions[mask_final_index + 1] - wavefunctions[mask_final_index - 1])/2./dx);
                d_wavefunctions_l.push_back((wavefunctions[mask_first_index + 1] - wavefunctions[mask_first_index - 1])/2./dx);
            }

            // Frequency of saving can be played with, for efficiency and convergence
            // Be aware that this is dependent on dt.
            // By default saves every tenth dt
            if (n%how_often_save_current==0) {
                save_current(wavefunctions,currents);
            }

            // Loop over wavefunctions.
            // This is probably where we want to parallelize
            #pragma omp parallel for
            for (int i=0;i<N_wavefunctions;i++) {

                // Offset index denoting where the i'th wavefunction begins in the wavefunctions vector
                // Hence j'th element in i'th wavefunction is wavefunctions[offset+j]
                int offset = i*N_points;

                // First element of matrix product between Aplus and wavefunction i
                // We save it temperarily in the work vector, which is then used in the matrix solver step later
                // We remember to add the interaction term from x*E(t) to each matrix element.
                    // This is done within the calculations, instead of computing the full Aplus matrix first every time-step
                    // It is done like this to avoid redundant loops. Idk if faster? but feel like should faster:)
                work_vec_rhs[offset] = (Aplus_d[0]-i_half_dt_Mx_d[0]*E) * wavefunctions[offset] + (Aplus_du[0]-i_half_dt_Mx_du[0]*E) * wavefunctions[offset+1];

                // Matrix multiplication for elements from k=1 to last-1 element
                for (size_t k = 1; k  < (size_t)N_points-1; ++k) {
                    work_vec_rhs[offset+k] = (Aplus_dl[k-1]-i_half_dt_Mx_dl[k-1]*E) * wavefunctions[offset+k-1]
                                + (Aplus_d[k]-i_half_dt_Mx_d[k]*E)    * wavefunctions[offset+k]
                                + (Aplus_du[k]-i_half_dt_Mx_du[k]*E) * wavefunctions[offset+k+1];
                }

                // last element
                work_vec_rhs[offset+N_points-1] = (Aplus_dl[N_points-2]-i_half_dt_Mx_dl[N_points-2]*E) * wavefunctions[offset+N_points-2]
                               + (Aplus_d[N_points-1]-i_half_dt_Mx_d[N_points-1]*E)    * wavefunctions[offset+N_points-1];

                // Then onto thomas elimination, which is the algorithm used for matrix solving

                // work_vec_d shall be our updated diagonal of the row-reduced matrix
                // Set first element as the old first element
                work_vec_d[offset] = (Aminus_d[0]+i_half_dt_Mx_d[0]*E);

                // work_vec_rhs already contains the wavefunction from the matrix multiplication step.
                // We shall update this according to the row-reduction of the total matrix, week 1 TØ linear algebra style

                // forward elimination step
                for (size_t k = 1;k < (size_t)N_points; ++k) {
                    // proportionality factor for row subtraction
                    m[i] = (Aminus_dl[k-1]+i_half_dt_Mx_dl[k-1]*E) / work_vec_d[offset+k-1];

                    // Update diagonal element
                    work_vec_d[offset+k] = (Aminus_d[k]+i_half_dt_Mx_d[k]*E) - m[i] * (Aminus_du[k-1]+i_half_dt_Mx_du[k-1]*E);
                    // Update rhs
                    work_vec_rhs[offset+k] = work_vec_rhs[offset+k] - m[i] * work_vec_rhs[offset+k-1];
                }


                // back substitution: Finding soultion iteratively from the top down
                // last element of the new wavefunction only depends on the last elemenst of the matrix diagonal and rhs
                wavefunctions[offset+N_points-1] = work_vec_rhs[offset+N_points-1] / work_vec_d[offset+N_points-1];

                // Loop down from the top
                // This loop and it's fucking indexing has brought me a little trouble.
                // Should be good now
                for (int k = N_points-2; k >=0; --k) {
                    wavefunctions[offset+k] = (work_vec_rhs[offset+k] - (Aminus_du[k]+i_half_dt_Mx_du[k]*E) * wavefunctions[offset+k+1]) / work_vec_d[offset+k];
                }

                // Apply mask
                for(int k=0;k<N_points;k++) {
                    wavefunctions[offset+k] *= mask[k];
                }

            }

        }
    // Saving t-SURFF - Added by Jakob on 18-11-2026
    if (use_t_SURFF){
        std::string name = currents_name + "tSURFFr"; save_complex_vector_to_binary(wavefunctions_r, name);
        name = currents_name + "tSURFFl"; save_complex_vector_to_binary(wavefunctions_l, name);
        name = currents_name + "tSURFFdr"; save_complex_vector_to_binary(d_wavefunctions_r, name);
        name = currents_name + "tSURFFdl"; save_complex_vector_to_binary(d_wavefunctions_l, name);
    }
    return currents;
    }