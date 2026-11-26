//
// Created by ralle on 24-09-2025.
//

#include "Propagator.h"
#include <omp.h>

void Propagator::imaginarytime_propagator(cdVec & wavefunctions,int N_imag_time,const double dt) {

        // Initialize propagation matrices, under the assumption that the time interval is -i*dt
        // Diagonals
        for (int i=0;i<N_points;i++) {
            Aplus_d[i] = M_diagonal_element-0.5*dt*(-0.5*D_diagonal_element + MV0_d[i]);
            Aminus_d[i] = M_diagonal_element+0.5*dt*(-0.5*D_diagonal_element + MV0_d[i]);
        }

        // Offdiagonals
        for (int i=0;i<N_points-1;i++) {
            Aplus_du[i] = M_offdiagonal_element - 0.5*dt*(-0.5*D_offdiagonal_element + MV0_du[i]);
            Aplus_dl[i] = M_offdiagonal_element - 0.5*dt*(-0.5*D_offdiagonal_element + MV0_dl[i]);
            Aminus_du[i] = M_offdiagonal_element + 0.5*dt*(-0.5*D_offdiagonal_element + MV0_du[i]);
            Aminus_dl[i] = M_offdiagonal_element + 0.5*dt*(-0.5*D_offdiagonal_element + MV0_dl[i]);
        }

        // Declare complex number, used as temperary value in computation
        cdVec m(N_wavefunctions,{0.,0.});

        // Declare and assign length for real vector used as temperary when normalizing
        dVec work_array(wavefunctions.size(),0);

        // Normalize wavefunctions before propagation
        normalize_wavefunctions(wavefunctions,work_array);

        // Loop over all time points
        for (int n=0;n<N_imag_time;n++) {

            // As of now we only propagate the ground state
            for (int i=0;i<1;i++) {

                // This part is the exact same as the real-time propagation without the interaction term
                // If you want comments, read those instead

                int offset = i*N_points;

                work_vec_rhs[offset] = (Aplus_d[0]) * wavefunctions[offset] + (Aplus_du[0]) * wavefunctions[offset+1];

                for (size_t k = 1; k  < N_points-1; ++k) {
                    work_vec_rhs[offset+k] = (Aplus_dl[k-1]) * wavefunctions[offset+k-1]
                                + (Aplus_d[k])    * wavefunctions[offset+k]
                                + (Aplus_du[k]) * wavefunctions[offset+k+1];
                }

                work_vec_rhs[offset+N_points-1] = (Aplus_dl[N_points-2]) * wavefunctions[offset+N_points-2]
                               + (Aplus_d[N_points-1])    * wavefunctions[offset+N_points-1];

                // Thomas elimination

                work_vec_d[offset] = (Aminus_d[0]);

                for (size_t k = 1;k < N_points; ++k) {
                    m[i] = (Aminus_dl[k-1]) / work_vec_d[offset+k-1];
                    work_vec_d[offset+k] = (Aminus_d[k]) - m[i] * (Aminus_du[k-1]);
                    work_vec_rhs[offset+k] = work_vec_rhs[offset+k] - m[i] * work_vec_rhs[offset+k-1];
                }


                // back substitution
                wavefunctions[offset+N_points-1] = work_vec_rhs[offset+N_points-1] / work_vec_d[offset+N_points-1];

                for (int k = N_points-2; k >=0; --k) {
                    wavefunctions[offset+k] = (work_vec_rhs[offset+k] - (Aminus_du[k]) * wavefunctions[offset+k+1]) / work_vec_d[offset+k];
                }

                // No mask application, because this should not matter here,
                // hopefully we ain't got no wavefunction all the way out there
            }

            // Normalize wavefunction in every time step, since we want to keep normalized in imaginary time propagation
            normalize_wavefunctions(wavefunctions,work_array);

        }

    }