//
// Created by ralle on 24-09-2025.
//

#include "Types.h"
#include <iostream>
#include <fstream>
#include <numeric>
#include "Propagator.h"
#include <omp.h>

void Propagator::make_mask(double& mask_start, int& mask_first_index, int& mask_final_index) {
    mask_first_index = 0, mask_final_index = 0; // Resets it - mask_first_index and mask_first_index added by Jakob on 18-11-2026
    int margin = 2;
    bool before_main_mask = true;
    double fall_off_region = (1-mask_start)*0.5*(xs[N_points-1]-xs[0]);
    double fall_off_distance_from_0 = 0.5*(xs[N_points-1]-xs[0])-fall_off_region;
    int order = 4;
    for (int i=0;i<N_points;i++) {
        if (abs(xs[i]) >= fall_off_distance_from_0){
            mask[i]=1.-pow(cos((abs(xs[0])-abs(xs[i]))*pi*0.5/fall_off_region),order);
            if (before_main_mask) {mask_first_index = i;}
        }
        else {mask[i]=1.; mask_final_index = i; before_main_mask = false;};
    }
    // mask_final_index += mask_first_index;
    mask_first_index += 1; // +1 to get the index right where mask[i] = 1
    mask_first_index += margin; mask_final_index -= margin; // They are being modified by margin just to be slightly safer
}

void Propagator::normalize_wavefunctions(cdVec & wavefunctions,dVec & work_array) {


    // Declare normaliztion factor, which shall be owerwritten for every wavefunction
    dVec norm_factors(N_wavefunctions,0.);

    // Loop over wavefunctions. Maybe parralelize
    #pragma omp parallel for
    for (int i=0;i<N_wavefunctions;i++) {

        // Offset index for i'th wavefunction
        int offset = i*N_points;

        // Loop over elements and take norm
        for (int j=0;j<N_points;j++) {
            work_array[offset+j] = std::real(norm(wavefunctions[offset+j]));
        }

        // Sum using accumulate.
        // Having a full-size work array for all wavefunctions at the same time,
        // should probably avoid overwriting issues when paralellizing
        norm_factors[i] = sqrt(dx*std::accumulate(work_array.begin()+offset,work_array.begin()+offset+N_points,0.));

        // divide by normalization factor
        for (int j=0;j<N_points;j++) {
            wavefunctions[offset+j] = wavefunctions[offset+j]/norm_factors[i];
        }
    }
}

void Propagator::save_current(const cdVec & wavefunction,cdMat & current) {

        // declare vector for saving currents
        // use triangular indexing for saving space
        // this means for 4 wavefunction {0,1,2,3} we index like this:
        // j00, j01, j02, j03, j11, j12, j13, j22, j23, j33
        // The number of combination is N(N+1)/2. Remember this from eg. statistical physics.
        cdVec output((int)N_wavefunctions*(N_wavefunctions+1)/2,{0,0});

        // Loop over first index
        #pragma omp parallel for
        for (int i=0;i<N_wavefunctions;i++) {

            // set offset index for left wavefuntion
            int offset_1 = i*N_points;

            // Loop over second indexing, starting from i
            for (int j=i;j<N_wavefunctions;j++) {

                // set offset index for right wavefunction
                int offset_2 = j*N_points;

                // make a placement index, for placement in output vector, such that we save to output[placement+j]
                // Honestly I have to remind myself why this makes sense, everytime I look at it
                // should work though
                int placement = i*N_wavefunctions;
                for (int l = 0;l<i+1;l++)
                    placement = placement - l;

                // Now it's just standard matrix multiplication psi^H p psi, and sum all elements to output
                // first element
                output[placement+j] = dx*conj(wavefunction[offset_1])*(-0.5*comp_i/dx*wavefunction[offset_2+1]);

                // middle elements
                for (int k=1;k<N_points-1; k++) {
                    output[placement+j] += 0.5*dx*conj(wavefunction[offset_1+k])
                                                    *(
                                                    -comp_i/dx*wavefunction[offset_2+k+1]
                                                    +comp_i/dx*wavefunction[offset_2+k-1]
                                                    );
                }

                // Last element
                output[placement+j] += dx*conj(wavefunction[offset_1+N_points-1])*(0.5*comp_i/dx*wavefunction[offset_2+N_points-2]);
            }
        }

        // append the currents to current matrix.
        current.push_back(output);
    }

void Propagator::save_dipole(const cdVec & wavefunction,cdMat & dipole) {
    cdVec output((int)N_wavefunctions*(N_wavefunctions+1)/2,{0,0});
    for (int i=0;i<N_wavefunctions;i++) {
        int offset_1 = i*N_points;
        for (int j=i;j<N_wavefunctions;j++) {

            int offset_2 = j*N_points;
            int placement = i*N_wavefunctions;
            for (int l = 0;l<i+1;l++)
                placement = placement - l;

            output[placement+j] = dx*conj(wavefunction[offset_1])*(xs[0]*wavefunction[offset_2]);
            for (int k=1;k<N_points-1; k++) {
                output[placement+j] += dx*conj(wavefunction[offset_1+k])
                                                *(
                                                xs[k]*wavefunction[offset_2+k]);
            }

            output[placement+j] += dx*conj(wavefunction[offset_1+N_points-1])*(xs[N_points-1]*wavefunction[offset_2+N_points-1]);

            // // This is wrong,gives j11, j11, j11, j22, j22, j33
            // output[placement+j] = dx*xs[0]*norm(wavefunction[offset_1]);
            // for (int k=1;k<N_points; k++) {
            //     output[placement+j] += dx*xs[k]*norm(wavefunction[offset_1+k]);
            // }
        }
    }
    dipole.push_back(output);
}

dVec Propagator::get_normalization(cdVec & wavefunctions) {

    dVec work_array(N_points*N_wavefunctions);
    // Declare normaliztion factor, which shall be owerwritten for every wavefunction
    dVec norm_factors(N_wavefunctions);

    // Loop over wavefunctions. Maybe parralelize
    #pragma omp parallel for
    for (int i=0;i<N_wavefunctions;i++) {

        // Offset index for i'th wavefunction
        int offset = i*N_points;

        // Loop over elements and take norm
        for (int j=0;j<N_points;j++) {
            work_array[offset+j] = std::real(norm(wavefunctions[offset+j]));
        }

        // Sum using accumulate.
        // Having a full-size work array for all wavefunctions at the same time,
        // should probably avoid overwriting issues when paralellizing
        norm_factors[i] = sqrt(dx*std::accumulate(work_array.begin()+offset,work_array.begin()+offset+N_points,0.));

    }
    return norm_factors;
}