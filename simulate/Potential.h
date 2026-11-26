//
// Created by ralle on 19-09-2025.
//

#ifndef CN1D_V3_POTENTIAL_H
#define CN1D_V3_POTENTIAL_H
#include "Types.h"

// Class to handle the static potential, such that it is easy to acces
class Potential {

    // Parameters.
    // x-vector, softening parameter epsilon, and vector which the potential will be stored in
    public:
    dVec xs;
    dVec potential;
    double epsilon;

    Potential(const dVec &xs_, const double &epsilon_) {

        // import stuff into object
        xs = xs_;
        epsilon = epsilon_;
        potential.assign(xs.size(),0);
    };

    // Calculate and return potential vector -1/sqrt(x**2+eps**2)
    dVec get_potential_real() {
        for (int i=0;i<(int)xs.size();i++) {
            potential[i] = -1/sqrt(pow(xs[i],2)+pow(epsilon,2));
        }
        return potential;
    }

    

    dVec get_potential_real_asymetric() {
        for (int i=0;i<(int)xs.size();i++) {
            potential[i] = -0.3/sqrt(pow(xs[i]+5,2)+pow(epsilon,2))-0.7/sqrt(pow(xs[i]-5,2)+pow(epsilon,2));
        }
        return potential;
    }

    // A modified potential where the potential is being brought smoothly to exactly 0 - Added by Jakob on 18-11-2026
    dVec get_potential_real_modified(const double mask_start, const int order = 2) { // THIS SHOULD BE PLOTTED AT SOME POINT TO VERIFY THAT THE POTENTIAL IS AS INTENTENED
        int N_points = (int)xs.size(), mask_first_index_potential = 1, mask_first_index = 1;
        double dx = xs[1] - xs[0];
        double mask_start_potential = mask_start*0.6; // mask_start_potential = 1 - 2*(1 - mask_start);
        double fall_off_region_potential = (1-mask_start_potential)*0.5*(xs[N_points-1]-xs[0]);
        double fall_off_distance_from_0_potential = 0.5*(xs[N_points-1]-xs[0])-fall_off_region_potential;
        double fall_off_region = (1-mask_start)*0.5*(xs[N_points-1]-xs[0]);
        double fall_off_distance_from_0 = 0.5*(xs[N_points-1]-xs[0])-fall_off_region;

        for (int i=0;i<N_points;i++) {
            if (abs(xs[i]) >= fall_off_distance_from_0_potential){
                mask_first_index_potential++;
                if (abs(xs[i]) >= fall_off_distance_from_0){
                    mask_first_index++;
                }
            }
            else {break;}
        }
        int difference = mask_first_index_potential - mask_first_index;
        for (int i=0;i<N_points;i++) {
            potential[i] = -1/sqrt(pow(xs[i],2)+pow(epsilon,2));
            if (i <= mask_first_index_potential || i >= N_points - mask_first_index_potential){
                potential[i] *= 1.-pow(sin((abs(xs[mask_first_index_potential])-abs(xs[i]))*pi*0.5/dx/difference), order);
            }
            if (i >= N_points - mask_first_index_potential){
                potential[i] *= 1.-pow(sin((abs(xs[N_points - mask_first_index_potential])-abs(xs[i]))*pi*0.5/dx/difference), order);
            }
            if (i <= mask_first_index || i >= N_points - mask_first_index){potential[i] = 0;}
        }
            
        return potential;
    }


    // // A modified potential where the potential is being brought smoothly to exactly 0 - Added by Jakob on 18-11-2026
    // dVec get_potential_real_modified(const double mask_start, const int order = 2) { // THIS SHOULD BE PLOTTED AT SOME POINT TO VERIFY THAT THE POTENTIAL IS AS INTENTENED
    //     int N_points = (int)xs.size(), mask_first_index_potential = 1, mask_first_index = 1;
    //     double dx = xs[1] - xs[0];
    //     double mask_start_potential = mask_start*0.8; // mask_start_potential = 1 - 2*(1 - mask_start);
    //     double fall_off_region_potential = (1-mask_start_potential)*0.5*(xs[N_points-1]-xs[0]);
    //     double fall_off_distance_from_0_potential = 0.5*(xs[N_points-1]-xs[0])-fall_off_region_potential;
    //     double fall_off_region = (1-mask_start)*0.5*(xs[N_points-1]-xs[0]);
    //     double fall_off_distance_from_0 = 0.5*(xs[N_points-1]-xs[0])-fall_off_region;

    //     for (int i=0;i<N_points;i++) {
    //         if (abs(xs[i]) >= fall_off_distance_from_0_potential){
    //             mask_first_index_potential++;
    //             if (abs(xs[i]) >= fall_off_distance_from_0){
    //                 mask_first_index++;
    //             }
    //         }
    //         else {break;}
    //     }
    //     int difference = mask_first_index_potential - mask_first_index;
    //     for (int i=0;i<N_points;i++) {
            
    //         if (i <= mask_first_index_potential || i >= N_points - mask_first_index_potential){
    //             potential[i] = -1/sqrt(pow(xs[i],2)+pow(epsilon,2)) * (1.-pow(cos((abs(xs[0])-abs(xs[i]))*pi*0.5/dx/difference), order));
    //         }
    //         else {potential[i] = -1/sqrt(pow(xs[i],2)+pow(epsilon,2));}
    //         if (i <= mask_first_index || i >= N_points - mask_first_index){potential[i] = 0;}
    //     }
            
    //     return potential;
    // }

};

#endif //CN1D_V3_POTENTIAL_H

// void Propagator::make_mask(double& mask_start, int& mask_first_index, int& mask_final_index) {
    
//     bool before_main_mask = true;
//     double fall_off_region = (1-mask_start)*0.5*(xs[N_points-1]-xs[0]);
//     double fall_off_distance_from_0 = 0.5*(xs[N_points-1]-xs[0])-fall_off_region;
//     for (int i=0;i<N_points;i++) {
//         if (abs(xs[i]) >= fall_off_distance_from_0){
//             if (before_main_mask) {mask_first_index++;}
//         }
//         else {mask_final_index++; before_main_mask = false;};
//     }
//     mask_final_index += mask_first_index;
//     mask_first_index += 1; // +1 to get the index right where mask[i] = 1
//     mask_first_index += 1; mask_final_index -= 1; // They are being modified by 1 just to be slightly safer
// }





// void Propagator::make_mask(double& mask_start) {
//     double fall_off_region = (1-mask_start)*0.5*(xs[N_points-1]-xs[0]);
//     double fall_off_distance_from_0 = 0.5*(xs[N_points-1]-xs[0])-fall_off_region;
//     int order = 4;
//     for (int i=0;i<N_points;i++) {
//         if (abs(xs[i]) >= fall_off_distance_from_0){
//             mask[i]=1.-pow(cos((abs(xs[0])-abs(xs[i]))*pi*0.5/fall_off_region),order);
//         }
//         else {mask[i]=1.; };
//     }
// }