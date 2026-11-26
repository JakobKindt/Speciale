//
// Created by ralle on 19-09-2025.
//

#ifndef CN1D_V3_DIAGONALIZER_H
#define CN1D_V3_DIAGONALIZER_H


#include "Types.h"

// Imports LAPACK which is used for diagonalization of tridiagonal matrices
// Right now it is from my mkl library, as specified in the CMakeLists file
// This will probably have to be changed on any other system
#include <lapacke.h>

class Diagonalizer {
    public:

    // x-vector og V0-vector, number of x-points and dx
    dVec xs;
    dVec static_potential_vector_real;
    int N_points;
    double dx;

    // Flag for if diagonalization has been done
    bool diagonalized = false;

    // Work vectors used in LA-pack command
    dVec z;
    dVec d;
    dVec eigenvalues;
    dVec du;

    Diagonalizer(const dVec &xs_,const dVec &potential) {

        // Import stuff
        xs = xs_;
        static_potential_vector_real = potential;
        dx = xs[1]-xs[0];
        N_points = xs.size();


        // initialize off-diagonal of hamiltonian
        du.assign(N_points-1,-0.5/dx/dx);

        d.assign(N_points,0.);
        for (int i=0;i<N_points;i++) {
            d[i] = 1/dx/dx+static_potential_vector_real[i];
        }

        // Initialize z as identity
        // z is a collumn major matrix,
        // meaning that the i'th column is z[i*N_points] to z[(i+1)*N_points-1]


    };


    void calculate_eigenvectors(int N_wavefuncs ) {
        z.assign(N_points*N_wavefuncs,0);
        eigenvalues.assign(N_wavefuncs,1.);

        std::cout << "wavefunc array size is: " << (sizeof(double)*z.size())/1000000 << "MB \n";

        char jobz = 'V';   // compute eigenvalues and eigenvectors
        char range = 'I';  // all eigenvalues
        double vl = 0.0, vu = 0.0; // unused
        int il = 1, iu = N_wavefuncs;    // What eigenfunctions to save
        double abstol = 0;         // default tolerance
        int m;                     // number of eigenvalues found

        std::vector<int> isuppz(2 * N_points);

        int info = LAPACKE_dstevr(LAPACK_COL_MAJOR, jobz, range, N_points,
                                  d.data(), du.data(),
                                  vl, vu, il, iu, abstol,
                                  &m, eigenvalues.data(),
                                  z.data(), N_points, isuppz.data());

        if (info == 0) {
            std::cout << "Success, found " << m << " eigenvalues.\n";
        } else {
            std::cerr << "LAPACKE_dstevr failed, info = " << info << "\n";
        }


        diagonalized = true;
    }

    // void calculate_eigenvectors() {
    //     // Compute eigenvalues and eigenvectors using Lapack
    //     lapack_int info = LAPACKE_zsteqr(
    //         LAPACK_ROW_MAJOR,
    //         'V',          // 'V' = compute eigenvalues + eigenvectors
    //         N_points,
    //         eigenvalues.data(),     // input: hamiltonian diagonal, changes to eigenvalues
    //         du.data(),     // input: offdiag, destroyed
    //         z.data(),     // input: identity, output: Eigenvectors
    //         N_points
    //     );
    //     diagonalized = true; // set flag for having diagonalized
    // };

    cdVec get_eigenvectors(int N_wavefunctions) {

        // Ensure if diagonalization has been done
        if (not diagonalized) {
            calculate_eigenvectors(N_wavefunctions);
        }

        // Create vector to house N_wavefunctions number of eigenfunctions
        cdVec wavefunctions(N_points*N_wavefunctions,{0,0});

        // Convert collumn major lapack_complex matrix to row major std::complex matrix
        for (int i=0;i<N_wavefunctions;i++) {
            for (int j=0;j<N_points;j++) {

                // wavefunctions[i*N_points+j] = {z[i+j*N_wavefunctions],0.};
                wavefunctions[i*N_points+j] = {z[i*N_points+j],0.};
            }
        }
        return wavefunctions;
    }

    dVec get_eigenvalues(int N_wavefunctions) {

        // Ensure if diagonalization has been done
        if (not diagonalized) {
            calculate_eigenvectors(N_wavefunctions);
        }

        return eigenvalues;
    }

    // Clears z matrix from memory
    void clear_eigenfunctions(){
        z.clear();
    }
};

#endif //CN1D_V3_DIAGONALIZER_H