//
// Created by ralle on 25-09-2025.
//

#ifndef CN1D_V4_SAVE_FILES_H
#define CN1D_V4_SAVE_FILES_H

#include "Types.h"
#include <fstream>
#include <string>
#include <iomanip>

// Declaration of a bunch of functions for writing and reading binary

void save_complex_matrix_to_binary(cdMat & matrix,std::string filename) ;

cdMat read_complex_matrix_from_binary(const std::string filename);

void save_vector_to_binary(dVec & vector,std::string filename);

dVec read_vector_from_binary(std::string filename);

void save_complex_vector_to_binary(const cdVec& vec, const std::string filename);

cdVec read_complex_vector_from_binary(std::string filename);

cdVec import_wavefunctions_from_binary( std::string filename,int N_points, int N_wavefunctions);

void save_complex_matrix_to_txt(cdMat & matrix,std::string file_name) ;

void save_vector_to_txt(dVec & vector,std::string file_name);

void save_complex_vector_to_txt(cdVec & vector,std::string file_name);

// Functions to check if a file exists.
bool file_exist_check (std::string name,std::string extension) ;

#endif //CN1D_V4_SAVE_FILES_H