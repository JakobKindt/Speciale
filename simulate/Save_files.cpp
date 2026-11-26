//
// Created by ralle on 25-09-2025.
//

#include "Save_files.h"

#include <string>
#include <iostream>
#include <stdexcept>

// Definition of a bunch of functions for writing and reading binary. Written by chat-gpt and tested

void save_complex_matrix_to_binary(cdMat & matrix, std::string filename) {
    {
        std::ofstream outFile(filename+".bin", std::ios::binary);
        if (!outFile) {
            throw std::runtime_error("Cannot open file for writing");
        }

        // Write matrix dimensions
        size_t rows = matrix.size();
        size_t cols = rows ? matrix[0].size() : 0;
        outFile.write(reinterpret_cast<const char*>(&rows), sizeof(size_t));
        outFile.write(reinterpret_cast<const char*>(&cols), sizeof(size_t));

        // Write data alternating real and imaginary parts
        for (size_t i = 0; i < rows; ++i) {
            if (matrix[i].size() != cols) {
                throw std::runtime_error("All rows must have the same number of columns");
            }
            for (size_t j = 0; j < cols; ++j) {
                double realPart = matrix[i][j].real();
                double imagPart = matrix[i][j].imag();
                outFile.write(reinterpret_cast<const char*>(&realPart), sizeof(double));
                outFile.write(reinterpret_cast<const char*>(&imagPart), sizeof(double));
            }
        }

        outFile.close();
    }
}

cdMat read_complex_matrix_from_binary(const std::string filename) {
    std::ifstream inFile(filename+".bin", std::ios::binary);
    if (!inFile) {
        throw std::runtime_error("Cannot open file for reading");
    }

    // Read matrix dimensions
    size_t rows = 0, cols = 0;
    inFile.read(reinterpret_cast<char*>(&rows), sizeof(size_t));
    inFile.read(reinterpret_cast<char*>(&cols), sizeof(size_t));

    std::vector<std::vector<std::complex<double>>> matrix(rows, std::vector<std::complex<double>>(cols));

    // Read data alternating real and imaginary parts
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            double realPart = 0.0, imagPart = 0.0;
            inFile.read(reinterpret_cast<char*>(&realPart), sizeof(double));
            inFile.read(reinterpret_cast<char*>(&imagPart), sizeof(double));
            matrix[i][j] = std::complex<double>(realPart, imagPart);
        }
    }

    inFile.close();
    return matrix;
}

void save_vector_to_binary(dVec & vec, std::string filename) {
    std::ofstream outFile(filename+".bin", std::ios::binary);
    if (!outFile) {
        throw std::runtime_error("Cannot open file for writing");
    }

    // Write size first
    size_t size = vec.size();
    outFile.write(reinterpret_cast<const char*>(&size), sizeof(size_t));

    // Write raw doubles
    outFile.write(reinterpret_cast<const char*>(vec.data()), size * sizeof(double));

    outFile.close();
}

dVec read_vector_from_binary(std::string filename) {
    std::ifstream inFile(filename+".bin", std::ios::binary);
    if (!inFile) {
        throw std::runtime_error("Cannot open file for reading");
    }

    // Read size
    size_t size = 0;
    inFile.read(reinterpret_cast<char*>(&size), sizeof(size_t));

    std::vector<double> vec(size);

    // Read elements
    inFile.read(reinterpret_cast<char*>(vec.data()), size * sizeof(double));

    inFile.close();
    return vec;
}

void save_complex_vector_to_binary(const cdVec& vec, const std::string filename) {
    std::ofstream outFile(filename+".bin", std::ios::binary);
    if (!outFile) {
        throw std::runtime_error("Cannot open file for writing");
    }

    // Write size first
    size_t size = vec.size();
    outFile.write(reinterpret_cast<const char*>(&size), sizeof(size_t));

    // Write each complex as real + imag (two doubles)
    for (const auto& c : vec) {
        double realPart = c.real();
        double imagPart = c.imag();
        outFile.write(reinterpret_cast<const char*>(&realPart), sizeof(double));
        outFile.write(reinterpret_cast<const char*>(&imagPart), sizeof(double));
    }

    outFile.close();
}

cdVec read_complex_vector_from_binary(std::string filename) {
    std::ifstream inFile(filename+".bin", std::ios::binary);
    if (!inFile) {
        throw std::runtime_error("Cannot open file for reading");
    }

    // Read size
    size_t size = 0;
    inFile.read(reinterpret_cast<char*>(&size), sizeof(size_t));

    std::vector<std::complex<double>> vec(size);

    // Read elements (real + imag per complex<double>)
    for (size_t i = 0; i < size; ++i) {
        double realPart = 0.0, imagPart = 0.0;
        inFile.read(reinterpret_cast<char*>(&realPart), sizeof(double));
        inFile.read(reinterpret_cast<char*>(&imagPart), sizeof(double));
        vec[i] = std::complex<double>(realPart, imagPart);
    }

    inFile.close();
    return vec;
}

cdVec import_wavefunctions_from_binary(std::string filename,int N_points, int N_wavefunctions) {
    cdVec all_vectors = read_complex_vector_from_binary(filename);
    if (N_points*N_wavefunctions>all_vectors.size()) {
        throw std::runtime_error("Imported eigenfunctions have fewer eigenfunctions than requested \n");
    }
    cdVec output(N_points*N_wavefunctions);
    for (int i=0; i<N_points*N_wavefunctions; i++) {
        output[i] = all_vectors[i];
    }
    all_vectors.clear();
    return output;
}

void save_complex_matrix_to_txt(cdMat & matrix,std::string file_name){
    // Create file
    std::ofstream outfile(file_name+".txt");

    // Set number of decimals and use scientific notation
    outfile << std::setprecision(15) << std::scientific;

    // Loop over matrix and save real and imaginary seperately
    for (int i=0;i<matrix.size();i++) {
        for (int j=0;j<matrix[0].size();j++) {
            outfile << real(matrix[i][j]) << " " << imag(matrix[i][j]) << " ";
        }

        // Line break in file
        outfile << "\n";
    }
}

void save_vector_to_txt(dVec & vector,std::string file_name){
    // Create file
    std::ofstream outfile(file_name+".txt");

    // Set number of decimals and use scientific notation
    outfile << std::setprecision(15) << std::scientific;

    // Loop over vector
    for (int i=0;i<vector.size();i++) {
        outfile << vector[i] << " ";
    }
}


void save_complex_vector_to_txt(cdVec & vector,std::string file_name){
    // Create file
    std::ofstream outfile(file_name+".txt");

    // Set number of decimals and use scientific notation
    outfile << std::setprecision(15) << std::scientific;

    // Loop over vector
    for (int i=0;i<vector.size();i++) {
        outfile << std::real(vector[i]) << ", ";
    }
}


bool file_exist_check (const std::string filename,std::string extension) {
    std::string name = filename+extension;
    std::ifstream f(name.c_str());
    return f.good();
}