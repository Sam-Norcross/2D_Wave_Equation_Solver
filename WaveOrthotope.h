#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <filesystem>
#include "binary_io.hpp"
#pragma once

class WaveOrthotope {
public:
    using size_type = size_t;
    using val_type = double;


private:
    // Basic WaveOrthotope constructor
    WaveOrthotope(auto ndims, auto dims, auto c, auto t, auto u, auto v) : ndims(ndims), dims(dims), c(c), t(t), u(u), v(v) {

    }

    // Create WaveOrthotope from a stream
    WaveOrthotope(std::istream &&s): ndims(try_read_bytes<decltype(ndims)>(s)), dims(ndims) {

        // Read in the size of each dimension and store in dims
        try_read_bytes(s, dims.data(), dims.size());

        // c = try_read_bytes<decltype(c)>(s);
        // t = try_read_bytes<decltype(t)>(s);

        try_read_bytes(s, &c);
        try_read_bytes(s, &t);

        try_read_bytes(s, u.data(), u.size());
        try_read_bytes(s, v.data(), v.size());

        // TODO--TEMPORARY
        rows = dims[0];
        cols = dims[1];

    }

    // // Create WaveOrthotope from a stream
    // WaveOrthotope(std::istream &&s): ndims(try_read_bytes<decltype(ndims)>(s)),
    //                                 dims(try_read_bytes<decltype(dims)>(s)),
    //                                 c(try_read_bytes<decltype(c)>(s)),
    //                                 t(try_read_bytes<decltype(t)>(s)),
    //                                 u(dims),
    //                                 v(dims) {

    //     // TODO--will probably need to initialize vectors here
    //     // look at lines 102-110 in MountainRange.hpp

    // }



public:

    void write(const char *filename) const {
        // TODO
    }

    // Construct WaveOrthotope as an empty 2D array 
    WaveOrthotope(auto rows, auto cols, auto damping_coefficient) : rows(rows), cols(cols), c(damping_coefficient), t(0), ndims(2) {
    
        u.resize(rows * cols);
        v.resize(rows * cols);

        dims.resize(2);
        dims[0] = rows;
        dims[1] = cols;
    }

    // Construct WaveOrthotope from a file
    WaveOrthotope(const char *filename) try : WaveOrthotope(std::ifstream(filename)) {
                                        } catch (const std::ios_base::failure &e) {
                                            std::cerr << "Error: input stream error, " << e.what() << std::endl;
                                            throw;
                                        } catch (const std::filesystem::filesystem_error &e) {
                                            std::cerr << "Error: file system error, " << e.what() << std::endl;
                                            throw;
                                        }




    auto &displacement(auto i, auto j) { return u[i*cols+j]; }
    auto &velocity(    auto i, auto j) { return v[i*cols+j]; }

    auto sim_time() const { return t; }

    double energy() { // optional, to be used in solve
        double E = 0;

        // Dynamic energy
        for (int i = 1; i < rows - 1; i++) {
            for (int j = 1; j < cols - 1; j++) {
                E += std::pow(v[index(i, j)], 2) / 2;
            }
        }

        // Potential energy, y axis
        for (int i = 0; i < rows - 1; i++) {
            for (int j = 1; j < cols - 1; j++) {
                E += std::pow(u[index(i, j)] - u[index(i + 1, j)], 2) / 4;
            }
        }

        // Potential energy, x axis
        for (int i = 1; i < rows - 1; i++) {
            for (int j = 0; j < cols - 1; j++) {
                E += std::pow(u[index(i, j)] - u[index(i, j + 1)], 2) / 4;
            }
        }
        
        return E;
    }

    // TODO--changed from double to void
    void step(double dt) { // optional, to be used in solve
        double L;

        for (int i = 1; i < rows - 1; i++) {
            for (int j = 1; j < cols - 1; j++) {
                L = (u[index(i, j - 1)] + u[index(i, j + 1)] + u[index(i - 1, j)] + u[index(i + 1, j)]) / 2 - 2 * u[index(i, j)];
                
                v[index(i, j)] = (1 - dt * c) * v[index(i, j)] + dt * L;
            }
        }

        for (int i = 1; i < rows - 1; i++) {
            for (int j = 1; j < cols - 1; j++) {
                u[index(i, j)] = u[index(i, j)] + dt * v[index(i, j)];
            }
        }
    }

    // TODO--changed from double to void
    void solve() {
        double dt = 0.01;

        while (energy() / ((rows - 2) * (cols - 2)) >= 0.001) {   // Average energy per interior cell 
            t += dt;
            step(dt);
        }


    }

protected:
    const size_type ndims;      // Number of dimensions
    std::vector<size_type> dims;    // Size of each dimension in u and v
    size_type rows, cols;  // size  // TODO--was const
    val_type c;           // damping coefficient    // TODO--was const
    val_type t;                 // simulation time
    std::vector<val_type> u, v; // displacement and velocity; size is rows*cols

private:
    int index(int i, int j) {
        return i * cols + j;
    }
};