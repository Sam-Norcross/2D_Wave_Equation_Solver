#include <iostream>
#include <vector>
#include <cmath>
#include <charconv>
#include <cstring>
#include <fstream>
#include <filesystem>
#include <format>
#include "binary_io.hpp"
#pragma once

// Utility functions for use in this and other WaveOrthotope-derived classes
namespace wo {

    // Divides a grid of size "size" into "threads" chunks. Returns the start and end indices for the "division-th" subdivision
    // "division" starts at 0
    auto divide_cells(auto size, auto threads, auto division) {
        auto width = size / threads;
        auto extra_cells = size % threads;

        auto first_ind = -1;
        auto last_ind = -1;

        if (division < extra_cells) {
            first_ind = (width + 1) * division;
            last_ind = first_ind + width;
        }
        else {
            first_ind = (width + 1) * extra_cells + width * (division - extra_cells);
            last_ind = first_ind + width - 1;   // "- 1" ensures that last_ind itself is a valid index in the array chunk
        }

        return std::array{first_ind, last_ind}; // This range is inclusive: [first_ind, last_ind]
    }
}

class WaveOrthotope {
public:
    using size_type = size_t;
    using val_type = double;


private:
    // Basic WaveOrthotope constructor
    WaveOrthotope(auto ndims, auto dims, auto c, auto t, const auto& u, const auto& v) : ndims(ndims), dims(dims), c(c), t(t), u(u), v(v) {

    }

    // Create WaveOrthotope from a stream
    WaveOrthotope(std::istream &&s): ndims(try_read_bytes<decltype(ndims)>(s)), dims(ndims) {

        // Read in the size of each dimension and store in dims
        try_read_bytes(s, dims.data(), dims.size());

        try_read_bytes(s, &c);
        try_read_bytes(s, &t);

        val_type num_cells = 1;
        for (auto dim : dims) {
            num_cells *= dim;
        }

        u.resize(num_cells);
        v.resize(num_cells);

        try_read_bytes(s, u.data(), u.size());
        try_read_bytes(s, v.data(), v.size());

        rows = dims[0];
        cols = dims[1];

    }

public:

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
                                            std::cerr << "Could not read from file." << std::endl;
                                            throw;
                                        } catch (const std::filesystem::filesystem_error &e) {
                                            std::cerr << "Error: file system error, " << e.what() << std::endl;
                                            std::cerr << "Could not read from file." << std::endl;
                                            throw;
                                        }

    // Write WaveOrthotope object to a file
    void write(const char *filename) const {
        auto f = std::ofstream(filename);

        try {
            try_write_bytes(f, &ndims);

            try_write_bytes(f, dims.data(), dims.size());

            try_write_bytes(f, &c);
            try_write_bytes(f, &t);

            try_write_bytes(f, u.data(), u.size());
            try_write_bytes(f, v.data(), v.size());

        } catch (const std::filesystem::filesystem_error &e) {
            std::cerr << "Error: file system error, " << e.what() << std::endl;
            std::cerr << "Could not write to file." << std::endl;
            throw;
        } catch (const std::ios_base::failure &e) {
            std::cerr << "Error: input stream error, " << e.what() << std::endl;
            std::cerr << "Could not write to file." << std::endl;
            throw;
        } 
    }


    auto &displacement(auto i, auto j) { return u[i*cols+j]; }
    auto &velocity(    auto i, auto j) { return v[i*cols+j]; }

    auto sim_time() const { return t; }

    virtual double energy(val_type E_floor) {
        double E = 0;
        auto num_interior_cells = ((rows - 2) * (cols - 2));

        // Dynamic energy
        #pragma omp parallel for reduction(+:E)
        for (int i = 1; i < rows - 1; i++) {
            for (int j = 1; j < cols - 1; j++) {
                E += std::pow(v[i * cols + j], 2) / 2;
            }
        }

        if (E / num_interior_cells >= E_floor) return E;



        // Potential energy
        #pragma omp parallel for reduction(+:E)
        for (int j = 1; j < cols - 1; j++) {    // i = 0 case
            E += std::pow(u[j] - u[cols + j], 2) / 4;
        }

        if (E  / num_interior_cells >= E_floor) return E;

        #pragma omp parallel for reduction(+:E)
        for (int i = 1; i < rows - 1; i++) {    // j = 0 case
            E += std::pow(u[i * cols] - u[i * cols + 1], 2) / 4;
        }

        if (E  / num_interior_cells >= E_floor) return E;

        #pragma omp parallel for reduction(+:E)
        for (int i = 1; i < rows - 1; i++) {            
            for (int j = 1; j < cols - 1; j++) {
                E += (std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) + std::pow(u[i * cols + j] - u[i * cols + j + 1], 2)) / 4;
            }
        }

        


        // // Potential energy, y axis
        // #pragma omp parallel for reduction(+:E)
        // for (int i = 0; i < rows - 1; i++) {
        //     for (int j = 1; j < cols - 1; j++) {
        //         E += std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) / 4;
        //     }
        // }

        // if (E / num_interior_cells >= E_floor) return E;

        // // Potential energy, x axis
        // #pragma omp parallel for reduction(+:E)
        // for (int i = 1; i < rows - 1; i++) {
        //     for (int j = 0; j < cols - 1; j++) {
        //         E += std::pow(u[i * cols + j] - u[i * cols + j + 1], 2) / 4;
        //     }
        // }
        
        return E;
    }

    // TODO--changed from double to void
    virtual void step(double dt) {
        double L;

        #pragma omp parallel for
        for (int i = 1; i < rows - 1; i++) {
            for (int j = 1; j < cols - 1; j++) {
                L = (u[i * cols + j - 1] + u[i * cols + j + 1] + u[(i - 1) * cols + j] + u[(i + 1) * cols + j]) / 2 - 2 * u[i * cols + j];
                
                v[i * cols + j] = (1 - dt * c) * v[i * cols + j] + dt * L;
            }
        }

        #pragma omp parallel for
        for (int i = 1; i < rows - 1; i++) {
            for (int j = 1; j < cols - 1; j++) {
                u[i * cols + j] = u[i * cols + j] + dt * v[i * cols + j];
            }
        }
    }

    // TODO--changed from double to void
    void solve() {
        // Read checkpoint interval
        val_type checkpoint_interval = 0;
        auto INTVL = std::getenv("INTVL");

        if (INTVL != nullptr) {
            std::from_chars(INTVL, INTVL+std::strlen(INTVL), checkpoint_interval);
        }

        double dt = 0.01;

        auto avg_energy_floor = 0.001;
        while (energy(avg_energy_floor) / ((rows - 2) * (cols - 2)) >= avg_energy_floor) {   // Average energy per interior cell
            
            // std::cout << "ENERGY: " << energy(avg_energy_floor) << std::endl;   // Issue is with energy()--u and v are being updated correctly
            // std::cout << "u[4][4]: " << u[4 * cols + 4] << std::endl;

            // thread
            // ENERGY: 0.096
            // ENERGY: 0.095523
            // ENERGY: 0.0950484
            // ENERGY: 0.0945761
            // ENERGY: 0.0941063
            // Changes w/ thread number (this was 1)

            // omp
            // ENERGY: 0.096
            // ENERGY: 0.0955206
            // ENERGY: 0.0950388
            // ENERGY: 0.0945547
            // ENERGY: 0.0940684


            // thread (n = 1)
            // u[4][4]: 0
            // u[4][4]: 0.000546353
            // u[4][4]: 0.00109134
            // u[4][4]: 0.00163497
            // u[4][4]: 0.00217723

            
            t += dt;
            step(dt);

            if (checkpoint_interval > 0 && fmod(t + 0.002, checkpoint_interval) < 0.004) {
                auto checkpoint_filename = std::format("chk-{:07.2f}.wo", t);
                write(checkpoint_filename.c_str());
            }
        }


    }

    // For testing purposes
    void display() {
        std::cout << "ndims = " << ndims << std::endl;

        std::cout << "dims = [";
        for (auto dim : dims) {
            std::cout << " " << dim;
        }
        std::cout << " ]" << std::endl;

        std::cout << "c = " << c << std::endl;
        std::cout << "t = " << t << std::endl;

        std::cout << "length of u: " << u.size() << std::endl;
        std::cout << "length of v: " << v.size() << std::endl;

        std::cout << "u:\n[";
        for (int i = 0; i < dims[0]; i++) {
            for (int j = 0; j < dims[0]; j++) {
                std::cout << u[i * cols + j] << " ";
            }
            std::cout << std::endl;
        }
        std::cout << "]" << std::endl;

        std::cout << "v:\n[";
        for (int i = 0; i < dims[0]; i++) {
            for (int j = 0; j < dims[0]; j++) {
                std::cout << v[i * cols + j] << " ";
            }
            std::cout << std::endl;
        }
        std::cout << "]" << std::endl;
        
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