// #include <iostream>
// #include <vector>
// #include <cmath>
// #include <charconv>
// #include <cstring>
// #include <fstream>
// #include <filesystem>
// #include <format>
// #include "binary_io.hpp"
#include <mpl/mpl.hpp>
#include "WaveOrthotope.h"
#pragma once



namespace {
    // Read an element of type T from a certain offset (in bytes) in an mpl::file
    template <class T>
    T read_at_all(auto &f, auto offset) {
        std::remove_const_t<T> ret;
        f.read_at_all(offset, ret);
        return ret;
    }
}



class WaveOrthotope_MPI : public WaveOrthotope {
private:
    // bool continue_iter;
    // const size_type nthreads;
    // std::barrier<> energy_barrier, step_barrier;
    // std::vector<std::jthread> energy_threads, step_threads;
    // val_type iter_dt;
    // std::atomic<val_type> energy_add;
    // val_type energy_floor;

    static mpl::communicator comm_world;
    static const int comm_rank;
    static const int comm_size;
    size_type header_size;
    size_type total_cells;

    auto cell_range() const {
        // return wo::divide_cells(rows, comm_size, comm_rank);

        auto [first, last] = wo::divide_cells(rows, comm_size, comm_rank);

        // TODO--check that this works with multiple processes
        // i * cols + j
        first *= cols;
        last = (last + 1) * cols;

        return std::array{first, last};
    }


    // WaveOrthotope(auto ndims, auto dims, auto c, auto t, const auto& u, const auto& v)
    WaveOrthotope_MPI(mpl::file &&f) : WaveOrthotope(read_at_all<decltype(ndims)>(f, 0)) {
        auto offset = sizeof(ndims);

        // Read dims, a vector of length ndims containing the dimensions of the grid
        dims.resize(ndims);
        auto layout_dims = mpl::vector_layout<size_type>(ndims);
        f.read_at_all(offset, dims.data(), layout_dims);
        offset += sizeof(size_type) * ndims;

        rows = dims[0];
        cols = dims[1];

        c = read_at_all<decltype(c)>(f, offset);
        offset += sizeof(c);
        t = read_at_all<decltype(t)>(f, offset);
        offset += sizeof(t);

        header_size = offset;


        // Calculate total number of cells in the grid
        total_cells = 1;
        for (auto dim : dims) {
            total_cells *= dim;
        }

        auto [first, last] = cell_range();

        // Add offset for halos
        if (first > 0) {
            first -= cols;
        }
        if (last < rows * cols) {
            last += cols;
        }

        // Number of cells in the grid section that is being read into u and v
        auto num_cells = last - first;
        auto cell_offset = first * sizeof(val_type);
        offset += cell_offset;


        u.resize(num_cells);
        v.resize(num_cells);

        // std::cout << "\n\nAAA" << std::endl;
        // std::cout << total_cells << ", " << num_cells << std::endl;
        // std::cout << first << ", " << last << std::endl;
        // std::cout << u.size() << std::endl;

        

        // Read u
        auto layout_grid = mpl::vector_layout<val_type>(num_cells);
        f.read_at(offset, u.data(), layout_grid);
        offset += sizeof(val_type) * total_cells;


        // Read v
        f.read_at(offset, v.data(), layout_grid);


        // // TEST: print u and v
        // std::cout << "\nu:" << std::endl;
        // int count = 1;
        // for (auto i : u) {
        //     std::cout << i << ", ";

        //     if (count % 10 == 0) {
        //         std::cout << std::endl;
        //     }
        //     count += 1;
        // }
        // std::cout << "\nEND u" << std::endl;

        // std::cout << "\nv:" << std::endl;
        // count = 1;
        // for (auto i : v) {
        //     std::cout << i << ", ";

        //     if (count % 10 == 0) {
        //         std::cout << std::endl;
        //     }
        //     count += 1;
        // }
        // std::cout << "\nEND v" << std::endl;
                                        
    }

public:

    WaveOrthotope_MPI(const char *filename) try: WaveOrthotope_MPI(mpl::file(comm_world, filename,
                                                                 mpl::file::access_mode::read_only)) {
                                           } catch (const mpl::io_failure &e) {
                                                std::cerr << "Error: input stream error, " << e.what() << std::endl;
                                                std::cerr << "Could not read from file." << std::endl;
                                                throw;
                                           }

    void write(const char *filename) const {
        auto f = mpl::file(comm_world, filename, mpl::file::access_mode::create|mpl::file::access_mode::write_only);

        // Write header
        f.write_all(ndims);
        auto layout_dims = mpl::vector_layout<size_type>(ndims);
        f.write_all(dims.data(), layout_dims);
        f.write_all(c);
        f.write_all(t);

        // Write u and v
        auto [first, last] = cell_range();
        auto num_cells = last - first;  // Already adjusted to include the column sizes
        auto cell_offset = first * sizeof(val_type);
        
        // Account for halos
        auto halo_offset = 0;
        if (first > 0) {
            halo_offset += cols;
        }

        // std::cout << "WRITE: " << first << ", " << last << "--START: " << header_size + cell_offset << " SIZE: " << num_cells * sizeof(val_type) << " u.size(): " << u.size() << std::endl;

        // Read u
        auto layout_grid = mpl::vector_layout<val_type>(num_cells);
        f.write_at(header_size + cell_offset, u.data() + halo_offset, layout_grid);

        // Read v
        f.write_at(header_size + sizeof(val_type) * total_cells + cell_offset, v.data() + halo_offset, layout_grid);

    }

    double energy(val_type E_floor) override {
  
        return 0;
    }


    void step(double dt) override {

    }

    // void display() {    // TESTING ONLY
    //     std::cout << "\nu:" << std::endl;
    //     int count = 1;
    //     for (auto i : u) {
    //         std::cout << i << ", ";

    //         if (count % 10 == 0) {
    //             std::cout << std::endl;
    //         }
    //         count += 1;
    //     }
    //     std::cout << "\nEND u" << std::endl;
    // }

};

// Initialize static MPI-related members
mpl::communicator WaveOrthotope_MPI::comm_world = mpl::environment::comm_world();
const int WaveOrthotope_MPI::comm_rank = mpl::environment::comm_world().rank();
const int WaveOrthotope_MPI::comm_size = mpl::environment::comm_world().size();