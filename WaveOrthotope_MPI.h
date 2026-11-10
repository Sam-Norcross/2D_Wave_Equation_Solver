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

        // // i * cols + j
        // first *= cols;
        // last = (last + 1) * cols;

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


        // Using old cell_range()
        // auto [first, last] = cell_range();

        // // Add offset for halos
        // if (first > 0) {
        //     first -= cols;

        //     std::cout << "\tHERE 1 comm_rank = " << comm_rank << std::endl;
        // }
        // if (last < total_cells) {
        //     std::cout << "\tHERE 2 comm_rank = " << comm_rank << std::endl;
        //     last += cols;
        // }

        // // Number of cells in the grid section that is being read into u and v
        // auto num_cells = last - first;
        // auto cell_offset = first * sizeof(val_type);
        // offset += cell_offset;





        auto [first, last] = cell_range();

        // Add offset for halos
        if (first > 0) {
            // first -= cols;
            first -= 1;
            // std::cout << "\tHERE 1 comm_rank = " << comm_rank << std::endl;
        }
        if (last < rows - 1) {
            // std::cout << "\tHERE 2 comm_rank = " << comm_rank << std::endl;
            // last += cols;
            last += 1;
        }

        // Number of cells in the grid section that is being read into u and v
        auto num_cells = (last - first + 1) * cols;
        auto cell_offset = first * cols * sizeof(val_type);
        offset += cell_offset;

        u.resize(num_cells);
        v.resize(num_cells);


        // Read u
        auto layout_grid = mpl::vector_layout<val_type>(num_cells);
        f.read_at(offset, u.data(), layout_grid);
        offset += sizeof(val_type) * total_cells;

        // Read v
        f.read_at(offset, v.data(), layout_grid);



        // TEST: dynamic energy
        // auto [first2, last2] = cell_range(); //wo::divide_cells(rows, comm_size, comm_rank);

        // if (comm_rank == 0) {
        //     first2 = 1;  // Exclude the 0 index
        // }
        // if (comm_rank == comm_size - 1) {
        //     last2 -= 1;
        // }

        // val_type E = 0;
        // for (int i = first2; i <= last2; i++) {
        //     for (int j = 1; j < cols - 1; j++) {
        //         E += std::pow(v[i * cols + j], 2) / 2;

        //         std::cout << "\t" << comm_rank << " " << E << " " << v[i * cols + j] << " (" << i << ", " << j << ") constructor" << std::endl;
        //     }
        // }
        




        // // TEST: print u and v
        // std::cout << "\n\n\nu:" << std::endl;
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
        // std::cout << "\nEND v\n\n" << std::endl;

        // std::cin >> E;
                                        
    }

    void exchange_halos(auto &x) {

        // std::cout << comm_rank << ": START exchange_halos()" << std::endl;

        auto [first, last] = cell_range();

        auto prev_tag  = mpl::tag_t{0};
        auto next_tag = mpl::tag_t{1};

        auto halo_layout = mpl::vector_layout<val_type>(cols);

        // std::cout << comm_rank << ": AAA exchange_halos()" << std::endl;
 
        // Exchange halo with previous process
        if (first > 0) {
            // i * cols + j
            auto halo_row = x.data();  // The first row in x
            auto first_row = x.data() + cols; // The second row in x

            // std::cout << comm_rank << ": BBB exchange_halos()" << std::endl;

            comm_world.sendrecv(first_row, halo_layout, comm_rank - 1, prev_tag,
                                halo_row, halo_layout, comm_rank - 1, next_tag);



            // comm_world.sendrecv(first_row, comm_rank - 1, prev_tag,
            //             halo_row, comm_rank - 1, next_tag);

            // sendrecv(const T &send_data,                         int destination, tag_t send_tag, T &recv_data,                         int source, tag_t recv_tag)
            // sendrecv(const T *send_data, const layout<T> &sendl, int destination, tag_t send_tag, T *recv_data, const layout<T> &recvl, int source, tag_t recv_tag)
        
        
            // std::cout << comm_rank << ": CCC exchange_halos()" << std::endl;
        }

        // std::cout << comm_rank << ": MIDDLE exchange_halos()" << std::endl;

        // Exchange halo with next process
        if (last < rows - 1) {//rows * cols) {
            auto last_row = x.data() + x.size() - 2 * cols; // The second-to-last row in x
            auto halo_row = x.data() + x.size() - cols;  // The last row in x

            comm_world.sendrecv(last_row, halo_layout, comm_rank + 1, next_tag,
                                halo_row, halo_layout, comm_rank + 1, prev_tag);
        }

        // std::cout << comm_rank << ": END exchange_halos()" << std::endl;
    }

public:

    WaveOrthotope_MPI(const char *filename) try: WaveOrthotope_MPI(mpl::file(comm_world, filename,
                                                                 mpl::file::access_mode::read_only)) {
                                           } catch (const mpl::io_failure &e) {
                                                std::cerr << "Error: input stream error, " << e.what() << std::endl;
                                                std::cerr << "Could not read from file." << std::endl;
                                                throw;
                                           }

    void write(const char *filename) const override try {

        auto f = mpl::file(comm_world, filename, mpl::file::access_mode::create|mpl::file::access_mode::write_only);

        // Write header
        f.write_all(ndims);
        auto layout_dims = mpl::vector_layout<size_type>(ndims);
        f.write_all(dims.data(), layout_dims);
        f.write_all(c);
        f.write_all(t);

        // OLD--uses old cell_range
        // // Write u and v
        // auto [first, last] = cell_range();
        // auto num_cells = last - first;  // Already adjusted to include the column sizes
        // auto cell_offset = first * sizeof(val_type);


        // Write u and v
        auto [first, last] = cell_range();
        auto num_cells = (last - first + 1) * cols;
        auto cell_offset = first * cols * sizeof(val_type);
        
        // Account for halos
        auto halo_offset = 0;
        if (first > 0) {
            halo_offset += cols;
        }

        // Read u
        auto layout_grid = mpl::vector_layout<val_type>(num_cells);
        f.write_at(header_size + cell_offset, u.data() + halo_offset, layout_grid);

        // Read v
        f.write_at(header_size + sizeof(val_type) * total_cells + cell_offset, v.data() + halo_offset, layout_grid);

    } catch (const mpl::io_failure &e) {
        std::cerr << "Error: MPL input error, " << e.what() << std::endl;
        std::cerr << "Could not write to file." << std::endl;
        throw;
    }

    double energy(val_type E_floor) override {
        // Divide the grid among different threads to divide work
        auto [first, last] = cell_range(); //wo::divide_cells(rows, comm_size, comm_rank);

        // Row indices reflecting the size of u and v in each instance
        auto first_ind = 0;
        auto last_ind = last - first;
        if (first == 0) {
            first_ind = 1;  // Exclude the 0 index
        }
        if (last == rows - 1) {
            last_ind -= 1;
        }
        //TODO--maybe move all of this ^^^ to the constructor and only do once?

        // energy() algorithm
        E_floor *= ((rows - 2) * (cols - 2));
        val_type E = 0;
        val_type global_E = 0;

        // Dynamic energy
        if (E < E_floor) { // TODO--could be global_E here and below?
            for (int i = first_ind; i <= last_ind; i++) {
                for (int j = 1; j < cols - 1; j++) {
                    E += std::pow(v[i * cols + j], 2) / 2;

                    // std::cout << "\t" << comm_rank << " " << E << " " << v[i * cols + j] << " (" << i << ", " << j << ")" << std::endl;
                }
            }
        }

        // std::cout << comm_rank << ": " << E << ", " << global_E << " (" << first_ind << ", " << last_ind << ")" << std::endl;
        // int bob;
        // std::cin >> bob;
        
        if (E < E_floor) {
            auto first_potential = first_ind;   // This prevents the y-axis loop from overlapping ranges with other processes
            if (comm_rank == 0) {
                first_potential = 0;
            }

            // Potential energy, y axis
            for (int i = first_potential; i <= last_ind; i++) {
                for (int j = 1; j < cols - 1; j++) {
                    E += std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) / 4;
                }
            }
        }

        if (E < E_floor) {
            // Potential energy, x axis
            for (int i = first_ind; i <= last_ind; i++) {
                for (int j = 0; j < cols - 1; j++) {
                    E += std::pow(u[i * cols + j] - u[i * cols + j + 1], 2) / 4;
                }
            }
        }
        
        comm_world.allreduce(std::plus<>(), E, global_E);

        return global_E;
    }


    void step(double dt) override {
        double L;

        // Divide the grid among different threads to divide work
        auto [first, last] = cell_range(); //wo::divide_cells(rows, comm_size, comm_rank);

        // Row indices reflecting the size of u and v in each instance
        auto first_ind = 0;
        auto last_ind = last - first;
        if (first == 0) {
            first_ind = 1;  // Exclude the 0 index
        }
        if (last == rows - 1) {
            last_ind -= 1;
        }

        for (int i = first_ind; i <= last_ind; i++) {
            for (int j = 1; j < cols - 1; j++) {
                L = (u[i * cols + j - 1] + u[i * cols + j + 1] + u[(i - 1) * cols + j] + u[(i + 1) * cols + j]) / 2 - 2 * u[i * cols + j];
                
                v[i * cols + j] = (1 - dt * c) * v[i * cols + j] + dt * L;
            }
        }

        exchange_halos(v);

        for (int i = 1; i <= last_ind; i++) {
            for (int j = 1; j < cols - 1; j++) {
                u[i * cols + j] = u[i * cols + j] + dt * v[i * cols + j];
            }
        }

        exchange_halos(u);
    }

    // TODO--last updates involved the bounds on the loops in energy() and step() (first_ind and last_ind)
    // the last run returned the right amount of time (0.88s), but the resulting u and v differ slightly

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