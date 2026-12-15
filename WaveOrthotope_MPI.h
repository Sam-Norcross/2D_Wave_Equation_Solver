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
    static mpl::communicator comm_world;
    static const int comm_rank;
    static const int comm_size;
    size_type header_size;
    size_type total_cells;

    size_type first_raw;
    size_type last_raw;
    size_type first_ind;
    size_type last_ind;

    auto cell_range() const {
        auto [first, last] = wo::divide_cells(rows, comm_size, comm_rank);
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
        first_raw = first;
        last_raw = last;

        // Add offset for halos
        if (first > 0) {
            first -= 1;
        }
        if (last < rows - 1) {
            last += 1;
        }

        // Store row indices reflecting the size of u and v in each instance
        first_ind = 1;
        last_ind = last - first - 1;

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
                                        
    }

    void exchange_halos(auto &x) {

        auto prev_tag  = mpl::tag_t{0};
        auto next_tag = mpl::tag_t{1};

        auto halo_layout = mpl::vector_layout<val_type>(cols);
 
        // Exchange halo with previous process
        if (first_raw > 0) {
            // i * cols + j
            auto halo_row = x.data();  // The first row in x
            auto first_row = x.data() + cols; // The second row in x

            comm_world.sendrecv(first_row, halo_layout, comm_rank - 1, prev_tag,
                                halo_row, halo_layout, comm_rank - 1, next_tag);
        }

        // Exchange halo with next process
        if (last_raw < rows - 1) {
            auto last_row = x.data() + x.size() - 2 * cols; // The second-to-last row in x
            auto halo_row = x.data() + x.size() - cols;  // The last row in x

            comm_world.sendrecv(last_row, halo_layout, comm_rank + 1, next_tag,
                                halo_row, halo_layout, comm_rank + 1, prev_tag);
        }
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

        // Write u and v
        auto num_cells = (last_raw - first_raw + 1) * cols;
        auto cell_offset = first_raw * cols * sizeof(val_type);
        
        // Account for halos
        auto halo_offset = 0;
        if (first_raw > 0) {
            halo_offset += cols;
        }

        // Read u
        auto layout_grid = mpl::vector_layout<val_type>(num_cells);
        f.write_at(header_size + cell_offset, u.data() + halo_offset, layout_grid);

        // Read v
        f.write_at(header_size + sizeof(val_type) * total_cells + cell_offset, v.data() + halo_offset, layout_grid);

    } catch (const mpl::io_failure &e) {
        std::cerr << "MPL error: " << e.what() << std::endl;
        std::cerr << "Could not write to file." << std::endl;
        throw;
    }

    double energy(val_type E_floor) override {

        // energy() algorithm
        E_floor *= ((rows - 2) * (cols - 2));
        val_type E = 0;
        val_type global_E = 0;

        // Dynamic energy
        if (global_E + E < E_floor) {
            for (int i = first_ind; i <= last_ind; i++) {
                for (int j = 1; j < cols - 1; j++) {
                    E += std::pow(v[i * cols + j], 2) / 2;
                }
            }
        }
        
        if (global_E + E < E_floor) {
            auto first_potential = first_ind;   // This prevents the y-axis loop from overlapping ranges with other processes
            if (first_raw == 0) {
                first_potential = 0;
            }

            // Potential energy, y axis
            for (int i = first_potential; i <= last_ind; i++) {
                for (int j = 1; j < cols - 1; j++) {
                    E += std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) / 4;
                }
            }
        }

        if (global_E + E < E_floor) {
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

        for (int i = first_ind; i <= last_ind; i++) {
            for (int j = 1; j < cols - 1; j++) {
                L = (u[i * cols + j - 1] + u[i * cols + j + 1] + u[(i - 1) * cols + j] + u[(i + 1) * cols + j]) / 2 - 2 * u[i * cols + j];
                
                v[i * cols + j] = (1 - dt * c) * v[i * cols + j] + dt * L;
            }
        }

        exchange_halos(v);

        for (int i = first_ind; i <= last_ind; i++) {
            for (int j = 1; j < cols - 1; j++) {
                u[i * cols + j] = u[i * cols + j] + dt * v[i * cols + j];
            }
        }

        exchange_halos(u);

    }

};

// Initialize static MPI-related members
mpl::communicator WaveOrthotope_MPI::comm_world = mpl::environment::comm_world();
const int WaveOrthotope_MPI::comm_rank = mpl::environment::comm_world().rank();
const int WaveOrthotope_MPI::comm_size = mpl::environment::comm_world().size();