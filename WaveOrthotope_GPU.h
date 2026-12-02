#include "WaveOrthotope.h"
#include <algorithm>
#include <numeric>
#include <execution>
#include "cartesian_product.hpp"
#pragma once

auto range_2d(size_t first_x, size_t last_x, size_t first_y, size_t last_y) {
    auto range = std::views::cartesian_product(std::views::iota(first_x, last_x),
                                               std::views::iota(first_y, last_y));
    return std::array{range.begin(), range.end()};
}

class WaveOrthotope_GPU : public WaveOrthotope {
public:
    using WaveOrthotope::WaveOrthotope;

    double energy(val_type E_floor) override {

        double E = 0;
        auto num_interior_cells = ((rows - 2) * (cols - 2));

        // Dynamic energy
        auto [first, last] = range_2d(1, rows - 1, 1, cols - 1);
        E += std::transform_reduce(std::execution::par_unseq,
              /* iteration range */ first, last,
              /* initial value   */ E,
              /* reduce          */ std::plus<>(),
              /* transform       */ [cols=cols, v=v.data()](auto ij){
                                        auto [i, j] = ij;
                                        return std::pow(v[i*cols+j], 2);
                                    });

        E /= 2; // Account for the "/ 2" in the dynamic energy calculation


        if (E /  num_interior_cells >= E_floor) return E;

        auto [first2, last2] = range_2d(0, rows - 1, 1, cols - 1);
        E += std::transform_reduce(std::execution::par_unseq,
              /* iteration range */ first2, last2,
              /* initial value   */ val_type{0},
              /* reduce          */ std::plus<>(),
              /* transform       */ [cols=cols, u=u.data()](auto ij){
                                        auto [i, j] = ij;
                                        return std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) / 4;
                                    });

        if (E / num_interior_cells >= E_floor) return E;

        auto [first3, last3] = range_2d(1, rows - 1, 0, cols - 1);
        E += std::transform_reduce(std::execution::par_unseq,
              /* iteration range */ first3, last3,
              /* initial value   */ val_type{0},
              /* reduce          */ std::plus<>(),
              /* transform       */ [cols=cols, u=u.data()](auto ij){
                                        auto [i, j] = ij;
                                        return std::pow(u[i * cols + j] - u[i * cols + j + 1], 2) / 4;
                                    });
        
        return E;
    }


    void step(double dt) override {

        auto [first, last] = range_2d(1, rows - 1, 1, cols - 1);
        std::for_each(std::execution::par_unseq, first, last,
                        [cols=cols, dt=dt, c=c, u=u.data(), v=v.data()](auto ij){
                            auto [i, j] = ij;
                            double L = (u[i * cols + j - 1] + u[i * cols + j + 1] + u[(i - 1) * cols + j] + u[(i + 1) * cols + j]) / 2 - 2 * u[i * cols + j];
                
                            v[i * cols + j] = (1 - dt * c) * v[i * cols + j] + dt * L;
                        });

        std::for_each(std::execution::par_unseq, first, last,
                        [cols=cols, dt=dt, u=u.data(), v=v.data()](auto ij){
                            auto [i, j] = ij;
                            u[i * cols + j] = u[i * cols + j] + dt * v[i * cols + j];
                        });

    }

};