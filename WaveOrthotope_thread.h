#include <iostream>
#include <vector>
#include <cmath>
#include <charconv>
#include <cstring>
#include <fstream>
#include <filesystem>
#include <format>
#include "binary_io.hpp"
#include <thread>
#include <barrier>
#include <atomic>
#include "WaveOrthotope.h"
#pragma once



auto threadpool(auto num_threads, auto F) {
    std::vector<std::jthread> threads;
    threads.reserve(num_threads);
    for (auto thread_id = 0; thread_id < num_threads; thread_id++) {
        threads.emplace_back([F, thread_id]() {
            while(F(thread_id));
        });
    }

    return threads;
}



class WaveOrthotope_thread : public WaveOrthotope {
private:
    bool continue_iter;
    const size_type nthreads;
    std::barrier<> energy_barrier, step_barrier;
    std::vector<std::jthread> energy_threads, step_threads;
    val_type iter_dt;
    std::atomic<val_type> energy_add;

public:
    WaveOrthotope_thread(auto &&...args) : WaveOrthotope(args...),
        continue_iter{true},
        // iter_dt(0.01),

        nthreads{[]{
            size_type num_threads = 1;
            auto nthreads_str = std::getenv("SOLVER_NUM_THREADS");
            if (nthreads_str != nullptr) std::from_chars(nthreads_str, nthreads_str+std::strlen(nthreads_str), num_threads);            
            return num_threads;
        }()},

        energy_barrier(nthreads + 1),
        step_barrier(nthreads + 1),

        energy_threads(threadpool(nthreads,
            [this](auto id) {
                energy_barrier.arrive_and_wait();
                if (!continue_iter) {
                    return false;
                }

                // Divide the grid among different threads to divide work
                auto [first, last] = wo::divide_cells(rows, nthreads, id);

                // std::cout << "AAA: " << first << ", " << last << std::endl;

                if (id == 0) {
                    first = 1;  // Exclude the 0 index  //TODO--handle this in divide_cells?
                }
                if (id == nthreads - 1) {
                    last -= 1;
                }

                // std::cout << "BBB: " << first << ", " << last << std::endl;



                // energy() algorithm
                val_type E = 0;

                // Dynamic energy
                for (int i = first; i <= last; i++) {
                    for (int j = 1; j < cols - 1; j++) {
                        E += std::pow(v[i * cols + j], 2) / 2;
                    }
                }

                // // Potential energy
                // for (int j = first; j <= last; j++) {    // i = 0 case
                //     E += std::pow(u[j] - u[cols + j], 2) / 4;
                // }

                // for (int i = first; i <= last; i++) {    // j = 0 case
                //     E += std::pow(u[i * cols] - u[i * cols + 1], 2) / 4;
                // }

                // for (int i = first; i <= last; i++) {            
                //     for (int j = 1; j < cols - 1; j++) {
                //         E += (std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) + std::pow(u[i * cols + j] - u[i * cols + j + 1], 2)) / 4;
                //     }
                // }

                // Potential energy, y axis
                for (int i = first - 1; i <= last; i++) {
                    for (int j = 1; j < cols - 1; j++) {
                        E += std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) / 4;
                    }
                }

                // Potential energy, x axis
                for (int i = first; i <= last; i++) {
                    for (int j = 0; j < cols - 1; j++) {
                        E += std::pow(u[i * cols + j] - u[i * cols + j + 1], 2) / 4;
                    }
                }

                energy_add += E;

                energy_barrier.arrive_and_wait();
                
                return true;
            }
        )),

        step_threads(threadpool(nthreads,
            [this](auto id) {
                step_barrier.arrive_and_wait();
                if (!continue_iter) {
                    return false;
                }

                // Divide the grid among different threads to divide work
                auto [first, last] = wo::divide_cells(rows, nthreads, id);
                if (id == 0) {
                    first = 1;  // Exclude the 0 index  //TODO--handle this in divide_cells?
                }
                if (id == nthreads - 1) {
                    last -= 1;
                }



                // step() algorithm
                val_type L;
                for (int i = first; i <= last; i++) {
                    for (int j = 1; j < cols - 1; j++) {
                        L = (u[i * cols + j - 1] + u[i * cols + j + 1] + u[(i - 1) * cols + j] + u[(i + 1) * cols + j]) / 2 - 2 * u[i * cols + j];
                        v[i * cols + j] = (1 - iter_dt * c) * v[i * cols + j] + iter_dt * L;
                    }
                }

                step_barrier.arrive_and_wait(); // Wait for v to be fully updated before continuing

                for (int i = first; i <= last; i++) {
                    for (int j = 1; j < cols - 1; j++) {
                        u[i * cols + j] = u[i * cols + j] + iter_dt * v[i * cols + j];
                    }
                }

                step_barrier.arrive_and_wait();

                return true;
            }
        ))
        
    {}

    ~WaveOrthotope_thread() {
        continue_iter = false;
        energy_barrier.arrive_and_wait();
        step_barrier.arrive_and_wait();
    }

    // double energy(auto E_floor) {
    //     double E = 0;
    //     auto num_interior_cells = ((rows - 2) * (cols - 2));

    //     // Dynamic energy
    //     #pragma omp parallel for reduction(+:E)
    //     for (int i = 1; i < rows - 1; i++) {
    //         for (int j = 1; j < cols - 1; j++) {
    //             E += std::pow(v[i * cols + j], 2) / 2;
    //         }
    //     }

    //     if (E / num_interior_cells >= E_floor) return E;



    //     // Potential energy
    //     #pragma omp parallel for reduction(+:E)
    //     for (int j = 1; j < cols - 1; j++) {    // i = 0 case
    //         E += std::pow(u[j] - u[cols + j], 2) / 4;
    //     }

    //     if (E  / num_interior_cells >= E_floor) return E;

    //     #pragma omp parallel for reduction(+:E)
    //     for (int i = 1; i < rows - 1; i++) {    // j = 0 case
    //         E += std::pow(u[i * cols] - u[i * cols + 1], 2) / 4;
    //     }

    //     if (E  / num_interior_cells >= E_floor) return E;

    //     #pragma omp parallel for reduction(+:E)
    //     for (int i = 1; i < rows - 1; i++) {            
    //         for (int j = 1; j < cols - 1; j++) {
    //             E += (std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) + std::pow(u[i * cols + j] - u[i * cols + j + 1], 2)) / 4;
    //         }
    //     }

        


    //     // // Potential energy, y axis
    //     // #pragma omp parallel for reduction(+:E)
    //     // for (int i = 0; i < rows - 1; i++) {
    //     //     for (int j = 1; j < cols - 1; j++) {
    //     //         E += std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) / 4;
    //     //     }
    //     // }

    //     // if (E / num_interior_cells >= E_floor) return E;

    //     // // Potential energy, x axis
    //     // #pragma omp parallel for reduction(+:E)
    //     // for (int i = 1; i < rows - 1; i++) {
    //     //     for (int j = 0; j < cols - 1; j++) {
    //     //         E += std::pow(u[i * cols + j] - u[i * cols + j + 1], 2) / 4;
    //     //     }
    //     // }
        
    //     return E;
    // }

    // double energy() {
    //     double E = 0;

    //     // Dynamic energy
    //     #pragma omp parallel for reduction(+:E)
    //     for (int i = 1; i < rows - 1; i++) {
    //         for (int j = 1; j < cols - 1; j++) {
    //             E += std::pow(v[i * cols + j], 2) / 2;
    //         }
    //     }

    //     // Potential energy
    //     #pragma omp parallel for reduction(+:E)
    //     for (int j = 1; j < cols - 1; j++) {    // i = 0 case
    //         E += std::pow(u[j] - u[cols + j], 2) / 4;
    //     }

    //     #pragma omp parallel for reduction(+:E)
    //     for (int i = 1; i < rows - 1; i++) {    // j = 0 case
    //         E += std::pow(u[i * cols] - u[i * cols + 1], 2) / 4;
    //     }

    //     #pragma omp parallel for reduction(+:E)
    //     for (int i = 1; i < rows - 1; i++) {            
    //         for (int j = 1; j < cols - 1; j++) {
    //             E += (std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) + std::pow(u[i * cols + j] - u[i * cols + j + 1], 2)) / 4;
    //         }
    //     }

    //     return E;
    // }

    double energy(val_type E_floor) override {
        energy_add = 0;

        energy_barrier.arrive_and_wait();

        energy_barrier.arrive_and_wait();

        return energy_add;
    }

    // void step(double dt) {
    //     double L;

    //     #pragma omp parallel for
    //     for (int i = 1; i < rows - 1; i++) {
    //         for (int j = 1; j < cols - 1; j++) {
    //             L = (u[i * cols + j - 1] + u[i * cols + j + 1] + u[(i - 1) * cols + j] + u[(i + 1) * cols + j]) / 2 - 2 * u[i * cols + j];
                
    //             v[i * cols + j] = (1 - dt * c) * v[i * cols + j] + dt * L;
    //         }
    //     }

    //     #pragma omp parallel for
    //     for (int i = 1; i < rows - 1; i++) {
    //         for (int j = 1; j < cols - 1; j++) {
    //             u[i * cols + j] = u[i * cols + j] + dt * v[i * cols + j];
    //         }
    //     }
    // }

    void step(double dt) override {

        // std::cout << "\n\nstep()" << std::endl;
        // std::cout << t << std::endl;
        // std::cout << rows << std::endl;
        // display();
        // std::cout << std::endl << std::endl;

        iter_dt = dt;

        step_barrier.arrive_and_wait();

        step_barrier.arrive_and_wait();

        step_barrier.arrive_and_wait();

    }

    // void solve() {
    //     // Read checkpoint interval
    //     val_type checkpoint_interval = 0;
    //     auto INTVL = std::getenv("INTVL");

    //     if (INTVL != nullptr) {
    //         std::from_chars(INTVL, INTVL+std::strlen(INTVL), checkpoint_interval);
    //     }

    //     double dt = 0.01;

    //     auto avg_energy_floor = 0.001;

    //     while (energy(avg_energy_floor) / ((rows - 2) * (cols - 2)) >= avg_energy_floor) {   // Average energy per interior cell

    //         std::cout << "ENERGY: " << energy(avg_energy_floor) << std::endl;

    //         t += dt;
    //         step(dt);

    //         if (checkpoint_interval > 0 && fmod(t + 0.002, checkpoint_interval) < 0.004) {
    //             auto checkpoint_filename = std::format("chk-{:07.2f}.wo", t);
    //             write(checkpoint_filename.c_str());
    //         }
    //     }


    // }
};