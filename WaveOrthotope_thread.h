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
    val_type energy_floor;

public:
    WaveOrthotope_thread(auto &&...args) : WaveOrthotope(args...),
        continue_iter{true},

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

                if (id == 0) {
                    first = 1;  // Exclude the 0 index
                }
                if (id == nthreads - 1) {
                    last -= 1;
                }

                // energy() algorithm
                val_type E = 0;

                // Dynamic energy
                if (energy_add <= energy_floor) {
                    for (int i = first; i <= last; i++) {
                        for (int j = 1; j < cols - 1; j++) {
                            E += std::pow(v[i * cols + j], 2) / 2;
                        }
                    }
                }
                
                if (energy_add + E <= energy_floor) {
                    auto first_potential = first;   // This prevents the y-axis loop from overlapping ranges with other threads
                    if (id == 0) {
                        first_potential = 0;
                    }

                    // Potential energy, y axis
                    for (int i = first_potential; i <= last; i++) {
                        for (int j = 1; j < cols - 1; j++) {
                            E += std::pow(u[i * cols + j] - u[(i + 1) * cols + j], 2) / 4;
                        }
                    }
                }

                if (energy_add < energy_floor) {
                    // Potential energy, x axis
                    for (int i = first; i <= last; i++) {
                        for (int j = 0; j < cols - 1; j++) {
                            E += std::pow(u[i * cols + j] - u[i * cols + j + 1], 2) / 4;
                        }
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
                    first = 1;  // Exclude the 0 index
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

    double energy(val_type E_floor) override {
        energy_add = 0;
        energy_floor = E_floor * ((rows - 2) * (cols - 2));

        energy_barrier.arrive_and_wait();

        energy_barrier.arrive_and_wait();

        return energy_add;
    }


    void step(double dt) override {

        iter_dt = dt;

        step_barrier.arrive_and_wait();

        step_barrier.arrive_and_wait();

        step_barrier.arrive_and_wait();

    }

};