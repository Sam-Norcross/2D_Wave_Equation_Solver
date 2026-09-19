#include <iostream>
#include <vector>
#include <cmath>
#pragma once

class WaveOrthotope {
public:
    WaveOrthotope(auto rows, auto cols, auto damping_coefficient) : rows(rows), cols(cols), c(damping_coefficient), t(0) {
    
        u.resize(rows * cols);
        v.resize(rows * cols);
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
    const size_t rows, cols;  // size
    const double c;           // damping coefficient
    double t;                 // simulation time
    std::vector<double> u, v; // displacement and velocity; size is rows*cols

private:
    int index(int i, int j) {
        return i * cols + j;
    }
};