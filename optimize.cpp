#include <iostream>
#include <vector>
#include <span>
#include <cmath>



auto interior(auto &x) {
    return std::span(x.begin()+1, x.end()-1);
}



auto laplacian(const auto &x, auto i, auto j) {
    return (x[i][j-1] + x[i][j+1] + x[i-1][j] + x[i+1][j]) / 2 - 2 * x[i][j];
}



auto energy_floor(const auto& u) {
    return (u.size() - 2) * (u.front().size() - 2) * 0.001;
}



auto energy(const auto& u, const auto& v, auto E_floor) {
    double E{};
    auto m = u.size(), n = u.front().size();

    // Dynamic
    #pragma omp parallel for reduction(+:E)
    for (const auto& row: interior(v)) {
        for (auto v_ij: interior(row)) {
            E += std::pow(v_ij, 2) / 2;
        }
    }

    if (E > E_floor) return E;



    // Potential
    #pragma omp parallel for reduction(+:E)
    for (size_t i=1; i<m-1; i++) {
        for (size_t j=1; j<n-1; j++) {
            E += (std::pow(u[i][j]-u[i+1][j], 2) + std::pow(u[i][j]-u[i][j+1], 2)) / 4;
        }
    }

    if (E > E_floor) return E;

    #pragma omp parallel for reduction(+:E)
    for (size_t j=1; j<n-1; j++) {
        E += std::pow(u[0][j]-u[1][j], 2) / 4;    // i = 0 case
    }

    if (E > E_floor) return E;

    #pragma omp parallel for reduction(+:E)
    for (size_t i=1; i<m-1; i++) {
        E += std::pow(u[i][0]-u[i][1], 2) / 4;  // j = 0 case
    }

    


    return E;
}

auto energy(const auto& u, const auto& v) {
    double E{};
    auto m = u.size(), n = u.front().size();
    
    // This loop only calculate the energy over a quarter of the grid, which works, but is slower
    // m /= 2;
    // n /= 2;

    // // Dynamic
    // #pragma omp parallel for reduction(+:E)
    // for (size_t i = 1; i < m - 1; i++) {
    //     for (size_t j = 1; j < n - 1; j++) {
    //         E += std::pow(v[i][j], 2) * 2;
    //     }
    // }



    // // Dynamic
    #pragma omp parallel for reduction(+:E)
    for (const auto& row: interior(v)) {
        for (auto v_ij: interior(row)) {
            E += std::pow(v_ij, 2) / 2;
        }
    }

    // Potential
    #pragma omp parallel for reduction(+:E)
    for (size_t i=1; i<m-1; i++) {
        for (size_t j=1; j<n-1; j++) {
            E += (std::pow(u[i][j]-u[i+1][j], 2) + std::pow(u[i][j]-u[i][j+1], 2)) / 4;
        }
    }

    #pragma omp parallel for reduction(+:E)
    for (size_t j=1; j<n-1; j++) {
        E += std::pow(u[0][j]-u[1][j], 2) / 4;    // i = 0 case
    }

    #pragma omp parallel for reduction(+:E)
    for (size_t i=1; i<m-1; i++) {
        E += std::pow(u[i][0]-u[i][1], 2) / 4;  // j = 0 case
    }



    return E;
}



auto step(auto &u, auto &v, auto c, auto dt) {
    auto m = u.size(), n = u.front().size();

    // This loop works and reduces the number of loop iterations, but is slower
    // // Update v
    // #pragma omp parallel for
    // for (size_t i = 1; i < m / 2; i++) {
    //     for (size_t j = 1; j < n / 2; j++) {
    //         auto L = laplacian(u, i, j);
    //         auto val = (1 - dt * c) * v[i][j] + dt * L;
            
    //         v[i][j] = val;
    //         v[m - i - 1][j] = val;
    //         v[i][n - j - 1] = val;
    //         v[m - i - 1][n - j - 1] = val;
    //     }
    // }

    // Update v
    #pragma omp parallel for
    for (size_t i=1; i<m-1; i++) {
        for (size_t j=1; j<n-1; j++) {
            auto L = laplacian(u, i, j);
            v[i][j] = (1 - dt * c) * v[i][j] + dt * L;
        }
    }

    // Update u
    #pragma omp parallel for
    for (size_t i=1; i<m-1; i++) {
        for (size_t j=1; j<n-1; j++) {
            u[i][j] += dt * v[i][j];
        }
    }
}



int main() {
    // Simulation parameters
    const int rows = 800;
    const double c = 0.05,
                 dt = 0.01,
                 u0 = 1, v0 = 0;
    double t = 0;

    // Initialize u and v
    auto u = std::vector<std::vector<double>>(rows, std::vector<double>(rows));
    auto v = u;
    for (auto &row: interior(u)) std::fill(interior(row).begin(), interior(row).end(), u0);

    // Solve
    auto E_floor = energy_floor(u);

    auto E0 = energy(u, v); // Energy from the previous step

    step(u, v, c, dt);
    t += dt;
    auto E1 = energy(u, v);
    auto m0 = (E1 - E0) / dt;

    double d2E = -1;    // d^2 E / dt^2

    E0 = E1;
    auto E2 = E1;

    step(u, v, c, dt);
    t += dt;
    E1 = energy(u, v);

    while (d2E <= 0) {    // While E(t) is concave down, Newton's method can't be used to find the root--step normally at this stage
        step(u, v, c, dt);
        t += dt;

        E2 = energy(u, v);

        d2E = (E2 - 2 * E1 + E0) / std::pow(dt, 2);

        E0 = E1;
        E1 = E2;
    }

    // The next loop will only use E1 and E0, so E2 will be ignored
    E0 = E2;
    
    
    auto num_steps = 2;     // How many individual dt steps to take before checking the energy
    auto t_step = num_steps * dt;       // Size of the total step to take in t before checking the energy

    // This loop will run after the energy function becomes concave up. It will use Newton's method to estimate
    // where the energy will cross the threshold and avoid calculating the energy at every step
    while (num_steps > 1) {
        for (int i = 0; i < num_steps; i++) {
            step(u, v, c, dt);
        }
        t += t_step;

        auto E1 = energy(u, v);

        // Use Newton's method to estimate where the energy will reach the stopping threshold
        auto m = (E1 - E0) / t_step;
        auto t_root = t + (E_floor - E1) / m;

        // Calculate the step size to the estimated stopping time
        auto t_diff = t_root - t;   // t_step, but doesn't account for the fact that it needs to be an integer multiple of dt
        num_steps = std::trunc(t_diff / dt);
        t_step = num_steps * dt;

        E0 = E1;
    }

    while (energy(u, v, E_floor) > E_floor) {
        step(u, v, c, dt);
        t += dt;
    }


    // // 0.13s-0.14s alone
    // while (energy(u, v, E_floor) > E_floor) {
    //     step(u, v, c, dt);
    //     t += dt;
    // }

    // Print simulation time and exit
    std::cout << t << std::endl;
    return 0;
}

