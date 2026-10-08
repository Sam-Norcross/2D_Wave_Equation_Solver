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



auto step(auto &u, auto &v, auto c, auto dt) {
    auto m = u.size(), n = u.front().size();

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
    
    while (energy(u, v, E_floor) > E_floor) {
        step(u, v, c, dt);
        t += dt;
    }

    // Print simulation time and exit
    std::cout << t << std::endl;
    return 0;
}

