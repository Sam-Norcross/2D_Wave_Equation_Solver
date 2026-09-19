#include <iostream>
#include "WaveOrthotope.h"



int main() {
    // Create WaveOrthotope
    auto rows = 25, cols = 50;
    auto c = 0.01;
    auto w = WaveOrthotope(rows, cols, c);

    // Set interior cells of v to 0.1
    for (int i = 1; i < rows - 1; i++) {
        for (int j = 1; j < cols - 1; j++) {
            w.velocity(i, j) = 0.1;
        }
    }

    // Solve and print result
    w.solve();
    std::cout << w.sim_time() << std::endl;

    return 0;
}