#include <iostream>
#include "WaveOrthotope.h"



int main(int argc, char **argv) {

    // Read from file
    auto infile = argv[1];
    auto outfile = argv[2];

    try {
        auto w = WaveOrthotope(infile);
        std::cout << "File read successfully" << std::endl; // TODO--TEMPORARY

        // Solve and print result
        w.solve();  // TODO--something in here isn't working
        std::cout << w.sim_time() << std::endl;

        std::cout << "AAA" << std::endl;

        w.write(outfile);
        std::cout << "Output written to " << outfile << std::endl; // TODO--TEMPORARY

        return 0;
    } catch (const std::logic_error &e) {
        std::cerr << "Failed: " << e.what() << std::endl;
    } catch (const std::exception &e) {
        std::cerr << "Unrecognized error: " << e.what() << std::endl;
    }

    return 1;


    // // Create WaveOrthotope
    // auto rows = 25, cols = 50;
    // auto c = 0.01;
    // auto w = WaveOrthotope(rows, cols, c);

    // // Set interior cells of v to 0.1
    // for (int i = 1; i < rows - 1; i++) {
    //     for (int j = 1; j < cols - 1; j++) {
    //         w.velocity(i, j) = 0.1;
    //     }
    // }

    // // Solve and print result
    // w.solve();
    // std::cout << w.sim_time() << std::endl;

    // return 0;
}