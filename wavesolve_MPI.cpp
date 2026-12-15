#include <iostream>
#include "WaveOrthotope_MPI.h"



int main(int argc, char **argv) {

    // Read from file
    auto infile = argv[1];
    auto outfile = argv[2];

    try {
        auto w = WaveOrthotope_MPI(infile);
        std::cout << "File read successfully" << std::endl; // TODO--TEMPORARY

        // w.display(); // For testing only
        
        // Solve and print result
        w.solve();
        std::cout << w.sim_time() << std::endl;

        w.write(outfile);
        std::cout << "Output written to " << outfile << std::endl; // TODO--TEMPORARY

        return 0;
    } catch (const std::logic_error &e) {
        std::cerr << "Failed: " << e.what() << std::endl;
    } catch (const std::exception &e) {
        std::cerr << "Unrecognized error: " << e.what() << std::endl;
    }

    return 1;
}