cmake_minimum_required(VERSION 3.20)
project(wavesolve CXX)

find_package(OpenMP REQUIRED)
find_package(Threads REQUIRED)
find_package(MPI)

# Use C++20
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_EXTENSIONS FALSE)
set(CMAKE_CXX_STANDARD_REQUIRED TRUE)



# Build wavesolve_serial
add_executable(wavesolve_serial wavesolve.cpp WaveOrthotope.h)

# Build wavesolve_openmp
add_executable(wavesolve_openmp wavesolve.cpp WaveOrthotope.h)
target_link_libraries(wavesolve_openmp PRIVATE OpenMP::OpenMP_CXX)
target_compile_options(wavesolve_openmp PRIVATE -Ofast -DNDEBUG)

# Build wavesolve_threaded
add_executable(wavesolve_thread wavesolve_thread.cpp WaveOrthotope_thread.h)
target_link_libraries(wavesolve_thread PRIVATE OpenMP::OpenMP_CXX)
target_link_libraries(wavesolve_thread PRIVATE Threads::Threads)
target_compile_options(wavesolve_thread PRIVATE -Ofast -DNDEBUG -pthread)

# Build wavesolve_mpi
if(MPI_CXX_FOUND)
    find_package(mpl REQUIRED)
    add_executable(wavesolve_mpi wavesolve_MPI.cpp WaveOrthotope_MPI.h)
    target_link_libraries(wavesolve_mpi PRIVATE MPI::MPI_CXX)
    target_link_libraries(wavesolve_mpi PRIVATE mpl::mpl) # if you're using MPL
    target_compile_options(wavesolve_mpi PRIVATE -Ofast -DNDEBUG -pthread)
endif()

# Build optimize
add_executable(optimize optimize.cpp)
target_link_libraries(optimize PRIVATE OpenMP::OpenMP_CXX)
target_compile_options(optimize PRIVATE -Ofast -DNDEBUG)


# NOTES:
# The wavesolve binaries require both an input and an output file
# Run "export OMP_NUM_THREADS=8" for OpenMP threading
