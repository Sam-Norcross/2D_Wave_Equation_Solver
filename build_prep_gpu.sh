# Load modules
module purge

module load cmake
module load nvhpc/24.5

# Add shortcut to wavefile paths
wavefile_path=$PWD/wavefiles	# Wavefile location
wavefiles_2D=$PWD/wavefiles/2D      # 2D wavefile location
export PATH=$PATH:$PWD/wavefiles/bin	# Wavefile binary location (wavediff,  waveshow, etc.)


# Declare function to compile project--needs to be run from the 'bld' directory
compile() {
	# nvc++ -stdpar=gpu -gpu=sm_60 -std=c++20 -o wavesolve_gpu wavesolve_GPU.cpp

	cmake -DCMAKE_BUILD_TYPE=release ..
	cmake --build . --parallel
}

# USAGE:
# This script must be run from the 'scicomp' directory
# wavediff $wavefiles_2D/<file1> <file2>
