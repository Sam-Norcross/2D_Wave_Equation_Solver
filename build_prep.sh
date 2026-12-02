# Load modules
module purge
module load cmake
module load gcc/14.1

# MPI libraries
module load openmpi/5.0
module load mpl

# Add shortcut to wavefile paths
wavefile_path=$PWD/wavefiles	# Wavefile location
wavefiles_2D=$PWD/wavefiles/2D      # 2D wavefile location
export PATH=$PATH:$PWD/wavefiles/bin	# Wavefile binary location (wavediff,  waveshow, etc.)


# Declare function to compile project--needs to be run from the 'bld' directory
compile() {
	# cmake -DCMAKE_BUILD_TYPE=RelWithDebInfo ..
	cmake -DCMAKE_BUILD_TYPE=release ..
	cmake --build . --parallel
}

# USAGE:
# This script must be run from the 'scicomp' directory
# wavediff $wavefiles_2D/<file1> <file2>
