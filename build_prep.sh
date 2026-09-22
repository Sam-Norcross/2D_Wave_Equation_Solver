# Load modules
module load cmake
module load gcc/14.1

# Add wavefile location to path--TODO--this first path might be better as an alias?
wavefile_path=$PWD/wavefiles	# Wavefile location
wavefiles_2D=$PWD/wavefiles/2D      # 2D wavefile location
export PATH=$PATH:$PWD/wavefiles/bin	# Wavefile binary location (wavediff,  waveshow, etc.)


# Declare function to compile project--needs to be run from the 'bld' directory
compile() {
	cmake -DCMAKE_BUILD_TYPE=RelWithDebInfo ..
	cmake --build . --parallel
}
