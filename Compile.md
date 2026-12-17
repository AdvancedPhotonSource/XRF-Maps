# XRF-Maps Compiling
## Windows
### MSVC

#### Prepare environment
* git clone --recurse-submodules https://github.com/advancedphotonsource/XRF-Maps.git
* download and install cmake https://cmake.org/download/ 
* download and install netcdf 3 library https://cmake.org/download/
* download and install hdf5 library https://support.hdfgroup.org/HDF5/release/obtain5.html
* (optional) git clone https://github.com/zeromq/libzmq.git


## Linux
### No Streaming
* mkdir build
* cd build
* CC=icc CXX=icpc cmake ../
* cmake --build . --config Release

### Streaming
* mkdir build
* cd build
* CC=icc CXX=icpc cmake -DBUILD_WITH_ZMQ -DZeroMQ_INCLUDE_DIR=/libs/zmq/include/ -DZeroMQ_STATIC_LIBRARY=/libs/zmq/lib/libzmq.a -DEIGEN3_INCLUDES=/usr/common/software/eigen3/3.3.3/include/eigen3/ ../
* cmake --build . --config Release

### With xraylib
* git submodule update --init src/support/xraylib
* mkdir build
* cd build
* cmake -DBUILD_WITH_XRAYLIB=ON ../
* cmake --build . --config Release

xraylib is built from the submodule by cmake/BuildXraylib.cmake, so there is nothing to
install first. Select it at run time with `xrf_maps --use-xraylib`; without that argument
the reference/ data files are used exactly as before.

## Linux HPC
### Nersc Cori
* module swap craype-haswell craype-mic-knl
* module add gcc/9.3.0
* module add netcdf/4.6.1
* module add hdf5/1.10.1
* mkdir build
* cd build
* CC=icc CXX=icpc cmake -DEIGEN3_INCLUDES=/usr/common/software/eigen3/3.3.3/include/eigen3/ ../
* cmake --build . --config Release
### ALCF Theta
* module add cmake/3.18.0
* module add cray-hdf5-parallel/1.10.6.0
* module add cray-netcdf-hdf5parallel/4.7.3.3
* mkdir build
* cd build
* cmake --build . --config Release
