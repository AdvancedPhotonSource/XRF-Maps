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

## Unit tests
The unit tests are opt-in and use GoogleTest, which cmake downloads with `FetchContent`
(so the first configure with tests enabled needs network access).

* mkdir build
* cd build
* cmake -DBUILD_TESTS=ON ../
* cmake --build . --config Release
* ctest --build-config Release --output-on-failure

Each test executable is also runnable on its own out of `bin/` (for example
`./bin/test_spectra --gtest_filter='SpectraConstructors.*'`).

To add a test, drop `test/unit/test_<name>.cpp` in place and add one line to the list at
the bottom of `CMakeLists.txt`:

```cmake
xrf_add_unit_test(test_<name>)
```

By default it links `libxrf_io`, `libxrf_fit`, netCDF and HDF5. Pass `LIBS ...` to
override that set, or `SOURCES ...` for code that is not in either library (as
`test_dataset_file_selection` does).

Tests are expected to be self-contained: they synthesize whatever input they need in a
temporary directory rather than reading from `test/2_ID_E_dataset`, which is not fully
checked in. CI runs `ctest` on Linux, macOS and Windows after every build.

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
