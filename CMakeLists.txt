# CMakeLists.txt -- Build system for the XRF-Maps
#
#Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.
#
#Copyright 2016. UChicago Argonne, LLC. This software was produced
#under U.S. Government contract DE-AC02-06CH11357 for Argonne National
#Laboratory (ANL), which is operated by UChicago Argonne, LLC for the
#U.S. Department of Energy. The U.S. Government has rights to use,
#reproduce, and distribute this software.  NEITHER THE GOVERNMENT NOR
#UChicago Argonne, LLC MAKES ANY WARRANTY, EXPRESS OR IMPLIED, OR
#ASSUMES ANY LIABILITY FOR THE USE OF THIS SOFTWARE.  If software is
#modified to produce derivative works, such modified software should
#be clearly marked, so as not to confuse it with the version available
#from ANL.
#
#Additionally, redistribution and use in source and binary forms, with
#or without modification, are permitted provided that the following
#conditions are met:
#
#    * Redistributions of source code must retain the above copyright
#      notice, this list of conditions and the following disclaimer.
#
#    * Redistributions in binary form must reproduce the above copyright
#      notice, this list of conditions and the following disclaimer in
#      the documentation and/or other materials provided with the
#      distribution.
#
#    * Neither the name of UChicago Argonne, LLC, Argonne National
#      Laboratory, ANL, the U.S. Government, nor the names of its
#      contributors may be used to endorse or promote products derived
#      from this software without specific prior written permission.
#
#THIS SOFTWARE IS PROVIDED BY UChicago Argonne, LLC AND CONTRIBUTORS
#"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
#LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
#FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL UChicago
#Argonne, LLC OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
#INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
#BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
#LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
#CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
#LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
#ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
#POSSIBILITY OF SUCH DAMAGE.


cmake_minimum_required(VERSION 3.10)

# CUDA backs the GPU_NNLS fit routine on NVIDIA hardware. The option is declared here,
# ahead of project(), so CUDA can be listed as a project language when it is on. Enabling
# the language as part of project() (rather than a later enable_language(CUDA) call) is
# what avoids the "Language 'CUDA' is currently being enabled. Recursive call not allowed"
# error that fires when a toolchain has already begun enabling CUDA by the time a nested
# enable_language() runs.
option(BUILD_WITH_CUDA "Build the GPU_NNLS fit routine with CUDA compute (NVIDIA)" OFF)

IF (BUILD_WITH_CUDA)
  project(XRF_Maps LANGUAGES C CXX CUDA)
ELSE()
  project(XRF_Maps)
ENDIF()

#include(CTest)
#enable_testing()

set(VCPKG_TARGET_ARCHITECTURE x64)
set(VCPKG_CRT_LINKAGE dynamic)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake/Modules/" ${PROJECT_SOURCE_DIR}/../libs/libzmq/build ${PROJECT_SOURCE_DIR}/cmake)
set(CMAKE_PREFIX_PATH ${CMAKE_PREFIX_PATH} ${PROJECT_SOURCE_DIR}/../libs/libzmq/build)

option(BUILD_WITH_TIRPC "Build tripc library for libxrpc (RedHat 8)" OFF)

IF(UNIX)
  IF(BUILD_WITH_TIRPC)
    set(GCC_INCLUDE_DIR "/usr/include/tirpc/" CACHE PATH "include folder for xrpc (red hat)") 
    include_directories(${GCC_INCLUDE_DIR})
  ENDIF()
  set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake/linux)
ENDIF()

find_package(Threads)
find_package(hdf5 CONFIG REQUIRED)
find_package(netCDF CONFIG REQUIRED)
find_package(yaml-cpp CONFIG REQUIRED)
find_package(jsoncpp CONFIG REQUIRED)
find_package(NLopt CONFIG REQUIRED)

set(EIGEN3_INCLUDES "${PROJECT_SOURCE_DIR}/src/support/eigen-git-mirror" CACHE PATH "Eigen include folder")
# todo
# option(BUILD_WITH_OPENCL "Build with OPENCL support" OFF)
# Metal and CUDA each back the GPU_NNLS fit routine on their respective hardware. They
# are mutually exclusive (the routine binds one backend at compile time); with neither,
# the routine compiles but reports no GPU and falls back to the CPU NNLS solver.
# BUILD_WITH_CUDA is declared ahead of project() (above) so CUDA is enabled as a project
# language; only the Metal option lives here.
option(BUILD_WITH_METAL "Build the GPU_NNLS fit routine with Metal compute (Apple only)" OFF)
option(BUILD_WITH_PYBIND11 "Build python binding with PyBind11" OFF)
option(BUILD_WITH_ZMQ "Build with ZeroMQ" OFF)
# xraylib as an alternative source of the atomic/x-ray data that normally comes from
# reference/xrf_library.csv and reference/henke.xdr. Compiling it in only adds the
# capability; it is selected at run time with the --use-xraylib argument.
# Needs the submodule: git submodule update --init src/support/xraylib
option(BUILD_WITH_XRAYLIB "Build with xraylib, enabling the --use-xraylib argument" OFF)
option(BUILD_WITH_QT "Build with QT" OFF)
# pva_xrf: EPICS pvAccess live-streaming fit app (C++ port of bin/pva_xrf.py).
# Requires BUILD_WITH_ZMQ=ON because the app streams fit results through
# Spectra_Net_Streamer, which is only compiled with _BUILD_WITH_ZMQ.
option(BUILD_WITH_PVA "Build the EPICS PVA streaming app (pva_xrf). Requires BUILD_WITH_ZMQ=ON" OFF)
set(EPICS_BASE "/local/epics-base" CACHE PATH "EPICS base install (pvAccess/pvaClient/Channel Access)")
set(EPICS_HOST_ARCH "linux-x86_64" CACHE STRING "EPICS host architecture subdir under lib/ and include/os/")
option(BUILD_STATIC "Static build libxrf_io and libxrf_fit" OFF)
# If compiled on some intel mahcines this causes crashes so let user set it for compile
option(AVX512 "Compule with arch AVX512 on MSVC" OFF)
option(AVX2 "Compule with arch AVX2 on MSVC" OFF)
option(AVX "Compule with arch AVX on MSVC" OFF)
option(SSE2 "Compule with arch SSE2 on MSVC" OFF)
option(MSVC_DEBUG_INFO_REL "Compule with debug info in Release build for MSVC" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# generate_git_hash_header.cmake
# This script is run by add_custom_command to generate the header file.

# Get the Git commit hash
execute_process(
    COMMAND git rev-parse HEAD
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_HASH
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

execute_process(
    COMMAND git describe --exact-match --tags
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_TAG
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

# Define the header content
set(HEADER_CONTENT "#pragma once\n")
string(APPEND HEADER_CONTENT "#define GIT_COMMIT_HASH \"${GIT_HASH}\"\n")
string(APPEND HEADER_CONTENT "#define GIT_COMMIT_TAG \"${GIT_TAG}\"\n")

# Write the content to the header file
file(WRITE "${CMAKE_SOURCE_DIR}/src/core/git_hash.h" "${HEADER_CONTENT}")


# Opitons for getting YouCompleteMe plugin working with this project
SET( CMAKE_EXPORT_COMPILE_COMMANDS ON )

IF( EXISTS "${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json" )
  EXECUTE_PROCESS( COMMAND ${CMAKE_COMMAND} -E copy_if_different
    ${CMAKE_CURRENT_BINARY_DIR}/compile_commands.json
    ${CMAKE_CURRENT_SOURCE_DIR}/compile_commands.json
  )
ENDIF()


IF (BUILD_WITH_ZMQ)
  add_definitions(-D_BUILD_WITH_ZMQ)
  find_package(cppzmq CONFIG REQUIRED)
ENDIF()

IF (BUILD_WITH_XRAYLIB)
  add_definitions(-D_BUILD_WITH_XRAYLIB)
  include(BuildXraylib)
ENDIF()

IF( NOT EIGEN3_INCLUDES )
    MESSAGE( FATAL_ERROR "Please point the environment variable EIGEN3_INCLUDES to the include directory of your Eigen3 installation.")
ENDIF()

IF (BUILD_WITH_QT)
  IF(NOT DEFINED CMAKE_PREFIX_PATH)
    set(CMAKE_PREFIX_PATH CACHE PATH "")
    MESSAGE( "IF qt6-config.cmake is not found, set CMAKE_PREFIX_PATH = Qt root directory")
  ENDIF()
  add_definitions(-D_BUILD_WITH_QT)
  find_package(Qt6 COMPONENTS Core Charts REQUIRED)
  set(VISUAL_INC src/visual/grapher.h )
  include_directories(src/visual/)
  include_directories(${Qt6Charts_INCLUDES})
  set(CMAKE_CXX_FLAGS "${Qt6Charts_EXECUTABLE_COMPILE_FLAGS}")
ELSE()
  set(VISUAL_INC )
ENDIF()

# Set a default build configuration if none is specified. 'Release' produces the smallest binaries
IF(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to 'Release' as none was specified.")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release")
ENDIF()

string(TOUPPER "${CMAKE_BUILD_TYPE}" U_CMAKE_BUILD_TYPE)

include(CheckCXXCompilerFlag)

IF (CMAKE_CXX_COMPILER_ID MATCHES "Clang" OR CMAKE_CXX_COMPILER_ID MATCHES "GNU" OR CMAKE_CXX_COMPILER_ID MATCHES "Intel")
  # Apple clang does not come compiled with openmp
  IF (NOT APPLE)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")
  ELSE()
    set(CMAKE_C_FLAGS "${CMAKE_CXX_FLAGS} -D__APPLE__")
  ENDIF()
  # Enable C++11 mode on C++ / Clang
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++20 -D__Unix__  -fPIC -g")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -D__Unix__  -fPIC")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=native")
  #set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -Wall -Wextra")
  set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -Waddress -Warray-bounds=1 -Wbool-compare -Wbool-operation -Wc++17-compat -Wcatch-value -Wchar-subscripts -Wcomment -Wenum-compare -Wformat -Winit-self -Wlogical-not-parentheses -Wmain -Wmaybe-uninitialized -Wmemset-elt-size -Wmemset-transposed-args -Wmisleading-indentation -Wmissing-attributes -Wmissing-braces -Wmultistatement-macros -Wnarrowing -Wnonnull -Wnonnull-compare -Wopenmp-simd -Wparentheses -Wreorder -Wrestrict -Wreturn-type -Wsequence-point -Wsign-compare -Wsizeof-pointer-div -Wsizeof-pointer-memaccess -Wstrict-aliasing -Wstrict-overflow=1 -Wswitch -Wtautological-compare -Wtrigraphs -Wuninitialized -Wunknown-pragmas -Wunused-function -Wunused-label -Wunused-value -Wvolatile-register-var")
ELSEIF(MSVC)
  IF(CMAKE_CXX_FLAGS MATCHES "/W[0-4]")
    string(REGEX REPLACE "/W[0-4]" "/W4" CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
  ELSE()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /W4")
  ENDIF()

  IF (AVX512)
    set(AVX512 ON)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /arch:AVX512")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /arch:AVX512")
  ELSE()
    IF (AVX2)
      set(AVX2 ON)
      set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /arch:AVX2")
      set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /arch:AVX2")
    ELSE()
      IF (AVX)
        set(AVX ON)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /arch:AVX")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /arch:AVX")
      ELSE()
        IF(SSE2)
          set(SSE2 ON)
          set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /arch:SSE2")
          set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /arch:SSE2")
        ENDIF()
      ENDIF()
    ENDIF()
  ENDIF()

  IF(MSVC_DEBUG_INFO_REL)
    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} /Zi ")
    set(CMAKE_EXE_LINKER_FLAGS_RELEASE "${CMAKE_EXE_LINKER_FLAGS_RELEASE} /ASSEMBLYDEBUG /DEBUG:FULL")
  ENDIF()

  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /D_USE_MATH_DEFINES /DH5_BUILT_AS_DYNAMIC_LIB /D_HDF5USEDLL_ /DBUILDING_DLL /DXDR_HACK /DXDR_LE /DNOMINMAX /openmp")
  set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} /O2 /fp:strict /Ot /Qvec-report:2 /GL /MP /bigobj")
  set(CMAKE_EXE_LINKER_FLAGS_RELEASE "${CMAKE_EXE_LINKER_FLAGS_RELEASE} /LTCG")
ENDIF()

# Include Eigen 
include_directories(${EIGEN3_INCLUDES})

# Include libxrf header files
include_directories(src)

IF (UNIX)
  # Include vcpkg installed dir (doesn't auto include it)
  find_path(H5_INCLUDE_DIR hdf5.h)
  include_directories(${H5_INCLUDE_DIR})
ENDIF()

# Visual Studio specific include and source
IF(MSVC)
  set(CMAKE_CXX_STANDARD "20")
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(XDR_HACK src/support/MDA_Utilities/src/xdr_hack.c src/support/MDA_Utilities/src/xdr_hack.h )
  include_directories(src/support/direct)
  add_compile_options(/bigobj)
ELSE()
  set(XDR_HACK  )
ENDIF()

#--------------- start xrf lib -----------------
set(libxrf_fit_HEADERS
    src/core/defines.h
    src/support/nnls/nnls.hpp
    src/data_struct/quantification_standard.h
    src/data_struct/element_quant.h
    src/data_struct/element_info.h
    src/data_struct/element_info_xraylib.h
    src/data_struct/scaler_lookup.h
    src/data_struct/fit_parameters.h
    src/data_struct/fit_element_map.h
    src/data_struct/params_override.h
    src/data_struct/scan_info.h
    src/data_struct/spectra.h
    src/data_struct/spectra_line.h
    src/data_struct/spectra_volume.h
    src/data_struct/stream_block.h
    src/quantification/models/quantification_model.h
    src/fitting/models/base_model.h
    src/fitting/models/gaussian_model.h
    src/fitting/routines/base_fit_routine.h
    src/fitting/routines/param_optimized_fit_routine.h
    src/fitting/routines/matrix_optimized_fit_routine.h
    src/fitting/routines/roi_fit_routine.h
    src/fitting/routines/svd_fit_routine.h
    src/fitting/routines/nnls_fit_routine.h
    src/fitting/routines/gpu_nnls_fit_routine.h
    src/fitting/routines/gpu/metal_nnls_backend.h
    src/fitting/routines/gpu/cuda_nnls_backend.h
    src/fitting/routines/hybrid_param_nnls_fit_routine.h
    src/fitting/optimizers/optimizer.h
    src/fitting/optimizers/nlopt_optimizer.h
    src/data_struct/detector.h
    src/stats/correlation_coefficient.h
    src/data_struct/analysis_job.h
    src/workflow/threadpool.h
)

set(libxrf_fit_SOURCE
    src/data_struct/quantification_standard.cpp
    src/data_struct/element_info.cpp
    src/data_struct/element_info_xraylib.cpp
    src/data_struct/scaler_lookup.cpp
    src/data_struct/fit_parameters.cpp
    src/data_struct/fit_element_map.cpp
    src/data_struct/spectra_line.cpp
    src/data_struct/spectra_volume.cpp
    src/data_struct/stream_block.cpp
    src/quantification/models/quantification_model.cpp
    src/fitting/models/gaussian_model.cpp
    src/fitting/routines/param_optimized_fit_routine.cpp
    src/fitting/routines/matrix_optimized_fit_routine.cpp
    src/fitting/routines/roi_fit_routine.cpp
    src/fitting/routines/svd_fit_routine.cpp
    src/fitting/routines/nnls_fit_routine.cpp
    src/fitting/routines/gpu_nnls_fit_routine.cpp
    src/fitting/routines/hybrid_param_nnls_fit_routine.cpp
    src/fitting/optimizers/optimizer.cpp
    src/fitting/optimizers/nlopt_optimizer.cpp
    src/data_struct/detector.cpp
    src/data_struct/analysis_job.cpp
    # Error counter behind logE. Lives in libxrf_fit because both libxrf_io and the
    # executable link it, so there is exactly one counter for the whole program.
    src/core/error_log.cpp
)

IF (BUILD_WITH_METAL AND BUILD_WITH_CUDA)
  message(FATAL_ERROR "BUILD_WITH_METAL and BUILD_WITH_CUDA are mutually exclusive; the GPU_NNLS routine binds one backend at compile time")
ENDIF()

IF (BUILD_WITH_METAL)
  IF (NOT APPLE)
    message(FATAL_ERROR "BUILD_WITH_METAL requires an Apple platform")
  ENDIF()
  find_library(METAL_FRAMEWORK Metal REQUIRED)
  find_library(FOUNDATION_FRAMEWORK Foundation REQUIRED)
  # The Metal backend is the only Objective-C++ in the tree. It is compiled with ARC so
  # the device, queue and buffer objects it holds are released with the backend.
  set_source_files_properties(src/fitting/routines/gpu/metal_nnls_backend.mm
                              PROPERTIES COMPILE_FLAGS "-fobjc-arc")
  list(APPEND libxrf_fit_SOURCE src/fitting/routines/gpu/metal_nnls_backend.mm)
  add_definitions(-D_BUILD_WITH_METAL)
ENDIF()

IF (BUILD_WITH_CUDA)
  # The CUDA backend is the only .cu in the library. The CUDA language is already enabled
  # via project(... LANGUAGES ... CUDA) up top; CUDAToolkit provides the CUDA::cudart
  # import target linked below.
  find_package(CUDAToolkit REQUIRED)
  list(APPEND libxrf_fit_SOURCE src/fitting/routines/gpu/cuda_nnls_backend.cu)
  add_definitions(-D_BUILD_WITH_CUDA)
ENDIF()

#--------------- start xrf io lib -----------------
set(XRF_IO_HEADERS
	src/core/mem_info.h
	src/support/MDA_Utilities/src/mda-load.h
  src/io/file/file_scan.h
	src/io/file/mda_io.h
    src/io/file/mca_io.h
	src/io/file/hdf5_io.h
	src/io/file/netcdf_io.h
	src/io/file/csv_io.h
	src/io/file/aps/aps_fit_params_import.h
    src/io/file/aps/aps_roi.h
    src/io/file/esrf/edf_io.h
	src/io/file/hl_file_io.h
	src/io/net/basic_serializer.h
	src/workflow/source.h
	src/workflow/distributor.h
	src/workflow/sink.h
	src/workflow/xrf/spectra_file_source.h
	src/workflow/xrf/spectra_net_source.h
	src/workflow/xrf/integrated_spectra_source.h
	src/workflow/xrf/detector_sum_spectra_source.h
	src/workflow/xrf/spectra_stream_saver.h
	src/workflow/xrf/spectra_net_streamer.h
  src/core/process_streaming.h
  src/core/process_whole.h
  src/core/element_statistics.h
)

set(XRF_IO_SOURCE
    ${VISUAL_INC}
	  src/core/mem_info.cpp
    src/io/file/file_scan.cpp
    src/support/MDA_Utilities/src/mda_loader.c
    src/io/file/aps/aps_fit_params_import.cpp
    src/io/file/mda_io.cpp
    src/io/file/hdf5_io.cpp
    src/io/file/netcdf_io.cpp
    src/io/file/hl_file_io.cpp
    src/io/file/aps/aps_roi.cpp
    src/io/net/basic_serializer.cpp
    src/workflow/xrf/spectra_file_source.cpp
    src/workflow/xrf/spectra_net_source.cpp
    src/workflow/xrf/integrated_spectra_source.cpp
    src/workflow/xrf/detector_sum_spectra_source.cpp
    src/workflow/xrf/spectra_stream_saver.cpp
    src/workflow/xrf/spectra_net_streamer.cpp
    src/core/process_whole.cpp
    src/core/element_statistics.cpp
    )

IF(BUILD_STATIC)
  add_library(libxrf_fit STATIC
              ${libxrf_fit_HEADERS}
              ${libxrf_fit_SOURCE}
              )
  add_library(libxrf_io STATIC
              ${XDR_HACK}
              ${XRF_IO_HEADERS}
              ${XRF_IO_SOURCE}
              )
ELSE()
  add_library(libxrf_fit SHARED 
              ${libxrf_fit_HEADERS}
              ${libxrf_fit_SOURCE}
              )
  add_library(libxrf_io SHARED 
            ${XDR_HACK}           
            ${XRF_IO_HEADERS}     
             ${XRF_IO_SOURCE}
             )
ENDIF()


#--------------- start pyxrf-maps lib -----------------
IF (BUILD_WITH_PYBIND11)
    add_subdirectory(src/support/pybind11)
    # .PYD file extension on Windows
    #set_target_properties(pyxrfmaps PROPERTIES SUFFIX ".pyd")

    pybind11_add_module(pyxrfmaps src/pybindings/main.cpp)
    IF (BUILD_WITH_ZMQ)
      IF (WIN32)
          target_link_libraries(pyxrfmaps PRIVATE libxrf_fit libxrf_io netCDF::netcdf hdf5::hdf5-shared libzmq-static ws2_32.lib rpcrt4.lib iphlpapi.lib)
      ELSEIF (UNIX)
          target_link_libraries(pyxrfmaps PRIVATE libxrf_fit libxrf_io netCDF::netcdf libzmq-static)
      ENDIF()
    ELSE()
        IF (WIN32)
          target_link_libraries(pyxrfmaps PRIVATE libxrf_fit libxrf_io netCDF::netcdf hdf5::hdf5-shared)
      ELSEIF (UNIX)
          target_link_libraries(pyxrfmaps PRIVATE libxrf_fit libxrf_io netCDF::netcdf libzmq-static)
      ENDIF()
    ENDIF()
ENDIF()

#--------------- start xrf maps exec -----------------
add_executable(xrf_maps
    src/core/command_line_parser.h
    src/core/dataset_file_selection.cpp
    src/core/dataset_file_selection.h
    src/core/main.cpp
)

IF (BUILD_WITH_METAL)
  target_link_libraries(libxrf_fit LINK_PUBLIC ${METAL_FRAMEWORK} ${FOUNDATION_FRAMEWORK})
ENDIF()

IF (BUILD_WITH_CUDA)
  target_link_libraries(libxrf_fit LINK_PUBLIC CUDA::cudart)
  # The .cu is compiled as CUDA C++17; let CMAKE_CUDA_ARCHITECTURES (user supplied, or
  # the toolkit default) pick the target architectures.
  set_target_properties(libxrf_fit PROPERTIES
      CUDA_STANDARD 17
      CUDA_STANDARD_REQUIRED YES
  )
ENDIF()

# Don't add a 'lib' prefix to the shared library
set_target_properties(libxrf_fit PROPERTIES PREFIX "")
set_target_properties(libxrf_io PROPERTIES PREFIX "")

set_target_properties(libxrf_fit PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED YES
    CXX_EXTENSIONS NO
)

set_target_properties(libxrf_io PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED YES
    CXX_EXTENSIONS NO
)

set_target_properties(xrf_maps PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED YES
    CXX_EXTENSIONS NO
)

# Always write the output file directly into the 'libxrf_fit' directory (even on MSVC)
set(CompilerFlags
  LIBRARY_OUTPUT_DIRECTORY LIBRARY_OUTPUT_DIRECTORY_RELEASE LIBRARY_OUTPUT_DIRECTORY_DEBUG
  RUNTIME_OUTPUT_DIRECTORY RUNTIME_OUTPUT_DIRECTORY_RELEASE RUNTIME_OUTPUT_DIRECTORY_DEBUG)

IF (BUILD_WITH_PYBIND11)
  foreach(CompilerFlag ${CompilerFlags})
    set_target_properties(pyxrfmaps PROPERTIES ${CompilerFlag} ${PROJECT_SOURCE_DIR}/bin)
  endforeach()
ENDIF()

foreach(CompilerFlag ${CompilerFlags})
  set_target_properties(libxrf_fit libxrf_io xrf_maps PROPERTIES ${CompilerFlag} ${PROJECT_SOURCE_DIR}/bin)
endforeach()


set_property(TARGET libxrf_io libxrf_fit APPEND PROPERTY INTERFACE_INCLUDE_DIRECTORIES
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/src/support/eigen-git-mirror> 
  $<INSTALL_INTERFACE:src>  )

install(TARGETS libxrf_io libxrf_fit EXPORT XRF_MapsConfig 
  ARCHIVE DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
  LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib
  RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX}/bin)
#install(EXPORT XRF_MapsConfig DESTINATION share/XRF_Maps/cmake)
#export(TARGETS libxrf_fit libxrf_io FILE "${CMAKE_CURRENT_BINARY_DIR}/XRF_MapsTargets.cmake")
export(EXPORT XRF_MapsConfig FILE "${CMAKE_CURRENT_BINARY_DIR}/XRF_MapsConfig.cmake")
export(PACKAGE XRF_MapsConfig)

IF (WIN32)
  IF (MSVC)
    # /bigobj is needed for bigger binding projects due to the limit to 64k addressable sections
    # /MP enables multithreaded builds (relevant when there are many files).
    set_target_properties(libxrf_fit libxrf_io PROPERTIES COMPILE_FLAGS "/DDYNAMIC_LIB")
	set_target_properties(xrf_maps libxrf_io PROPERTIES COMPILE_FLAGS "/D_WINSOCKAPI_")
  ENDIF()
    
  IF (BUILD_WITH_ZMQ)
    #IF (NOT ${U_CMAKE_BUILD_TYPE} MATCHES DEBUG)
    #  string(REGEX REPLACE "mt-s" "mt" ZeroMQ_LIBRARY "${ZeroMQ_LIBRARY}")
    #ELSE()
    #  string(REGEX REPLACE "sgd" "gd" ZeroMQ_LIBRARY "${ZeroMQ_LIBRARY}")
    #ENDIF()
	  target_link_libraries(libxrf_io PRIVATE cppzmq cppzmq-static ws2_32.lib rpcrt4.lib iphlpapi.lib)
    target_link_libraries(xrf_maps PRIVATE cppzmq cppzmq-static ws2_32.lib rpcrt4.lib iphlpapi.lib)
 ENDIF()
ELSEIF (UNIX)
  # It's quite common to have multiple copies of the same Python version
  # installed on one's system. E.g.: one copy from the OS and another copy
  # that's statically linked into an application like Blender or Maya.
  # If we link our plugin library against the OS Python here and import it
  # into Blender or Maya later on, this will cause segfaults when multiple
  # conflicting Python instances are active at the same time.

  # Windows is not affected by this issue since it handles DLL imports 
  # differently. The solution for Linux and Mac OS is simple: we just don't
  # link against the Python library. The resulting shared library will have
  # missing symbols, but that's perfectly fine -- they will be resolved at
  # import time.

  set(CMAKE_INSTALL_RPATH $ORIGIN)
  set_target_properties(libxrf_io PROPERTIES INSTALL_RPATH "$ORIGIN")
  set_target_properties(xrf_maps PROPERTIES INSTALL_RPATH "$ORIGIN")

  IF (BUILD_WITH_ZMQ)
    target_link_libraries(libxrf_io PRIVATE cppzmq cppzmq-static )
    target_link_libraries(xrf_maps PRIVATE cppzmq cppzmq-static )
  ENDIF()

  # Strip unnecessary sections of the binary on Linux/Mac OS
  IF(APPLE)
    set_target_properties(libxrf_fit libxrf_io PROPERTIES SUFFIX ".dylib")
    set_target_properties(libxrf_fit libxrf_io PROPERTIES COMPILE_FLAGS "-DDARWIN")
    set_target_properties(libxrf_fit libxrf_io PROPERTIES MACOSX_RPATH "$ORIGIN")
    set_target_properties(libxrf_fit libxrf_io PROPERTIES LINK_FLAGS "-undefined dynamic_lookup -dead_strip")
    # RelWithDebInfo compiles with -g; stripping here would discard the debug
    # map that lldb needs to find the DWARF in the .o files, so skip it there.
    IF (NOT ${U_CMAKE_BUILD_TYPE} MATCHES DEBUG AND NOT ${U_CMAKE_BUILD_TYPE} STREQUAL "RELWITHDEBINFO")
      add_custom_command(TARGET libxrf_fit POST_BUILD COMMAND strip -u -r ${PROJECT_SOURCE_DIR}/bin/libxrf_fit.dylib)
      add_custom_command(TARGET libxrf_io POST_BUILD COMMAND strip -u -r ${PROJECT_SOURCE_DIR}/bin/libxrf_io.dylib)
    ENDIF()
  ELSE()
    IF(NOT BUILD_STATIC)
      set_target_properties(libxrf_fit libxrf_io PROPERTIES SUFFIX ".so")
      IF (NOT ${U_CMAKE_BUILD_TYPE} MATCHES DEBUG)
        add_custom_command(TARGET libxrf_fit POST_BUILD COMMAND strip ${PROJECT_SOURCE_DIR}/bin/libxrf_fit.so)
        add_custom_command(TARGET libxrf_io POST_BUILD COMMAND strip ${PROJECT_SOURCE_DIR}/bin/libxrf_io.so)
      ENDIF()
    ENDIF()
  ENDIF()
ENDIF()

target_link_libraries(libxrf_fit PRIVATE NLopt::nlopt ${CMAKE_THREAD_LIBS_INIT} )
IF (BUILD_WITH_XRAYLIB)
  # PRIVATE: only element_info*.cpp call into xraylib, and the static archive is
  # absorbed into libxrf_fit, so nothing downstream needs to link it again.
  target_link_libraries(libxrf_fit PRIVATE xraylib_static)
ENDIF()
IF (WIN32)
  target_link_libraries(libxrf_io PRIVATE libxrf_fit netCDF::netcdf hdf5::hdf5-shared yaml-cpp::yaml-cpp JsonCpp::JsonCpp NLopt::nlopt ${CMAKE_THREAD_LIBS_INIT} )
  target_link_libraries (xrf_maps PRIVATE libxrf_io libxrf_fit netCDF::netcdf hdf5::hdf5-shared yaml-cpp::yaml-cpp JsonCpp::JsonCpp NLopt::nlopt ${CMAKE_THREAD_LIBS_INIT} )
ELSEIF (UNIX)
  target_link_libraries(libxrf_io PRIVATE libxrf_fit netCDF::netcdf yaml-cpp::yaml-cpp JsonCpp::JsonCpp NLopt::nlopt ${CMAKE_THREAD_LIBS_INIT} )
  target_link_libraries (xrf_maps PRIVATE libxrf_io libxrf_fit netCDF::netcdf yaml-cpp::yaml-cpp JsonCpp::JsonCpp NLopt::nlopt ${CMAKE_THREAD_LIBS_INIT} )
ENDIF()

IF (BUILD_WITH_QT)
  target_link_libraries (libxrf_io LINK_PUBLIC ${Qt6Charts_LIBRARIES} )
  target_link_libraries (xrf_maps LINK_PUBLIC ${Qt6Charts_LIBRARIES} )
ENDIF()

IF (BUILD_WITH_TIRPC)
  link_directories(AFTER "/lib64" "/usr/lib")
  target_link_libraries (libxrf_io LINK_PUBLIC libtirpc.so  )
  target_link_libraries (xrf_maps LINK_PUBLIC libtirpc.so)
ENDIF()

IF (BUILD_WITH_OPENCL)
    find_package(CLBlast CONFIG REQUIRED)
    target_link_libraries(xrf_maps PRIVATE clblast)
ENDIF()

# ---- pva_xrf: EPICS PVA live streaming fit app (C++ port of bin/pva_xrf.py) ----
IF (BUILD_WITH_PVA)
  IF (NOT BUILD_WITH_ZMQ)
    message(FATAL_ERROR "BUILD_WITH_PVA requires BUILD_WITH_ZMQ=ON (the app streams fit results through Spectra_Net_Streamer).")
  ENDIF()

  set(EPICS_LIB_DIR "${EPICS_BASE}/lib/${EPICS_HOST_ARCH}")

  add_executable(pva_xrf
    src/pva_stream/pva_xrf.cpp
  )

  set_target_properties(pva_xrf PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED YES
    CXX_EXTENSIONS NO
  )

  target_include_directories(pva_xrf PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/support/eigen-git-mirror
    ${EPICS_BASE}/include
    ${EPICS_BASE}/include/os/Linux
    ${EPICS_BASE}/include/compiler/gcc
  )

  target_link_directories(pva_xrf PRIVATE ${EPICS_LIB_DIR})

  target_link_libraries(pva_xrf PRIVATE
    libxrf_io libxrf_fit
    netCDF::netcdf yaml-cpp::yaml-cpp JsonCpp::JsonCpp NLopt::nlopt
    cppzmq cppzmq-static
    pvaClient pvAccess pvData nt ca Com
    ${CMAKE_THREAD_LIBS_INIT}
  )

  if(TARGET hdf5::hdf5-shared)
    target_link_libraries(pva_xrf PRIVATE hdf5::hdf5-shared)
  endif()

  foreach(CompilerFlag ${CompilerFlags})
    set_target_properties(pva_xrf PROPERTIES ${CompilerFlag} ${PROJECT_SOURCE_DIR}/bin)
  endforeach()

  set_target_properties(pva_xrf PROPERTIES
    BUILD_RPATH   "${EPICS_LIB_DIR};$ORIGIN"
    INSTALL_RPATH "${EPICS_LIB_DIR};$ORIGIN"
  )
ENDIF()

install(TARGETS xrf_maps libxrf_io libxrf_fit
        EXPORT xrfmaps-export
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

install(EXPORT xrfmaps-export
        FILE xrfmaps-config.cmake
        NAMESPACE XRF_Maps::
        DESTINATION lib/cmake/xrfmaps
)

# ---- Unit tests (opt-in) ----------------------------------------
option(BUILD_TESTS "Build unit tests with Google Test" OFF)

if(BUILD_TESTS)
    include(CTest)
    enable_testing()

    include(FetchContent)
    FetchContent_Declare(
        googletest
        URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.zip
        DOWNLOAD_EXTRACT_TIMESTAMP ON
    )
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
    include(GoogleTest)

    if(TARGET hdf5::hdf5-shared)
        set(XRF_TEST_HDF5_TARGET hdf5::hdf5-shared)
    elseif(TARGET hdf5::hdf5-static)
        set(XRF_TEST_HDF5_TARGET hdf5::hdf5-static)
    else()
        message(FATAL_ERROR "No HDF5 library target is available for the unit tests")
    endif()

    # Every unit test links the same set unless it passes LIBS explicitly. Over-linking
    # costs nothing here (the libraries are built anyway) and keeps each new test to a
    # single line below.
    set(XRF_TEST_DEFAULT_LIBS
        libxrf_io
        libxrf_fit
        netCDF::netcdf
        ${XRF_TEST_HDF5_TARGET}
    )

    # xrf_add_unit_test(<name> [SOURCES ...] [LIBS ...])
    #   Builds test/unit/<name>.cpp (plus any extra SOURCES) into bin/<name> and
    #   registers its TEST()s with ctest.
    function(xrf_add_unit_test test_name)
        cmake_parse_arguments(XRF_TEST "" "" "SOURCES;LIBS" ${ARGN})

        add_executable(${test_name}
            test/unit/${test_name}.cpp
            ${XRF_TEST_SOURCES}
        )

        set_target_properties(${test_name} PROPERTIES
            CXX_STANDARD 20
            CXX_STANDARD_REQUIRED YES
            CXX_EXTENSIONS NO
        )

        foreach(CompilerFlag ${CompilerFlags})
            set_target_properties(${test_name} PROPERTIES ${CompilerFlag} ${PROJECT_SOURCE_DIR}/bin)
        endforeach()

        IF (APPLE)
            set_target_properties(${test_name} PROPERTIES MACOSX_RPATH TRUE)
        ENDIF()

        if(XRF_TEST_LIBS)
            set(_libs ${XRF_TEST_LIBS})
        else()
            set(_libs ${XRF_TEST_DEFAULT_LIBS})
        endif()

        target_link_libraries(${test_name}
            PRIVATE
                GTest::gtest_main
                ${_libs}
                ${CMAKE_THREAD_LIBS_INIT}
        )

        # DISCOVERY_MODE PRE_TEST enumerates the test cases when ctest runs rather than
        # as a post-build step. That keeps a test binary that fails to start (a missing
        # DLL on Windows, a missing shared lib on Linux) from breaking the *build*, and
        # avoids running every test twice in CI.
        # RESOURCE_LOCK keeps ctest from running two cases of the SAME binary at once.
        # Each test binary owns a fixed-name scratch directory under the system temp dir
        # (and some touch process-global singletons), so without this `ctest -j` races
        # two cases against the same directory and fails spuriously. Different binaries
        # use different scratch names and still run in parallel.
        gtest_discover_tests(${test_name}
            WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
            DISCOVERY_MODE PRE_TEST
            PROPERTIES
                TIMEOUT 300
                RESOURCE_LOCK ${test_name}
        )
    endfunction()

    # --- io ---
    xrf_add_unit_test(test_netcdf_io)
    xrf_add_unit_test(test_hdf5_io)
    xrf_add_unit_test(test_hl_file_io)
    xrf_add_unit_test(test_basic_serializer)
    xrf_add_unit_test(test_csv_io)
    xrf_add_unit_test(test_mca_io)
    xrf_add_unit_test(test_edf_io)
    xrf_add_unit_test(test_aps_import)
    xrf_add_unit_test(test_file_scan)
    xrf_add_unit_test(test_mda_io)
    xrf_add_unit_test(test_hdf5_raii)

    # --- data_struct ---
    xrf_add_unit_test(test_spectra)
    xrf_add_unit_test(test_spectra_line_volume)
    xrf_add_unit_test(test_stream_block)
    xrf_add_unit_test(test_scaler_lookup)
    xrf_add_unit_test(test_fit_parameters)
    xrf_add_unit_test(test_fit_element_map)
    xrf_add_unit_test(test_element_info)
    xrf_add_unit_test(test_detector)
    xrf_add_unit_test(test_analysis_job)
    xrf_add_unit_test(test_quantification_standard)

    # --- fitting / quantification / stats ---
    xrf_add_unit_test(test_gaussian_model)
    xrf_add_unit_test(test_optimizer)
    xrf_add_unit_test(test_fit_routines)
    xrf_add_unit_test(test_quantification_model)
    xrf_add_unit_test(test_correlation_coefficient)

    # --- workflow ---
    xrf_add_unit_test(test_threadpool)
    xrf_add_unit_test(test_distributor)
    xrf_add_unit_test(test_workflow_sources)

    # --- core / cli ---
    # dataset_file_selection.cpp is only compiled into the xrf_maps executable, so the
    # test has to compile it in directly.
    xrf_add_unit_test(test_dataset_file_selection
        SOURCES src/core/dataset_file_selection.cpp)
    xrf_add_unit_test(test_command_line_parser)
    xrf_add_unit_test(test_mem_info)
    xrf_add_unit_test(test_error_log)
endif()
