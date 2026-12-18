/***
Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.

Copyright 2016. UChicago Argonne, LLC. This software was produced
under U.S. Government contract DE-AC02-06CH11357 for Argonne National
Laboratory (ANL), which is operated by UChicago Argonne, LLC for the
U.S. Department of Energy. The U.S. Government has rights to use,
reproduce, and distribute this software.  NEITHER THE GOVERNMENT NOR
UChicago Argonne, LLC MAKES ANY WARRANTY, EXPRESS OR IMPLIED, OR
ASSUMES ANY LIABILITY FOR THE USE OF THIS SOFTWARE.  If software is
modified to produce derivative works, such modified software should
be clearly marked, so as not to confuse it with the version available
from ANL.

Additionally, redistribution and use in source and binary forms, with
or without modification, are permitted provided that the following
conditions are met:

    * Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.

    * Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in
      the documentation and/or other materials provided with the
      distribution.

    * Neither the name of UChicago Argonne, LLC, Argonne National
      Laboratory, ANL, the U.S. Government, nor the names of its
      contributors may be used to endorse or promote products derived
      from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY UChicago Argonne, LLC AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL UChicago
Argonne, LLC OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.
***/

/// Initial Author <2016>: Arthur Glowacki


#ifndef HDF5_IO_H
#define HDF5_IO_H

#include <codecvt>
#include <cmath>
#include <cstdint>
#include <limits>
#include <locale>
#include <list>
#include <mutex>
#include <queue>
#include <future>
#include <map>
#include <stack>
#include <type_traits>
#include "hdf5.h"
#include "io/file/hdf5_raii.h"
#include "io/file/file_scan.h"
#include "data_struct/spectra_volume.h"
#include "data_struct/fit_element_map.h"
#include "data_struct/detector.h"
#include "data_struct/params_override.h"
#include "data_struct/scan_info.h"

#include "core/mem_info.h"
#include "core/defines.h"

#include "data_struct/element_info.h"
#include "data_struct/scaler_lookup.h"

#include "csv_io.h"

#include "core/git_hash.h"

namespace io
{
namespace file
{

#define HDF5_SAVE_VERSION 10.0

#define HDF5_EXCHANGE_VERSION 1.0

enum H5_OBJECTS{H5O_FILE, H5O_GROUP, H5O_DATASPACE, H5O_DATASET, H5O_ATTRIBUTE, H5O_PROPERTY, H5O_DATATYPE};

enum H5_SPECTRA_LAYOUTS {MAPS_RAW, MAPS_V9, MAPS_V10, XSPRESS, APS_SEC20};

enum GSE_CARS_SAVE_VER {UNKNOWN, XRFMAP, XRMMAP};

using ROI_Vec = std::vector<std::pair<int, int>>;

DLL_EXPORT herr_t h5_ext_file_info(hid_t loc_id, const char *name, const H5L_info2_t *linfo, void *opdata);

/// Release one tracked handle, after checking it is still live and still the
/// kind it was recorded as. Returns false (and logs) when it was skipped.
DLL_EXPORT bool h5_close_tracked(hid_t id, H5_OBJECTS obj);

//-----------------------------------------------------------------------------

/// Scope-bound drain for the shared _global_close_map.
///
/// _close_h5_objects() empties the whole stack, which is only correct for the
/// outermost frame: when one tracked operation calls another, the inner
/// wholesale drain also closes the caller's still-in-use handles. This guard
/// records the depth at construction and unwinds only back to it, so a nested
/// operation releases exactly what it pushed, on every exit path.
class DLL_EXPORT Global_Close_Scope
{
public:

    explicit Global_Close_Scope(std::stack<std::pair<hid_t, H5_OBJECTS> >& close_map)
        : _close_map(close_map), _base(close_map.size()) {}

    Global_Close_Scope(const Global_Close_Scope&) = delete;
    Global_Close_Scope& operator=(const Global_Close_Scope&) = delete;

    ~Global_Close_Scope()
    {
        while (_close_map.size() > _base)
        {
            auto obj = _close_map.top();
            _close_map.pop();
            h5_close_tracked(obj.first, obj.second);
        }
    }

private:

    std::stack<std::pair<hid_t, H5_OBJECTS> >& _close_map;
    size_t _base;
};

//-----------------------------------------------------------------------------

template<typename T_real>
int parse_str_val_to_int(std::string start_delim, std::string end_delim, std::string lookup_str)
{
    size_t find_idx = (int)lookup_str.find(start_delim);
    if (find_idx == std::string::npos)
    {
        logW << "Could not find string property start delimeter " << start_delim << "\n";
        return -1;
    }
    std::string leftover = lookup_str.substr(find_idx + start_delim.length());
    find_idx = leftover.find(end_delim); // find end double quote
    if (find_idx == std::string::npos)
    {
        logW << "Could not find spectra sample count end delimeter \"\n";
        return -1;
    }
    std::string str_val = leftover.substr(0, find_idx);
    try
    {
        size_t parsed = 0;
        int value = std::stoi(str_val, &parsed);
        if (parsed != str_val.size())
        {
            logW << "Invalid integer property value " << str_val << "\n";
            return -1;
        }
        return value;
    }
    catch (const std::exception&)
    {
        logW << "Invalid integer property value " << str_val << "\n";
        return -1;
    }
}

//-----------------------------------------------------------------------------

template<typename T_real>
T_real translate_back_sens_num(int value)
{
    if (value == 1)
    {
        return T_real(0.);
    }
    else if (value == 2)
    {
        return T_real(1.);
    }
    else if (value == 5)
    {
        return T_real(2.);
    }
    else if (value == 10)
    {
        return T_real(3.);
    }
    else if (value == 20)
    {
        return T_real(4.);
    }
    else if (value == 50)
    {
        return T_real(5.);
    }
    else if (value == 100)
    {
        return T_real(6.);
    }
    else if (value == 200)
    {
        return T_real(7.);
    }
    else if (value == 500)
    {
        return T_real(8.);
    }
    return T_real(-1.);
}

//-----------------------------------------------------------------------------

template<typename T_real>
T_real translate_back_sens_unit(std::string value)
{
    if (value == "pA/V")
    {
        return T_real(0);
    }
    else if (value == "nA/V")
    {
        return T_real(1);
    }
    else if (value == "uA/V")
    {
        return T_real(2);
    }
    else if (value == "mA/V")
    {
        return T_real(3);
    }
    return T_real (-1);
}

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------

template<typename T_real>
struct Detector_HDF5_Struct
{
    hid_t    dset_id;
    hid_t    dataspace_id;
    std::vector<T_real> buffer;
};

class DLL_EXPORT HDF5_IO
{
public:

    static HDF5_IO* inst();

    ~HDF5_IO();

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_volume(std::string path, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spec_vol == nullptr || detector_num > 3)
        {
            logE << "Invalid spectra volume or detector number.\n";
            return false;
        }

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << " detector : " << detector_num << "\n";

        hid_t    file_id, dset_id, dataspace_id, maps_grp_id, memoryspace_id, memoryspace_meta_id, dset_incnt_id, dset_outcnt_id, dset_rt_id, dset_lt_id;
        hid_t    dataspace_lt_id, dataspace_rt_id, dataspace_inct_id, dataspace_outct_id;
        herr_t   error;
        std::string detector_path;
        std::vector<T_real> buffer;
        hsize_t offset_row[2] = { 0,0 };
        hsize_t count_row[2] = { 0,0 };
        hsize_t offset_meta[3] = { 0,0,0 };
        hsize_t count_meta[3] = { 1,1,1 };


        switch (detector_num)
        {
        case 0:
            detector_path = "data_a";
            break;
        case 1:
            detector_path = "data_b";
            break;
        case 2:
            detector_path = "data_c";
            break;
        case 3:
            detector_path = "data_d";
            break;
        default:
            detector_path = "";
            break;
        }

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "MAPS_RAW", file_id))
            return false;

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, detector_path, maps_grp_id))
            return false;
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, "livetime", maps_grp_id))
            return false;
        dataspace_lt_id = H5Dget_space(dset_lt_id);
        close_map.push({ dataspace_lt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, "realtime", maps_grp_id))
            return false;
        dataspace_rt_id = H5Dget_space(dset_rt_id);
        close_map.push({ dataspace_rt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_incnt_id, H5O_DATASET, close_map, "inputcounts", maps_grp_id))
            return false;
        dataspace_inct_id = H5Dget_space(dset_incnt_id);
        close_map.push({ dataspace_inct_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, "ouputcounts", maps_grp_id))
            return false;
        dataspace_outct_id = H5Dget_space(dset_outcnt_id);
        close_map.push({ dataspace_outct_id, H5O_DATASPACE });

        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logW << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Could not get dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {
            //logI<<"dims ["<<i<<"] ="<<dims_in[i]<< "\n";
            offset[i] = 0;
            count[i] = dims_in[i];
        }

        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0 ||
            dims_in[0] > std::numeric_limits<size_t>::max() / dims_in[2])
        {
            _close_h5_objects(close_map);
            logE << "Invalid or overflowing spectra dimensions.\n";
            return false;
        }
        buffer.resize(static_cast<size_t>(dims_in[0] * dims_in[2])); // spectra_size x cols
        count_row[0] = dims_in[0];
        count_row[1] = dims_in[2];

        /* TODO: maybe use greatest size (like xpress) becaue x_axis and y_axis will be diff than images size
            size_t greater_rows = std::max(spec_vol->rows() , dims_in[1]);
            size_t greater_cols = std::max(spec_vol->cols() , dims_in[2]);
            size_t greater_channels = std::max(spec_vol->samples_size() , dims_in[0]);
        */
        /* Bug fix: mda files has dims_in[2] as one value, hdf5 has a larger value but all zeros, use mda size.
            if(spec_vol->rows() < dims_in[1] || spec_vol->cols() < dims_in[2] || spec_vol->samples_size() < dims_in[0])
            {
                spec_vol->resize_and_zero(dims_in[1], dims_in[2], dims_in[0]);
            }
        */
        count[1] = 1; //1 row

        memoryspace_id = H5Screate_simple(2, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;

        offset_meta[0] = detector_num;
        const size_t rows_to_read = std::min(spec_vol->rows(), static_cast<size_t>(dims_in[1]));
        const size_t cols_to_read = std::min(spec_vol->cols(), static_cast<size_t>(dims_in[2]));
        bool all_reads_ok = true;
        for (size_t row = 0; row < rows_to_read; row++)
        {
            offset[1] = row;
            offset_meta[1] = row;

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, count.data(), nullptr);
            error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());

            if (error > -1)
            {
                for (size_t col = 0; col < cols_to_read; col++)
                {
                    offset_meta[2] = col;
                    data_struct::Spectra<T_real>* spectra = &((*spec_vol)[row][col]);

                    H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, &live_time);
                    spectra->elapsed_livetime(live_time);

                    H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, &real_time);
                    spectra->elapsed_realtime(real_time);

                    H5Sselect_hyperslab(dataspace_inct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_incnt_id, memoryspace_meta_id, dataspace_inct_id, H5P_DEFAULT, &in_cnt);
                    spectra->input_counts(in_cnt);

                    H5Sselect_hyperslab(dataspace_outct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outct_id, H5P_DEFAULT, &out_cnt);
                    spectra->output_counts(out_cnt);

                    spectra->recalc_elapsed_livetime();

                    const size_t samples_to_copy = std::min(static_cast<size_t>(spectra->size()), static_cast<size_t>(count_row[0]));
                    for (size_t s = 0; s < samples_to_copy; s++)
                    {
                        (*spectra)[s] = buffer[(count_row[1] * s) + col];
                    }
                    //logD<<"saved col "<<col<<"\n";
                }

                //logD<<"read row "<<row<<"\n";
            }
            else
            {
                logE << "reading row " << row << "\n";
                all_reads_ok = false;
            }
        }


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return all_reads_ok;

    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_volume_with_callback(std::string path, const std::vector<size_t>& detector_num_arr, data_struct::IO_Callback_Func_Def<T_real> callback_func, void* user_data)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (detector_num_arr.empty() || !callback_func)
        {
            logE << "At least one detector and a callback are required.\n";
            return false;
        }
        if (std::any_of(detector_num_arr.begin(), detector_num_arr.end(),
                        [](size_t detector_num) { return detector_num > 3; }))
        {
            logE << "Detector number is out of range.\n";
            return false;
        }

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();
        std::map<size_t, struct Detector_HDF5_Struct<T_real>> detector_hid_map;

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        hid_t    file_id, maps_grp_id, memoryspace_id, memoryspace_meta_id, dset_incnt_id, dset_outcnt_id, dset_rt_id, dset_lt_id;
        hid_t    dataspace_lt_id, dataspace_rt_id, dataspace_inct_id, dataspace_outct_id;
        herr_t   error = -1;
        std::string detector_path;
        hsize_t offset_row[2] = { 0,0 };
        hsize_t count_row[2] = { 0,0 };
        hsize_t offset_meta[3] = { 0,0,0 };
        hsize_t count_meta[3] = { 1,1,1 };

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "MAPS_RAW", file_id))
            return false;
        for (size_t detector_num : detector_num_arr)
        {
            detector_hid_map.insert({ detector_num, Detector_HDF5_Struct<T_real>() });

            switch (detector_num)
            {
            case 0:
                detector_path = "data_a";
                break;
            case 1:
                detector_path = "data_b";
                break;
            case 2:
                detector_path = "data_c";
                break;
            case 3:
                detector_path = "data_d";
                break;
            default:
                detector_path = "";
                break;
            }


            if (false == _open_h5_object(detector_hid_map[detector_num].dset_id, H5O_DATASET, close_map, detector_path, maps_grp_id))
                return false;
            detector_hid_map[detector_num].dataspace_id = H5Dget_space(detector_hid_map[detector_num].dset_id);
            close_map.push({ detector_hid_map[detector_num].dataspace_id, H5O_DATASPACE });
        }

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, "livetime", maps_grp_id))
            return false;
        dataspace_lt_id = H5Dget_space(dset_lt_id);
        close_map.push({ dataspace_lt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, "realtime", maps_grp_id))
            return false;
        dataspace_rt_id = H5Dget_space(dset_rt_id);
        close_map.push({ dataspace_rt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_incnt_id, H5O_DATASET, close_map, "inputcounts", maps_grp_id))
            return false;
        dataspace_inct_id = H5Dget_space(dset_incnt_id);
        close_map.push({ dataspace_inct_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, "ouputcounts", maps_grp_id))
            return false;
        dataspace_outct_id = H5Dget_space(dset_outcnt_id);
        close_map.push({ dataspace_outct_id, H5O_DATASPACE });


        int rank = H5Sget_simple_extent_ndims(detector_hid_map[detector_num_arr[0]].dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logE << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);

        int status_n = H5Sget_simple_extent_dims(detector_hid_map[detector_num_arr[0]].dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {

            offset[i] = 0;
            count[i] = dims_in[i];
        }

        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0 ||
            dims_in[0] > std::numeric_limits<size_t>::max() / dims_in[2])
        {
            _close_h5_objects(close_map);
            logE << "Invalid or overflowing spectra dimensions.\n";
            return false;
        }

        for (size_t detector_num : detector_num_arr)
        {
            const int detector_rank = H5Sget_simple_extent_ndims(detector_hid_map[detector_num].dataspace_id);
            std::vector<hsize_t> detector_dims(3, 0);
            if (detector_rank != 3 ||
                H5Sget_simple_extent_dims(detector_hid_map[detector_num].dataspace_id,
                                          detector_dims.data(), nullptr) < 0 ||
                detector_dims != dims_in)
            {
                _close_h5_objects(close_map);
                logE << "Detector datasets have inconsistent dimensions.\n";
                return false;
            }
            detector_hid_map[detector_num].buffer.resize(static_cast<size_t>(dims_in[0] * dims_in[2]));
        }
        count_row[0] = dims_in[0];
        count_row[1] = dims_in[2];

        //if(spec_vol->rows() < dims_in[1] || spec_vol->cols() < dims_in[2] || spec_vol->samples_size() < dims_in[0])
        //{
        //    spec_vol->resize(dims_in[1], dims_in[2], dims_in[0]);
        //}

        count[1] = 1; //1 row

        memoryspace_id = H5Screate_simple(2, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;

        bool all_reads_ok = true;
        for (size_t row = 0; row < dims_in[1]; row++)
        {
            offset[1] = row;
            offset_meta[1] = row;

            bool row_reads_ok = true;
            for (size_t detector_num : detector_num_arr)
            {
                H5Sselect_hyperslab(detector_hid_map[detector_num].dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, count.data(), nullptr);
                error = _read_h5d<T_real>(detector_hid_map[detector_num].dset_id, memoryspace_id, detector_hid_map[detector_num].dataspace_id, H5P_DEFAULT, detector_hid_map[detector_num].buffer.data());
                row_reads_ok = row_reads_ok && error >= 0;
            }

            if (row_reads_ok)
            {
                for (size_t col = 0; col < count_row[1]; col++)
                {
                    offset_meta[2] = col;

                    for (size_t detector_num : detector_num_arr)
                    {
                        offset_meta[0] = detector_num;
                        data_struct::Spectra<T_real>* spectra = new data_struct::Spectra<T_real>(dims_in[0]);

                        H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, &live_time);
                        spectra->elapsed_livetime(live_time);

                        H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, &real_time);
                        spectra->elapsed_realtime(real_time);

                        H5Sselect_hyperslab(dataspace_inct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_incnt_id, memoryspace_meta_id, dataspace_inct_id, H5P_DEFAULT, &in_cnt);
                        spectra->input_counts(in_cnt);

                        H5Sselect_hyperslab(dataspace_outct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outct_id, H5P_DEFAULT, &out_cnt);
                        spectra->output_counts(out_cnt);

                        for (size_t s = 0; s < count_row[0]; s++)
                        {
                            (*spectra)[s] = detector_hid_map[detector_num].buffer[(count_row[1] * s) + col];
                        }
                        callback_func(row, col, dims_in[1], count_row[1], detector_num, spectra, user_data);
                    }
                }

            }
            else
            {
                logE << "reading row " << row << "\n";
                all_reads_ok = false;
            }
        }


        detector_hid_map.clear();

        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
	bool load_spectra_volume_emd_with_callback(std::string path, const std::vector<size_t>& detector_num_arr, data_struct::IO_Callback_Func_Def<T_real> callback_func, void* user_data)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        //TDOO: change to unique_lock so we can unlock and allow stream saver to be called


        if (detector_num_arr.empty() || !callback_func)
        {
            logE << "At least one frame and a callback are required.\n";
            return false;
        }

        const std::string STR_BINCOUNT = "\"bincount\": \"";
        const std::string STR_WIDTH = "\"Width\": \"";
        const std::string STR_HEIGHT = "\"Height\": \"";

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        int height = -1;
        int width = -1;

        hsize_t start_offset = 0;

        hid_t    file_id, maps_grp_id, memoryspace_id, spectra_grp_id, dataset_id, acqui_id, frame_id, meta_id;
        hid_t    image_grp_id, image_hash_grp_id, image_id, image_ds_id;
        hid_t    dataspace_id, dataspace_acqui_id, dataspace_frame_id, dataspace_meta_id;
        herr_t   error;
        std::string detector_path;
        hsize_t image_dims[3] = { 0,0,0 };
        char str_grp_name[2048] = { 0 };
        size_t frame = detector_num_arr[0];
        size_t frame_idx = 0;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;


        if (false == _open_h5_object(image_grp_id, H5O_GROUP, close_map, "/Data/Image", file_id))
            return false;

        // get hash group name for first image
        error = H5Gget_objname_by_idx(image_grp_id, 0, str_grp_name, 2048);

        if (false == _open_h5_object(image_hash_grp_id, H5O_GROUP, close_map, std::string(str_grp_name), image_grp_id))
            return false;

        if (false == _open_h5_object(image_id, H5O_DATASET, close_map, "Data", image_hash_grp_id))
            return false;
        image_ds_id = H5Dget_space(image_id);
        close_map.push({ image_ds_id, H5O_DATASPACE });

        const int image_rank = H5Sget_simple_extent_ndims(image_ds_id);
        error = image_rank >= 2 && image_rank <= 3
                    ? H5Sget_simple_extent_dims(image_ds_id, &image_dims[0], nullptr)
                    : -1;
        if (error > -1 && image_dims[0] <= static_cast<hsize_t>(std::numeric_limits<int>::max()) &&
            image_dims[1] <= static_cast<hsize_t>(std::numeric_limits<int>::max()))
        {
            width = image_dims[0];
            height = image_dims[1];
        }
        else
        {
            logE << "Could not get image dimensions from /Data/Image/" << str_grp_name << "/Data\n ";
            _close_h5_objects(close_map);
            return false;
        }


        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/Data/SpectrumStream", file_id))
            return false;

        error = H5Gget_objname_by_idx(maps_grp_id, 0, str_grp_name, 2048);

        if (false == _open_h5_object(spectra_grp_id, H5O_GROUP, close_map, std::string(str_grp_name), maps_grp_id))
            return false;

        if (false == _open_h5_object(dataset_id, H5O_DATASET, close_map, "Data", spectra_grp_id))
            return false;
        dataspace_id = H5Dget_space(dataset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(acqui_id, H5O_DATASET, close_map, "AcquisitionSettings", spectra_grp_id))
            return false;
        dataspace_acqui_id = H5Dget_space(acqui_id);
        close_map.push({ dataspace_acqui_id, H5O_DATASPACE });

        if (frame > 0)
        {
            if (false == _open_h5_object(frame_id, H5O_DATASET, close_map, "FrameLocationTable", spectra_grp_id))
                return false;
            dataspace_frame_id = H5Dget_space(frame_id);
            close_map.push({ dataspace_frame_id, H5O_DATASPACE });

            hsize_t frame_dims[2] = { 0,0 };
            const int frame_rank = H5Sget_simple_extent_ndims(dataspace_frame_id);
            error = frame_rank == 2
                        ? H5Sget_simple_extent_dims(dataspace_frame_id, &frame_dims[0], nullptr)
                        : -1;

            if (error >= 0 && frame_dims[1] == 1 && frame < frame_dims[0])
            {
                std::vector<int> frames(frame_dims[0]);
                //read frames
                hid_t frame_memoryspace_id = H5Screate_simple(2, frame_dims, nullptr);
                if (frame_memoryspace_id < 0)
                {
                    _close_h5_objects(close_map);
                    return false;
                }
                close_map.push({ frame_memoryspace_id, H5O_DATASPACE });
                error = H5Dread(frame_id, H5T_NATIVE_INT, frame_memoryspace_id, dataspace_frame_id, H5P_DEFAULT, frames.data());
                if (error < 0 || frames[frame] < 0)
                {
                    _close_h5_objects(close_map);
                    logE << "Could not read a valid frame offset.\n";
                    return false;
                }
                start_offset = static_cast<hsize_t>(frames[frame]);
            }
            else
            {
                logW << " detector_num_arr[0] " << frame << " > Max Frames" << frame_dims[0] << ". Setting frame_num_start = 0\n";
            }

        }
        if (false == _open_h5_object(meta_id, H5O_DATASET, close_map, "Metadata", spectra_grp_id))
            return false;
        dataspace_meta_id = H5Dget_space(meta_id);
        close_map.push({ dataspace_meta_id, H5O_DATASPACE });

        hid_t ftype = H5Dget_type(acqui_id);
        close_map.push({ ftype, H5O_DATATYPE });
        if (ftype < 0 || H5Tget_class(ftype) != H5T_STRING ||
            H5Sget_simple_extent_npoints(dataspace_acqui_id) != 1)
        {
            _close_h5_objects(close_map);
            logE << "AcquisitionSettings must contain exactly one string.\n";
            return false;
        }

        std::string str_acqui;
        const htri_t is_variable_string = H5Tis_variable_str(ftype);
        if (is_variable_string < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (is_variable_string > 0)
        {
            char* acquisition = nullptr;
            error = H5Dread(acqui_id, ftype, H5S_ALL, H5S_ALL, H5P_DEFAULT, &acquisition);
            if (error < 0 || acquisition == nullptr)
            {
                _close_h5_objects(close_map);
                return false;
            }
            str_acqui.assign(acquisition);
            H5free_memory(acquisition);
        }
        else
        {
            const size_t acquisition_size = H5Tget_size(ftype);
            if (acquisition_size == 0 || acquisition_size > 1024 * 1024)
            {
                _close_h5_objects(close_map);
                logE << "AcquisitionSettings string is too large.\n";
                return false;
            }
            std::vector<char> acquisition(acquisition_size + 1, '\0');
            error = H5Dread(acqui_id, ftype, H5S_ALL, H5S_ALL, H5P_DEFAULT, acquisition.data());
            if (error < 0)
            {
                _close_h5_objects(close_map);
                return false;
            }
            auto string_end = std::find(acquisition.begin(), acquisition.begin() + acquisition_size, '\0');
            str_acqui.assign(acquisition.begin(), string_end);
        }

        //prase bincount/samples width and height
        int samples = parse_str_val_to_int<T_real>(STR_BINCOUNT, "\"", str_acqui);
        //int height = parse_str_val_to_int(STR_HEIGHT, "\"", str_acqui);; //wrong place, this data is incorrect
        //int width = parse_str_val_to_int(STR_WIDTH, "\"", str_acqui);; // need to read image size in from /Data/Image/...

        if (samples <= 0 || samples > static_cast<int>(std::numeric_limits<unsigned short>::max()) ||
            height <= 0 || width <= 0)
        {
            logE << "Unknown spectra volume size Width: " << width << " Height: " << height << " Samples: " << samples << "\n";
            _close_h5_objects(close_map);
            return false;
        }


        const int stream_rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (stream_rank != 2)
        {
            _close_h5_objects(close_map);
            logE << "Spectrum stream dataset rank must be 2.\n";
            return false;
        }
        const size_t rank = static_cast<size_t>(stream_rank);
        std::vector<unsigned short> buffer;
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        std::vector<hsize_t> chunk_dims(rank);

        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (size_t i = 0; i < rank; i++)
        {

            offset[i] = 0;
            count[i] = dims_in[i];
        }

        hid_t dcpl_id = H5Dget_create_plist(dataset_id);
        if (dcpl_id < 0 || H5Pget_layout(dcpl_id) != H5D_CHUNKED ||
            H5Pget_chunk(dcpl_id, static_cast<int>(rank), chunk_dims.data()) < 0 ||
            chunk_dims[0] == 0 || chunk_dims[1] != 1)
        {
            if (dcpl_id >= 0) H5Pclose(dcpl_id);
            _close_h5_objects(close_map);
            logE << "Unsupported spectrum stream chunk layout.\n";
            return false;
        }
        close_map.push({ dcpl_id, H5O_PROPERTY });
        buffer.resize(static_cast<size_t>(chunk_dims[0]));

        if (start_offset > count[0])
        {
            logW << " frame start offset: " << start_offset << " > dataset count: " << count[0] << ". Setting start offset = 0\n.";
            start_offset = 0;
        }

        memoryspace_id = H5Screate_simple(static_cast<int>(rank), chunk_dims.data(), nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset.data(), nullptr, chunk_dims.data(), nullptr);

        size_t read_leftover = (count[0] - start_offset) % chunk_dims[0];
        size_t read_amt = (count[0] - start_offset) / chunk_dims[0];

        int row = 0;
        int col = 0;

        T_real incnt = 0.0;
        T_real outcnt = 0.0;
        T_real elt = 1.0;
        offset[0] = start_offset; // start of frame offset
        data_struct::Spectra<T_real>* spectra = new data_struct::Spectra<T_real>(samples);
        for (size_t i = 0; i < read_amt; i++)
        {

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, chunk_dims.data(), nullptr);
            error = H5Dread(dataset_id, H5T_NATIVE_USHORT, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());
            offset[0] += chunk_dims[0];

            if (error > -1)
            {
                for (hsize_t j = 0; j < chunk_dims[0]; j++)
                {
                    //check for delim to move to new spectra
                    if (buffer[j] == 65535)
                    {
                        spectra->input_counts(incnt);
                        spectra->output_counts(outcnt);
                        spectra->elapsed_livetime(elt);
                        incnt = 0.0;
                        outcnt = 0.0;

                        callback_func(row, col, height, width, frame, spectra, user_data);
                        col++;
                        if (col >= width)
                        {
                            col = 0;
                            row++;
                            logI << "Reading row " << row << " of " << height << "\n";
                        }
                        if (row >= height)
                        {
                            col = 0;
                            row = 0;
                            frame_idx++;
                            if (frame_idx >= detector_num_arr.size())
                            {

                                _close_h5_objects(close_map);

                                end = std::chrono::system_clock::now();
                                std::chrono::duration<double> elapsed_seconds = end - start;
                                //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

                                logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

                                return true;
                            }
                            frame = detector_num_arr[frame_idx];
                        }
                        spectra = new data_struct::Spectra<T_real>(samples);
                    }
                    else
                    {
                        if (buffer[j] >= static_cast<unsigned short>(samples))
                        {
                            delete spectra;
                            _close_h5_objects(close_map);
                            logE << "Spectrum stream channel is out of range.\n";
                            return false;
                        }
                        (*spectra)[buffer[j]] += 1.0;
                        incnt += 1.0;
                        outcnt += 1.0;
                    }
                }
            }
            else
            {
                logE << "reading chunk " << i << " of " << read_amt << "\n";
            }

        }

        if (read_leftover > 0)
        {
            chunk_dims[0] = read_leftover;
            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, chunk_dims.data(), nullptr);
            hid_t tail_memoryspace_id = H5Screate_simple(static_cast<int>(rank), chunk_dims.data(), nullptr);
            if (tail_memoryspace_id < 0)
            {
                delete spectra;
                _close_h5_objects(close_map);
                return false;
            }
            close_map.push({ tail_memoryspace_id, H5O_DATASPACE });
            error = H5Dread(dataset_id, H5T_NATIVE_USHORT, tail_memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());
            if (error < 0)
            {
                delete spectra;
                _close_h5_objects(close_map);
                logE << "reading last chunk \n";
                return false;
            }
            for (hsize_t j = 0; j < read_leftover; j++)
            {
                //check for delim to move to new spectra
                if (buffer[j] == 65535)
                {
                    callback_func(row, col, height, width, frame, spectra, user_data);
                    col++;
                    if (col >= width)
                    {
                        col = 0;
                        row++;
                        logI << "Reading row " << row << " of " << height << "\n";
                    }
                    if (row >= height)
                    {
                        col = 0;
                        row = 0;
                        frame++;
                    }
                    spectra = new data_struct::Spectra<T_real>(samples);
                }
                else
                {
                    if (buffer[j] >= static_cast<unsigned short>(samples))
                    {
                        delete spectra;
                        _close_h5_objects(close_map);
                        logE << "Spectrum stream channel is out of range.\n";
                        return false;
                    }
                    (*spectra)[buffer[j]] += 1.0;
                }
            }
        }

        // No delimiter transferred ownership of the final partial spectrum.
        delete spectra;


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_vol_apsu(std::string path, std::string filename, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol, data_struct::ArrayXXr<T_real> &interferometer_avg, [[maybe_unused]] data_struct::Scan_Info<T_real> &scan_info, data_struct::ISN_XRF_DETECTOR isn_det_type, [[maybe_unused]] bool logerr = true)
    {
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t    file_id = -1, xspres_grp_id = -1;
        hid_t ss_grp_id = -1, tetra_grp_id = -1;
        hid_t ss_id = -1;
        bool load_ss = true;
        bool load_tetra = true;
        
        const size_t intf_ctr_idx = 1;
        const size_t array_ctr_idx = 2;

        std::vector<std::string> raw_xrf_files;
        std::vector<std::string> raw_interf_files; 
        std::string base_filename = filename.substr(0, filename.length() - 3); // remove .h5
        std::string me7_path = path + "Raw"+ DIR_END_CHAR + base_filename + DIR_END_CHAR + "ME7";
        std::string ray_path = path + "Raw"+ DIR_END_CHAR + base_filename + DIR_END_CHAR + "RAYSPEC";
        std::string ipath = path + "Raw"+ DIR_END_CHAR + base_filename + DIR_END_CHAR + "SOCKETSERVER";

        std::string xpath = me7_path;
        if(isn_det_type == ISN_XRF_DETECTOR::RAYSPEC)
        {
          xpath = ray_path;
        }
        Eigen::Index interferometer_amt = 0;
    
        std::map<int, Spectra_Line<T_real>> spectra_rows;
        std::map<int, data_struct::ArrayTr<T_real> > interferometer_rows;

        scan_info.meta_info.x_axis.setZero(1,1);
        scan_info.meta_info.x_axis(0,0) = -1;
        scan_info.meta_info.y_axis.setZero(1,1);
        scan_info.meta_info.y_axis(0,0) = -1;
        {
            std::lock_guard<std::mutex> lock(_mutex);
            if (false == _open_h5_object(file_id, H5O_FILE, close_map, path+filename, -1))
            {
                return false;
            }
            
            if (false == _open_h5_object(xspres_grp_id, H5O_GROUP, close_map, "/detectors/XRF_ME7", file_id, false, false))
            {
                if (false == _open_h5_object(xspres_grp_id, H5O_GROUP, close_map, "/detectors/XRF_RS", file_id, false, false))
                {
                    if (false == _open_h5_object(xspres_grp_id, H5O_GROUP, close_map, "/detectors/ME7", file_id, false, false))
                    {
                        // try file search 
                        logI<<"searching for spectra files: "<<xpath<<"\n";
                        raw_xrf_files = File_Scan::inst()->find_all_dataset_files(xpath, base_filename);
                        if(raw_xrf_files.size() == 0)
                        {
                            // try to lower for file names only
                            std::transform(base_filename.begin(), base_filename.end(), base_filename.begin(), [](unsigned char c) { return std::tolower(c); });
                            raw_xrf_files = File_Scan::inst()->find_all_dataset_files(xpath, base_filename);
                            if(raw_xrf_files.size() == 0)
                            {
                                // file_id is open at this point; the other
                                // error exits in this function already drain.
                                _close_h5_objects(close_map);
                                return false;
                            }
                        }
                    }
                }
            }
        
            if(raw_xrf_files.size() == 0)
            {
                if (false == _open_h5_object(ss_grp_id, H5O_GROUP, close_map, "/detectors/SOCKETSERVER", file_id, false, false))
                {
                    logW<<"Could not open /detectors/SOCKETSERVER link\n";
                    load_ss = false;
                }
            }
            else
            {
                raw_interf_files = File_Scan::inst()->find_all_dataset_files(ipath, base_filename);
                if(raw_interf_files.size() == 0)
                {
                    logW<<"Could not find SOCKETSERVER files\n";
                    load_ss = false;
                }
            }

            if(raw_xrf_files.size() == 0)
            {
                if (false == _open_h5_object(tetra_grp_id, H5O_GROUP, close_map, "/detectors/TETRAMM1", file_id, false, false))
                {
                    logW<<"Could not open /detectors/TETRAMM1 link\n";
                    load_tetra = false;
                }
            }
            else
            {

            }

            std::string base_name = filename;
            size_t idx = filename.rfind("_master.h5");;
            if(idx != std::string::npos)
            {
                base_name = filename.substr(0, idx);
            }
            std::map<std::string, hid_t> ext_links;
            std::map<std::string, hid_t> ss_ext_links;
            std::map<std::string, hid_t> tetra_ext_links;
            if(raw_xrf_files.size() > 0)
            {
                hid_t f_id = -1;
                for(auto itr: raw_xrf_files)
                {
                    if (_open_h5_object(f_id, H5O_FILE, close_map, xpath + DIR_END_CHAR + itr, -1, false, false))
                    {
                        ext_links[itr] = f_id;
                    }
                }
            }
            else
            {
                H5Literate2(xspres_grp_id, H5_INDEX_NAME, H5_ITER_INC, NULL, h5_ext_file_info, &ext_links);
                // h5_ext_file_info hands back H5Gopen2 ids that nothing else
                // tracks. Record them so every exit path releases them, and
                // so they are closed as groups rather than as files.
                for (const auto& itr : ext_links)
                {
                    close_map.push({ itr.second, H5O_GROUP });
                }
            }
            if(load_ss)
            {
                if(raw_interf_files.size() > 0)
                {
                    hid_t f_id = -1;
                    for(auto itr: raw_interf_files)
                    {
                        if (_open_h5_object(f_id, H5O_FILE, close_map, ipath + DIR_END_CHAR + itr, -1, false, false))
                        {
                            ss_ext_links[itr] = f_id;
                        }
                    }
                }
                else
                {
                    H5Literate2(ss_grp_id, H5_INDEX_NAME, H5_ITER_INC, NULL, h5_ext_file_info, &ss_ext_links);
                    for (const auto& itr : ss_ext_links)
                    {
                        close_map.push({ itr.second, H5O_GROUP });
                    }
                }
                for(auto itr :  ss_ext_links)
                {
                    // load only the first one socketserver data
                    logI<<"Loading interferometer information from "<<itr.first<<"\n";
                    bool load_val = _open_h5_object(ss_id, H5O_DATASET, close_map, "data/data", itr.second, false, false);
                    if(false == load_val)
                    {
                        load_val = _open_h5_object(ss_id, H5O_DATASET, close_map, "entry/data/data", itr.second, false, false);
                    }
                    if(load_val)
                    {
                        hid_t dataspace_id = H5Dget_space(ss_id);
                        if (dataspace_id < 0)
                        {
                            _close_h5_objects(close_map);
                            logE << "Could not open the interferometer dataspace.\n";
                            return false;
                        }
                        close_map.push({ dataspace_id, H5O_DATASPACE });
                        int rank = H5Sget_simple_extent_ndims(dataspace_id);
                        if (rank != 2)
                        {
                            _close_h5_objects(close_map);
                            logE <<  "Unknown interferometer layout. Rank is not 2\n";
                            return false;
                        }
                        std::vector<hsize_t> dims_in(rank);
                        hsize_t offset[2] = {0,0};
                        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
                        const hsize_t max_eigen_size = static_cast<hsize_t>(std::numeric_limits<Eigen::Index>::max());
                        if (status_n < 0 || dims_in[0] == 0 || dims_in[1] <= array_ctr_idx ||
                            dims_in[0] > max_eigen_size ||
                            dims_in[1] > max_eigen_size || dims_in[0] > max_eigen_size / dims_in[1])
                        {
                            _close_h5_objects(close_map);
                            logE << "Invalid interferometer dimensions. Expected a non-empty rank-2 "
                                 << "dataset with at least " << (array_ctr_idx + 1) << " columns.\n";
                            return false;
                        }

                        const Eigen::Index dataset_interferometer_amt = static_cast<Eigen::Index>(dims_in[1]);
                        if (interferometer_amt != 0 && interferometer_amt != dataset_interferometer_amt)
                        {
                            _close_h5_objects(close_map);
                            logE << "Interferometer datasets have inconsistent column counts.\n";
                            return false;
                        }
                        interferometer_amt = dataset_interferometer_amt;

                        data_struct::ArrayXXr<T_real> interferometer_row;
                        interferometer_row.resize(dims_in[0], dims_in[1]);
                        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, dims_in.data(), nullptr);
                        if(_read_h5d<T_real>(ss_id, dataspace_id, dataspace_id, H5P_DEFAULT, interferometer_row.data()) == 0)
                        {
                            
                            for(Eigen::Index c = 0; c < interferometer_row.rows(); c++)
                            {
                                data_struct::ArrayTr<T_real> irow;
                                irow.resize(interferometer_row.cols());
                                for(Eigen::Index ii = 0; ii < interferometer_row.cols(); ii++)
                                {
                                    irow[ii] = interferometer_row(c, ii);
                                }

                                const long double ii_value = static_cast<long double>(irow[intf_ctr_idx]);
                                const long double arr_value = static_cast<long double>(irow[array_ctr_idx]);
                                const long double max_counter = static_cast<long double>(std::numeric_limits<int>::max());
                                if (!std::isfinite(ii_value) || !std::isfinite(arr_value) ||
                                    ii_value < 0 || arr_value < 0 ||
                                    ii_value > max_counter || arr_value > max_counter ||
                                    std::trunc(ii_value) != ii_value || std::trunc(arr_value) != arr_value)
                                {
                                    logW << "Skipping interferometer row with invalid counter values.\n";
                                    continue;
                                }

                                const int ii_idx = static_cast<int>(ii_value);
                                interferometer_rows[ii_idx] = irow;
                            }
                        }
                    }
                }
            }

            if(interferometer_rows.empty())
            {
                _close_h5_objects(close_map);
                logE <<  "Could not load any interferometer data.\n";
                return false;
            }

            int max_array_counter = -1;
            for (const auto& [ii_idx, irow] : interferometer_rows)
            {
                (void)ii_idx;
                if (irow.size() != interferometer_amt)
                {
                    _close_h5_objects(close_map);
                    logE << "Interferometer rows have inconsistent column counts.\n";
                    return false;
                }
                max_array_counter = std::max(max_array_counter, static_cast<int>(irow[array_ctr_idx]));
            }

            // The highest counter value is the terminal transition after the
            // last Xspress3 point, so it is the output count rather than an
            // output row index. Preserve that acquisition convention while
            // checking the value before using it as an allocation size.
            if (max_array_counter <= 0 ||
                static_cast<uintmax_t>(max_array_counter) >
                    static_cast<uintmax_t>(std::numeric_limits<Eigen::Index>::max()))
            {
                _close_h5_objects(close_map);
                logE << "Interferometer array counter is out of range.\n";
                return false;
            }

            const Eigen::Index array_counter_count = static_cast<Eigen::Index>(max_array_counter);
            if (array_counter_count <= 0 ||
                static_cast<size_t>(array_counter_count) > interferometer_rows.size())
            {
                _close_h5_objects(close_map);
                logE << "Interferometer array counters are sparse or out of range.\n";
                return false;
            }

            interferometer_avg.setZero(array_counter_count, interferometer_amt);
            std::vector<size_t> interferometer_counts(static_cast<size_t>(array_counter_count), 0);

            // Iterate over rows that actually exist instead of assuming that
            // interferometer counters begin at one and are contiguous.
            for (const auto& [ii_idx, irow] : interferometer_rows)
            {
                (void)ii_idx;
                const Eigen::Index arr_idx = static_cast<Eigen::Index>(irow[array_ctr_idx]);
                if (arr_idx == array_counter_count)
                {
                    continue;
                }
                if (arr_idx < 0 || arr_idx >= array_counter_count)
                {
                    _close_h5_objects(close_map);
                    logE << "Interferometer array counter is out of range.\n";
                    return false;
                }
                size_t& count = interferometer_counts[static_cast<size_t>(arr_idx)];
                if (count == 0)
                {
                    for (Eigen::Index c = 0; c < 3; c++)
                    {
                        interferometer_avg(arr_idx, c) = irow[c];
                    }
                }
                for (Eigen::Index c = 3; c < interferometer_amt; c++)
                {
                    interferometer_avg(arr_idx, c) += irow[c];
                }
                count++;
            }

            size_t missing_array_counters = 0;
            for (Eigen::Index arr_idx = 0; arr_idx < array_counter_count; arr_idx++)
            {
                const size_t count = interferometer_counts[static_cast<size_t>(arr_idx)];
                if (count == 0)
                {
                    missing_array_counters++;
                }
                else if (count > 1)
                {
                    for (Eigen::Index c = 3; c < interferometer_amt; c++)
                    {
                        interferometer_avg(arr_idx, c) /= static_cast<T_real>(count);
                    }
                }
            }
            if (missing_array_counters > 0)
            {
                logW << "Interferometer data is missing " << missing_array_counters
                     << " array counter entries; corresponding output rows remain zero.\n";
            }
            interferometer_rows.clear(); 
            /*
            if(load_tetra)
            {
                
                H5Literate2(tetra_grp_id, H5_INDEX_NAME, H5_ITER_INC, NULL, h5_ext_file_info, &tetra_ext_links);
                for(auto itr :  tetra_ext_links)
                {
                    // load tetramm data
                }
                    
            }
            */
            /*
            int out_num_cols = 0;
            for(auto itr :  ext_links)
            {
                if(false == _xspress3_line_get_num_cols(itr.second, out_num_cols))
                {
                    _close_h5_objects(close_map);
                    logE << "Failed to get number of columns in xspress3 dataset. Can not read in data.\n";
                    return false;
                }
                break;
            }
            */
            bool first = true;
            for(auto itr :  ext_links)
            {
                int i = -1;
                //std::string search_name = base_name + "_" + std::to_string(i) + ".hdf5"; 
                //logI<< "searching "<< search_name << "\n";
                //logI<< "loading "<< fname << "\n";
                size_t lpos = itr.first.find_last_of('_');
                if(lpos != std::string::npos)
                {
                    std::string srow = itr.first.substr(lpos + 1, itr.first.length() -(lpos+4)); //-3 to take off '.h5'
                    try
                    {
                        i = std::stoi(srow);
                    }
                    catch(const std::exception& e)
                    {
                        logE << e.what() << '\n';
                    }                
                }
                if(i>0)
                {
                    std::unordered_map<std::string, std::shared_ptr<Scaler_Map<T_real>>> scalers_line;
                    data_struct::Spectra_Line<T_real> spec_row;
                    if(_load_spectra_line_xspress3(itr.second, detector_num, &spec_row, scalers_line))
                    {
                        if(first)
                        {
                            spec_vol->resize_and_zero(1, array_counter_count, spec_row.samples_size());
                            // set this for initializeing scalers
                            scan_info.meta_info.requested_rows = 1;
                            scan_info.meta_info.requested_cols = array_counter_count;
                            scan_info.initialize_scaler_map(STR_ARRAY_COUNTER);
                            scan_info.initialize_scaler_map(STR_RESET_TICKS);
                            scan_info.initialize_scaler_map(STR_RESET_COUNT);
                            scan_info.initialize_scaler_map(STR_EVENT_WIDTH);
                            scan_info.initialize_scaler_map(STR_WINDOW0);
                            scan_info.initialize_scaler_map(STR_WINDOW1);
                            scan_info.initialize_scaler_map(STR_DEADTIME_PERC);
                            scan_info.initialize_scaler_map(STR_DEADTIME_FACT);
                            scan_info.initialize_scaler_map(STR_PILEUP_LINES);
                            // now set it to how many files and cols 
                            scan_info.meta_info.requested_rows = ext_links.size();
                            scan_info.meta_info.requested_cols = spec_row.size();
                            first = false;
                        }
                        
                        
                        if(scalers_line.contains(STR_ARRAY_COUNTER) )
                        {
                            for(size_t c=0; c< spec_row.size(); c++)
                            {
                                size_t spec_arr_idx = static_cast<size_t>(scalers_line.at(STR_ARRAY_COUNTER)->values(0,c));
                                spec_arr_idx -= 1; // interferometer array cntr is 0 based, xsperss3 is 1 based so subtract 1
                                if(spec_arr_idx < spec_vol->cols())
                                {
                                    for(auto &sm_itr: scan_info.scaler_maps)
                                    {
                                        if(scalers_line.contains(sm_itr.first) )
                                        {
                                            sm_itr.second->values(0,spec_arr_idx) = scalers_line.at(sm_itr.first)->values(0,c);
                                        }
                                    }
                                    (*spec_vol)[0][spec_arr_idx] = spec_row[c];
                                }
                            }
                        }
                    }
                }
                else
                {
                    logW<<"Could not load row "<<i<<" for file "<<itr.first<<"\n";
                }
                // Not closed here: ext_links entries are files when opened
                // from raw_xrf_files and groups when they come from
                // H5Literate2, so H5Gclose was the wrong call for the first
                // case. close_map holds each id under its real kind.
            }

            scan_info.meta_info.scan_type = STR_SCAN_TYPE_TIME_BASED_2D_MAP;
/*
            // load spectra link
            err = H5Lget_name_by_idx(xspres_grp_id, ".", H5_INDEX_NAME, H5_ITER_NATIVE, 0, &xspress3_link[0], 2048, H5P_DEFAULT);
            if (err < 0) 
            {
                logE << "Error retrieving flyXRF link value\n";
                _close_h5_objects(close_map);
                return false;
            }
            err = H5Lget_name_by_idx(pos_grp_id, ".", H5_INDEX_NAME, H5_ITER_NATIVE, 0, &positions_link[0], 2048, H5P_DEFAULT);
            if (err < 0) 
            {
                logE << "Error retrieving positions link name\n";
                _close_h5_objects(close_map);
                return false;
            }

            // load positions
            if (false == _open_h5_object(pos_file_id, H5O_FILE, close_map, path + "positions/" + positions_link, -1))
            {
                return false;
            }
            if (false == _open_h5_object(enc1_id, H5O_DATASET, close_map, "/stream/Encoder1", pos_file_id, -1))
            {
                return false;
            }
            if (false == _open_h5_object(enc2_id, H5O_DATASET, close_map, "/stream/Encoder2", pos_file_id, -1))
            {
                return false;
            }
            space_id = H5Dget_space(enc1_id);
            close_map.push({ space_id, H5O_DATASPACE });

            err = H5Sget_simple_extent_dims(space_id, &dims[0], nullptr);
            if (err < 0)
            {
                logE<< "Could not read encoder dims\n";
                _close_h5_objects(close_map);
                return false;
            }
            scan_info.meta_info.x_axis.resize(dims[0]);
            scan_info.meta_info.y_axis.resize(dims[0]);
            err = H5Dread(enc1_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, scan_info.meta_info.x_axis.data());
            if (err < 0)
            {
                logE<< "Could not read encoder 1 values\n";
                _close_h5_objects(close_map);
                return false;
            }

            err = H5Dread(enc2_id, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, scan_info.meta_info.y_axis.data());
            if (err < 0)
            {
                logE<< "Could not read encoder 2 values\n";
                _close_h5_objects(close_map);
                return false;
            }

            // read in scalers from TertraMM

*/
            
            _close_h5_objects(close_map);
        }
  
        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_vol_sec12(std::string path, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol,  data_struct::Scan_Info<T_real> &scan_info, [[maybe_unused]] bool logerr = true)
    {
        if (spec_vol == nullptr)
        {
            return false;
        }
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t file_id = -1, xspres_grp_id = -1;
        hid_t pos_id = -1;
        hsize_t pos_dims_in[2];
        hsize_t pos_offset[2];
        hsize_t pos_count[2];

        {
            std::lock_guard<std::mutex> lock(_mutex);
            if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            {
                return false;
            }

            if (false == _open_h5_object(pos_id, H5O_DATASET, close_map, "metadata/positions", file_id))
            {
                return false;
            }
            else
            {
                hid_t dataspace_id = H5Dget_space(pos_id);
                close_map.push({ dataspace_id, H5O_DATASPACE });
                int rank = H5Sget_simple_extent_ndims(dataspace_id);
                if (rank != 2)
                {
                    _close_h5_objects(close_map);
                    logE <<  "Unknown positions layout. Rank is not 2\n";
                    return false;
                }

                // start reading in positions
                
                int status_n = H5Sget_simple_extent_dims(dataspace_id, &pos_dims_in[0], nullptr);
                if (status_n < 0)
                {
                    _close_h5_objects(close_map);
                    logE << "Getting dataset rank for metadata/positions\n";
                    return false;
                }
                if (pos_dims_in[0] == 0 || pos_dims_in[1] < 2)
                {
                    _close_h5_objects(close_map);
                    logE << "Position dataset must contain at least one point and two coordinates.\n";
                    return false;
                }

                for (int i = 0; i < rank; i++)
                {
                    pos_offset[i] = 0;
                    pos_count[i] = pos_dims_in[i];
                }

                pos_count[1] = 1;
                std::vector<T_real> temp_read_in_x(pos_count[0]);
                std::vector<T_real> temp_read_in_y(pos_count[0]);
                hid_t memoryspace_meta_id = H5Screate_simple(1, pos_count, nullptr);
                close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
                H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, pos_offset, nullptr, pos_count, nullptr);
                herr_t error = _read_h5d<T_real>(pos_id, memoryspace_meta_id, dataspace_id, H5P_DEFAULT, (void*)temp_read_in_x.data());
                if (error < 0)
                {
                    _close_h5_objects(close_map);
                    logW<<"Error reading in x positions\n";
                    return false;
                }

                pos_offset[1] = 1;
                H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, pos_offset, nullptr, pos_count, nullptr);
                error = _read_h5d<T_real>(pos_id, memoryspace_meta_id, dataspace_id, H5P_DEFAULT, (void*)temp_read_in_y.data());
                if (error < 0)
                {
                    _close_h5_objects(close_map);
                    logW<<"Error reading in y positions\n";
                    return false;
                }

                T_real start_val = temp_read_in_y[0];
                scan_info.meta_info.requested_cols = pos_count[0];
                for(unsigned int i=1; i< pos_count[0]; i++)
                {
                    if( temp_read_in_y[i] != start_val)
                    {
                        scan_info.meta_info.requested_cols = i;
                        break;
                    }
                }
                if (scan_info.meta_info.requested_cols == 0 ||
                    pos_count[0] % scan_info.meta_info.requested_cols != 0)
                {
                    _close_h5_objects(close_map);
                    logE << "Position count does not form a rectangular scan.\n";
                    return false;
                }
                scan_info.meta_info.requested_rows = pos_count[0] / scan_info.meta_info.requested_cols;
                scan_info.meta_info.x_axis.setZero(scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols);
                scan_info.meta_info.y_axis.setZero(scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols);

                // generate hashmap for pos to index
                std::unordered_map<T_real, int>  pos_to_idx_hash;

                for(unsigned int i=0; i < scan_info.meta_info.requested_cols; i++)
                {
                    scan_info.meta_info.x_axis(0,i) = temp_read_in_x[i];
                    pos_to_idx_hash[temp_read_in_x[i]] = i;
                }
                for(unsigned int i=0, j=0; i < pos_count[0]; i+= scan_info.meta_info.requested_cols, j++)
                {
                    scan_info.meta_info.y_axis(j,0) = temp_read_in_y[i];
                }

                scan_info.initialize_scaler_map(STR_ARRAY_COUNTER);
                scan_info.initialize_scaler_map(STR_RESET_TICKS);
                scan_info.initialize_scaler_map(STR_RESET_COUNT);
                scan_info.initialize_scaler_map(STR_EVENT_WIDTH);
                scan_info.initialize_scaler_map(STR_WINDOW0);
                scan_info.initialize_scaler_map(STR_WINDOW1);
                scan_info.initialize_scaler_map(STR_DEADTIME_PERC);
                scan_info.initialize_scaler_map(STR_DEADTIME_FACT);
                scan_info.initialize_scaler_map(STR_PILEUP_LINES);

                // start reading in spectra volume
                // read whole dataset in as spec_row , then alloc spec_vol and copy
                data_struct::Spectra_Line<T_real> spec_row;
                std::unordered_map<std::string, std::shared_ptr<Scaler_Map<T_real>>> scalers_lines;
                if(false == _load_spectra_line_xspress3(file_id, detector_num, &spec_row, scalers_lines))
                {
                    logW<<"Failed to load spectra data.\n";
                    _close_h5_objects(close_map);
                    return false;
                }
                if (spec_row.size() == 0 || spec_row.size() < pos_count[0] || spec_row[0].size() == 0)
                {
                    _close_h5_objects(close_map);
                    logE << "Spectra and position counts are inconsistent.\n";
                    return false;
                }
    
                // copy from line to vol depending on positions
                spec_vol->resize_and_zero(scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols, spec_row[0].size());
                unsigned int i = 0;
                for(unsigned int y=0; y< scan_info.meta_info.requested_rows; y++)
                {
                    for(unsigned int x=0; x< scan_info.meta_info.requested_cols; x++)    
                    {
                        auto pos_itr = pos_to_idx_hash.find(temp_read_in_x[i]);
                        if (pos_itr == pos_to_idx_hash.end())
                        {
                            _close_h5_objects(close_map);
                            logE << "Encountered an unknown X position.\n";
                            return false;
                        }
                        unsigned int prop_x = static_cast<unsigned int>(pos_itr->second);

                        for(const auto &sitr: scan_info.scaler_maps)
                        {
                            if(scalers_lines.contains(sitr.first) )
                            {
                                const auto& source_scaler = scalers_lines.at(sitr.first);
                                if (source_scaler != nullptr && i < static_cast<unsigned int>(source_scaler->values.cols()))
                                {
                                    sitr.second->values(y, prop_x) = source_scaler->values(0, i);
                                }
                            }
                        }

                        for(unsigned int s=0; s< spec_row[0].size(); s++)
                        {
                            (*spec_vol)[y][prop_x][s] = spec_row[i][s];
                        }
                        i++;
                    }
                }

                scan_info.meta_info.scan_type = STR_SCAN_TYPE_2D_MAP;
                
                _close_h5_objects(close_map);
                return true;
            }
        }
    }

    //-----------------------------------------------------------------------------
    // load spectra volume as float (T_real) but scan_info as double (T_real2)
    template<typename T_real, typename T_real2>
    bool load_spectra_vol_polar_energy_scan(std::string path, std::string filename, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol,  data_struct::Scan_Info<T_real2> &scan_info, data_struct::Params_Override<T_real>* params_override,  bool logerr = true)
    {
        if (spec_vol == nullptr || params_override == nullptr)
        {
            logE << "Polar scan loading requires output and override objects.\n";
            return false;
        }
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t    file_id = -1,  dset_id = -1, space_id = -1;
        hid_t    pr1_order_id = -1, pr2_order_id = -1;
        hid_t    ert_dset_id = -1, ert_space_id = -1;
        hid_t    elt_dset_id = -1, elt_space_id = -1;
        hid_t    icr_dset_id = -1, icr_space_id = -1;
        hid_t    ocr_dset_id = -1, ocr_space_id = -1;
        hid_t    energy_dset_id = -1, energy_space_id = -1;
        hid_t    i0_dset_id = -1, i0_space_id = -1;
        hid_t    title_id = -1, start_time_id = -1;
        hid_t   dtf_dset_id = -1, dtf_space_id = -1;
        hid_t   dtp_dset_id = -1, dtp_space_id = -1;
        hsize_t dims3[3] = { 0, 0, 0 };
        data_struct::ArrayTr<T_real> pr1_array;
        data_struct::ArrayTr<T_real> pr2_array;
        hsize_t offset3[3] = { 0, 0, 0 };
        hsize_t count3[3] = { 1, 1, 1 };

        bool use_pr1 = true;
        hsize_t dims1[1] = { 0 };
        hsize_t count[1] = { 1 };

        herr_t err;
        // delta , might not be in xpsress3
        std::string str_elt_path = "/entry/externals/vortex/NDAttributes/LiveTime_"+std::to_string(detector_num);
        std::string str_ert_path = "/entry/externals/vortex/NDAttributes/RealTime_"+std::to_string(detector_num);
        std::string str_icr_path = "/entry/externals/vortex/NDAttributes/ICR_"+std::to_string(detector_num);
        std::string str_ocr_path = "/entry/externals/vortex/NDAttributes/OCR_"+std::to_string(detector_num);


        std::string str_dt_factor = "/entry/externals/vortex/NDAttributes/CHAN"+std::to_string(detector_num+1)+"DTFactor";
        std::string str_dt_percent = "/entry/externals/vortex/NDAttributes/CHAN"+std::to_string(detector_num+1)+"DTPercent";

        std::string str_energy_path = "/entry/data/energy";
        std::string str_i0_path = "/entry/data/4idgI0";

        std::string str_title_path = "/entry/title";
        std::string str_start_time_path = "/entry/start_time";

        std::string str_pr1_path = "/entry/data/pr1_pzt_localdc";
        std::string str_pr2_path = "/entry/data/pr2_pzt_localdc";

        offset3[1] = detector_num;
        {
            std::lock_guard<std::mutex> lock(_mutex);
            if (false == _open_h5_object(file_id, H5O_FILE, close_map, path+filename, -1))
            {
                return false;
            }
            
            if(false == _open_h5_object(dset_id, H5O_DATASET, close_map, "/entry/externals/vortex/detector/data", file_id, false))
            {
                logW << "Tried to open /entry/externals/vortex/detector/data but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }

            if(false == _open_h5_object(dtf_dset_id, H5O_DATASET, close_map, str_dt_factor, file_id, false))
            {
                logW << "Tried to open "<<str_dt_factor<<" but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }

            if(false == _open_h5_object(dtp_dset_id, H5O_DATASET, close_map, str_dt_percent, file_id, false))
            {
                logW << "Tried to open "<<str_dt_percent<<" but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }

            bool load_delta = true;
            if(false == _open_h5_object(elt_dset_id, H5O_DATASET, close_map, str_elt_path, file_id, false, false))
            {
                load_delta = false;
            }
            if(load_delta && false == _open_h5_object(ert_dset_id, H5O_DATASET, close_map, str_ert_path, file_id, false))
            {
                logW << "Tried to open "<<str_ert_path<<" but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }
            if(load_delta && false == _open_h5_object(icr_dset_id, H5O_DATASET, close_map, str_icr_path, file_id, false))
            {
                logW << "Tried to open "<<str_icr_path<<" but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }
            if(load_delta && false == _open_h5_object(ocr_dset_id, H5O_DATASET, close_map, str_ocr_path, file_id, false))
            {
                logW << "Tried to open "<<str_ocr_path<<" but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }
            if(false == _open_h5_object(energy_dset_id, H5O_DATASET, close_map, str_energy_path, file_id, false))
            {
                logW << "Tried to open "<<str_energy_path<<" but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }
            if(false == _open_h5_object(i0_dset_id, H5O_DATASET, close_map, str_i0_path, file_id, false))
            {
                logW << "Tried to open "<<str_i0_path<<" but failed.\n";
                _close_h5_objects(close_map);
                return false;
            }

            if(_open_h5_object(pr1_order_id, H5O_DATASET, close_map, str_pr1_path, file_id, false, false))
            {
                hid_t pr_space_id = H5Dget_space(pr1_order_id);
                close_map.push({ pr_space_id, H5O_DATASPACE });

                err = H5Sget_simple_extent_dims(pr_space_id, &dims1[0], nullptr);
                if (err >= 0)
                {
                    pr1_array.resize(dims1[0]);
                    err = _read_h5d<T_real>(pr1_order_id, H5S_ALL, pr_space_id, H5P_DEFAULT, pr1_array.data());
                    if(err < 0)
                    {
                        pr1_array.setOnes();
                        use_pr1 = false;
                    }
                    else
                    {
                        if(pr1_array.size() > 2)
                        {
                            if(pr1_array[0] != pr1_array[1])
                            {
                                use_pr1 = true;
                            }
                        }
                    }
                }
            }

            if(_open_h5_object(pr2_order_id, H5O_DATASET, close_map, str_pr2_path, file_id, false, false))
            {
                hid_t pr_space_id = H5Dget_space(pr2_order_id);
                close_map.push({ pr_space_id, H5O_DATASPACE });

                err = H5Sget_simple_extent_dims(pr_space_id, &dims1[0], nullptr);
                if (err >= 0)
                {
                    pr2_array.resize(dims1[0]);
                    err = _read_h5d<T_real>(pr2_order_id, H5S_ALL, pr_space_id, H5P_DEFAULT, pr2_array.data());
                    if(err < 0)
                    {
                        pr2_array.setOnes();
                    }
                    else
                    {
                        if(pr2_array.size() > 2)
                        {
                            if(pr2_array[0] != pr2_array[1])
                            {
                                use_pr1 = false;
                            }
                        }
                    }
                }
            }


            space_id = H5Dget_space(dset_id);
            close_map.push({ space_id, H5O_DATASPACE });

            dtf_space_id = H5Dget_space(dtf_dset_id);
            close_map.push({ dtf_space_id, H5O_DATASPACE });

            dtp_space_id = H5Dget_space(dtp_dset_id);
            close_map.push({ dtp_space_id, H5O_DATASPACE });

            if(load_delta)
            {
                elt_space_id = H5Dget_space(elt_dset_id);
                close_map.push({ elt_space_id, H5O_DATASPACE });

                ert_space_id = H5Dget_space(ert_dset_id);
                close_map.push({ ert_space_id, H5O_DATASPACE });

                icr_space_id = H5Dget_space(icr_dset_id);
                close_map.push({ icr_space_id, H5O_DATASPACE });

                ocr_space_id = H5Dget_space(ocr_dset_id);
                close_map.push({ ocr_space_id, H5O_DATASPACE });
            }
            energy_space_id = H5Dget_space(energy_dset_id);
            close_map.push({ energy_space_id, H5O_DATASPACE });

            i0_space_id = H5Dget_space(i0_dset_id);
            close_map.push({ i0_space_id, H5O_DATASPACE });

            const int spectra_rank = H5Sget_simple_extent_ndims(space_id);
            err = spectra_rank == 3 ? H5Sget_simple_extent_dims(space_id, &dims3[0], nullptr) : -1;
            if (err < 0 || dims3[0] == 0 || dims3[0] % 2 != 0 || dims3[2] == 0 ||
                detector_num >= dims3[1])
            {
                logE<< "Invalid polar spectra dimensions\n";
                _close_h5_objects(close_map);
                return false;
            }

            auto has_expected_points = [dims3](hid_t dataspace) {
                return dataspace >= 0 &&
                       H5Sget_simple_extent_npoints(dataspace) == static_cast<hssize_t>(dims3[0]);
            };
            if (!has_expected_points(dtf_space_id) || !has_expected_points(dtp_space_id) ||
                !has_expected_points(energy_space_id) || !has_expected_points(i0_space_id) ||
                (load_delta && (!has_expected_points(elt_space_id) || !has_expected_points(ert_space_id) ||
                                !has_expected_points(icr_space_id) || !has_expected_points(ocr_space_id))))
            {
                _close_h5_objects(close_map);
                logE << "Polar metadata dimensions do not match spectra.\n";
                return false;
            }

            count3[2] = dims3[2];
            count[0] = dims3[2];

            hid_t memoryspace_id = H5Screate_simple(1, count, nullptr);
            close_map.push({ memoryspace_id, H5O_DATASPACE });

            hid_t tid1 = H5Tcopy (H5T_C_S1);
            H5Tset_size (tid1, H5T_VARIABLE);
            H5Tset_cset(tid1, H5T_CSET_UTF8);

            if (_open_h5_object(title_id, H5O_DATASET, close_map, str_title_path, file_id, false, false))   
            {
                hid_t title_space = H5Dget_space(title_id);
                if (title_space >= 0) close_map.push({ title_space, H5O_DATASPACE });
                char* title_value = nullptr;
                err = title_space >= 0 && H5Sget_simple_extent_npoints(title_space) == 1
                          ? H5Dread(title_id, tid1, H5S_ALL, H5S_ALL, H5P_DEFAULT, &title_value)
                          : -1;
                if (err == 0 && title_value != nullptr)
                {
                    scan_info.meta_info.name = title_value;
                }
                H5free_memory(title_value);
            }

            if (_open_h5_object(start_time_id, H5O_DATASET, close_map, str_start_time_path,  file_id, false, false))
            {
                hid_t start_time_space = H5Dget_space(start_time_id);
                if (start_time_space >= 0) close_map.push({ start_time_space, H5O_DATASPACE });
                char* start_time_value = nullptr;
                err = start_time_space >= 0 && H5Sget_simple_extent_npoints(start_time_space) == 1
                          ? H5Dread(start_time_id, tid1, H5S_ALL, H5S_ALL, H5P_DEFAULT, &start_time_value)
                          : -1;
                if (err == 0 && start_time_value != nullptr)
                {
                    scan_info.meta_info.scan_time_stamp = start_time_value;
                }
                H5free_memory(start_time_value);
            }
            
            H5Tclose(tid1);

            scan_info.meta_info.theta = 0;
            scan_info.meta_info.scan_type = STR_SCAN_TYPE_POLAR_XANES;
            // Take 1 spectra per magnetic polarization, divide them by 2 and store in each row
            scan_info.meta_info.requested_cols = dims3[0] / 2;
            scan_info.meta_info.requested_rows = 2;  // two polarities
            scan_info.meta_info.x_axis.setZero(scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols);
            scan_info.meta_info.y_axis.setZero(scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols);
            scan_info.meta_info.polarity_pattern = params_override->polarity_pattern;
            spec_vol->resize_and_zero(scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols, dims3[2]);
            
            scan_info.initialize_scaler_map_with_dims(STR_ENERGY, scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols, false, "");
            scan_info.initialize_scaler_map_with_dims("I0", scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols, false, "counts");
            scan_info.initialize_scaler_map_with_dims(STR_DEADTIME_FACT, scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols, false, "");
            scan_info.initialize_scaler_map_with_dims(STR_DEADTIME_PERC, scan_info.meta_info.requested_rows, scan_info.meta_info.requested_cols, false, "%");

            data_struct::ArrayTr<T_real> elt_array(dims3[0]);
            data_struct::ArrayTr<T_real> ert_array(dims3[0]);
            data_struct::ArrayTr<T_real> icr_array(dims3[0]);
            data_struct::ArrayTr<T_real> ocr_array(dims3[0]);

            data_struct::ArrayTr<T_real2> i0_array(dims3[0]);
            data_struct::ArrayTr<T_real2> energy_array(dims3[0]);

            data_struct::ArrayTr<T_real2> dtf_array(dims3[0]);
            data_struct::ArrayTr<T_real2> dtp_array(dims3[0]);

            err = _read_h5d<T_real>(dtf_dset_id, H5S_ALL, dtf_space_id, H5P_DEFAULT, dtf_array.data());
            if(err < 0)
            {
                logE<< "Could not dead time factor, setting it all to 1's\n";
                dtf_array.setOnes();
            }

            err = _read_h5d<T_real>(dtp_dset_id, H5S_ALL, dtp_space_id, H5P_DEFAULT, dtp_array.data());
            if(err < 0)
            {
                logE<< "Could not dead time percent, setting it all to 1's\n";
                dtp_array.setOnes();
            }

            if(load_delta)
            {
                err = _read_h5d<T_real>(elt_dset_id, H5S_ALL, elt_space_id, H5P_DEFAULT, elt_array.data());
                if(err < 0)
                {
                    logE<< "Could not read live time data, setting it all to 1's\n";
                    elt_array.setOnes();
                }
                err = _read_h5d<T_real>(ert_dset_id, H5S_ALL, ert_space_id, H5P_DEFAULT, ert_array.data());
                if(err < 0)
                {
                    logE<< "Could not read real time data, setting it all to 1's\n";
                    ert_array.setOnes();
                }
                err = _read_h5d<T_real>(icr_dset_id, H5S_ALL, icr_space_id, H5P_DEFAULT, icr_array.data());
                if(err < 0)
                {
                    logE<< "Could not read icr data, setting it all to 1's\n";
                    icr_array.setOnes();
                }
                err = _read_h5d<T_real>(ocr_dset_id, H5S_ALL, ocr_space_id, H5P_DEFAULT, ocr_array.data());
                if(err < 0)
                {
                    logE<< "Could not read ocr data, setting it all to 1's\n";
                    ocr_array.setOnes();
                }
            }
            else
            {
                elt_array.setOnes();
                ert_array.setOnes();
                icr_array.setOnes();
                ocr_array.setOnes();
            }
            err = _read_h5d<T_real2>(energy_dset_id, H5S_ALL, energy_space_id, H5P_DEFAULT, energy_array.data());
            if(err < 0)
            {
                logE<< "Could not read energy data, setting it all to 1's\n";
                energy_array.setOnes();
            }
            err = _read_h5d<T_real2>(i0_dset_id, H5S_ALL, i0_space_id, H5P_DEFAULT, i0_array.data());
            if(err < 0)
            {
                logE<< "Could not read i0 data, setting it all to 1's\n";
                i0_array.setOnes();
            }


            int polarity = 0;
            int idx = 0;

            if (params_override != nullptr && params_override->polarity_pattern.size() == 0)
            {
                if (use_pr1 && (pr1_array.size() != dims3[0]))
                {
                    logE << str_pr1_path << " is not the same size as spectra data. Can not load properly.\n";
                    _close_h5_objects(close_map);
                    return false;
                }
                else if (use_pr1 == false && (pr2_array.size() != dims3[0]))
                {
                    logE << str_pr2_path << " is not the same size as spectra data. Can not load properly.\n";
                    _close_h5_objects(close_map);
                    return false;
                }
            }
            int polarity_str_idx = 0;
            int left_pol_idx = 0;
            int right_pol_idx = 0;

            int scaler_idx = 0;
            int scaler_cntr = 0;
            int scaler_inc = static_cast<int>(params_override->polarity_pattern.size());
            for(size_t i = 0; i < dims3[0]; i++)
            {
                offset3[0] = i;
                H5Sselect_hyperslab(space_id, H5S_SELECT_SET, offset3, nullptr, count3, nullptr);

                if (params_override != nullptr && params_override->polarity_pattern.size() > 0)
                {
                    if (polarity_str_idx >= params_override->polarity_pattern.size())
                    {
                        polarity_str_idx = 0;
                    }
                    if (params_override->polarity_pattern.at(polarity_str_idx) == 'L')
                    {
                        polarity = 0;
                        idx = left_pol_idx;
                        left_pol_idx++;
                    }
                    else if (params_override->polarity_pattern.at(polarity_str_idx) == 'R')
                    {
                        polarity = 1;
                        idx = right_pol_idx;
                        right_pol_idx++;
                    }
                    else
                    {
                        logW << "Unknown polarity override " << params_override->polarity_pattern[polarity_str_idx] << " in override string : " << params_override->polarity_pattern << "\n";
                    }
                    polarity_str_idx++;
                }
                else
                {
                    if (i > 0)
                    {
                        if (use_pr1)
                        {
                            if (pr1_array[i] != pr1_array[i - 1])
                            {
                                if (polarity == 1)
                                {
                                    polarity = 0;
                                    idx++;
                                }
                                else
                                {
                                    polarity = 1;
                                }
                            }
                        }
                        else
                        {
                            if (pr2_array[i] != pr2_array[i - 1])
                            {
                                if (polarity == 1)
                                {
                                    polarity = 0;
                                }
                                else
                                {
                                    polarity = 1;
                                }
                            }
                            else
                            {
                                idx++;
                            }
                        }
                    }
                }

                if (polarity < 0 || polarity >= static_cast<int>(scan_info.meta_info.requested_rows) ||
                    idx < 0 || idx >= static_cast<int>(scan_info.meta_info.requested_cols))
                {
                    _close_h5_objects(close_map);
                    logE << "Polarization pattern exceeds the allocated output dimensions.\n";
                    return false;
                }

                err = _read_h5d<T_real>(dset_id, memoryspace_id, space_id, H5P_DEFAULT, &(*spec_vol)[polarity][idx][0]);
                if(err < 0)
                {
                    logE<< "Could not read spectra data at "<<i<<". Setting this to all 0's\n";
                    (*spec_vol)[polarity][idx].setZero();
                }
                (*spec_vol)[polarity][idx].elapsed_livetime(elt_array[i]);
                (*spec_vol)[polarity][idx].elapsed_realtime(ert_array[i]);
                (*spec_vol)[polarity][idx].input_counts(icr_array[i]);
                (*spec_vol)[polarity][idx].output_counts(ocr_array[i]);

                
                scan_info.scaler_maps.at(STR_ENERGY)->values(0, idx) = energy_array[scaler_idx];
                scan_info.scaler_maps.at(STR_ENERGY)->values(1, idx) = energy_array[scaler_idx];
                scan_info.scaler_maps.at("I0")->values(0, idx) = i0_array[scaler_idx];
                scan_info.scaler_maps.at("I0")->values(1, idx) = i0_array[scaler_idx];

                scaler_cntr ++;
                if(scaler_cntr > scaler_inc)
                {
                    scaler_cntr = 0;
                    scaler_idx ++;
                }   
                
                scan_info.scaler_maps.at(STR_DEADTIME_FACT)->values(0, idx) = dtf_array[i];
                scan_info.scaler_maps.at(STR_DEADTIME_PERC)->values(0, idx) = dtp_array[i];
            }


            /*
            // x, y, and z dataset are all rows x cols size 
            // read x motor scaler from /entry/measurement/pseudo/x
            // read y motor scaler from /entry/measurement/pseudo/y
            // read z motor scaler from /entry/measurement/pseudo/z
            bool has_x = _open_h5_object(x_dset_id, H5O_DATASET, close_map, "/entry/measurement/pseudo/x", file_id, false, false);
            x_space_id = H5Dget_space(x_dset_id);
            close_map.push({ x_space_id, H5O_DATASPACE });
            bool has_y = _open_h5_object(y_dset_id, H5O_DATASET, close_map, "/entry/measurement/pseudo/y", file_id, false, false);
            y_space_id = H5Dget_space(y_dset_id);
            close_map.push({ y_space_id, H5O_DATASPACE });
            hsize_t frame_dims[1] = {1};
            hsize_t c_dims[1] = {1};
            hid_t frame_memoryspace_id = H5Screate_simple(1, frame_dims, nullptr);
                close_map.push({ frame_memoryspace_id, H5O_DATASPACE });
            if(has_y)
            {
                hsize_t i =0;
                for (hsize_t y = 0; y < dims[1]; y++)
                {
                    frame_dims[0] = i;
                    H5Sselect_hyperslab(y_space_id, H5S_SELECT_SET, frame_dims, nullptr, c_dims, nullptr);    
                    herr_t err = _read_h5d<T_real>(y_dset_id, frame_memoryspace_id, y_space_id, H5P_DEFAULT, &scan_info.meta_info.y_axis[y]);
                    if(err > 0)
                    {
                        logE<< "can not read y pos "<<y<<" : "<<i<<"\n";
                    }
                    i++;
                }
            }
            if(has_x)
            {
                hsize_t i =0;
                for (hsize_t x = 0; x < dims[0]; x++)
                {
                    frame_dims[0] = i;
                    H5Sselect_hyperslab(x_space_id, H5S_SELECT_SET, frame_dims, nullptr, c_dims, nullptr);
                    herr_t err = _read_h5d<T_real>(x_dset_id, frame_memoryspace_id, x_space_id, H5P_DEFAULT, &scan_info.meta_info.x_axis[x]);
                    if(err > 0)
                    {
                        logE<< "can not read x pos "<<x<<" : "<<i<<"\n";
                    }
                    i += dims[1];
                }
            }
                */
            // read scaler /entry/snapshots/pre_scan/energy or /entry/snapshots/post_scan/energy for incident energy

            // Unpack the external link value
            //err = H5Lunpack_elink_val((const void*)buff, 1024, &flags, (const char**)&xspress3_link_name[0], (const char**)&xspress3_link[0]);
            /*
            err = H5Lunpack_elink_val((const void*)buff, 1024, &flags, &fname, &objname);
            if (err < 0) 
            {
                logE<< "\n\nError unpacking external link value\n";
                _close_h5_objects(close_map);
                return false;
            }
            link_name = std::string(fname);
            logI<<link_name<<" : "<< objname<<"\n\n";
            //logI<<fname<<" : "<< objname<<"\n\n";
            */
            _close_h5_objects(close_map);
            return true;
        }
        //return load_spectra_volume_xspress3(path + DIR_END_CHAR + link_name, detector_num, spec_vol);
        return false;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_vol_esrf(std::string path, std::string &title, data_struct::Spectra_Volume<T_real>* spec_vol, data_struct::Scan_Info<T_real> &scan_info_edf, [[maybe_unused]] bool logerr = true)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spec_vol == nullptr)
        {
            return false;
        }

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t    file_id, root_grp_id, fluo_grp_id, title_id, scanDim1_id, scanDim2_id, start_time_id;
        char root_group_name[2048] = { 0 };

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;

        const ssize_t root_name_length = H5Gget_objname_by_idx(file_id, 0, &root_group_name[0], 2047);
        if (root_name_length < 0 || root_name_length >= 2047)
        {
            _close_h5_objects(close_map);
            return false;
        }

        if (false == _open_h5_object(root_grp_id, H5O_GROUP, close_map, root_group_name, file_id))
            return false;

        if (false == _open_h5_object(fluo_grp_id, H5O_GROUP, close_map, "FLUO", root_grp_id))
            return false;

        if (false == _open_h5_object(scanDim1_id, H5O_DATASET, close_map, "scanDim_1", fluo_grp_id))
            return false;

        if (false == _open_h5_object(scanDim2_id, H5O_DATASET, close_map, "scanDim_2", fluo_grp_id))
            return false;

        if (false == _open_h5_object(title_id, H5O_DATASET, close_map, "title", root_grp_id))
            return false;

        if (false == _open_h5_object(start_time_id, H5O_DATASET, close_map, "start_time", root_grp_id))
            return false;
        
        auto read_scalar_string = [&](hid_t dataset, std::string& value) {
            hid_t string_space = H5Dget_space(dataset);
            hid_t string_type = H5Dget_type(dataset);
            if (string_space < 0 || string_type < 0)
            {
                if (string_space >= 0) H5Sclose(string_space);
                if (string_type >= 0) H5Tclose(string_type);
                return false;
            }
            bool ok = H5Tget_class(string_type) == H5T_STRING &&
                      H5Sget_simple_extent_npoints(string_space) == 1;
            if (ok && H5Tis_variable_str(string_type) > 0)
            {
                char* text = nullptr;
                ok = H5Dread(dataset, string_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, &text) >= 0 && text != nullptr;
                if (ok) value.assign(text);
                H5free_memory(text);
            }
            else if (ok)
            {
                const size_t size = H5Tget_size(string_type);
                ok = size > 0 && size <= 1024 * 1024;
                if (ok)
                {
                    std::vector<char> text(size + 1, '\0');
                    ok = H5Dread(dataset, string_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, text.data()) >= 0;
                    if (ok)
                    {
                        auto text_end = std::find(text.begin(), text.begin() + size, '\0');
                        value.assign(text.begin(), text_end);
                    }
                }
            }
            H5Tclose(string_type);
            H5Sclose(string_space);
            return ok;
        };

        if (!read_scalar_string(title_id, title))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (!read_scalar_string(start_time_id, scan_info_edf.meta_info.scan_time_stamp))
        {
            scan_info_edf.meta_info.scan_time_stamp.clear();
        }

        int rows = 0;
        int cols = 0;

        hid_t cols_space = H5Dget_space(scanDim1_id);
        hid_t rows_space = H5Dget_space(scanDim2_id);
        const bool scalar_dims = cols_space >= 0 && rows_space >= 0 &&
                                 H5Sget_simple_extent_npoints(cols_space) == 1 &&
                                 H5Sget_simple_extent_npoints(rows_space) == 1;
        if (cols_space >= 0) H5Sclose(cols_space);
        if (rows_space >= 0) H5Sclose(rows_space);
        herr_t error = scalar_dims
                           ? H5Dread(scanDim1_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &cols)
                           : -1;
        if (error >= 0)
            error = H5Dread(scanDim2_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &rows);
        if (error < 0 || rows <= 0 || cols <= 0)
        {
            _close_h5_objects(close_map);
            return false;
        }


        scan_info_edf.meta_info.x_axis.setZero(rows, cols);
        scan_info_edf.meta_info.y_axis.setZero(rows, cols);
        scan_info_edf.meta_info.name = title;

        spec_vol->resize_and_zero(rows, cols, 2048);

        _close_h5_objects(close_map);

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_volume_emd(std::string path, size_t frame_num, data_struct::Spectra_Volume<T_real> *spec_vol, bool logerr = true)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spec_vol == nullptr)
        {
            return false;
        }

        const std::string STR_BINCOUNT = "\"bincount\": \"";
        const std::string STR_WIDTH = "\"Width\": \"";
        const std::string STR_HEIGHT = "\"Height\": \"";

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        int height = -1;
        int width = -1;

        hsize_t start_offset = 0;

        logI << path << " frames : " << frame_num << "\n";

        hid_t    file_id, maps_grp_id, memoryspace_id, spectra_grp_id, dataset_id, acqui_id, frame_id, meta_id;
        hid_t    image_grp_id, image_hash_grp_id, image_id, image_ds_id;
        hid_t    dataspace_id, dataspace_acqui_id, dataspace_frame_id, dataspace_meta_id;
        herr_t   error;
        std::string detector_path;
        hsize_t image_dims[3] = { 0,0,0 };
        char str_grp_name[2048] = { 0 };

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;


        if (false == _open_h5_object(image_grp_id, H5O_GROUP, close_map, "/Data/Image", file_id))
            return false;

        // get hash group name for first image
        error = H5Gget_objname_by_idx(image_grp_id, 0, str_grp_name, 2048);

        if (false == _open_h5_object(image_hash_grp_id, H5O_GROUP, close_map, std::string(str_grp_name), image_grp_id))
            return false;

        if (false == _open_h5_object(image_id, H5O_DATASET, close_map, "Data", image_hash_grp_id))
            return false;
        image_ds_id = H5Dget_space(image_id);
        close_map.push({ image_ds_id, H5O_DATASPACE });

        const int image_rank = H5Sget_simple_extent_ndims(image_ds_id);
        error = image_rank >= 2 && image_rank <= 3
                    ? H5Sget_simple_extent_dims(image_ds_id, &image_dims[0], nullptr)
                    : -1;
        if (error > -1 && image_dims[0] > 0 && image_dims[1] > 0 &&
            image_dims[0] <= static_cast<hsize_t>(std::numeric_limits<int>::max()) &&
            image_dims[1] <= static_cast<hsize_t>(std::numeric_limits<int>::max()))
        {
            width = image_dims[0];
            height = image_dims[1];
        }
        else
        {
            if (logerr)
            {
                logE << "Could not get image dimensions from /Data/Image/" << str_grp_name << "/Data\n ";
            }
            _close_h5_objects(close_map);
            return false;
        }

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/Data/SpectrumStream", file_id))
            return false;

        error = H5Gget_objname_by_idx(maps_grp_id, 0, str_grp_name, 2048);

        if (false == _open_h5_object(spectra_grp_id, H5O_GROUP, close_map, std::string(str_grp_name), maps_grp_id))
            return false;

        if (false == _open_h5_object(dataset_id, H5O_DATASET, close_map, "Data", spectra_grp_id))
            return false;
        dataspace_id = H5Dget_space(dataset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(acqui_id, H5O_DATASET, close_map, "AcquisitionSettings", spectra_grp_id))
            return false;
        dataspace_acqui_id = H5Dget_space(acqui_id);
        close_map.push({ dataspace_acqui_id, H5O_DATASPACE });

        if (frame_num > 0)
        {
            if (false == _open_h5_object(frame_id, H5O_DATASET, close_map, "FrameLocationTable", spectra_grp_id))
                return false;
            dataspace_frame_id = H5Dget_space(frame_id);
            close_map.push({ dataspace_frame_id, H5O_DATASPACE });

            hsize_t frame_dims[2] = { 0,0 };
            const int frame_rank = H5Sget_simple_extent_ndims(dataspace_frame_id);
            error = frame_rank == 2
                        ? H5Sget_simple_extent_dims(dataspace_frame_id, &frame_dims[0], nullptr)
                        : -1;

            if (error >= 0 && frame_dims[1] == 1 && frame_num < frame_dims[0])
            {
                std::vector<int> frames(frame_dims[0]);
                //read frames
                hid_t frame_memoryspace_id = H5Screate_simple(2, frame_dims, nullptr);
                if (frame_memoryspace_id < 0)
                {
                    _close_h5_objects(close_map);
                    return false;
                }
                close_map.push({ frame_memoryspace_id, H5O_DATASPACE });
                error = H5Dread(frame_id, H5T_NATIVE_INT, frame_memoryspace_id, dataspace_frame_id, H5P_DEFAULT, frames.data());
                if (error < 0 || frames[frame_num] < 0)
                {
                    _close_h5_objects(close_map);
                    return false;
                }
                start_offset = static_cast<hsize_t>(frames[frame_num]);
            }
            else
            {
                logW << "frame_num " << frame_num << " > Max Frames" << frame_dims[0] << ". Setting frame_num = 0\n";
            }

        }
        if (false == _open_h5_object(meta_id, H5O_DATASET, close_map, "Metadata", spectra_grp_id))
            return false;
        dataspace_meta_id = H5Dget_space(meta_id);
        close_map.push({ dataspace_meta_id, H5O_DATASPACE });

        hid_t ftype = H5Dget_type(acqui_id);
        close_map.push({ ftype, H5O_DATATYPE });
        if (ftype < 0 || H5Tget_class(ftype) != H5T_STRING ||
            H5Sget_simple_extent_npoints(dataspace_acqui_id) != 1)
        {
            _close_h5_objects(close_map);
            return false;
        }
        std::string str_acqui;
        const htri_t is_variable_string = H5Tis_variable_str(ftype);
        if (is_variable_string < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (is_variable_string > 0)
        {
            char* acquisition = nullptr;
            error = H5Dread(acqui_id, ftype, H5S_ALL, H5S_ALL, H5P_DEFAULT, &acquisition);
            if (error < 0 || acquisition == nullptr)
            {
                _close_h5_objects(close_map);
                return false;
            }
            str_acqui.assign(acquisition);
            H5free_memory(acquisition);
        }
        else
        {
            const size_t acquisition_size = H5Tget_size(ftype);
            if (acquisition_size == 0 || acquisition_size > 1024 * 1024)
            {
                _close_h5_objects(close_map);
                return false;
            }
            std::vector<char> acquisition(acquisition_size + 1, '\0');
            error = H5Dread(acqui_id, ftype, H5S_ALL, H5S_ALL, H5P_DEFAULT, acquisition.data());
            if (error < 0)
            {
                _close_h5_objects(close_map);
                return false;
            }
            auto string_end = std::find(acquisition.begin(), acquisition.begin() + acquisition_size, '\0');
            str_acqui.assign(acquisition.begin(), string_end);
        }

        //prase bincount/samples width and height
        int samples = parse_str_val_to_int<T_real>(STR_BINCOUNT, "\"", str_acqui);

        if (samples <= 0 || samples > static_cast<int>(std::numeric_limits<unsigned short>::max()) ||
            height <= 0 || width <= 0)
        {
            logE << "Unknown spectra volume size Width: " << width << " Height: " << height << " Samples: " << samples << "\n";
            _close_h5_objects(close_map);
            return false;
        }

        spec_vol->resize_and_zero(height, width, samples);

        const int stream_rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (stream_rank != 2)
        {
            _close_h5_objects(close_map);
            return false;
        }
        const size_t rank = static_cast<size_t>(stream_rank);
        std::vector<unsigned short> buffer;
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        std::vector<hsize_t> chunk_dims(rank);
        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Getting dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (hsize_t i = 0; i < rank; i++)
        {
            offset[i] = 0;
            count[i] = dims_in[i];
        }

        hid_t dcpl_id = H5Dget_create_plist(dataset_id);
        if (dcpl_id < 0 || H5Pget_layout(dcpl_id) != H5D_CHUNKED ||
            H5Pget_chunk(dcpl_id, static_cast<int>(rank), chunk_dims.data()) < 0 ||
            chunk_dims[0] == 0 || chunk_dims[1] != 1)
        {
            if (dcpl_id >= 0) H5Pclose(dcpl_id);
            _close_h5_objects(close_map);
            return false;
        }
        close_map.push({ dcpl_id, H5O_PROPERTY });
        buffer.resize(static_cast<size_t>(chunk_dims[0]));

        if (start_offset > count[0])
        {
            logW << "frame start offset: " << start_offset << " > dataset count: " << count[0] << ". Setting start offset = 0\n.";
            start_offset = 0;
        }

        memoryspace_id = H5Screate_simple(2, chunk_dims.data(), nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset.data(), nullptr, chunk_dims.data(), nullptr);

        size_t read_leftover = (count[0] - start_offset) % chunk_dims[0];
        size_t read_amt = (count[0] - start_offset) / chunk_dims[0];

        int row = 0;
        int col = 0;

        offset[0] = start_offset; // start of frame offset
        T_real incnt = 0.0;
        T_real outcnt = 0.0;
        T_real elt = 1.0; // TODO: read from metadata
        data_struct::Spectra<T_real>* spectra = &((*spec_vol)[row][col]);
        for (size_t i = 0; i < read_amt; i++)
        {

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, chunk_dims.data(), nullptr);
            error = H5Dread(dataset_id, H5T_NATIVE_USHORT, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());
            offset[0] += chunk_dims[0];

            if (error > -1)
            {
                for (hsize_t j = 0; j < chunk_dims[0]; j++)
                {
                    //check for delim to move to new spectra
                    if (buffer[j] == 65535)
                    {
                        col++;
                        if (col >= width)
                        {
                            col = 0;
                            row++;
                            logI << "Reading row " << row << " of " << height << "\n";
                        }
                        if (row >= height)
                        {

                            _close_h5_objects(close_map);

                            end = std::chrono::system_clock::now();
                            std::chrono::duration<double> elapsed_seconds = end - start;
                            //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

                            logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

                            return true;
                        }
                        spectra->input_counts(incnt);
                        spectra->output_counts(outcnt);
                        spectra->elapsed_livetime(elt);
                        incnt = 0.0;
                        outcnt = 0.0;
                        spectra = &((*spec_vol)[row][col]);
                    }
                    else
                    {
                        if (buffer[j] >= static_cast<unsigned short>(samples))
                        {
                            _close_h5_objects(close_map);
                            logE << "Spectrum stream channel is out of range.\n";
                            return false;
                        }
                        (*spectra)[buffer[j]] += 1.0;
                        incnt += 1.0;
                        outcnt += 1.0;
                    }
                }
            }
            else
            {
                logE << "reading chunk " << i << " of " << read_amt << "\n";
            }

        }

        if (read_leftover > 0)
        {
            chunk_dims[0] = read_leftover;
            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, chunk_dims.data(), nullptr);
            hid_t tail_memoryspace_id = H5Screate_simple(static_cast<int>(rank), chunk_dims.data(), nullptr);
            if (tail_memoryspace_id < 0)
            {
                _close_h5_objects(close_map);
                return false;
            }
            close_map.push({ tail_memoryspace_id, H5O_DATASPACE });
            error = H5Dread(dataset_id, H5T_NATIVE_USHORT, tail_memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());
            if (error < 0)
            {
                _close_h5_objects(close_map);
                return false;
            }
            for (hsize_t j = 0; j < read_leftover; j++)
            {
                //check for delim to move to new spectra
                if (buffer[j] == 65535)
                {
                    col++;
                    if (col >= width)
                    {
                        col = 0;
                        row++;
                        logI << "Reading row " << row << " of " << height << "\n";
                    }
                    if (row >= height)
                    {
                        _close_h5_objects(close_map);
                        return true;
                    }
                    spectra = &((*spec_vol)[row][col]);
                }
                else
                {
                    if (buffer[j] >= static_cast<unsigned short>(samples))
                    {
                        _close_h5_objects(close_map);
                        logE << "Spectrum stream channel is out of range.\n";
                        return false;
                    }
                    (*spectra)[buffer[j]] += 1.0;
                }
            }
        }


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    bool _xspress3_line_get_num_cols(hid_t file_id, int &out_num_cols)
    {
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t  dset_id = -1, dataspace_id = -1;
        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "/entry/data/data", file_id, false, false))
        {
            if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "/data/data", file_id, false, false))
            {
                if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "/entry/instrument/detector/data", file_id, false, false))
                {
                    if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "/entry/instrument/xspress3/data", file_id, false, true))
                    {
                        return false;
                    }
                }
            }
        }
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });
        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logW << "Dataset rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Could not get dataset rank \n";
            return false;
        }
        if (dims_in[0] > static_cast<hsize_t>(std::numeric_limits<int>::max()))
        {
            _close_h5_objects(close_map);
            return false;
        }
        out_num_cols = static_cast<int>(dims_in[0]);


        _close_h5_objects(close_map);

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_line_xspress3(std::string path, size_t detector_num, data_struct::Spectra_Line<T_real>* spec_row, std::unordered_map<std::string, std::shared_ptr<Scaler_Map<T_real>>> &scaler_array)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        //logI << path << " detector : " << detector_num << "\n";
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t    file_id;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            return false;
        }
        bool ret = _load_spectra_line_xspress3(file_id, detector_num, spec_row, scaler_array);
        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        //logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return ret;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool _load_spectra_line_xspress3(hid_t file_id, size_t detector_num, data_struct::Spectra_Line<T_real>* spec_row, std::unordered_map<std::string, std::shared_ptr<Scaler_Map<T_real>>> &scaler_array )
    {
        if (spec_row == nullptr)
        {
            return false;
        }
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t  dset_id = -1, dataspace_id = -1, maps_grp_id = -1, scaler_grp_id = -1, scaler2_grp_id = -1, memoryspace_id = -1, memoryspace_meta_id = -1;
        hid_t dset_lt_id = -1, dset_rt_id = -1, dset_outcnt_id = -1;
        hid_t    dataspace_lt_id = -1, dataspace_rt_id = -1, dataspace_outcnt_id = -1;
        hid_t dset_array_ctr_id = -1, dset_resetT_id = -1, dset_resetC_id = -1, dset_icr_id = -1, dset_ocr_id = -1, dset_win0_id = -1, dset_win1_id = -1, dset_pile_id = -1, dset_event_id = -1, dset_dtp_id = -1, dset_dtf_id = -1;
        hid_t dsp_array_ctr_id = -1, dsp_resetT_id = -1, dsp_resetC_id = -1, dsp_icr_id = -1, dsp_ocr_id = -1, dsp_win0_id = -1, dsp_win1_id = -1, dsp_pile_id = -1, dsp_event_id = -1, dsp_dtp_id = -1, dsp_dtf_id = -1;
        herr_t   error = -1;
        std::string detector_path;
        std::vector<T_real> buffer;
        hsize_t offset_row[3] = { 0,0,0 };
        hsize_t count_row[3] = { 0,0,0 };
        hsize_t offset_meta[1] = { 0 };
        hsize_t count_meta[1] = { 1 };
        int bLoadElt = 1;
        bool bLoadErt = true;
        bool bLoadOutCnt = true;
        int resetT_idx = -1, resetC_idx = -1, icr_idx = -1, ocr_idx = -1, win0_idx = -1, win1_idx = -1, pile_idx = -1, event_idx = -1, dtp_idx = -1, dtf_idx = -1;
        auto array_counter = std::make_shared<Scaler_Map<T_real>>(STR_ARRAY_COUNTER);
        auto reset_ticks = std::make_shared<Scaler_Map<T_real>>(STR_RESET_TICKS);
        auto reset_counts = std::make_shared<Scaler_Map<T_real>>(STR_RESET_COUNT);
        auto event_width = std::make_shared<Scaler_Map<T_real>>(STR_EVENT_WIDTH);
        auto window0 = std::make_shared<Scaler_Map<T_real>>(STR_WINDOW0);
        auto window1 = std::make_shared<Scaler_Map<T_real>>(STR_WINDOW1);
        auto deadtime_perc = std::make_shared<Scaler_Map<T_real>>(STR_DEADTIME_PERC);
        auto deadtime_fact = std::make_shared<Scaler_Map<T_real>>(STR_DEADTIME_FACT);
        auto pileups = std::make_shared<Scaler_Map<T_real>>(STR_PILEUP_LINES);     

        const static std::string array_counter_name = "ArrayCounter";
        std::string live_time_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA0";
        std::string reset_tick_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA1";
        std::string reset_count_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA2";
        std::string icr_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA3";
        std::string ocr_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA4";
        std::string window0_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA5";
        std::string window1_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA6";
        std::string pileup_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA7";
        std::string event_width_dataset_name = "CHAN" + std::to_string(detector_num + 1) +"EventWidth";
        std::string dtp_dataset_name = "CHAN" + std::to_string(detector_num + 1) +"DTPercent";
        std::string dtf_dataset_name = "CHAN" + std::to_string(detector_num + 1) +"DTFactor";

        std::string live_time_dataset_name2 = "TriggerLiveTime_" + std::to_string(detector_num);
        std::string real_time_dataset_name2 = "RealTime_" + std::to_string(detector_num);

        std::string outcounts_dataset_name2 = "OutputCounts_" + std::to_string(detector_num);

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/entry/data", file_id, false, false))
        {
            if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/data", file_id, false, false))
            {
                if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/entry/instrument/detector", file_id, false, false))
                {
                    if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/entry/instrument/xspress3", file_id, false, true))
                    {
                        return false;
                    }
                }
            }
        }

        _open_h5_object(scaler_grp_id, H5O_GROUP, close_map, "/entry/instrument/NDAttributes", file_id, false, false);
            

        _open_h5_object(scaler2_grp_id, H5O_GROUP, close_map, "/entry/instrument/detector/NDAttributes", file_id, false, false);
            

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "data", maps_grp_id))
        {
            return false;
        }
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, live_time_dataset_name, scaler_grp_id, false, false))
        {
            if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, live_time_dataset_name, scaler2_grp_id, false, false))
            {
                if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, live_time_dataset_name2, scaler_grp_id, false, false))
                {
                    bLoadElt = 0;
                }
                else
                {
                    bLoadElt = 2;
                }
            }
        }        

        _open_h5_object(dset_icr_id, H5O_DATASET, close_map, icr_dataset_name, scaler_grp_id, false, false);
        if(dset_icr_id != -1)
        {
            dsp_icr_id = H5Dget_space(dset_icr_id);
            close_map.push({ dsp_icr_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_ocr_id, H5O_DATASET, close_map, ocr_dataset_name, scaler_grp_id, false, false);
        if(dset_ocr_id != -1)
        {
            dsp_ocr_id = H5Dget_space(dset_ocr_id);
            close_map.push({ dsp_ocr_id, H5O_DATASPACE });
        }
        
        _open_h5_object(dset_array_ctr_id, H5O_DATASET, close_map, array_counter_name, scaler_grp_id, false, false);
        if(dset_array_ctr_id != -1)
        {
            dsp_array_ctr_id = H5Dget_space(dset_array_ctr_id);
            close_map.push({ dsp_array_ctr_id, H5O_DATASPACE });
        }

        _open_h5_object(dset_resetT_id, H5O_DATASET, close_map, reset_tick_dataset_name, scaler_grp_id, false, false);
        if(dset_resetT_id != -1)
        {
            dsp_resetT_id = H5Dget_space(dset_resetT_id);
            close_map.push({ dsp_resetT_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_resetC_id, H5O_DATASET, close_map, reset_count_dataset_name, scaler_grp_id, false, false);
        if(dset_resetC_id != -1)
        {
            dsp_resetC_id = H5Dget_space(dset_resetC_id);
            close_map.push({ dsp_resetC_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_win0_id, H5O_DATASET, close_map, window0_dataset_name, scaler_grp_id, false, false);
        if(dset_win0_id != -1)
        {
            dsp_win0_id = H5Dget_space(dset_win0_id);
            close_map.push({ dsp_win0_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_win1_id, H5O_DATASET, close_map, window1_dataset_name, scaler_grp_id, false, false);
        if(dset_win1_id != -1)
        {
            dsp_win1_id = H5Dget_space(dset_win1_id);
            close_map.push({ dsp_win1_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_pile_id, H5O_DATASET, close_map, pileup_dataset_name, scaler_grp_id, false, false);
        if(dset_pile_id != -1)
        {
            dsp_pile_id = H5Dget_space(dset_pile_id);
            close_map.push({ dsp_pile_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_event_id, H5O_DATASET, close_map, event_width_dataset_name, scaler_grp_id, false, false);
        if(dset_event_id != -1)
        {
            dsp_event_id = H5Dget_space(dset_event_id);
            close_map.push({ dsp_event_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_dtp_id, H5O_DATASET, close_map, dtp_dataset_name, scaler_grp_id, false, false);
        if(dset_dtp_id != -1)
        {
            dsp_dtp_id = H5Dget_space(dset_dtp_id);
            close_map.push({ dsp_dtp_id, H5O_DATASPACE });
        }
        _open_h5_object(dset_dtf_id, H5O_DATASET, close_map, dtf_dataset_name, scaler_grp_id, false, false);
        if(dset_dtf_id != -1)
        {
            dsp_dtf_id = H5Dget_space(dset_dtf_id);
            close_map.push({ dsp_dtf_id, H5O_DATASPACE });
        }

        if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, real_time_dataset_name2, scaler_grp_id, false, false))
        {
            bLoadErt = false;
        }

        if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, outcounts_dataset_name2, scaler_grp_id, false, false))
        {
            bLoadOutCnt = false;
        }

        if (bLoadElt > 0)
        {
            dataspace_lt_id = H5Dget_space(dset_lt_id);
            close_map.push({ dataspace_lt_id, H5O_DATASPACE });
        }
        if (bLoadErt)
        {
            dataspace_rt_id = H5Dget_space(dset_rt_id);
            close_map.push({ dataspace_rt_id, H5O_DATASPACE });
        }
        if (bLoadOutCnt)
        {
            dataspace_outcnt_id = H5Dget_space(dset_outcnt_id);
            close_map.push({ dataspace_outcnt_id, H5O_DATASPACE });
        }


        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logW << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Could not get dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {
            offset[i] = 0;
            count[i] = dims_in[i];
        }

        if (dims_in[0] == 0 || dims_in[2] == 0 || detector_num >= dims_in[1] ||
            dims_in[0] > std::numeric_limits<size_t>::max() / dims_in[2])
        {
            _close_h5_objects(close_map);
            logE << "Invalid Xspress3 dataset dimensions or detector index.\n";
            return false;
        }
        buffer.resize(static_cast<size_t>(dims_in[0] * dims_in[2])); // cols x spectra_size
        count_row[0] = dims_in[0];
        count_row[1] = 1;
        count_row[2] = dims_in[2];

        size_t greater_cols = std::max(spec_row->size(), static_cast<size_t>(dims_in[0]));
        const size_t existing_channels = spec_row->size() == 0 ? 0 : (*spec_row)[0].size();
        size_t greater_channels = std::max(existing_channels, static_cast<size_t>(dims_in[2]));

        array_counter->values.resize(1, dims_in[0]);
        reset_ticks->values.resize(1, dims_in[0]);
        reset_counts->values.resize(1, dims_in[0]);
        event_width->values.resize(1, dims_in[0]);
        window0->values.resize(1, dims_in[0]);
        window1->values.resize(1, dims_in[0]);
        deadtime_perc->values.resize(1, dims_in[0]);
        deadtime_fact->values.resize(1, dims_in[0]);
        pileups->values.resize(1, dims_in[0]);

        if (spec_row->size() < dims_in[0] || existing_channels < dims_in[2])
        {
            spec_row->resize_and_zero(greater_cols, greater_channels);
        }

        memoryspace_id = H5Screate_simple(3, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        //H5Sselect_hyperslab (memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;
        T_real tmp_val = 0.0;

        offset_row[1] = detector_num;

        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());


        if (error > -1)
        {

            for (size_t col = 0; col < dims_in[0]; col++)
            {
                offset_meta[0] = col;
                data_struct::Spectra<T_real>* spectra = &((*spec_row)[col]);

                if (bLoadElt > 0)
                {
                    H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, &live_time);
                    if (error == 0)
                    {
                        live_time /= 80000000; // 80 Mhz
                        spectra->elapsed_livetime(live_time);
                    }
                    else
                    {
                        spectra->elapsed_livetime(0.0000000001);
                    }
                }

                if (dset_icr_id != -1)
                {
                    H5Sselect_hyperslab(dsp_icr_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_icr_id, memoryspace_meta_id, dsp_icr_id, H5P_DEFAULT, &in_cnt);
                    if (error == 0)
                    {
                        spectra->input_counts(in_cnt);
                    }
                }

                if (dset_ocr_id != -1)
                {
                    H5Sselect_hyperslab(dsp_ocr_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_ocr_id, memoryspace_meta_id, dsp_ocr_id, H5P_DEFAULT, &out_cnt);
                    if (error == 0)
                    {
                        spectra->output_counts(out_cnt);
                    }
                }

                if (bLoadErt)
                {
                    H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, &real_time);
                    spectra->elapsed_realtime(real_time);
                }
                else if(bLoadElt > 0)
                {
                    spectra->elapsed_realtime(live_time);
                }
                else
                {
                    spectra->elapsed_realtime(0.0000000001);
                }

                if (bLoadOutCnt)
                {
                    H5Sselect_hyperslab(dataspace_outcnt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outcnt_id, H5P_DEFAULT, &out_cnt);
                    spectra->output_counts(out_cnt);
                }

                if (dsp_array_ctr_id != -1)
                {
                    H5Sselect_hyperslab(dsp_array_ctr_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_array_ctr_id, memoryspace_meta_id, dsp_array_ctr_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        array_counter->values(0,col) = tmp_val;             
                    }
                }
                
                if (dsp_resetT_id != -1)
                {
                    H5Sselect_hyperslab(dsp_resetT_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_resetT_id, memoryspace_meta_id, dsp_resetT_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        reset_ticks->values(0,col) = tmp_val;
                    }
                }

                if ( dsp_resetC_id != -1)
                {
                    H5Sselect_hyperslab(dsp_resetC_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_resetC_id, memoryspace_meta_id, dsp_resetC_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        reset_counts->values(0,col) = tmp_val;
                    }
                }

                if ( dsp_win0_id != -1)
                {
                    H5Sselect_hyperslab(dsp_win0_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_win0_id, memoryspace_meta_id, dsp_win0_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        window0->values(0,col) = tmp_val;
                    }
                }

                if ( dsp_win1_id != -1)
                {
                    H5Sselect_hyperslab(dset_win1_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_win1_id, memoryspace_meta_id, dsp_win1_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        window1->values(0,col) = tmp_val;
                    }
                }

                if ( dset_pile_id != -1)
                {
                    H5Sselect_hyperslab(dsp_pile_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_pile_id, memoryspace_meta_id, dsp_pile_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        pileups->values(0,col) = tmp_val;
                    }
                }

                if ( dsp_event_id != -1)
                {
                    H5Sselect_hyperslab(dsp_event_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_event_id, memoryspace_meta_id, dsp_event_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        event_width->values(0,col) = tmp_val;
                    }
                }

                if ( dsp_dtp_id != -1 )
                {
                    H5Sselect_hyperslab(dsp_dtp_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_dtp_id, memoryspace_meta_id, dsp_dtp_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        deadtime_perc->values(0,col) = tmp_val;
                    }
                }

                if ( dsp_dtf_id != -1 )
                {
                    H5Sselect_hyperslab(dsp_dtf_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_dtf_id, memoryspace_meta_id, dsp_dtf_id, H5P_DEFAULT, &tmp_val);
                    if (error == 0)
                    {
                        deadtime_fact->values(0,col) = tmp_val;
                    }
                }

                for (size_t s = 0; s < count_row[2]; s++) // num samples
                {
                    //(*spectra)[s] = buffer[(count_row[1] * s) + col];
                    (*spectra)[s] = buffer[(count_row[2] * col) + s];
                }
                //logD<<"saved col "<<col<<"\n";
            }
        }

        else
        {
            _close_h5_objects(close_map);
            return false;
        }

        scaler_array[array_counter->name] = array_counter;
        scaler_array[reset_ticks->name] = reset_ticks;
        scaler_array[reset_counts->name] = reset_counts;
        scaler_array[event_width->name] = event_width;
        scaler_array[window0->name] = window0;
        scaler_array[window1->name] = window1;
        scaler_array[deadtime_perc->name] = deadtime_perc;
        scaler_array[deadtime_fact->name] = deadtime_fact;
        scaler_array[pileups->name] = pileups;


        _close_h5_objects(close_map);

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_volume_xspress3(std::string path, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spec_vol == nullptr || spec_vol->rows() == 0 || spec_vol->cols() == 0)
        {
            logE << "A non-empty output volume is required for Xspress3 data.\n";
            return false;
        }

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        logI << path << " detector : " << detector_num << "\n";

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        hid_t    file_id, dset_id, dataspace_id, maps_grp_id, scaler_grp_id, scaler2_grp_id, memoryspace_id, memoryspace_meta_id = -1;
        hid_t dset_lt_id, dset_rt_id, dset_outcnt_id = -1;
        hid_t    dataspace_lt_id, dataspace_rt_id, dataspace_outcnt_id = -1;
      
        herr_t   error = -1;
        std::string detector_path;
        std::vector<T_real> buffer;
        hsize_t offset_row[3] = { 0,0,0 };
        hsize_t count_row[3] = { 0,0,0 };
        hsize_t offset_meta[1] = { 0 };
        hsize_t count_meta[1] = { 1 };
        int bLoadElt = 1;
        bool bLoadErt = true;
        bool bLoadOutCnt = true;

        std::string live_time_dataset_name = "CHAN" + std::to_string(detector_num + 1) + "SCA0";
        std::string live_time_dataset_name2 = "TriggerLiveTime_" + std::to_string(detector_num);
        
        std::string real_time_dataset_name2 = "RealTime_" + std::to_string(detector_num);

        std::string outcounts_dataset_name2 = "OutputCounts_" + std::to_string(detector_num);


        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            return false;
        }
        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/entry/data", file_id, false, false))
        {
            if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/entry/instrument/detector", file_id, false, false))
            {
                if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "/entry/instrument/xspress3", file_id, false, true))
                {
                    return false;
                }
            }
        }

        _open_h5_object(scaler_grp_id, H5O_GROUP, close_map, "/entry/instrument/NDAttributes", file_id, false, false);
            

        _open_h5_object(scaler2_grp_id, H5O_GROUP, close_map, "/entry/instrument/detector/NDAttributes", file_id, false, false);
            

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "data", maps_grp_id))
        {
            return false;
        }
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, live_time_dataset_name, scaler_grp_id, false, false))
        {
            if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, live_time_dataset_name, scaler2_grp_id, false, false))
            {
                if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, live_time_dataset_name2, scaler_grp_id, false, false))
                {
                    bLoadElt = 0;
                }
                else
                {
                    bLoadElt = 2;
                }
            }
        }
        
        if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, real_time_dataset_name2, scaler_grp_id, false, false))
        {
            bLoadErt = false;
        }

        if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, outcounts_dataset_name2, scaler_grp_id, false, false))
        {
            bLoadOutCnt = false;
        }

        if (bLoadElt > 0)
        {
            dataspace_lt_id = H5Dget_space(dset_lt_id);
            close_map.push({ dataspace_lt_id, H5O_DATASPACE });
        }
        if (bLoadErt)
        {
            dataspace_rt_id = H5Dget_space(dset_rt_id);
            close_map.push({ dataspace_rt_id, H5O_DATASPACE });
        }
        if (bLoadOutCnt)
        {
            dataspace_outcnt_id = H5Dget_space(dset_outcnt_id);
            close_map.push({ dataspace_outcnt_id, H5O_DATASPACE });
        }


        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logW << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Could not get dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }
        if (dims_in[2] == 0 || detector_num >= dims_in[1] ||
            spec_vol->rows() > std::numeric_limits<size_t>::max() / spec_vol->cols() ||
            spec_vol->rows() * spec_vol->cols() > dims_in[0])
        {
            _close_h5_objects(close_map);
            logE << "Output volume or detector does not fit the Xspress3 dataset.\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {
            offset[i] = 0;
            count[i] = dims_in[i];
        }

        buffer.resize(dims_in[2]); // cols x samples_size
        count_row[0] = 1;
        count_row[1] = 1;  // detector amount
        count_row[2] = dims_in[2]; // samples_size

        // can't do this because it is width * height and will always be greater
        //size_t greater_cols = std::max(spec_row->size(), (size_t)dims_in[0]);
        size_t greater_channels = std::max(spec_vol->samples_size(), (size_t)dims_in[2]);

        //if (spec_row->size() < dims_in[0] || spec_row[0].size() < dims_in[2])
        if ((*spec_vol)[0][0].size() < dims_in[2])
        {
            spec_vol->resize_samples(greater_channels);            
        }

        memoryspace_id = H5Screate_simple(3, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        //H5Sselect_hyperslab (memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        //T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;

        //offset[1] = row;

        offset_row[1] = detector_num;
        
        bool all_reads_ok = true;
        for (size_t col = 0; col < spec_vol->cols(); col++)
        {
            for (size_t row = 0; row < spec_vol->rows(); row++)
            {
                offset_row[0] = (col * spec_vol->rows()) + row;
                H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
                error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());
                if (error > -1)
                {
                    data_struct::Spectra<T_real>* spectra = &((*spec_vol)[row][col]);
                    /*
                    offset_meta[0] = col;
                    if (bLoadElt > 0)
                    {
                        H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, &live_time);
                        if (bLoadElt == 1)
                        {
                            live_time *= 0.000000125;
                        }
                        spectra->elapsed_livetime(live_time);
                    }

                    if (bLoadErt)
                    {
                        H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, &real_time);
                        spectra->elapsed_realtime(real_time);
                    }

                    if (bLoadOutCnt)
                    {
                        H5Sselect_hyperslab(dataspace_outcnt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outcnt_id, H5P_DEFAULT, &out_cnt);
                        spectra->output_counts(out_cnt);
                    }
                    //H5Sselect_hyperslab (dataspace_rt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    //error = H5Dread(dset_rt_id, H5T_NATIVE_REAL, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, &real_time);
                    //spectra->elapsed_realtime(real_time);

                    //H5Sselect_hyperslab (dataspace_inct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    //error = H5Dread(dset_incnt_id, H5T_NATIVE_REAL, memoryspace_meta_id, dataspace_inct_id, H5P_DEFAULT, &in_cnt);
                    //spectra->input_counts(in_cnt);

                    //H5Sselect_hyperslab (dataspace_outct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    //error = H5Dread(dset_outcnt_id, H5T_NATIVE_REAL, memoryspace_meta_id, dataspace_outct_id, H5P_DEFAULT, &out_cnt);
                    //spectra->output_counts(out_cnt);

                    //spectra->recalc_elapsed_livetime();
                    */


                    for (size_t s = 0; s < count_row[2]; s++) // num samples
                    {
                        (*spectra)[s] = buffer[s];
                    }
                    //logD<<"saved col "<<col<<"\n";
                }
                else
                {
                    logE<<" Could not read row "<< row <<" col "<<col<<" \n";
                    all_reads_ok = false;
                }
            }
        }


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return all_reads_ok;
    }


    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_volume_confocal(std::string path, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol, bool log_error=true)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spec_vol == nullptr)
        {
            logE << "Null spectra volume passed while loading " << path << "\n";
            return false;
        }

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        bool confocal_ver_2020 = false;

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        if (log_error)
        {
            if (detector_num == std::numeric_limits<size_t>::max())
            {
                logI << path << "\n";
            }
            else
            {
                logI << path << " detector : " << detector_num << "\n";
            }
        }
        hid_t    file_id, dset_id, dataspace_id, maps_grp_id, memoryspace_id, memoryspace_meta_id, dset_detectors_id, memoryspace_id2 = -1;
        //hid_t    dset_xpos_id, dset_ypos_id, dataspace_xpos_id, dataspace_ypos_id;
        hid_t    dataspace_detectors_id = -1;
        hid_t    attr_detector_names_id, attr_timebase_id = -1;
        hid_t   elt_id = -1, elt_space_id = -1;
        hid_t   incnt_id = -1, incnt_space_id = -1;
        hid_t   outcnt_id = -1, outcnt_space_id = -1;

        herr_t   error;
        std::string detector_path;
        char* detector_names[256];
        T_real time_base = 1.0f;
        T_real el_time = 1.0f;
        std::vector<T_real> buffer;
        hsize_t offset_row[2] = { 0,0 };
        hsize_t count_row[2] = { 0,0 };
        hsize_t offset2[2] = { 0,0 };
        hsize_t count2[2] = { 1,1 };
        hsize_t offset_meta[3] = { 0,0,0 };
        hsize_t count_meta[3] = { 1,1,1 };
        std::unordered_map<std::string, int> detector_lookup;
        std::string elt_str = "Timer";
        std::string incnt_str = "ICR Ch ";
        std::string outcnt_str = "OCR Ch ";

        std::string det_num_p1 = std::to_string(detector_num + 1);
        detector_path = "MCA " + det_num_p1;
        incnt_str += det_num_p1;
        outcnt_str += det_num_p1;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1, log_error))
            return false;

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "2D Scan", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, detector_path, maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_detectors_id, H5O_DATASET, close_map, "Detectors", maps_grp_id, false, false))
        {
            // try Detectors as group since it changed in 2020

            if (false == _open_h5_object(dset_detectors_id, H5O_GROUP, close_map, "Detectors", maps_grp_id))
            {
                _close_h5_objects(close_map);
                return false;
            }
            else
            {
                confocal_ver_2020 = true;
            }
        }

        if (confocal_ver_2020)
        {
            hsize_t nobj;
            H5Gget_num_objs(dset_detectors_id, &nobj);
            for (hsize_t i = 0; i < nobj; i++)
            {
                char str_grp_name[2048] = { 0 };
                const ssize_t len = H5Gget_objname_by_idx(dset_detectors_id, i, str_grp_name, sizeof(str_grp_name));
                if (len < 0)
                {
                    continue;
                }
                std::string scaler_name(str_grp_name, std::min<size_t>(static_cast<size_t>(len), sizeof(str_grp_name) - 1));

                if (scaler_name == elt_str)
                {
                    if (false == _open_h5_object(elt_id, H5O_DATASET, close_map, elt_str, dset_detectors_id))
                    {
                        elt_id = -1;
                    }
                }
                if (scaler_name == incnt_str)
                {
                    if (false == _open_h5_object(incnt_id, H5O_DATASET, close_map, incnt_str, dset_detectors_id))
                    {
                        incnt_id = -1;
                    }
                }
                if (scaler_name == outcnt_str)
                {
                    if (false == _open_h5_object(outcnt_id, H5O_DATASET, close_map, outcnt_str, dset_detectors_id))
                    {
                        outcnt_id = -1;
                    }
                }
            }

            if (elt_id >= 0)
            {
                elt_space_id = H5Dget_space(elt_id);
                if (elt_space_id >= 0) close_map.push({ elt_space_id, H5O_DATASPACE });
            }
            if (incnt_id >= 0)
            {
                incnt_space_id = H5Dget_space(incnt_id);
                if (incnt_space_id >= 0) close_map.push({ incnt_space_id, H5O_DATASPACE });
            }
            if (outcnt_id >= 0)
            {
                outcnt_space_id = H5Dget_space(outcnt_id);
                if (outcnt_space_id >= 0) close_map.push({ outcnt_space_id, H5O_DATASPACE });
            }
        }
        else
        {
            dataspace_detectors_id = H5Dget_space(dset_detectors_id);
            close_map.push({ dataspace_detectors_id, H5O_DATASPACE });
            attr_detector_names_id = H5Aopen(dset_detectors_id, "Detector Names", H5P_DEFAULT);
            close_map.push({ attr_detector_names_id, H5O_ATTRIBUTE });
        }
        attr_timebase_id = H5Aopen(dset_detectors_id, "TIMEBASE", H5P_DEFAULT);
        close_map.push({ attr_timebase_id, H5O_ATTRIBUTE });

        //    if ( false == _open_h5_object(dset_xpos_id, H5O_DATASET, close_map, "X Positions", maps_grp_id) )
        //    {
        //        _close_h5_objects(close_map);
                //       return false;
        //    }
        //    dataspace_xpos_id = H5Dget_space(dset_xpos_id);
        //    close_map.push({dataspace_xpos_id, H5O_DATASPACE});

        //    if ( false == _open_h5_object(dset_ypos_id, H5O_DATASET, close_map, "Y Positions", maps_grp_id) )
            //{
            //_close_h5_objects(close_map);
        //       return false;
            //}
        //    dataspace_ypos_id = H5Dget_space(dset_ypos_id);
        //    close_map.push({dataspace_ypos_id, H5O_DATASPACE});

        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logW << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Could not get dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {
            //logI<<"dims ["<<i<<"] ="<<dims_in[i]<< "\n";
            offset[i] = 0;
            count[i] = dims_in[i];
        }


        //chunking is 1 x col x samples
        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0 ||
            dims_in[1] > std::numeric_limits<size_t>::max() / dims_in[2])
        {
            _close_h5_objects(close_map);
            return false;
        }
        buffer.resize(static_cast<size_t>(dims_in[1] * dims_in[2])); // cols x spectra_size
        count_row[0] = dims_in[1];
        count_row[1] = dims_in[2];

        // TODO: maybe use greatest size (like xpress) becaue x_axis and y_axis will be diff than images size
        //    size_t greater_rows = std::max(spec_vol->rows() , dims_in[1]);
        //    size_t greater_cols = std::max(spec_vol->cols() , dims_in[2]);
        //    size_t greater_channels = std::max(spec_vol->samples_size() , dims_in[0]);
        if (spec_vol->rows() < dims_in[0] || spec_vol->cols() < dims_in[1] || spec_vol->samples_size() < dims_in[2])
        {
            spec_vol->resize_and_zero(dims_in[0], dims_in[1], dims_in[2]);
        }

        if (false == confocal_ver_2020)
        {
            int det_rank = H5Sget_simple_extent_ndims(dataspace_detectors_id);
            if (det_rank != 3 || attr_detector_names_id < 0)
            {
                _close_h5_objects(close_map);
                return false;
            }
            std::vector<hsize_t> det_dims_in(det_rank);
            if (H5Sget_simple_extent_dims(dataspace_detectors_id, det_dims_in.data(), nullptr) < 0 ||
                det_dims_in[2] > 256)
            {
                _close_h5_objects(close_map);
                return false;
            }

            hid_t ftype = H5Aget_type(attr_detector_names_id);
            hid_t type = H5Tget_native_type(ftype, H5T_DIR_ASCEND);
            error = H5Aread(attr_detector_names_id, type, detector_names);
            if (error == 0)
            {
                //generate lookup map
                for (size_t z = 0; z < det_dims_in[2]; z++)
                {
                    if (detector_names[z] != nullptr)
                    {
                        detector_lookup.emplace(std::string(detector_names[z]), static_cast<int>(z));
                    }
                }
            }
            H5Tclose(type);
            H5Tclose(ftype);
        }


        if (std::is_same<T_real, float>::value)
        {
            error = H5Aread(attr_timebase_id, H5T_NATIVE_FLOAT, &time_base);
        }
        else if (std::is_same<T_real, double>::value)
        {
            error = H5Aread(attr_timebase_id, H5T_NATIVE_DOUBLE, &time_base);
        }
        else
        {
            error = 1;
        }

        count[0] = 1; //1 row

        memoryspace_id = H5Screate_simple(2, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });

        memoryspace_id2 = H5Screate_simple(2, count2, nullptr);
        close_map.push({ memoryspace_id2, H5O_DATASPACE });

        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

        T_real live_time = 1.0;
        //T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;


        bool all_reads_ok = true;
        for (size_t row = 0; row < dims_in[0]; row++)
        {
            offset[0] = row;
            offset_meta[0] = row;

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, count.data(), nullptr);
            error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());

            if (error > -1)
            {
                for (size_t col = 0; col < dims_in[1]; col++)
                {
                    offset_meta[1] = col;

                    data_struct::Spectra<T_real>* spectra = &((*spec_vol)[row][col]);



                    if (confocal_ver_2020)
                    {
                        offset2[0] = row;
                        offset2[1] = col;
                        if (elt_space_id > -1)
                        {
                            if (H5Sselect_hyperslab(elt_space_id, H5S_SELECT_SET, offset2, nullptr, count2, nullptr) >= 0 &&
                                _read_h5d<T_real>(elt_id, memoryspace_id2, elt_space_id, H5P_DEFAULT, &live_time) >= 0)
                            {
                                el_time = live_time / time_base;
                                spectra->elapsed_livetime(el_time);
                            }
                            else all_reads_ok = false;
                        }
                        if (incnt_space_id > -1)
                        {
                            if (H5Sselect_hyperslab(incnt_space_id, H5S_SELECT_SET, offset2, nullptr, count2, nullptr) >= 0 &&
                                _read_h5d<T_real>(incnt_id, memoryspace_id2, incnt_space_id, H5P_DEFAULT, &in_cnt) >= 0)
                            {
                                spectra->input_counts(in_cnt * 1000.0);
                            }
                            else all_reads_ok = false;
                        }
                        if (outcnt_space_id > -1)
                        {
                            if (H5Sselect_hyperslab(outcnt_space_id, H5S_SELECT_SET, offset2, nullptr, count2, nullptr) >= 0 &&
                                _read_h5d<T_real>(outcnt_id, memoryspace_id2, outcnt_space_id, H5P_DEFAULT, &out_cnt) >= 0)
                            {
                                spectra->output_counts(out_cnt * 1000.0);
                            }
                            else all_reads_ok = false;
                        }
                    }
                    else
                    {
                        auto elt_itr = detector_lookup.find(elt_str);
                        auto incnt_itr = detector_lookup.find(incnt_str);
                        auto outcnt_itr = detector_lookup.find(outcnt_str);
                        if (elt_itr == detector_lookup.end() || incnt_itr == detector_lookup.end() || outcnt_itr == detector_lookup.end())
                        {
                            all_reads_ok = false;
                            continue;
                        }
                        offset_meta[2] = static_cast<hsize_t>(elt_itr->second);
                        H5Sselect_hyperslab(dataspace_detectors_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_detectors_id, memoryspace_meta_id, dataspace_detectors_id, H5P_DEFAULT, &live_time);
                        el_time = live_time / time_base;
                        spectra->elapsed_livetime(el_time);

                        offset_meta[2] = static_cast<hsize_t>(incnt_itr->second);
                        H5Sselect_hyperslab(dataspace_detectors_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_detectors_id, memoryspace_meta_id, dataspace_detectors_id, H5P_DEFAULT, &in_cnt);
                        spectra->input_counts(in_cnt * 1000.0);

                        offset_meta[2] = static_cast<hsize_t>(outcnt_itr->second);
                        H5Sselect_hyperslab(dataspace_detectors_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                        error = _read_h5d<T_real>(dset_detectors_id, memoryspace_meta_id, dataspace_detectors_id, H5P_DEFAULT, &out_cnt);
                        spectra->output_counts(out_cnt * 1000.0);
                    }

                    for (size_t s = 0; s < dims_in[2]; s++)
                    {
                        (*spectra)[s] = buffer[(col * dims_in[2]) + s];
                    }
                }
            }
            else
            {
                logE << "Could not read row " << row << "\n";
                all_reads_ok = false;
            }
        }


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
	bool load_spectra_volume_gsecars(std::string path, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol, bool log_error = true)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spec_vol == nullptr)
        {
            return false;
        }

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        if (log_error)
        {
            logI << path << " detector : " << detector_num << "\n";
        }
        hid_t    file_id, dset_id, dataspace_id, maps_grp_id, memoryspace_id, memoryspace_meta_id;
        hid_t	 livetime_id, realtime_id, inpcounts_id, outcounts_id;
        hid_t    livetime_dataspace_id, realtime_dataspace_id, inpcounts_dataspace_id, outcounts_dataspace_id;
        herr_t   error;
        std::string detector_path;
        std::vector<T_real> buffer;
        hsize_t offset_row[2] = { 0,0 };
        hsize_t count_row[2] = { 0,0 };
        hsize_t offset_meta[2] = { 0,0 };
        hsize_t count_meta[2] = { 1,1 };

        std::string counts_path;
        std::string incnt_path;
        std::string outcnt_path;
        std::string livetime_path;
        std::string realtime_path;
        GSE_CARS_SAVE_VER version = GSE_CARS_SAVE_VER::UNKNOWN;


        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1, log_error))
            return false;

        // check if this is old save style /xrfmap or new save style /xrmmap
        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "xrmmap", file_id, false, false))
        {
            if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "xrfmap", file_id))
            {
                _close_h5_objects(close_map);
                return false;
            }
            else
            {
                version = GSE_CARS_SAVE_VER::XRFMAP;
            }
        }
        else
        {
            version = GSE_CARS_SAVE_VER::XRMMAP;
        }

        if (version == GSE_CARS_SAVE_VER::XRMMAP)
        {
            switch (detector_num)
            {
            case 0:
                detector_path = "mca1";
                break;
            case 1:
                detector_path = "mca2";
                break;
            case 2:
                detector_path = "mca3";
                break;
            case 3:
                detector_path = "mca4";
                break;
            default:
                detector_path = "mcasum";
                break;
            }
        }
        else if (version == GSE_CARS_SAVE_VER::XRFMAP)
        {
            switch (detector_num)
            {
            case 0:
                detector_path = "det1";
                break;
            case 1:
                detector_path = "det2";
                break;
            case 2:
                detector_path = "det3";
                break;
            case 3:
                detector_path = "det4";
                break;
            default:
                detector_path = "detsum";
                break;
            }
        }

        counts_path = detector_path + "/counts";
        incnt_path = detector_path + "/inpcounts";
        outcnt_path = detector_path + "/outcounts";
        realtime_path = detector_path + "/realtime";
        livetime_path = detector_path + "/livetime";

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, counts_path, maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(inpcounts_id, H5O_DATASET, close_map, incnt_path, maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        inpcounts_dataspace_id = H5Dget_space(inpcounts_id);
        close_map.push({ inpcounts_dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(outcounts_id, H5O_DATASET, close_map, outcnt_path, maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        outcounts_dataspace_id = H5Dget_space(outcounts_id);
        close_map.push({ outcounts_dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(realtime_id, H5O_DATASET, close_map, realtime_path, maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        realtime_dataspace_id = H5Dget_space(realtime_id);
        close_map.push({ realtime_dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(livetime_id, H5O_DATASET, close_map, livetime_path, maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        livetime_dataspace_id = H5Dget_space(livetime_id);
        close_map.push({ livetime_dataspace_id, H5O_DATASPACE });

        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logW << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);
        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Could not get dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {
            //logI<<"dims ["<<i<<"] ="<<dims_in[i]<< "\n";
            offset[i] = 0;
            count[i] = dims_in[i];
        }


        //chunking is 1 x col x samples
        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0 ||
            dims_in[1] > std::numeric_limits<size_t>::max() / dims_in[2])
        {
            _close_h5_objects(close_map);
            return false;
        }
        buffer.resize(static_cast<size_t>(dims_in[1] * dims_in[2])); // cols x spectra_size
        count_row[0] = dims_in[1];
        count_row[1] = dims_in[2];

        if (spec_vol->rows() < dims_in[0] || spec_vol->cols() < dims_in[1] || spec_vol->samples_size() < dims_in[2])
        {
            spec_vol->resize_and_zero(dims_in[0], dims_in[1], dims_in[2]);
        }

        count[0] = 1; //1 row

        memoryspace_id = H5Screate_simple(2, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;


        bool all_reads_ok = true;
        for (size_t row = 0; row < dims_in[0]; row++)
        {
            offset[0] = row;
            offset_meta[0] = row;

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, count.data(), nullptr);
            error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());

            if (error > -1) //no error
            {
                for (size_t col = 0; col < dims_in[1]; col++)
                {
                    offset_meta[1] = col;

                    data_struct::Spectra<T_real>* spectra = &((*spec_vol)[row][col]);

                    H5Sselect_hyperslab(livetime_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    H5Sselect_hyperslab(realtime_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    H5Sselect_hyperslab(inpcounts_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    H5Sselect_hyperslab(outcounts_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

                    error = _read_h5d<T_real>(realtime_id, memoryspace_meta_id, realtime_dataspace_id, H5P_DEFAULT, &real_time);
                    if (error > -1)
                    {
                        spectra->elapsed_realtime(real_time);
                    }
                    else all_reads_ok = false;
                    error = _read_h5d<T_real>(livetime_id, memoryspace_meta_id, livetime_dataspace_id, H5P_DEFAULT, &live_time);
                    if (error > -1)
                    {
                        spectra->elapsed_livetime(live_time);
                    }
                    else all_reads_ok = false;
                    error = _read_h5d<T_real>(inpcounts_id, memoryspace_meta_id, inpcounts_dataspace_id, H5P_DEFAULT, &in_cnt);
                    if (error > -1)
                    {
                        spectra->input_counts(in_cnt);
                    }
                    else all_reads_ok = false;
                    error = _read_h5d<T_real>(outcounts_id, memoryspace_meta_id, outcounts_dataspace_id, H5P_DEFAULT, &out_cnt);
                    if (error > -1)
                    {
                        spectra->output_counts(out_cnt);
                    }
                    else all_reads_ok = false;

                    //spectra->recalc_elapsed_livetime();

                    for (size_t s = 0; s < dims_in[2]; s++)
                    {
                        (*spectra)[s] = buffer[(col * dims_in[2]) + s];
                    }
                }
            }
            else
            {
                logE << "Could not read row " << row << "\n";
                all_reads_ok = false;
            }
        }


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_volume_bnl(std::string path, size_t detector_num, data_struct::Spectra_Volume<T_real>* spec_vol, bool log_error = true)
    {
        if (spec_vol == nullptr)
        {
            return false;
        }
        data_struct::Scan_Info<T_real> scan_info;
        T_real dwell = 1.0;
        bool has_scaninfo = get_scalers_and_metadata_bnl(path, scan_info);
        if (has_scaninfo)
        {
            // search for dwell time
            for (auto &itr : scan_info.extra_pvs)
            {
                if (itr.name == STR_BNL_PARAM_DWELL)
                {
                    try
                    {
                        dwell = static_cast<T_real>(std::stod(itr.value));
                    }
                    catch (const std::exception&)
                    {
                        logW << "Invalid dwell value '" << itr.value << "' in " << path << "\n";
                        return false;
                    }
                    break;
                }
            }
        }

        std::lock_guard<std::mutex> lock(_mutex);

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        if (log_error)
        {
            logI << path << " detector : " << detector_num << "\n";
        }
        hid_t    file_id = -1, dset_id = -1, dataspace_id = -1, maps_grp_id = -1, memoryspace_id = -1, memoryspace_meta_id = -1;
        herr_t   error = -1;
        std::string detector_path;
        std::vector<T_real> buffer;
        hsize_t offset_row[2] = { 0,0 };
        hsize_t count_row[2] = { 0,0 };
        hsize_t offset_meta[2] = { 0,0 };
        hsize_t count_meta[2] = { 1,1 };

        std::string counts_path;
        std::string incnt_path;
        std::string outcnt_path;
        std::string livetime_path;
        std::string realtime_path;


        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1, log_error))
            return false;

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "xrfmap", file_id, false, false))
        {
            _close_h5_objects(close_map);
            return false;
        }

        if (detector_num == (size_t)-1)
        {
            detector_path = "detsum";
        }
        else
        {
            detector_path = "det" + std::to_string(detector_num+1);
        }

        counts_path = detector_path + "/counts";
        //incnt_path = detector_path + "/inpcounts";
        //outcnt_path = detector_path + "/outcounts";
        //realtime_path = detector_path + "/realtime";
        //livetime_path = detector_path + "/livetime";

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, counts_path, maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });
        /*
        if (false == _open_h5_object(inpcounts_id, H5O_DATASET, close_map, incnt_path, maps_grp_id))
            return false;
        inpcounts_dataspace_id = H5Dget_space(inpcounts_id);
        close_map.push({ inpcounts_dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(outcounts_id, H5O_DATASET, close_map, outcnt_path, maps_grp_id))
            return false;
        outcounts_dataspace_id = H5Dget_space(outcounts_id);
        close_map.push({ outcounts_dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(realtime_id, H5O_DATASET, close_map, realtime_path, maps_grp_id))
            return false;
        realtime_dataspace_id = H5Dget_space(realtime_id);
        close_map.push({ realtime_dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(livetime_id, H5O_DATASET, close_map, livetime_path, maps_grp_id))
            return false;
        livetime_dataspace_id = H5Dget_space(livetime_id);
        close_map.push({ livetime_dataspace_id, H5O_DATASPACE });
        */
        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logW << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }

        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);

        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "Could not get dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        // width x height x samples
        for (int i = 0; i < rank; i++)
        {
            //logI<<"dims ["<<i<<"] ="<<dims_in[i]<< "\n";
            offset[i] = 0;
            count[i] = dims_in[i];
        }


        //chunking is 1 x col x samples
        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0 ||
            dims_in[1] > std::numeric_limits<size_t>::max() / dims_in[2])
        {
            _close_h5_objects(close_map);
            return false;
        }
        buffer.resize(static_cast<size_t>(dims_in[1] * dims_in[2])); // cols x spectra_size
        count_row[0] = dims_in[1];
        count_row[1] = dims_in[2];

        if (spec_vol->rows() < dims_in[0] || spec_vol->cols() < dims_in[1] || spec_vol->samples_size() < dims_in[2])
        {
            spec_vol->resize_and_zero(dims_in[0], dims_in[1], dims_in[2]);
        }

        count[0] = 1; //1 row

        memoryspace_id = H5Screate_simple(2, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);



        bool all_reads_ok = true;
        for (size_t row = 0; row < dims_in[0]; row++)
        {
            offset[0] = row;
            offset_meta[0] = row;

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, count.data(), nullptr);
            error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());

            if (error > -1) //no error
            {
                for (size_t col = 0; col < dims_in[1]; col++)
                {
                    offset_meta[1] = col;

                    data_struct::Spectra<T_real>* spectra = &((*spec_vol)[row][col]);
                    spectra->elapsed_livetime(dwell);
                    spectra->elapsed_realtime(dwell);
                    /*
                    H5Sselect_hyperslab(livetime_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    H5Sselect_hyperslab(realtime_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    H5Sselect_hyperslab(inpcounts_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    H5Sselect_hyperslab(outcounts_dataspace_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

                    error = H5Dread(realtime_id, H5T_NATIVE_REAL, memoryspace_meta_id, realtime_dataspace_id, H5P_DEFAULT, &real_time);
                    if (error > -1)
                    {
                        spectra->elapsed_realtime(real_time);
                    }
                    error = H5Dread(livetime_id, H5T_NATIVE_REAL, memoryspace_meta_id, livetime_dataspace_id, H5P_DEFAULT, &live_time);
                    if (error > -1)
                    {
                        spectra->elapsed_livetime(live_time);
                    }
                    error = H5Dread(inpcounts_id, H5T_NATIVE_REAL, memoryspace_meta_id, inpcounts_dataspace_id, H5P_DEFAULT, &in_cnt);
                    if (error > -1)
                    {
                        spectra->input_counts(in_cnt);
                    }
                    error = H5Dread(outcounts_id, H5T_NATIVE_REAL, memoryspace_meta_id, outcounts_dataspace_id, H5P_DEFAULT, &out_cnt);
                    if (error > -1)
                    {
                        spectra->output_counts(out_cnt);
                    }

                    //spectra->recalc_elapsed_livetime();
                    */
                    for (size_t s = 0; s < dims_in[2]; s++)
                    {
                        (*spectra)[s] = buffer[(col * dims_in[2]) + s];
                    }
                    // The data is float 32bit . I think it is dead time corrected because it is fractional.
                    // Initially thought it was normalized by dwell time.
                    //*spectra *= dwell; // counts can be saved in counts/sec and we fit in counts
                }
            }
            else
            {
                logE << "Could not read row " << row << "\n";
                all_reads_ok = false;
            }
        }


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_integrated_spectra_bnl(std::string path, size_t detector_num, data_struct::Spectra<T_real>* spec, [[maybe_unused]] bool log_error)
    {
        if (spec == nullptr)
        {
            return false;
        }
        data_struct::Spectra_Volume<T_real> spec_vol;
        bool retval = load_spectra_volume_bnl(path, detector_num, &spec_vol);
        if (retval)
        {
            *spec = spec_vol.integrate();
        }
        return retval;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_and_integrate_spectra_volume(std::string path, size_t detector_num, data_struct::Spectra<T_real>* spectra)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spectra == nullptr || detector_num > 3)
        {
            return false;
        }


        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << " detector : " << detector_num << "\n";

        hid_t    file_id = -1, dset_id = -1, dataspace_id = -1, maps_grp_id = -1, memoryspace_id = -1, memoryspace_meta_id = -1, dset_incnt_id = -1, dset_outcnt_id = -1, dset_rt_id = -1, dset_lt_id = -1;
        hid_t    dataspace_lt_id = -1, dataspace_rt_id = -1, dataspace_inct_id = -1, dataspace_outct_id = -1;
        herr_t   error = -1;
        std::string detector_path;
        std::vector<T_real> buffer;
        hsize_t offset_row[2] = { 0,0 };
        hsize_t count_row[2] = { 0,0 };
        hsize_t offset_meta[3] = { 0,0,0 };
        hsize_t count_meta[3] = { 1,1,1 };


        switch (detector_num)
        {
        case 0:
            detector_path = "data_a";
            break;
        case 1:
            detector_path = "data_b";
            break;
        case 2:
            detector_path = "data_c";
            break;
        case 3:
            detector_path = "data_d";
            break;
        default:
            detector_path = "";
            break;
        }

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "MAPS_RAW", file_id))
            return false;

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, detector_path, maps_grp_id))
            return false;
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, "livetime", maps_grp_id))
            return false;
        dataspace_lt_id = H5Dget_space(dset_lt_id);
        close_map.push({ dataspace_lt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, "realtime", maps_grp_id))
            return false;
        dataspace_rt_id = H5Dget_space(dset_rt_id);
        close_map.push({ dataspace_rt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_incnt_id, H5O_DATASET, close_map, "inputcounts", maps_grp_id))
            return false;
        dataspace_inct_id = H5Dget_space(dset_incnt_id);
        close_map.push({ dataspace_inct_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, "ouputcounts", maps_grp_id))
            return false;
        dataspace_outct_id = H5Dget_space(dset_outcnt_id);
        close_map.push({ dataspace_outct_id, H5O_DATASPACE });


        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logE << "Dataset /MAPS_RAW/" << detector_path << " rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }
        std::vector<hsize_t> dims_in(rank);
        std::vector<hsize_t> offset(rank);
        std::vector<hsize_t> count(rank);

        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset rank for MAPS_RAW/" << detector_path << "\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {

            offset[i] = 0;
            count[i] = dims_in[i];
        }

        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0 ||
            dims_in[0] > std::numeric_limits<size_t>::max() / dims_in[2])
        {
            _close_h5_objects(close_map);
            return false;
        }
        buffer.resize(static_cast<size_t>(dims_in[0] * dims_in[2])); // spectra_size x cols
        count_row[0] = dims_in[0];
        count_row[1] = dims_in[2];

        count[1] = 1; //1 row

        if ((hsize_t)spectra->size() != dims_in[0])
        {
            spectra->resize(dims_in[0]);
            spectra->setZero(dims_in[0]);
        }

        memoryspace_id = H5Screate_simple(2, count_row, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_meta, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset_row, nullptr, count_row, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;

        T_real live_time_total = 0.0;
        T_real real_time_total = 0.0;
        T_real in_cnt_total = 0.0;
        T_real out_cnt_total = 0.0;

        auto metadata_shape_is_valid = [&](hid_t space) -> bool
        {
            if (H5Sget_simple_extent_ndims(space) != 3) return false;
            hsize_t metadata_dims[3] = { 0,0,0 };
            return H5Sget_simple_extent_dims(space, metadata_dims, nullptr) >= 0 &&
                   detector_num < metadata_dims[0] && dims_in[1] <= metadata_dims[1] && dims_in[2] <= metadata_dims[2];
        };
        if (!metadata_shape_is_valid(dataspace_lt_id) || !metadata_shape_is_valid(dataspace_rt_id) ||
            !metadata_shape_is_valid(dataspace_inct_id) || !metadata_shape_is_valid(dataspace_outct_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        bool all_reads_ok = true;
        offset_meta[0] = detector_num;
        for (size_t row = 0; row < dims_in[1]; row++)
        {
            offset[1] = row;
            offset_meta[1] = row;

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset.data(), nullptr, count.data(), nullptr);
            error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, buffer.data());

            if (error > -1)
            {
                for (size_t col = 0; col < count_row[1]; col++)
                {
                    offset_meta[2] = col;

                    H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, &live_time);
                    if (error >= 0) live_time_total += live_time; else all_reads_ok = false;

                    H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, &real_time);
                    if (error >= 0) real_time_total += real_time; else all_reads_ok = false;

                    H5Sselect_hyperslab(dataspace_inct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_incnt_id, memoryspace_meta_id, dataspace_inct_id, H5P_DEFAULT, &in_cnt);
                    if (error >= 0) in_cnt_total += in_cnt; else all_reads_ok = false;

                    H5Sselect_hyperslab(dataspace_outct_id, H5S_SELECT_SET, offset_meta, nullptr, count_meta, nullptr);
                    error = _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outct_id, H5P_DEFAULT, &out_cnt);
                    if (error >= 0) out_cnt_total += out_cnt; else all_reads_ok = false;

                    for (size_t s = 0; s < count_row[0]; s++)
                    {
                        (*spectra)[s] += buffer[(count_row[1] * s) + col];
                    }
                }

                //logI<<"read row "<<row<<"\n";
            }
            else
            {
                logE << "reading row " << row << "\n";
                all_reads_ok = false;
            }
        }

        spectra->elapsed_livetime(live_time_total);
        spectra->elapsed_realtime(real_time_total);
        spectra->input_counts(in_cnt_total);
        spectra->output_counts(out_cnt_total);


        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_spectra_vol_analyzed_h5(std::string path,
                                      data_struct::Spectra_Volume<T_real>* spectra_volume,
                                      int row_idx_start = 0,
                                      int row_idx_end = -1,
                                      int col_idx_start = 0,
                                      int col_idx_end = -1)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (spectra_volume == nullptr)
        {
            return false;
        }

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";

        hid_t    file_id = -1, dset_id = -1, dataspace_id = -1, spec_grp_id = -1, memoryspace_id = -1, memoryspace_meta_id = -1, dset_incnt_id = -1, dset_outcnt_id = -1, dset_rt_id = -1, dset_lt_id = -1;
        hid_t    dataspace_lt_id = -1, dataspace_rt_id = -1, dataspace_inct_id = -1, dataspace_outct_id = -1;
        herr_t   error = -1;
        hsize_t dims_in[3] = { 0,0,0 };
        hsize_t offset[3] = { 0,0,0 };
        hsize_t count[3] = { 1,1,1 };
        hsize_t offset_time[2] = { 0,0 };
        hsize_t count_time[2] = { 1,1 };

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1, false))
            return false;

        if (false == _open_h5_object(spec_grp_id, H5O_GROUP, close_map, "/MAPS/Spectra", file_id))
            return false;

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "mca_arr", spec_grp_id))
            return false;
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, "Elapsed_Livetime", spec_grp_id))
            return false;
        dataspace_lt_id = H5Dget_space(dset_lt_id);
        close_map.push({ dataspace_lt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, "Elapsed_Realtime", spec_grp_id))
            return false;
        dataspace_rt_id = H5Dget_space(dset_rt_id);
        close_map.push({ dataspace_rt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_incnt_id, H5O_DATASET, close_map, "Input_Counts", spec_grp_id))
            return false;
        dataspace_inct_id = H5Dget_space(dset_incnt_id);
        close_map.push({ dataspace_inct_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, "Output_Counts", spec_grp_id))
            return false;
        dataspace_outct_id = H5Dget_space(dset_outcnt_id);
        close_map.push({ dataspace_outct_id, H5O_DATASPACE });


        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logE << "Dataset /MAPS/Spectra/mca_arr  rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }

        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset dims for /MAPS/Spectra/mca_arr" << "\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {

            offset[i] = 0;
            count[i] = dims_in[i];
        }

        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        row_idx_start = std::clamp(row_idx_start, 0, static_cast<int>(std::min<hsize_t>(dims_in[1], INT_MAX)));
        col_idx_start = std::clamp(col_idx_start, 0, static_cast<int>(std::min<hsize_t>(dims_in[2], INT_MAX)));
        if (row_idx_end < row_idx_start || static_cast<hsize_t>(row_idx_end) > dims_in[1]) row_idx_end = static_cast<int>(dims_in[1]);
        if (col_idx_end < col_idx_start || static_cast<hsize_t>(col_idx_end) > dims_in[2]) col_idx_end = static_cast<int>(dims_in[2]);

        spectra_volume->resize_and_zero(dims_in[1], dims_in[2], dims_in[0]);

        //buffer = new T_real [dims_in[0] * dims_in[2]]; // cols x spectra_size
        count[0] = dims_in[0];
        count[1] = 1;
        count[2] = 1;

        memoryspace_id = H5Screate_simple(3, count, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(2, count_time, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;

        //offset[1] = row;

        bool all_reads_ok = true;
        for (size_t row = (size_t)row_idx_start; row < (size_t)row_idx_end; row++)
        {
            offset[1] = row;
            offset_time[0] = row;
            for (size_t col = (size_t)col_idx_start; col < (size_t)col_idx_end; col++)
            {
                data_struct::Spectra<T_real>* spectra = &((*spectra_volume)[row][col]);
                offset[2] = col;
                offset_time[1] = col;
                H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);

                //error = H5Dread (dset_id, H5T_NATIVE_REAL, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(*spectra)[0]);
                error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)spectra->data());
                if (error != 0)
                {
                    logW << "Counld not read row " << row << " col " << col << "\n";
                    all_reads_ok = false;
                    continue;
                }

                H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_inct_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_outct_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

                if (_read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, (void*)&real_time) < 0 ||
                    _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, (void*)&live_time) < 0 ||
                    _read_h5d<T_real>(dset_incnt_id, memoryspace_meta_id, dataspace_inct_id, H5P_DEFAULT, (void*)&in_cnt) < 0 ||
                    _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outct_id, H5P_DEFAULT, (void*)&out_cnt) < 0)
                {
                    all_reads_ok = false;
                    continue;
                }

                spectra->elapsed_livetime(live_time);
                spectra->elapsed_realtime(real_time);
                spectra->input_counts(in_cnt);
                spectra->output_counts(out_cnt);
            }
        }

        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s\n";

        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_integrated_spectra_analyzed_h5(std::string path, data_struct::Spectra<T_real>* spectra, [[maybe_unused]] ROI_Vec* roi = nullptr, bool log_error=true)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        hid_t    file_id = -1;

        if (spectra == nullptr)
        {
            logE << "Null spectra output passed while loading " << path << "\n";
            return false;
        }

        file_id = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file_id < 0)
        {
            if (log_error)
            {
                logE << "opening file " << path << "\n";
            }
            return false;
        }

        return _load_integrated_spectra_analyzed_h5(file_id, spectra);
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_integrated_spectra_analyzed_h5_roi(const std::string &path, const ROI_Vec& roi_pizels, data_struct::Spectra<T_real>* int_spectra, std::unordered_map<std::string, T_real> &out_scaler_sum_map)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (int_spectra == nullptr || roi_pizels.empty())
        {
            return false;
        }

        bool is_v9 = false;
        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";

        hid_t    file_id = -1, dset_id = -1, dataspace_id = -1, spec_grp_id = -1, memoryspace_id = -1, memoryspace_meta_id = -1, dset_incnt_id = -1, dset_outcnt_id = -1;
        hid_t   memoryspace_1 = -1;
        hid_t    dset_rt_id = -1, dset_lt_id = -1, dset_scalers = -1, dset_scaler_names = -1;
        hid_t    dataspace_lt_id = -1, dataspace_rt_id = -1, dataspace_inct_id = -1, dataspace_outct_id = -1, dataspace_scalers = -1, dataspace_scaler_names = -1;
        herr_t   error = -1;
        hsize_t dims_in[3] = { 0,0,0 };
        hsize_t offset[3] = { 0,0,0 };
        hsize_t count[3] = { 1,1,1 };
        hsize_t offset_time[2] = { 0,0 };
        hsize_t count_time[2] = { 1,1 };
        hsize_t offset_1[1] = { 0 };
        hsize_t count_1[1] = { 1 };

        
        T_real us_ic_sum = 0.0, ds_ic_sum = 0.0, sr_curr_summ = 0.0, tmp_flt = 0.0;
        hsize_t elt_off = (hsize_t)-1, ert_off = (hsize_t)-1, in_off = (hsize_t)-1, out_off = (hsize_t)-1;
        hsize_t us_ic_off = (hsize_t)-1, ds_ic_off = (hsize_t)-1, sr_curr_off = (hsize_t)-1;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1, false))
            return false;

        if (false == _open_h5_object(spec_grp_id, H5O_GROUP, close_map, "/MAPS/Spectra", file_id, false, false))
        {
            if (false == _open_h5_object(spec_grp_id, H5O_GROUP, close_map, "/MAPS", file_id))
            {
                return false;
            }
        }
        
        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "mca_arr", spec_grp_id))
        {
            return false;
        }
        
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_scalers, H5O_DATASET, close_map, "/MAPS/Scalers/Values", file_id, false, false))
        {
            if (false == _open_h5_object(dset_scalers, H5O_DATASET, close_map, "scalers", spec_grp_id))
            {
                return false;
            }
        }
        if (false == _open_h5_object(dset_scaler_names, H5O_DATASET, close_map, "/MAPS/Scalers/Names", file_id, false, false))
        {
            if (false == _open_h5_object(dset_scaler_names, H5O_DATASET, close_map, "scaler_names", spec_grp_id))
            {
                return false;
            }
        }

        dataspace_scalers = H5Dget_space(dset_scalers);
        close_map.push({ dataspace_scalers, H5O_DATASPACE });

        dataspace_scaler_names = H5Dget_space(dset_scaler_names);
        close_map.push({ dataspace_scaler_names, H5O_DATASPACE });
        hid_t memtype = H5Tcopy(H5T_C_S1);
        H5Tset_size(memtype, 255);
        close_map.push({ memtype, H5O_DATATYPE });

        //  read scaler names and search for elt1, ert1, incnt1, outcnt1
        hsize_t dims_out[1] = { 0 };
        if (H5Sget_simple_extent_ndims(dataspace_scaler_names) != 1 ||
            H5Sget_simple_extent_dims(dataspace_scaler_names, dims_out, nullptr) < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        char tmp_name[256] = { 0 };
        memoryspace_1 = H5Screate_simple(1, count, nullptr);
        close_map.push({ memoryspace_1, H5O_DATASPACE });
        for (hsize_t idx = 0; idx < dims_out[0]; idx++)
        {
            offset_1[0] = idx;
            memset(&tmp_name[0], 0, 255);
            H5Sselect_hyperslab(dataspace_scaler_names, H5S_SELECT_SET, offset_1, nullptr, count_1, nullptr);
            error = H5Dread(dset_scaler_names, memtype, memoryspace_1, dataspace_scaler_names, H5P_DEFAULT, (void*)&tmp_name[0]);
            if (error == 0)
            {
                auto end_ptr = std::find(tmp_name, tmp_name + 256, '\0');
                std::string name(tmp_name, end_ptr);
                
                if (name == STR_ELT + "1")
                {
                    elt_off = idx;
                }
                else if (name == STR_ERT + "1")
                {
                    ert_off = idx;
                }
                else if (name == STR_ICR + "1")
                {
                    in_off = idx;
                }
                else if (name == STR_OCR + "1")
                {
                    out_off = idx;
                }
                else if (name == STR_US_IC)
                {
                    us_ic_off = idx;
                }
                else if (name == STR_DS_IC)
                {
                    ds_ic_off = idx;
                }
                else if (name == STR_SR_CURRENT)
                {
                    sr_curr_off = idx;
                }
            }
        }

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, "Elapsed_Livetime", spec_grp_id, false, false))
        {
            is_v9 = true;
            H5Tclose(memtype);
        }
        else
        {
            dataspace_lt_id = H5Dget_space(dset_lt_id);
            close_map.push({ dataspace_lt_id, H5O_DATASPACE });

            if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, "Elapsed_Realtime", spec_grp_id))
                return false;
            dataspace_rt_id = H5Dget_space(dset_rt_id);
            close_map.push({ dataspace_rt_id, H5O_DATASPACE });

            if (false == _open_h5_object(dset_incnt_id, H5O_DATASET, close_map, "Input_Counts", spec_grp_id))
                return false;
            dataspace_inct_id = H5Dget_space(dset_incnt_id);
            close_map.push({ dataspace_inct_id, H5O_DATASPACE });

            if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, "Output_Counts", spec_grp_id))
                return false;
            dataspace_outct_id = H5Dget_space(dset_outcnt_id);
            close_map.push({ dataspace_outct_id, H5O_DATASPACE });
        }

        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logE << "Dataset /MAPS/Spectra/mca_arr  rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }

        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset dims for /MAPS/Spectra/mca_arr" << "\n";
            return false;
        }

        if (dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0 ||
            H5Sget_simple_extent_ndims(dataspace_scalers) != 3)
        {
            _close_h5_objects(close_map);
            return false;
        }
        hsize_t scaler_dims[3] = { 0,0,0 };
        if (H5Sget_simple_extent_dims(dataspace_scalers, scaler_dims, nullptr) < 0 ||
            scaler_dims[1] < dims_in[1] || scaler_dims[2] < dims_in[2])
        {
            _close_h5_objects(close_map);
            return false;
        }

        for (int i = 0; i < rank; i++)
        {

            offset[i] = 0;
            count[i] = dims_in[i];
        }


        int_spectra->resize(dims_in[0]);
        int_spectra->setZero(dims_in[0]);

        count[0] = dims_in[0];
        count[1] = 1;
        count[2] = 1;

        memoryspace_id = H5Screate_simple(3, count, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(2, count_time, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;

        bool all_reads_ok = true;
        T_real sum_pixel = 0.0;
        for (auto& itr : roi_pizels)
        {
            if (itr.first < 0 || itr.second < 0 ||
                static_cast<hsize_t>(itr.first) >= dims_in[2] || static_cast<hsize_t>(itr.second) >= dims_in[1])
            {
                all_reads_ok = false;
                continue;
            }
            hsize_t xoffset = itr.first;
            hsize_t yoffset = itr.second;
            
            offset[0] = 0;
            offset[1] = yoffset;
            offset_time[0] = yoffset;
            offset[2] = xoffset;
            offset_time[1] = xoffset;

            count[0] = dims_in[0];

            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);

            data_struct::Spectra<T_real> spectra;
            spectra.resize(dims_in[0]);

            error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)spectra.data());
            if (error != 0)
            {
                logW << "Counld not read row " << yoffset << " col " << xoffset << "\n";
                all_reads_ok = false;
                continue;
            }

            if (us_ic_off != static_cast<hsize_t>(-1))
            {
                count[0] = 1;
                offset[0] = us_ic_off;
                H5Sselect_hyperslab(dataspace_scalers, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                error = _read_h5d<T_real>(dset_scalers, memoryspace_meta_id, dataspace_scalers, H5P_DEFAULT, (void*)&tmp_flt);
                if (error != 0)
                {   
                    logW<<"Could not read us_ic at index "<<itr.first<<" , "<<itr.second<<"\n";
                    all_reads_ok = false;
                }
                else
                {
                    us_ic_sum += tmp_flt;
                }
            }
            if (ds_ic_off != static_cast<hsize_t>(-1))
            {
                count[0] = 1;
                offset[0] = ds_ic_off;
                H5Sselect_hyperslab(dataspace_scalers, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                error = _read_h5d<T_real>(dset_scalers, memoryspace_meta_id, dataspace_scalers, H5P_DEFAULT, (void*)&tmp_flt);
                if (error != 0)
                {   
                    logW<<"Could not read ds_ic at index "<<itr.first<<" , "<<itr.second<<"\n";
                    all_reads_ok = false;
                }
                else
                {
                    ds_ic_sum += tmp_flt;
                }
            }
            if (sr_curr_off != static_cast<hsize_t>(-1))
            {
                count[0] = 1;
                offset[0] = sr_curr_off;
                H5Sselect_hyperslab(dataspace_scalers, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                error = _read_h5d<T_real>(dset_scalers, memoryspace_meta_id, dataspace_scalers, H5P_DEFAULT, (void*)&tmp_flt);
                if (error != 0)
                {   
                    logW<<"Could not read sr_curr_off at index "<<itr.first<<" , "<<itr.second<<"\n";
                    all_reads_ok = false;
                }
                else
                {
                    sr_curr_summ += tmp_flt;
                }
            }

            if (is_v9)
            {
                if (elt_off == static_cast<hsize_t>(-1) || ert_off == static_cast<hsize_t>(-1) ||
                    in_off == static_cast<hsize_t>(-1) || out_off == static_cast<hsize_t>(-1))
                {
                    all_reads_ok = false;
                    continue;
                }
                count[0] = 1;

                offset[0] = elt_off;
                H5Sselect_hyperslab(dataspace_scalers, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                error = _read_h5d<T_real>(dset_scalers, memoryspace_meta_id, dataspace_scalers, H5P_DEFAULT, (void*)&live_time);
                if (error != 0)
                    live_time = 0;

                offset[0] = ert_off;
                H5Sselect_hyperslab(dataspace_scalers, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                error = _read_h5d<T_real>(dset_scalers, memoryspace_meta_id, dataspace_scalers, H5P_DEFAULT, (void*)&real_time);
                if (error != 0)
                    real_time = 0;

                offset[0] = in_off;
                H5Sselect_hyperslab(dataspace_scalers, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                error = _read_h5d<T_real>(dset_scalers, memoryspace_meta_id, dataspace_scalers, H5P_DEFAULT, (void*)&in_cnt);
                if (error != 0)
                    in_cnt = 0;

                offset[0] = out_off;
                H5Sselect_hyperslab(dataspace_scalers, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                error = _read_h5d<T_real>(dset_scalers, memoryspace_meta_id, dataspace_scalers, H5P_DEFAULT, (void*)&out_cnt);
                if (error != 0)
                    out_cnt = 0;
            }
            else
            {
                H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_inct_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_outct_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

                if (_read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, (void*)&real_time) < 0 ||
                    _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, (void*)&live_time) < 0 ||
                    _read_h5d<T_real>(dset_incnt_id, memoryspace_meta_id, dataspace_inct_id, H5P_DEFAULT, (void*)&in_cnt) < 0 ||
                    _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outct_id, H5P_DEFAULT, (void*)&out_cnt) < 0)
                {
                    all_reads_ok = false;
                    continue;
                }
            }

            spectra.elapsed_livetime(live_time);
            spectra.elapsed_realtime(real_time);
            spectra.input_counts(in_cnt);
            spectra.output_counts(out_cnt);

            if(false == int_spectra->add(spectra))
            {
                logW<<"Could not add spectra to int_spectra\n";
                all_reads_ok = false;
                continue;
            }
            sum_pixel += 1.0;
        }

        //int_spectra->recalc_elapsed_livetime();

        _close_h5_objects(close_map);

        if (sum_pixel <= 0)
        {
            return false;
        }
        out_scaler_sum_map[STR_US_IC] = us_ic_sum / sum_pixel;
        out_scaler_sum_map[STR_DS_IC] = ds_ic_sum / sum_pixel;
        out_scaler_sum_map[STR_SR_CURRENT] = sr_curr_summ / sum_pixel;

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s\n";

        return all_reads_ok;
    }
 
    //-----------------------------------------------------------------------------

    /**
    * Loads only Upstream/Downstream Ion chambers and SR_Current
    */

    template<typename T_real>
    bool load_quantification_scalers_analyzed_h5(std::string path, data_struct::Params_Override<T_real> *override_values, data_struct::Amp_Sensitivity<T_real>* out_amp_sens = nullptr)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (override_values == nullptr)
        {
            return false;
        }

        //_is_loaded = ERROR_LOADING;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";

        std::map<std::string, data_struct::ArrayXXr<T_real>> scalers_map;
        T_real srcurrent = 1, us_ic = 1, us_fm = 1, ds_ic = 1;
        hid_t    file_id = -1, ds_ic_id = -1, us_ic_id = -1, us_fm_id = -1, srcurrent_id = -1;
        //herr_t   error;
        //hsize_t offset[1] = {0};
        hsize_t count[1] = { 1 };
        hid_t readwrite_space = H5Screate_simple(1, &count[0], &count[0]);
        close_map.push({ readwrite_space, H5O_DATASPACE });
        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;

        if (false == _open_h5_object(ds_ic_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard0/Scalers/DS_IC", file_id, false, false))
        {
            if (false == _open_h5_object(ds_ic_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard1/Scalers/DS_IC", file_id, false, false))
            {
                ds_ic_id = -1;
                override_values->DS_IC = 1.0;
            }
        }
            
        if (false == _open_h5_object(us_ic_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard0/Scalers/US_IC", file_id, false, false))
        {
            if (false == _open_h5_object(us_ic_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard1/Scalers/US_IC", file_id, false, false))
            {
                us_ic_id = -1;
                override_values->US_IC = 1.0;
            }
        }

        if (false == _open_h5_object(us_fm_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard0/Scalers/US_FM", file_id, false, false))
        {
            if (false == _open_h5_object(us_fm_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard1/Scalers/US_FM", file_id, false, false))
            {
                us_fm_id = -1;
                override_values->US_FM = 1.0;
            }
        }

        if (false == _open_h5_object(srcurrent_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard0/Scalers/SR_Current", file_id, false, false))
        {
            if (false == _open_h5_object(srcurrent_id, H5O_DATASET, close_map, "/MAPS/Quantification/Standard1/Scalers/SR_Current", file_id, false, false))
            {
                srcurrent_id = -1;
                override_values->sr_current = 1.0;
            }
        }

        if (srcurrent_id == -1 || us_ic_id == -1 || us_fm_id == -1 || ds_ic_id == -1)
        {
            load_scalers_analyzed_h5(path, scalers_map);
        }


        bool all_reads_ok = true;
        auto read_scalar = [&](hid_t dataset, T_real& value) -> bool
        {
            hid_t space = H5Dget_space(dataset);
            if (space < 0) return false;
            close_map.push({ space, H5O_DATASPACE });
            if (H5Sget_simple_extent_npoints(space) != 1) return false;
            return _read_h5d<T_real>(dataset, readwrite_space, space, H5P_DEFAULT, &value) >= 0;
        };

        if (srcurrent_id > -1)
        {
            if (read_scalar(srcurrent_id, srcurrent))
            {
                override_values->sr_current = (srcurrent);
            }
            else all_reads_ok = false;
        }
        else if(scalers_map.contains(STR_SR_CURRENT) && scalers_map.at(STR_SR_CURRENT).size() > 0)
        {
            override_values->sr_current = scalers_map.at(STR_SR_CURRENT).sum() / scalers_map.at(STR_SR_CURRENT).size();
        }

        if (us_ic_id > -1)
        {
            if (read_scalar(us_ic_id, us_ic))
            {
                override_values->US_IC = (us_ic);
            }
            else all_reads_ok = false;
        }
        else if (scalers_map.contains(STR_US_IC) && scalers_map.at(STR_US_IC).size() > 0)
        {
            override_values->US_IC = scalers_map.at(STR_US_IC).sum() / scalers_map.at(STR_US_IC).size();
        }

        if (us_fm_id > -1)
        {
            if (read_scalar(us_fm_id, us_fm))
            {
                override_values->US_FM = (us_fm);
            }
            else all_reads_ok = false;
        }
        else if (scalers_map.contains(STR_US_FM) && scalers_map.at(STR_US_FM).size() > 0)
        {
            override_values->US_FM = scalers_map.at(STR_US_FM).sum() / scalers_map.at(STR_US_FM).size();
        }

        if (ds_ic_id > -1)
        {
            if (read_scalar(ds_ic_id, ds_ic))
            {
                override_values->DS_IC = (ds_ic);
            }
            else all_reads_ok = false;
        }
        else if (scalers_map.contains(STR_DS_IC) && scalers_map.at(STR_DS_IC).size() > 0)
        {
            override_values->DS_IC = scalers_map.at(STR_DS_IC).sum() / scalers_map.at(STR_DS_IC).size();
        }

        // This file is a standard's own analyzed h5, so its amplifier sensitivities
        // describe the standard's scan. Prefer a Quantification/Standard<N> copy when
        // the file already carries one, otherwise fall back to the top level scalers
        // the dataset was saved with.
        if (out_amp_sens != nullptr)
        {
            const std::string top_level = "/MAPS/" + STR_SCALERS + "/";
            const std::string std0 = "/MAPS/Quantification/Standard0/" + STR_SCALERS + "/";
            const std::string std1 = "/MAPS/Quantification/Standard1/" + STR_SCALERS + "/";

            for (const auto& base : { std0, std1, top_level })
            {
                bool got_us = _load_amp_pair<T_real>(file_id, close_map, base + STR_US_AMP_NUM, base + STR_US_AMP_UNIT, out_amp_sens->us_num, out_amp_sens->us_unit);
                bool got_ds = _load_amp_pair<T_real>(file_id, close_map, base + STR_DS_AMP_NUM, base + STR_DS_AMP_UNIT, out_amp_sens->ds_num, out_amp_sens->ds_unit);
                if (got_us || got_ds)
                {
                    break;
                }
            }
        }

        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        //std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool _load_calibration_curve_analyzed_h5(hid_t file_id, Fitting_Routines fitting_routine, data_struct::Detector<T_real>* detector)
    {
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        hid_t cc_id;
        hid_t cc_labels_id;
        
        std::string str_cc_ds = "/MAPS/"+ STR_QUANTIFICATION + "/" + STR_CALIBRATION +  "/" + Fitting_Routine_To_Str.at(fitting_routine) + "/" + STR_CALIB_CURVE + STR_DS_IC;
        std::string str_cc_us = "/MAPS/" + STR_QUANTIFICATION + "/" + STR_CALIBRATION + "/" + Fitting_Routine_To_Str.at(fitting_routine) + "/" + STR_CALIB_CURVE + STR_US_IC;
        std::string str_cc_us_fm = "/MAPS/" + STR_QUANTIFICATION + "/" + STR_CALIBRATION + "/" + Fitting_Routine_To_Str.at(fitting_routine) + "/" + STR_CALIB_CURVE + STR_US_FM;
        std::string str_cc_sr = "/MAPS/" + STR_QUANTIFICATION + "/" + STR_CALIBRATION + "/" + Fitting_Routine_To_Str.at(fitting_routine) + "/" + STR_CALIB_CURVE + STR_SR_CURRENT;
        std::string str_cc_labels = "/MAPS/" + STR_QUANTIFICATION + "/" + STR_CALIBRATION + "/" + Fitting_Routine_To_Str.at(fitting_routine) + "/" + STR_CALIB_LABELS;
        
        if (false == _open_h5_object(cc_labels_id, H5O_DATASET, close_map, str_cc_labels, file_id))
        {
            logW << "Could not find labels " << str_cc_labels << ". Can not load the rest for " << Fitting_Routine_To_Str.at(fitting_routine) << "\n";
            return false;
        }

        std::map <std::string, std::string> ion_chambers = { {STR_DS_IC,str_cc_ds}, {STR_US_IC,str_cc_us}, {STR_US_FM,str_cc_us_fm}, {STR_SR_CURRENT,str_cc_sr} };

        // read ion chambers DS_IC, US_IC, and SR_Current
        for (auto& itr : ion_chambers)
        {
            //detector->fitting_quant_map.at(fitting_routine)[itr.first] = Quantification_Scaler_Struct<T_real>();
            if (true == _open_h5_object(cc_id, H5O_DATASET, close_map, itr.second.c_str(), file_id, false, false))
            {
                hsize_t offset[2] = { 0,0 };
                hsize_t count[2] = { 1,1 };
                hsize_t dims_in[2] = { 0,0 };
                hid_t d_space = H5Dget_space(cc_id);
                close_map.push({ d_space, H5O_DATASPACE });
                hid_t d_type = H5Dget_type(cc_id);
                close_map.push({ d_type, H5O_DATATYPE });

                int rank = H5Sget_simple_extent_ndims(d_space);
                if (rank != 2)
                {
                    _close_h5_objects(close_map);
                    logE << itr.second <<"  rank != 2. rank = " << rank << ". Can't load dataset. returning" << "\n";
                    return false;
                }

                int status_n = H5Sget_simple_extent_dims(d_space, &dims_in[0], nullptr);
                if (status_n < 0)
                {
                    _close_h5_objects(close_map);
                    logE << "getting dataset dims for "<< itr.second << "\n";
                    return false;
                }

                for (int i = 0; i < rank; i++)
                {

                    offset[i] = 0;
                    count[i] = dims_in[i];
                }

                //detector->fitting_quant_map.at(fitting_routine).at(itr.first).at(data_struct::Electron_Shell::K_SHELL)

                //detector->fitting_quant_map.at(fitting_routine).at(itr.first][data_struct::Electron_Shell::K_SHELL].resize(count[1]);
                //detector->fitting_quant_map.at(fitting_routine).at(itr.first][data_struct::Electron_Shell::L_SHELL].resize(count[1]);
                //detector->fitting_quant_map.at(fitting_routine)[itr.first][data_struct::Electron_Shell::M_SHELL].resize(count[1]);
                // vector < Element_Quant<T_real>
            }
            else
            {
                logW << "Could not find " << itr.second << "\n";
            }
        }

        _close_h5_objects(close_map);

        return true;
    }

    //-----------------------------------------------------------------------------

    /**
    * Loads whole quantification info
    */

    // TODO FINISH before using
    template<typename T_real>
    bool load_quantification_analyzed_h5(std::string path, data_struct::Detector<T_real>* detector)
    {

        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        quantification::models::Quantification_Model<T_real> quantification_model;

        int num_standards = 0;

        hid_t file_id = -1;
        hid_t num_standards_id = -1;
        hid_t name_id = -1;
        hid_t ic_id = -1;

        herr_t status;

        char dset_name[2048] = { 0 };

        hsize_t count[1] = { 1 };

        std::vector< Fitting_Routines> fit_routes = { Fitting_Routines::NNLS, Fitting_Routines::GAUSS_MATRIX ,Fitting_Routines::ROI, Fitting_Routines::SVD };

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        if (detector == nullptr)
        {
            logW << "Can not load to nullptr detector\n";
            return false;
        }

        hid_t readwrite_space = H5Screate_simple(1, &count[0], &count[0]);
        close_map.push({ readwrite_space, H5O_DATASPACE });

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            // close map done in _open_h5_object fail
            logE << "Failed to open " << path << "\n";
            return false;
        }

        if (_open_h5_object(num_standards_id, H5O_DATASET, close_map, "/MAPS/Quantification/Number_Of_Standards", file_id))
        {
            hid_t d_space = H5Dget_space(num_standards_id);
            close_map.push({ d_space, H5O_DATASPACE });
            if (H5Sget_simple_extent_npoints(d_space) != 1 ||
                H5Dread(num_standards_id, H5T_NATIVE_INT, readwrite_space, d_space, H5P_DEFAULT, &num_standards) < 0 ||
                num_standards < 0 || num_standards > 10000)
            {
                _close_h5_objects(close_map);
                return false;
            }
        }
        else
        {
            // close map done in _open_h5_object fail
            logE << "Could not determine the number of standards! Returning\n";
            return false;
        }

        // Init fit quant map with all fitting routines
        for (auto& itr : fit_routes)
        {
            detector->fitting_quant_map[itr] = Fitting_Quantification_Struct<T_real>();
        }

        // iterate over number of standards and load 
        for (int i = 0; i < num_standards; i++)
        {
            // name
            std::string std_name = "";
            std::string str_std_name_loc = "/MAPS/Quantification/Standard" + std::to_string(i) + "/" + STR_STANDARD_NAME;
            if (_open_h5_object(name_id, H5O_DATASET, close_map, str_std_name_loc, file_id, false, false))
            {
                hid_t d_space = H5Dget_space(name_id);
                close_map.push({ d_space, H5O_DATASPACE });
                hid_t name_memtype = H5Tcopy(H5T_C_S1);
                H5Tset_size(name_memtype, sizeof(dset_name) - 1);
                close_map.push({ name_memtype, H5O_DATATYPE });
                memset(dset_name, 0, sizeof(dset_name));
                status = H5Sget_simple_extent_npoints(d_space) == 1
                       ? H5Dread(name_id, name_memtype, readwrite_space, d_space, H5P_DEFAULT, dset_name)
                       : -1;
                if (status > -1)
                {
                    std_name = std::string(dset_name, strnlen(dset_name, sizeof(dset_name)));
                    std_name.erase(std::remove_if(std_name.begin(), std_name.end(), ::isspace), std_name.end());
                }
            }
            
            if (std_name.length() == 0)
            {
                std_name = std::to_string(i);
            }

            detector->quantification_standards[std_name] = Quantification_Standard<T_real>();
            detector->quantification_standards[std_name].standard_filename = std_name;

            std::vector <std::string> ion_chambers = { STR_DS_IC, STR_US_IC, STR_US_FM, STR_SR_CURRENT };

            // read ion chambers DS_IC, US_IC, and SR_Current
            for (auto& itr : ion_chambers)
            {
                std::string str_loc = "/MAPS/Quantification/Standard" + std::to_string(i) + "/" + STR_SCALERS + "/" + itr;
                if (_open_h5_object(ic_id, H5O_DATASET, close_map, str_loc, file_id, false, false))
                {

                    hid_t d_space = H5Dget_space(ic_id);
                    close_map.push({ d_space, H5O_DATASPACE });
                    hid_t d_type = H5Dget_type(ic_id);
                    close_map.push({ d_type, H5O_DATATYPE });


                    T_real* val_addr = nullptr;

                    if (itr == STR_DS_IC)
                        val_addr = &(detector->quantification_standards[std_name].DS_IC);
                    else if (itr == STR_US_IC)
                        val_addr = &(detector->quantification_standards[std_name].US_IC);
                    else if (itr == STR_US_FM)
                        val_addr = &(detector->quantification_standards[std_name].US_FM);
                    else if (itr == STR_SR_CURRENT)
                        val_addr = &(detector->quantification_standards[std_name].sr_current);
                    else
                        val_addr = nullptr;
                    

                    if (val_addr != nullptr)
                    {
                        //read value
                        status = _read_h5d<T_real>(ic_id, readwrite_space, d_space, H5P_DEFAULT, (void*)val_addr);
                        if (status > -1)
                        {
                            Quantification_Standard<T_real>* quantification_standard = &(detector->quantification_standards[std_name]);
                            for (auto& fit_itr : fit_routes)
                            {
                                detector->update_element_quants(fit_itr, itr, quantification_standard, &quantification_model, *val_addr);
                            }
                        }
                        else
                        {
                            logE << "Could not read in " << str_loc << "\n";
                        }
                    }
                }
            }

            // read this standard's own amplifier sensitivities. Unlike the ion
            // chambers these do not feed update_element_quants; they are carried on
            // the standard so a re-save reproduces them. Absent for standards whose
            // scan recorded no amp pvs.
            {
                std::string amp_base = "/MAPS/Quantification/Standard" + std::to_string(i) + "/" + STR_SCALERS + "/";
                Amp_Sensitivity<T_real>& q_amps = detector->quantification_standards[std_name].amp_sens;
                _load_amp_pair<T_real>(file_id, close_map, amp_base + STR_US_AMP_NUM, amp_base + STR_US_AMP_UNIT, q_amps.us_num, q_amps.us_unit);
                _load_amp_pair<T_real>(file_id, close_map, amp_base + STR_DS_AMP_NUM, amp_base + STR_DS_AMP_UNIT, q_amps.ds_num, q_amps.ds_unit);
            }
        }

        for (auto& itr : fit_routes)
        {
            _load_calibration_curve_analyzed_h5(file_id, itr, detector);
        }

        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_scalers_analyzed_h5(std::string path, std::map<std::string, data_struct::ArrayXXr<T_real>> &scalers_map)
    {
        hid_t file_id = -1;
        hid_t maps_grp_id = -1;
        hid_t counts_dset_id, channels_dset_id, counts_dspace_id, channels_dspace_id;
        hid_t memoryspace_id, memoryspace_name_id, error;
        hsize_t offset[3] = { 0,0,0 };
        hsize_t count[3] = { 1,1,1 };
        hsize_t offset_name[1] = { 0 };
        hsize_t count_name[1] = { 1 };
        char tmp_name[255] = { 0 };
        hid_t   filetype, memtype, status;

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            logE << "Failed to open " << path << "\n";
            return false;
        }

        if (false == _open_h5_object(maps_grp_id, H5O_GROUP, close_map, "MAPS", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        
        if (false == _open_h5_object(counts_dset_id, H5O_DATASET, close_map, "Scalers/Values", maps_grp_id, false, false))
        {
            if (false == _open_h5_object(counts_dset_id, H5O_DATASET, close_map, "scalers", maps_grp_id, false, false))
            {
                _close_h5_objects(close_map);
                return false;
            }
        }
        counts_dspace_id = H5Dget_space(counts_dset_id);
        close_map.push({ counts_dspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(channels_dset_id, H5O_DATASET, close_map, "Scalers/Names", maps_grp_id, false, false))
        {
            if (false == _open_h5_object(channels_dset_id, H5O_DATASET, close_map, "scaler_names", maps_grp_id))
            {
                _close_h5_objects(close_map);
                return false;
            }
        }
        
        channels_dspace_id = H5Dget_space(channels_dset_id);
        close_map.push({ channels_dspace_id, H5O_DATASPACE });

        int rank = H5Sget_simple_extent_ndims(counts_dspace_id);
        if (rank != 3)
        {
            _close_h5_objects(close_map);
            logE << "Error getting rank for /MAPS/Scalers/Values\n";
            return false;
        }
        std::vector<hsize_t> dims_out(rank);
        if (H5Sget_simple_extent_dims(counts_dspace_id, dims_out.data(), nullptr) < 0 ||
            dims_out[0] == 0 || dims_out[1] == 0 || dims_out[2] == 0 ||
            dims_out[1] > std::numeric_limits<size_t>::max() / dims_out[2] ||
            H5Sget_simple_extent_ndims(channels_dspace_id) != 1)
        {
            _close_h5_objects(close_map);
            return false;
        }
        hsize_t channel_dims[1] = { 0 };
        if (H5Sget_simple_extent_dims(channels_dspace_id, channel_dims, nullptr) < 0 || channel_dims[0] < dims_out[0])
        {
            _close_h5_objects(close_map);
            return false;
        }

        filetype = H5Tcopy(H5T_C_S1);
        close_map.push({ filetype, H5O_DATATYPE });
        H5Tset_size(filetype, 256);
        memtype = H5Tcopy(H5T_C_S1);
        close_map.push({ memtype, H5O_DATATYPE });
        status = H5Tset_size(memtype, 255);

        for (int i = 0; i < 3; i++)
        {
            offset[i] = 0;
            count[i] = dims_out[i];
        }

        count[0] = 1;

        memoryspace_id = H5Screate_simple(3, count, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_name_id = H5Screate_simple(1, count_name, nullptr);
        close_map.push({ memoryspace_name_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        H5Sselect_hyperslab(memoryspace_name_id, H5S_SELECT_SET, offset_name, nullptr, count_name, nullptr);

        bool all_reads_ok = true;
        for (hsize_t el_idx = 0; el_idx < dims_out[0]; el_idx++)
        {
            offset[0] = el_idx;
            offset_name[0] = el_idx;
            memset(tmp_name, 0, sizeof(tmp_name));
            H5Sselect_hyperslab(channels_dspace_id, H5S_SELECT_SET, offset_name, nullptr, count_name, nullptr);
            error = H5Dread(channels_dset_id, memtype, memoryspace_name_id, channels_dspace_id, H5P_DEFAULT, (void*)&tmp_name[0]);
            if (error < 0)
            {
                all_reads_ok = false;
                continue;
            }
            auto name_end = std::find(tmp_name, tmp_name + sizeof(tmp_name), '\0');
            std::string el_name(tmp_name, name_end);
            if (el_name.empty())
            {
                all_reads_ok = false;
                continue;
            }
            auto& scaler = scalers_map[el_name];
            scaler.resize(count[1], count[2]);

            H5Sselect_hyperslab(counts_dspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
            status = _read_h5d<T_real>(counts_dset_id, memoryspace_id, counts_dspace_id, H5P_DEFAULT, scaler.data());
            if (status < 0) all_reads_ok = false;
        }


        _close_h5_objects(close_map);

        //nan to 0.f
        for (auto& itr : scalers_map)
        {
            itr.second = itr.second.unaryExpr([](T_real v) { return std::isfinite(v) ? v : 0.0f; });
        }

        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_scan_info_analyzed_h5(std::string path, data_struct::Detector<T_real>* detector, data_struct::Scan_Info<T_real> &scan_info)
    {

        if (detector == nullptr)
        {
            return false;
        }

        hid_t file_id = -1;
        hid_t x_axis_id = -1;
        hid_t y_axis_id = -1;
        hid_t amp_id = -1;
        hsize_t xdims[2] = { 0,0 };
        hsize_t ydims[2] = { 0,0 };
        herr_t status;
        hid_t amp_space = -1;
        char tmp_char[256] = { 0 };
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            logE << "Failed to open " << path << "\n";
            return false;
        }

        if (false == _open_h5_object(x_axis_id, H5O_DATASET, close_map, "/MAPS/Scan/x_axis", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(y_axis_id, H5O_DATASET, close_map, "/MAPS/Scan/y_axis", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        hid_t x_space = H5Dget_space(x_axis_id);
        close_map.push({ x_space, H5O_DATASPACE });
        hid_t y_space = H5Dget_space(y_axis_id);
        close_map.push({ y_space, H5O_DATASPACE });
        if (H5Sget_simple_extent_ndims(x_space) != 2 || H5Sget_simple_extent_ndims(y_space) != 2)
        {
            _close_h5_objects(close_map);
            return false;
        }
        status = H5Sget_simple_extent_dims(x_space, &xdims[0], nullptr);
        if (status < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset X dims" << "\n";
            return false;
        }

        status = H5Sget_simple_extent_dims(y_space, &ydims[0], nullptr);
        if (status < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset Y dims" << "\n";
            return false;
        }

        if (xdims[0] == 0 || xdims[1] == 0 || ydims[0] == 0 || ydims[1] == 0 ||
            xdims[0] > static_cast<hsize_t>(std::numeric_limits<Eigen::Index>::max()) / xdims[1] ||
            ydims[0] > static_cast<hsize_t>(std::numeric_limits<Eigen::Index>::max()) / ydims[1])
        {
            _close_h5_objects(close_map);
            return false;
        }
        scan_info.meta_info.x_axis.resize(static_cast<Eigen::Index>(xdims[0]), static_cast<Eigen::Index>(xdims[1]));
        scan_info.meta_info.y_axis.resize(static_cast<Eigen::Index>(ydims[0]), static_cast<Eigen::Index>(ydims[1]));

        status = _read_h5d<T_real>(x_axis_id, x_space, x_space, H5P_DEFAULT, scan_info.meta_info.x_axis.data());
        if (status < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }

        status = _read_h5d<T_real>(y_axis_id, y_space, y_space, H5P_DEFAULT, scan_info.meta_info.y_axis.data());
        if (status < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }

        // US_AMPS_NUM
        if (false == _open_h5_object(amp_id, H5O_DATASET, close_map, "/MAPS/Scalers/us_amp_num", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        amp_space = H5Dget_space(amp_id);
        close_map.push({ amp_space, H5O_DATASPACE });
        hsize_t scalar_count[1] = { 1 };
        hid_t scalar_space = H5Screate_simple(1, scalar_count, nullptr);
        close_map.push({ scalar_space, H5O_DATASPACE });
        if (H5Sget_simple_extent_npoints(amp_space) != 1)
        {
            _close_h5_objects(close_map);
            return false;
        }
        status = _read_h5d<T_real>(amp_id, scalar_space, amp_space, H5P_DEFAULT, (void*)&(detector->fit_params_override_dict.us_amp_sens_num));
        if (status < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }

        // US_AMPS_UNIT
        if (false == _open_h5_object(amp_id, H5O_DATASET, close_map, "/MAPS/Scalers/us_amp_unit", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }


        amp_space = H5Dget_space(amp_id);
        close_map.push({ amp_space, H5O_DATASPACE });

        if (H5Sget_simple_extent_npoints(amp_space) != 1)
        {
            _close_h5_objects(close_map);
            return false;
        }
        hid_t string_memtype = H5Tcopy(H5T_C_S1);
        H5Tset_size(string_memtype, sizeof(tmp_char) - 1);
        close_map.push({ string_memtype, H5O_DATATYPE });
        memset(tmp_char, 0, sizeof(tmp_char));
        status = H5Dread(amp_id, string_memtype, scalar_space, amp_space, H5P_DEFAULT, tmp_char);
        if (status < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        // the hdf5 string is NUL padded to its full width; stop at the first NUL
        // or the unit compares unequal to "nA/V" and reads back as unknown
        detector->fit_params_override_dict.us_amp_sens_unit = std::string(tmp_char);
        detector->fit_params_override_dict.us_amp_sens_unit.erase(std::remove_if(detector->fit_params_override_dict.us_amp_sens_unit.begin(), detector->fit_params_override_dict.us_amp_sens_unit.end(), ::isspace), detector->fit_params_override_dict.us_amp_sens_unit.end());


        // DS_AMPS_NUM
        if (false == _open_h5_object(amp_id, H5O_DATASET, close_map, "/MAPS/Scalers/ds_amp_num", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        amp_space = H5Dget_space(amp_id);
        close_map.push({ amp_space, H5O_DATASPACE });

        if (H5Sget_simple_extent_npoints(amp_space) != 1)
        {
            _close_h5_objects(close_map);
            return false;
        }
        status = _read_h5d<T_real>(amp_id, scalar_space, amp_space, H5P_DEFAULT, (void*)&(detector->fit_params_override_dict.ds_amp_sens_num));
        if (status < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }

        // DS_AMPS_UNIT
        if (false == _open_h5_object(amp_id, H5O_DATASET, close_map, "/MAPS/Scalers/ds_amp_unit", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        amp_space = H5Dget_space(amp_id);
        close_map.push({ amp_space, H5O_DATASPACE });

        if (H5Sget_simple_extent_npoints(amp_space) != 1)
        {
            _close_h5_objects(close_map);
            return false;
        }
        memset(tmp_char, 0, sizeof(tmp_char));
        status = H5Dread(amp_id, string_memtype, scalar_space, amp_space, H5P_DEFAULT, tmp_char);
        if (status < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        // the hdf5 string is NUL padded to its full width; stop at the first NUL
        // or the unit compares unequal to "nA/V" and reads back as unknown
        detector->fit_params_override_dict.ds_amp_sens_unit = std::string(tmp_char);
        detector->fit_params_override_dict.ds_amp_sens_unit.erase(std::remove_if(detector->fit_params_override_dict.ds_amp_sens_unit.begin(), detector->fit_params_override_dict.ds_amp_sens_unit.end(), ::isspace), detector->fit_params_override_dict.ds_amp_sens_unit.end());



        _close_h5_objects(close_map);
        
        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_quantification_scalers_gsecars(std::string path, data_struct::Params_Override<T_real> *override_values)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (override_values == nullptr)
        {
            return false;
        }
        override_values->US_IC = 0;
        override_values->DS_IC = 0;

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();
        int status = 0;
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";

        T_real us_ic, ds_ic;
        hid_t file_id, ds_ic_id, us_ic_id;
        hsize_t offset3[3] = { 0,0,0 };
        hsize_t count3[3] = { 1,1,1 };
        hsize_t dims3[3] = { 1,1,1 };
        hsize_t offset[1] = { 1 };
        hsize_t count[1] = { 1 };
        hid_t readwrite_space = H5Screate_simple(1, &count[0], &count[0]);
        close_map.push({ readwrite_space, H5O_DATASPACE });
        GSE_CARS_SAVE_VER version = GSE_CARS_SAVE_VER::UNKNOWN;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;

        if (false == _open_h5_object(ds_ic_id, H5O_DATASET, close_map, "/xrmmap/scalars/I1_raw", file_id, false, false))
        {
            if (false == _open_h5_object(ds_ic_id, H5O_DATASET, close_map, "/xrfmap/roimap/det_name", file_id))
            {
                return false;
            }
            version = GSE_CARS_SAVE_VER::XRFMAP;
        }
        else
        {
            version = GSE_CARS_SAVE_VER::XRMMAP;
        }

        if (false == _open_h5_object(us_ic_id, H5O_DATASET, close_map, "/xrmmap/scalars/I0_raw", file_id, false, false))
        {
            if (false == _open_h5_object(us_ic_id, H5O_DATASET, close_map, "/xrfmap/roimap/det_raw", file_id))
            {
                return false;
            }
        }

        //read in scaler
        hid_t d_space = H5Dget_space(us_ic_id);
        close_map.push({ d_space, H5O_DATASPACE });
        if (H5Sget_simple_extent_ndims(d_space) != 3)
        {
            _close_h5_objects(close_map);
            return false;
        }
        status = H5Sget_simple_extent_dims(d_space, &dims3[0], nullptr);
        if (status < 0 || dims3[0] == 0 || dims3[1] == 0 || dims3[2] == 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset dims" << "\n";
            return false;
        }

        if (version == GSE_CARS_SAVE_VER::XRMMAP)
        {
            for (offset3[0] = 0; offset3[0] < dims3[0]; offset3[0]++)
            {
                for (offset3[1] = 0; offset3[1] < dims3[1]; offset3[1]++)
                {
                    H5Sselect_hyperslab(d_space, H5S_SELECT_SET, offset3, nullptr, count3, nullptr);

                    status = _read_h5d<T_real>(us_ic_id, readwrite_space, d_space, H5P_DEFAULT, (void*)&us_ic);
                    if (status > -1)
                    {
                        override_values->US_IC += (us_ic);
                    }

                    status = _read_h5d<T_real>(ds_ic_id, readwrite_space, d_space, H5P_DEFAULT, (void*)&ds_ic);
                    if (status > -1)
                    {
                        override_values->DS_IC += (ds_ic);
                    }
                }
            }
        }
        else if (version == GSE_CARS_SAVE_VER::XRFMAP)
        {
            int usIDX = -1;
            int dsIDX = -1;

            hid_t dtype = H5Tcopy(H5T_C_S1);
            H5Tset_size(dtype, 255);

            hid_t name_space = H5Dget_space(ds_ic_id);
            status = H5Sget_simple_extent_dims(name_space, &count[0], nullptr);
            const hsize_t name_amt = count[0];
            count[0] = 1;

            for (offset[0] = 0; offset[0] < name_amt; offset[0]++)
            {
                char tmp_char[256] = { 0 };
                //read the detector names and find I0 and I1 indicies
                H5Sselect_hyperslab(name_space, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                status = H5Dread(ds_ic_id, dtype, readwrite_space, name_space, H5P_DEFAULT, (void*)tmp_char);
                if (status > -1)
                {
                    std::string sname(tmp_char);
                    if (sname == "I0")
                    {
                        usIDX = offset[0];
                    }
                    if (sname == "I1")
                    {
                        dsIDX = offset[0];
                    }
                    if (usIDX > -1 && dsIDX > -1)
                    {
                        break;
                    }
                }
            }

            if (usIDX == -1 || dsIDX == -1)
            {
                logW << "Could not find up stream ion or down stream ion chamber indicies\n";
                _close_h5_objects(close_map);
                H5Tclose(dtype);
                H5Sclose(name_space);
                return false;
            }

            for (offset3[0] = 0; offset3[0] < dims3[0]; offset3[0]++)
            {
                for (offset3[1] = 0; offset3[1] < dims3[1]; offset3[1]++)
                {
                    offset3[2] = usIDX;
                    H5Sselect_hyperslab(d_space, H5S_SELECT_SET, offset3, nullptr, count3, nullptr);

                    status = _read_h5d<T_real>(us_ic_id, readwrite_space, d_space, H5P_DEFAULT, (void*)&us_ic);
                    if (status > -1)
                    {
                        override_values->US_IC += (us_ic);
                    }

                    offset3[2] = dsIDX;
                    H5Sselect_hyperslab(d_space, H5S_SELECT_SET, offset3, nullptr, count3, nullptr);
                    status = _read_h5d<T_real>(us_ic_id, readwrite_space, d_space, H5P_DEFAULT, (void*)&ds_ic);
                    if (status > -1)
                    {
                        override_values->DS_IC += (ds_ic);
                    }
                }
            }
        }

        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool load_quantification_scalers_BNL(std::string path, data_struct::Params_Override<T_real>* override_values)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        // Acquires onto _global_close_map but had no drain on any path.
        Global_Close_Scope close_scope(_global_close_map);

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";

        hid_t status;
        hid_t    file_id, src_maps_grp_id;

        hsize_t* det_dims_in = nullptr;
        std::vector<hsize_t> val_dims_in;
        hsize_t scaler_offset[3] = { 0,0,0 };
        hsize_t single_offset[1] = { 0 };
        hsize_t mem_offset[2] = { 0,0 };
        hsize_t mem_count[2] = { 1,1 };
        std::vector<double> buffer;

        if (override_values == nullptr)
        {
            return false;
        }

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
            return false;

        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, close_map, "xrfmap", file_id))
        {
            return false;
        }

        //Save scalers
        // name, val
        hid_t scaler_name_id, scaler_val_id, scaler_grp_id;
        if (false == _open_h5_object(scaler_grp_id, H5O_GROUP, close_map, "scalers", src_maps_grp_id))
        {
            return false;
        }
        if (false == _open_h5_object(scaler_name_id, H5O_DATASET, close_map, "name", scaler_grp_id))
        {
            return false;
        }
        if (false == _open_h5_object(scaler_val_id, H5O_DATASET, close_map, "val", scaler_grp_id))
        {
            return false;
        }

        //hid_t name_type = H5Dget_type(scaler_name_id);
        //close_map.push({ name_type, H5O_DATATYPE });
        hid_t scaler_type = H5Dget_type(scaler_val_id);
        close_map.push({ scaler_type, H5O_DATATYPE });
        hid_t scaler_val_space = H5Dget_space(scaler_val_id);
        close_map.push({ scaler_val_space, H5O_DATASPACE });
        const int val_rank = H5Sget_simple_extent_ndims(scaler_val_space);
        if (val_rank != 3)
        {
            _close_h5_objects(close_map);
            return false;
        }
        val_dims_in.resize(val_rank);
        if (H5Sget_simple_extent_dims(scaler_val_space, val_dims_in.data(), NULL) < 0 ||
            val_dims_in[0] == 0 || val_dims_in[1] == 0 || val_dims_in[2] == 0 ||
            val_dims_in[0] > std::numeric_limits<size_t>::max() / val_dims_in[1])
        {
            _close_h5_objects(close_map);
            return false;
        }

        mem_count[0] = val_dims_in[0];
        mem_count[1] = val_dims_in[1];
        //names

        buffer.resize(static_cast<size_t>(val_dims_in[0] * val_dims_in[1]));
        hid_t mem_space = H5Screate_simple(2, mem_count, mem_count);
        close_map.push({ mem_space, H5O_DATASPACE });
        size_t scaler_cnt = val_dims_in[2];
        val_dims_in[2] = 1;

        const double famt = static_cast<double>(val_dims_in[0]) * static_cast<double>(val_dims_in[1]);

        hid_t scaler_name_space = H5Dget_space(scaler_name_id);
        close_map.push({ scaler_name_space, H5O_DATASPACE });
        if (H5Sget_simple_extent_npoints(scaler_name_space) != static_cast<hssize_t>(scaler_cnt))
        {
            _close_h5_objects(close_map);
            return false;
        }
        std::vector<char*> tmp_char_arr(scaler_cnt, nullptr);
        hid_t dtype2 = H5Tcopy(H5T_C_S1);
        H5Tset_size(dtype2, H5T_VARIABLE);
        _global_close_map.push({ dtype2, H5O_DATATYPE });
        hid_t rstatus = H5Dread(scaler_name_id, dtype2, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp_char_arr.data());
        bool all_reads_ok = rstatus >= 0;

        for (hsize_t i = 0; i < scaler_cnt; i++)
        {
            single_offset[0] = i;
            scaler_offset[2] = i;

            H5Sselect_hyperslab(scaler_val_space, H5S_SELECT_SET, scaler_offset, NULL, val_dims_in.data(), NULL);
            if (rstatus > -1)
            {
                if (tmp_char_arr[i] == nullptr)
                {
                    all_reads_ok = false;
                    continue;
                }
                std::string read_name(tmp_char_arr[i]);
                read_name.erase(std::remove_if(read_name.begin(), read_name.end(), ::isspace), read_name.end());
                read_name.erase(std::find(read_name.begin(), read_name.end(), '\0'), read_name.end());
                std::string out_label = "";
                std::string beamline = "";
                bool tmpb;
                if (data_struct::Scaler_Lookup::inst()->search_pv(read_name, out_label, tmpb, beamline))
                {
                    if (out_label == STR_DS_IC)
                    {
                        status = H5Dread(scaler_val_id, H5T_NATIVE_DOUBLE, mem_space, scaler_val_space, H5P_DEFAULT, buffer.data());
                        override_values->DS_IC = 0.0;
                        if (status > -1)
                        {
                            for (hsize_t x = 0; x < val_dims_in[0] * val_dims_in[1]; x++)
                            {
                                override_values->DS_IC += (T_real)buffer[x];
                            }
                            override_values->DS_IC /= famt;
                        }
                        else all_reads_ok = false;
                        //break;
                    }
                    else if (out_label == STR_US_IC)
                    {
                        status = H5Dread(scaler_val_id, H5T_NATIVE_DOUBLE, mem_space, scaler_val_space, H5P_DEFAULT, buffer.data());
                        override_values->US_IC = 0.0;
                        if (status > -1)
                        {
                            for (hsize_t x = 0; x < val_dims_in[0] * val_dims_in[1]; x++)
                            {
                                override_values->US_IC += (T_real)buffer[x];
                            }
                            override_values->US_IC /= famt;
                        }
                        else all_reads_ok = false;
                        //break;
                    }
                    else if (out_label == STR_SR_CURRENT)
                    {
                        status = H5Dread(scaler_val_id, H5T_NATIVE_DOUBLE, mem_space, scaler_val_space, H5P_DEFAULT, buffer.data());
                        override_values->sr_current = 0.0;
                        if (status > -1)
                        {
                            for (hsize_t x = 0; x < val_dims_in[0] * val_dims_in[1]; x++)
                            {
                                override_values->sr_current += (T_real)buffer[x];
                            }
                            override_values->sr_current /= famt;
                        }
                        else all_reads_ok = false;
                    }
                }
            }
        }

        for (char* name : tmp_char_arr)
        {
            if (name != nullptr) H5free_memory(name);
        }

        _close_h5_objects(close_map);


        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return all_reads_ok;

    }

    //-----------------------------------------------------------------------------

    bool generate_avg(std::string avg_filename, std::vector<std::string> files_to_avg);

    bool generate_stream_dataset(std::string dataset_directory,
                                 std::string dataset_name,
                                 int detector_num,
                                 size_t height,
                                 size_t width);

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool get_scalers_and_metadata_emd(std::string path, data_struct::Scan_Info<T_real>& scan_info)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        hid_t    file_id, src_maps_grp_id, detectors_grp_id, hash_grp_id, data_id, spectrumstream_grp_id, hash2_grp_id, data2_id;
        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            return false;
        }

        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, close_map, "Data", file_id))
        {
            return false;
        }

        if (_open_h5_object(detectors_grp_id, H5O_GROUP, close_map, "Image", src_maps_grp_id, false, false))
        {
            herr_t err;
            ssize_t len;
            hsize_t nobj;
            int otype;
            char group_name[1024];
            char memb_name[1024];


            err = H5Gget_num_objs(detectors_grp_id, &nobj);
            if (nobj > 0)
            {
                len = H5Gget_objname_by_idx(detectors_grp_id, (hsize_t)0, memb_name, (size_t)1024);
                //printf("   %d ", len); fflush(stdout);
                //printf("  Member: %s ", memb_name); fflush(stdout);
                otype = H5Gget_objtype_by_idx(detectors_grp_id, (size_t)0);
                if (otype == H5G_GROUP)
                {
                    if (_open_h5_object(hash_grp_id, H5O_GROUP, close_map, memb_name, detectors_grp_id, false, false))
                    {
                        if (_open_h5_object(data_id, H5O_DATASET, close_map, "Data", hash_grp_id, false, false))
                        {
                            hid_t dspace_id = H5Dget_space(data_id);
                            close_map.push({ dspace_id, H5O_DATASPACE });
                        }
                    }
                }
            }
        }

        if (_open_h5_object(spectrumstream_grp_id, H5O_GROUP, close_map, "SpectrumStream", src_maps_grp_id, false, false))
        {
            herr_t err;
            ssize_t len;
            hsize_t nobj;
            int otype;
            hsize_t names_cnt[1] = { 1 };
            char memb_name[1024];

            char acqui_data[10240];


            err = H5Gget_num_objs(spectrumstream_grp_id, &nobj);
            if (nobj > 0)
            {
                len = H5Gget_objname_by_idx(spectrumstream_grp_id, (hsize_t)0, memb_name, (size_t)1024);
                //printf("   %d ", len); fflush(stdout);
                //printf("  Member: %s ", memb_name); fflush(stdout);
                otype = H5Gget_objtype_by_idx(spectrumstream_grp_id, (size_t)0);
                if (otype == H5G_GROUP)
                {
                    if (_open_h5_object(hash2_grp_id, H5O_GROUP, close_map, memb_name, spectrumstream_grp_id, false, false))
                    {
                        if (_open_h5_object(data2_id, H5O_DATASET, close_map, "AcquisitionSettings", hash2_grp_id, false, false))
                        {
                            hid_t dspace_id = H5Dget_space(data2_id);
                            close_map.push({ dspace_id, H5O_DATASPACE });

                            hid_t mem_name_space = H5Screate_simple(1, &names_cnt[0], &names_cnt[0]);
                            close_map.push({ mem_name_space, H5O_DATASPACE });

                            hid_t acquisition_type = H5Tcopy(H5T_C_S1);
                            H5Tset_size(acquisition_type, sizeof(acqui_data) - 1);
                            close_map.push({ acquisition_type, H5O_DATATYPE });
                            memset(acqui_data, 0, sizeof(acqui_data));
                            err = H5Sget_simple_extent_npoints(dspace_id) == 1
                                ? H5Dread(data2_id, acquisition_type, mem_name_space, dspace_id, H5P_DEFAULT, acqui_data)
                                : -1;
                            if (err > -1)
                            {

                            }
                        }
                    }
                }
            }
        }

        scan_info.meta_info.detectors.push_back(0);

        _close_h5_objects(close_map);
        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool get_scalers_and_metadata_confocal(std::string path, data_struct::Scan_Info<T_real>& scan_info)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";
        hid_t    file_id, src_maps_grp_id, detectors_grp_id, x_id, y_id;
        hid_t scaler_name_id, scaler_val_id, scaler_grp_id, attr_detector_names_id;
        hsize_t names_off[1] = { 0 };
        hsize_t names_cnt[1] = { 1 };
        hsize_t scalers_offset[3] = { 0,0,0 };
        hsize_t scalers_count[3] = { 1,1,1 };
        hsize_t value_offset[3] = { 0,0,0 };
        hsize_t value_count[3] = { 1,1,1 };
        hsize_t mem_count[2] = { 1,1 };
        hsize_t x_offset[3] = { 0,0,0 };
        hsize_t x_count[3] = { 1,1,1 };
        hsize_t y_offset[2] = { 0,0 };
        hsize_t y_count[2] = { 1,1 };
        char* detector_names[256];

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            return false;
        }

        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, close_map, "2D Scan", file_id))
        {
            return false;
        }


        //  post 2020 version
        if (_open_h5_object(detectors_grp_id, H5O_GROUP, close_map, "Detectors", src_maps_grp_id, false, false))
        {
            bool first_save = true;
            hsize_t nobj = 0;
            H5Gget_num_objs(detectors_grp_id, &nobj);
            hid_t mem_name_space = H5Screate_simple(1, &names_cnt[0], &names_cnt[0]);
            close_map.push({ mem_name_space, H5O_DATASPACE });
            bool all_reads_ok = true;


            for (hsize_t i = 0; i < nobj; i++)
            {
                char str_dset_name[2048] = { 0 };
                hid_t dsid;
                const ssize_t len = H5Gget_objname_by_idx(detectors_grp_id, i, str_dset_name, sizeof(str_dset_name));
                if (len < 0)
                {
                    all_reads_ok = false;
                    continue;
                }
                if (_open_h5_object(dsid, H5O_DATASET, close_map, str_dset_name, detectors_grp_id))
                {
                    hid_t scaler_space = H5Dget_space(dsid);
                    close_map.push({ scaler_space, H5O_DATASPACE });
                    if (H5Sget_simple_extent_ndims(scaler_space) != 2)
                    {
                        all_reads_ok = false;
                        continue;
                    }
                    hsize_t current_dims[2] = { 0,0 };
                    if (H5Sget_simple_extent_dims(scaler_space, current_dims, nullptr) < 0 ||
                        current_dims[0] == 0 || current_dims[1] == 0)
                    {
                        all_reads_ok = false;
                        continue;
                    }

                    if (first_save)
                    {
                        scalers_count[0] = current_dims[0];
                        scalers_count[1] = current_dims[1];
                        scan_info.meta_info.requested_cols = scalers_count[0];
                        scan_info.meta_info.requested_rows = scalers_count[1];
                        first_save = false;
                    }
                    else if (current_dims[0] != scalers_count[0] || current_dims[1] != scalers_count[1])
                    {
                        all_reads_ok = false;
                        continue;
                    }
                    
                    std::string ename(str_dset_name, std::min<size_t>(static_cast<size_t>(len), sizeof(str_dset_name) - 1));
                    scan_info.initialize_scaler_map_with_dims(ename, scalers_count[0], scalers_count[1], false, "");
                    if (_read_h5d<T_real>(dsid, scaler_space, scaler_space, H5P_DEFAULT, scan_info.scaler_maps.at(ename)->values.data()) < 0)
                    {
                        all_reads_ok = false;
                    }
                }
            }
            if (!all_reads_ok)
            {
                _close_h5_objects(close_map);
                return false;
            }
        }
        // pre 2020 version
        if (_open_h5_object(detectors_grp_id, H5O_DATASET, close_map, "Detectors", src_maps_grp_id, false, false))
        {
            hid_t scaler_space = H5Dget_space(detectors_grp_id);
            close_map.push({ scaler_space, H5O_DATASPACE });
            if (H5Sget_simple_extent_ndims(scaler_space) != 3 ||
                H5Sget_simple_extent_dims(scaler_space, scalers_count, NULL) < 0 ||
                scalers_count[0] == 0 || scalers_count[1] == 0 || scalers_count[2] == 0 || scalers_count[2] > 256)
            {
                _close_h5_objects(close_map);
                return false;
            }
            hsize_t scaler_amt = scalers_count[2];
            scalers_count[2] = 1;
            mem_count[0] = scalers_count[0];
            mem_count[1] = scalers_count[1];
            scan_info.meta_info.requested_cols = scalers_count[0];
            scan_info.meta_info.requested_rows = scalers_count[1];
            hid_t mem_space = H5Screate_simple(2, mem_count, mem_count);
            close_map.push({ mem_space, H5O_DATASPACE });

            //save the scalers names
            attr_detector_names_id = H5Aopen(detectors_grp_id, "Detector Names", H5P_DEFAULT);
            close_map.push({ attr_detector_names_id, H5O_ATTRIBUTE });

            hid_t ftype = H5Aget_type(attr_detector_names_id);
            hid_t type = H5Tget_native_type(ftype, H5T_DIR_ASCEND);
            hid_t attr_space = H5Aget_space(attr_detector_names_id);
            if (ftype < 0 || type < 0 || attr_space < 0 ||
                H5Sget_simple_extent_npoints(attr_space) != static_cast<hssize_t>(scaler_amt))
            {
                if (attr_space >= 0) H5Sclose(attr_space);
                if (type >= 0) H5Tclose(type);
                if (ftype >= 0) H5Tclose(ftype);
                _close_h5_objects(close_map);
                return false;
            }
            hid_t error = H5Aread(attr_detector_names_id, type, detector_names);

            if (error == 0)
            {
                for (hsize_t s = 0; s < scaler_amt; s++)
                {
                    if (detector_names[s] == nullptr) continue;
                    std::string ename(detector_names[s]);
                    scan_info.initialize_scaler_map_with_dims(ename, scalers_count[0], scalers_count[1], false, "");
                    scalers_offset[2] = s;
                    H5Sselect_hyperslab(scaler_space, H5S_SELECT_SET, scalers_offset, nullptr, scalers_count, nullptr);
                    if (_read_h5d<T_real>(detectors_grp_id, mem_space, scaler_space, H5P_DEFAULT, scan_info.scaler_maps.at(ename)->values.data()) < 0)
                    {
                        H5Sclose(attr_space);
                        H5Tclose(type);
                        H5Tclose(ftype);
                        _close_h5_objects(close_map);
                        return false;
                    }
                }
            }
            for (hsize_t s = 0; s < scaler_amt; ++s)
            {
                if (detector_names[s] != nullptr) H5free_memory(detector_names[s]);
            }
            H5Sclose(attr_space);
            H5Tclose(type);
            H5Tclose(ftype);
        }

        if (_open_h5_object(x_id, H5O_DATASET, close_map, "MCA 1", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(0);
        }
        if (_open_h5_object(x_id, H5O_DATASET, close_map, "MCA 2", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(1);
        }
        if (_open_h5_object(x_id, H5O_DATASET, close_map, "MCA 3", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(2);
        }
        if (_open_h5_object(x_id, H5O_DATASET, close_map, "MCA 4", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(3);
        }

        /*
        if (_open_h5_object(x_id, H5O_DATASET, close_map, "X Positions", src_maps_grp_id, false, false))
        {

        }
        if (_open_h5_object(y_id, H5O_DATASET, close_map, "Y Positions", src_maps_grp_id, false, false))
        {

        }
        */
        _close_h5_objects(close_map);

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool get_scalers_and_metadata_gsecars(std::string path, data_struct::Scan_Info<T_real>& scan_info)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";
        hid_t    file_id, src_maps_grp_id, scalers_grp_id, pos_grp_id;
        hid_t config_grp_id, environ_grp_id, scaler_grp_id, name_id, value_id;

        hsize_t single_offset[1] = { 0 };
        hsize_t single_count[1] = { 1 };
        std::vector<hsize_t> val_dims_in;

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            return false;
        }

        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, close_map, "xrmmap", file_id, false, false))
        {
            if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, close_map, "xrfmap", file_id))
            {
                return false;
            }
        }

        hid_t mem_single_space = H5Screate_simple(1, &single_count[0], &single_count[0]);
        close_map.push({ mem_single_space, H5O_DATASPACE });

        if (_open_h5_object(config_grp_id, H5O_GROUP, close_map, "config", src_maps_grp_id, false, false))
        {
            if (_open_h5_object(environ_grp_id, H5O_GROUP, close_map, "environ", config_grp_id, false, false))
            {
                if (_open_h5_object(name_id, H5O_DATASET, close_map, "name", environ_grp_id, false, false))
                {
                    if (_open_h5_object(value_id, H5O_DATASET, close_map, "value", environ_grp_id, false, false))
                    {
                        hid_t name_type = H5Dget_type(name_id);
                        close_map.push({ name_type, H5O_DATATYPE });
                        hid_t value_type = H5Dget_type(value_id);
                        close_map.push({ value_type, H5O_DATATYPE });
                        hid_t value_space = H5Dget_space(value_id);
                        close_map.push({ value_space, H5O_DATASPACE });
                        const int val_rank = H5Sget_simple_extent_ndims(value_space);
                        if (val_rank > 0)
                        {
                            val_dims_in.resize(static_cast<size_t>(val_rank));
                            if (H5Sget_simple_extent_dims(value_space, val_dims_in.data(), NULL) < 0)
                            {
                                val_dims_in.clear();
                            }
                        }
                        //for (hsize_t i = 0; i < amt; i++)
                        //{
                            //Extra_PV epv;
                            //scan_info.extra_pvs.push_back(epv);
                        //}
                    }
                }
            }
        }

        //if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "positions", src_maps_grp_id, false, false))
        //{

        //}

        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "mca1", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(0);
        }
        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "mca2", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(1);
        }
        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "mca3", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(2);
        }
        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "mca4", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(3);
        }

        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "det1", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(0);
        }
        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "det2", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(1);
        }
        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "det3", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(2);
        }
        if (_open_h5_object(pos_grp_id, H5O_GROUP, close_map, "det4", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(3);
        }

        if (_open_h5_object(scalers_grp_id, H5O_GROUP, close_map, "scalers", src_maps_grp_id, false, false))
        {
            /*
            hsize_t amt = val_dims_in[0];
            for (hsize_t i = 0; i < amt; i++)
            {
                data_struct::Scaler_Map sm;
                scan_info.scaler_maps.push_back(sm);
            }
            */
        }

        _close_h5_objects(close_map);



        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool get_scalers_and_metadata_bnl(std::string path, data_struct::Scan_Info<T_real>& scan_info)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        // Acquires onto _global_close_map but had no drain on any path.
        Global_Close_Scope close_scope(_global_close_map);
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        logI << path << "\n";
        hid_t    file_id = -1, src_maps_grp_id = -1;
        hid_t scaler_name_id = -1, scaler_val_id = -1, scaler_grp_id = -1;
        hid_t pos_name_id = -1, pos_val_id = -1, pos_grp_id = -1;
        hid_t tmp_id = -1, status = -1;
        std::vector<hsize_t> val_dims_in;
        hsize_t mem_offset[2] = { 0,0 };
        hsize_t mem_count[2] = { 1,1 };
        hsize_t single_offset[1] = { 0 };
        hsize_t single_count[1] = { 1 };
        hsize_t scaler_offset[3] = { 0,0,0 };

        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, close_map, "xrfmap", file_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(scaler_grp_id, H5O_GROUP, close_map, "scalers", src_maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(scaler_name_id, H5O_DATASET, close_map, "name", scaler_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(scaler_val_id, H5O_DATASET, close_map, "val", scaler_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        if (false == _open_h5_object(pos_grp_id, H5O_GROUP, close_map, "positions", src_maps_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(pos_name_id, H5O_DATASET, close_map, "name", pos_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(pos_val_id, H5O_DATASET, close_map, "val", pos_grp_id))
        {
            _close_h5_objects(close_map);
            return false;
        }

        hid_t name_type = H5Dget_type(scaler_name_id);
        close_map.push({ name_type, H5O_DATATYPE });
        hid_t scaler_type = H5Dget_type(scaler_val_id);
        close_map.push({ scaler_type, H5O_DATATYPE });
        hid_t scaler_val_space = H5Dget_space(scaler_val_id);
        close_map.push({ scaler_val_space, H5O_DATASPACE });
        const int val_rank = H5Sget_simple_extent_ndims(scaler_val_space);
        if (val_rank != 3)
        {
            _close_h5_objects(close_map);
            return false;
        }
        val_dims_in.resize(3);
        if (H5Sget_simple_extent_dims(scaler_val_space, val_dims_in.data(), NULL) < 0 ||
            val_dims_in[0] == 0 || val_dims_in[1] == 0 || val_dims_in[2] == 0 ||
            val_dims_in[0] > std::numeric_limits<size_t>::max() / val_dims_in[1])
        {
            _close_h5_objects(close_map);
            return false;
        }

        mem_count[0] = val_dims_in[0];
        mem_count[1] = val_dims_in[1];

        scan_info.meta_info.requested_cols = val_dims_in[0];
        scan_info.meta_info.requested_rows = val_dims_in[1];
        //names
        hid_t mem_single_space = H5Screate_simple(1, &single_count[0], &single_count[0]);
        close_map.push({ mem_single_space, H5O_DATASPACE });
        single_count[0] = val_dims_in[2];
        hid_t name_space = H5Screate_simple(1, &single_count[0], &single_count[0]);
        close_map.push({ name_space, H5O_DATASPACE });

        hid_t mem_space = H5Screate_simple(2, mem_count, mem_count);
        close_map.push({ mem_space, H5O_DATASPACE });
        size_t scaler_cnt = val_dims_in[2];
        val_dims_in[2] = 1;

        hid_t scaler_name_space = H5Dget_space(scaler_name_id);
        close_map.push({ scaler_name_space, H5O_DATASPACE });
        if (H5Sget_simple_extent_npoints(scaler_name_space) != static_cast<hssize_t>(scaler_cnt))
        {
            _close_h5_objects(close_map);
            return false;
        }
        std::vector<char*> tmp_char_arr(scaler_cnt, nullptr);
        hid_t dtype2 = H5Tcopy(H5T_C_S1);
        H5Tset_size(dtype2, H5T_VARIABLE);
        _global_close_map.push({ dtype2, H5O_DATATYPE });

        H5Sselect_hyperslab(name_space, H5S_SELECT_SET, single_offset, nullptr, single_count, nullptr);
        status = H5Dread(scaler_name_id, dtype2, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp_char_arr.data());
        bool all_reads_ok = status >= 0;

        for (hsize_t i = 0; i < scaler_cnt; i++)
        {
            single_offset[0] = i;
            scaler_offset[2] = i;

            std::string ename;
            H5Sselect_hyperslab(scaler_val_space, H5S_SELECT_SET, scaler_offset, NULL, val_dims_in.data(), NULL);
            if (status > -1)
            {
                if (tmp_char_arr[i] == nullptr)
                {
                    all_reads_ok = false;
                    continue;
                }
                ename = std::string(tmp_char_arr[i]);
                ename.erase(std::remove_if(ename.begin(), ename.end(), ::isspace), ename.end());
                ename.erase(std::find(ename.begin(), ename.end(), '\0'), ename.end());
            }
            if (ename.length() > 0)
            {
                scan_info.initialize_scaler_map_with_dims(ename, val_dims_in[1], val_dims_in[0], false, "cts");
                if (_read_h5d<T_real>(scaler_val_id, mem_space, scaler_val_space, H5P_DEFAULT, scan_info.scaler_maps.at(ename)->values.data()) < 0)
                {
                    all_reads_ok = false;
                }
            }
        }
        for (char* name : tmp_char_arr)
        {
            if (name != nullptr) H5free_memory(name);
        }


        if (_open_h5_object(tmp_id, H5O_GROUP, close_map, "det1", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(0);
        }
        if (_open_h5_object(tmp_id, H5O_GROUP, close_map, "det2", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(1);
        }
        if (_open_h5_object(tmp_id, H5O_GROUP, close_map, "det3", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(2);
        }
        if (_open_h5_object(tmp_id, H5O_GROUP, close_map, "det4", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(3);
        }
        if (_open_h5_object(tmp_id, H5O_GROUP, close_map, "detsum", src_maps_grp_id, false, false))
        {
            scan_info.meta_info.detectors.push_back(-1);
        }

        if (_open_h5_object(tmp_id, H5O_GROUP, close_map, "scan_metadata", src_maps_grp_id))
        {

            // load attributes from this folder
            int na = H5Aget_num_attrs(tmp_id);

            for (int i = 0; i < na; i++)
            {
                hid_t aid = H5Aopen_idx(tmp_id, (unsigned int)i);
                if (aid < 0)
                {
                    all_reads_ok = false;
                    continue;
                }

                const ssize_t name_len = H5Aget_name(aid, 0, nullptr);
                if (name_len < 0)
                {
                    H5Aclose(aid);
                    all_reads_ok = false;
                    continue;
                }
                std::vector<char> attr_name(static_cast<size_t>(name_len) + 1, '\0');
                if (H5Aget_name(aid, attr_name.size(), attr_name.data()) < 0)
                {
                    H5Aclose(aid);
                    all_reads_ok = false;
                    continue;
                }
                data_struct::Extra_PV e_pv;
                e_pv.name.assign(attr_name.data(), static_cast<size_t>(name_len));

                hid_t atype = H5Aget_type(aid);
                hid_t ntype = H5Tget_native_type(atype, H5T_DIR_ASCEND);
                hid_t aspace = H5Aget_space(aid);
                const hssize_t attr_count = aspace >= 0 ? H5Sget_simple_extent_npoints(aspace) : -1;
                H5T_class_t type_class = H5Tget_class(atype);
                //if (type_class == H5T_STRING)
                if (H5Tis_variable_str(atype) > 0)
                {
                    std::vector<char*> adata(attr_count > 0 ? static_cast<size_t>(attr_count) : 0, nullptr);
                    if (!adata.empty() && H5Aread(aid, ntype, adata.data()) > -1 && adata[0] != nullptr)
                    {
                        e_pv.value = std::string(adata[0]);
                    }
                    else all_reads_ok = false;
                    for (char* value : adata)
                    {
                        if (value != nullptr) H5free_memory(value);
                    }
                }
                else if (type_class == H5T_ARRAY)
                {
                    //
                }
                else if (type_class == H5T_FLOAT)
                {
                    std::vector<double> ddata(attr_count > 0 ? static_cast<size_t>(attr_count) : 0);
                    if (!ddata.empty() && H5Aread(aid, H5T_NATIVE_DOUBLE, ddata.data()) > -1)
                    {
                        e_pv.value = std::to_string(ddata[0]);
                    }
                    else all_reads_ok = false;
                }
                else if (type_class == H5T_INTEGER)
                {
                    std::vector<long> ldata(attr_count > 0 ? static_cast<size_t>(attr_count) : 0);
                    if (!ldata.empty() && H5Aread(aid, H5T_NATIVE_LONG, ldata.data()) > -1)
                    {
                        e_pv.value = std::to_string(ldata[0]);
                    }
                    else all_reads_ok = false;
                }


                scan_info.extra_pvs.push_back(e_pv);

                H5Tclose(atype);
                H5Tclose(ntype);
                H5Sclose(aspace);
                H5Aclose(aid);
            }
        }

        _close_h5_objects(close_map);


        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return all_reads_ok;
    }

    //-----------------------------------------------------------------------------
    /*
    template<typename T_real>
    bool save_stream_row(size_t d_hash, size_t detector_num, size_t row, std::vector< data_struct::Spectra<T_real>* >  *spectra_row)
    {
        return false;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_itegrade_spectra(data_struct::Spectra<T_real> * spectra)
    {
        return false;
    }
    
    //-----------------------------------------------------------------------------

    bool close_dataset(size_t d_hash);
    */
    bool start_save_seq(const std::string filename, bool force_new_file=false, bool open_file_only=false);

    bool start_save_seq(bool force_new_file=false){ return start_save_seq(_cur_filename, force_new_file, false);}

    void set_filename(std::string fname) {_cur_filename = fname;}

    const std::string& get_filename() { return _cur_filename; }

    /// Process wide "--force-new-file" policy. When set, every save sequence that would
    /// have reopened an existing analyzed .h5 to modify it in place instead deletes it
    /// and writes a fresh one. Opening a file purely to add to output this same run has
    /// already written (start_save_seq with open_file_only) is deliberately exempt - see
    /// start_save_seq().
    void set_always_force_new_file(bool val) { _always_force_new_file = val; }

    bool get_always_force_new_file() const { return _always_force_new_file; }

    bool copy_to_raw_grp(const std::string filename, const std::string src_path);

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_spectra_volume(const std::string path, data_struct::Spectra_Volume<T_real>* spectra_volume, const std::string &scan_type, size_t row_idx_start=0, int row_idx_end=-1, size_t col_idx_start=0, int col_idx_end=-1)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }
        if (spectra_volume == nullptr || spectra_volume->rows() == 0 || spectra_volume->cols() == 0 ||
            spectra_volume->samples_size() == 0)
        {
            logE << "Cannot save a null or empty spectra volume\n";
            return false;
        }

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        hid_t    dset_id, spec_grp_id, int_spec_grp_id, dataspace_id, memoryspace_id, memoryspace_time_id, maps_grp_id;
        hid_t dataspace_rt_id, dataspace_lt_id, dataspace_incr_id, dataspace_ocr_id;
        hid_t   dset_rt_id, dset_lt_id, incnt_dset_id, outcnt_dset_id;
        herr_t status = 0;

        hsize_t chunk_dims[3] = { 1,1,1 };
        hsize_t chunk_dims_times[2] = { 1,1 };
        hsize_t dims_out[3] = { 1,1,1 };
        hsize_t offset[3] = { 0,0,0 };
        hsize_t count[3] = { 1,1,1 };
        hsize_t dims_time_out[2] = { 0,0 };
        hsize_t offset_time[2] = { 0,0 };
        hsize_t count_time[2] = { 0,0 };
        row_idx_start = std::min(row_idx_start, spectra_volume->rows());
        col_idx_start = std::min(col_idx_start, spectra_volume->cols());
        if (row_idx_end < 0 || static_cast<size_t>(row_idx_end) < row_idx_start || static_cast<size_t>(row_idx_end) > spectra_volume->rows())
            row_idx_end = static_cast<int>(spectra_volume->rows());
        if (col_idx_end < 0 || static_cast<size_t>(col_idx_end) < col_idx_start || static_cast<size_t>(col_idx_end) > spectra_volume->cols())
            col_idx_end = static_cast<int>(spectra_volume->cols());

        //get one element
        //data_struct::Fit_Element_Map* element;

        //H5T_FLOAT
        dims_out[0] = spectra_volume->samples_size();
        dims_out[1] = spectra_volume->rows();
        dims_out[2] = spectra_volume->cols();
        offset[0] = 0;
        offset[1] = 0;
        offset[2] = 0;
        count[0] = dims_out[0];
        count[1] = 1;
        count[2] = 1;
        chunk_dims[0] = dims_out[0];
        chunk_dims[1] = 1;
        chunk_dims[2] = 1;


        dims_time_out[0] = spectra_volume->rows();
        dims_time_out[1] = spectra_volume->cols();
        chunk_dims_times[0] = spectra_volume->rows();
        chunk_dims_times[1] = 1;

        offset_time[0] = 0;
        offset_time[1] = 0;
        count_time[0] = 1;
        count_time[1] = 1;

        if (!_create_memory_space(3, count, memoryspace_id) || !_create_memory_space(2, count_time, memoryspace_time_id))
        {
            return false;
        }

        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);

        // open /MAPS
        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }

        // open /MAPS/Spectra
        if (false == _open_or_create_group(STR_SPECTRA, maps_grp_id, spec_grp_id))
        {
            return false;
        }

        // try to open mca dataset and expand before creating 
        if (false == _open_h5_dataset<T_real>(path, spec_grp_id, 3, dims_out, chunk_dims, dset_id, dataspace_id))
        {
            logE << "Error creating " << path << "\n";
            return false;
        }

        if (false == _open_h5_dataset<T_real>(STR_ELAPSED_REAL_TIME, spec_grp_id, 2, dims_time_out, chunk_dims_times, dset_rt_id, dataspace_rt_id))
        {
            logE << "Error creating " << path << "\n";
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_ELAPSED_LIVE_TIME, spec_grp_id, 2, dims_time_out, chunk_dims_times, dset_lt_id, dataspace_lt_id))
        {
            logE << "Error creating " << path << "\n";
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_INPUT_COUNTS, spec_grp_id, 2, dims_time_out, chunk_dims_times, incnt_dset_id, dataspace_incr_id))
        {
            logE << "Error creating " << path << "\n";
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_OUTPUT_COUNTS, spec_grp_id, 2, dims_time_out, chunk_dims_times, outcnt_dset_id, dataspace_ocr_id))
        {
            logE << "Error creating " << path << "\n";
            return false;
        }

        H5Sselect_hyperslab(memoryspace_time_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

        bool all_writes_ok = true;
        T_real real_time;
        T_real life_time;
        T_real in_cnt;
        T_real out_cnt;
        for (size_t row = row_idx_start; row < (size_t)row_idx_end; row++)
        {
            offset[1] = row;
            offset_time[0] = row;
            for (size_t col = col_idx_start; col < (size_t)col_idx_end; col++)
            {
                const data_struct::Spectra<T_real>* spectra = &((*spectra_volume)[row][col]);
                offset[2] = col;
                offset_time[1] = col;
                H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);

                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(*spectra)[0]);
                if (status < 0)
                {
                    logE << " H5Dwrite failed to write spectra\n";
                    all_writes_ok = false;
                }

                H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_incr_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
                H5Sselect_hyperslab(dataspace_ocr_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

                real_time = spectra->elapsed_realtime();
                life_time = spectra->elapsed_livetime();
                in_cnt = spectra->input_counts();
                out_cnt = spectra->output_counts();
                status = _write_h5d<T_real>(dset_rt_id, memoryspace_time_id, dataspace_rt_id, H5P_DEFAULT, (void*)&real_time);
                if (status < 0)
                {
                    logE << " H5Dwrite failed to write " << STR_ELAPSED_REAL_TIME << "\n";
                    all_writes_ok = false;
                }
                status = _write_h5d<T_real>(dset_lt_id, memoryspace_time_id, dataspace_lt_id, H5P_DEFAULT, (void*)&life_time);
                if (status < 0)
                {
                    logE << " H5Dwrite failed to write " << STR_ELAPSED_LIVE_TIME << "\n";
                    all_writes_ok = false;
                }
                status = _write_h5d<T_real>(incnt_dset_id, memoryspace_time_id, dataspace_incr_id, H5P_DEFAULT, (void*)&in_cnt);
                if (status < 0)
                {
                    logE << " H5Dwrite failed to write " << STR_INPUT_COUNTS << "\n";
                    all_writes_ok = false;
                }
                status = _write_h5d<T_real>(outcnt_dset_id, memoryspace_time_id, dataspace_ocr_id, H5P_DEFAULT, (void*)&out_cnt);
                if (status < 0)
                {
                    logE << " H5Dwrite failed to write " << STR_OUTPUT_COUNTS << "\n";
                    all_writes_ok = false;
                }
            }
        }

        if (false == _open_or_create_group(STR_INT_SPEC, spec_grp_id, int_spec_grp_id))
        {
            return false;
        }

        //save integrated spectra
        data_struct::Spectra<T_real> spectra = spectra_volume->integrate();
        if (spectra.size() == 0)
        {
            return false;
        }
        count[0] = spectra.size();
        if (!_create_memory_space(1, count, memoryspace_id)) return false;
        if (false == _open_h5_dataset<T_real>(STR_SPECTRA, int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        offset[0] = 0;
        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&spectra[0]);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write " << STR_INT_SPEC << "/" << STR_SPECTRA << "\n";
            all_writes_ok = false;
        }

        if(scan_type == STR_SCAN_TYPE_POLAR_XANES)
        {
             //save POLAR left and right polarization integrated spectra
            data_struct::Spectra<T_real> lhcp_spectra;
            data_struct::Spectra<T_real> rhcp_spectra;
            if(spectra_volume->integrate_polar(lhcp_spectra, rhcp_spectra))
            {
                if (lhcp_spectra.size() == 0 || lhcp_spectra.size() != rhcp_spectra.size())
                {
                    return false;
                }
                hid_t lhcp_dset_id, rhcp_dset_id;
                hid_t lhcp_space_id, rhcp_space_id;
                count[0] = lhcp_spectra.size();
                _create_memory_space(1, count, memoryspace_id);
                bool lhcp_bool = _open_h5_dataset<T_real>(STR_LHCP_SPECTRA, int_spec_grp_id, 1, count, count, lhcp_dset_id, lhcp_space_id);
                bool rhcp_bool = _open_h5_dataset<T_real>(STR_RHCP_SPECTRA, int_spec_grp_id, 1, count, count, rhcp_dset_id, rhcp_space_id);
                if (lhcp_bool && rhcp_bool)
                {
                    offset[0] = 0;
                    H5Sselect_hyperslab(lhcp_space_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                    H5Sselect_hyperslab(rhcp_space_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                    status = _write_h5d<T_real>(lhcp_dset_id, memoryspace_id, lhcp_space_id, H5P_DEFAULT, (void*)&lhcp_spectra[0]);
                    if (status < 0)
                    {
                        logE << " H5Dwrite failed to write left polarity int spectra" << STR_INT_SPEC << "/" << STR_LHCP_SPECTRA << "\n";
                        all_writes_ok = false;
                    }
                    status = _write_h5d<T_real>(rhcp_dset_id, memoryspace_id, rhcp_space_id, H5P_DEFAULT, (void*)&rhcp_spectra[0]);
                    if (status < 0)
                    {
                        logE << " H5Dwrite failed to write right polarity int spectra " << STR_INT_SPEC << "/" << STR_RHCP_SPECTRA << "\n";
                        all_writes_ok = false;
                    }
                }
            }
        }


        //save real_time
        count[0] = 1;
        T_real save_val = spectra.elapsed_realtime();
        _create_memory_space(1, count, memoryspace_id);
        if (false == _open_h5_dataset<T_real>(STR_ELAPSED_REAL_TIME, int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write " << STR_INT_SPEC << "/" << STR_ELAPSED_REAL_TIME << "\n";
            all_writes_ok = false;
        }

        //save life_time
        save_val = spectra.elapsed_livetime();
        if (false == _open_h5_dataset<T_real>(STR_ELAPSED_LIVE_TIME, int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write " << STR_INT_SPEC << "/" << STR_ELAPSED_LIVE_TIME << "\n";
            all_writes_ok = false;
        }

        //save input_counts
        save_val = spectra.input_counts();
        if (false == _open_h5_dataset<T_real>(STR_INPUT_COUNTS, int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write " << STR_INT_SPEC << "/" << STR_INPUT_COUNTS << "\n";
            all_writes_ok = false;
        }

        //save output_counts
        save_val = spectra.output_counts();
        if (false == _open_h5_dataset<T_real>(STR_OUTPUT_COUNTS, int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write " << STR_INT_SPEC << "/" << STR_OUTPUT_COUNTS << "\n";
            all_writes_ok = false;
        }

        //save file version
        save_val = HDF5_SAVE_VERSION;
        if (false == _open_h5_dataset<T_real>(STR_VERSION, maps_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write " << STR_MAPS << "/" << STR_VERSION << "\n";
            all_writes_ok = false;
        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return all_writes_ok;

    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_energy_calib(int spectra_size, T_real energy_offset, T_real energy_slope, T_real energy_quad)
    {

        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);
        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }
        if (spectra_size <= 0)
        {
            logE << "spectra_size must be positive when saving energy calibration\n";
            return false;
        }

        hid_t    dset_id, spec_grp_id, dataspace_id, memoryspace_id, maps_grp_id;
        herr_t status = 0;
        hsize_t offset[1] = { 0 };
        hsize_t count[1] = { 1 };

        data_struct::Range energy_range(0, spectra_size - 1);
        const data_struct::ArrayTr<T_real> ev = data_struct::generate_energy_array(energy_range, energy_offset, energy_slope, energy_quad);

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }

        if (false == _open_or_create_group(STR_SPECTRA, maps_grp_id, spec_grp_id))
        {
            return false;
        }

        count[0] = ev.size();
        if (!_create_memory_space(1, count, memoryspace_id)) return false;

        if (false == _open_h5_dataset<T_real>(STR_ENERGY, spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, ev.data());
        if (status < 0)
        {
            logE << " H5Dwrite failed to write " << STR_ENERGY << "\n";
            return false;
        }

        // save energy calibration
        count[0] = 3;
        if (false == _open_h5_dataset<T_real>(STR_ENERGY_CALIB, spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        count[0] = 1;
        if (!_create_memory_space(1, count, memoryspace_id)) return false;
        offset[0] = 0;
        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&energy_offset);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write energy offset\n";
            return false;
        }
        offset[0] = 1;
        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&energy_slope);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write energy slope\n";
            return false;
        }
        offset[0] = 2;
        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&energy_quad);
        if (status < 0)
        {
            logE << " H5Dwrite failed to write energy quad\n";
            return false;
        }

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_element_fits(const std::string path,
        const data_struct::Fit_Count_Dict<T_real>* const element_counts,
        [[maybe_unused]] size_t row_idx_start = 0,
        [[maybe_unused]] int row_idx_end = -1,
        [[maybe_unused]] size_t col_idx_start = 0,
        [[maybe_unused]] int col_idx_end = -1)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }
        if (element_counts == nullptr || element_counts->empty())
        {
            logE << "No element fit maps were supplied\n";
            return false;
        }

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        hid_t   dset_id = -1, dset_ch_id = -1, dset_un_id = -1;
        hid_t   memoryspace = -1, dataspace_id = -1, dataspace_ch_id = -1, dataspace_un_id = -1, dataspace_ch_off_id = -1;
        hid_t   filetype = -1, memtype = -1;
        herr_t  status = -1;
        hid_t   xrf_grp_id = -1, fit_grp_id = -1, maps_grp_id = -1;
        hid_t software_version_id = -1, software_version_space = -1;

        hsize_t dims_out[3] = { 0, 0, 0 };
        hsize_t offset[1] = { 0 };
        hsize_t offset2[1] = { 0 };
        hsize_t offset_3d[3] = { 0, 0, 0 };
        hsize_t count[1] = { 1 };
        hsize_t count_3d[3] = { 1, 1, 1 };
        hsize_t chunk_dims[3];

        if (element_counts != nullptr)
        {
            if (element_counts->size() > 0)
            {
                auto iter = element_counts->begin();
                dims_out[1] = iter->second.rows();
                dims_out[2] = iter->second.cols();
            }
        }

        if (dims_out[1] == 0 || dims_out[2] == 0)
        {
            logE << "Element fit maps must have non-zero rows and columns\n";
            return false;
        }
        for (const auto& entry : *element_counts)
        {
            if (static_cast<hsize_t>(entry.second.rows()) != dims_out[1] ||
                static_cast<hsize_t>(entry.second.cols()) != dims_out[2])
            {
                logE << "Element fit map " << entry.first << " has inconsistent dimensions\n";
                return false;
            }
        }

        //H5T_FLOAT

        dims_out[0] = element_counts->size();
        offset_3d[0] = 0;
        offset_3d[1] = 0;
        offset_3d[2] = 0;
        count_3d[0] = 1;
        count_3d[1] = dims_out[1];
        count_3d[2] = dims_out[2];
        chunk_dims[0] = 1;
        chunk_dims[1] = dims_out[1];
        chunk_dims[2] = dims_out[2];

        filetype = H5Tcopy(H5T_C_S1);
        _global_close_map.push({ filetype, H5O_DATATYPE });
        H5Tset_size(filetype, 256);
        memtype = H5Tcopy(H5T_C_S1);
        _global_close_map.push({memtype, H5O_DATATYPE});
        status = H5Tset_size(memtype, 255);

        if (!_create_memory_space(1, count_3d, dataspace_ch_off_id) ||
            !_create_memory_space(3, count_3d, memoryspace)) return false;

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }

        // save version of this software
        if (_open_h5_dataset<std::string>(STR_SOFTWARE_VERSION, maps_grp_id, 1, count_3d, count_3d, software_version_id, software_version_space))
        {
            std::string ver_str = "Version: ";
            ver_str += GIT_COMMIT_TAG;
            ver_str += " Git Hash: ";
            ver_str += GIT_COMMIT_HASH;
            char tmp_char[256] = { 0 };
            ver_str.copy(tmp_char, 254);
            if (H5Dwrite(software_version_id, memtype, software_version_space, software_version_space, H5P_DEFAULT, (void*)tmp_char) < 0)
            {
                logW << "Could not save software version\n";
            }
        }

        if (false == _open_or_create_group(STR_XRF_ANALYZED, maps_grp_id, xrf_grp_id))
        {
            return false;
        }

        if (false == _open_or_create_group(path, xrf_grp_id, fit_grp_id))
        {
            return false;
        }

        // chunk_dims is {1, rows, cols}: one chunk per element. Passing dims_out here (the
        // full {n_elem, rows, cols}) instead would create the whole dataset as a single
        // chunk, so every per-element hyperslab write would decompress and recompress the
        // entire dataset -- the cause of save_element_fits taking minutes for a fit group
        // created fresh (e.g. GPU_NNLS) versus seconds for one already stored with the
        // correct per-element chunking.
        if (false == _open_h5_dataset<T_real>(STR_COUNTS_PER_SEC, fit_grp_id, 3, dims_out, chunk_dims, dset_id, dataspace_id))
        {
            return false;
        }


        if (false == _open_h5_dataset(STR_CHANNEL_NAMES, filetype, fit_grp_id, 1, dims_out, dims_out, dset_ch_id, dataspace_ch_id))
        {
            return false;
        }

        if (false == _open_h5_dataset(STR_CHANNEL_UNITS, filetype, fit_grp_id, 1, dims_out, dims_out, dset_un_id, dataspace_un_id))
        {
            return false;
        }


        /*
           if (row_idx_end < row_idx_start || row_idx_end > spectra_volume->rows() -1)
            {
                row_idx_end = spectra_volume->rows();
            }
            if (col_idx_end < col_idx_start || col_idx_end > spectra_volume->cols() -1)
            {
                col_idx_end = spectra_volume->cols();
            }
        */

        //create save ordered vector by element Z number with K , L, M lines
        std::vector<std::string> element_lines;
        for (std::string el_name : data_struct::Element_Symbols)
        {
            element_lines.push_back(el_name);
        }
        for (std::string el_name : data_struct::Element_Symbols)
        {
            element_lines.push_back(el_name + "_L");
        }
        for (std::string el_name : data_struct::Element_Symbols)
        {
            element_lines.push_back(el_name + "_M");
        }

        //add the rest 
        for (const auto& itr : *element_counts)
        {
            if (std::find(element_lines.begin(), element_lines.end(), itr.first) == element_lines.end())
            {
                element_lines.push_back(itr.first);
            }
        }

        //H5Sselect_hyperslab (memoryspace, H5S_SELECT_SET, offset_3d, nullptr, count_3d, nullptr);

        hsize_t i = 0;
        bool write_ok = true;
        //save by element Z order
        //for(const auto& iter : *element_counts)
        std::string units = "cts/s";
        for (std::string el_name : element_lines)
        {
            char tmp_char[256] = { 0 };
            if (element_counts->contains(el_name) == false)
            {
                continue;
            }
            offset[0] = i;
            offset_3d[0] = i;

            H5Sselect_hyperslab(dataspace_ch_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
            H5Sselect_hyperslab(dataspace_un_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
            H5Sselect_hyperslab(dataspace_ch_off_id, H5S_SELECT_SET, offset2, nullptr, count, nullptr);

            el_name.copy(tmp_char, 254);

            status = H5Dwrite(dset_ch_id, memtype, dataspace_ch_off_id, dataspace_ch_id, H5P_DEFAULT, (void*)tmp_char);
            if (status < 0)
            {
                logE << " H5Dwrite failed to write " << STR_CHANNEL_NAMES << " at row " << i << "\n";
                write_ok = false;
            }

            for (int z = 0; z < 256; z++)
            {
                tmp_char[z] = '\0';
            }
            if (el_name != STR_NUM_ITR && el_name != STR_RESIDUAL)
            {
                units.copy(tmp_char, 256);
            }
            status = H5Dwrite(dset_un_id, memtype, dataspace_ch_off_id, dataspace_un_id, H5P_DEFAULT, (void*)tmp_char);
            if (status < 0)
            {
                logE << " H5Dwrite failed to write " << STR_CHANNEL_UNITS << " at row " << i << "\n";
                write_ok = false;
            }
            H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset_3d, nullptr, chunk_dims, nullptr);

            status = _write_h5d<T_real>(dset_id, memoryspace, dataspace_id, H5P_DEFAULT, (void*)element_counts->at(el_name).data());
            if (status < 0)
            {
                logE << " H5Dwrite failed to write " << STR_COUNTS_PER_SEC << " at row " << i << "\n";
                write_ok = false;
            }

            i++;
        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";


        return write_ok;

    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_fitted_int_spectra(const std::string path, const data_struct::Spectra<T_real>& spectra, const data_struct::Range& range, const data_struct::Spectra<T_real>& background, const size_t save_spectra_size)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }
        if (save_spectra_size == 0 || range.max < range.min ||
            range.max >= save_spectra_size || range.count() > static_cast<size_t>(spectra.size()) ||
            range.count() > static_cast<size_t>(background.size()))
        {
            logE << "Invalid fitted integrated spectra range or buffer size\n";
            return false;
        }

        bool ret_val = true;
        hid_t   dset_id, dataspace_id, memoryspace_id;
        herr_t  status;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();
        std::string dset_name = "/" + STR_MAPS + "/" + STR_XRF_ANALYZED + "/" + path + "/" + STR_FIT_INT_SPEC;
        std::string background_name = "/" + STR_MAPS + "/" + STR_XRF_ANALYZED + "/" + path + "/" + STR_FIT_INT_BACKGROUND;

        hsize_t count[1] = { 1 };
        count[0] = save_spectra_size;

        // resize to the size of collected spectra
        data_struct::ArrayTr<T_real>   save_spectra;
        save_spectra.setZero(save_spectra_size);
        data_struct::ArrayTr<T_real>   save_background;
        save_background.setZero(save_spectra_size);

        size_t j = 0;
        for (size_t i = range.min; i <= range.max; i++)
        {
            if (std::isfinite(spectra[j]))
            {
                save_spectra[i] = spectra[j];
            }
            if (std::isfinite(background[j]))
            {
                save_background[i] = background[j];
            }
            j++;
        }

        if (!_create_memory_space(1, count, memoryspace_id)) return false;

        // save spectra
        if (false == _open_h5_dataset<T_real>(dset_name, _cur_file_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)save_spectra.data());
        if (status < 0)
        {
            logW << "Failed to save " << dset_name << "\n";
            ret_val = false;
        }

        // save background
        if (false == _open_h5_dataset<T_real>(background_name, _cur_file_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)save_background.data());
        if (status < 0)
        {
            logW << "Failed to save " << background_name << "\n";
            ret_val = false;
        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return ret_val;
    }
	
    //-----------------------------------------------------------------------------

    template<typename T_real>
	bool save_max_10_spectra(const data_struct::Range& range,
							const data_struct::Spectra<T_real>& max_spectra,
							const data_struct::Spectra<T_real>& max_10_spectra,
                            const data_struct::Spectra<T_real>& fit_int_background)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }
        if (max_spectra.size() <= 0 || max_spectra.size() != max_10_spectra.size() ||
            range.max < range.min || range.count() > static_cast<size_t>(fit_int_background.size()))
        {
            logE << "Invalid max-spectrum buffers or fitted background range\n";
            return false;
        }

        bool ret_val = true;
        hid_t   dset_id, maps_grp_id, spec_grp_id, int_spec_grp_id, dataspace_id, memoryspace_id;
        herr_t  status;
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();


        hsize_t count[1] = { 1 };
        count[0] = max_spectra.size();

        if (!_create_memory_space(1, count, memoryspace_id)) return false;

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SPECTRA, maps_grp_id, spec_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_INT_SPEC, spec_grp_id, int_spec_grp_id))
        {
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_MAX_CHANNELS_INT_SPEC, int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)max_spectra.data());
        if (status < 0)
        {
            logW << "Failed to save " << STR_MAX_CHANNELS_INT_SPEC << "\n";
            ret_val = false;
        }

        if (false == _open_h5_dataset<T_real>(STR_MAX10_INT_SPEC, int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)max_10_spectra.data());
        if (status < 0)
        {
            logW << "Failed to save " << STR_MAX10_INT_SPEC << "\n";
            ret_val = false;
        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";
        return ret_val;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_quantification(data_struct::Detector<T_real>* detector)
    {

        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);

        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        hid_t    dset_id, memoryspace_id, dataspace_id, filetype, dataspace_ch_id, dataspace_un_id, memtype, dset_ch_id, dset_un_id, q_int_spec_grp_id;
        hid_t   memtype_label, filetype_label, q_memoryspace_label_id, q_dataspace_label_id;
        hid_t   count_dataspace_id, count_dset_id, standard_grp_id, calib_grp_id;
        hid_t  memoryspace1_id, memoryspace2_id;

        hid_t q_dataspace_id, q_memoryspace_id, q_dset_id, q_grp_id, q_fit_grp_id, maps_grp_id, scalers_grp_id, xrf_fits_grp_id;
        hid_t dset_labels_id;
        hsize_t offset[3];
        hsize_t count[3];
        herr_t status;

        char unit_char[255] = "cts/s";

        hsize_t q_dims_out[2];

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }
        if (detector == nullptr)
        {
            logE << "Cannot save quantification from a null detector\n";
            return false;
        }


        offset[0] = 0;
        offset[1] = 0;
        offset[2] = 0;
        count[0] = 1;
        count[1] = 0;
        count[2] = 0;

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }

        filetype = H5Tcopy(H5T_FORTRAN_S1);
        if (filetype < 0 || H5Tset_size(filetype, 256) < 0) return false;
        _global_close_map.push({filetype, H5O_DATATYPE});
        memtype = H5Tcopy(H5T_C_S1);
        if (memtype < 0 || H5Tset_size(memtype, 255) < 0) return false;
        _global_close_map.push({memtype, H5O_DATATYPE});


        filetype_label = H5Tcopy(H5T_FORTRAN_S1);
        if (filetype_label < 0 || H5Tset_size(filetype_label, 50) < 0) return false;
        _global_close_map.push({filetype_label, H5O_DATATYPE});
        memtype_label = H5Tcopy(H5T_C_S1);
        if (memtype_label < 0 || H5Tset_size(memtype_label, 50) < 0) return false;
        _global_close_map.push({memtype_label, H5O_DATATYPE});


        //--                        save calibration curve                  --

        if (detector != nullptr)
        {
            std::map<Fitting_Routines, std::map<std::string, std::unordered_map<std::string, Element_Quant<T_real>*>>> all_elements;
            for (auto& itr1 : detector->K_element_quants)
            {
                auto& middle_map_dest = all_elements[itr1.first];
                for (auto& itr2 : itr1.second)
                {
                    auto& middle_map_dest2 = middle_map_dest[itr2.first];
                    for (auto& itr3 : itr2.second)
                    {
                        middle_map_dest2[itr3.first] = itr3.second;
                    }
                }
            }
            for (auto& itr1 : detector->L_element_quants)
            {
                auto& middle_map_dest = all_elements[itr1.first];
                for (auto& itr2 : itr1.second)
                {
                    auto& middle_map_dest2 = middle_map_dest[itr2.first];
                    for (auto& itr3 : itr2.second)
                    {
                        middle_map_dest2[itr3.first] = itr3.second;
                    }
                }
            }
            for (auto& itr1 : detector->M_element_quants)
            {
                auto& middle_map_dest = all_elements[itr1.first];
                for (auto& itr2 : itr1.second)
                {
                    auto& middle_map_dest2 = middle_map_dest[itr2.first];
                    for (auto& itr3 : itr2.second)
                    {
                        middle_map_dest2[itr3.first] = itr3.second;
                    }
                }
            }

            if (false == _open_or_create_group(STR_QUANTIFICATION, maps_grp_id, q_grp_id))
            {
                return false;
            }
            if (false == _open_or_create_group(STR_CALIBRATION, q_grp_id, calib_grp_id))
            {
                return false;
            }

            _create_memory_space(1, count, memoryspace1_id);
            //create dataset telling how many standards there are
            count[0] = 1;
            if (false == _open_h5_dataset(STR_NUMBER_OF_STANDARDS, H5T_NATIVE_INT, q_grp_id, 1, count, count, count_dset_id, count_dataspace_id))
            {
                return false;
            }
            if (detector->quantification_standards.size() > static_cast<size_t>(std::numeric_limits<int>::max())) return false;
            int quant_size = static_cast<int>(detector->quantification_standards.size());
            status = H5Dwrite(count_dset_id, H5T_NATIVE_INT, memoryspace1_id, count_dataspace_id, H5P_DEFAULT, (void*)&quant_size);
            if (status < 0)
            {
                logE << "failed to write " << STR_NUMBER_OF_STANDARDS << "\n";
            }
            int standard_idx = 0;

            // ----------------------------------------- start per standard  ------------------------------------------------
            for (const auto& quant_itr : detector->quantification_standards)
            {
                //create group
                std::string standard_group_name = "Standard" + std::to_string(standard_idx);
                if (false == _open_or_create_group(standard_group_name, q_grp_id, standard_grp_id))
                {
                    return false;
                }
                if (false == _open_or_create_group(STR_SCALERS, standard_grp_id, scalers_grp_id))
                {
                    return false;
                }
                if (false == _open_or_create_group(STR_XRF_ANALYZED, standard_grp_id, xrf_fits_grp_id))
                {
                    return false;
                }

                //save quantification_standard element weights
                count[0] = quant_itr.second.element_standard_weights.size();
                _create_memory_space(1, count, memoryspace_id);

                if (false == _open_h5_dataset<T_real>(STR_ELEMENT_WEIGHTS, standard_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                if (false == _open_h5_dataset(STR_ELEMENT_WEIGHTS_NAMES, filetype, standard_grp_id, 1, count, count, dset_ch_id, dataspace_ch_id))
                {
                    return false;
                }

                offset[0] = 0;
                count[0] = 1;
                H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                int offset_idx = 0;
                for (auto itr : quant_itr.second.element_standard_weights)
                {
                    offset[0] = offset_idx;
                    H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                    H5Sselect_hyperslab(dataspace_ch_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);

                    status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(itr.second));
                    if (status < 0)
                    {
                        logE << "failed to write " << STR_ELEMENT_WEIGHTS << "\n";
                    }
                    char tmp_char[256] = { 0 };
                    itr.first.copy(tmp_char, 254);
                    status = H5Dwrite(dset_ch_id, memtype, memoryspace_id, dataspace_ch_id, H5P_DEFAULT, (void*)tmp_char);
                    if (status < 0)
                    {
                        logE << "failed to write " << STR_ELEMENT_WEIGHTS_NAMES << "\n";
                    }
                    offset_idx++;
                }

                if (false == _open_or_create_group(STR_INT_SPEC, standard_grp_id, q_int_spec_grp_id))
                {
                    return false;
                }
                //save quantification_standard integrated spectra
                if (quant_itr.second.integrated_spectra.size() > 0)
                {
                    count[0] = quant_itr.second.integrated_spectra.size();
                    _create_memory_space(1, count, memoryspace2_id);

                    if (false == _open_h5_dataset<T_real>(STR_SPECTRA, q_int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
                    {
                        return false;
                    }
                    offset[0] = 0;
                    status = _write_h5d<T_real>(dset_id, memoryspace2_id, dataspace_id, H5P_DEFAULT, quant_itr.second.integrated_spectra.data());
                    if (status < 0)
                    {
                        logE << "failed to write " << STR_INT_SPEC << "\n";
                    }
                }

                //save standard name
                count[0] = 1;
                _create_memory_space(1, count, memoryspace_id);
                if (false == _open_h5_dataset(STR_STANDARD_NAME, filetype, standard_grp_id, 1, count, count, dset_ch_id, dataspace_ch_id))
                {
                    return false;
                }
                char tmp_char[255] = { 0 };
                quant_itr.second.standard_filename.copy(tmp_char, 254);
                status = H5Dwrite(dset_ch_id, memtype, memoryspace_id, dataspace_ch_id, H5P_DEFAULT, (void*)tmp_char);

                //save sr_current
                if (false == _open_h5_dataset<T_real>(STR_SR_CURRENT, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(quant_itr.second.sr_current));
                if (status < 0)
                {
                    logE << "failed to write " << STR_SR_CURRENT << "\n";
                }

                //save us_ic
                if (false == _open_h5_dataset<T_real>(STR_US_IC, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(quant_itr.second.US_IC));
                if (status < 0)
                {
                    logE << "failed to write " << STR_US_IC << "\n";
                }

                //save us_fm
                if (false == _open_h5_dataset<T_real>(STR_US_FM, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(quant_itr.second.US_FM));
                if (status < 0)
                {
                    logE << "failed to write " << STR_US_FM << "\n";
                }

                //save ds_ic
                if (false == _open_h5_dataset<T_real>(STR_DS_IC, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(quant_itr.second.DS_IC));
                if (status < 0)
                {
                    logE << "failed to write " << STR_DS_IC << "\n";
                }

                //save us_amp / ds_amp for this standard's own scan. Skipped entirely
                //when the standard's file carried no amp pvs, so that a reader can tell
                //"not recorded" from a genuine sensitivity.
                const data_struct::Amp_Sensitivity<T_real>& q_amps = quant_itr.second.amp_sens;
                if (q_amps.has_us_num() || q_amps.has_ds_num())
                {
                    if (false == _save_amps(scalers_grp_id, q_amps.us_num, q_amps.us_unit, q_amps.ds_num, q_amps.ds_unit))
                    {
                        logE << "failed to write " << STR_US_AMP << " / " << STR_DS_AMP
                             << " for standard " << quant_itr.second.standard_filename << "\n";
                    }
                }

                //save real_time
                T_real save_val = quant_itr.second.integrated_spectra.elapsed_realtime();
                if (false == _open_h5_dataset<T_real>(STR_ELAPSED_REAL_TIME, q_int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
                if (status < 0)
                {
                    logE << "failed to write " << STR_ELAPSED_REAL_TIME << "\n";
                }

                //save life_time
                save_val = quant_itr.second.integrated_spectra.elapsed_livetime();
                if (false == _open_h5_dataset<T_real>(STR_ELAPSED_LIVE_TIME, q_int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
                if (status < 0)
                {
                    logE << "failed to write " << STR_ELAPSED_LIVE_TIME << "\n";
                }

                //save input counts
                save_val = quant_itr.second.integrated_spectra.input_counts();
                if (false == _open_h5_dataset<T_real>(STR_INPUT_COUNTS, q_int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
                if (status < 0)
                {
                    logE << "failed to write " << STR_INPUT_COUNTS << "\n";
                }

                //save output counts
                save_val = quant_itr.second.integrated_spectra.output_counts();
                if (false == _open_h5_dataset<T_real>(STR_OUTPUT_COUNTS, q_int_spec_grp_id, 1, count, count, dset_id, dataspace_id))
                {
                    return false;
                }
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&save_val);
                if (status < 0)
                {
                    logE << "failed to write " << STR_OUTPUT_COUNTS << "\n";
                }

                for (const auto& fit_itr : detector->fitting_quant_map)
                {

                    if (false == _open_or_create_group(data_struct::Fitting_Routine_To_Str.at(fit_itr.first), xrf_fits_grp_id, q_fit_grp_id))
                    {
                        return false;
                    }

                    //save quantification_standard counts
                    std::unordered_map<std::string, T_real> element_counts;
                    if (quant_itr.second.element_counts.contains(fit_itr.first) )
                    {
                        element_counts = quant_itr.second.element_counts.at(fit_itr.first);
                    }
                    count[0] = element_counts.size();

                    _create_memory_space(1, count, memoryspace_id);

                    if (false == _open_h5_dataset<T_real>(STR_COUNTS_PER_SEC, q_fit_grp_id, 1, count, count, dset_id, dataspace_id))
                    {
                        return false;
                    }
                    if (false == _open_h5_dataset(STR_CHANNEL_NAMES, filetype, q_fit_grp_id, 1, count, count, dset_ch_id, dataspace_ch_id))
                    {
                        return false;
                    }
                    if (false == _open_h5_dataset(STR_CHANNEL_UNITS, filetype, q_fit_grp_id, 1, count, count, dset_un_id, dataspace_un_id))
                    {
                        return false;
                    }

                    //create save ordered vector by element Z number with K , L, M lines
                    std::vector<std::string> element_lines;
                    for (std::string el_name : data_struct::Element_Symbols)
                    {
                        element_lines.push_back(el_name);
                    }
                    for (std::string el_name : data_struct::Element_Symbols)
                    {
                        element_lines.push_back(el_name + "_L");
                    }
                    for (std::string el_name : data_struct::Element_Symbols)
                    {
                        element_lines.push_back(el_name + "_M");
                    }

                    element_lines.push_back(STR_NUM_ITR);
                    element_lines.push_back(STR_RESIDUAL);

                    offset_idx = 0;
                    offset[0] = 0;
                    count[0] = 1;
                    H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                    //save by element Z order
                    for (std::string el_name : element_lines)
                    {
                        if (element_counts.contains(el_name) == false)
                        {
                            continue;
                        }
                        offset[0] = offset_idx;
                        T_real val = element_counts.at(el_name);

                        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                        H5Sselect_hyperslab(dataspace_ch_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                        H5Sselect_hyperslab(dataspace_un_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                        std::memset(&tmp_char[0], 0, 255);
                        el_name.copy(tmp_char, 254);
                        status = H5Dwrite(dset_ch_id, memtype, memoryspace_id, dataspace_ch_id, H5P_DEFAULT, (void*)tmp_char);
                        if (status < 0)
                        {
                            logE << "failed to write " << STR_CHANNEL_NAMES << "\n";
                        }
                        status = H5Dwrite(dset_un_id, memtype, memoryspace_id, dataspace_un_id, H5P_DEFAULT, (void*)unit_char);
                        if (status < 0)
                        {
                            logE << "failed to write " << STR_CHANNEL_UNITS << "\n";
                        }
                        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&val);
                        if (status < 0)
                        {
                            logE << "failed to write " << STR_COUNTS_PER_SEC << "\n";
                        }

                        offset_idx++;
                    }
                }
                standard_idx++;

            }
            //save calibration curves
            //data_struct::Quantifiers quantifiers = quantification_standard->quantifier_map.at(path);
            //auto shell_itr = quantification_standard->_calibration_curves.begin();


            int element_cnt = CALIBRATION_CURVE_SIZE; // from element H to Fm
            q_dims_out[0] = 3;// shells K, L, and M
            q_dims_out[1] = element_cnt;

            offset[0] = 0;
            offset[1] = 0;
            offset[2] = 0;

            count[0] = 1;
            count[1] = 1;
            count[2] = 0;

            _create_memory_space(2, count, q_memoryspace_label_id);

            count[0] = 1;
            count[1] = q_dims_out[1];
            count[2] = 0;

            _create_memory_space(2, count, q_memoryspace_id);

            for (const auto& qitr : detector->fitting_quant_map)
            {
                if (false == _open_or_create_group(data_struct::Fitting_Routine_To_Str.at(qitr.first), calib_grp_id, q_fit_grp_id))
                {
                    return false;
                }
                if (false == _open_h5_dataset(STR_CALIB_LABELS, filetype_label, q_fit_grp_id, 2, q_dims_out, q_dims_out, dset_labels_id, q_dataspace_label_id))
                {
                    return false;
                }

                for (const auto& quant_scaler_itr : qitr.second.quant_scaler_map)
                {

                    std::string q_dset_name = "Calibration_Curve_" + quant_scaler_itr.first;

                    if (false == _open_h5_dataset<T_real>(q_dset_name, q_fit_grp_id, 2, q_dims_out, q_dims_out, q_dset_id, q_dataspace_id))
                    {
                        return false;
                    }

                    int j = 0;

                    //for(auto& shell_itr : quant_itr.second)
                    for (const auto& calib_itr : quant_scaler_itr.second.curve_quant_map)
                    {
                        char label[50] = { 0 };
                        //int element_offset = 0;
                        //create dataset for different shell curves
                        std::vector<T_real> calibration_curve;
                        std::vector<std::string> calibration_curve_labels;

                        if (calib_itr.first == data_struct::Electron_Shell::K_SHELL)
                        {
                            j = 0;
                        }
                        else if (calib_itr.first == data_struct::Electron_Shell::L_SHELL)
                        {
                            j = 1;
                        }
                        else if (calib_itr.first == data_struct::Electron_Shell::M_SHELL)
                        {
                            j = 2;
                        }

                        for (const auto& citr : calib_itr.second)
                        {
                            std::string name = citr.name;
                            if (calib_itr.first == data_struct::Electron_Shell::L_SHELL)
                            {
                                name += "_L";
                            }
                            if (calib_itr.first == data_struct::Electron_Shell::M_SHELL)
                            {
                                name += "_M";
                            }
                            calibration_curve.push_back(citr.calib_curve_val);
                            calibration_curve_labels.push_back(name);
                        }

                        if (calibration_curve.size() > static_cast<size_t>(q_dims_out[1]))
                        {
                            logE << "Calibration curve exceeds the on-disk curve size\n";
                            return false;
                        }
                        calibration_curve.resize(static_cast<size_t>(q_dims_out[1]), T_real(0));

                        offset[0] = j;
                        offset[1] = 0;

                        count[0] = 1;
                        count[1] = q_dims_out[1];

                        H5Sselect_hyperslab(q_dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                        status = _write_h5d<T_real>(q_dset_id, q_memoryspace_id, q_dataspace_id, H5P_DEFAULT, (void*)&calibration_curve[0]);
                        if (status < 0)
                        {
                            logE << "failed to write " << q_dset_name << "\n";
                        }

                        for (size_t k = 0; k < calibration_curve_labels.size(); k++)
                        {
                            memset(label, 0, sizeof(label));
                            calibration_curve_labels[k].copy(&label[0], sizeof(label) - 1);
                            offset[1] = k;
                            count[1] = 1;
                            status = H5Sselect_hyperslab(q_dataspace_label_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                            status = H5Dwrite(dset_labels_id, memtype_label, q_memoryspace_label_id, q_dataspace_label_id, H5P_DEFAULT, (void*)&label[0]);
                            if (status < 0)
                            {
                                logE << "failed to write " << STR_CALIB_LABELS << "\n";
                            }
                        }
                    }

                    bool index_ok = false;
                    bool name_ok = false;
                    bool prop_ok = false;
                    hsize_t p_offset[1] = { 0 };
                    hsize_t p_count[1] = { 0 };
                    hsize_t e_offset[2] = { 0 };
                    hsize_t e_count[2] = { 0 };
                    hid_t e_index_id = -1;
                    hid_t e_name_id = -1;
                    hid_t e_prop_id = -1;
                    hid_t e_index_dataspace_id = -1;
                    hid_t e_name_dataspace_id = -1;
                    hid_t e_prop_dataspace_id = -1;

                    e_count[0] = all_elements[qitr.first][quant_scaler_itr.first].size();
                    e_count[1] = 10; // all properties of Element_Quant except for name
                    p_count[0] = 10; // all properties of Element_Quant except for name

                    // save quant generation info
                    std::string e_gen_idx = quant_scaler_itr.first + "_Element_Info_Index";
                    std::string e_gen_name = quant_scaler_itr.first + "_Element_Info_Names";
                    std::string e_gen_props = quant_scaler_itr.first + "_Element_Info_Values";
                    index_ok = _open_h5_dataset(e_gen_idx, filetype_label, q_fit_grp_id, 1, e_count, e_count, e_index_id, e_index_dataspace_id);
                    name_ok = _open_h5_dataset(e_gen_name, filetype_label, q_fit_grp_id, 1, p_count, p_count, e_name_id, e_name_dataspace_id);
                    prop_ok = _open_h5_dataset<T_real>(e_gen_props, q_fit_grp_id, 2, e_count, e_count, e_prop_id, e_prop_dataspace_id);
                    if (index_ok && name_ok && prop_ok)
                    {
                        const char property_names[10][50] = {
                            "weight", "absorption", "transmission_Be", "transmission_Ge", "yield",
                            "transmission_through_Si_detector", "transmission_through_air", "Z",
                            "e_cal_ratio", "calib_curve_val"
                        };
                        int c = 0;
                        // proc_type          quant_scaler      element    quant_prop
                        for (auto& element_itr : all_elements[qitr.first][quant_scaler_itr.first])
                        {
                            if (element_itr.second == nullptr)
                            {
                                logE << "Null element quantification entry for " << element_itr.first << "\n";
                                return false;
                            }

                            char label[50] = { 0 };
                            element_itr.first.copy(&label[0], 49);

                            e_offset[0] = c;
                            e_count[0] = 1;
                            e_count[1] = 1;
                            status = H5Sselect_hyperslab(e_index_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = H5Dwrite(e_index_id, memtype_label, q_memoryspace_label_id, e_index_dataspace_id, H5P_DEFAULT, (void*)&label);
                            if (status < 0)
                            {
                                logE << "failed to write Index name\n";
                            }

                            p_count[0] = 1;

                            // save properties 
                            p_offset[0] = 0;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[0]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 0;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->weight));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }


                            // 
                            p_offset[0] = 1;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[1]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 1;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->absorption));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 2;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[2]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 2;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->transmission_Be));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 3;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[3]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 3;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->transmission_Ge));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 4;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[4]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 4;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->yield));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 5;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[5]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 5;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->transmission_through_Si_detector));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 6;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[6]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 6;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->transmission_through_air));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 7;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[7]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 7;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = H5Dwrite(e_prop_id, H5T_NATIVE_INT, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->Z));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 8;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[8]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 8;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->e_cal_ratio));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            // 
                            p_offset[0] = 9;
                            status = H5Sselect_hyperslab(e_name_dataspace_id, H5S_SELECT_SET, p_offset, nullptr, p_count, nullptr);
                            status = H5Dwrite(e_name_id, memtype_label, q_memoryspace_label_id, e_name_dataspace_id, H5P_DEFAULT, property_names[9]);
                            if (status < 0)
                            {
                                logE << "failed to write prop name\n";
                            }

                            e_offset[1] = 9;
                            status = H5Sselect_hyperslab(e_prop_dataspace_id, H5S_SELECT_SET, e_offset, nullptr, e_count, nullptr);
                            status = _write_h5d<T_real>(e_prop_id, q_memoryspace_label_id, e_prop_dataspace_id, H5P_DEFAULT, (void*)&(element_itr.second->calib_curve_val));
                            if (status < 0)
                            {
                                logE << "failed to write prop value\n";
                            }

                            c++;

                        }
                    }
                }
            }
        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_scan_scalers( data_struct::Scan_Info<T_real>& scan_info,
                           data_struct::Params_Override<T_real> * params_override,
          [[maybe_unused]] size_t row_idx_start=0,
          [[maybe_unused]] int row_idx_end=-1,
          [[maybe_unused]] size_t col_idx_start=0,
          [[maybe_unused]] int col_idx_end=-1)
    {

        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        hid_t scan_grp_id = -1, maps_grp_id = -1;

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }

        logI << "Saving scalers to hdf5" << "\n";

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCAN, maps_grp_id, scan_grp_id))
        {
            return false;
        }
        
        if (!_save_scan_meta_data(scan_grp_id, &(scan_info.meta_info)) ||
            !_save_extras(scan_grp_id, &(scan_info.extra_pvs)))
        {
            return false;
        }

        if (params_override != nullptr)
        {
            // For any amp sensitivity the override file did not specify, fall back to
            // the value the dataset reader recovered from the scan's own extra_pvs.
            // The reader has to capture these while the original PV name is still
            // available, since it rewrites extra_pvs names to their scaler labels and
            // Scaler_Lookup is keyed on the PV, not the label.
            if (scan_info.amp_sens.has_us_num() && params_override->us_amp_sens_num_set == false)
            {
                params_override->us_amp_sens_num = scan_info.amp_sens.us_num;
            }
            if (scan_info.amp_sens.has_us_unit() && params_override->us_amp_sens_unit_set == false)
            {
                params_override->us_amp_sens_unit = scan_info.amp_sens.us_unit;
            }
            if (scan_info.amp_sens.has_ds_num() && params_override->ds_amp_sens_num_set == false)
            {
                params_override->ds_amp_sens_num = scan_info.amp_sens.ds_num;
            }
            if (scan_info.amp_sens.has_ds_unit() && params_override->ds_amp_sens_unit_set == false)
            {
                params_override->ds_amp_sens_unit = scan_info.amp_sens.ds_unit;
            }

            if (!_save_scalers(maps_grp_id, scan_info.scaler_maps, params_override->us_amp_sens_num, params_override->us_amp_sens_unit, params_override->ds_amp_sens_num, params_override->ds_amp_sens_unit)) return false;
        }
        else
        {
            if (!_save_scalers(maps_grp_id, scan_info.scaler_maps, (T_real)0.0, "0.0", (T_real)0.0, "0.0")) return false;
        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;

        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_interferometers(data_struct::ArrayXXr<T_real>* interf_arr)
    {
        // Acquires onto _global_close_map but had no drain on any path.
        Global_Close_Scope close_scope(_global_close_map);
        hid_t scan_grp_id = -1, maps_grp_id = -1, iterf_grp = -1;
        hid_t dset_values_id = -1, dataspace_values_id = -1;
        hsize_t count[2] = { 1,1 };
    
        if(interf_arr == nullptr)
        {
            return false;
        }
        if (_cur_file_id < 0 || interf_arr->rows() == 0 || interf_arr->cols() == 0)
        {
            return false;
        }
        count[0] = interf_arr->rows();
        count[1] = interf_arr->cols();
        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCAN, maps_grp_id, scan_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_INTERFEROMETER, scan_grp_id, iterf_grp))
        {
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_VALUES, iterf_grp, 2, count, count, dset_values_id, dataspace_values_id))
        {
            return false;
        }
        return _write_h5d<T_real>(dset_values_id, dataspace_values_id, dataspace_values_id, H5P_DEFAULT, interf_arr->data()) >= 0;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_scan_scalers_confocal(std::string path,
                   [[maybe_unused]] size_t row_idx_start=0,
                   [[maybe_unused]] int row_idx_end=-1,
                   [[maybe_unused]] size_t col_idx_start=0,
                   [[maybe_unused]] int col_idx_end=-1)
    {

        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        hid_t scan_grp_id, maps_grp_id, scalers_grp_id, status, error;
        hid_t    file_id, src_maps_grp_id;
        hid_t    dset_detectors_id;
        hid_t   xpos_dataspace_id, xpos_id, ypos_dataspace_id, ypos_id;
        hid_t dataspace_id, dataset_id;
        char* detector_names[256];
        int det_rank;
        std::vector<hsize_t> det_dims_in;
        hid_t units_id;
        hsize_t names_off[1] = { 0 };
        hsize_t names_cnt[1] = { 1 };
        hsize_t scalers_offset[3] = { 0,0,0 };
        hsize_t scalers_count[3] = { 1,1,1 };
        hsize_t value_offset[3] = { 0,0,0 };
        hsize_t value_count[3] = { 1,1,1 };
        hsize_t mem_count[2] = { 1,1 };
        hsize_t x_offset[3] = { 0,0,0 };
        hsize_t x_count[3] = { 1,1,1 };
        hsize_t y_offset[2] = { 0,0 };
        hsize_t y_count[2] = { 1,1 };
        bool confocal_ver_2020 = false;

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }

        logI << "Saving scalers to hdf5" << "\n";

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCAN, maps_grp_id, scan_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCALERS, maps_grp_id, scalers_grp_id))
        {
            return false;
        }

        file_id = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file_id < 0)
            return false;
        _global_close_map.push({ file_id, H5O_FILE });

        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, _global_close_map, "2D Scan", file_id))
        {
            return false;
        }

        if (false == _open_h5_object(xpos_id, H5O_DATASET, _global_close_map, "X Positions", src_maps_grp_id))
        {
            return false;
        }
        xpos_dataspace_id = H5Dget_space(xpos_id);
        _global_close_map.push({ xpos_dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(ypos_id, H5O_DATASET, _global_close_map, "Y Positions", src_maps_grp_id))
        {
            return false;
        }
        ypos_dataspace_id = H5Dget_space(ypos_id);
        _global_close_map.push({ ypos_dataspace_id, H5O_DATASPACE });

        hid_t xy_type = H5Dget_type(xpos_id);
        _global_close_map.push({ xy_type, H5O_DATATYPE });
        det_rank = H5Sget_simple_extent_ndims(xpos_dataspace_id);
        if (xpos_dataspace_id < 0 || ypos_dataspace_id < 0 || xy_type < 0 || det_rank != 2)
        {
            logE << "X/Y position datasets must be valid rank-2 arrays in " << path << "\n";
            return false;
        }
        det_dims_in.resize(det_rank);
        if (H5Sget_simple_extent_dims(xpos_dataspace_id, det_dims_in.data(), nullptr) < 0 ||
            det_dims_in[0] == 0 || det_dims_in[1] == 0)
        {
            return false;
        }

        if (false == _open_h5_dataset<T_real>(STR_X_AXIS, scan_grp_id, 1, &det_dims_in[1], &det_dims_in[1], dataset_id, dataspace_id))
        {
            logE << "Error creating " << STR_X_AXIS << "\n";
            return false;
        }
        x_count[1] = det_dims_in[1];
        std::vector<T_real> x_data(static_cast<size_t>(det_dims_in[1]));
        H5Sselect_hyperslab(xpos_dataspace_id, H5S_SELECT_SET, x_offset, NULL, x_count, NULL);
        status = _read_h5d<T_real>(xpos_id, dataspace_id, xpos_dataspace_id, H5P_DEFAULT, x_data.data());
        if (status < 0 || _write_h5d<T_real>(dataset_id, H5S_ALL, dataspace_id, H5P_DEFAULT, x_data.data()) < 0) return false;

        if (false == _open_h5_dataset<T_real>(STR_Y_AXIS, scan_grp_id, 1, &det_dims_in[0], &det_dims_in[0], dataset_id, dataspace_id))
        {
            logE << "Error creating " << STR_Y_AXIS << "\n";
            return false;
        }
        y_count[0] = det_dims_in[0];
        y_count[1] = 1;
        std::vector<T_real> y_data(static_cast<size_t>(det_dims_in[0]));
        H5Sselect_hyperslab(ypos_dataspace_id, H5S_SELECT_SET, y_offset, NULL, y_count, NULL);
        status = _read_h5d<T_real>(ypos_id, dataspace_id, ypos_dataspace_id, H5P_DEFAULT, y_data.data());
        if (status < 0 || _write_h5d<T_real>(dataset_id, H5S_ALL, dataspace_id, H5P_DEFAULT, y_data.data()) < 0) return false;

        //Save scalers
        if (false == _open_h5_object(dset_detectors_id, H5O_DATASET, _global_close_map, "Detectors", src_maps_grp_id, false, false))
        {
            // try Detectors as group since it changed in 2020
            if (false == _open_h5_object(dset_detectors_id, H5O_GROUP, _global_close_map, "Detectors", src_maps_grp_id))
            {
                return false;
            }
            else
            {
                confocal_ver_2020 = true;
            }
        }
        if (confocal_ver_2020)
        {
            bool first_save = true;
            std::vector<T_real> buffer;
            hsize_t nobj = 0;
            H5Gget_num_objs(dset_detectors_id, &nobj);
            hid_t values_id;
            hid_t value_space;
            hid_t unit_space;
            hid_t mem_space;
            hid_t names_id;
            hid_t name_space;
            hid_t mem_name_space = H5Screate_simple(1, &names_cnt[0], &names_cnt[0]);
            _global_close_map.push({ mem_name_space, H5O_DATASPACE });
            // (A 256-byte H5T_FORTRAN_S1 copy was created here, never used and
            // never closed; removed.)
            auto name_type = h5_string_type(H5T_C_S1, 255);

            for (hsize_t i = 0; i < nobj; i++)
            {
                char str_dset_name[2048] = { 0 };
                hid_t dsid;
                const ssize_t len = H5Gget_objname_by_idx(dset_detectors_id, i, str_dset_name, sizeof(str_dset_name));
                if (len < 0 || static_cast<size_t>(len) >= sizeof(str_dset_name)) return false;
                if (_open_h5_object(dsid, H5O_DATASET, _global_close_map, str_dset_name, dset_detectors_id))
                {
                    hid_t scaler_space = H5Dget_space(dsid);
                    _global_close_map.push({ scaler_space, H5O_DATASPACE });
                    hid_t scalers_type = H5Dget_type(dsid);
                    _global_close_map.push({ scalers_type, H5O_DATATYPE });
                    if (H5Sget_simple_extent_ndims(scaler_space) != 2) return false;
                    names_off[0] = i;
                    if (first_save)
                    {
                        if (H5Sget_simple_extent_dims(scaler_space, &scalers_count[0], NULL) < 0 ||
                            scalers_count[0] == 0 || scalers_count[1] == 0 ||
                            scalers_count[0] > std::numeric_limits<size_t>::max() / scalers_count[1]) return false;
                        value_count[0] = nobj;
                        value_count[1] = scalers_count[0];
                        value_count[2] = scalers_count[1];
                        // create values
                        if (false == _open_h5_dataset<T_real>(STR_VALUES, scalers_grp_id, 3, &value_count[0], &value_count[0], values_id, value_space))
                        {
                            logE << "Error creating " << STR_VALUES << "\n";
                            return false;
                        }
                        // create names 
                        value_count[0] = 1;
                        names_cnt[0] = nobj;
                        if (false == _open_h5_dataset(STR_NAMES, name_type, scalers_grp_id, 1, &names_cnt[0], &names_cnt[0], names_id, name_space))
                        {
                            logE << "Error creating " << STR_NAMES << "\n";
                            return false;
                        }

                        // create units but will be blank since we don't know what they are
                        if (false == _open_h5_dataset(STR_UNITS, name_type, scalers_grp_id, 1, &names_cnt[0], &names_cnt[0], units_id, unit_space))
                        {
                            logE << "Error creating " << STR_NAMES << "\n";
                            return false;
                        }
                        // reset name_cnt to 1 for writing 
                        names_cnt[0] = 1;
                        buffer.resize(scalers_count[0] * scalers_count[1]);
                        mem_count[0] = scalers_count[0];
                        mem_count[1] = scalers_count[1];
                        _create_memory_space(2, mem_count, mem_space);
                        first_save = false;
                    }
                    else
                    {
                        hsize_t current_dims[2] = {0, 0};
                        if (H5Sget_simple_extent_dims(scaler_space, current_dims, nullptr) < 0 ||
                            current_dims[0] != scalers_count[0] || current_dims[1] != scalers_count[1]) return false;
                    }
                    value_offset[0] = i;
                    H5Sselect_hyperslab(scaler_space, H5S_SELECT_SET, scalers_offset, nullptr, scalers_count, nullptr);
                    H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, nullptr, value_count, nullptr);
                    H5Sselect_hyperslab(name_space, H5S_SELECT_SET, names_off, nullptr, names_cnt, nullptr);
                    H5Sselect_hyperslab(unit_space, H5S_SELECT_SET, names_off, nullptr, names_cnt, nullptr);
                    status = _read_h5d<T_real>(dsid, mem_space, scaler_space, H5P_DEFAULT, buffer.data());
                    if (status < 0 || _write_h5d<T_real>(values_id, mem_space, value_space, H5P_DEFAULT, buffer.data()) < 0) return false;
                    // Replace I0 with US_IC
                    if (strncmp("I0", str_dset_name, 2047) == 0)
                    {
                        STR_US_IC.copy(str_dset_name, 2047);
                    }
                    // Replace IT with  DS_IC
                    if (strncmp("IT", str_dset_name, 2047) == 0)
                    {
                        STR_DS_IC.copy(str_dset_name, 2047);
                    }
                    status = H5Dwrite(names_id, name_type, mem_name_space, name_space, H5P_DEFAULT, str_dset_name);
                }
            }

        }
        else
        {
            hid_t values_id, value_space, dset_unit_id, dataspace_unit_id;
            hid_t scaler_space = H5Dget_space(dset_detectors_id);
            _global_close_map.push({ scaler_space, H5O_DATASPACE });
            if (H5Sget_simple_extent_ndims(scaler_space) != 3 ||
                H5Sget_simple_extent_dims(scaler_space, &scalers_count[0], NULL) < 0 ||
                scalers_count[0] == 0 || scalers_count[1] == 0 || scalers_count[2] == 0 ||
                scalers_count[0] > std::numeric_limits<size_t>::max() / scalers_count[1]) return false;
            value_count[0] = scalers_count[2];
            value_count[1] = scalers_count[0];
            value_count[2] = scalers_count[1];
            hid_t scalers_type = H5Dget_type(dset_detectors_id);
            _global_close_map.push({ scalers_type, H5O_DATATYPE });
            if (false == _open_h5_dataset<T_real>(STR_VALUES, scalers_grp_id, 3, &value_count[0], &value_count[0], values_id, value_space))
            {
                logE << "Error creating " << STR_NAMES << "\n";
                return false;
            }
            std::vector<T_real> buffer(scalers_count[0] * scalers_count[1]);
            hsize_t scaler_amt = scalers_count[2];
            scalers_count[2] = 1;
            value_count[0] = 1;
            mem_count[0] = scalers_count[0];
            mem_count[1] = scalers_count[1];
            hid_t mem_space = H5Screate_simple(2, mem_count, mem_count);
            _global_close_map.push({ mem_space, H5O_DATASPACE });

            for (hsize_t s = 0; s < scaler_amt; s++)
            {
                value_offset[0] = s;
                scalers_offset[2] = s;
                H5Sselect_hyperslab(scaler_space, H5S_SELECT_SET, scalers_offset, nullptr, scalers_count, nullptr);
                H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, nullptr, value_count, nullptr);
                status = _read_h5d<T_real>(dset_detectors_id, mem_space, scaler_space, H5P_DEFAULT, buffer.data());
                if (status < 0 || _write_h5d<T_real>(values_id, mem_space, value_space, H5P_DEFAULT, buffer.data()) < 0) return false;
            }

            //save the scalers names
            // These four were previously tracked by hand. The attribute was
            // pushed under the dataspace's id, so the dataspace was closed
            // twice (once as H5Aclose) and the attribute never at all; ftype
            // and type were never released on any path.
            auto dataspace_detectors_id = h5_get_space(dset_detectors_id);
            auto attr_detector_names_id = h5_open_attr(dset_detectors_id, "Detector Names");

            det_rank = H5Sget_simple_extent_ndims(dataspace_detectors_id);
            if (det_rank != 3) return false;
            det_dims_in.resize(det_rank);
            if (H5Sget_simple_extent_dims(dataspace_detectors_id, &det_dims_in[0], NULL) < 0) return false;

            auto ftype = h5_get_attr_type(attr_detector_names_id);
            auto type = h5_native_type(ftype);
            auto detector_names_space = h5_get_attr_space(attr_detector_names_id);
            if (!ftype.valid() || !type.valid() || !detector_names_space.valid() ||
                H5Sget_simple_extent_npoints(detector_names_space) != static_cast<hssize_t>(det_dims_in[2]) ||
                det_dims_in[2] > 256) return false;
            error = H5Aread(attr_detector_names_id, type, detector_names);

            if (error == 0)
            {
                if (false == _open_h5_dataset(STR_NAMES, type, scalers_grp_id, 1, &det_dims_in[2], &det_dims_in[2], dataset_id, dataspace_id))
                {
                    logE << "Error creating " << STR_NAMES << "\n";
                    return false;
                }
                if (false == _open_h5_dataset(STR_UNITS, type, scalers_grp_id, 1, &det_dims_in[2], &det_dims_in[2], dset_unit_id, dataspace_unit_id))
                {
                    logE << "Error creating " << STR_NAMES << "\n";
                    return false;
                }
                status = H5Dwrite(dataset_id, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, detector_names);

                //for (size_t z = 0; z < det_dims_in[2]; z++)
                //{
                    //TODO: look into why this is causing exception in windows

                //}
                //free(detector_names);
            }
        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
	bool save_scan_scalers_gsecars(std::string path,	
               [[maybe_unused]] size_t row_idx_start = 0,
               [[maybe_unused]] int row_idx_end = -1,
               [[maybe_unused]] size_t col_idx_start = 0,
               [[maybe_unused]] int col_idx_end = -1)
    {

        std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        hid_t scan_grp_id, maps_grp_id, scalers_grp_id, status;
        hid_t    file_id, src_maps_grp_id;
        hid_t   xypos_dataspace_id, xypos_id;
        hid_t x_dataspace_id, y_dataspace_id, x_dataset_id, y_dataset_id;
        int det_rank;
        hid_t names_id, name_space, units_id, unit_space, values_id, value_space, mem_single_space;
        hid_t scalers_ds_id, scalers_names_id;
        hid_t upstream_ic_id, downstream_ic_id, i2_id, tscaler_id;
        hid_t buffer_space;
        std::vector<hsize_t> det_dims_in;
        hsize_t single_offset[1] = { 0 };
        hsize_t single_count[1] = { 1 };
        hsize_t value_offset[3] = { 0,0,0 };
        hsize_t value_count[3] = { 1,1,1 };
        hsize_t mem_offset[2] = { 0,0 };
        hsize_t mem_count[2] = { 1,1 };
        hsize_t xy_offset[3] = { 0,0,0 };
        hsize_t xy_count[3] = { 1,1,1 };
        GSE_CARS_SAVE_VER version = GSE_CARS_SAVE_VER::UNKNOWN;
        std::vector<T_real> x_data;
        std::vector<T_real> y_data;

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }

        logI << "Saving scalers to hdf5" << "\n";

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCAN, maps_grp_id, scan_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCALERS, maps_grp_id, scalers_grp_id))
        {
            return false;
        }

        file_id = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file_id < 0)
            return false;
        _global_close_map.push({ file_id, H5O_FILE });

        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, _global_close_map, "xrmmap", file_id, true, false))
        {
            if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, _global_close_map, "xrfmap", file_id))
            {
                return false;
            }
            version = GSE_CARS_SAVE_VER::XRFMAP;
        }
        else
        {
            version = GSE_CARS_SAVE_VER::XRMMAP;
        }

        if (false == _open_h5_object(xypos_id, H5O_DATASET, _global_close_map, "positions/pos", src_maps_grp_id))
            return false;
        xypos_dataspace_id = H5Dget_space(xypos_id);
        _global_close_map.push({ xypos_dataspace_id, H5O_DATASPACE });

        hid_t xy_type = H5Dget_type(xypos_id);
        _global_close_map.push({ xy_type, H5O_DATATYPE });
        det_rank = H5Sget_simple_extent_ndims(xypos_dataspace_id);
        if (xypos_dataspace_id < 0 || xy_type < 0 || det_rank != 3)
        {
            logE << "positions/pos must be a valid rank-3 array in " << path << "\n";
            return false;
        }
        det_dims_in.resize(det_rank);
        if (H5Sget_simple_extent_dims(xypos_dataspace_id, det_dims_in.data(), nullptr) < 0 ||
            det_dims_in[0] == 0 || det_dims_in[1] == 0 || det_dims_in[2] < 2)
        {
            return false;
        }

        if (false == _open_h5_dataset<T_real>(STR_X_AXIS, scan_grp_id, 1, &det_dims_in[1], &det_dims_in[1], x_dataset_id, x_dataspace_id))
        {
            logE << "Error creating " << STR_X_AXIS << "\n";
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_Y_AXIS, scan_grp_id, 1, &det_dims_in[0], &det_dims_in[0], y_dataset_id, y_dataspace_id))
        {
            logE << "Error creating " << STR_Y_AXIS << "\n";
            return false;
        }

        xy_offset[2] = 0;
        xy_count[1] = det_dims_in[1];
        x_data.resize(det_dims_in[1]);
        y_data.resize(det_dims_in[0]);

        mem_count[0] = det_dims_in[0];
        mem_count[1] = det_dims_in[1];

        status = H5Sselect_hyperslab(xypos_dataspace_id, H5S_SELECT_SET, xy_offset, NULL, xy_count, NULL);
        status = _read_h5d<T_real>(xypos_id, x_dataspace_id, xypos_dataspace_id, H5P_DEFAULT, x_data.data());
        if (status > -1)
        {
            status = _write_h5d<T_real>(x_dataset_id, H5S_ALL, x_dataspace_id, H5P_DEFAULT, x_data.data());
        }
        if (status < 0) return false;

        xy_offset[2] = 1;
        xy_count[1] = 1;
        xy_count[0] = det_dims_in[0];

        status = H5Sselect_hyperslab(xypos_dataspace_id, H5S_SELECT_SET, xy_offset, NULL, xy_count, NULL);
        status = _read_h5d<T_real>(xypos_id, y_dataspace_id, xypos_dataspace_id, H5P_DEFAULT, y_data.data());
        if (status > -1)
        {
            status = _write_h5d<T_real>(y_dataset_id, H5S_ALL, y_dataspace_id, H5P_DEFAULT, y_data.data());
        }
        if (status < 0) return false;

        //Save scalers
        //names
        std::vector<std::string> names_array = { STR_US_IC, STR_DS_IC, "I2", "TSCALER" };
        std::vector<std::string> units_array = { "cts/us", "cts/us", "cts/us", "us" };
        if (!_create_memory_space(1, &single_count[0], mem_single_space)) return false;
        hsize_t names_dims[1] = {4};
        hid_t dtype = H5Tcopy(H5T_C_S1);
        if (dtype < 0 || H5Tset_size(dtype, 255) < 0) return false;
        _global_close_map.push({dtype, H5O_DATATYPE});
        if (false == _open_h5_dataset(STR_NAMES, dtype, scalers_grp_id, 1, names_dims, names_dims, names_id, name_space))
        {
            logE << "Error creating " << STR_NAMES << "\n";
            return false;
        }
        if (false == _open_h5_dataset(STR_UNITS, dtype, scalers_grp_id, 1, names_dims, names_dims, units_id, unit_space))
        {
            logE << "Error creating " << STR_UNITS << "\n";
            return false;
        }

        for (int i = 0; i < 4; i++)
        {
            char tmp_char[255] = { 0 };
            char unit_char[255] = { 0 };
            single_offset[0] = i;
            names_array[i].copy(tmp_char, 254);
            units_array[i].copy(unit_char, 254);
            H5Sselect_hyperslab(name_space, H5S_SELECT_SET, single_offset, nullptr, single_count, nullptr);
            H5Sselect_hyperslab(unit_space, H5S_SELECT_SET, single_offset, nullptr, single_count, nullptr);
            if (H5Dwrite(names_id, dtype, mem_single_space, name_space, H5P_DEFAULT, (void*)tmp_char) < 0 ||
                H5Dwrite(units_id, dtype, mem_single_space, unit_space, H5P_DEFAULT, (void*)unit_char) < 0) return false;
        }
        //values

        value_count[0] = 4;
        value_count[1] = det_dims_in[0];
        value_count[2] = det_dims_in[1];

        if (false == _open_h5_dataset<T_real>(STR_VALUES, scalers_grp_id, 3, &value_count[0], &value_count[0], values_id, value_space))
        {
            logE << "Error creating " << STR_VALUES << "\n";
            return false;
        }
        if (det_dims_in[0] > std::numeric_limits<size_t>::max() / det_dims_in[1]) return false;
        std::vector<T_real> buffer(static_cast<size_t>(det_dims_in[0] * det_dims_in[1]));
        value_count[0] = 1;
        if (!_create_memory_space(2, &mem_count[0], buffer_space)) return false;


        if (version == GSE_CARS_SAVE_VER::XRMMAP)
        {
            if (false == _open_h5_object(upstream_ic_id, H5O_DATASET, _global_close_map, "scalars/I0_raw", src_maps_grp_id))
                return false;
            if (false == _open_h5_object(downstream_ic_id, H5O_DATASET, _global_close_map, "scalars/I1_raw", src_maps_grp_id))
                return false;
            if (false == _open_h5_object(i2_id, H5O_DATASET, _global_close_map, "scalars/I2_raw", src_maps_grp_id))
                return false;
            if (false == _open_h5_object(tscaler_id, H5O_DATASET, _global_close_map, "scalars/TSCALER_raw", src_maps_grp_id))
                return false;


            status = _read_h5d<T_real>(upstream_ic_id, buffer_space, H5S_ALL, H5P_DEFAULT, buffer.data());
            if (status > -1)
            {
                value_offset[0] = 0;
                H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, nullptr, value_count, nullptr);
                status = _write_h5d<T_real>(values_id, buffer_space, value_space, H5P_DEFAULT, buffer.data());
            }

            status = _read_h5d<T_real>(downstream_ic_id, buffer_space, H5S_ALL, H5P_DEFAULT, buffer.data());
            if (status > -1)
            {
                value_offset[0] = 1;
                H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, nullptr, value_count, nullptr);
                status = _write_h5d<T_real>(values_id, buffer_space, value_space, H5P_DEFAULT, buffer.data());
            }

            status = _read_h5d<T_real>(i2_id, buffer_space, H5S_ALL, H5P_DEFAULT, buffer.data());
            if (status > -1)
            {
                value_offset[0] = 2;
                H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, nullptr, value_count, nullptr);
                status = _write_h5d<T_real>(values_id, buffer_space, value_space, H5P_DEFAULT, buffer.data());
            }

            status = _read_h5d<T_real>(tscaler_id, buffer_space, H5S_ALL, H5P_DEFAULT, buffer.data());
            if (status > -1)
            {
                value_offset[0] = 3;
                H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, nullptr, value_count, nullptr);
                status = _write_h5d<T_real>(values_id, buffer_space, value_space, H5P_DEFAULT, buffer.data());
            }

        }
        else if (version == GSE_CARS_SAVE_VER::XRFMAP)
        {
            std::map<std::string, int> save_name_idx = { {"I0", 0}, {"I1", 1}, {"I2", 2}, {"TSCALER", 3} };
            if (false == _open_h5_object(scalers_ds_id, H5O_DATASET, _global_close_map, "roimap/det_raw", src_maps_grp_id))
                return false;
            if (false == _open_h5_object(scalers_names_id, H5O_DATASET, _global_close_map, "roimap/det_name", src_maps_grp_id))
                return false;

            hid_t scaler_name_space = H5Dget_space(scalers_names_id);
            if (scaler_name_space < 0 || H5Sget_simple_extent_ndims(scaler_name_space) != 1) return false;
            _global_close_map.push({ scaler_name_space, H5O_DATASPACE });
            hid_t scaler_space = H5Dget_space(scalers_ds_id);
            if (scaler_space < 0 || H5Sget_simple_extent_ndims(scaler_space) != 3) return false;
            _global_close_map.push({ scaler_space, H5O_DATASPACE });


            H5Sget_simple_extent_dims(scaler_name_space, &single_count[0], NULL);
            int amt = single_count[0];
            single_count[0] = 1;

            for (int i = 0; i < amt; i++)
            {
                single_offset[0] = i;
                char tmp_char[256] = { 0 };
                H5Sselect_hyperslab(scaler_name_space, H5S_SELECT_SET, single_offset, nullptr, single_count, nullptr);
                status = H5Dread(scalers_names_id, dtype, mem_single_space, scaler_name_space, H5P_DEFAULT, (void*)tmp_char);
                if (status > -1)
                {
                    std::string sname(tmp_char);
                    if (save_name_idx.contains(sname) )
                    {
                        xy_offset[0] = 0;
                        xy_offset[1] = 0;
                        xy_offset[2] = i;
                        xy_count[0] = det_dims_in[0];
                        xy_count[1] = det_dims_in[1];
                        xy_count[2] = 1;

                        H5Sselect_hyperslab(scaler_space, H5S_SELECT_SET, xy_offset, nullptr, xy_count, nullptr);
                        status = _read_h5d<T_real>(scalers_ds_id, buffer_space, scaler_space, H5P_DEFAULT, buffer.data());
                        if (status > -1)
                        {
                            value_offset[0] = save_name_idx[sname];
                            H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, nullptr, value_count, nullptr);
                            status = _write_h5d<T_real>(values_id, buffer_space, value_space, H5P_DEFAULT, buffer.data());
                        }
                    }
                }
            }
        }

        hid_t ocpypl_id = H5Pcreate(H5P_OBJECT_COPY);
        if (ocpypl_id < 0) return false;
        _global_close_map.push({ ocpypl_id, H5O_PROPERTY });
        status = H5Ocopy(src_maps_grp_id, "config", scan_grp_id, "config", ocpypl_id, H5P_DEFAULT);
        if (status < 0) return false;


        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_scan_scalers_bnl(std::string path,
        size_t detector_num,
        [[maybe_unused]] size_t row_idx_start = 0,
        [[maybe_unused]] int row_idx_end = -1,
        [[maybe_unused]] size_t col_idx_start = 0,
        [[maybe_unused]] int col_idx_end = -1)
    {

        ////std::lock_guard<std::mutex> lock(_mutex);
        Global_Close_Scope close_scope(_global_close_map);
        std::chrono::time_point<std::chrono::system_clock> start, end;
        start = std::chrono::system_clock::now();

        hid_t scan_grp_id = -1, maps_grp_id = -1, scalers_grp_id = -1, status = -1;
        hid_t file_id = -1, src_maps_grp_id = -1;
        hid_t xypos_dataspace_id = -1, xypos_id = -1;
        hid_t x_dataspace_id = -1, y_dataspace_id = -1, x_dataset_id = -1, y_dataset_id = -1;
        int det_rank = -1;
        std::vector<hsize_t> det_dims_in;
        std::vector<hsize_t> val_dims_in;
        hsize_t scaler_offset[3] = { 0,0,0 };
        hsize_t single_offset[1] = { 0 };
        hsize_t single_count[1] = { 1 };
        hsize_t value_offset[3] = { 0,0,0 };
        hsize_t value_count[3] = { 1,1,1 };
        hsize_t mem_offset[2] = { 0,0 };
        hsize_t mem_count[2] = { 1,1 };
        hsize_t xy_offset[3] = { 0,0,0 };
        hsize_t xy_count[3] = { 1,1,1 };
        hid_t metadata_id = -1;
        data_struct::Scan_Info<T_real> scan_info;
        
        scan_info.meta_info.scan_type = STR_SCAN_TYPE_2D_MAP;
        scan_info.meta_info.name = path;
        scan_info.meta_info.theta = 0;
        std::vector<T_real> buffer;

        if (_cur_file_id < 0)
        {
            logE << "hdf5 file was never initialized. Call start_save_seq() before this function." << "\n";
            return false;
        }

        logI << "Saving scalers to hdf5" << "\n";


        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCAN, maps_grp_id, scan_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_SCALERS, maps_grp_id, scalers_grp_id))
        {
            return false;
        }

        file_id = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file_id < 0)
            return false;
        _global_close_map.push({ file_id, H5O_FILE });

        if (false == _open_h5_object(src_maps_grp_id, H5O_GROUP, _global_close_map, "xrfmap", file_id))
        {
            return false;
        }

        if (false == _open_h5_object(xypos_id, H5O_DATASET, _global_close_map, "positions/pos", src_maps_grp_id))
        {
            return false;
        }
        xypos_dataspace_id = H5Dget_space(xypos_id);
        _global_close_map.push({ xypos_dataspace_id, H5O_DATASPACE });

        hid_t xy_type = H5Dget_type(xypos_id);
        _global_close_map.push({ xy_type, H5O_DATATYPE });
        det_rank = H5Sget_simple_extent_ndims(xypos_dataspace_id);
        if (xypos_dataspace_id < 0 || xy_type < 0 || det_rank != 3)
        {
            logE << "positions/pos must be a valid rank-3 array in " << path << "\n";
            return false;
        }
        det_dims_in.resize(det_rank);
        if (H5Sget_simple_extent_dims(xypos_dataspace_id, det_dims_in.data(), nullptr) < 0 ||
            det_dims_in[0] < 2 || det_dims_in[1] == 0 || det_dims_in[2] == 0)
        {
            return false;
        }

        hsize_t axis_dims[2] = {det_dims_in[1], det_dims_in[2]};
        if (false == _open_h5_dataset<T_real>(STR_X_AXIS, scan_grp_id, 2, axis_dims, axis_dims, x_dataset_id, x_dataspace_id))
        {
            logE << "Error creating " << STR_X_AXIS << "\n";
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_Y_AXIS, scan_grp_id, 2, axis_dims, axis_dims, y_dataset_id, y_dataspace_id))
        {
            logE << "Error creating " << STR_Y_AXIS << "\n";
            return false;
        }

        xy_offset[0] = 0;
        xy_count[1] = det_dims_in[1];
        xy_count[2] = det_dims_in[2];
        scan_info.meta_info.requested_cols = det_dims_in[2];
        scan_info.meta_info.requested_rows = det_dims_in[1];
        scan_info.meta_info.x_axis.resize(det_dims_in[1], det_dims_in[2]);
        scan_info.meta_info.y_axis.resize(det_dims_in[1], det_dims_in[2]);

        status = H5Sselect_hyperslab(xypos_dataspace_id, H5S_SELECT_SET, xy_offset, NULL, xy_count, NULL);
        status = _read_h5d<T_real>(xypos_id, x_dataspace_id, xypos_dataspace_id, H5P_DEFAULT, scan_info.meta_info.x_axis.data());

        xy_offset[0] = 1;
        status = H5Sselect_hyperslab(xypos_dataspace_id, H5S_SELECT_SET, xy_offset, NULL, xy_count, NULL);
        status = _read_h5d<T_real>(xypos_id, y_dataspace_id, xypos_dataspace_id, H5P_DEFAULT, scan_info.meta_info.y_axis.data());
    
        //Save scalers
        // name, val
        hid_t scaler_name_id, scaler_val_id, scaler_grp_id;
        if (false == _open_h5_object(scaler_grp_id, H5O_GROUP, _global_close_map, "scalers", src_maps_grp_id))
        {
            return false;
        }
        if (false == _open_h5_object(scaler_name_id, H5O_DATASET, _global_close_map, "name", scaler_grp_id))
        {
            return false;
        }
        if (false == _open_h5_object(scaler_val_id, H5O_DATASET, _global_close_map, "val", scaler_grp_id))
        {
            return false;
        }

        // Owned locally rather than pushed onto _global_close_map: the closer
        // is fixed by the type and release happens on every exit path.
        auto scaler_name_space = h5_get_space(scaler_name_id);
        auto scaler_type = h5_get_type(scaler_val_id);
        auto scaler_val_space = h5_get_space(scaler_val_id);
        hid_t val_rank = H5Sget_simple_extent_ndims(scaler_val_space);
        if (!scaler_name_space.valid() || !scaler_type.valid() || !scaler_val_space.valid() || val_rank != 3) return false;
        val_dims_in.resize(val_rank);
        if (H5Sget_simple_extent_dims(scaler_val_space, &val_dims_in[0], NULL) < 0 ||
            val_dims_in[0] == 0 || val_dims_in[1] == 0 || val_dims_in[2] == 0 ||
            val_dims_in[0] > std::numeric_limits<size_t>::max() / val_dims_in[1] || val_dims_in[2] > 1000000) return false;

        value_count[0] = val_dims_in[2];
        value_count[1] = val_dims_in[0];
        value_count[2] = val_dims_in[1];
        mem_count[0] = val_dims_in[0];
        mem_count[1] = val_dims_in[1];
        //names
        hid_t mem_single_space;
        // _create_memory_space already records the handle; pushing it again
        // here meant H5Sclose ran against the same id twice.
        if (!_create_memory_space(1, &single_count[0], mem_single_space)) return false;
        hid_t names_id, name_space, units_id, units_space, values_id, value_space;
        single_count[0] = val_dims_in[2];


        auto dtype = h5_string_type(H5T_C_S1, 255);
        auto dtype2 = h5_string_type(H5T_C_S1, H5T_VARIABLE);

        if (false == _open_h5_dataset(STR_NAMES, dtype, scalers_grp_id, 1, &single_count[0], &single_count[0], names_id, name_space))
        {
            logW << "Error creating " << STR_NAMES << "\n";
            return false;
        }
        if (false == _open_h5_dataset(STR_UNITS, dtype, scalers_grp_id, 1, &single_count[0], &single_count[0], units_id, units_space))
        {
            logW << "Error creating " << STR_UNITS << "\n";
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_VALUES, scalers_grp_id, 3, &value_count[0], &value_count[0], values_id, value_space))
        {
            logW << "Error creating " << STR_VALUES << "\n";
            return false;
        }

        char tmp_char[255] = { 0 };
        std::vector<char*> tmp_char_arr(static_cast<size_t>(val_dims_in[2]), nullptr);
        char unit_char[255] = "cts";
        buffer.resize(val_dims_in[0] * val_dims_in[1]);
        hid_t mem_space;
        if (!_create_memory_space(2, mem_count, mem_space)) return false;
        size_t scaler_cnt = val_dims_in[2];
        val_dims_in[2] = 1;
        value_count[0] = 1;
        single_count[0] = 1;

        if (H5Sget_simple_extent_npoints(scaler_name_space) != static_cast<hssize_t>(scaler_cnt)) return false;
        hid_t rstatus = H5Dread(scaler_name_id, dtype2, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp_char_arr.data());

        for (hsize_t i = 0; i < scaler_cnt; i++)
        {
            single_offset[0] = i;
            value_offset[0] = i;
            scaler_offset[2] = i;

            H5Sselect_hyperslab(scaler_val_space, H5S_SELECT_SET, scaler_offset, NULL, val_dims_in.data(), NULL);
            H5Sselect_hyperslab(value_space, H5S_SELECT_SET, value_offset, NULL, value_count, NULL);
            H5Sselect_hyperslab(name_space, H5S_SELECT_SET, single_offset, nullptr, single_count, nullptr);

            if (rstatus > -1)
            {
                if (tmp_char_arr[i] == nullptr) return false;
                std::string read_name = std::string(tmp_char_arr[i]);
                read_name.erase(std::remove_if(read_name.begin(), read_name.end(), [](unsigned char c) { return std::isspace(c); }), read_name.end());
                read_name.erase(std::find(read_name.begin(), read_name.end(), '\0'), read_name.end());
                std::string out_label = "";
                std::string beamline = "";
                bool tmpb;
                for (int j = 0; j < 255; j++)
                {
                    tmp_char[j] = '\0';
                }
                if (data_struct::Scaler_Lookup::inst()->search_pv(read_name, out_label, tmpb, beamline))
                {
                    out_label.copy(tmp_char, 255);
                }
                else
                {
                    read_name.copy(tmp_char, 255);
                }
                H5Dwrite(names_id, dtype, mem_single_space, name_space, H5P_DEFAULT, (void*)tmp_char);
                H5free_memory(tmp_char_arr[i]);
            }

            if (H5Dwrite(units_id, dtype, mem_single_space, units_space, H5P_DEFAULT, (void*)unit_char) < 0) return false;
            status = _read_h5d<T_real>(scaler_val_id, mem_space, scaler_val_space, H5P_DEFAULT, buffer.data());
            if (status > -1)
            {
                if (_write_h5d<T_real>(values_id, mem_space, value_space, H5P_DEFAULT, buffer.data()) < 0) return false;
            }
            else return false;
        }

        if (_open_or_create_group(STR_SCAN_METADATA, src_maps_grp_id, metadata_id))
        {
            // load attributes from this folder
            int na = H5Aget_num_attrs(metadata_id);

            for (int i = 0; i < na; i++)
            {
                H5Attr aid(H5Aopen_idx(metadata_id, (unsigned int)i));
                if (!aid.valid()) continue;

                const ssize_t len = H5Aget_name(aid, 0, nullptr);
                if (len < 0) continue;
                std::vector<char> buf(static_cast<size_t>(len) + 1, '\0');
                if (H5Aget_name(aid, buf.size(), buf.data()) < 0) continue;
                data_struct::Extra_PV e_pv;
                e_pv.name = std::string(buf.data(), static_cast<size_t>(len));

                // aid/atype/ntype release at the end of each iteration; ntype
                // previously leaked one datatype handle per attribute.
                auto atype = h5_get_attr_type(aid);
                auto ntype = h5_native_type(atype);
                auto attr_space = h5_get_attr_space(aid);
                const hssize_t attr_count = attr_space.valid() ? H5Sget_simple_extent_npoints(attr_space) : -1;
                if (!atype.valid() || !ntype.valid() || attr_count <= 0 || attr_count > 1000000) continue;
                H5T_class_t type_class =  H5Tget_class(atype);
                //if (type_class == H5T_STRING)
                if (H5Tis_variable_str(atype) > 0)
                {
                    std::vector<char*> adata(static_cast<size_t>(attr_count), nullptr);
                    if (H5Aread(aid, ntype, adata.data()) > -1 && adata[0] != nullptr)
                    {
                        e_pv.value = std::string(adata[0]);
                    }
                    for (char* value : adata)
                    {
                        if (value != nullptr) H5free_memory(value);
                    }
                }
                else if (type_class == H5T_ARRAY)
                {
                   
                }
                else if(type_class == H5T_FLOAT)
                {
                    std::vector<double> ddata(static_cast<size_t>(attr_count));
                    if (H5Aread(aid, H5T_NATIVE_DOUBLE, ddata.data()) > -1)
                    {
                        e_pv.value = std::to_string(ddata[0]);
                    }
                }
                else if (type_class == H5T_INTEGER)
                {
                    std::vector<long> ldata(static_cast<size_t>(attr_count));
                    if (H5Aread(aid, H5T_NATIVE_LONG, ldata.data()) > -1)
                    {
                        e_pv.value = std::to_string(ldata[0]);
                    }
                } 


                scan_info.extra_pvs.push_back(e_pv);
            }
            if (!save_scan_scalers<T_real>(scan_info, nullptr)) return false;

        }

        end = std::chrono::system_clock::now();
        std::chrono::duration<double> elapsed_seconds = end - start;
        logI << "elapsed time: " << elapsed_seconds.count() << "s" << "\n";

        return true;
    }

    //-----------------------------------------------------------------------------

	// Add links to dataset and set version to 9 so legacy software can load it
    void add_v9_layout(std::string dataset_file);

	// Add exchange layout to be loadable by external software
    void add_exchange_layout(std::string dataset_file);

	// update theta value based on new pv name
    void update_theta(std::string dataset_file, std::string theta_pv_str);

	void update_amps(std::string dataset_file, std::string us_amp_str, std::string ds_amp_str);

	void update_quant_amps(std::string dataset_file, std::string us_amp_str, std::string ds_amp_str);

    //update scalers if maps_fit_parameters_override.txt has changes pv's and you don't want to refit
    //void update_scalers(std::string dataset_file, data_struct::Params_Override<T_real>* params_override);
    
    bool end_save_seq(bool loginfo = true);

    //-----------------------------------------------------------------------------

    //export integrated spec, fitted, background into csv
    template<typename T_real>
    void export_int_fitted_to_csv(std::string dataset_file)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        logI << dataset_file << "\n";

        hid_t file_id = H5Fopen(dataset_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);

        std::string exchange_fits[4] = { STR_FIT_GAUSS_MATRIX, STR_FIT_ROI, STR_FIT_NNLS };

        if (file_id > 0)
        {
            data_struct::ArrayTr<T_real> energy_array;
            data_struct::ArrayTr<T_real> int_spectra;
            data_struct::ArrayTr<T_real> model_spectra;
            data_struct::ArrayTr<T_real> background_array;
            std::string csv_path;


            std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;
            close_map.push( {file_id, H5O_FILE} );

            hid_t dset_id, dataspace_id;
            hsize_t dims_in[1] = { 0 };

            if (_open_h5_object(dset_id, H5O_DATASET, close_map, "/MAPS/Spectra/Integrated_Spectra/Spectra", file_id))
            {
                dataspace_id = H5Dget_space(dset_id);
                close_map.push({ dataspace_id, H5O_DATASPACE });

                int rank = H5Sget_simple_extent_ndims(dataspace_id);
                if (rank == 1)
                {
                    int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
                    if (status_n > -1)
                    {
                        int_spectra.resize(dims_in[0]);
                        _read_h5d<T_real>(dset_id, dataspace_id, dataspace_id, H5P_DEFAULT, int_spectra.data());
                    }
                }
            }

            if (_open_h5_object(dset_id, H5O_DATASET, close_map, "/MAPS/Spectra/Energy", file_id))
            {
                if (dims_in[0] > 0)
                {
                    dataspace_id = H5Dget_space(dset_id);
                    close_map.push({ dataspace_id, H5O_DATASPACE });
                    energy_array.resize(dims_in[0]);
                    _read_h5d<T_real>(dset_id, dataspace_id, dataspace_id, H5P_DEFAULT, energy_array.data());
                }
            }

            for (const auto& fit_itr : exchange_fits)
            {

                size_t s_idx = dataset_file.find("img.dat");
                if (s_idx != std::string::npos)
                {
                    csv_path = dataset_file.substr(0, s_idx);
                    csv_path += "output";
                    csv_path += DIR_END_CHAR;
                    csv_path += dataset_file.substr(s_idx + 8);
                }
                else
                {
                    csv_path = dataset_file;
                }
                csv_path += "_";
                csv_path += fit_itr;
                csv_path += ".csv";

                std::string h5_path = "/MAPS/XRF_Analyzed/" + fit_itr + "/" + STR_FIT_INT_BACKGROUND;
                if (_open_h5_object(dset_id, H5O_DATASET, close_map, h5_path.c_str(), file_id))
                {
                    if (dims_in[0] > 0)
                    {
                        background_array.resize(dims_in[0]);
                        dataspace_id = H5Dget_space(dset_id);
                        close_map.push({ dataspace_id, H5O_DATASPACE });
                        _read_h5d<T_real>(dset_id, dataspace_id, dataspace_id, H5P_DEFAULT, background_array.data());
                    }
                }

                h5_path = "/MAPS/XRF_Analyzed/" + fit_itr + "/" + STR_FIT_INT_SPEC;
                if (_open_h5_object(dset_id, H5O_DATASET, close_map, h5_path.c_str(), file_id))
                {
                    if (dims_in[0] > 0)
                    {
                        model_spectra.resize(dims_in[0]);
                        dataspace_id = H5Dget_space(dset_id);
                        close_map.push({ dataspace_id, H5O_DATASPACE });
                        _read_h5d<T_real>(dset_id, dataspace_id, dataspace_id, H5P_DEFAULT, model_spectra.data());
                        csv::save_fit_and_int_spectra(csv_path, &energy_array, &int_spectra, &model_spectra, &background_array);
                    }
                }
            }
            _close_h5_objects(close_map);
        }
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool add_background(std::string directory, std::string filename, data_struct::Params_Override<T_real>& params)
    {

        std::lock_guard<std::mutex> lock(_mutex);

        std::string fullname = directory + DIR_END_CHAR + "img.dat" + DIR_END_CHAR + filename;
        logI << fullname << "\n";
        hid_t file_id = H5Fopen(fullname.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
        if (file_id < 0)
        {
            logE << "Could not open file\n";
            return false;
        }
        hid_t mca_arr_id = H5Dopen(file_id, "/MAPS/mca_arr", H5P_DEFAULT);
        if (mca_arr_id < 0)
        {
            H5Fclose(file_id);
            logW << "Could not open /MAPS/mca_arr\n";
            return false;
        }

        hid_t back_arr_id = H5Dopen(file_id, "/MAPS/mca_background", H5P_DEFAULT);
        if (back_arr_id < 0)
        {
            hid_t ocpypl_id = H5Pcreate(H5P_OBJECT_COPY);
            if (ocpypl_id < 0)
            {
                H5Dclose(mca_arr_id);
                H5Fclose(file_id);
                return false;
            }
            hid_t status = H5Ocopy(file_id, "/MAPS/mca_arr", file_id, "/MAPS/mca_background", ocpypl_id, H5P_DEFAULT);
            H5Pclose(ocpypl_id);
            if (status < 0)
            {
                H5Dclose(mca_arr_id);
                H5Fclose(file_id);
                logW << "Could not copy /MAPS/mca_arr to /MAPS/mca_background\n";
                return false;
            }
            back_arr_id = H5Dopen(file_id, "/MAPS/mca_background", H5P_DEFAULT);
            if (back_arr_id < 0)
            {
                H5Dclose(mca_arr_id);
                H5Fclose(file_id);
                logW << "Could not open mca_background after copy /MAPS/mca_arr to /MAPS/mca_background\n";
                return false;
            }
        }

        hid_t mca_arr_space = H5Dget_space(mca_arr_id);
        if (mca_arr_space < 0 || H5Sget_simple_extent_ndims(mca_arr_space) != 3)
        {
            if (mca_arr_space >= 0) H5Sclose(mca_arr_space);
            H5Dclose(mca_arr_id);
            H5Dclose(back_arr_id);
            H5Fclose(file_id);
            logW << "mca_arr must be a rank-3 dataset\n";
            return false;
        }

        hsize_t dims_in[3];
        hsize_t offset[3] = { 0,0,0 };
        hsize_t count[3] = { 0,1,1 };
        int status_n = H5Sget_simple_extent_dims(mca_arr_space, &dims_in[0], NULL);
        if (status_n < 0 || dims_in[0] == 0 || dims_in[1] == 0 || dims_in[2] == 0)
        {
            H5Sclose(mca_arr_space);
            H5Dclose(mca_arr_id);
            H5Dclose(back_arr_id);
            H5Fclose(file_id);
            logW << "Can't get dims\n";
            return false;
        }
        count[0] = dims_in[0];
        hid_t memoryspace_id = H5Screate_simple(1, dims_in, nullptr);
        if (memoryspace_id < 0)
        {
            H5Sclose(mca_arr_space);
            H5Dclose(mca_arr_id);
            H5Dclose(back_arr_id);
            H5Fclose(file_id);
            return false;
        }
        
        data_struct::ArrayTr<T_real>   buffer(count[0]);
        fitting::models::Range energy_range = data_struct::get_energy_range(dims_in[0], &(params.fit_params));

        logI << params.fit_params.value(STR_ENERGY_OFFSET) << " " << params.fit_params.value(STR_ENERGY_SLOPE) << " " << params.fit_params.value(STR_ENERGY_QUADRATIC) << " " << 0.0f << " " << params.fit_params.value(STR_SNIP_WIDTH) << " " << energy_range.min << " " << energy_range.max << "\n ";

        for (hsize_t x = 0; x < dims_in[1]; x++)
        {
            logI << fullname << " " << x << " " << dims_in[1] << "\n";
            for (hsize_t y = 0; y < dims_in[2]; y++)
            {
                offset[1] = x;
                offset[2] = y;
                H5Sselect_hyperslab(mca_arr_space, H5S_SELECT_SET, offset, nullptr, count, nullptr);
                hid_t error = _read_h5d<T_real>(mca_arr_id, memoryspace_id, mca_arr_space, H5P_DEFAULT, buffer.data());
                if (error > -1)
                {
                    data_struct::ArrayTr<T_real> background = data_struct::snip_background<T_real>((data_struct::Spectra<T_real>*) & buffer, params.fit_params.value(STR_ENERGY_OFFSET), params.fit_params.value(STR_ENERGY_SLOPE), params.fit_params.value(STR_ENERGY_QUADRATIC), params.fit_params.value(STR_SNIP_WIDTH), energy_range.min, energy_range.max);
                    error = _write_h5d<T_real>(back_arr_id, memoryspace_id, mca_arr_space, H5P_DEFAULT, background.data());
                    if (error < 0)
                    {
                        logE << x << " " << y << " bad write\n";
                    }
                }
            }
        }
        H5Dclose(mca_arr_id);
        H5Dclose(back_arr_id);
        H5Sclose(memoryspace_id);
        H5Sclose(mca_arr_space);
        H5Fclose(file_id);

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool save_params_override(data_struct::Params_Override<T_real>* params_override)
    {
        // Acquires onto _global_close_map but had no drain on any path.
        Global_Close_Scope close_scope(_global_close_map);

        if (params_override == nullptr)
        {
            logE << " Params_override is null\n";
            return false;
        }
        hid_t   memtype_label, filetype_label, memoryspace_id, maps_grp_id, po_grp_id;
        hid_t br_grp_id, k_grp_id, l_grp_id, m_grp_id, l_fam_grp_id;
        hid_t fitp_names_id, fitp_values_id;
        hid_t fitp_names_space, fitp_values_space;

        filetype_label = H5Tcopy(H5T_FORTRAN_S1);
        H5Tset_size(filetype_label, 50);
        memtype_label = H5Tcopy(H5T_C_S1);
        hid_t status = H5Tset_size(memtype_label, 50);

        hsize_t f_offset[1] = { 0 };
        hsize_t f_count[1] = { 0 };
        hsize_t fp_offset[2] = { 0 };
        hsize_t fp_count[2] = { 0 };
        f_count[0] = params_override->fit_params.size();
        fp_count[0] = f_count[0];
        fp_count[1] = 4; // value, min, max, step

        if (false == _open_or_create_group(STR_MAPS, _cur_file_id, maps_grp_id))
        {
            return false;
        }
        if (false == _open_or_create_group(STR_FIT_PARAMETERS_OVERRIDE, maps_grp_id, po_grp_id))
        {
            return false;
        }

        std::string str_name = STR_FIT_PARAMETERS + "_Names";
        std::string str_values = STR_FIT_PARAMETERS + "_Values";
        bool name_ok = _open_h5_dataset(str_name, filetype_label, po_grp_id, 1, f_count, f_count, fitp_names_id, fitp_names_space);
        bool prop_ok = _open_h5_dataset<T_real>(str_values, po_grp_id, 2, fp_count, fp_count, fitp_values_id, fitp_values_space);

        if (false == name_ok || false == prop_ok)
        {
            logE << " Failed to open or create datasetsl\n";
            return false;
        }

        f_count[0] = 1;
        _create_memory_space(1, f_count, memoryspace_id);
        fp_count[0] = 1;
        fp_count[1] = 1;

        int i = 0;
        for (typename std::unordered_map<std::string, Fit_Param<T_real>>::const_iterator itr = params_override->fit_params.begin(); itr != params_override->fit_params.end(); itr++)
        {
            f_offset[0] = i;
            fp_offset[0] = i;

            char label[50] = { 0 };
            itr->first.copy(&label[0], 49);

            status = H5Sselect_hyperslab(fitp_names_space, H5S_SELECT_SET, f_offset, nullptr, f_count, nullptr);

            status = H5Dwrite(fitp_names_id, memtype_label, memoryspace_id, fitp_names_space, H5P_DEFAULT, (void*)&label);
            if (status < 0)
            {
                logE << "failed to write name\n";
            }

            fp_offset[1] = 0;
            status = H5Sselect_hyperslab(fitp_values_space, H5S_SELECT_SET, fp_offset, nullptr, fp_count, nullptr);
            status = _write_h5d<T_real>(fitp_values_id, memoryspace_id, fitp_values_space, H5P_DEFAULT, (void*)&(itr->second.value));
            if (status < 0)
            {
                logE << "failed to write value\n";
            }

            fp_offset[1] = 1;
            status = H5Sselect_hyperslab(fitp_values_space, H5S_SELECT_SET, fp_offset, nullptr, fp_count, nullptr);
            status = _write_h5d<T_real>(fitp_values_id, memoryspace_id, fitp_values_space, H5P_DEFAULT, (void*)&(itr->second.min_val));
            if (status < 0)
            {
                logE << "failed to write min value\n";
            }

            fp_offset[1] = 2;
            status = H5Sselect_hyperslab(fitp_values_space, H5S_SELECT_SET, fp_offset, nullptr, fp_count, nullptr);
            status = _write_h5d<T_real>(fitp_values_id, memoryspace_id, fitp_values_space, H5P_DEFAULT, (void*)&(itr->second.max_val));
            if (status < 0)
            {
                logE << "failed to write max value\n";
            }

            fp_offset[1] = 3;
            status = H5Sselect_hyperslab(fitp_values_space, H5S_SELECT_SET, fp_offset, nullptr, fp_count, nullptr);
            status = _write_h5d<T_real>(fitp_values_id, memoryspace_id, fitp_values_space, H5P_DEFAULT, (void*)&(itr->second.step_size));
            if (status < 0)
            {
                logE << "failed to write step size\n";
            }

            i++;
        }
        
        if(params_override->branching_ratios.size() > 0
        || params_override->branching_ratio_K.size() > 0
        || params_override->branching_ratio_L.size() > 0
        || params_override->branching_ratio_M.size() > 0
        || params_override->branching_family_L.size() > 0)
        {
            // save branching ratio's
            if (false == _open_or_create_group(STR_BRANCHING_RATIOS, po_grp_id, br_grp_id))
            {
                return false;
            }

            // string types used to store each shell's raw branching ratio lines
            hid_t br_filetype = H5Tcopy(H5T_FORTRAN_S1);
            H5Tset_size(br_filetype, 256);
            _global_close_map.push({ br_filetype, H5O_DATATYPE });
            hid_t br_memtype = H5Tcopy(H5T_C_S1);
            H5Tset_size(br_memtype, 256);
            _global_close_map.push({ br_memtype, H5O_DATATYPE });

            // saves a vector of branching ratio lines as a fixed length string dataset within the given group
            auto save_branching = [&](hid_t grp_id, const std::vector<std::string>& ratios) -> void
            {
                hsize_t br_count[1] = { ratios.size() };
                hid_t br_dset_id, br_space_id;
                if (false == _open_h5_dataset(STR_BRANCHING_RATIOS, br_filetype, grp_id, 1, br_count, br_count, br_dset_id, br_space_id))
                {
                    logE << "Failed to open or create branching ratio dataset\n";
                    return;
                }

                hsize_t br_offset[1] = { 0 };
                hsize_t br_single[1] = { 1 };
                for (size_t j = 0; j < ratios.size(); j++)
                {
                    br_offset[0] = j;
                    char br_label[256] = { 0 };
                    ratios[j].copy(&br_label[0], 255);

                    herr_t st = H5Sselect_hyperslab(br_space_id, H5S_SELECT_SET, br_offset, nullptr, br_single, nullptr);
                    st = H5Dwrite(br_dset_id, br_memtype, memoryspace_id, br_space_id, H5P_DEFAULT, (void*)&br_label);
                    if (st < 0)
                    {
                        logE << "failed to write branching ratio\n";
                    }
                }
            };

            if(params_override->branching_ratio_K.size() > 0)
            {
                // save K ratios
                if (_open_or_create_group(STR_K_SHELL, br_grp_id, k_grp_id))
                {
                    save_branching(k_grp_id, params_override->branching_ratio_K);
                }
            }
            if(params_override->branching_ratio_L.size() > 0)
            {
                // save l ratios
                if (_open_or_create_group(STR_L_SHELL, br_grp_id, l_grp_id))
                {
                    save_branching(l_grp_id, params_override->branching_ratio_L);
                }
            }
            if(params_override->branching_ratio_M.size() > 0)
            {
                // save M ratios
                if (_open_or_create_group(STR_M_SHELL, br_grp_id, m_grp_id))
                {
                    save_branching(m_grp_id, params_override->branching_ratio_M);
                }
            }
            if(params_override->branching_family_L.size() > 0)
            {
                // save L family ratios
                if (_open_or_create_group(STR_L_FAMILY, br_grp_id, l_fam_grp_id))
                {
                    save_branching(l_fam_grp_id, params_override->branching_family_L);
                }
            }
        }

        return true;
    }

    //-----------------------------------------------------------------------------

    // Reads the fit parameters override table and branching ratio's back out of an analyzed hdf5 file.
    // The fit parameters are stored as a table where each row is a parameter and the columns are
    // value, min value, max value, and step size. This is used as a fallback when the
    // maps_fit_parameters_override.txt file is missing.
    template<typename T_real>
    bool load_params_override(std::string path, data_struct::Params_Override<T_real>* params_override)
    {
        std::lock_guard<std::mutex> lock(_mutex);

        if (params_override == nullptr)
        {
            logE << " Params_override is null\n";
            return false;
        }

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        hid_t file_id = -1;
        if (false == _open_h5_object(file_id, H5O_FILE, close_map, path, -1))
        {
            return false;
        }

        std::string str_grp = "/" + STR_MAPS + "/" + STR_FIT_PARAMETERS_OVERRIDE + "/";
        std::string str_names = str_grp + STR_FIT_PARAMETERS + "_Names";
        std::string str_values = str_grp + STR_FIT_PARAMETERS + "_Values";

        // string type used to read fixed length string datasets (names and branching ratio lines)
        hid_t memtype = H5Tcopy(H5T_C_S1);
        if (memtype < 0 || H5Tset_size(memtype, 256) < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        close_map.push({ memtype, H5O_DATATYPE });

        // ---- read fit parameters table ----
        hid_t fitp_names_id = -1, fitp_values_id = -1;
        if (false == _open_h5_object(fitp_names_id, H5O_DATASET, close_map, str_names, file_id, false, false))
        {
            logW << "Could not find " << str_names << " in " << path << "\n";
            _close_h5_objects(close_map);
            return false;
        }
        if (false == _open_h5_object(fitp_values_id, H5O_DATASET, close_map, str_values, file_id, false, false))
        {
            logW << "Could not find " << str_values << " in " << path << "\n";
            _close_h5_objects(close_map);
            return false;
        }

        hid_t names_space = H5Dget_space(fitp_names_id);
        close_map.push({ names_space, H5O_DATASPACE });
        hid_t values_space = H5Dget_space(fitp_values_id);
        close_map.push({ values_space, H5O_DATASPACE });

        if (H5Sget_simple_extent_ndims(names_space) != 1 || H5Sget_simple_extent_ndims(values_space) != 2)
        {
            logE << str_values << " rank != 2. Can not load fit parameters.\n";
            _close_h5_objects(close_map);
            return false;
        }

        hsize_t names_dims[1] = { 0 };
        if (H5Sget_simple_extent_dims(names_space, &names_dims[0], nullptr) < 0)
        {
            _close_h5_objects(close_map);
            return false;
        }
        hsize_t values_dims[2] = { 0, 0 };
        if (H5Sget_simple_extent_dims(values_space, &values_dims[0], nullptr) < 0 ||
            names_dims[0] == 0 || values_dims[0] == 0 || values_dims[1] == 0 || values_dims[1] > 1024)
        {
            _close_h5_objects(close_map);
            return false;
        }

        // number of parameters is limited by both the names and values datasets
        hsize_t nparams = std::min(names_dims[0], values_dims[0]);

        hsize_t name_count[1] = { 1 };
        hid_t name_mem_space = H5Screate_simple(1, name_count, nullptr);
        close_map.push({ name_mem_space, H5O_DATASPACE });

        hsize_t val_count[2] = { 1, values_dims[1] };
        hid_t val_mem_space = H5Screate_simple(2, val_count, nullptr);
        close_map.push({ val_mem_space, H5O_DATASPACE });

        hsize_t name_offset[1] = { 0 };
        hsize_t val_offset[2] = { 0, 0 };
        std::vector<T_real> props(values_dims[1], (T_real)0);

        for (hsize_t idx = 0; idx < nparams; idx++)
        {
            // read the parameter name
            char tmp_name[256] = { 0 };
            name_offset[0] = idx;
            H5Sselect_hyperslab(names_space, H5S_SELECT_SET, name_offset, nullptr, name_count, nullptr);
            if (H5Dread(fitp_names_id, memtype, name_mem_space, names_space, H5P_DEFAULT, (void*)&tmp_name[0]) < 0)
            {
                logW << "failed to read fit parameter name at row " << idx << "\n";
                continue;
            }
            auto end_ptr = std::find(tmp_name, tmp_name + 256, '\0');
            std::string name(tmp_name, end_ptr);
            if (name.length() == 0)
            {
                continue;
            }

            // read the row of value, min, max, step
            val_offset[0] = idx;
            val_offset[1] = 0;
            H5Sselect_hyperslab(values_space, H5S_SELECT_SET, val_offset, nullptr, val_count, nullptr);
            if (_read_h5d<T_real>(fitp_values_id, val_mem_space, values_space, H5P_DEFAULT, props.data()) < 0)
            {
                logW << "failed to read fit parameter values for " << name << "\n";
                continue;
            }

            data_struct::Fit_Param<T_real> fp(name);
            fp.value = props[0];
            if (values_dims[1] > 1) { fp.min_val = props[1]; }
            if (values_dims[1] > 2) { fp.max_val = props[2]; }
            if (values_dims[1] > 3) { fp.step_size = props[3]; }
            params_override->fit_params.add_parameter(fp);
        }

        // ---- read branching ratio's (optional) ----
        std::string str_br_grp = str_grp + STR_BRANCHING_RATIOS + "/";

        auto load_branching = [&](const std::string& shell_name, std::vector<std::string>& out_vec)
        {
            std::string ds_path = str_br_grp + shell_name + "/" + STR_BRANCHING_RATIOS;
            hid_t br_dset_id = -1;
            if (false == _open_h5_object(br_dset_id, H5O_DATASET, close_map, ds_path, file_id, false, false))
            {
                return; // branching ratio's are optional
            }
            hid_t br_space = H5Dget_space(br_dset_id);
            close_map.push({ br_space, H5O_DATASPACE });
            if (br_space < 0 || H5Sget_simple_extent_ndims(br_space) != 1) return;

            hsize_t br_dims[1] = { 0 };
            if (H5Sget_simple_extent_dims(br_space, &br_dims[0], nullptr) < 0) return;

            hsize_t br_count[1] = { 1 };
            hid_t br_mem_space = H5Screate_simple(1, br_count, nullptr);
            close_map.push({ br_mem_space, H5O_DATASPACE });

            hsize_t br_offset[1] = { 0 };
            for (hsize_t idx = 0; idx < br_dims[0]; idx++)
            {
                char tmp_line[256] = { 0 };
                br_offset[0] = idx;
                H5Sselect_hyperslab(br_space, H5S_SELECT_SET, br_offset, nullptr, br_count, nullptr);
                if (H5Dread(br_dset_id, memtype, br_mem_space, br_space, H5P_DEFAULT, (void*)&tmp_line[0]) < 0)
                {
                    logW << "failed to read branching ratio at row " << idx << " for " << shell_name << "\n";
                    continue;
                }
                auto end_ptr = std::find(tmp_line, tmp_line + 256, '\0');
                std::string line(tmp_line, end_ptr);
                if (line.length() > 0)
                {
                    out_vec.push_back(line);
                }
            }
        };

        load_branching(STR_K_SHELL, params_override->branching_ratio_K);
        load_branching(STR_L_SHELL, params_override->branching_ratio_L);
        load_branching(STR_M_SHELL, params_override->branching_ratio_M);
        load_branching(STR_L_FAMILY, params_override->branching_family_L);

        // regenerate the parsed branching ratio lookup from the raw lines
        params_override->parse_and_gen_branching_ratios();

        _close_h5_objects(close_map);

        return true;
    }

    //-----------------------------------------------------------------------------

private:

    HDF5_IO();

    static HDF5_IO *_this_inst;

    //static std::mutex _mutex;
    std::mutex _mutex;

    //-----------------------------------------------------------------------------

    template<typename T_real>
	bool _load_integrated_spectra_analyzed_h5(hid_t file_id, data_struct::Spectra<T_real>* spectra)
    {

        if (file_id < 0 || spectra == nullptr)
        {
            return false;
        }

        hid_t    dset_id, dataspace_id, spec_grp_id, memoryspace_id, memoryspace_meta_id, dset_incnt_id, dset_outcnt_id, dset_rt_id, dset_lt_id;
        hid_t    dataspace_lt_id, dataspace_rt_id, dataspace_inct_id, dataspace_outct_id;
        herr_t   error;
        hsize_t dims_in[1] = { 0 };
        hsize_t offset[1] = { 0 };
        hsize_t count[1] = { 1 };
        hsize_t offset_time[1] = { 0 };
        hsize_t count_time[1] = { 1 };

        std::stack<std::pair<hid_t, H5_OBJECTS> > close_map;

        close_map.push({ file_id, H5O_FILE });

        if (false == _open_h5_object(spec_grp_id, H5O_GROUP, close_map, "/MAPS/Spectra/Integrated_Spectra", file_id))
            return false;

        if (false == _open_h5_object(dset_id, H5O_DATASET, close_map, "Spectra", spec_grp_id))
            return false;
        dataspace_id = H5Dget_space(dset_id);
        close_map.push({ dataspace_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_lt_id, H5O_DATASET, close_map, "Elapsed_Livetime", spec_grp_id))
            return false;
        dataspace_lt_id = H5Dget_space(dset_lt_id);
        close_map.push({ dataspace_lt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_rt_id, H5O_DATASET, close_map, "Elapsed_Realtime", spec_grp_id))
            return false;
        dataspace_rt_id = H5Dget_space(dset_rt_id);
        close_map.push({ dataspace_rt_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_incnt_id, H5O_DATASET, close_map, "Input_Counts", spec_grp_id))
            return false;
        dataspace_inct_id = H5Dget_space(dset_incnt_id);
        close_map.push({ dataspace_inct_id, H5O_DATASPACE });

        if (false == _open_h5_object(dset_outcnt_id, H5O_DATASET, close_map, "Output_Counts", spec_grp_id))
            return false;
        dataspace_outct_id = H5Dget_space(dset_outcnt_id);
        close_map.push({ dataspace_outct_id, H5O_DATASPACE });


        int rank = H5Sget_simple_extent_ndims(dataspace_id);
        if (rank != 1)
        {
            _close_h5_objects(close_map);
            logE << "Dataset /MAPS/Spectra/mca_arr  rank != 3. rank = " << rank << ". Can't load dataset. returning" << "\n";
            return false;
            //throw exception ("Dataset is not a volume");
        }

        int status_n = H5Sget_simple_extent_dims(dataspace_id, &dims_in[0], nullptr);
        if (status_n < 0)
        {
            _close_h5_objects(close_map);
            logE << "getting dataset dims for /MAPS/Spectra/mca_arr" << "\n";
            return false;
        }
        if (dims_in[0] == 0)
        {
            _close_h5_objects(close_map);
            logE << "Integrated spectra dataset is empty\n";
            return false;
        }

        for (int i = 0; i < rank; i++)
        {

            offset[i] = 0;
            count[i] = dims_in[i];
        }

        spectra->resize(dims_in[0]);
        spectra->setZero(dims_in[0]);

        count[0] = dims_in[0];

        memoryspace_id = H5Screate_simple(1, count, nullptr);
        close_map.push({ memoryspace_id, H5O_DATASPACE });
        memoryspace_meta_id = H5Screate_simple(1, count_time, nullptr);
        close_map.push({ memoryspace_meta_id, H5O_DATASPACE });
        H5Sselect_hyperslab(memoryspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);
        H5Sselect_hyperslab(memoryspace_meta_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

        T_real live_time = 1.0;
        T_real real_time = 1.0;
        T_real in_cnt = 1.0;
        T_real out_cnt = 1.0;

        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, nullptr, count, nullptr);

        error = _read_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, spectra->data());
        if (error != 0)
        {
            logW << "Counld not read integrated spectra \n";
            _close_h5_objects(close_map);
            return false;
        }
        spectra->set_nan_to_near_zero();
        H5Sselect_hyperslab(dataspace_lt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
        H5Sselect_hyperslab(dataspace_rt_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
        H5Sselect_hyperslab(dataspace_inct_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);
        H5Sselect_hyperslab(dataspace_outct_id, H5S_SELECT_SET, offset_time, nullptr, count_time, nullptr);

        error = _read_h5d<T_real>(dset_rt_id, memoryspace_meta_id, dataspace_rt_id, H5P_DEFAULT, (void*)&real_time);
        if (error != 0)
        {
            logW << "Counld not read real time for spectra \n";
            _close_h5_objects(close_map);
            return false;
        }
        error = _read_h5d<T_real>(dset_lt_id, memoryspace_meta_id, dataspace_lt_id, H5P_DEFAULT, (void*)&live_time);
        if (error != 0)
        {
            logW << "Counld not read elapsed live time for spectra \n";
            _close_h5_objects(close_map);
            return false;
        }
        error = _read_h5d<T_real>(dset_incnt_id, memoryspace_meta_id, dataspace_inct_id, H5P_DEFAULT, (void*)&in_cnt);
        if (error != 0)
        {
            logW << "Counld not read input counts for spectra \n";
            _close_h5_objects(close_map);
            return false;
        }
        error = _read_h5d<T_real>(dset_outcnt_id, memoryspace_meta_id, dataspace_outct_id, H5P_DEFAULT, (void*)&out_cnt);
        if (error != 0)
        {
            logW << "Counld not read output counts for spectra \n";
            _close_h5_objects(close_map);
            return false;
        }

        spectra->elapsed_livetime(live_time);
        spectra->elapsed_realtime(real_time);
        spectra->input_counts(in_cnt);
        spectra->output_counts(out_cnt);

        _close_h5_objects(close_map);

        //end = std::chrono::system_clock::now();
        //std::chrono::duration<double> elapsed_seconds = end-start;
        ////std::time_t end_time = std::chrono::system_clock::to_time_t(end);

        //logI << "elapsed time: " << elapsed_seconds.count() << "s"<<"\n";

        return true;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool _save_scan_meta_data(hid_t scan_grp_id, data_struct::Scan_Meta_Info<T_real>* meta_info)
    {
        Global_Close_Scope close_scope(_global_close_map);

        if (scan_grp_id < 0 || meta_info == nullptr || meta_info->x_axis.size() == 0 || meta_info->y_axis.size() == 0)
        {
            return false;
        }

        hid_t dataspace_id = -1, memoryspace_id = -1;
        herr_t status = -1;
        hid_t filetype, memtype = -1;
        hid_t dset_id = -1;
        hsize_t count[2] = { 1, 1 };

        try
        {
            filetype = H5Tcopy(H5T_FORTRAN_S1);
            if (filetype < 0 || H5Tset_size(filetype, 256) < 0) return false;
            _global_close_map.push({filetype, H5O_DATATYPE});
            memtype = H5Tcopy(H5T_C_S1);
            if (memtype < 0 || H5Tset_size(memtype, 255) < 0) return false;
            _global_close_map.push({memtype, H5O_DATATYPE});

            //save y axis
            count[0] = meta_info->y_axis.rows();
            count[1] = meta_info->y_axis.cols();
            if (!_create_memory_space(2, count, memoryspace_id)) return false;
            if (_open_h5_dataset<T_real>(STR_Y_AXIS, scan_grp_id, 2, count, count, dset_id, dataspace_id))
            {
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)meta_info->y_axis.data());
                if (status < 0)
                {
                    logE << "failed to write " << STR_Y_AXIS << "\n";
                    return false;
                }
            }
            else return false;

            count[0] = meta_info->x_axis.rows();
            count[1] = meta_info->x_axis.cols();
            if (!_create_memory_space(2, count, memoryspace_id)) return false;
            if (_open_h5_dataset<T_real>(STR_X_AXIS, scan_grp_id, 2, count, count, dset_id, dataspace_id))
            {
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)meta_info->x_axis.data());
                if (status < 0)
                {
                    logE << "failed to write " << STR_X_AXIS << "\n";
                    return false;
                }
            }
            else return false;

            //save requested rows
            count[0] = 1;
            if (!_create_memory_space(1, count, memoryspace_id)) return false;
            if (_open_h5_dataset(STR_REQUESTED_ROWS, H5T_INTEL_I32, scan_grp_id, 1, count, count, dset_id, dataspace_id))
            {       
                status = H5Dwrite(dset_id, H5T_NATIVE_INT, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(meta_info->requested_rows));
                if (status < 0)
                {
                    logE << "failed to write " << STR_REQUESTED_ROWS << "\n";
                }
            }

            //save requested cols
            if (_open_h5_dataset(STR_REQUESTED_COLS, H5T_INTEL_I32, scan_grp_id, 1, count, count, dset_id, dataspace_id))
            {
                status = H5Dwrite(dset_id, H5T_NATIVE_INT, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&(meta_info->requested_cols));
                if (status < 0)
                {
                    logE << "failed to write " << STR_REQUESTED_COLS << "\n";
                }
            }

            //Save theta
            if (_open_h5_dataset<T_real>(STR_THETA, scan_grp_id, 1, count, count, dset_id, dataspace_id))
            {   
                status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&meta_info->theta);
                if (status < 0)
                {
                    logE << "failed to write " << STR_THETA << "\n";
                }
            }

            //Save scan type  
            if ( _open_h5_dataset(STR_XRF_SCAN_TYPE, filetype, scan_grp_id, 1, count, count, dset_id, dataspace_id))
            {   
                char tmp_char[255] = { 0 };
                meta_info->scan_type.copy(tmp_char, 254);
                status = H5Dwrite(dset_id, memtype, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)tmp_char);
                if (status < 0)
                {
                    logE << "failed to write " << STR_XRF_SCAN_TYPE << "\n";
                }
            }

            //Save polarity pattern
            if (_open_h5_dataset(STR_POLARITY_PATTERN, filetype, scan_grp_id, 1, count, count, dset_id, dataspace_id))
            {
                char tmp_char[255] = { 0 };
                meta_info->polarity_pattern.copy(tmp_char, 254);
                status = H5Dwrite(dset_id, memtype, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)tmp_char);
                if (status < 0)
                {
                    logE << "failed to write " << STR_POLARITY_PATTERN << "\n";
                }
            }

            if (_open_h5_dataset(STR_SCAN_TIME_STAMP, filetype, scan_grp_id, 1, count, count, dset_id, dataspace_id))
            {
                char tmp_char[255] = { 0 };
                meta_info->scan_time_stamp.copy(tmp_char, 254);
                status = H5Dwrite(dset_id, memtype, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)tmp_char);
                if (status < 0)
                {
                    logE << "failed to write " << STR_SCAN_TIME_STAMP << "\n";
                }
            }
            if (_open_h5_dataset(STR_NAME, filetype, scan_grp_id, 1, count, count, dset_id, dataspace_id))
            {   
                char tmp_char2[255] = { 0 };
                meta_info->name.copy(tmp_char2, 254);
                status = H5Dwrite(dset_id, memtype, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)tmp_char2);
                if (status < 0)
                {
                    logE << "failed to write " << STR_NAME << "\n";
                }
            }
        }
        catch (...)
        {
            logE << "saving MAPS/Scan meta data" << "\n";
            return false;
        }

        return true;
    }

    //-----------------------------------------------------------------------------

	bool _save_extras(hid_t scan_grp_id, std::vector<data_struct::Extra_PV>* extra_pvs);

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool _save_scalers(hid_t maps_grp_id, std::unordered_map<std::string, std::shared_ptr<Scaler_Map<T_real>>>& scaler_maps, T_real us_amps_val, std::string us_amps_unit, T_real ds_amps_val, std::string ds_amps_unit)
    {
        Global_Close_Scope close_scope(_global_close_map);

        hid_t dataspace_values_id = -1, memoryspace_id = -1, dataspace_names_id = -1, memoryspace_str_id = -1;
        hid_t dataspace_units_id = -1;
        hid_t dset_names_id = -1;
        hid_t dset_units_id = -1;
        hid_t dset_values_id = -1;
        hid_t scalers_grp_id = -1;
        herr_t status = 0;

        hsize_t offset[1] = { 0 };
        hsize_t count[1] = { 1 };

        hsize_t count_2d[2] = { 1, 1 };

        hsize_t offset_3d[3] = { 0, 0, 0 };
        hsize_t count_3d[3] = { 1, 1, 1 };
        hsize_t chunk_3d[3] = { 1, 1, 1 };

        if (!_create_memory_space(1, count, memoryspace_str_id)) return false;

        // Owned: released on every exit path, including the early returns below.
        auto filetype = h5_string_type(H5T_FORTRAN_S1, 256);
        auto memtype = h5_string_type(H5T_C_S1, 255);

        count[0] = 1;
        std::string units;

        if (false == _open_or_create_group(STR_SCALERS, maps_grp_id, scalers_grp_id))
        {
            return false;
        }

        if (!_save_amps(scalers_grp_id, us_amps_val, us_amps_unit, ds_amps_val, ds_amps_unit)) return false;
        if(scaler_maps.size() > 0)
        {
            if (scaler_maps.begin()->second == nullptr) return false;
            int cols = scaler_maps.begin()->second->values.cols();
            int rows = scaler_maps.begin()->second->values.rows();
            if (rows <= 0 || cols <= 0) return false;
            for (const auto& entry : scaler_maps)
            {
                if (entry.second == nullptr || entry.second->values.rows() != rows || entry.second->values.cols() != cols)
                {
                    logE << "Scaler maps must be non-null and have identical dimensions\n";
                    return false;
                }
            }

            if (rows > 0 && cols > 0)
            {
                scaler_maps.try_emplace(STR_ABS_IC, std::make_shared<Scaler_Map<T_real>>(STR_ABS_IC, rows, cols, false, " "));
                scaler_maps.try_emplace(STR_ABS_CFG, std::make_shared<Scaler_Map<T_real>>(STR_ABS_CFG, rows, cols, false, " "));
                scaler_maps.try_emplace(STR_H_DPC_CFG, std::make_shared<Scaler_Map<T_real>>(STR_H_DPC_CFG, rows, cols, false, " "));
                scaler_maps.try_emplace(STR_V_DPC_CFG, std::make_shared<Scaler_Map<T_real>>(STR_V_DPC_CFG, rows, cols, false, " "));
                scaler_maps.try_emplace(STR_DIA1_DPC_CFG, std::make_shared<Scaler_Map<T_real>>(STR_DIA1_DPC_CFG, rows, cols, false, " "));
                scaler_maps.try_emplace(STR_DIA2_DPC_CFG, std::make_shared<Scaler_Map<T_real>>(STR_DIA2_DPC_CFG, rows, cols, false, " "));

                // CFG_2 - 5
                data_struct::ArrayXXr<T_real>* us_ic_map = nullptr;
                data_struct::ArrayXXr<T_real>* ds_ic_map = nullptr;
                data_struct::ArrayXXr<T_real>* cfg_2_map = nullptr;
                data_struct::ArrayXXr<T_real>* cfg_3_map = nullptr;
                data_struct::ArrayXXr<T_real>* cfg_4_map = nullptr;
                data_struct::ArrayXXr<T_real>* cfg_5_map = nullptr;

                if (scaler_maps.contains(STR_US_IC))
                {
                    us_ic_map = &(scaler_maps.at(STR_US_IC)->values);
                }
                else
                {
                    std::string lower_name = STR_US_IC;
                    std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);
                    if (scaler_maps.contains(lower_name))
                    {
                        us_ic_map = &(scaler_maps.at(lower_name)->values);
                    }
                }

                if (scaler_maps.contains(STR_DS_IC))
                {
                    ds_ic_map = &(scaler_maps.at(STR_DS_IC)->values);
                }
                else
                {
                    std::string lower_name = STR_DS_IC;
                    std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);
                    if (scaler_maps.contains(lower_name))
                    {
                        ds_ic_map = &(scaler_maps.at(lower_name)->values);
                    }
                }

                if (scaler_maps.contains(STR_CFG_2))
                {
                    cfg_2_map = &(scaler_maps.at(STR_CFG_2)->values);
                }
                else
                {
                    std::string lower_name = STR_CFG_2;
                    std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);
                    if (scaler_maps.contains(lower_name))
                    {
                        cfg_2_map = &(scaler_maps.at(lower_name)->values);
                    }
                }

                if (scaler_maps.contains(STR_CFG_3))
                {
                    cfg_3_map = &(scaler_maps.at(STR_CFG_3)->values);
                }
                else
                {
                    std::string lower_name = STR_CFG_3;
                    std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);
                    if (scaler_maps.contains(lower_name))
                    {
                        cfg_3_map = &(scaler_maps.at(lower_name)->values);
                    }
                }

                if (scaler_maps.contains(STR_CFG_4))
                {
                    cfg_4_map = &(scaler_maps.at(STR_CFG_4)->values);
                }
                else
                {
                    std::string lower_name = STR_CFG_4;
                    std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);
                    if (scaler_maps.contains(lower_name))
                    {
                        cfg_4_map = &(scaler_maps.at(lower_name)->values);
                    }
                }

                if (scaler_maps.contains(STR_CFG_5))
                {
                    cfg_5_map = &(scaler_maps.at(STR_CFG_5)->values);
                }
                else
                {
                    std::string lower_name = STR_CFG_5;
                    std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);
                    if (scaler_maps.contains(lower_name))
                    {
                        cfg_5_map = &(scaler_maps.at(lower_name)->values);
                    }
                }

                if (us_ic_map != nullptr && ds_ic_map != nullptr)
                {
                    scaler_maps.at(STR_ABS_IC)->values = (*ds_ic_map) / (*us_ic_map);
                }

                if (us_ic_map != nullptr && cfg_2_map != nullptr && cfg_3_map != nullptr && cfg_4_map != nullptr && cfg_5_map != nullptr)
                {
                    data_struct::ArrayXXr<T_real> t_abs_map;
                    t_abs_map.resize(rows, cols);
                    t_abs_map = (*cfg_2_map) + (*cfg_3_map) + (*cfg_4_map) + (*cfg_5_map);
                    scaler_maps.at(STR_ABS_CFG)->values = t_abs_map / (*us_ic_map);

                    if (t_abs_map.sum() != 0.0)
                    {
                        scaler_maps.at(STR_H_DPC_CFG)->values = ((*cfg_2_map) - (*cfg_3_map) - (*cfg_4_map) + (*cfg_5_map)) / t_abs_map;
                        scaler_maps.at(STR_V_DPC_CFG)->values = ((*cfg_2_map) + (*cfg_3_map) - (*cfg_4_map) - (*cfg_5_map)) / t_abs_map;
                        scaler_maps.at(STR_DIA1_DPC_CFG)->values = ((*cfg_2_map) - (*cfg_4_map)) / t_abs_map;
                        scaler_maps.at(STR_DIA2_DPC_CFG)->values = ((*cfg_3_map) - (*cfg_5_map)) / t_abs_map;
                    }
                }
            }
        
            if (cols > 0 && rows > 0)
            {
                count_3d[0] = scaler_maps.size();

                count_3d[1] = rows;
                count_2d[0] = count_3d[1];
                count_3d[2] = cols;
                count_2d[1] = count_3d[2];


                chunk_3d[0] = 1;
                chunk_3d[1] = count_3d[1];
                chunk_3d[2] = count_3d[2];

                if (false == _open_h5_dataset<T_real>(STR_VALUES, scalers_grp_id, 3, count_3d, chunk_3d, dset_values_id, dataspace_values_id))
                {
                    return false;
                }

                // (A dataset-creation property list was built here and then
                // never used or closed; removed.)

                count_3d[0] = scaler_maps.size();
                count[0] = count_3d[0];

                if (false == _open_h5_dataset(STR_NAMES, filetype, scalers_grp_id, 1, count, count, dset_names_id, dataspace_names_id))
                {
                    return false;
                }

                if (false == _open_h5_dataset(STR_UNITS, filetype, scalers_grp_id, 1, count, count, dset_units_id, dataspace_units_id))
                {
                    return false;
                }

                count_3d[0] = 1;
                count[0] = 1;

                if (!_create_memory_space(2, count_2d, memoryspace_id)) return false;
                bool write_ok = true;
                int idx = 0;
                for (const auto& itr : scaler_maps)
                {
                    offset[0] = idx;
                    offset_3d[0] = idx;
                    idx++;
                    char tmp_char[255] = { 0 };
                    char tmp_char_units[255] = { 0 };
                    std::string out_label, out_beamline;
                    if (data_struct::Scaler_Lookup::inst()->search_pv(itr.second->name, out_label, itr.second->time_normalized, out_beamline))
                    {
                        out_label.copy(tmp_char, 254);
                    }
                    else
                    {
                        itr.second->name.copy(tmp_char, 254);
                    }
                    itr.second->unit.copy(tmp_char_units, 254);
                    H5Sselect_hyperslab(dataspace_names_id, H5S_SELECT_SET, offset, NULL, count, NULL);
                    H5Sselect_hyperslab(dataspace_units_id, H5S_SELECT_SET, offset, NULL, count, NULL);
                    status = H5Dwrite(dset_names_id, memtype, memoryspace_str_id, dataspace_names_id, H5P_DEFAULT, (void*)tmp_char);
                    if (status < 0)
                    {
                        logE << "failed to write " << STR_NAMES << "\n";
                        write_ok = false;
                    }
                    status = H5Dwrite(dset_units_id, memtype, memoryspace_str_id, dataspace_units_id, H5P_DEFAULT, (void*)tmp_char_units);
                    if (status < 0)
                    {
                        logE << "failed to write " << STR_UNITS << "\n";
                        write_ok = false;
                    }
                    H5Sselect_hyperslab(dataspace_values_id, H5S_SELECT_SET, offset_3d, NULL, count_3d, NULL);
                    itr.second->values = itr.second->values.unaryExpr([](T_real v) { return std::isfinite(v) ? v : (T_real)0.0; });
                    status = _write_h5d<T_real>(dset_values_id, memoryspace_id, dataspace_values_id, H5P_DEFAULT, (void*)itr.second->values.data());
                    if (status < 0)
                    {
                        logE << "failed to write " << STR_VALUES << "\n";
                        write_ok = false;
                    }
                }
                if (!write_ok) return false;
            }
        }

        logI << "Done" << "\n";

        return true;
    }
    
    //-----------------------------------------------------------------------------

    // Read one amplifier sensitivity pair (<..>_amp_num / <..>_amp_unit) written by
    // _save_amps. Both datasets are optional: a scan that carried no amp pvs has
    // neither, in which case out_num / out_unit are left as they were and this
    // returns false. Used to round-trip a quantification standard's own amp
    // settings out of an already-analyzed file.
    template<typename T_real>
    bool _load_amp_pair(hid_t file_id,
                        std::stack<std::pair<hid_t, H5_OBJECTS> >& close_map,
                        const std::string& num_path,
                        const std::string& unit_path,
                        T_real& out_num,
                        std::string& out_unit)
    {
        hid_t amp_id = -1;
        bool found = false;

        hsize_t scalar_count[1] = { 1 };
        hid_t scalar_space = H5Screate_simple(1, scalar_count, nullptr);
        if (scalar_space < 0)
        {
            return false;
        }
        close_map.push({ scalar_space, H5O_DATASPACE });

        if (_open_h5_object(amp_id, H5O_DATASET, close_map, num_path, file_id, false, false))
        {
            hid_t amp_space = H5Dget_space(amp_id);
            close_map.push({ amp_space, H5O_DATASPACE });
            if (H5Sget_simple_extent_npoints(amp_space) == 1)
            {
                T_real tmp_num = (T_real)0.0;
                if (_read_h5d<T_real>(amp_id, scalar_space, amp_space, H5P_DEFAULT, (void*)&tmp_num) > -1)
                {
                    out_num = tmp_num;
                    found = true;
                }
            }
        }

        if (_open_h5_object(amp_id, H5O_DATASET, close_map, unit_path, file_id, false, false))
        {
            hid_t amp_space = H5Dget_space(amp_id);
            close_map.push({ amp_space, H5O_DATASPACE });
            if (H5Sget_simple_extent_npoints(amp_space) == 1)
            {
                char tmp_char[256] = { 0 };
                hid_t string_memtype = H5Tcopy(H5T_C_S1);
                H5Tset_size(string_memtype, sizeof(tmp_char) - 1);
                close_map.push({ string_memtype, H5O_DATATYPE });
                if (H5Dread(amp_id, string_memtype, scalar_space, amp_space, H5P_DEFAULT, tmp_char) >= 0)
                {
                    std::string tmp_unit(tmp_char, sizeof(tmp_char) - 1);
                    tmp_unit.erase(std::remove_if(tmp_unit.begin(), tmp_unit.end(), ::isspace), tmp_unit.end());
                    tmp_unit.erase(std::find(tmp_unit.begin(), tmp_unit.end(), '\0'), tmp_unit.end());
                    out_unit = tmp_unit;
                    found = true;
                }
            }
        }

        return found;
    }

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool _save_amps(hid_t scalers_grp_id, T_real us_amp_sens_num_val, std::string us_amp_sens_unit_val, T_real ds_amp_sens_num_val, std::string ds_amp_sens_unit_val)
    {
        Global_Close_Scope close_scope(_global_close_map);

        hid_t dataspace_us_id, dataspace_ds_id, memoryspace_id;
        hid_t dset_us_id, dset_ds_id;
        herr_t status;
        hid_t dset_id, dataspace_id;
        H5Type filetype(H5Tcopy(H5T_FORTRAN_S1));
        H5Type memtype(H5Tcopy(H5T_C_S1));

        char tmp_char[255] = { 0 };
        hsize_t offset[1] = { 0 };
        hsize_t count[1] = { 3 };

        if (!filetype.valid() || H5Tset_size(filetype, 256) < 0 ||
            !memtype.valid() || H5Tset_size(memtype, 255) < 0) return false;
        std::string units;

        T_real trans_us_amp_sens_num_val = translate_back_sens_num<T_real>((int)us_amp_sens_num_val);
        T_real trans_us_amp_sens_unit_val = translate_back_sens_unit<T_real>(us_amp_sens_unit_val);;
        T_real trans_ds_amp_sens_num_val = translate_back_sens_num<T_real>((int)ds_amp_sens_num_val);;
        T_real trans_ds_amp_sens_unit_val = translate_back_sens_unit<T_real>(ds_amp_sens_unit_val);;

        if (false == _open_h5_dataset<T_real>(STR_US_AMP, scalers_grp_id, 1, count, count, dset_us_id, dataspace_us_id))
        {
            return false;
        }
        if (false == _open_h5_dataset<T_real>(STR_DS_AMP, scalers_grp_id, 1, count, count, dset_ds_id, dataspace_ds_id))
        {
            return false;
        }

        count[0] = 1;
        if (!_create_memory_space(1, count, memoryspace_id)) return false;
        H5Sselect_hyperslab(dataspace_us_id, H5S_SELECT_SET, offset, NULL, count, NULL);
        status = _write_h5d<T_real>(dset_us_id, memoryspace_id, dataspace_us_id, H5P_DEFAULT, (void*)&trans_us_amp_sens_num_val);

        offset[0] = 1;
        H5Sselect_hyperslab(dataspace_us_id, H5S_SELECT_SET, offset, NULL, count, NULL);
        status = _write_h5d<T_real>(dset_us_id, memoryspace_id, dataspace_us_id, H5P_DEFAULT, (void*)&trans_us_amp_sens_unit_val);

        offset[0] = 2;
        H5Sselect_hyperslab(dataspace_us_id, H5S_SELECT_SET, offset, NULL, count, NULL);
        status = _write_h5d<T_real>(dset_us_id, memoryspace_id, dataspace_us_id, H5P_DEFAULT, (void*)&us_amp_sens_num_val);


        offset[0] = 0;
        H5Sselect_hyperslab(dataspace_ds_id, H5S_SELECT_SET, offset, NULL, count, NULL);
        status = _write_h5d<T_real>(dset_ds_id, memoryspace_id, dataspace_ds_id, H5P_DEFAULT, (void*)&trans_ds_amp_sens_num_val);

        offset[0] = 1;
        H5Sselect_hyperslab(dataspace_ds_id, H5S_SELECT_SET, offset, NULL, count, NULL);
        status = _write_h5d<T_real>(dset_ds_id, memoryspace_id, dataspace_ds_id, H5P_DEFAULT, (void*)&trans_ds_amp_sens_unit_val);

        offset[0] = 2;
        H5Sselect_hyperslab(dataspace_ds_id, H5S_SELECT_SET, offset, NULL, count, NULL);
        status = _write_h5d<T_real>(dset_ds_id, memoryspace_id, dataspace_ds_id, H5P_DEFAULT, (void*)&ds_amp_sens_num_val);

        offset[0] = 0;
        count[0] = 1;

        if (false == _open_h5_dataset<T_real>(STR_US_AMP_NUM, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        H5Sselect_hyperslab(dataspace_id, H5S_SELECT_SET, offset, NULL, count, NULL);
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&us_amp_sens_num_val);

        if (false == _open_h5_dataset<T_real>(STR_DS_AMP_NUM, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = _write_h5d<T_real>(dset_id, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)&ds_amp_sens_num_val);


        us_amp_sens_unit_val.copy(tmp_char, 254);
        if (false == _open_h5_dataset(STR_US_AMP_UNIT, filetype, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = H5Dwrite(dset_id, memtype, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)tmp_char);
        if (status < 0) return false;

        std::fill(std::begin(tmp_char), std::end(tmp_char), '\0');
        ds_amp_sens_unit_val.copy(tmp_char, 254);
        if (false == _open_h5_dataset(STR_DS_AMP_UNIT, filetype, scalers_grp_id, 1, count, count, dset_id, dataspace_id))
        {
            return false;
        }
        status = H5Dwrite(dset_id, memtype, memoryspace_id, dataspace_id, H5P_DEFAULT, (void*)tmp_char);
        return status >= 0;
    }
    
    //-----------------------------------------------------------------------------

    void _gen_average(std::string full_hdf5_path, std::string dataset_name, hid_t src_analyzed_grp_id, hid_t dst_fit_grp_id, hid_t ocpypl_id, std::vector<hid_t> &hdf5_file_ids, bool avg=true);
    
    void _generate_avg_analysis(hid_t src_maps_grp_id, hid_t dst_maps_grp_id, std::string group_name, hid_t ocpypl_id, std::vector<hid_t> &hdf5_file_ids);
    
    void _generate_avg_integrated_spectra(hid_t src_analyzed_grp_id, hid_t dst_fit_grp_id, std::string group_name, hid_t ocpypl_id, std::vector<hid_t> &hdf5_file_ids);

    void _add_v9_quant(hid_t file_id, hid_t chan_names, hid_t chan_space, int chan_amt, std::string quant_str, std::string new_loc);
    void _add_v9_scalers(hid_t file_id);
    void _add_extra_pvs(hid_t file_id, std::string group_name);

    bool _add_exchange_meta(hid_t file_id, std::string exchange_idx, std::string fits_link, std::string normalize_scaler);

    // Ratio correcting for the quantification standard having run at a different
    // amplifier sensitivity than this dataset, for the ion chamber named by
    // lower_norm_scaler ("ds_ic" / "us_ic"). Both settings are read back out of the
    // file itself. Returns 1.0 when they match, for any other scaler, or when
    // either side was not recorded.
    double _amp_norm_factor(hid_t file_id, const std::string& lower_norm_scaler);


    bool _open_h5_object(hid_t &id, H5_OBJECTS obj, std::stack<std::pair<hid_t, H5_OBJECTS> > &close_map, std::string s1, hid_t id2, bool log_error=true, bool close_on_fail=true);
    bool _open_or_create_group(const std::string name, hid_t parent_id, hid_t& out_id, bool log_error = true, bool close_on_fail = true);
    bool _create_memory_space(int rank, const hsize_t* count, hid_t& out_id);
    bool _open_h5_dataset(const std::string& name, hid_t data_type, hid_t parent_id, int dims_size, const hsize_t* dims, const hsize_t* chunk_dims, hid_t& out_id, hid_t& out_dataspece);

    //-----------------------------------------------------------------------------

    template<typename T_real>
    bool _open_h5_dataset(const std::string& name, hid_t parent_id, int dims_size, const hsize_t* dims, const hsize_t* chunk_dims, hid_t& out_id, hid_t& out_dataspece)
    {
        if (std::is_same<T_real, float>::value)
        {
            return _open_h5_dataset(name, H5T_INTEL_F32, parent_id, dims_size, dims, chunk_dims, out_id, out_dataspece);
        }
        else if (std::is_same<T_real, double>::value)
        {
            return _open_h5_dataset(name, H5T_INTEL_F64, parent_id, dims_size, dims, chunk_dims, out_id, out_dataspece);
        }
        else if (std::is_same<T_real, std::string>::value)
        {
            hid_t filetype = H5Tcopy(H5T_C_S1);
            _global_close_map.push({ filetype, H5O_DATATYPE });
            H5Tset_size(filetype, 256);
            return _open_h5_dataset(name, filetype, parent_id, dims_size, dims, chunk_dims, out_id, out_dataspece);
        }
        return false;
    }

    //-----------------------------------------------------------------------------

    void _close_h5_objects(std::stack<std::pair<hid_t, H5_OBJECTS> > &close_map);

    //-----------------------------------------------------------------------------

    template<typename T_real>
    herr_t _read_h5d(hid_t dset_id, hid_t mem_space_id, hid_t file_space_id, hid_t plist_id, void* buf)
    {
        if (std::is_same<T_real, float>::value)
        {
            return H5Dread(dset_id, H5T_NATIVE_FLOAT, mem_space_id, file_space_id, plist_id, buf);
        }
        else if (std::is_same<T_real, double>::value)
        {
            return H5Dread(dset_id, H5T_NATIVE_DOUBLE, mem_space_id, file_space_id, plist_id, buf);
        }
        return -1;
    }
    
    //-----------------------------------------------------------------------------

    template<typename T_real>
    herr_t _write_h5d(hid_t dset_id, hid_t mem_space_id, hid_t file_space_id, hid_t plist_id, const void* buf)
    {
        if (std::is_same<T_real, float>::value)
        {
            return H5Dwrite(dset_id, H5T_NATIVE_FLOAT, mem_space_id, file_space_id, plist_id, buf);
        }
        else if (std::is_same<T_real, double>::value)
        {
            return H5Dwrite(dset_id, H5T_NATIVE_DOUBLE, mem_space_id, file_space_id, plist_id, buf);
        }
        return -1;
    }

    //-----------------------------------------------------------------------------

    hid_t _cur_file_id;
    std::string _cur_filename;
    /// --force-new-file : see set_always_force_new_file()
    bool _always_force_new_file = false;
    std::stack<std::pair<hid_t, H5_OBJECTS> > _global_close_map;

};


}// end namespace file
}// end namespace io

#endif // HDF5_IO_H
