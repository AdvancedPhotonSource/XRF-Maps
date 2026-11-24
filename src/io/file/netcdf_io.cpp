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


#include "netcdf_io.h"

#include <iostream>
#include <memory>
#include <string>

#include <chrono>
#include <cmath>
#include <ctime>
#include <limits>
#include <thread>

namespace io
{
namespace file
{

namespace
{

// Holds a netCDF file id so it is always closed, even if a read callback
// throws before we reach the end of the load.
struct NetCDF_File
{
    int id;

    NetCDF_File() : id(-1) {}

    ~NetCDF_File() { close(); }

    NetCDF_File(const NetCDF_File&) = delete;
    NetCDF_File& operator=(const NetCDF_File&) = delete;

    int open(const std::string& path)
    {
        int tmp_id = -1;
        int retval = nc_open(path.c_str(), NC_NOWRITE, &tmp_id);
        if (retval == 0)
        {
            id = tmp_id;
        }
        return retval;
    }

    int close()
    {
        int retval = 0;
        if (id > -1)
        {
            retval = nc_close(id);
            id = -1;
        }
        return retval;
    }
};

} // namespace

template<typename T_real>
std::mutex NetCDF_IO<T_real>::_mutex;

template<typename T_real>
NetCDF_IO<T_real>* NetCDF_IO<T_real>::_this_inst(nullptr);


#define ELAPSED_REALTIME_OFFSET 32
#define ELAPSED_LIVETIME_OFFSET 34
#define INPUT_COUNTS_OFFSET 36
#define OUTPUT_COUNTS_OFFSET 38

#define MAX_NUM_SUPPORTED_DETECOTRS_PER_COL 4

//-----------------------------------------------------------------------------

template<typename T_real>
NetCDF_IO<T_real>::NetCDF_IO()
{

}

//-----------------------------------------------------------------------------

template<typename T_real>
NetCDF_IO<T_real>* NetCDF_IO<T_real>::inst()
{
    std::lock_guard<std::mutex> lock(_mutex);

    if (_this_inst == nullptr)
    {
        _this_inst = new NetCDF_IO();
    }
    return _this_inst;
}

//-----------------------------------------------------------------------------

template<typename T_real>
size_t NetCDF_IO<T_real>::_load_spectra(E_load_type ltype,
                                const std::string& path,
                                size_t detector,
                                data_struct::Spectra_Line<T_real>* spec_line,
                                size_t line_size,
                                data_struct::Spectra<T_real>* spectra,
                                size_t cur_row,
                                size_t max_rows,
                                data_struct::IO_Callback_Func_Def<T_real> *callback_fun,
                                void* user_data)
{
    std::lock_guard<std::mutex> lock(_mutex);

    if ((ltype == E_load_type::LINE && spec_line == nullptr) ||
        (ltype == E_load_type::INTEGRATED && spectra == nullptr) ||
        (ltype == E_load_type::CALLBACKF && callback_fun == nullptr))
    {
        logE << "Invalid output passed while loading " << path << "\n";
        return 0;
    }
    if (detector >= MAX_NUM_SUPPORTED_DETECOTRS_PER_COL * 2)
    {
        logE << "Unsupported detector " << detector << " while loading " << path << "\n";
        return 0;
    }

    size_t header_size = 256;
    NetCDF_File nc_file;
    int varid = 0, retval = 0;
    size_t start[] = {0, 0, 0};
    size_t count[] = {1, 1, 1047808};
    ptrdiff_t stride[] = {1, 1, 1};
    size_t spectra_size = 0;
    nc_type rh_type;
    int rh_ndims = 0;
    int  rh_dimids[NC_MAX_VAR_DIMS] = {0};
    int rh_natts = 0;
    T_real elapsed_livetime = 0.;
    T_real elapsed_realtime = 0.;
    T_real input_counts = 0.;
    T_real output_counts = 0.;
    T_real sum_elapsed_livetime = 0.;
    T_real sum_elapsed_realtime = 0.;
    T_real sum_input_counts = 0.;
    T_real sum_output_counts = 0.;
    size_t cols_before_inc = 124; // default is 124 but read in also
    std::unique_ptr<data_struct::Spectra<T_real>> callback_spectra;

    size_t dim2size[NC_MAX_VAR_DIMS] = {0};

    if( (retval = nc_file.open(path)) != 0)
    {
        logE<<path<<" :: "<< nc_strerror(retval)<<"\n";
        return 0;
    }


    if( (retval = nc_inq_varid(nc_file.id, "array_data", &varid)) != 0)
    {
        logE<< path << " :: " << nc_strerror(retval)<<"\n";
        return 0;
    }

    if( (retval = nc_inq_var (nc_file.id, varid, nullptr, &rh_type, &rh_ndims, rh_dimids, &rh_natts) ) != 0)
    {
        logE<< path << " :: " << nc_strerror(retval)<<"\n";
        return 0;
    }
    if (rh_ndims != 3)
    {
        logE << path << " :: array_data must have exactly 3 dimensions, found " << rh_ndims << "\n";
        return 0;
    }

    for (int i=0; i <  rh_ndims; i++)
    {
        if( (retval = nc_inq_dimlen(nc_file.id, rh_dimids[i], &dim2size[i]) ) != 0)
        {
            logE<< path << " :: " << nc_strerror(retval)<<"\n";
            return 0;
        }
    }
    if (dim2size[0] == 0 || dim2size[1] == 0 || dim2size[2] < count[2])
    {
        logE << path << " :: array_data dimensions are too small\n";
        return 0;
    }

    if (detector > 3)
    {
        if (dim2size[1] != 2)
        {
            logE << "NetCDF dims: [" << dim2size[0] <<"]["<< dim2size[1] <<"]["<< dim2size[2] <<"] needs to be [x][2][x] for detector "<<detector<<" " << path << "\n";
            return (size_t)-1;
        }
        start[1] = 1;
    }

    size_t col_idx = 0;

    size_t idx_detector = detector;
    if (detector > 3)
    {
        idx_detector -= MAX_NUM_SUPPORTED_DETECOTRS_PER_COL; // 4,5,6,7 = 0,1,2,3
    }

    size_t spec_cntr = 0;
    if (ltype == E_load_type::LINE)
    {
        spec_cntr = spec_line->size();
    }
    else if (ltype == E_load_type::INTEGRATED || ltype == E_load_type::CALLBACKF)
    {
        spec_cntr = line_size;
    }

    if(spec_cntr < 2)
    {
        logW<<"Need to load at least 2 spectra\n";
        return -1;
    }

    for(size_t m0 = 0; m0 < dim2size[0]; m0++)
    {
        start[0] = m0;
        //read header
        if( (retval = _nc_get_vars_real(nc_file.id, varid, start, count, stride, &_data_in[0][0][0]) ) != 0)
        {
            logE<< nc_strerror(retval)<<"\n";
            return col_idx;
        }

        if (_data_in[0][0][0] != 21930 || _data_in[0][0][1] != -21931)
        {
            logE<<"NetCDF header [0][0][0]  not found! Stopping load : "<<path<<"\n";
            return col_idx;
        }

        size_t d_idx = 12;
        if (detector > 3)
        {
            d_idx += 2 * (detector-4);
        }
        else
        {
            d_idx += 2 * detector;
        }
        
        size_t dset_det = size_t(_data_in[0][0][d_idx]);
        if (dset_det != detector)
        {
            logE << "detector not found! "<< dset_det <<" != "<<detector<<" Stopping load : " << path << "\n";
            return (size_t)-1;
        }

        const T_real raw_header_size = _data_in[0][0][2];
        const T_real raw_cols_before_inc = _data_in[0][0][8];
        const T_real raw_spectra_size = _data_in[0][0][20];
        if (!std::isfinite(raw_header_size) || !std::isfinite(raw_cols_before_inc) ||
            !std::isfinite(raw_spectra_size) || raw_header_size < 64 ||
            raw_cols_before_inc < 0 || raw_spectra_size <= 0 ||
            raw_header_size > static_cast<T_real>(count[2]) ||
            raw_cols_before_inc > static_cast<T_real>(count[2]) ||
            raw_spectra_size > static_cast<T_real>(count[2]))
        {
            logE << "Invalid NetCDF record sizes in " << path << "\n";
            return col_idx;
        }
        header_size = static_cast<size_t>(raw_header_size);
        cols_before_inc = static_cast<size_t>(raw_cols_before_inc);
        spectra_size = static_cast<size_t>(raw_spectra_size);

        if ((ltype == E_load_type::INTEGRATED && static_cast<size_t>(spectra->size()) < spectra_size) ||
            spectra_size > (count[2] - header_size) / MAX_NUM_SUPPORTED_DETECOTRS_PER_COL)
        {
            logE << "NetCDF spectrum size exceeds allocated storage in " << path << "\n";
            return col_idx;
        }

        //size_t inc_size = ((header_size + (spectra_size * idx_detector)) + (spectra_size * (MAX_NUM_SUPPORTED_DETECOTRS_PER_COL - idx_detector)) );
        size_t inc_size = header_size + (spectra_size * MAX_NUM_SUPPORTED_DETECOTRS_PER_COL);
        if (inc_size == 0 || cols_before_inc > (count[2] - header_size) / inc_size)
        {
            logE << "NetCDF column count exceeds the input buffer in " << path << "\n";
            return col_idx;
        }
        for(size_t m1 = 0; m1 < cols_before_inc; m1++)
        {
            if(ltype == E_load_type::LINE)
            {
                if (col_idx >= spec_line->size())
                {
                    return col_idx;
                }
            }
            size_t l = header_size +  (m1 * inc_size);
            const size_t spectrum_start = l + header_size + (spectra_size * idx_detector);
            const size_t spectrum_end = spectrum_start + spectra_size;
            if(spectrum_end > count[2])
            {
                logW << "NetCDF record exceeds loaded data in " << path << "\n";
                return col_idx;
            }
            if (ltype == E_load_type::LINE)
            {
                (*spec_line)[col_idx].resize(spectra_size); // should be renames to resize
            }
            else if (ltype == E_load_type::CALLBACKF)
            {
                callback_spectra.reset(new data_struct::Spectra<T_real>(spectra_size));
            }

            if (_data_in[0][0][l] != 13260 || _data_in[0][0][l+1] != -13261)
            {
                if(col_idx < spec_cntr -2)
                {
                    logE<<"NetCDF sub header not found! Stopping load at Col: "<<col_idx<<" path :"<<path<<"\n";
                    return col_idx;
                }
                //last two may not be filled with data
                //TODO: send end of row stream_block down pipeline
                return col_idx;
            }

            
            int i1 = static_cast<int>(_data_in[0][0][l+ELAPSED_LIVETIME_OFFSET+(idx_detector*8)]);
            int i2 = static_cast<int>(_data_in[0][0][l+ELAPSED_LIVETIME_OFFSET+(idx_detector*8)+1]);
            i1 = (0x0000ffff & i1);
            i2 = (i2 << 16) & 0xffff0000;
            int ii = i1 | i2;
            T_real tmp_f_val = static_cast<T_real>(ii);
            elapsed_livetime = tmp_f_val * 320e-9f; // need to multiply by this value becuase of the way it is saved
            if (ltype == E_load_type::LINE)
            {
                if (elapsed_livetime == 0)
                {
                    if (col_idx > 0 && col_idx < spec_cntr - 2) // copy the previous value
                    {
                        logW << "Reading in elapsed lifetime for Col:" << col_idx << " is 0. Setting it to " << col_idx - 1 << ". path :" << path << "\n";
                        elapsed_livetime = (*spec_line)[col_idx - 1].elapsed_livetime();
                    }
                    else if (col_idx < spec_cntr - 2) // usually the last two are missing which spams the log ouput.
                    {
                        logW << "Reading in elapsed lifetime for Col:" << col_idx << " is 0. Setting it to 1.0. path :" << path << "\n";
                        elapsed_livetime = 1.0;
                    }
                }
                else
                {
                    (*spec_line)[col_idx].elapsed_livetime(elapsed_livetime);
                }
            }
            else if (ltype == E_load_type::INTEGRATED)
            {
                sum_elapsed_livetime += elapsed_livetime; 
            }
            else if(ltype == E_load_type::CALLBACKF && callback_spectra != nullptr)
            {
                callback_spectra->elapsed_livetime(elapsed_livetime);
            }

            i1 = static_cast<int>(_data_in[0][0][l+ELAPSED_REALTIME_OFFSET+(idx_detector*8)]);
            i2 = static_cast<int>(_data_in[0][0][l+ELAPSED_REALTIME_OFFSET+(idx_detector*8)+1]);
            i1 = (0x0000ffff & i1);
            i2 = (i2 << 16) & 0xffff0000;
            ii = i1 | i2;
            tmp_f_val = static_cast<T_real>(ii);
            elapsed_realtime = tmp_f_val * 320e-9f; // need to multiply by this value becuase of the way it is saved
            if (ltype == E_load_type::LINE)
            {
                if (elapsed_realtime == 0)
                {
                    if (col_idx > 0 && col_idx < spec_cntr - 2) // copy the previous value
                    {
                        logW << "Reading in elapsed realtime for Col:" << col_idx << " is 0. Setting it to " << col_idx - 1 << ". path :" << path << "\n";
                        elapsed_realtime = (*spec_line)[col_idx - 1].elapsed_realtime();
                    }
                    else if (col_idx < spec_cntr - 2) // usually the last two are missing which spams the log ouput.
                    {
                        logW << "Reading in elapsed realtime for Col:" << col_idx << " is 0. Setting it to 1.0. path :" << path << "\n";
                        elapsed_realtime = 1.0;
                    }
                }
                else
                {
                    (*spec_line)[col_idx].elapsed_realtime(elapsed_realtime);
                }
            }
            else if (ltype == E_load_type::INTEGRATED)
            {
                sum_elapsed_realtime += elapsed_realtime;
            }
            else if(ltype == E_load_type::CALLBACKF && callback_spectra != nullptr)
            {
                callback_spectra->elapsed_realtime(elapsed_realtime);
            }

            i1 = static_cast<int>(_data_in[0][0][l+INPUT_COUNTS_OFFSET+(idx_detector*8)]);
            i2 = static_cast<int>(_data_in[0][0][l+INPUT_COUNTS_OFFSET+(idx_detector*8)+1]);
            i1 = (0x0000ffff & i1);
            i2 = (i2 << 16) & 0xffff0000;
            ii = i1 | i2;
            tmp_f_val = static_cast<T_real>(ii);
            if(elapsed_livetime > 0.0)
            {
                input_counts = tmp_f_val / elapsed_livetime;
            }
            if (ltype == E_load_type::LINE)
            {
                if (input_counts == 0)
                {
                    if (col_idx > 0 && col_idx < spec_cntr - 2) // copy the previous value
                    {
                        logW << "Reading in elapsed input_counts for Col:" << col_idx << " is 0. Setting it to " << col_idx - 1 << ". path :" << path << "\n";
                        input_counts = (*spec_line)[col_idx - 1].input_counts();
                    }
                    else if (col_idx < spec_cntr - 2) // usually the last two are missing which spams the log ouput.
                    {
                        logW << "Reading in elapsed input_counts for Col:" << col_idx << " is 0. Setting it to 1.0. path :" << path << "\n";
                        input_counts = 1.0;
                    }
                }
                else
                {
                    (*spec_line)[col_idx].input_counts(input_counts);
                }
            }
            else if (ltype == E_load_type::INTEGRATED)
            {
                sum_input_counts += input_counts;
            }
            else if(ltype == E_load_type::CALLBACKF && callback_fun != nullptr)
            {
                callback_spectra->input_counts(input_counts);
            }


            i1 = static_cast<int>(_data_in[0][0][l+OUTPUT_COUNTS_OFFSET+(idx_detector*8)]);
            i2 = static_cast<int>(_data_in[0][0][l+OUTPUT_COUNTS_OFFSET+(idx_detector*8)+1]);
            i1 = (0x0000ffff & i1);
            i2 = (i2 << 16) & 0xffff0000;
            ii = i1 | i2;
            tmp_f_val = static_cast<T_real>(ii);
            if(elapsed_realtime > 0.0)
            {
                output_counts = tmp_f_val / elapsed_realtime;
            }
            if (ltype == E_load_type::LINE)
            {
                if (output_counts == 0)
                {
                    if (col_idx > 0 && col_idx < spec_cntr - 2) // copy the previous value
                    {
                        logW << "Reading in elapsed output_counts for Col:" << col_idx << " is 0. Setting it to " << col_idx - 1 << ". path :" << path << "\n";
                        output_counts = (*spec_line)[col_idx - 1].output_counts();
                    }
                    else if (col_idx < spec_cntr - 2) // usually the last two are missing which spams the log ouput.
                    {
                        logW << "Reading in elapsed output_counts for Col:" << col_idx << " is 0. Setting it to 1.0. path :" << path << "\n";
                        output_counts = 1.0;
                    }
                }
                else
                {
                    (*spec_line)[col_idx].output_counts(output_counts);
                }
            }
            else if(ltype == E_load_type::INTEGRATED)
            {
                sum_output_counts += output_counts;
            }
            else if(ltype == E_load_type::CALLBACKF && callback_fun != nullptr)
            {
                callback_spectra->output_counts(output_counts);
            }

            l = spectrum_start;
            if (ltype == E_load_type::LINE)
            {
                // recalculate elapsed lifetime
                (*spec_line)[col_idx].recalc_elapsed_livetime();
                for (size_t k = 0; k < spectra_size; k++)
                {
                    (*spec_line)[col_idx][k] = _data_in[0][0][l+k];
                }
            }
            else if (ltype == E_load_type::INTEGRATED)
            {
                for (size_t k = 0; k < spectra_size; k++)
                {
                    (*spectra)(k) += _data_in[0][0][l+k];
                }
            }
            else if(ltype == E_load_type::CALLBACKF && callback_fun != nullptr)
            {
                callback_spectra->recalc_elapsed_livetime();
                for (size_t k = 0; k < spectra_size; k++)
                {
                    (*callback_spectra)[k] = _data_in[0][0][l+k];
                }
                // the callback takes ownership of the spectra
                (*callback_fun)(cur_row, col_idx, max_rows, line_size, detector, callback_spectra.release(), user_data);
            }
            col_idx ++;
        }
    }

    if (ltype == E_load_type::INTEGRATED)
    {
        spectra->elapsed_livetime(spectra->elapsed_livetime() + sum_elapsed_livetime);
        spectra->elapsed_realtime(spectra->elapsed_realtime() + sum_elapsed_realtime);
        spectra->input_counts(spectra->input_counts() + sum_input_counts);
        spectra->output_counts(spectra->output_counts() + sum_output_counts);
    }

    if ((retval = nc_file.close()))
    {
        logE<<" path :"<<path<<" : "<< nc_strerror(retval)<<"\n";
        return col_idx;
    }
    return col_idx;
}

//-----------------------------------------------------------------------------

template<typename T_real>
size_t NetCDF_IO<T_real>::load_spectra_line(const std::string& path, size_t detector, data_struct::Spectra_Line<T_real>* spec_line)
{
   
    return _load_spectra(E_load_type::LINE, path, detector, spec_line, (size_t)-1, nullptr, 0, 0, nullptr, nullptr);

}

//-----------------------------------------------------------------------------

template<typename T_real>
size_t NetCDF_IO<T_real>::load_spectra_line_integrated(const std::string& path, size_t detector, size_t line_size, data_struct::Spectra<T_real>* spectra)
{
    return _load_spectra(E_load_type::INTEGRATED, path, detector, nullptr, line_size, spectra, 0, 0, nullptr, nullptr);
}

//-----------------------------------------------------------------------------

template<typename T_real>
bool NetCDF_IO<T_real>::load_spectra_line_with_callback(const std::string& path,
												const std::vector<size_t>& detector_num_arr,
                                                int row,
                                                size_t max_rows,
                                                size_t max_cols,
                                                data_struct::IO_Callback_Func_Def<T_real> callback_fun,
                               [[maybe_unused]] void* user_data)
{
    bool val = true;
    for (auto &detector : detector_num_arr)
    {
        size_t loaded_cols =  _load_spectra(E_load_type::CALLBACKF, path, detector, nullptr, max_cols, nullptr, row, max_rows, &callback_fun, user_data);
        if (loaded_cols == 0)
        {
            val = false;
        }
    }
    return val;
}

//-----------------------------------------------------------------------------
 
template<typename T_real>
size_t NetCDF_IO<T_real>::load_scalers_line(const std::string& path, std::string tag, size_t row, data_struct::Scan_Info<T_real>* scan_info, data_struct::Params_Override<T_real> * params_override)
{
    std::lock_guard<std::mutex> lock(_mutex);

    NetCDF_File nc_file;
    int varid = 0, retval = 0;
    size_t start[] = {0, 0, 0};
    size_t count[] = {1, 1, 1};
    ptrdiff_t stride[] = {1, 1, 1};
    std::unique_ptr<T_real[]> data_in;
    size_t dim2size[NC_MAX_VAR_DIMS] = {0};
    nc_type rh_type;
    int rh_ndims = 0;
    int  rh_dimids[NC_MAX_VAR_DIMS] = {0};
    int rh_natts = 0;

    if(scan_info == nullptr)
    {
        logW<<"Scan info is null. Stopping load : "<<path<<"\n";
        return 0;
    }

    // check if we have allocated enough memory for this row
    if(scan_info->scaler_maps.size() > 0)
    {
        if (scan_info->scaler_maps.begin()->second == nullptr)
        {
            logW << "Scaler map is null. Can not load data.\n";
            return 0;
        }
        if(scan_info->scaler_maps.begin()->second->values.rows() <= row)
        {
            logW<<"Trying to load row "<<row<<" but master file says max num of rows = "<<scan_info->scaler_maps.begin()->second->values.rows()<<". Skipping this data\n";
            return 0;
        }
    }
    else
    {
        logW<<"Scaler maps size is 0. Can not load data.\n";
        return 0;
    }

    if( (retval = nc_file.open(path)) != 0)
    {
        logE<<path<<" :: "<< nc_strerror(retval)<<"\n";
        return 0;
    }

    if( (retval = nc_inq_varid(nc_file.id, "array_data", &varid)) != 0)
    {
        logE<< path << " :: " << nc_strerror(retval)<<"\n";
        return 0;
    }

    if( (retval = nc_inq_var (nc_file.id, varid, nullptr, &rh_type, &rh_ndims, rh_dimids, &rh_natts) ) != 0)
    {
        logE<< path << " :: " << nc_strerror(retval)<<"\n";
        return 0;
    }
    if (rh_ndims != 3)
    {
        logE << path << " :: array_data must have exactly 3 dimensions, found " << rh_ndims << "\n";
        return 0;
    }

    for (int i=0; i <  rh_ndims; i++)
    {
        if( (retval = nc_inq_dimlen(nc_file.id, rh_dimids[i], &dim2size[i]) ) != 0)
        {
            logE<< path << " :: " << nc_strerror(retval)<<"\n";
            return 0;
        }
    }

    if (dim2size[0] == 0 || dim2size[1] == 0 || dim2size[2] == 0 ||
        dim2size[0] > static_cast<size_t>(std::numeric_limits<std::streamsize>::max() / sizeof(T_real)))
    {
        logE << path << " :: Invalid scaler dimensions\n";
        return 0;
    }


    count[0] = dim2size[0]; // num cols
    count[2] = 1;
    data_in.reset(new T_real[dim2size[0]]);

    //count[2] = dim2size[2]; // num scalers
    //data_in = new T_real[dim2size[0] * dim2size[1] * dim2size[2]];

    for(size_t i=0; i < dim2size[2]; i++)
    {
        start[2] = i;
        if( (retval = _nc_get_vars_real(nc_file.id, varid, start, count, stride, data_in.get()) ) != 0)
        {
            logE<< path << " :: " << nc_strerror(retval)<<"\n";
            return 0;
        }
        std::string search_name = tag+std::to_string(i);
        for(auto& sitr : scan_info->scaler_maps)
        {
            if (sitr.second == nullptr)
            {
                logW << "Skipping null scaler map while loading " << path << "\n";
                continue;
            }
            if(sitr.second->unit == search_name)
            {
                if (row >= static_cast<size_t>(sitr.second->values.rows()) ||
                    dim2size[0] > static_cast<size_t>(sitr.second->values.cols()))
                {
                    logE << "Scaler output storage is too small for " << path << "\n";
                    return 0;
                }
                T_real multiplier = (T_real)1.0;
                if(params_override != nullptr)
                {
                    if(params_override->scaling_factors.contains(sitr.first))
                    {
                        multiplier = params_override->scaling_factors.at(sitr.first);
                    }
                }
                for(size_t j=0; j < dim2size[0]; j++)
                {
                    sitr.second->values(row,j) = data_in[j] * multiplier;
                }
                break;
            }
        }
    }

    if ((retval = nc_file.close()))
    {
        logE<<" path :"<<path<<" : "<< nc_strerror(retval)<<"\n";
    }
    return count[0];
}

//-----------------------------------------------------------------------------

TEMPLATE_CLASS_DLL_EXPORT NetCDF_IO<float>;
TEMPLATE_CLASS_DLL_EXPORT NetCDF_IO<double>;

} //end namespace file
}// end namespace io
