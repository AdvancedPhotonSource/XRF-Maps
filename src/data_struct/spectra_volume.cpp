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



#include "spectra_volume.h"

#include <algorithm>

namespace data_struct
{

// ----------------------------------------------------------------------------

template<typename T_real>
Spectra_Volume<T_real>::Spectra_Volume()
{

}

// ----------------------------------------------------------------------------

template<typename T_real>
Spectra_Volume<T_real>::~Spectra_Volume()
{

}

// ----------------------------------------------------------------------------

template<typename T_real>
void Spectra_Volume<T_real>::resize_and_zero(size_t rows, size_t cols, size_t samples)
{

    _data_vol.resize(rows);
    for(size_t i=0; i<_data_vol.size(); i++)
    {
        _data_vol[i].resize_and_zero(cols, samples);
    }

}

// ----------------------------------------------------------------------------

template<typename T_real>
void Spectra_Volume<T_real>::resize_samples(size_t samples)
{
    for(size_t i=0; i<_data_vol.size(); i++)
    {
        _data_vol[i].resize_samples(samples);
    }
}

// ----------------------------------------------------------------------------

template<typename T_real>
Spectra<T_real> Spectra_Volume<T_real>::integrate()
{

    if(_data_vol.size() > 0 && _data_vol[0].size() > 0)
    {
        Spectra<T_real> i_spectra(_data_vol[0][0].size());
        
        T_real elt = 0.0;
        T_real ert = 0.0;
        T_real in_cnt = 0.0;
        T_real out_cnt = 0.0;
        for(size_t i = 0; i < _data_vol.size(); i++)
        {
            // Bound by this row's own length. A ragged volume is reachable through the
            // public alloc_row_size(), and bounding by row 0 read past the end of any
            // shorter row.
            for(size_t j = 0; j < _data_vol[i].size(); j++)
            {
                i_spectra += _data_vol[i][j];
                elt += _data_vol[i][j].elapsed_livetime();
                ert += _data_vol[i][j].elapsed_realtime();
                in_cnt += _data_vol[i][j].input_counts();
                out_cnt += _data_vol[i][j].output_counts();
            }
        }

        i_spectra.elapsed_livetime(elt);
        i_spectra.elapsed_realtime(ert);
        i_spectra.input_counts(in_cnt);
        i_spectra.output_counts(out_cnt);

        i_spectra.recalc_elapsed_livetime();

        return i_spectra;
    }
    else
    {
        Spectra<T_real> i_spectra(0);
        return i_spectra;
    }
}

// ----------------------------------------------------------------------------

template<typename T_real>
bool Spectra_Volume<T_real>::integrate_polar(Spectra<T_real> &lhs, Spectra<T_real> &rhs)
{

    if(_data_vol.size() > 0 && _data_vol[0].size() > 0)
    {
        // setZero, not resize: Eigen's resize() leaves the storage uninitialized when the
        // length changes, so a default-constructed (size 0) output - the natural thing for
        // a caller to pass - would be accumulated into from garbage. resize() also leaves
        // a same-sized buffer untouched, which silently doubled the result on a second call.
        lhs.setZero(_data_vol[0][0].size());
        rhs.setZero(_data_vol[0][0].size());

        T_real lhs_elt = 0.0;
        T_real lhs_ert = 0.0;
        T_real lhs_in_cnt = 0.0;
        T_real lhs_out_cnt = 0.0;

        T_real rhs_elt = 0.0;
        T_real rhs_ert = 0.0;
        T_real rhs_in_cnt = 0.0;
        T_real rhs_out_cnt = 0.0;
        bool lhs_now = true;
        for(size_t i = 0; i < _data_vol.size(); i++)
        {
            // Bound by this row's own length; see integrate() above.
            for(size_t j = 0; j < _data_vol[i].size(); j++)
            {
                if(lhs_now)
                {
                    lhs += _data_vol[i][j];
                    lhs_elt += _data_vol[i][j].elapsed_livetime();
                    lhs_ert += _data_vol[i][j].elapsed_realtime();
                    lhs_in_cnt += _data_vol[i][j].input_counts();
                    lhs_out_cnt += _data_vol[i][j].output_counts();
                }
                else
                {
                    rhs += _data_vol[i][j];
                    rhs_elt += _data_vol[i][j].elapsed_livetime();
                    rhs_ert += _data_vol[i][j].elapsed_realtime();
                    rhs_in_cnt += _data_vol[i][j].input_counts();
                    rhs_out_cnt += _data_vol[i][j].output_counts();
                }
            }
            lhs_now = !lhs_now;
        }

        lhs.elapsed_livetime(lhs_elt);
        lhs.elapsed_realtime(lhs_ert);
        lhs.input_counts(lhs_in_cnt);
        lhs.output_counts(lhs_out_cnt);

        rhs.elapsed_livetime(rhs_elt);
        rhs.elapsed_realtime(rhs_ert);
        rhs.input_counts(rhs_in_cnt);
        rhs.output_counts(rhs_out_cnt);

        lhs.recalc_elapsed_livetime();
        rhs.recalc_elapsed_livetime();
        return true;
    }
    return false;
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Spectra_Volume<T_real>::recalc_elapsed_livetime()
{

    for(size_t i=0; i<_data_vol.size(); i++)
    {
        _data_vol[i].recalc_elapsed_livetime();
    }

}

// ----------------------------------------------------------------------------

template<typename T_real>
void Spectra_Volume<T_real>::set_nan_to_near_zero()
{
    for(size_t i=0; i<_data_vol.size(); i++)
    {
        _data_vol[i].set_nan_to_near_zero();
    }
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Spectra_Volume<T_real>::generate_scaler_maps(Scan_Info<T_real> &scan_info)
{
    const size_t rows = _data_vol.size();
    const size_t cols = rows > 0 ? _data_vol[0].size() : 0;

    scan_info.initialize_scaler_map_with_dims(STR_ELT, rows, cols, false, "seconds");
    scan_info.initialize_scaler_map_with_dims(STR_ERT, rows, cols, false, "seconds");
    scan_info.initialize_scaler_map_with_dims(STR_ICR, rows, cols, false, "cts/s");
    scan_info.initialize_scaler_map_with_dims(STR_OCR, rows, cols, false, "cts/s");
    scan_info.initialize_scaler_map_with_dims(STR_DEAD_TIME, rows, cols, false, "%");

    // initialize_scaler_map_with_dims is first-one-wins, so a map left over from an
    // earlier, smaller scan keeps its old dimensions. The loop below then writes
    // values(i,j) for every pixel of this volume with no bounds check (Eigen's asserts
    // are compiled out under NDEBUG) and would run off the end. These five maps are
    // owned and fully rewritten here, so resizing them is safe.
    for (const std::string& scaler_name : {STR_ELT, STR_ERT, STR_ICR, STR_OCR, STR_DEAD_TIME})
    {
        auto& map_ptr = scan_info.scaler_maps[scaler_name];
        if (map_ptr != nullptr
            && (map_ptr->values.rows() != (Eigen::Index)rows || map_ptr->values.cols() != (Eigen::Index)cols))
        {
            map_ptr->values.setZero(rows, cols);
        }
    }

    for (size_t i = 0; i < _data_vol.size(); i++)
    {
        // Bound by this row's own length, as integrate() does. `cols` comes from row 0,
        // so a ragged volume (reachable via the public alloc_row_size()) would read past
        // the end of any shorter row. Columns a short row does not have keep the zero the
        // map was initialised with.
        const size_t row_cols = std::min(cols, _data_vol[i].size());
        for (size_t j = 0; j < row_cols; j++)
        {
            scan_info.scaler_maps[STR_ELT]->values(i, j) = _data_vol[i][j].elapsed_livetime();
            scan_info.scaler_maps[STR_ERT]->values(i, j) = _data_vol[i][j].elapsed_realtime();
            scan_info.scaler_maps[STR_ICR]->values(i, j) = _data_vol[i][j].input_counts();
            scan_info.scaler_maps[STR_OCR]->values(i, j) = _data_vol[i][j].output_counts();
            scan_info.scaler_maps[STR_DEAD_TIME]->values(i, j) = (1.0 - (scan_info.scaler_maps[STR_OCR]->values(i, j) / scan_info.scaler_maps[STR_ICR]->values(i, j))) * 100.0;
        }
    }

}

// ----------------------------------------------------------------------------

template<typename T_real>
void Spectra_Volume<T_real>::correct_snake_scan(Scan_Info<T_real> &scan_info)
{

    auto max_cols = scan_info.meta_info.x_axis.cols();
    // start at second row
    for(int r = 1; r < scan_info.meta_info.y_axis.rows(); r++)
    {
        float diff_left = std::abs(scan_info.meta_info.x_axis(r-1, 0) - scan_info.meta_info.x_axis(r, 0));
        float diff_right = std::abs(scan_info.meta_info.x_axis(r-1, 0) - scan_info.meta_info.x_axis(r, max_cols - 1));
        if(diff_left > diff_right)
        {
            
            for(int c=0, n = max_cols -1; c< n; c++, n--)
            {
                if(c != n)
                {
                    Spectra tmp_spec = (*this)[r][c];
                    (*this)[r][c] = (*this)[r][n];
                    (*this)[r][n] = tmp_spec;

                    auto tmp_val = scan_info.meta_info.x_axis(r, c);
                    scan_info.meta_info.x_axis(r, c) = scan_info.meta_info.x_axis(r, n);
                    scan_info.meta_info.x_axis(r, n) = tmp_val;
                }
            }
        }
    }
}

// ----------------------------------------------------------------------------

TEMPLATE_CLASS_DLL_EXPORT Spectra_Volume<float>;
TEMPLATE_CLASS_DLL_EXPORT Spectra_Volume<double>;

} //namespace data_struct
