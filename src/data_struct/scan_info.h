/***
-Copyright (c) 2020, UChicago Argonne, LLC. All rights reserved.
-
-Copyright 2016. UChicago Argonne, LLC. This software was produced
-under U.S. Government contract DE-AC02-06CH11357 for Argonne National
-Laboratory (ANL), which is operated by UChicago Argonne, LLC for the
-U.S. Department of Energy. The U.S. Government has rights to use,
-reproduce, and distribute this software.  NEITHER THE GOVERNMENT NOR
-UChicago Argonne, LLC MAKES ANY WARRANTY, EXPRESS OR IMPLIED, OR
-ASSUMES ANY LIABILITY FOR THE USE OF THIS SOFTWARE.  If software is
-modified to produce derivative works, such modified software should
-be clearly marked, so as not to confuse it with the version available
-from ANL.
-
-Additionally, redistribution and use in source and binary forms, with
-or without modification, are permitted provided that the following
-conditions are met:
-
-    * Redistributions of source code must retain the above copyright
-      notice, this list of conditions and the following disclaimer.
-
-    * Redistributions in binary form must reproduce the above copyright
-      notice, this list of conditions and the following disclaimer in
-      the documentation and/or other materials provided with the
-      distribution.
-
-    * Neither the name of UChicago Argonne, LLC, Argonne National
-      Laboratory, ANL, the U.S. Government, nor the names of its
-      contributors may be used to endorse or promote products derived
-      from this software without specific prior written permission.
-
-THIS SOFTWARE IS PROVIDED BY UChicago Argonne, LLC AND CONTRIBUTORS
-"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
-LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
-FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL UChicago
-Argonne, LLC OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
-INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
-BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
-LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
-CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
-LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
-ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
-POSSIBILITY OF SUCH DAMAGE.
-***/

#ifndef SCAN_INFO_H
#define SCAN_INFO_H


#include <map>
#include <string>
#include <vector>
#include "core/defines.h"

#include "fit_parameters.h" // for ArrayXXr 

namespace data_struct
{

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------

struct Extra_PV
{
    std::string name;
    std::string description;
    std::string value;
    std::string unit;
};

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
template<typename T_real>
struct Scaler_Map
{
    std::string name;
    std::string unit;
    bool time_normalized;
    //bool is_timer;
    ArrayXXr<T_real> values;

    Scaler_Map()
    {
        name = "";
        unit = "";
        time_normalized = false;
    }

    Scaler_Map(const std::string& name_)
    {
        name = name_;
        unit = "";
        time_normalized = false;
    }

    Scaler_Map(const std::string& name_, size_t rows, size_t cols, bool time, const std::string& units)
    {
        name = name_;
        unit = units;
        time_normalized = time;
        values.setZero(rows, cols);
    }

};

TEMPLATE_STRUCT_DLL_EXPORT Scaler_Map<float>;
TEMPLATE_STRUCT_DLL_EXPORT Scaler_Map<double>;

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------

template<typename T_real>
struct Scan_Meta_Info
{
    std::string name;
    std::string scan_time_stamp;
    std::string scan_type;
    std::string polarity_pattern;
    ArrayXXr<T_real> x_axis;
    ArrayXXr<T_real> y_axis;
    int requested_cols;
    int requested_rows;
    std::vector<int> detectors;
    float theta;
    
};

TEMPLATE_STRUCT_DLL_EXPORT Scan_Meta_Info<float>;
TEMPLATE_STRUCT_DLL_EXPORT Scan_Meta_Info<double>;

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
/**
 * @brief Multiplier converting an amplifier sensitivity unit into A/V.
 *
 * Mirrors the EPICS mbbo menu ordering used elsewhere: pA/V, nA/V, uA/V, mA/V.
 * Returns -1 for an unrecognized or empty unit.
 */
inline double amp_sens_unit_to_amps_per_volt(const std::string& unit)
{
    if (unit == "pA/V") return 1.0e-12;
    if (unit == "nA/V") return 1.0e-9;
    if (unit == "uA/V") return 1.0e-6;
    if (unit == "mA/V") return 1.0e-3;
    return -1.0;
}

// Same, from the menu index that gets stored in fit parameters / hdf5
// (see translate_back_sens_unit): 0 pA/V, 1 nA/V, 2 uA/V, 3 mA/V.
inline double amp_sens_unit_idx_to_amps_per_volt(int unit_idx)
{
    switch (unit_idx)
    {
    case 0: return 1.0e-12;
    case 1: return 1.0e-9;
    case 2: return 1.0e-6;
    case 3: return 1.0e-3;
    default: break;
    }
    return -1.0;
}

/**
 * @brief Combine a sensitivity number and unit into a single A/V value.
 *
 * Returns -1 when either part is unknown, so callers can tell "no amp recorded"
 * from a real sensitivity and skip any correction that depends on it.
 */
template<typename T_real>
T_real amp_sens_to_amps_per_volt(T_real num, const std::string& unit)
{
    double mult = amp_sens_unit_to_amps_per_volt(unit);
    if (num < (T_real)0.0 || mult <= 0.0)
    {
        return (T_real)-1.0;
    }
    return (T_real)(num * mult);
}

template<typename T_real>
T_real amp_sens_to_amps_per_volt_idx(T_real num, int unit_idx)
{
    double mult = amp_sens_unit_idx_to_amps_per_volt(unit_idx);
    if (num < (T_real)0.0 || mult <= 0.0)
    {
        return (T_real)-1.0;
    }
    return (T_real)(num * mult);
}

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
/**
 * @brief Up/downstream amplifier sensitivities belonging to one scan.
 *
 * Values are already translated out of the EPICS mbbo representation: us_num is
 * the real sensitivity (e.g. 200) and us_unit the unit string (e.g. "nA/V").
 * A negative num, or an empty unit, means "not known for this scan".
 */
template<typename T_real>
struct DLL_EXPORT Amp_Sensitivity
{
    Amp_Sensitivity()
    {
        clear();
    }

    void clear()
    {
        us_num = (T_real)-1.0;
        us_unit = "";
        ds_num = (T_real)-1.0;
        ds_unit = "";
    }

    bool has_us_num() const { return us_num >= (T_real)0.0; }
    bool has_ds_num() const { return ds_num >= (T_real)0.0; }
    bool has_us_unit() const { return us_unit.length() > 0; }
    bool has_ds_unit() const { return ds_unit.length() > 0; }

    // Sensitivity expressed in A/V, so two settings recorded with different units
    // can be compared or divided. Returns -1 when the number or unit is unknown.
    T_real us_amps_per_volt() const { return amp_sens_to_amps_per_volt<T_real>(us_num, us_unit); }
    T_real ds_amps_per_volt() const { return amp_sens_to_amps_per_volt<T_real>(ds_num, ds_unit); }

    bool operator==(const Amp_Sensitivity<T_real>& rhs) const
    {
        return us_num == rhs.us_num && us_unit == rhs.us_unit
            && ds_num == rhs.ds_num && ds_unit == rhs.ds_unit;
    }
    bool operator!=(const Amp_Sensitivity<T_real>& rhs) const { return !(*this == rhs); }

    T_real us_num;
    std::string us_unit;
    T_real ds_num;
    std::string ds_unit;
};

TEMPLATE_STRUCT_DLL_EXPORT Amp_Sensitivity<float>;
TEMPLATE_STRUCT_DLL_EXPORT Amp_Sensitivity<double>;

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
/**
 * @brief The Params_Override struct
 */
template<typename T_real>
class DLL_EXPORT Scan_Info
{

public:

    Scan_Info()
    {
        has_netcdf = false;
    }

    ~Scan_Info()
    {
    }

    T_real scaler_avg_value(const std::string& scaler_name)
    {
        if(scaler_maps.contains(scaler_name) )
        {
            return scaler_maps[scaler_name]->values.mean();
        }
        return (T_real)0.0;
    }

    void initialize_scaler_map(const std::string& name_)
    {   
        scaler_maps.try_emplace(name_, std::make_shared<Scaler_Map<T_real>>(name_, meta_info.requested_rows, meta_info.requested_cols, false, ""));
    }

    void initialize_scaler_map_with_dims(const std::string& name_, size_t rows, size_t cols, bool time, const std::string& units)
    {
        // Deliberately first-one-wins: an existing entry keeps its dimensions, unit and
        // time_normalized flag. Callers that then write every pixel of a volume must make
        // sure the dimensions match first (see Spectra_Volume::generate_scaler_maps).
        scaler_maps.try_emplace(name_, std::make_shared<Scaler_Map<T_real>>(name_, rows, cols, time, units));
    }

    Scan_Meta_Info<T_real> meta_info;
    std::unordered_map<std::string, std::shared_ptr<Scaler_Map<T_real>>> scaler_maps;
    std::vector<Extra_PV> extra_pvs;
    bool has_netcdf;

    // Amplifier sensitivities recovered from extra_pvs via Scaler_Lookup.
    Amp_Sensitivity<T_real> amp_sens;
};

TEMPLATE_CLASS_DLL_EXPORT Scan_Info<float>;
TEMPLATE_CLASS_DLL_EXPORT Scan_Info<double>;

//-----------------------------------------------------------------------------

} //namespace data_struct

#endif // Scan_Info_H
