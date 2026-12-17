/***
-Copyright (c) 2016, UChicago Argonne, LLC. All rights reserved.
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

#ifndef PARAMS_OVERRIDE_H
#define PARAMS_OVERRIDE_H


#include <algorithm>
#include <cctype>
#include <cmath>
#include <list>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "core/defines.h"

#include "data_struct/fit_parameters.h"
#include "data_struct/fit_element_map.h"

namespace data_struct
{


enum class ISN_XRF_DETECTOR {ME7, RAYSPEC};

//-----------------------------------------------------------------------------
/**
 * @brief The Params_Override struct
 */
template<typename T_real>
class DLL_EXPORT Params_Override
{

public:

    Params_Override()
    {
        //si_escape_factor = 0.0;
        //ge_escape_factor = 0.0;
        si_escape_enabled = false;
        //ge_escape_enabled = false;
        fit_snip_width = 0.5;
        us_amp_sens_num = 1;
        us_amp_sens_unit = "";
        ds_amp_sens_num = 1;
        ds_amp_sens_unit = "";
        us_amp_sens_num_set = false;
        us_amp_sens_unit_set = false;
        ds_amp_sens_num_set = false;
        ds_amp_sens_unit_set = false;
        theta_pv = "";
        sr_current = 0.0;
        US_IC = 0.0;
        US_FM = 0.0;
        DS_IC = 0.0;
        detector_element = "Si";
        dataset_directory = "";
        detector_num = -1;
        be_window_thickness = "24.0";
        det_chip_thickness = "350.0";
        ge_dead_layer = "0.0";
        airpath = "0";
        theta_pv = "";
        polarity_pattern = "";
        isn_detector = ISN_XRF_DETECTOR::ME7;
    }

    Params_Override(std::string dir, int detector)
    {

        ///si_escape_factor = 0.0;
        //ge_escape_factor = 0.0;
        si_escape_enabled = false;
        //ge_escape_enabled = false;
        fit_snip_width = 0.0;
        us_amp_sens_num = 1;
        us_amp_sens_unit = "";
        ds_amp_sens_num = 1;
        ds_amp_sens_unit = "";
        us_amp_sens_num_set = false;
        us_amp_sens_unit_set = false;
        ds_amp_sens_num_set = false;
        ds_amp_sens_unit_set = false;
        theta_pv = "";
        sr_current = 0.0;
        US_IC = 0.0;
        US_FM = 0.0;
        DS_IC = 0.0;

        dataset_directory = dir;
        detector_num = detector;
        detector_element = "Si";
        polarity_pattern = "";
        isn_detector = ISN_XRF_DETECTOR::ME7;
    }

    ~Params_Override()
    {
        // elements_to_fit holds shared_ptr, so clearing releases this struct's
        // reference. The Fit_Element_Map objects stay alive for any copy of this
        // Params_Override that is still using them (optimization copies these).
		elements_to_fit.clear();
    }

	bool _parse_ratio_values(const std::string& entry, int amt, std::string& el_name,
							 std::vector<T_real>& factors)
	{
		if (amt <= 0)
		{
			return false;
		}

		std::istringstream input(entry);
		std::string ignored_prefix;
		if (!std::getline(input, ignored_prefix, ':') ||
			!std::getline(input, el_name, ','))
		{
			return false;
		}
		el_name.erase(std::remove_if(el_name.begin(), el_name.end(),
			[](unsigned char ch) { return std::isspace(ch) != 0; }), el_name.end());
		if (el_name.empty())
		{
			return false;
		}

		factors.clear();
		factors.reserve(static_cast<size_t>(amt));
		for (int i = 0; i < amt; i++)
		{
			std::string value;
			if (!std::getline(input, value, ','))
			{
				return false;
			}

			std::istringstream value_input(value);
			T_real factor = 0;
			if (!(value_input >> factor))
			{
				return false;
			}
			value_input >> std::ws;
			if (!value_input.eof() || !std::isfinite(factor))
			{
				return false;
			}
			factors.push_back(factor);
		}
		input >> std::ws;
		return input.eof();
	}

	void _parse_ratios(const std::vector<std::string>& branching_ratio_shell, int amt)
	{
		for (const auto& entry : branching_ratio_shell)
		{
			std::string el_name;
			std::vector<T_real> factors;
			if (!_parse_ratio_values(entry, amt, el_name, factors))
			{
				logW << "Ignoring malformed branching-ratio entry: " << entry << "\n";
				continue;
			}
			for (int i = 0; i < amt; i++)
			{
				branching_ratios[el_name][i] = factors[static_cast<size_t>(i)];
			}
		}
	}

	void parse_and_gen_branching_ratios()
	{
		branching_ratios.clear();
		for (const auto& entry : branching_family_L)
		{
			std::string el_name;
			std::vector<T_real> factors;
			if (!_parse_ratio_values(entry, 3, el_name, factors))
			{
				logW << "Ignoring malformed branching-family entry: " << entry << "\n";
				continue;
			}

			// 1
			T_real factor = factors[0];
			branching_ratios[el_name][4] = factor;
			branching_ratios[el_name][5] = factor;
			branching_ratios[el_name][7] = factor;
			branching_ratios[el_name][8] = factor;
			branching_ratios[el_name][9] = factor;

			// 2
			factor = factors[1];
			branching_ratios[el_name][2] = factor;
			branching_ratios[el_name][6] = factor;
			branching_ratios[el_name][11] = factor;
			
			//3
			factor = factors[2];
			branching_ratios[el_name][0] = factor;
			branching_ratios[el_name][1] = factor;
			branching_ratios[el_name][3] = factor;
			branching_ratios[el_name][10] = factor;

		}

        _parse_ratios(branching_ratio_K, 4);

		_parse_ratios(branching_ratio_L, 12);

		_parse_ratios(branching_ratio_M, 4);
	}

	std::map<int, T_real> get_custom_factor(std::string el_name)
	{
		std::map<int, T_real> factors;
		if (branching_ratios.contains(el_name) )
		{
			return branching_ratios.at(el_name);
		}

		return factors;
	}

    std::string dataset_directory;
    int detector_num;
	Fit_Parameters<T_real> fit_params;
    Fit_Element_Map_Dict<T_real> elements_to_fit;
    std::string detector_element;
    
    //T_real si_escape_factor;
    //T_real ge_escape_factor;
    bool si_escape_enabled;
    //bool ge_escape_enabled;
    T_real fit_snip_width;

    std::string be_window_thickness;
    std::string det_chip_thickness;
    std::string ge_dead_layer;
    std::string airpath;

    std::string theta_pv;

    std::vector<std::string> branching_family_L;
    std::vector<std::string> branching_ratio_L;
    std::vector<std::string> branching_ratio_K;
	std::vector<std::string> branching_ratio_M;

	std::unordered_map< std::string, std::map<int, T_real> > branching_ratios;

    std::unordered_map< std::string, T_real > scaling_factors;

    T_real sr_current;
    T_real US_IC;
    T_real US_FM;
    T_real DS_IC;

    T_real us_amp_sens_num;
    std::string us_amp_sens_unit;
    T_real ds_amp_sens_num;
    std::string ds_amp_sens_unit;

    // True when the corresponding value came from an override file, as opposed to
    // being left at its constructor default. Used to decide whether the scan's own
    // extra_pvs may supply it; the override file always wins when it specifies one.
    bool us_amp_sens_num_set;
    bool us_amp_sens_unit_set;
    bool ds_amp_sens_num_set;
    bool ds_amp_sens_unit_set;

    std::string polarity_pattern;

   ISN_XRF_DETECTOR isn_detector; 
};

TEMPLATE_CLASS_DLL_EXPORT Params_Override<float>;
TEMPLATE_CLASS_DLL_EXPORT Params_Override<double>;

//-----------------------------------------------------------------------------

} //namespace data_struct

#endif // PARAMS_OVERRIDE_H
