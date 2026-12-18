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



#include "element_info.h"
#include <cmath>

#ifdef _BUILD_WITH_XRAYLIB
// Deliberately not <xraylib.h>: that header's K_SHELL macro collides with the
// Electron_Shell::K_SHELL enumerator used below.
#include "element_info_xraylib.h"
#endif

namespace data_struct
{

// ----------------------------------------------------------------------------

namespace
{
    // Written once at start-up (before worker threads exist) and read-only thereafter;
    // see the contract on set_use_xraylib() in element_info.h.
    bool s_use_xraylib = false;
}

void set_use_xraylib(bool use_xraylib)
{
#ifdef _BUILD_WITH_XRAYLIB
    s_use_xraylib = use_xraylib;
#else
    if (use_xraylib)
    {
        logE << "This build does not include xraylib. Rebuild with -DBUILD_WITH_XRAYLIB=ON to use it.\n";
    }
    s_use_xraylib = false;
#endif
}

// ----------------------------------------------------------------------------

bool get_use_xraylib()
{
    return s_use_xraylib;
}

// ----------------------------------------------------------------------------

Electron_Shell get_shell_by_name(std::string element_name)
{
    size_t idx = element_name.find_last_of("_") + 1;
    std::string shell_type = element_name.substr(idx);
    if (idx == 0) // if not found
    {
        return data_struct::Electron_Shell::K_SHELL;
    }
    else
    {
        if (shell_type == "L")
        {
            return data_struct::Electron_Shell::L_SHELL;
        }
        if (shell_type == "M")
        {
            return data_struct::Electron_Shell::M_SHELL;
        }
    }


    return data_struct::Electron_Shell::K_SHELL;
}

// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------

template<typename T_real>
Element_Info<T_real>::Element_Info()
{

    number = 0;
    name = " ";
    density = 1.0;
    mass = 1.0;
    // Only Element_Info_Map::add_element() / generate_default_elements() ever set this,
    // so without an explicit null it is an indeterminate pointer that get_f2(),
    // calc_beta() and get_energies_between() all dereference unconditionally.
    energies = nullptr;

	T_real zero = (T_real)0.0;

    xrf.emplace(std::make_pair("ka1", zero));
    xrf.emplace(std::make_pair("ka2", zero));
    xrf.emplace(std::make_pair("kb1", zero));
    xrf.emplace(std::make_pair("kb2", zero));

    xrf.emplace(std::make_pair("la1", zero));
    xrf.emplace(std::make_pair("la2", zero));
    xrf.emplace(std::make_pair("lb1", zero));
    xrf.emplace(std::make_pair("lb2", zero));
    xrf.emplace(std::make_pair("lb3", zero));
    xrf.emplace(std::make_pair("lb4", zero));
    xrf.emplace(std::make_pair("lb5", zero));

    xrf.emplace(std::make_pair("lg1", zero));
    xrf.emplace(std::make_pair("lg2", zero));
    xrf.emplace(std::make_pair("lg3", zero));
    xrf.emplace(std::make_pair("lg4", zero));
    xrf.emplace(std::make_pair("ll", zero));
    xrf.emplace(std::make_pair("ln", zero));

    xrf.emplace(std::make_pair("ma1", zero));
    xrf.emplace(std::make_pair("ma2", zero));
    xrf.emplace(std::make_pair("mb", zero));
    xrf.emplace(std::make_pair("mg", zero));


    xrf_abs_yield.emplace(std::make_pair("ka1", zero));
    xrf_abs_yield.emplace(std::make_pair("ka2", zero));
    xrf_abs_yield.emplace(std::make_pair("kb1", zero));
    xrf_abs_yield.emplace(std::make_pair("kb2", zero));

    xrf_abs_yield.emplace(std::make_pair("la1", zero));
    xrf_abs_yield.emplace(std::make_pair("la2", zero));
    xrf_abs_yield.emplace(std::make_pair("lb1", zero));
    xrf_abs_yield.emplace(std::make_pair("lb2", zero));
    xrf_abs_yield.emplace(std::make_pair("lb3", zero));
    xrf_abs_yield.emplace(std::make_pair("lb4", zero));
    xrf_abs_yield.emplace(std::make_pair("lb5", zero));

    xrf_abs_yield.emplace(std::make_pair("lg1", zero));
    xrf_abs_yield.emplace(std::make_pair("lg2", zero));
    xrf_abs_yield.emplace(std::make_pair("lg3", zero));
    xrf_abs_yield.emplace(std::make_pair("lg4", zero));
    xrf_abs_yield.emplace(std::make_pair("ll", zero));
    xrf_abs_yield.emplace(std::make_pair("ln", zero));

    xrf_abs_yield.emplace(std::make_pair("ma1", zero));
    xrf_abs_yield.emplace(std::make_pair("ma2", zero));
    xrf_abs_yield.emplace(std::make_pair("mb", zero));
    xrf_abs_yield.emplace(std::make_pair("mg", zero));

    yieldD.emplace(std::make_pair("k", zero));
    yieldD.emplace(std::make_pair("l1", zero));
    yieldD.emplace(std::make_pair("l2", zero));
    yieldD.emplace(std::make_pair("l3", zero));
    yieldD.emplace(std::make_pair("m", zero));

    bindingE.emplace(std::make_pair("K", zero));

    bindingE.emplace(std::make_pair("L1", zero));
    bindingE.emplace(std::make_pair("L2", zero));
    bindingE.emplace(std::make_pair("L3", zero));

    bindingE.emplace(std::make_pair("M1", zero));
    bindingE.emplace(std::make_pair("M2", zero));
    bindingE.emplace(std::make_pair("M3", zero));
    bindingE.emplace(std::make_pair("M4", zero));
    bindingE.emplace(std::make_pair("M5", zero));

    bindingE.emplace(std::make_pair("N1", zero));
    bindingE.emplace(std::make_pair("N2", zero));
    bindingE.emplace(std::make_pair("N3", zero));
    bindingE.emplace(std::make_pair("N4", zero));
    bindingE.emplace(std::make_pair("N5", zero));
    bindingE.emplace(std::make_pair("N6", zero));
    bindingE.emplace(std::make_pair("N7", zero));

    bindingE.emplace(std::make_pair("O1", zero));
    bindingE.emplace(std::make_pair("O2", zero));
    bindingE.emplace(std::make_pair("O3", zero));
    bindingE.emplace(std::make_pair("O4", zero));
    bindingE.emplace(std::make_pair("O5", zero));

    bindingE.emplace(std::make_pair("P1", zero));
    bindingE.emplace(std::make_pair("P2", zero));
    bindingE.emplace(std::make_pair("P3", zero));


    jump.emplace(std::make_pair("K", zero));

    jump.emplace(std::make_pair("L1", zero));
    jump.emplace(std::make_pair("L2", zero));
    jump.emplace(std::make_pair("L3", zero));

    jump.emplace(std::make_pair("M1", zero));
    jump.emplace(std::make_pair("M2", zero));
    jump.emplace(std::make_pair("M3", zero));
    jump.emplace(std::make_pair("M4", zero));
    jump.emplace(std::make_pair("M5", zero));

    jump.emplace(std::make_pair("N1", zero));
    jump.emplace(std::make_pair("N2", zero));
    jump.emplace(std::make_pair("N3", zero));
    jump.emplace(std::make_pair("N4", zero));
    jump.emplace(std::make_pair("N5", zero));

    jump.emplace(std::make_pair("O1", zero));
    jump.emplace(std::make_pair("O2", zero));
    jump.emplace(std::make_pair("O3", zero));
}

// ----------------------------------------------------------------------------

template<typename T_real>
Element_Info<T_real>::~Element_Info()
{
    xrf.clear();
    xrf_abs_yield.clear();
    yieldD.clear();
    bindingE.clear();
    jump.clear();

    f1_atomic_scattering_real.clear();
    f2_atomic_scattering_imaginary.clear();
    extra_energies.clear();
    extra_f1.clear();
    extra_f2.clear();
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Element_Info<T_real>::init_f_energies(int len)
{
    f1_atomic_scattering_real.resize(len);
    f2_atomic_scattering_imaginary.resize(len);
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Element_Info<T_real>::init_extra_energies(int len)
{
    extra_energies.resize(len);
    extra_f1.resize(len);
    extra_f2.resize(len);
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Element_Info<T_real>::get_energies_between(T_real energy, T_real* out_low, T_real* out_high, size_t* out_low_idx, size_t* out_high_idx)
{
    *out_low_idx = 0;
    *out_high_idx = 0;
    // The singleton hands out elements whose energy grid stays empty until henke.xdr is
    // loaded, and Fit_Element_Map::generate_energy_ratio() calls straight into here. Both
    // loops below compute energies->size()-1 on size_t, which wraps to SIZE_MAX on an
    // empty grid and reads far out of bounds.
    if (energies == nullptr || energies->size() == 0)
    {
        return;
    }
    *out_high_idx = energies->size()-1;
    for(size_t l = 0; l < energies->size()-1; l++)
    {
        if(energy < (*energies)[l+1])
        {
            *out_low_idx = l;
            *out_low = (*energies)[l];
            break;
        }
    }
    for(size_t h = energies->size()-1; h >= 1; h--)
    {
        if(energy > (*energies)[h-1])
        {
            *out_high_idx = h;
            *out_high = (*energies)[h];
            break;
        }
    }
}

// ----------------------------------------------------------------------------

template<typename T_real>
T_real Element_Info<T_real>::calc_beta(T_real density_val, T_real energy)
{
    T_real beta = 0.0;
    T_real molecules_per_cc = 0.0;
    T_real atwt = Element_Weight<T_real>.at(this->number);
    size_t low_e_idx=0, high_e_idx=0;
    bool found_indexes = false;

#ifdef _BUILD_WITH_XRAYLIB
    if (s_use_xraylib)
    {
        atwt = (T_real)xraylib_get_atomic_weight(this->number);
    }
#endif

    ////z = wo+1
    if (atwt != 0.0)
    {
        molecules_per_cc = density_val * AVOGADRO / atwt;
    }

    T_real wavelength_angstroms = HC_ANGSTROMS / energy;
    // This constant has wavelength in angstroms and then
    // they are converted to centimeters.
    T_real constant = RE * ((T_real)1.0e-16 * wavelength_angstroms * wavelength_angstroms) * molecules_per_cc / ((T_real)2.0 * (T_real)M_PI);

#ifdef _BUILD_WITH_XRAYLIB
    if (s_use_xraylib)
    {
        // xraylib evaluates f'' at the requested energy itself, so there is no Henke
        // grid to bracket and log-log interpolate between.
        return constant * get_f2(energy);
    }
#endif

    for(size_t i=1; i< energies->size(); i++)
    {
        if( (*energies)[i] > energy)
        {
            low_e_idx = i - 1;
            high_e_idx = i;
            found_indexes = true;
            break;
        }
    }
    if(false == found_indexes)
    {
        //if(name != "Be" && name != "Ge")
        //{
        //    logW<<"Could not find energy index for element "<< name <<"! Defaulting to 0\n";
        //}
        return beta;
    }

    T_real ln_lower_energy = std::log( (*energies)[low_e_idx] );
    T_real ln_higher_energy = std::log( (*energies)[high_e_idx] );
    T_real fraction = (std::log(energy) - ln_lower_energy) / (ln_higher_energy - ln_lower_energy);

    ////T_real f1_lower = f1_atomic_scattering_real[low_e_idx];
    ////T_real f1_higher = f1_atomic_scattering_real[high_e_idx];
    ////T_real f1_array = f1_lower + fraction * (f1_higher - f1_lower);

    if(f2_atomic_scattering_imaginary.size() > low_e_idx && f2_atomic_scattering_imaginary.size() > high_e_idx)
    {
        T_real ln_f2_lower = std::log( std::abs(f2_atomic_scattering_imaginary[low_e_idx]) );
        T_real ln_f2_higher = std::log( std::abs(f2_atomic_scattering_imaginary[high_e_idx]) );
        T_real f2_array = std::exp( ln_f2_lower + fraction * (ln_f2_higher - ln_f2_lower) );

        ////delta_array = constant * f1_array
        beta = constant * f2_array;
    }
    else
    {
        logW<<"f2_atomic_scattering_imaginary size is 0 so can not use it to calculate beta for "<< this->name <<"\n";
    }
    return beta;
}

// ----------------------------------------------------------------------------

template<typename T_real>
T_real Element_Info<T_real>::get_f2(T_real energy) const
{
    T_real f2 = 0.0;

    size_t low_e_idx = 0, high_e_idx = 0;
    bool found_indexes = false;

#ifdef _BUILD_WITH_XRAYLIB
    if (s_use_xraylib)
    {
        return (T_real)xraylib_get_f2(this->number, (double)energy);
    }
#endif

    for (size_t i = 1; i < energies->size(); i++)
    {
        if ((*energies)[i] > energy)
        {
            low_e_idx = i - 1;
            high_e_idx = i;
            found_indexes = true;
            break;
        }
    }
    if (false == found_indexes)
    {
        return f2;
    }


    if( low_e_idx  < energies->size() && high_e_idx < energies->size())
    {
        T_real ln_lower_energy = std::log((*energies)[low_e_idx]);
        T_real ln_higher_energy = std::log((*energies)[high_e_idx]);
        T_real fraction = (std::log(energy) - ln_lower_energy) / (ln_higher_energy - ln_lower_energy);

        if( low_e_idx  < f2_atomic_scattering_imaginary.size() && high_e_idx < f2_atomic_scattering_imaginary.size())
        {
            T_real ln_f2_lower = std::log(std::abs(f2_atomic_scattering_imaginary[low_e_idx]));
            T_real ln_f2_higher = std::log(std::abs(f2_atomic_scattering_imaginary[high_e_idx]));
            f2 = std::exp(ln_f2_lower + fraction * (ln_f2_higher - ln_f2_lower));
        }
        else
        {
            logW<<"low_e_idx: "<<low_e_idx<<" or high_e_idx: "<<high_e_idx <<"is > than f2_atomic_scattering_imaginary.size(): "<<f2_atomic_scattering_imaginary.size()<<"\n";
        }
    }
    else
    {
        logW<<"low_e_idx: "<<low_e_idx<<" or high_e_idx: "<<high_e_idx <<"is > than energies size: "<<energies->size()<<"\n";
    }
    return f2;
}

// ----------------------------------------------------------------------------
// -----------------------------Element_Info_Map-------------------------------
// ----------------------------------------------------------------------------
template<typename T_real>
Element_Info_Map<T_real>* Element_Info_Map<T_real>::_this_inst(0);

// ----------------------------------------------------------------------------
template<typename T_real>
Element_Info_Map<T_real>* Element_Info_Map<T_real>::inst()
{
    if (_this_inst == nullptr)
    {
        _this_inst = new Element_Info_Map();
    }
    return _this_inst;
}

// ----------------------------------------------------------------------------

template<typename T_real>
Element_Info_Map<T_real>::Element_Info_Map()
{
    generate_default_elements(1, CALIBRATION_CURVE_SIZE);
}

// ----------------------------------------------------------------------------

template<typename T_real>
Element_Info_Map<T_real>::~Element_Info_Map()
{
    clear();
    _this_inst = nullptr;
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Element_Info_Map<T_real>::clear()
{
    for (auto &itr : _number_element_info_map)
	{
		delete itr.second;
	}
    _number_element_info_map.clear();
    _name_element_info_map.clear();
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Element_Info_Map<T_real>::add_element(Element_Info<T_real>* element)
{
    // set global energies pointer
    element->energies = &_energies;
    _number_element_info_map[element->number] = element;
    _name_element_info_map[element->name] = element;
}

// ----------------------------------------------------------------------------

template<typename T_real>
T_real Element_Info_Map<T_real>::calc_beta(std::string element_name, T_real density, T_real energy)
{
    T_real beta = 0.0;
    if (_name_element_info_map.contains(element_name))
    {
        beta = _name_element_info_map.at(element_name)->calc_beta(density, energy);
    }
    else if(Henke_Compound_Density_Map<T_real>.contains(element_name) )
    {
        beta = calc_compound_beta(element_name, density, energy);
    }
    else
    {
        logW<<"Could not find element or compound "<<element_name<<"\n";
    }
    return beta;
}

// ----------------------------------------------------------------------------

template<typename T_real>
T_real Element_Info_Map<T_real>::calc_compound_beta(std::string compound_name, T_real density, T_real energy)
{

    //    return 0;
        //TODO: finish this function
    T_real beta = 0.0;
    T_real molecules_per_cc = 0.0;
    T_real atwt = 0.0;
    T_real f2 = 0;
    //"N:78.08,O:20.95,Ar:0.93"
    size_t idx = compound_name.find(",");
    while (std::string::npos != idx || compound_name.length() > 0)
    {
        std::string sub_compound;
        if (std::string::npos != idx)
        {
            sub_compound = compound_name.substr(0, idx);
            compound_name = compound_name.substr(idx + 1);
        }
        else
        {
            sub_compound = compound_name;
            compound_name = "";
        }


        size_t idx2 = sub_compound.find(":");
        if (std::string::npos != idx2)
        {
            std::string el_symb = sub_compound.substr(0, idx2);
            std::string str_amt = sub_compound.substr(idx2+1);

            Element_Info<T_real>* element_info = Element_Info_Map<T_real>::inst()->get_element(el_symb);
            if (element_info != nullptr)
            {
                //beta += element_info->calc_beta(density, energy);
                T_real amt = 0.0;
                try
                {
                    amt = std::stof(str_amt);
                }
                catch(const std::exception& e)
                {
                    logE << e.what() << '\n';
                }
#ifdef _BUILD_WITH_XRAYLIB
                if (amt > 0 && s_use_xraylib)
                {
                    atwt += (amt * (T_real)xraylib_get_atomic_weight(element_info->number));
                    f2 += element_info->get_f2(energy);
                }
                else
#endif
                if (amt > 0 && Element_Weight<T_real>.contains(element_info->number) )
                {
                    T_real weight = Element_Weight<T_real>.at(element_info->number);
                    atwt += (amt * weight);
                    f2 += element_info->get_f2(energy);
                }
            }
        }

        idx = compound_name.find(",");
    }

    if (atwt != 0.0)
    {
        molecules_per_cc = density * AVOGADRO / atwt;
    }

    T_real wavelength_angstroms = HC_ANGSTROMS / energy;
    // This constant has wavelength in angstroms and then
    // they are converted to centimeters.
    T_real constant = RE * ((T_real)1.0e-16 * wavelength_angstroms * wavelength_angstroms) * molecules_per_cc / ((T_real)2.0 * (T_real)M_PI);

    beta = constant * f2;

    return beta;
}

// ----------------------------------------------------------------------------

template<typename T_real>
Element_Info<T_real>* Element_Info_Map<T_real>::get_element(int element_number)
{
    // find(), not operator[]: operator[] default-inserts a nullptr entry for an unknown
    // key, after which contains()/is_element() report true for it forever. gen_element_map()
    // does exactly this lookup for every unrecognised element name, so one bad name in a
    // params-override file used to poison the table for the rest of the process.
    auto itr = _number_element_info_map.find(element_number);
    if (itr == _number_element_info_map.end())
    {
        return nullptr;
    }
    return itr->second;
}

// ----------------------------------------------------------------------------

template<typename T_real>
Element_Info<T_real>* Element_Info_Map<T_real>::get_element(std::string element_name)
{
    // See the by-number overload above: operator[] would poison the map on a miss.
    auto itr = _name_element_info_map.find(element_name);
    if (itr == _name_element_info_map.end())
    {
        return nullptr;
    }
    return itr->second;
}

// ----------------------------------------------------------------------------

template<typename T_real>
bool Element_Info_Map<T_real>::is_element(std::string element_name)
{
    bool ret = false;
    if (_name_element_info_map.contains(element_name) )
        ret = true;
    return ret;
}

// ----------------------------------------------------------------------------

template<typename T_real>
void Element_Info_Map<T_real>::generate_default_elements(int start_element, int end_element)
{
    for (int i = start_element; i <end_element; i++)
    {
        Element_Info<T_real>* element = new Element_Info<T_real>();
        element->number = i;
        element->name = Element_Symbols[i];
        element->energies = &_energies;
       _number_element_info_map.insert(std::pair<int, Element_Info<T_real>*>(element->number, element));
       _name_element_info_map.insert(std::pair<std::string, Element_Info<T_real>*>(element->name, element));
       _name_element_info_map.insert(std::pair<std::string, Element_Info<T_real>*>(element->name+"_L", element));
       _name_element_info_map.insert(std::pair<std::string, Element_Info<T_real>*>(element->name+"_M", element));
    }
}
// ----------------------------------------------------------------------------

TEMPLATE_STRUCT_DLL_EXPORT Element_Info<float>;
TEMPLATE_STRUCT_DLL_EXPORT Element_Info<double>;

TEMPLATE_CLASS_DLL_EXPORT Element_Info_Map<float>;
TEMPLATE_CLASS_DLL_EXPORT Element_Info_Map<double>;

} //namespace data_struct
