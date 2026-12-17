/***
Copyright (c) 2025, UChicago Argonne, LLC. All rights reserved.

Copyright 2025. UChicago Argonne, LLC. This software was produced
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

#include "data_struct/element_info_xraylib.h"

#ifdef _BUILD_WITH_XRAYLIB

#include <mutex>
#include <xraylib.h>

namespace data_struct
{

namespace
{

// XRF-Maps' emission line keys mapped onto xraylib's line macros, together with the
// subshell the vacancy sits in. xraylib has no LN_LINE: XRF-Maps' "ln" is L-eta, the
// L2-M1 transition, which upstream spells L2M1_LINE.
struct Xrl_Line
{
    const char* key;
    int line;
    int shell;
};

const Xrl_Line XRL_LINES[] = {
    {"ka1", KA1_LINE,  K_SHELL},   // KL3
    {"ka2", KA2_LINE,  K_SHELL},   // KL2
    {"kb1", KB1_LINE,  K_SHELL},   // KM3
    {"kb2", KB2_LINE,  K_SHELL},   // KN3

    {"la1", LA1_LINE,  L3_SHELL},  // L3M5
    {"la2", LA2_LINE,  L3_SHELL},  // L3M4
    {"lb1", LB1_LINE,  L2_SHELL},  // L2M4
    {"lb2", LB2_LINE,  L3_SHELL},  // L3N5
    {"lb3", LB3_LINE,  L1_SHELL},  // L1M3
    {"lb4", LB4_LINE,  L1_SHELL},  // L1M2
    {"lb5", LB5_LINE,  L3_SHELL},  // L3O45
    {"lg1", LG1_LINE,  L2_SHELL},  // L2N4
    {"lg2", LG2_LINE,  L1_SHELL},  // L1N2
    {"lg3", LG3_LINE,  L1_SHELL},  // L1N3
    {"lg4", LG4_LINE,  L1_SHELL},  // L1O3
    {"ll",  LL_LINE,   L3_SHELL},  // L3M1
    {"ln",  L2M1_LINE, L2_SHELL},  // L-eta

    {"ma1", MA1_LINE,  M5_SHELL},  // M5N7
    {"ma2", MA2_LINE,  M5_SHELL},  // M5N6
    {"mb",  MB_LINE,   M4_SHELL},  // M4N6
    {"mg",  MG_LINE,   M3_SHELL},  // M3N5
};

// The CSV carries one lumped "m" yield rather than M1-M5; M5 is the dominant M
// subshell, so it stands in for the group the same way the reference file's value does.
struct Xrl_Named_Shell
{
    const char* key;
    int shell;
};

const Xrl_Named_Shell XRL_YIELD_SHELLS[] = {
    {"k",  K_SHELL},
    {"l1", L1_SHELL},
    {"l2", L2_SHELL},
    {"l3", L3_SHELL},
    {"m",  M5_SHELL},
};

// Edge energies: every subshell reference/xrf_library.csv provides.
const Xrl_Named_Shell XRL_BINDING_SHELLS[] = {
    {"K",  K_SHELL},
    {"L1", L1_SHELL}, {"L2", L2_SHELL}, {"L3", L3_SHELL},
    {"M1", M1_SHELL}, {"M2", M2_SHELL}, {"M3", M3_SHELL}, {"M4", M4_SHELL}, {"M5", M5_SHELL},
    {"N1", N1_SHELL}, {"N2", N2_SHELL}, {"N3", N3_SHELL}, {"N4", N4_SHELL}, {"N5", N5_SHELL},
    {"N6", N6_SHELL}, {"N7", N7_SHELL},
    {"O1", O1_SHELL}, {"O2", O2_SHELL}, {"O3", O3_SHELL}, {"O4", O4_SHELL}, {"O5", O5_SHELL},
    {"P1", P1_SHELL}, {"P2", P2_SHELL}, {"P3", P3_SHELL},
};

// Jump factors: the CSV stops at O3, so this list does too.
const Xrl_Named_Shell XRL_JUMP_SHELLS[] = {
    {"K",  K_SHELL},
    {"L1", L1_SHELL}, {"L2", L2_SHELL}, {"L3", L3_SHELL},
    {"M1", M1_SHELL}, {"M2", M2_SHELL}, {"M3", M3_SHELL}, {"M4", M4_SHELL}, {"M5", M5_SHELL},
    {"N1", N1_SHELL}, {"N2", N2_SHELL}, {"N3", N3_SHELL}, {"N4", N4_SHELL}, {"N5", N5_SHELL},
    {"O1", O1_SHELL}, {"O2", O2_SHELL}, {"O3", O3_SHELL},
};

std::once_flag s_xraylib_init_flag;

} // anonymous namespace

// ----------------------------------------------------------------------------

template<typename T_real>
DLL_EXPORT bool load_element_info_from_xraylib()
{
    // XRayInit() only unpacks xraylib's compiled-in tables; it is cheap but must not be
    // raced, and load_element_info_from_xraylib is called once per T_real instantiation.
    std::call_once(s_xraylib_init_flag, []() { XRayInit(); });

    Element_Info_Map<T_real>* element_map = Element_Info_Map<T_real>::inst();

    const size_t element_symbol_count = sizeof(Element_Symbols) / sizeof(Element_Symbols[0]);

    // Element_Info_Map's constructor generates 1..CALIBRATION_CURVE_SIZE-1, so this
    // normally just fills in objects that already exist (keeping the "Fe_L"/"Fe_M"
    // aliases that generate_default_elements set up).
    int max_z = CALIBRATION_CURVE_SIZE;
    if (static_cast<size_t>(max_z) > element_symbol_count)
    {
        max_z = static_cast<int>(element_symbol_count);
    }

    int populated = 0;

    for (int z = 1; z < max_z; z++)
    {
        Element_Info<T_real>* element = element_map->get_element(z);
        if (element == nullptr)
        {
            element = new Element_Info<T_real>();
            element->number = z;
            element->name = Element_Symbols[z];
            element_map->add_element(element);
        }
        else
        {
            element->number = z;
            element->name = Element_Symbols[z];
        }

        // xraylib returns 0 for any datum it does not have (an unsupported Z, or a
        // shell/line that does not exist for this element) when the error out-param is
        // null, which matches how the CSV leaves those entries at zero.
        for (const Xrl_Line& l : XRL_LINES)
        {
            element->xrf[l.key] = (T_real)LineEnergy(z, l.line, nullptr);
            // The CSV's "absolute yield" per line is the probability that an ionisation
            // of the parent subshell ends up emitting this particular line, i.e. the
            // subshell fluorescence yield times the line's radiative rate.
            element->xrf_abs_yield[l.key] =
                (T_real)(FluorYield(z, l.shell, nullptr) * RadRate(z, l.line, nullptr));
        }

        for (const Xrl_Named_Shell& s : XRL_YIELD_SHELLS)
        {
            element->yieldD[s.key] = (T_real)FluorYield(z, s.shell, nullptr);
        }

        for (const Xrl_Named_Shell& s : XRL_BINDING_SHELLS)
        {
            element->bindingE[s.key] = (T_real)EdgeEnergy(z, s.shell, nullptr);
        }

        for (const Xrl_Named_Shell& s : XRL_JUMP_SHELLS)
        {
            element->jump[s.key] = (T_real)JumpFactor(z, s.shell, nullptr);
        }

        element->density = (T_real)ElementDensity(z, nullptr);
        element->mass = (T_real)AtomicWeight(z, nullptr);

        // No Henke grid in this mode: f1/f2 are evaluated per call through Fi/Fii.
        element->f1_atomic_scattering_real.clear();
        element->f2_atomic_scattering_imaginary.clear();
        element->extra_energies.clear();
        element->extra_f1.clear();
        element->extra_f2.clear();

        if (element->xrf["ka1"] > 0)
        {
            populated++;
        }
    }

    element_map->_energies.clear();

    if (populated == 0)
    {
        logE << "xraylib returned no emission line data for any element.\n";
        return false;
    }

    set_use_xraylib(true);

    logI << "Loaded element information from xraylib for " << populated << " elements.\n";

    return true;
}

// ----------------------------------------------------------------------------

double xraylib_get_f2(int atomic_number, double energy_ev)
{
    // Fii is the anomalous imaginary correction f'', which is negative; Henke (and so
    // the rest of XRF-Maps) uses f2 = -f''. xraylib takes the energy in keV.
    return -Fii(atomic_number, energy_ev / 1000.0, nullptr);
}

// ----------------------------------------------------------------------------

double xraylib_get_atomic_weight(int atomic_number)
{
    return AtomicWeight(atomic_number, nullptr);
}

// ----------------------------------------------------------------------------

template DLL_EXPORT bool load_element_info_from_xraylib<float>();
template DLL_EXPORT bool load_element_info_from_xraylib<double>();

} //namespace data_struct

#else // _BUILD_WITH_XRAYLIB

namespace data_struct
{

template<typename T_real>
DLL_EXPORT bool load_element_info_from_xraylib()
{
    logE << "This build does not include xraylib. Rebuild with -DBUILD_WITH_XRAYLIB=ON to use --use-xraylib.\n";
    return false;
}

double xraylib_get_f2(int /*atomic_number*/, double /*energy_ev*/)
{
    return 0.0;
}

double xraylib_get_atomic_weight(int /*atomic_number*/)
{
    return 0.0;
}

template DLL_EXPORT bool load_element_info_from_xraylib<float>();
template DLL_EXPORT bool load_element_info_from_xraylib<double>();

} //namespace data_struct

#endif // _BUILD_WITH_XRAYLIB
