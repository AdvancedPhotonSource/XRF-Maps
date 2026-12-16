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

#ifndef Element_Info_Xraylib_H
#define Element_Info_Xraylib_H

#include "core/defines.h"
#include "data_struct/element_info.h"

namespace data_struct
{

/// Fills the Element_Info_Map<T_real> singleton from xraylib instead of
/// reference/xrf_library.csv and reference/henke.xdr, and turns on the xraylib mode
/// (see set_use_xraylib) so the scattering factors are evaluated through xraylib too.
///
/// Emission line energies and absorption edges come back in keV, matching the units the
/// CSV uses. The Henke f1/f2 grids are deliberately left empty: xraylib computes f' and
/// f'' at whatever energy is asked for, so Element_Info::get_f2 and calc_beta call it
/// directly rather than interpolating a table.
///
/// Returns false, and changes nothing, in a build without BUILD_WITH_XRAYLIB.
///
/// Call this once at start-up before any worker threads exist.
template<typename T_real>
DLL_EXPORT bool load_element_info_from_xraylib();

/// Thin wrappers around the handful of xraylib calls that element_info.cpp needs.
///
/// They exist so that element_info_xraylib.cpp stays the only translation unit that
/// includes <xraylib.h>: that header defines K_SHELL as a macro, which collides with
/// the data_struct::Electron_Shell::K_SHELL enumerator and breaks any file that uses
/// both. Both functions return 0 in a build without BUILD_WITH_XRAYLIB.

/// Henke-convention f2 (= -f'', a positive number) for `atomic_number` at
/// `energy_ev` electron-volts. Callers work in eV; xraylib works in keV.
DLL_EXPORT double xraylib_get_f2(int atomic_number, double energy_ev);

/// Atomic weight of `atomic_number` in g/mol.
DLL_EXPORT double xraylib_get_atomic_weight(int atomic_number);

} //namespace data_struct

#endif // Element_Info_Xraylib_H
