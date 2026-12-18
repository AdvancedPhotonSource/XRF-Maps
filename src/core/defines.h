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
#ifndef __XRF_DEFINES__
#define __XRF_DEFINES__

#include <chrono>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

#if defined _WIN32 || defined __CYGWIN__
  #pragma warning( disable : 4251 4127 4996 4505 4244 )
  #define DIR_END_CHAR '\\'
  #define DIR_END_CHAR_OPPOSITE '/'
  #ifdef BUILDING_DLL
    #ifdef __GNUC__
      #define DLL_EXPORT __attribute__ ((dllexport))
    #else
      #define DLL_EXPORT __declspec(dllexport) 
    #endif
  #else
    #ifdef __GNUC__
      #define DLL_EXPORT __attribute__ ((dllimport))
    #else
      #define DLL_EXPORT __declspec(dllimport) // Note: actually gcc seems to also supports this syntax.
    #endif
  #endif
  #define DLL_LOCAL
#else
  #define DIR_END_CHAR '/'
  #define DIR_END_CHAR_OPPOSITE '\\'
  #if __GNUC__ >= 4
    #define DLL_EXPORT __attribute__ ((visibility ("default")))
    #define DLL_LOCAL  __attribute__ ((visibility ("hidden")))
  #else
    #define DLL_EXPORT
    #define DLL_LOCAL
  #endif
#endif


#if defined _WIN32 || defined __CYGWIN__
#define TEMPLATE_CLASS_DLL_EXPORT template DLL_EXPORT class
#define TEMPLATE_STRUCT_DLL_EXPORT template DLL_EXPORT struct
#else
#define TEMPLATE_CLASS_DLL_EXPORT template class DLL_EXPORT
#define TEMPLATE_STRUCT_DLL_EXPORT template struct DLL_EXPORT
#endif

// A log statement builds its line in a local buffer and writes it once, under
// one lock, when the temporary dies at the end of the full expression.
//
// This replaces a macro that expanded to
//     now_c = ...; std::cout << std::put_time(std::localtime(&now_c), ...)
// which had four problems, all fixed here:
//  - std::localtime returns a pointer into a process wide static std::tm that
//    another thread could overwrite while put_time was still reading it. Every
//    thread pool worker logs, and the GAUSS_TAILS path logs once per pixel.
//  - now_c was a shared mutable written by every log statement in the
//    translation unit.
//  - a line was a chain of separate operator<< calls on std::cout, so output
//    from different threads interleaved mid line.
//  - it expanded to two statements, so `if (x) logI << "...";` guarded only the
//    assignment and logged unconditionally.
namespace logging
{

inline std::mutex& log_mutex()
{
    static std::mutex instance;
    return instance;
}

// Error tracking for the process exit code.
//
// Every logE line is recorded here as well as printed. main() reprints them as a
// summary at the end and returns the count as the exit status, so a run that logged
// errors but still finished cannot look successful to a caller or a batch script.
//
// These live in error_log.cpp inside libxrf_fit rather than being inline, deliberately:
// libxrf_io and libxrf_fit are shared libraries, and a function local static in an
// inline function is duplicated per module on Windows. Errors logged inside the
// libraries have to land in the same counter main() reads.

/// Records one finished error line. Called with log_mutex() already held.
DLL_EXPORT void record_error_line(const std::string& line);

/// Total errors logged, including any dropped from the stored list once it is full.
DLL_EXPORT size_t error_count();

/// The stored error lines, capped at max_stored_errors().
DLL_EXPORT std::vector<std::string> error_lines();

/// Cap on how many lines are kept for the summary. Counting is never capped.
DLL_EXPORT size_t max_stored_errors();

/// Resets the counter and the stored lines. Used by tests.
DLL_EXPORT void clear_errors();

/// Prints the error summary to stdout (nothing when there were none) and returns the
/// value main() should exit with: 0 for a clean run, otherwise the error count clamped
/// into 1..255 so it survives the POSIX & 0xFF truncation of an exit status.
DLL_EXPORT int report_error_summary();

class Log_Line
{
public:
    Log_Line(const char* level, const char* file, const char* func, int line, bool is_error = false)
        : _is_error(is_error)
    {
        const std::time_t now_c = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
        std::tm tm_buf{};
#if defined _WIN32 || defined __CYGWIN__
        localtime_s(&tm_buf, &now_c);
#else
        localtime_r(&now_c, &tm_buf);
#endif
        // put_time against our own tm, not the shared one localtime() hands out.
        _stream << std::put_time(&tm_buf, "[%F_%T]\t") << file << "::" << func << "():" << line << "\t" << level;
    }

    // Formatting happens in the constructor and in operator<<, outside the lock.
    // The lock covers only the single write of the finished line.
    ~Log_Line()
    {
        std::lock_guard<std::mutex> lock(log_mutex());
        const std::string line = _stream.str();
        std::cout << line;
        if (_is_error)
        {
            // Under the same lock as the write, so the recorded order matches the
            // printed order even with every thread pool worker logging.
            record_error_line(line);
        }
    }

    Log_Line(const Log_Line&) = delete;
    Log_Line& operator=(const Log_Line&) = delete;

    template<typename T>
    Log_Line& operator<<(const T& value)
    {
        _stream << value;
        return *this;
    }

    // std::endl, std::flush - these are templates, so the overload above cannot
    // deduce them from the overload set.
    Log_Line& operator<<(std::ostream& (*manip)(std::ostream&))
    {
        _stream << manip;
        return *this;
    }

private:
    std::ostringstream _stream;
    bool _is_error;
};

} // namespace logging

// Kept so any out of tree caller using the bare prefix still compiles; nothing
// in XRF-Maps or uProbeX uses it.
#define logit logging::Log_Line("", __FILE__, __FUNCTION__, __LINE__)
#define logit_s std::cout
#define logE logging::Log_Line("\033[1;31mError: \033[0;m", __FILE__, __FUNCTION__, __LINE__, true)
#define logW logging::Log_Line("\033[1;33mWarning: \033[0;m", __FILE__, __FUNCTION__, __LINE__)
#define logI logging::Log_Line("Info: ", __FILE__, __FUNCTION__, __LINE__)


template<typename T_real>
T_real parse_input_real(std::string value)
{
    if (std::is_same<T_real, float>::value)
    {
        return std::stof(value);
    }
    else if (std::is_same<T_real, double>::value)
    {
        return std::stod(value);
    }
}

constexpr auto CALIBRATION_CURVE_SIZE = 100;

//namespace keys
//{

constexpr auto AVOGADRO = 6.02204531e23;
constexpr auto HC_ANGSTROMS = 12398.52;
constexpr auto RE = 2.817938070e-13;		// in cm
constexpr auto ENERGY_RES_OFFSET = 150.0;
constexpr auto ENERGY_RES_SQRT = 12.0;
constexpr auto MIN_COUNTS_LIMIT_LOG = -11.0;
constexpr auto MAX_COUNTS_LIMIT_LOG = 20.0;
constexpr auto STEP_COUNTS_LIMIT_LOG = 0.0005;

/**
* @brief String defines for fit parameters string value pair.
*/
const std::string STR_FIT_SPEC_DIR = "fit_spectra";
const std::string STR_INT_SPEC_DIR = "integrate_spectra";
const std::string STR_FIT_PARAM_DIR = "fit_params";

const std::string STR_MAX_ENERGY_TO_FIT = "MAX_ENERGY_TO_FIT";
const std::string STR_MIN_ENERGY_TO_FIT = "MIN_ENERGY_TO_FIT";

const std::string STR_SI_ESCAPE = "SI_ESCAPE";
const std::string STR_GE_ESCAPE = "GE_ESCAPE";
const std::string STR_ESCAPE_LINEAR = "ESCAPE_LINEAR";
const std::string STR_PILEUP0 = "PILEUP0";
const std::string STR_PILEUP1 = "PILEUP1";
const std::string STR_PILEUP2 = "PILEUP2";
const std::string STR_PILEUP3 = "PILEUP3";
const std::string STR_PILEUP4 = "PILEUP4";
const std::string STR_PILEUP5 = "PILEUP5";
const std::string STR_PILEUP6 = "PILEUP6";
const std::string STR_PILEUP7 = "PILEUP7";
const std::string STR_PILEUP8 = "PILEUP8";

const std::string STR_NUM_ITR = "Num_Iter";
const std::string STR_RESIDUAL = "Fit_Residual";
const std::string STR_OUTCOME = "Fit_Outcome";
const std::string STR_CHISQUARE = "chisquare";
const std::string STR_CHISQRED = "chisqred";
const std::string STR_FREE_PARS = "free_pars";
const std::string STR_DETECTOR_ELEMENT = "DETECTOR_ELEMENT";
const std::string STR_BE_WINDOW_THICKNESS = "BE_WINDOW_THICKNESS";
const std::string STR_DET_CHIP_THICKNESS = "DET_CHIP_THICKNESS";
const std::string STR_GE_DEAD_LAYER = "GE_DEAD_LAYER";

//namespace gaussian_model
//{
const std::string STR_ENERGY_OFFSET = "ENERGY_OFFSET";
const std::string STR_ENERGY_SLOPE = "ENERGY_SLOPE";
const std::string STR_ENERGY_QUADRATIC = "ENERGY_QUADRATIC";

const std::string STR_FWHM_OFFSET = "FWHM_OFFSET";
const std::string STR_FWHM_FANOPRIME = "FWHM_FANOPRIME";

const std::string STR_COHERENT_SCT_ENERGY = "COHERENT_SCT_ENERGY";
const std::string STR_COHERENT_SCT_AMPLITUDE = "COHERENT_SCT_AMPLITUDE";

const std::string STR_COMPTON_ANGLE = "COMPTON_ANGLE";
const std::string STR_COMPTON_FWHM_CORR = "COMPTON_FWHM_CORR";
const std::string STR_COMPTON_AMPLITUDE = "COMPTON_AMPLITUDE";
const std::string STR_COMPTON_F_STEP = "COMPTON_F_STEP";
const std::string STR_COMPTON_F_TAIL = "COMPTON_F_TAIL";
const std::string STR_COMPTON_GAMMA = "COMPTON_GAMMA";
const std::string STR_COMPTON_HI_F_TAIL = "COMPTON_HI_F_TAIL";
const std::string STR_COMPTON_HI_GAMMA = "COMPTON_HI_GAMMA";

const std::string STR_SNIP_WIDTH = "SNIP_WIDTH";
const std::string STR_FIT_SNIP_WIDTH = "FIT_SNIP_WIDTH";

const std::string STR_F_STEP_OFFSET = "F_STEP_OFFSET";
const std::string STR_F_STEP_LINEAR = "F_STEP_LINEAR";
const std::string STR_F_STEP_QUADRATIC = "F_STEP_QUADRATIC";

const std::string STR_F_TAIL_OFFSET = "F_TAIL_OFFSET";
const std::string STR_F_TAIL_LINEAR = "F_TAIL_LINEAR";
const std::string STR_F_TAIL_QUADRATIC = "F_TAIL_QUADRATIC";

const std::string STR_GAMMA_OFFSET = "GAMMA_OFFSET";
const std::string STR_GAMMA_LINEAR = "GAMMA_LINEAR";
const std::string STR_GAMMA_QUADRATIC = "GAMMA_QUADRATIC";

const std::string STR_KB_F_TAIL_OFFSET = "KB_F_TAIL_OFFSET";
const std::string STR_KB_F_TAIL_LINEAR = "KB_F_TAIL_LINEAR";
const std::string STR_KB_F_TAIL_QUADRATIC = "KB_F_TAIL_QUADRATIC";

const std::string STR_SUM_ELASTIC_INELASTIC_AMP = "Sum_Elastic_Inelastic";

const std::string STR_TOTAL_FLUORESCENCE_YIELD = "Total_Fluorescence_Yield";

const std::string STR_FIT_ROI = "ROI";
const std::string STR_FIT_SVD = "SVD";
const std::string STR_FIT_NNLS = "NNLS";
const std::string STR_FIT_GPU_NNLS = "GPU_NNLS";
const std::string STR_FIT_GAUSS_MATRIX = "Fitted";
const std::string STR_FIT_GAUSS_TAILS = "gaussian_parameter";
const std::string STR_FIT_GAUSS_NNLS_TAILS = "Hybrid_NNLS";

const std::string STR_SCAN_TYPE_POLAR_XANES = "POLAR_XANES";
const std::string STR_SCAN_TYPE_2D_MAP = "XRF_MAPS";
const std::string STR_SCAN_TYPE_XRF_SINGLE_MCA = "XRF_SINGLE_MCA";
const std::string STR_SCAN_TYPE_2D_EMD = "XRF_2D_EMD";
const std::string STR_SCAN_TYPE_TIME_BASED_2D_MAP = "TIME_BASED_XRF_MAPS";

const std::string STR_SR_CURRENT = "SR_Current";
const std::string STR_US_IC = "US_IC";
const std::string STR_US_IC_FULL = "UPSTREAM_IONCHAMBER";
const std::string STR_US_FM = "US_FM";
const std::string STR_DS_IC = "DS_IC";
const std::string STR_DS_IC_FULL = "DOWNSTREAM_IONCHAMBER";
const std::string STR_CFG_2 = "CFG_2";
const std::string STR_CFG_3 = "CFG_3";
const std::string STR_CFG_4 = "CFG_4";
const std::string STR_CFG_5 = "CFG_5";

const std::string STR_POLARITY_PATTERN = "POLARITY_PATTERN";

const std::string STR_SCALER_OVERRIDE = "SCALER_OVERRIDE";
const std::string STR_TIME_NORM_SCALER_OVERRIDE = "TIME_NORMALIZED_SCALER_OVERRIDE";

const std::string STR_K_A_LINES = "K Alpha";
const std::string STR_K_B_LINES = "K Beta";
const std::string STR_L_LINES = "L Lines";
const std::string STR_M_LINES = "M Lines";
const std::string STR_STEP_LINES = "Step";
const std::string STR_TAIL_LINES = "Tail";
const std::string STR_ELASTIC_LINES = "Elastic";
const std::string STR_COMPTON_LINES = "Compton";
const std::string STR_PILEUP_LINES = "Pile Up";
const std::string STR_ESCAPE_LINES = "Escape";

const std::string STR_INT_SPEC = "Integrated_Spectra";
const std::string STR_FIT_INT_SPEC = "Fitted_Integrated_Spectra";
const std::string STR_MAX_CHANNELS_INT_SPEC = "Max_Channels_Integrated_Spectra";
const std::string STR_MAX10_INT_SPEC = "Max_10_Channels_Integrated_Spectra";
const std::string STR_FIT_INT_BACKGROUND = "FIT_Integrated_Background";

const std::string STR_CALIB_CURVE = "Calibration_Curve_";
const std::string STR_CALIB_LABELS = "Calibration_Curve_Labels";

const std::string STR_ELEMENT_INFO_VALUES = "_Element_Info_Values";
const std::string STR_ELEMENT_INFO_INDEX = "_Element_Info_Index";
const std::string STR_ELEMENT_INFO_NAMES = "_Element_Info_Names";

const std::string STR_BEAMLINES = "BeamLines";
const std::string STR_SCALERS = "Scalers";
const std::string STR_TIME_NORMALIZED_SCALERS = "TimeNormalizedScalers";
const std::string STR_SUMMED_SCALERS = "Summed_Scalers";
const std::string STR_TIMING = "Timing";
const std::string STR_ELT = "ELT";
const std::string STR_ERT = "ERT";
const std::string STR_ICR = "ICR";
const std::string STR_OCR = "OCR";
const std::string STR_DEAD_TIME = "Dead_Time";

const std::string STR_GENERAL_BEAMLINE = "General";

const std::string STR_ENERGY = "Energy";
const std::string STR_ENERGY_CALIB = "Energy_Calibration";

const std::string STR_ELAPSED_REAL_TIME = "Elapsed_Realtime";
const std::string STR_ELAPSED_LIVE_TIME = "Elapsed_Livetime";
const std::string STR_INPUT_COUNTS = "Input_Counts";
const std::string STR_OUTPUT_COUNTS = "Output_Counts";

const std::string STR_MAPS = "MAPS";
const std::string STR_SCAN = "Scan";
const std::string STR_INTERFEROMETER = "Interferometer";
const std::string STR_SPECTRA = "Spectra";
const std::string STR_LHCP_SPECTRA = "LHCP_Spectra";
const std::string STR_RHCP_SPECTRA = "RHCP_Spectra";
const std::string STR_VERSION = "version";
const std::string STR_XRF_ANALYZED = "XRF_Analyzed";
const std::string STR_COUNTS_PER_SEC = "Counts_Per_Sec";
const std::string STR_CHANNEL_NAMES = "Channel_Names";
const std::string STR_CHANNEL_UNITS = "Channel_Units";
const std::string STR_FIT_PARAMETERS_OVERRIDE = "Fit_Parameters_Override";
const std::string STR_FIT_PARAMETERS = "Fit_Parameters";
const std::string STR_BRANCHING_RATIOS = "Brancing_Ratios";
const std::string STR_K_SHELL = "K_Shell";
const std::string STR_L_SHELL = "L_Shell";
const std::string STR_M_SHELL = "M_Shell";
const std::string STR_L_FAMILY = "L_Family";

const std::string STR_QUANTIFICATION = "Quantification";
const std::string STR_CALIBRATION = "Calibration";
const std::string STR_NUMBER_OF_STANDARDS = "Number_Of_Standards";
const std::string STR_ELEMENT_WEIGHTS = "Element_Weights";
const std::string STR_ELEMENT_WEIGHTS_NAMES = "Element_Weights_Names";
const std::string STR_STANDARD_NAME = "Standard_Name";

const std::string STR_Y_AXIS = "y_axis";
const std::string STR_X_AXIS = "x_axis";
const std::string STR_REQUESTED_ROWS = "requested_rows";
const std::string STR_REQUESTED_COLS = "requested_cols";
const std::string STR_THETA = "theta";
const std::string STR_SCAN_TIME_STAMP = "scan_time_stamp";
const std::string STR_XRF_SCAN_TYPE = "scan_type";
const std::string STR_NAME = "name";
const std::string STR_SCAN_METADATA = "scan_metadata";

const std::string STR_EXTRA_PVS = "Extra_PVs";
const std::string STR_NAMES = "Names";
const std::string STR_VALUES = "Values";
const std::string STR_DESCRIPTION = "Description";
const std::string STR_UNIT = "Unit";
const std::string STR_UNITS = "Units";

const std::string STR_US_AMP = "us_amp";
const std::string STR_DS_AMP = "ds_amp";
const std::string STR_US_AMP_NUM = "us_amp_num";
const std::string STR_DS_AMP_NUM = "ds_amp_num";
const std::string STR_US_AMP_UNIT = "us_amp_unit";
const std::string STR_DS_AMP_UNIT = "ds_amp_unit";
const std::string STR_US_AMP_NUM_UPPR = "US_AMP_NUM";
const std::string STR_DS_AMP_NUM_UPPR = "DS_AMP_NUM";
const std::string STR_US_AMP_UNIT_UPPR = "US_AMP_UNIT";
const std::string STR_DS_AMP_UNIT_UPPR = "DS_AMP_UNIT";

const std::string STR_NBS_1832 = "nbs1832";

const std::string STR_FIXED = "fixed";
const std::string STR_LIMITED_LO_HI = "limit_lo_hi";
const std::string STR_LIMITED_LO = "limit_lo";
const std::string STR_LIMITED_HI = "limit_hi";
const std::string STR_FIT = "fit";

const std::string STR_CUSTOM_EL_REGION = "CUSTOM_ELEMENT_REGION";

const std::string STR_ABS_IC = "abs_ic";
const std::string STR_ABS_CFG = "abs_cfg";
const std::string STR_H_DPC_CFG = "H_dpc_cfg";
const std::string STR_V_DPC_CFG = "V_dpc_cfg";
const std::string STR_DIA1_DPC_CFG = "dia1_dpc_cfg";
const std::string STR_DIA2_DPC_CFG = "dia2_dpc_cfg";

// ROI
const std::string STR_MAPS_ROIS = "MAPS_ROIS";
const std::string STR_MAP_ROI_NAME = "Name";
const std::string STR_MAP_ROI_COLOR = "Color";
const std::string STR_MAP_ROI_COLOR_ALPHA = "Color_Alpha";
const std::string STR_MAP_ROI_PIXEL_LOC = "Pixel_Loc";
const std::string STR_MAP_ROI_INT_SPEC = "Integrated_Spectras";
const std::string STR_MAP_ROI_INT_SPEC_FILENAME = "File_Name";

// BNL NSLS II
const std::string STR_BNL_PARAM_DWELL = "param_dwell";
const std::string STR_BNL_INCIDENT_ENERGY = "instrument_mono_incident_energy";

//Xspress3 scaler names
const std::string STR_ARRAY_COUNTER = "array_counter";
const std::string STR_RESET_TICKS = "reset_ticks";
const std::string STR_RESET_COUNT = "reset_count";
const std::string STR_EVENT_WIDTH = "event_width";
const std::string STR_WINDOW0 = "window0";
const std::string STR_WINDOW1 = "window1";
const std::string STR_DEADTIME_PERC = "dead_time_percent";
const std::string STR_DEADTIME_FACT = "dead_time_factor";


const std::string STR_ISN_DETECTOR = "ISN_XRF_DETECTOR";
const std::string STR_ISN_DETECTOR_ME7 = "ME7";
const std::string STR_ISN_DETECTOR_RAYSPEC = "RAYSPEC";

const std::string STR_SOFTWARE_VERSION =  "Software_Version";
//}

//}// namespace keys




#endif
