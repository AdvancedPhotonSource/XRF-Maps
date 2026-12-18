// Unit tests for the fitting routines in src/fitting/routines.
//
// Covers:
//   - Base_Fit_Routine interface: get_name(), supports_batch(),
//     preferred_batch_size(), the default fit_spectra_batch() walker, and
//     dispatch through a Base_Fit_Routine<T_real>*
//   - ROI_Fit_Routine        : region sums, ROI clamping, per shell ROIs
//   - NNLS_Fit_Routine       : amplitude recovery, non negativity, integrated
//                              spectra accumulation, fit_spectrum_model()
//   - SVD_Fit_Routine        : amplitude recovery and residual reporting
//   - Matrix_Optimized_Fit_Routine : model_spectrum(), optimizer driven fit,
//                              integrated / max channel accessors
//   - Param_Optimized_Fit_Routine  : fit_spectra(), fit_spectra_parameters(),
//                              the all zero spectrum short circuit, no optimizer
//   - Hybrid_Param_NNLS_Fit_Routine: fit_spectra_parameters() and its callback
//
// The GPU routine is deliberately not exercised: its numerics depend on a Metal
// device that may be absent or non deterministic in CI.
//
// Everything is synthetic: a spectrum is built by summing Gaussian lines with
// known integrals, so "did the routine recover the counts" is a real assertion
// rather than a smoke test. No reference data files and no datasets are read.

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "data_struct/element_info.h"
#include "data_struct/fit_element_map.h"
#include "data_struct/fit_parameters.h"
#include "data_struct/spectra.h"
#include "fitting/models/gaussian_model.h"
#include "fitting/optimizers/nlopt_optimizer.h"
#include "fitting/routines/base_fit_routine.h"
#include "fitting/routines/hybrid_param_nnls_fit_routine.h"
#include "fitting/routines/matrix_optimized_fit_routine.h"
#include "fitting/routines/nnls_fit_routine.h"
#include "fitting/routines/param_optimized_fit_routine.h"
#include "fitting/routines/roi_fit_routine.h"
#include "fitting/routines/svd_fit_routine.h"

using namespace data_struct;
using namespace fitting::models;
using namespace fitting::optimizers;
using namespace fitting::routines;

namespace
{

const double kEnergyOffset = 0.0;
const double kEnergySlope = 0.02;   // keV per channel
const size_t kNumChannels = 400;    // 0 .. 7.98 keV
const double kIncidentEnergy = 7.5;

const double kFeEnergy = 6.4;
const double kCaEnergy = 3.69;

// Truth amplitudes (log10 of counts) used to build the synthetic spectrum.
const double kFeAmplitude = 3.0;        // 1000 counts
const double kCaAmplitude = 2.5;        // ~316 counts
const double kScatterAmplitude = 1.0;   // 10 counts each

// ------------------------------------------------------------------
// Synthetic element database (see test_gaussian_model.cpp for the rationale)
// ------------------------------------------------------------------

std::vector<float>* synthetic_henke_grid()
{
    static std::vector<float> grid = { 10.0f, 30000.0f };
    return &grid;
}

template<typename T>
std::vector<std::unique_ptr<Element_Info<T>>>& element_info_registry()
{
    static std::vector<std::unique_ptr<Element_Info<T>>> registry;
    return registry;
}

template<typename T>
Element_Info<T>* synthetic_detector_element()
{
    static Element_Info<T>* detector = nullptr;
    if (detector == nullptr)
    {
        auto owned = std::make_unique<Element_Info<T>>();
        detector = owned.get();
        detector->number = 14;
        detector->name = "Si";
        detector->mass = (T)28.0855;
        detector->density = (T)2.33;
        detector->energies = synthetic_henke_grid();
        detector->f1_atomic_scattering_real = { 1.0f, 1.0f };
        detector->f2_atomic_scattering_imaginary = { 1.0f, 0.01f };
        element_info_registry<T>().push_back(std::move(owned));
    }
    return detector;
}

template<typename T>
std::shared_ptr<Fit_Element_Map<T>> make_single_line_element(const std::string& name,
                                                             int z,
                                                             T line_energy_kev)
{
    auto owned = std::make_unique<Element_Info<T>>();
    Element_Info<T>* info = owned.get();
    info->number = z;
    info->name = name;
    info->mass = (T)(2 * z);
    info->density = (T)1.0;
    info->energies = synthetic_henke_grid();
    info->xrf["ka1"] = line_energy_kev;
    info->xrf["ka2"] = (T)0.0;
    info->xrf["kb1"] = (T)0.0;
    info->xrf["kb2"] = (T)0.0;
    info->xrf_abs_yield["ka1"] = (T)1.0;
    info->bindingE["K"] = (T)1.0;
    element_info_registry<T>().push_back(std::move(owned));

    auto element = std::make_shared<Fit_Element_Map<T>>(name, info);
    element->init_energy_ratio_for_detector_element(synthetic_detector_element<T>());
    return element;
}

// Tail/step contributions off, so a modeled element line integrates to exactly
// 10^amplitude counts.
template<typename T>
Fit_Parameters<T> clean_params(Gaussian_Model<T>& model)
{
    Fit_Parameters<T> fp = model.fit_parameters();
    fp[STR_ENERGY_OFFSET].value = (T)kEnergyOffset;
    fp[STR_ENERGY_SLOPE].value = (T)kEnergySlope;
    fp[STR_ENERGY_QUADRATIC].value = (T)0.0;
    fp[STR_COHERENT_SCT_ENERGY].value = (T)kIncidentEnergy;
    fp[STR_COHERENT_SCT_AMPLITUDE].value = (T)0.0;
    fp[STR_COMPTON_AMPLITUDE].value = (T)0.0;
    fp[STR_COMPTON_F_STEP].value = (T)0.0;
    fp[STR_COMPTON_F_TAIL].value = (T)0.0;
    fp[STR_COMPTON_HI_F_TAIL].value = (T)0.0;
    fp[STR_F_STEP_OFFSET].value = (T)0.0;
    fp[STR_F_STEP_LINEAR].value = (T)0.0;
    fp[STR_F_TAIL_OFFSET].value = (T)0.0;
    fp[STR_F_TAIL_LINEAR].value = (T)0.0;
    fp[STR_KB_F_TAIL_OFFSET].value = (T)0.0;
    fp[STR_KB_F_TAIL_LINEAR].value = (T)0.0;
    fp[STR_SI_ESCAPE].value = (T)0.0;
    fp[STR_ESCAPE_LINEAR].value = (T)0.0;
    return fp;
}

Range full_range()
{
    return Range(0, kNumChannels - 1);
}

// ------------------------------------------------------------------
// Fixture: a calibrated Gaussian model, two single line elements, and a
// synthetic spectrum whose element counts are known exactly.
// ------------------------------------------------------------------

class FitRoutineTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        _model.reset_to_default_fit_params();
        Fit_Parameters<double> cfg = clean_params(_model);
        _model.update_fit_params_values(&cfg);

        _fe = make_single_line_element<double>("Fe", 26, kFeEnergy);
        _ca = make_single_line_element<double>("Ca", 20, kCaEnergy);
        _elements["Fe"] = _fe;
        _elements["Ca"] = _ca;

        _zero_background = ArrayTr<double>::Zero(kNumChannels);

        Fit_Parameters<double> truth = clean_params(_model);
        truth.add_parameter(Fit_Param<double>("Fe", kFeAmplitude));
        truth.add_parameter(Fit_Param<double>("Ca", kCaAmplitude));
        truth[STR_COHERENT_SCT_AMPLITUDE].value = kScatterAmplitude;
        truth[STR_COMPTON_AMPLITUDE].value = kScatterAmplitude;
        _spectra = _model.model_spectrum(&truth, &_elements, nullptr, full_range());

        _zero_spectra = Spectra<double>(kNumChannels);
        _zero_spectra.setZero();

        _optimizer.set_algorithm("LN_SBPLX");
        _optimizer.set_options({ { STR_OPT_MAXITER, 800.0 } });
    }

    double fe_counts() const { return std::pow(10.0, kFeAmplitude); }
    double ca_counts() const { return std::pow(10.0, kCaAmplitude); }
    double scatter_counts() const { return std::pow(10.0, kScatterAmplitude); }

    Gaussian_Model<double> _model;
    NLOPT_Optimizer<double> _optimizer;
    std::shared_ptr<Fit_Element_Map<double>> _fe;
    std::shared_ptr<Fit_Element_Map<double>> _ca;
    Fit_Element_Map_Dict<double> _elements;
    Spectra<double> _spectra;
    Spectra<double> _zero_spectra;
    ArrayTr<double> _zero_background;
};

} // namespace

// ============================================================
// Base_Fit_Routine interface
// ============================================================

TEST(BaseFitRoutine, RoutineNames)
{
    ROI_Fit_Routine<double> roi;
    NNLS_Fit_Routine<double> nnls;
    SVD_Fit_Routine<double> svd;
    Matrix_Optimized_Fit_Routine<double> matrix;
    Param_Optimized_Fit_Routine<double> param;
    Hybrid_Param_NNLS_Fit_Routine<double> hybrid;

    EXPECT_EQ(roi.get_name(), STR_FIT_ROI);
    EXPECT_EQ(nnls.get_name(), STR_FIT_NNLS);
    EXPECT_EQ(svd.get_name(), STR_FIT_SVD);
    EXPECT_EQ(matrix.get_name(), STR_FIT_GAUSS_MATRIX);
    EXPECT_EQ(param.get_name(), STR_FIT_GAUSS_TAILS);
    EXPECT_EQ(hybrid.get_name(), STR_FIT_GAUSS_NNLS_TAILS);
}

TEST(BaseFitRoutine, NamesAreReachableThroughTheBasePointer)
{
    ROI_Fit_Routine<double> roi;
    NNLS_Fit_Routine<double> nnls;
    SVD_Fit_Routine<double> svd;

    std::vector<Base_Fit_Routine<double>*> routines = { &roi, &nnls, &svd };
    std::vector<std::string> names;
    for (auto* routine : routines)
    {
        names.push_back(routine->get_name());
        EXPECT_FALSE(routine->supports_batch());
        EXPECT_EQ(routine->preferred_batch_size(), 1);
    }

    EXPECT_EQ(names[0], STR_FIT_ROI);
    EXPECT_EQ(names[1], STR_FIT_NNLS);
    EXPECT_EQ(names[2], STR_FIT_SVD);
}

TEST(BaseFitRoutine, DeletingThroughTheBasePointerIsSafe)
{
    Base_Fit_Routine<double>* routine = new NNLS_Fit_Routine<double>();
    EXPECT_EQ(routine->get_name(), STR_FIT_NNLS);
    EXPECT_NO_THROW(delete routine);
}

TEST_F(FitRoutineTest, DefaultBatchWalkerFitsEverySpectrum)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);
    roi.initialize(_model, &_elements, full_range(), nullptr);

    std::vector<const Spectra<double>*> batch = { &_spectra, &_spectra };
    std::vector<std::unordered_map<std::string, double>> out;

    roi.fit_spectra_batch(_model, batch, &_elements, out);

    ASSERT_EQ(out.size(), (size_t)2);
    for (const auto& counts : out)
    {
        EXPECT_TRUE(counts.contains("Fe"));
        EXPECT_TRUE(counts.contains("Ca"));
    }
    EXPECT_DOUBLE_EQ(out[0].at("Fe"), out[1].at("Fe"));
}

TEST_F(FitRoutineTest, DefaultBatchWalkerSkipsNullAndEmptySpectra)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    Spectra<double> empty(0);
    std::vector<const Spectra<double>*> batch = { &_spectra, nullptr, &empty };
    std::vector<std::unordered_map<std::string, double>> out;

    roi.fit_spectra_batch(_model, batch, &_elements, out);

    ASSERT_EQ(out.size(), (size_t)3);
    EXPECT_FALSE(out[0].empty());
    EXPECT_TRUE(out[1].empty());
    EXPECT_TRUE(out[2].empty());
}

TEST_F(FitRoutineTest, BatchWalkerClearsPreviousResults)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    std::vector<std::unordered_map<std::string, double>> out;
    out.resize(9);
    out[0]["stale"] = 1.0;

    std::vector<const Spectra<double>*> batch = { &_spectra };
    roi.fit_spectra_batch(_model, batch, &_elements, out);

    ASSERT_EQ(out.size(), (size_t)1);
    EXPECT_FALSE(out[0].contains("stale"));
}

// ============================================================
// ROI_Fit_Routine
//
// The explicit set_fit_separate_shells() calls below are kept because each test
// states which mode it exercises, not because the flag needs initialising: it is
// declared `bool _separate_shells = false;` and defaults to false (see
// RoiSeparateShellsDefaultsToFalse).
// ============================================================

TEST_F(FitRoutineTest, RoiSumsTheExpectedChannelWindow)
{
    // Centre 6.4 keV, width = int(sqrt(150^2 + (6.4*12)^2)) / 2000 = 0.084 keV,
    // so the window is channels round(6.316/0.02)=316 .. round(6.484/0.02)=324,
    // i.e. exactly 9 channels.
    auto roi_element = std::make_shared<Fit_Element_Map<double>>("Fe_roi", 6.4, 1.0);
    EXPECT_NEAR(roi_element->center(), 6.4, 1e-12);
    EXPECT_NEAR(roi_element->width(), 0.084, 1e-12);

    Fit_Element_Map_Dict<double> elements;
    elements["Fe_roi"] = roi_element;

    Spectra<double> flat(kNumChannels);
    flat.setConstant(1.0);

    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);
    roi.initialize(_model, &elements, full_range(), nullptr);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = roi.fit_spectra(_model, &flat, &elements, out);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::CONVERGED);
    ASSERT_TRUE(out.contains("Fe_roi"));
    EXPECT_DOUBLE_EQ(out.at("Fe_roi"), 9.0);
}

TEST_F(FitRoutineTest, RoiCapturesMostOfAGaussianLine)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);
    roi.initialize(_model, &_elements, full_range(), nullptr);

    std::unordered_map<std::string, double> out;
    roi.fit_spectra(_model, &_spectra, &_elements, out);

    ASSERT_TRUE(out.contains("Fe"));
    ASSERT_TRUE(out.contains("Ca"));
    // A +/- 0.084 keV window around a sigma ~0.06 keV line holds most but not
    // all of the counts, and nothing else overlaps it.
    EXPECT_GT(out.at("Fe"), 0.6 * fe_counts());
    EXPECT_LT(out.at("Fe"), 1.05 * fe_counts());
    EXPECT_GT(out.at("Ca"), 0.6 * ca_counts());
    EXPECT_LT(out.at("Ca"), 1.05 * ca_counts());
}

TEST_F(FitRoutineTest, RoiIsLinearInTheSpectrum)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    Spectra<double> doubled = _spectra;
    doubled *= 2.0;

    std::unordered_map<std::string, double> single;
    std::unordered_map<std::string, double> twice;
    roi.fit_spectra(_model, &_spectra, &_elements, single);
    roi.fit_spectra(_model, &doubled, &_elements, twice);

    EXPECT_NEAR(twice.at("Fe"), 2.0 * single.at("Fe"), 1e-9);
    EXPECT_NEAR(twice.at("Ca"), 2.0 * single.at("Ca"), 1e-9);
}

TEST_F(FitRoutineTest, RoiOnAnAllZeroSpectrumGivesZeroCounts)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    std::unordered_map<std::string, double> out;
    roi.fit_spectra(_model, &_zero_spectra, &_elements, out);

    EXPECT_DOUBLE_EQ(out.at("Fe"), 0.0);
    EXPECT_DOUBLE_EQ(out.at("Ca"), 0.0);
}

TEST_F(FitRoutineTest, RoiClampsAWindowPastTheEndOfTheSpectrum)
{
    // Centre 9.0 keV is beyond the 7.98 keV top of the range, so the window is
    // clamped to the last two channels.
    auto high = std::make_shared<Fit_Element_Map<double>>("High", 9.0, 1.0);
    Fit_Element_Map_Dict<double> elements;
    elements["High"] = high;

    Spectra<double> flat(kNumChannels);
    flat.setConstant(1.0);

    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    std::unordered_map<std::string, double> out;
    roi.fit_spectra(_model, &flat, &elements, out);

    ASSERT_TRUE(out.contains("High"));
    EXPECT_DOUBLE_EQ(out.at("High"), 2.0);
}

TEST_F(FitRoutineTest, RoiSeparateShellsAddsPerShellKeys)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(true);

    std::unordered_map<std::string, double> out;
    roi.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_TRUE(out.contains("Fe"));
    EXPECT_TRUE(out.contains("Fe_ka2"));
    EXPECT_TRUE(out.contains("Fe_kb1"));
    EXPECT_TRUE(out.contains("Fe_kb2"));
    EXPECT_TRUE(out.contains("Ca_ka2"));
}

TEST_F(FitRoutineTest, RoiSeparateShellsOffProducesOnlyElementKeys)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    std::unordered_map<std::string, double> out;
    roi.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_EQ(out.size(), (size_t)2);
    EXPECT_TRUE(out.contains("Fe"));
    EXPECT_TRUE(out.contains("Ca"));
}

TEST_F(FitRoutineTest, RoiInitializeIsANoOp)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    std::unordered_map<std::string, double> before;
    roi.fit_spectra(_model, &_spectra, &_elements, before);

    EXPECT_NO_THROW(roi.initialize(_model, &_elements, Range(5, 9), nullptr));

    std::unordered_map<std::string, double> after;
    roi.fit_spectra(_model, &_spectra, &_elements, after);

    EXPECT_DOUBLE_EQ(before.at("Fe"), after.at("Fe"));
}

TEST_F(FitRoutineTest, RoiSkipsNullElementEntries)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    elements["Null"] = nullptr;

    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    std::unordered_map<std::string, double> out;
    EXPECT_NO_THROW(roi.fit_spectra(_model, &_spectra, &elements, out));

    EXPECT_TRUE(out.contains("Fe"));
    EXPECT_FALSE(out.contains("Null"));
}

// ROI_Fit_Routine's constructor used to leave _separate_shells uninitialised, so
// fit_spectra() read an indeterminate bool unless set_fit_separate_shells() had
// been called first. The member is now declared `bool _separate_shells = false;`
// (src/fitting/routines/roi_fit_routine.h:88), so a freshly constructed routine
// reports only the per-element keys. There is no getter, so assert it through
// the behaviour the flag controls.
TEST_F(FitRoutineTest, RoiSeparateShellsDefaultsToFalse)
{
    ROI_Fit_Routine<double> roi;   // deliberately no set_fit_separate_shells()

    std::unordered_map<std::string, double> out;
    roi.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_EQ(out.size(), (size_t)2);
    EXPECT_TRUE(out.contains("Fe"));
    EXPECT_TRUE(out.contains("Ca"));
    EXPECT_FALSE(out.contains("Fe_ka2"));
    EXPECT_FALSE(out.contains("Ca_ka2"));
}

// n_mca_channels - 2 used to underflow for a spectrum shorter than two channels
// (the two ROI clamp sites in src/fitting/routines/roi_fit_routine.cpp), which
// then fed ~4.29e9 into Spectra::segment() and read far out of bounds - this
// test used to crash rather than fail. fit_spectra() now returns early for
// n_mca_channels < 2, writing 0.0 for every element and returning STOPPED, and
// `left_roi = (right_roi > 0) ? right_roi - 1 : 0;` guards the other underflow.
TEST_F(FitRoutineTest, RoiReturnsZeroCountsForSpectraShorterThanTwoChannels)
{
    ROI_Fit_Routine<double> roi;
    roi.set_fit_separate_shells(false);

    Spectra<double> no_channels(0);
    std::unordered_map<std::string, double> empty_out;
    OPTIMIZER_OUTCOME empty_outcome =
        roi.fit_spectra(_model, &no_channels, &_elements, empty_out);

    EXPECT_EQ(empty_outcome, OPTIMIZER_OUTCOME::STOPPED);
    ASSERT_EQ(empty_out.size(), (size_t)2);
    EXPECT_DOUBLE_EQ(empty_out.at("Fe"), 0.0);
    EXPECT_DOUBLE_EQ(empty_out.at("Ca"), 0.0);

    Spectra<double> one_channel(1);
    one_channel.setConstant(5.0);
    std::unordered_map<std::string, double> single_out;
    OPTIMIZER_OUTCOME single_outcome =
        roi.fit_spectra(_model, &one_channel, &_elements, single_out);

    EXPECT_EQ(single_outcome, OPTIMIZER_OUTCOME::STOPPED);
    ASSERT_EQ(single_out.size(), (size_t)2);
    EXPECT_DOUBLE_EQ(single_out.at("Fe"), 0.0);
    EXPECT_DOUBLE_EQ(single_out.at("Ca"), 0.0);

    // Two channels is the shortest spectrum the clamp can handle; it must still
    // integrate rather than bail out.
    Spectra<double> two_channels(2);
    two_channels.setConstant(5.0);
    std::unordered_map<std::string, double> two_out;
    OPTIMIZER_OUTCOME two_outcome =
        roi.fit_spectra(_model, &two_channels, &_elements, two_out);

    EXPECT_EQ(two_outcome, OPTIMIZER_OUTCOME::CONVERGED);
    ASSERT_TRUE(two_out.contains("Fe"));
    EXPECT_GE(two_out.at("Fe"), 0.0);
}

// ============================================================
// NNLS_Fit_Routine
// ============================================================

TEST_F(FitRoutineTest, NnlsRecoversKnownElementCounts)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = nnls.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::FAILED);
    ASSERT_TRUE(out.contains("Fe"));
    ASSERT_TRUE(out.contains("Ca"));
    EXPECT_NEAR(out.at("Fe"), fe_counts(), fe_counts() * 0.02);
    EXPECT_NEAR(out.at("Ca"), ca_counts(), ca_counts() * 0.02);
}

TEST_F(FitRoutineTest, NnlsAlsoReportsTheScatterAmplitudes)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &_spectra, &_elements, out);

    ASSERT_TRUE(out.contains(STR_COHERENT_SCT_AMPLITUDE));
    ASSERT_TRUE(out.contains(STR_COMPTON_AMPLITUDE));
    EXPECT_NEAR(out.at(STR_COHERENT_SCT_AMPLITUDE), scatter_counts(),
                scatter_counts() * 0.3);
    EXPECT_NEAR(out.at(STR_COMPTON_AMPLITUDE), scatter_counts(),
                scatter_counts() * 0.3);
}

TEST_F(FitRoutineTest, NnlsReportsIterationsAndResidual)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &_spectra, &_elements, out);

    ASSERT_TRUE(out.contains(STR_NUM_ITR));
    ASSERT_TRUE(out.contains(STR_RESIDUAL));
    EXPECT_GE(out.at(STR_NUM_ITR), 0.0);
    EXPECT_TRUE(std::isfinite(out.at(STR_RESIDUAL)));
}

TEST_F(FitRoutineTest, NnlsNeverReturnsNegativeCounts)
{
    // A spectrum built from a line that is not in the element list forces the
    // solver towards a poor fit; the non negativity constraint must still hold.
    auto other = make_single_line_element<double>("Zn", 30, 5.0);
    Fit_Element_Map_Dict<double> truth_elements;
    truth_elements["Zn"] = other;

    Fit_Parameters<double> truth = clean_params(_model);
    truth.add_parameter(Fit_Param<double>("Zn", 3.0));
    Spectra<double> mismatched = _model.model_spectrum(&truth, &truth_elements, nullptr,
                                                        full_range());

    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &mismatched, &_elements, out);

    for (const auto& itr : out)
    {
        if (itr.first == STR_NUM_ITR || itr.first == STR_RESIDUAL)
        {
            continue;
        }
        EXPECT_GE(itr.second, 0.0) << "negative count for " << itr.first;
    }
}

TEST_F(FitRoutineTest, NnlsOnAnAllZeroSpectrumGivesZeroCounts)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &_zero_spectra, &_elements, out);

    EXPECT_NEAR(out.at("Fe"), 0.0, 1e-9);
    EXPECT_NEAR(out.at("Ca"), 0.0, 1e-9);
}

TEST_F(FitRoutineTest, NnlsClampsNegativeInputToZero)
{
    Spectra<double> negative(kNumChannels);
    negative.setConstant(-50.0);

    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &negative, &_elements, out);

    EXPECT_NEAR(out.at("Fe"), 0.0, 1e-9);
    EXPECT_NEAR(out.at("Ca"), 0.0, 1e-9);
}

TEST_F(FitRoutineTest, NnlsIsDeterministicAcrossRepeatedFits)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> first;
    std::unordered_map<std::string, double> second;
    nnls.fit_spectra(_model, &_spectra, &_elements, first);
    nnls.fit_spectra(_model, &_spectra, &_elements, second);

    EXPECT_DOUBLE_EQ(first.at("Fe"), second.at("Fe"));
    EXPECT_DOUBLE_EQ(first.at("Ca"), second.at("Ca"));
}

TEST_F(FitRoutineTest, NnlsAccumulatesTheIntegratedFittedSpectra)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    ASSERT_EQ(nnls.fitted_integrated_spectra().size(), (Eigen::Index)kNumChannels);
    EXPECT_DOUBLE_EQ(nnls.fitted_integrated_spectra().sum(), 0.0);

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &_spectra, &_elements, out);
    const double after_one = nnls.fitted_integrated_spectra().sum();

    nnls.fit_spectra(_model, &_spectra, &_elements, out);
    const double after_two = nnls.fitted_integrated_spectra().sum();

    EXPECT_GT(after_one, 0.0);
    EXPECT_NEAR(after_two, 2.0 * after_one, after_one * 1e-9);
    // The modeled spectrum should account for essentially all the counts.
    EXPECT_NEAR(after_one, _spectra.sum(), _spectra.sum() * 0.02);
}

TEST_F(FitRoutineTest, NnlsInitializeResetsIntegratedSpectra)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &_spectra, &_elements, out);
    ASSERT_GT(nnls.fitted_integrated_spectra().sum(), 0.0);

    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    EXPECT_DOUBLE_EQ(nnls.fitted_integrated_spectra().sum(), 0.0);
    EXPECT_DOUBLE_EQ(nnls.fitted_integrated_background().sum(), 0.0);
}

TEST_F(FitRoutineTest, NnlsFitSpectrumModelReproducesTheInput)
{
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, full_range(), &_zero_background);

    Spectra<double> model_spectra(kNumChannels);
    model_spectra.setConstant(12345.0);  // must be overwritten

    nnls.fit_spectrum_model(&_spectra, &_zero_background, &_elements, &model_spectra);

    ASSERT_EQ(model_spectra.size(), (Eigen::Index)kNumChannels);
    EXPECT_NEAR(model_spectra.sum(), _spectra.sum(), _spectra.sum() * 0.02);
    for (Eigen::Index i = 0; i < model_spectra.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(model_spectra[i])) << "at " << i;
    }
}

TEST_F(FitRoutineTest, NnlsHonoursASubRange)
{
    Range sub(100, 399);
    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &_elements, sub, &_zero_background);

    EXPECT_EQ(nnls.fitted_integrated_spectra().size(), (Eigen::Index)sub.count());

    std::unordered_map<std::string, double> out;
    nnls.fit_spectra(_model, &_spectra, &_elements, out);

    // 3.69 keV and 6.4 keV both sit inside channels 100..399.
    EXPECT_NEAR(out.at("Fe"), fe_counts(), fe_counts() * 0.03);
    EXPECT_NEAR(out.at("Ca"), ca_counts(), ca_counts() * 0.03);
}

TEST_F(FitRoutineTest, NnlsMaxIterConstructorIsHonoured)
{
    NNLS_Fit_Routine<double> stingy(1);
    stingy.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = stingy.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::EXHAUSTED);
    EXPECT_LE(out.at(STR_NUM_ITR), 1.0);
}

TEST_F(FitRoutineTest, NnlsSubtractsACustomBackground)
{
    ArrayTr<double> flat_background = ArrayTr<double>::Constant(kNumChannels, 5.0);

    Spectra<double> raised = _spectra;
    raised += flat_background;

    NNLS_Fit_Routine<double> plain;
    plain.initialize(_model, &_elements, full_range(), &_zero_background);
    std::unordered_map<std::string, double> baseline;
    plain.fit_spectra(_model, &_spectra, &_elements, baseline);

    NNLS_Fit_Routine<double> with_bkg;
    with_bkg.initialize(_model, &_elements, full_range(), &flat_background);
    std::unordered_map<std::string, double> corrected;
    with_bkg.fit_spectra(_model, &raised, &_elements, corrected);

    EXPECT_NEAR(corrected.at("Fe"), baseline.at("Fe"), fe_counts() * 0.02);
    EXPECT_NEAR(corrected.at("Ca"), baseline.at("Ca"), ca_counts() * 0.05);
    EXPECT_NEAR(with_bkg.fitted_integrated_background().sum(),
                5.0 * (double)kNumChannels, 1e-6);
}

TEST_F(FitRoutineTest, NnlsWorksWithNoElementsAtAll)
{
    Fit_Element_Map_Dict<double> none;

    NNLS_Fit_Routine<double> nnls;
    nnls.initialize(_model, &none, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    EXPECT_NO_THROW(nnls.fit_spectra(_model, &_spectra, &none, out));

    // The scatter columns are always generated, so they are the only results.
    EXPECT_TRUE(out.contains(STR_COHERENT_SCT_AMPLITUDE));
    EXPECT_TRUE(out.contains(STR_COMPTON_AMPLITUDE));
    EXPECT_FALSE(out.contains("Fe"));
}

TEST_F(FitRoutineTest, NnlsInitializeMpMatchesInitialize)
{
    NNLS_Fit_Routine<double> single;
    single.initialize(_model, &_elements, full_range(), &_zero_background);
    std::unordered_map<std::string, double> a;
    single.fit_spectra(_model, &_spectra, &_elements, a);

    NNLS_Fit_Routine<double> multi;
    multi.initialize_mp(_model, &_elements, full_range());
    std::unordered_map<std::string, double> b;
    multi.fit_spectra(_model, &_spectra, &_elements, b);

    // The two paths build the fit matrix columns in a different order, so the
    // iterative solver lands a few ULPs apart rather than bit identically.
    EXPECT_NEAR(a.at("Fe"), b.at("Fe"), fe_counts() * 1e-4);
    EXPECT_NEAR(a.at("Ca"), b.at("Ca"), ca_counts() * 1e-4);
}

// ============================================================
// SVD_Fit_Routine
// ============================================================

TEST_F(FitRoutineTest, SvdRecoversKnownElementCounts)
{
    SVD_Fit_Routine<double> svd;
    svd.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = svd.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::CONVERGED);
    ASSERT_TRUE(out.contains("Fe"));
    ASSERT_TRUE(out.contains("Ca"));
    EXPECT_NEAR(out.at("Fe"), fe_counts(), fe_counts() * 0.01);
    EXPECT_NEAR(out.at("Ca"), ca_counts(), ca_counts() * 0.01);
}

TEST_F(FitRoutineTest, SvdReportsASmallResidualForExactData)
{
    SVD_Fit_Routine<double> svd;
    svd.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    svd.fit_spectra(_model, &_spectra, &_elements, out);

    ASSERT_TRUE(out.contains(STR_RESIDUAL));
    EXPECT_TRUE(std::isfinite(out.at(STR_RESIDUAL)));
    EXPECT_GE(out.at(STR_RESIDUAL), 0.0);
    // The synthetic spectrum lies (almost) in the span of the fit matrix.
    EXPECT_LT(out.at(STR_RESIDUAL), 0.01 * _spectra.matrix().norm());
}

TEST_F(FitRoutineTest, SvdOnAnAllZeroSpectrumGivesZeroCounts)
{
    SVD_Fit_Routine<double> svd;
    svd.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    svd.fit_spectra(_model, &_zero_spectra, &_elements, out);

    EXPECT_NEAR(out.at("Fe"), 0.0, 1e-9);
    EXPECT_NEAR(out.at("Ca"), 0.0, 1e-9);
    EXPECT_NEAR(out.at(STR_RESIDUAL), 0.0, 1e-9);
}

TEST_F(FitRoutineTest, SvdIsDeterministic)
{
    SVD_Fit_Routine<double> svd;
    svd.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> first;
    std::unordered_map<std::string, double> second;
    svd.fit_spectra(_model, &_spectra, &_elements, first);
    svd.fit_spectra(_model, &_spectra, &_elements, second);

    EXPECT_DOUBLE_EQ(first.at("Fe"), second.at("Fe"));
    EXPECT_DOUBLE_EQ(first.at("Ca"), second.at("Ca"));
}

TEST_F(FitRoutineTest, SvdIsLinearInTheSpectrum)
{
    SVD_Fit_Routine<double> svd;
    svd.initialize(_model, &_elements, full_range(), &_zero_background);

    Spectra<double> doubled = _spectra;
    doubled *= 2.0;

    std::unordered_map<std::string, double> single;
    std::unordered_map<std::string, double> twice;
    svd.fit_spectra(_model, &_spectra, &_elements, single);
    svd.fit_spectra(_model, &doubled, &_elements, twice);

    EXPECT_NEAR(twice.at("Fe"), 2.0 * single.at("Fe"), fe_counts() * 1e-6);
    EXPECT_NEAR(twice.at("Ca"), 2.0 * single.at("Ca"), ca_counts() * 1e-6);
}

TEST_F(FitRoutineTest, SvdAccumulatesIntegratedSpectra)
{
    SVD_Fit_Routine<double> svd;
    svd.initialize(_model, &_elements, full_range(), &_zero_background);
    ASSERT_DOUBLE_EQ(svd.fitted_integrated_spectra().sum(), 0.0);

    std::unordered_map<std::string, double> out;
    svd.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_NEAR(svd.fitted_integrated_spectra().sum(),
                fe_counts() + ca_counts(),
                (fe_counts() + ca_counts()) * 0.02);
}

// ============================================================
// Matrix_Optimized_Fit_Routine
// ============================================================

TEST_F(FitRoutineTest, MatrixModelSpectrumCombinesElementTemplates)
{
    Matrix_Optimized_Fit_Routine<double> matrix;
    matrix.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> fp = clean_params(_model);
    fp.add_parameter(Fit_Param<double>("Fe", kFeAmplitude));
    fp.add_parameter(Fit_Param<double>("Ca", kCaAmplitude));
    fp[STR_COHERENT_SCT_AMPLITUDE].value = kScatterAmplitude;
    fp[STR_COMPTON_AMPLITUDE].value = kScatterAmplitude;

    Spectra<double> modeled(kNumChannels);
    Range range = full_range();
    matrix.model_spectrum(_model, &fp, &range, &modeled);

    ASSERT_EQ(modeled.size(), (Eigen::Index)kNumChannels);
    EXPECT_NEAR(modeled.sum(), _spectra.sum(), _spectra.sum() * 1e-6);
}

TEST_F(FitRoutineTest, MatrixModelSpectrumClearsPreviousContent)
{
    Matrix_Optimized_Fit_Routine<double> matrix;
    matrix.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> fp = clean_params(_model);
    fp[STR_COHERENT_SCT_AMPLITUDE].value = -11.0;
    fp[STR_COMPTON_AMPLITUDE].value = -11.0;

    Spectra<double> modeled(kNumChannels);
    modeled.setConstant(999.0);
    Range range = full_range();
    matrix.model_spectrum(_model, &fp, &range, &modeled);

    EXPECT_LT(modeled.sum(), 1e-6);
}

TEST_F(FitRoutineTest, MatrixWithoutAnOptimizerFails)
{
    Matrix_Optimized_Fit_Routine<double> matrix;
    matrix.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = matrix.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::FAILED);
    EXPECT_TRUE(out.empty());
}

TEST_F(FitRoutineTest, MatrixRecoversKnownElementCounts)
{
    // Fix everything except the amplitudes, and seed the element amplitudes
    // close to the truth so the derivative free optimizer converges quickly.
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);
    Fit_Parameters<double> seed;
    seed.add_parameter(Fit_Param<double>("Fe", -11.0, 20.0, 2.6, 0.1,
                                         E_Bound_Type::LIMITED_LO_HI));
    seed.add_parameter(Fit_Param<double>("Ca", -11.0, 20.0, 2.1, 0.1,
                                         E_Bound_Type::LIMITED_LO_HI));
    _model.update_and_add_fit_params_values_gt_zero(&seed);

    Matrix_Optimized_Fit_Routine<double> matrix;
    matrix.set_use_weights(false);
    matrix.set_optimizer(&_optimizer);
    matrix.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = matrix.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::FAILED);
    ASSERT_TRUE(out.contains("Fe"));
    ASSERT_TRUE(out.contains("Ca"));
    EXPECT_NEAR(out.at("Fe"), fe_counts(), fe_counts() * 0.05);
    EXPECT_NEAR(out.at("Ca"), ca_counts(), ca_counts() * 0.05);
    EXPECT_TRUE(out.contains(STR_NUM_ITR));
    EXPECT_TRUE(out.contains(STR_RESIDUAL));
    EXPECT_GT(out.at(STR_NUM_ITR), 0.0);
}

TEST_F(FitRoutineTest, MatrixPopulatesMaxChannelSpectra)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    Matrix_Optimized_Fit_Routine<double> matrix;
    matrix.set_optimizer(&_optimizer);
    matrix.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    matrix.fit_spectra(_model, &_spectra, &_elements, out);

    ASSERT_EQ(matrix.max_integrated_spectra().size(), (Eigen::Index)kNumChannels);
    ASSERT_EQ(matrix.max_10_integrated_spectra().size(), (Eigen::Index)kNumChannels);

    // The single largest channel is the Fe line, and the top 10 channels sum to
    // strictly more than that one channel.
    EXPECT_NEAR(matrix.max_integrated_spectra().sum(), _spectra.maxCoeff(), 1e-9);
    EXPECT_GT(matrix.max_10_integrated_spectra().sum(),
              matrix.max_integrated_spectra().sum());

    Eigen::Index spectra_max_idx = 0;
    _spectra.maxCoeff(&spectra_max_idx);
    Eigen::Index stored_max_idx = 0;
    matrix.max_integrated_spectra().maxCoeff(&stored_max_idx);
    EXPECT_EQ(stored_max_idx, spectra_max_idx);
}

TEST_F(FitRoutineTest, MatrixAccumulatesIntegratedBackground)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);
    ArrayTr<double> flat_background = ArrayTr<double>::Constant(kNumChannels, 3.0);

    Matrix_Optimized_Fit_Routine<double> matrix;
    matrix.set_optimizer(&_optimizer);
    matrix.initialize(_model, &_elements, full_range(), &flat_background);

    std::unordered_map<std::string, double> out;
    matrix.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_NEAR(matrix.fitted_integrated_background().sum(),
                3.0 * (double)kNumChannels, 1e-6);
    EXPECT_GT(matrix.fitted_integrated_spectra().sum(), 0.0);
}

TEST_F(FitRoutineTest, MatrixUseWeightsFlagIsAccepted)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    Matrix_Optimized_Fit_Routine<double> matrix;
    matrix.set_optimizer(&_optimizer);
    matrix.set_use_weights(true);
    matrix.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    EXPECT_NO_THROW(matrix.fit_spectra(_model, &_spectra, &_elements, out));

    for (const auto& itr : out)
    {
        EXPECT_TRUE(std::isfinite(itr.second)) << itr.first << " is not finite";
    }
}

// ============================================================
// Param_Optimized_Fit_Routine
// ============================================================

TEST_F(FitRoutineTest, ParamOptimizedExposesItsEnergyRange)
{
    Param_Optimized_Fit_Routine<double> param;
    param.initialize(_model, &_elements, Range(11, 222), nullptr);

    EXPECT_EQ(param.energy_range().min, (size_t)11);
    EXPECT_EQ(param.energy_range().max, (size_t)222);
    EXPECT_EQ(param.energy_range().count(), (size_t)212);
}

TEST_F(FitRoutineTest, ParamOptimizedWithoutAnOptimizerFails)
{
    Param_Optimized_Fit_Routine<double> param;
    param.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = param.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::FAILED);
    EXPECT_TRUE(out.empty());
}

TEST_F(FitRoutineTest, ParamOptimizedShortCircuitsAnAllZeroSpectrum)
{
    Param_Optimized_Fit_Routine<double> param;
    param.set_optimizer(&_optimizer);
    param.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = param.fit_spectra(_model, &_zero_spectra, &_elements, out);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::FOUND_ZERO);
    ASSERT_TRUE(out.contains("Fe"));
    ASSERT_TRUE(out.contains("Ca"));
    EXPECT_DOUBLE_EQ(out.at("Fe"), -10.0);
    EXPECT_DOUBLE_EQ(out.at("Ca"), -10.0);
}

TEST_F(FitRoutineTest, ParamOptimizedFitsASpectrum)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    NLOPT_Optimizer<double> optimizer;
    optimizer.set_options({ { STR_OPT_MAXITER, 150.0 } });

    Param_Optimized_Fit_Routine<double> param;
    param.set_optimizer(&optimizer);
    param.initialize(_model, &_elements, full_range(), &_zero_background);

    std::unordered_map<std::string, double> out;
    OPTIMIZER_OUTCOME outcome = param.fit_spectra(_model, &_spectra, &_elements, out);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::CRASHED);
    ASSERT_TRUE(out.contains("Fe"));
    ASSERT_TRUE(out.contains("Ca"));
    ASSERT_TRUE(out.contains(STR_NUM_ITR));
    ASSERT_TRUE(out.contains(STR_RESIDUAL));
    for (const auto& itr : out)
    {
        EXPECT_TRUE(std::isfinite(itr.second)) << itr.first << " is not finite";
    }
    EXPECT_GT(out.at("Fe"), 0.0);
    EXPECT_GT(out.at("Ca"), 0.0);
    EXPECT_LE(out.at(STR_NUM_ITR), 150.0);
}

TEST_F(FitRoutineTest, ParamOptimizedCoherentAmplitudeToggle)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    NLOPT_Optimizer<double> optimizer;
    optimizer.set_options({ { STR_OPT_MAXITER, 20.0 } });

    Param_Optimized_Fit_Routine<double> on;
    on.set_optimizer(&optimizer);
    on.set_update_coherent_amplitude_on_fit(true);
    on.initialize(_model, &_elements, full_range(), &_zero_background);

    Param_Optimized_Fit_Routine<double> off;
    off.set_optimizer(&optimizer);
    off.set_update_coherent_amplitude_on_fit(false);
    off.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> on_params;
    Fit_Parameters<double> off_params;
    on.fit_spectra_parameters(_model, &_spectra, &_elements, false, on_params);
    off.fit_spectra_parameters(_model, &_spectra, &_elements, false, off_params);

    ASSERT_TRUE(on_params.contains(STR_COHERENT_SCT_AMPLITUDE));
    ASSERT_TRUE(off_params.contains(STR_COHERENT_SCT_AMPLITUDE));
    EXPECT_TRUE(std::isfinite(on_params.value(STR_COHERENT_SCT_AMPLITUDE)));
    EXPECT_TRUE(std::isfinite(off_params.value(STR_COHERENT_SCT_AMPLITUDE)));
}

TEST_F(FitRoutineTest, ParamOptimizedFitSpectraParametersReportsStatistics)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    NLOPT_Optimizer<double> optimizer;
    optimizer.set_options({ { STR_OPT_MAXITER, 60.0 } });

    Param_Optimized_Fit_Routine<double> param;
    param.set_optimizer(&optimizer);
    param.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> out_params;
    OPTIMIZER_OUTCOME outcome =
        param.fit_spectra_parameters(_model, &_spectra, &_elements, false, out_params);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::CRASHED);
    EXPECT_TRUE(out_params.contains(STR_NUM_ITR));
    EXPECT_TRUE(out_params.contains(STR_RESIDUAL));
    EXPECT_TRUE(out_params.contains(STR_CHISQUARE));
    EXPECT_TRUE(out_params.contains(STR_CHISQRED));
    EXPECT_TRUE(out_params.contains(STR_FREE_PARS));
    EXPECT_TRUE(out_params.contains(STR_ENERGY_SLOPE));
    EXPECT_TRUE(out_params.contains("Fe"));
    EXPECT_TRUE(out_params.contains("Ca"));
    EXPECT_GT(out_params.value(STR_FREE_PARS), 0.0);
}

TEST_F(FitRoutineTest, ParamOptimizedFitSpectraParametersOnZeroSpectrum)
{
    Param_Optimized_Fit_Routine<double> param;
    param.set_optimizer(&_optimizer);
    param.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> out_params;
    OPTIMIZER_OUTCOME outcome =
        param.fit_spectra_parameters(_model, &_zero_spectra, &_elements, false, out_params);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::FOUND_ZERO);
    EXPECT_TRUE(out_params.contains("Fe"));
    EXPECT_FALSE(out_params.contains(STR_NUM_ITR + std::string("_not_a_key")));
}

TEST_F(FitRoutineTest, ParamOptimizedInvokesTheStatusCallback)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    NLOPT_Optimizer<double> optimizer;
    optimizer.set_options({ { STR_OPT_MAXITER, 30.0 } });

    Param_Optimized_Fit_Routine<double> param;
    param.set_optimizer(&optimizer);
    param.initialize(_model, &_elements, full_range(), &_zero_background);

    size_t calls = 0;
    Callback_Func_Status_Def cb = [&calls](size_t, size_t) { calls++; };

    Fit_Parameters<double> out_params;
    param.fit_spectra_parameters(_model, &_spectra, &_elements, false, out_params, &cb);

    EXPECT_GT(calls, (size_t)0);
}

// ============================================================
// Hybrid_Param_NNLS_Fit_Routine
// ============================================================

TEST_F(FitRoutineTest, HybridWithoutAnOptimizerFails)
{
    Hybrid_Param_NNLS_Fit_Routine<double> hybrid;
    hybrid.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> out_params;
    OPTIMIZER_OUTCOME outcome =
        hybrid.fit_spectra_parameters(_model, &_spectra, &_elements, false, out_params);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::FAILED);
    // The model parameters are still appended even when no optimizer runs.
    EXPECT_TRUE(out_params.contains(STR_ENERGY_SLOPE));
    EXPECT_TRUE(out_params.contains(STR_CHISQUARE));
}

TEST_F(FitRoutineTest, HybridShortCircuitsAnAllZeroSpectrum)
{
    Hybrid_Param_NNLS_Fit_Routine<double> hybrid;
    hybrid.set_optimizer(&_optimizer);
    hybrid.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> out_params;
    OPTIMIZER_OUTCOME outcome =
        hybrid.fit_spectra_parameters(_model, &_zero_spectra, &_elements, false, out_params);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::FOUND_ZERO);
}

TEST_F(FitRoutineTest, HybridFixesTheScatterAmplitudes)
{
    Hybrid_Param_NNLS_Fit_Routine<double> hybrid;
    hybrid.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> out_params;
    hybrid.fit_spectra_parameters(_model, &_spectra, &_elements, false, out_params);

    ASSERT_TRUE(out_params.contains(STR_COMPTON_AMPLITUDE));
    ASSERT_TRUE(out_params.contains(STR_COHERENT_SCT_AMPLITUDE));
    EXPECT_EQ(out_params.at(STR_COMPTON_AMPLITUDE).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(out_params.at(STR_COHERENT_SCT_AMPLITUDE).bound_type, E_Bound_Type::FIXED);
}

TEST_F(FitRoutineTest, HybridFitReportsElementCounts)
{
    // The hybrid routine rebuilds every element model on each objective
    // evaluation, so the iteration cap is kept very small here.
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    NLOPT_Optimizer<double> optimizer;
    optimizer.set_options({ { STR_OPT_MAXITER, 12.0 } });

    Hybrid_Param_NNLS_Fit_Routine<double> hybrid;
    hybrid.set_optimizer(&optimizer);
    hybrid.initialize(_model, &_elements, full_range(), &_zero_background);

    Fit_Parameters<double> out_params;
    OPTIMIZER_OUTCOME outcome =
        hybrid.fit_spectra_parameters(_model, &_spectra, &_elements, false, out_params);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::CRASHED);
    ASSERT_TRUE(out_params.contains("Fe"));
    ASSERT_TRUE(out_params.contains("Ca"));
    // Counts come back as log10, so log10(1000) == 3 for Fe.
    EXPECT_NEAR(out_params.value("Fe"), kFeAmplitude, 0.2);
    EXPECT_NEAR(out_params.value("Ca"), kCaAmplitude, 0.2);
}

TEST_F(FitRoutineTest, HybridInvokesTheStatusCallbackAndFinishesAtMaxIter)
{
    _model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    NLOPT_Optimizer<double> optimizer;
    optimizer.set_options({ { STR_OPT_MAXITER, 8.0 } });

    Hybrid_Param_NNLS_Fit_Routine<double> hybrid;
    hybrid.set_optimizer(&optimizer);
    hybrid.initialize(_model, &_elements, full_range(), &_zero_background);

    size_t calls = 0;
    size_t last_cur = 0;
    size_t last_total = 0;
    Callback_Func_Status_Def cb = [&](size_t cur, size_t total)
    {
        calls++;
        last_cur = cur;
        last_total = total;
    };

    Fit_Parameters<double> out_params;
    hybrid.fit_spectra_parameters(_model, &_spectra, &_elements, false, out_params, &cb);

    EXPECT_GT(calls, (size_t)0);
    EXPECT_EQ(last_total, (size_t)8);
    EXPECT_EQ(last_cur, (size_t)8);  // the final "done" notification
}

TEST_F(FitRoutineTest, HybridModelSpectrumIsANoOpBeforeAFit)
{
    // _model / _elements_to_fit are only wired up inside fit_spectra_parameters,
    // so calling the generator directly must leave the output untouched.
    Hybrid_Param_NNLS_Fit_Routine<double> hybrid;
    hybrid.initialize(_model, &_elements, full_range(), &_zero_background);

    Spectra<double> out(kNumChannels);
    out.setConstant(7.0);
    Range range = full_range();

    EXPECT_NO_THROW(hybrid.model_spectrum(_model, &_model.fit_parameters(), &range,
                                          &out, nullptr));

    EXPECT_DOUBLE_EQ(out.sum(), 7.0 * (double)kNumChannels);
}

// ============================================================
// float instantiation
// ============================================================

TEST(FitRoutineFloat, NnlsRecoversCountsInSinglePrecision)
{
    Gaussian_Model<float> model;
    Fit_Parameters<float> cfg = clean_params(model);
    model.update_fit_params_values(&cfg);

    auto fe = make_single_line_element<float>("Fe", 26, (float)kFeEnergy);
    Fit_Element_Map_Dict<float> elements;
    elements["Fe"] = fe;

    Fit_Parameters<float> truth = clean_params(model);
    truth.add_parameter(Fit_Param<float>("Fe", (float)kFeAmplitude));
    Spectra<float> spectra = model.model_spectrum(&truth, &elements, nullptr, full_range());

    ArrayTr<float> background = ArrayTr<float>::Zero(kNumChannels);

    NNLS_Fit_Routine<float> nnls;
    nnls.initialize(model, &elements, full_range(), &background);

    std::unordered_map<std::string, float> out;
    nnls.fit_spectra(model, &spectra, &elements, out);

    ASSERT_TRUE(out.contains("Fe"));
    EXPECT_NEAR(out.at("Fe"), 1000.0f, 50.0f);
}
