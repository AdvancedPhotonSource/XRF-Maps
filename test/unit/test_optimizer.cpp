// Unit tests for fitting::optimizers.
//
// Covers:
//   - optimizer_outcome_to_str() for every OPTIMIZER_OUTCOME
//   - User_Data / Gen_User_Data / Quant_User_Data default construction
//   - fill_user_data(), fill_gen_user_data(), update_background_user_data()
//   - NLOPT_Optimizer: options, algorithm list/selection, detailed_outcome(),
//     get_last_detailed_outcome(), minimize(), minimize_func(),
//     minimize_quantification(), and dispatch through Optimizer<T_real>*
//
// Everything is synthetic and in-process: no reference data files, no datasets,
// no timing assertions. The optimizer runs are deliberately tiny (a few hundred
// channels, one or two free parameters, a small iteration cap) so the whole
// binary stays well under a second.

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
#include "fitting/optimizers/optimizer.h"
#include "quantification/models/quantification_model.h"

using namespace data_struct;
using namespace fitting::models;
using namespace fitting::optimizers;

namespace
{

const double kEnergyOffset = 0.0;
const double kEnergySlope = 0.02;   // keV per channel
const size_t kNumChannels = 400;    // 0 .. 7.98 keV
const double kIncidentEnergy = 7.5;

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

// Tail/step contributions off so a modeled element line integrates to exactly
// 10^amplitude.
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

Spectra<double> ramp_spectra(size_t n, double scale = 1.0)
{
    Spectra<double> s(n);
    for (Eigen::Index i = 0; i < (Eigen::Index)n; ++i)
    {
        s[i] = scale * (double)(i + 1);
    }
    return s;
}

// ------------------------------------------------------------------

class NloptFitTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        _model.reset_to_default_fit_params();
        Fit_Parameters<double> cfg = clean_params(_model);
        _model.update_fit_params_values(&cfg);

        _fe = make_single_line_element<double>("Fe", 26, 6.4);
        _elements["Fe"] = _fe;

        _zero_background = ArrayTr<double>::Zero(kNumChannels);

        // Truth spectrum: a single 1000 count line plus the (amplitude 0, i.e.
        // 1 count) scatter peaks the model always adds.
        Fit_Parameters<double> truth = clean_params(_model);
        truth.add_parameter(Fit_Param<double>("Fe", 3.0));
        _spectra = _model.model_spectrum(&truth, &_elements, nullptr, full_range());

        _optimizer.set_algorithm("LN_SBPLX");
        _optimizer.set_options({ { STR_OPT_MAXITER, 600.0 }, { STR_OPT_XTOL, 1.0e-8 } });
    }

    // A parameter set where only the Fe amplitude is free, starting away from
    // the truth of 3.0 with a step big enough for SBPLX to make progress.
    Fit_Parameters<double> single_free_amplitude(double start)
    {
        Fit_Parameters<double> fp = clean_params(_model);
        fp.set_all(E_Bound_Type::FIXED);
        fp.add_parameter(Fit_Param<double>("Fe", -11.0, 20.0, start, 0.2,
                                           E_Bound_Type::LIMITED_LO_HI));
        return fp;
    }

    Gaussian_Model<double> _model;
    NLOPT_Optimizer<double> _optimizer;
    std::shared_ptr<Fit_Element_Map<double>> _fe;
    Fit_Element_Map_Dict<double> _elements;
    Spectra<double> _spectra;
    ArrayTr<double> _zero_background;
};

} // namespace

// ============================================================
// optimizer_outcome_to_str
// ============================================================

TEST(OptimizerOutcome, EveryEnumeratorHasAName)
{
    const std::vector<OPTIMIZER_OUTCOME> all = {
        OPTIMIZER_OUTCOME::FOUND_ZERO, OPTIMIZER_OUTCOME::CONVERGED,
        OPTIMIZER_OUTCOME::TRAPPED,    OPTIMIZER_OUTCOME::EXHAUSTED,
        OPTIMIZER_OUTCOME::FAILED,     OPTIMIZER_OUTCOME::CRASHED,
        OPTIMIZER_OUTCOME::EXPLODED,   OPTIMIZER_OUTCOME::STOPPED,
        OPTIMIZER_OUTCOME::FOUND_NAN,  OPTIMIZER_OUTCOME::F_TOL_LT_TOL,
        OPTIMIZER_OUTCOME::X_TOL_LT_TOL, OPTIMIZER_OUTCOME::G_TOL_LT_TOL
    };

    for (const auto& outcome : all)
    {
        EXPECT_FALSE(optimizer_outcome_to_str(outcome).empty())
            << "no string for outcome " << (int)outcome;
    }
}

TEST(OptimizerOutcome, NamesAreDistinct)
{
    const std::vector<OPTIMIZER_OUTCOME> all = {
        OPTIMIZER_OUTCOME::FOUND_ZERO, OPTIMIZER_OUTCOME::CONVERGED,
        OPTIMIZER_OUTCOME::TRAPPED,    OPTIMIZER_OUTCOME::EXHAUSTED,
        OPTIMIZER_OUTCOME::FAILED,     OPTIMIZER_OUTCOME::CRASHED,
        OPTIMIZER_OUTCOME::EXPLODED,   OPTIMIZER_OUTCOME::STOPPED,
        OPTIMIZER_OUTCOME::FOUND_NAN,  OPTIMIZER_OUTCOME::F_TOL_LT_TOL,
        OPTIMIZER_OUTCOME::X_TOL_LT_TOL, OPTIMIZER_OUTCOME::G_TOL_LT_TOL
    };

    std::vector<std::string> names;
    for (const auto& outcome : all)
    {
        names.push_back(optimizer_outcome_to_str(outcome));
    }
    std::sort(names.begin(), names.end());
    EXPECT_EQ(std::unique(names.begin(), names.end()), names.end());
}

TEST(OptimizerOutcome, SpecificNames)
{
    EXPECT_EQ(optimizer_outcome_to_str(OPTIMIZER_OUTCOME::CONVERGED), "Converged");
    EXPECT_EQ(optimizer_outcome_to_str(OPTIMIZER_OUTCOME::FOUND_ZERO), "Found Zero");
    EXPECT_EQ(optimizer_outcome_to_str(OPTIMIZER_OUTCOME::STOPPED), "Stopped");
    EXPECT_EQ(optimizer_outcome_to_str(OPTIMIZER_OUTCOME::EXHAUSTED), "EXHAUSTED");
    EXPECT_EQ(optimizer_outcome_to_str(OPTIMIZER_OUTCOME::F_TOL_LT_TOL), "Ftol less than TOL");
}

TEST(OptimizerOutcome, UnknownValueGivesEmptyString)
{
    EXPECT_EQ(optimizer_outcome_to_str((OPTIMIZER_OUTCOME)999), "");
}

// ============================================================
// User data structs
// ============================================================

TEST(UserDataStruct, DefaultConstructorZeroesEverything)
{
    User_Data<double> ud;
    EXPECT_EQ(ud.fit_model, nullptr);
    EXPECT_EQ(ud.fit_parameters, nullptr);
    EXPECT_EQ(ud.elements, nullptr);
    EXPECT_EQ(ud.orig_spectra, nullptr);
    EXPECT_EQ(ud.status_callback, nullptr);
    EXPECT_EQ(ud.cur_itr, (size_t)0);
    EXPECT_EQ(ud.total_itr, (size_t)0);
}

TEST(UserDataStruct, GenDefaultConstructor)
{
    Gen_User_Data<float> ud;
    EXPECT_EQ(ud.fit_model, nullptr);
    EXPECT_EQ(ud.fit_parameters, nullptr);
}

TEST(UserDataStruct, QuantDefaultConstructor)
{
    Quant_User_Data<double> ud;
    EXPECT_EQ(ud.quantification_model, nullptr);
    EXPECT_EQ(ud.fit_parameters, nullptr);
    EXPECT_TRUE(ud.quant_map.empty());
}

// ============================================================
// fill_user_data
// ============================================================

TEST(FillUserData, CopiesTheRequestedSubRange)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(100);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Zero(100);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 123, false);

    EXPECT_EQ(ud.spectra.size(), 20);
    EXPECT_DOUBLE_EQ(ud.spectra[0], 11.0);
    EXPECT_DOUBLE_EQ(ud.spectra[19], 30.0);
    EXPECT_EQ(ud.energy_range.min, (size_t)10);
    EXPECT_EQ(ud.energy_range.max, (size_t)29);
    EXPECT_EQ(ud.spectra_model.size(), 20);
    EXPECT_EQ(ud.orig_spectra, &spectra);
    EXPECT_EQ(ud.fit_parameters, &fp);
    EXPECT_EQ(ud.elements, &elements);
    EXPECT_EQ(ud.fit_model, &model);
    EXPECT_EQ(ud.cur_itr, (size_t)0);
    EXPECT_EQ(ud.total_itr, (size_t)123);
}

TEST(FillUserData, SpectraAverageIsTheSubRangeMean)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(100);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Zero(100);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 0, false);

    // mean of 11..30
    EXPECT_DOUBLE_EQ(ud.spec_avg, 20.5);
}

TEST(FillUserData, WeightsAreAllOnesWhenDisabled)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(100);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Zero(100);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 0, false);

    ASSERT_EQ(ud.weights.size(), 20);
    for (Eigen::Index i = 0; i < ud.weights.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(ud.weights[i], 1.0) << "at " << i;
    }
}

TEST(FillUserData, WeightsAreNormalisedAndFiniteWhenEnabled)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(100);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Zero(100);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(0, 99), &background,
                   nullptr, 0, true);

    ASSERT_EQ(ud.weights.size(), 100);
    EXPECT_NEAR(ud.weights.maxCoeff(), 1.0, 1e-12);
    for (Eigen::Index i = 0; i < ud.weights.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(ud.weights[i])) << "at " << i;
        EXPECT_GE(ud.weights[i], 0.0) << "at " << i;
    }
    // 1 / (1 + counts) means low channels weigh more than high ones. Only the
    // convolution interior is compared: the 5 wide boxcar zeroes the edges.
    EXPECT_GT(ud.weights[5], 0.0);
    EXPECT_GT(ud.weights[5], ud.weights[94]);
}

TEST(FillUserData, ExplicitBackgroundIsUsedAsGiven)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(100);
    Fit_Element_Map_Dict<double> elements;

    ArrayTr<double> background(100);
    for (Eigen::Index i = 0; i < 100; ++i)
    {
        background[i] = 5.0;
    }

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 0, false);

    ASSERT_EQ(ud.spectra_background.size(), 20);
    for (Eigen::Index i = 0; i < 20; ++i)
    {
        EXPECT_DOUBLE_EQ(ud.spectra_background[i], 5.0) << "at " << i;
    }
}

TEST(FillUserData, NullBackgroundFallsBackToSnip)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    fp[STR_ENERGY_OFFSET].value = 0.0;
    fp[STR_ENERGY_SLOPE].value = 0.02;
    ASSERT_TRUE(fp.contains(STR_SNIP_WIDTH));

    Spectra<double> spectra = ramp_spectra(100, 10.0);
    Fit_Element_Map_Dict<double> elements;

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29),
                   (const ArrayTr<double>*)nullptr, nullptr, 0, false);

    ASSERT_EQ(ud.spectra_background.size(), 20);
    for (Eigen::Index i = 0; i < ud.spectra_background.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(ud.spectra_background[i])) << "at " << i;
        EXPECT_GE(ud.spectra_background[i], 0.0) << "at " << i;
        // SNIP strips peaks, so the background never exceeds the signal.
        EXPECT_LE(ud.spectra_background[i], ud.spectra[i] + 1e-6) << "at " << i;
    }
}

TEST(FillUserData, NullBackgroundWithoutSnipWidthGivesZeros)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    fp.remove(STR_SNIP_WIDTH);
    ASSERT_FALSE(fp.contains(STR_SNIP_WIDTH));

    Spectra<double> spectra = ramp_spectra(100);
    Fit_Element_Map_Dict<double> elements;

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29),
                   (const ArrayTr<double>*)nullptr, nullptr, 0, false);

    ASSERT_EQ(ud.spectra_background.size(), 20);
    for (Eigen::Index i = 0; i < 20; ++i)
    {
        EXPECT_DOUBLE_EQ(ud.spectra_background[i], 0.0) << "at " << i;
    }
}

TEST(FillUserData, StatusCallbackPointerIsStored)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(50);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Zero(50);

    Callback_Func_Status_Def cb = [](size_t, size_t) {};

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(0, 49), &background,
                   &cb, 7, false);

    EXPECT_EQ(ud.status_callback, &cb);
    EXPECT_EQ(ud.total_itr, (size_t)7);
}

// ============================================================
// fill_gen_user_data
// ============================================================

TEST(FillGenUserData, CopiesSubRangeBackgroundAndFunc)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(100);
    ArrayTr<double> background = ArrayTr<double>::Constant(20, 3.0);

    bool called = false;
    Gen_Func_Def<double> func = [&called](const Base_Model<double>&,
                                          const Fit_Parameters<double>* const,
                                          const Range* const,
                                          Spectra<double>*) { called = true; };

    Gen_User_Data<double> ud;
    fill_gen_user_data(ud, &fp, model, &spectra, Range(10, 29), &background, func, false);

    EXPECT_EQ(ud.fit_model, &model);
    EXPECT_EQ(ud.fit_parameters, &fp);
    EXPECT_EQ(ud.spectra.size(), 20);
    EXPECT_DOUBLE_EQ(ud.spectra[0], 11.0);
    EXPECT_DOUBLE_EQ(ud.spec_avg, 20.5);
    EXPECT_EQ(ud.energy_range.min, (size_t)10);
    EXPECT_EQ(ud.energy_range.max, (size_t)29);
    EXPECT_EQ(ud.spectra_model.size(), 20);
    ASSERT_EQ(ud.spectra_background.size(), 20);
    EXPECT_DOUBLE_EQ(ud.spectra_background[0], 3.0);

    ASSERT_TRUE((bool)ud.func);
    ud.func(model, &fp, &ud.energy_range, &ud.spectra_model);
    EXPECT_TRUE(called);
}

TEST(FillGenUserData, WeightsRespectTheUseWeightsFlag)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(100);
    ArrayTr<double> background = ArrayTr<double>::Zero(100);
    Gen_Func_Def<double> func = [](const Base_Model<double>&,
                                   const Fit_Parameters<double>* const,
                                   const Range* const, Spectra<double>*) {};

    Gen_User_Data<double> off;
    fill_gen_user_data(off, &fp, model, &spectra, Range(0, 99), &background, func, false);
    ASSERT_EQ(off.weights.size(), 100);
    EXPECT_DOUBLE_EQ(off.weights.minCoeff(), 1.0);
    EXPECT_DOUBLE_EQ(off.weights.maxCoeff(), 1.0);

    Gen_User_Data<double> on;
    fill_gen_user_data(on, &fp, model, &spectra, Range(0, 99), &background, func, true);
    ASSERT_EQ(on.weights.size(), 100);
    EXPECT_NEAR(on.weights.maxCoeff(), 1.0, 1e-12);
    EXPECT_LT(on.weights.minCoeff(), 1.0);
}

TEST(FillGenUserData, NonFiniteBackgroundIsSanitisedToZero)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(10);
    ArrayTr<double> background = ArrayTr<double>::Constant(10, 1.0);
    background[3] = std::numeric_limits<double>::quiet_NaN();
    background[7] = std::numeric_limits<double>::infinity();

    Gen_Func_Def<double> func = [](const Base_Model<double>&,
                                   const Fit_Parameters<double>* const,
                                   const Range* const, Spectra<double>*) {};

    Gen_User_Data<double> ud;
    fill_gen_user_data(ud, &fp, model, &spectra, Range(0, 9), &background, func, false);

    ASSERT_EQ(ud.spectra_background.size(), 10);
    EXPECT_DOUBLE_EQ(ud.spectra_background[3], 0.0);
    EXPECT_DOUBLE_EQ(ud.spectra_background[7], 0.0);
    EXPECT_DOUBLE_EQ(ud.spectra_background[0], 1.0);
}

// fill_user_data() treats a null background as "no background supplied", but
// fill_gen_user_data() used to dereference the pointer unconditionally
// (src/fitting/optimizers/optimizer.h: `ud.spectra_background = *background;`),
// so passing nullptr there was an immediate crash rather than the documented
// fallback - this test used to segfault instead of failing. It now checks
// `background != nullptr` and falls back to a zero background of the energy
// range's length, matching its sibling.
TEST(FillGenUserData, NullBackgroundFallsBackToZeros)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    Spectra<double> spectra = ramp_spectra(20);

    Gen_Func_Def<double> func = [](const Base_Model<double>&,
                                   const Fit_Parameters<double>* const,
                                   const Range* const, Spectra<double>*) {};

    const ArrayTr<double>* no_background = nullptr;
    Gen_User_Data<double> ud;
    ASSERT_NO_FATAL_FAILURE(
        fill_gen_user_data(ud, &fp, model, &spectra, Range(4, 13), no_background, func, false));

    // Range(4, 13) counts 10 channels, and every one of them is zero.
    ASSERT_EQ(ud.spectra_background.size(), 10);
    EXPECT_DOUBLE_EQ(ud.spectra_background.maxCoeff(), 0.0);
    EXPECT_DOUBLE_EQ(ud.spectra_background.minCoeff(), 0.0);
    // The rest of the fill is unaffected by the missing background.
    EXPECT_EQ(ud.spectra.size(), 10);
    EXPECT_EQ(ud.spectra_model.size(), 10);
}

// ============================================================
// update_background_user_data
// ============================================================

TEST(UpdateBackgroundUserData, FixedSnipWidthLeavesBackgroundAlone)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    fp[STR_ENERGY_SLOPE].value = 0.02;
    ASSERT_EQ(fp.at(STR_SNIP_WIDTH).bound_type, E_Bound_Type::FIXED);

    Spectra<double> spectra = ramp_spectra(100, 10.0);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Constant(100, 2.0);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 0, false);

    update_background_user_data(&ud);

    for (Eigen::Index i = 0; i < ud.spectra_background.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(ud.spectra_background[i], 2.0) << "at " << i;
    }
}

TEST(UpdateBackgroundUserData, FreeSnipWidthRecomputesFromTheOriginalSpectra)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    fp[STR_ENERGY_OFFSET].value = 0.0;
    fp[STR_ENERGY_SLOPE].value = 0.02;
    fp[STR_SNIP_WIDTH].bound_type = E_Bound_Type::LIMITED_LO_HI;

    Spectra<double> spectra = ramp_spectra(100, 10.0);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Constant(100, 2.0);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 0, false);
    ASSERT_DOUBLE_EQ(ud.spectra_background[0], 2.0);

    update_background_user_data(&ud);

    ASSERT_EQ(ud.spectra_background.size(), 20);
    bool changed = false;
    for (Eigen::Index i = 0; i < ud.spectra_background.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(ud.spectra_background[i])) << "at " << i;
        if (std::abs(ud.spectra_background[i] - 2.0) > 1e-9)
        {
            changed = true;
        }
    }
    EXPECT_TRUE(changed) << "snip background was never recomputed";
}

TEST(UpdateBackgroundUserData, MissingSnipWidthIsANoOp)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    fp.remove(STR_SNIP_WIDTH);

    Spectra<double> spectra = ramp_spectra(100, 10.0);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Constant(100, 2.0);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 0, false);

    EXPECT_NO_THROW(update_background_user_data(&ud));
    EXPECT_DOUBLE_EQ(ud.spectra_background[0], 2.0);
}

TEST(UpdateBackgroundUserData, NullOriginalSpectraIsANoOp)
{
    Gaussian_Model<double> model;
    Fit_Parameters<double> fp = model.fit_parameters();
    fp[STR_SNIP_WIDTH].bound_type = E_Bound_Type::LIMITED_LO_HI;

    Spectra<double> spectra = ramp_spectra(100, 10.0);
    Fit_Element_Map_Dict<double> elements;
    ArrayTr<double> background = ArrayTr<double>::Constant(100, 2.0);

    User_Data<double> ud;
    fill_user_data(ud, &fp, &spectra, &elements, model, Range(10, 29), &background,
                   nullptr, 0, false);
    ud.orig_spectra = nullptr;

    EXPECT_NO_THROW(update_background_user_data(&ud));
    EXPECT_DOUBLE_EQ(ud.spectra_background[0], 2.0);
}

// ============================================================
// NLOPT_Optimizer configuration
// ============================================================

TEST(NloptOptions, DefaultsArePresent)
{
    NLOPT_Optimizer<double> opt;
    auto options = opt.get_options();

    ASSERT_TRUE(options.contains(STR_OPT_XTOL));
    ASSERT_TRUE(options.contains(STR_OPT_MAXITER));
    EXPECT_DOUBLE_EQ(options.at(STR_OPT_XTOL), 1.0e-10);
    EXPECT_DOUBLE_EQ(options.at(STR_OPT_MAXITER), 20000.0);
}

TEST(NloptOptions, SetOptionsUpdatesKnownKeys)
{
    NLOPT_Optimizer<double> opt;
    opt.set_options({ { STR_OPT_MAXITER, 500.0 } });

    EXPECT_DOUBLE_EQ(opt.get_options().at(STR_OPT_MAXITER), 500.0);
    EXPECT_DOUBLE_EQ(opt.get_options().at(STR_OPT_XTOL), 1.0e-10);
}

TEST(NloptOptions, SetOptionsIgnoresUnknownKeys)
{
    NLOPT_Optimizer<double> opt;
    const size_t before = opt.get_options().size();

    opt.set_options({ { "not_an_option", 1.0 } });

    EXPECT_EQ(opt.get_options().size(), before);
    EXPECT_FALSE(opt.get_options().contains("not_an_option"));
}

TEST(NloptOptions, FloatSpecialisationHasTheSameOptions)
{
    NLOPT_Optimizer<float> opt;
    EXPECT_TRUE(opt.get_options().contains(STR_OPT_XTOL));
    EXPECT_TRUE(opt.get_options().contains(STR_OPT_MAXITER));
}

TEST(NloptAlgorithms, ListContainsTheEnabledAlgorithms)
{
    NLOPT_Optimizer<double> opt;
    std::vector<std::string> algos = opt.get_algorithm_list();

    const std::vector<std::string> expected = { "LN_SBPLX", "LN_NELDERMEAD", "LN_BOBYQA",
                                                "LN_COBYLA", "GN_CRS2_LM", "GN_ESCH",
                                                "GN_ISRES" };
    EXPECT_EQ(algos.size(), expected.size());
    for (const auto& name : expected)
    {
        EXPECT_NE(std::find(algos.begin(), algos.end(), name), algos.end())
            << "missing algorithm " << name;
    }
}

TEST(NloptAlgorithms, KnownAlgorithmIsAccepted)
{
    NLOPT_Optimizer<double> opt;
    for (const auto& name : opt.get_algorithm_list())
    {
        EXPECT_TRUE(opt.set_algorithm(name)) << "rejected " << name;
    }
}

TEST(NloptAlgorithms, UnknownAlgorithmIsRejected)
{
    NLOPT_Optimizer<double> opt;
    EXPECT_FALSE(opt.set_algorithm("NOT_AN_ALGORITHM"));
    EXPECT_FALSE(opt.set_algorithm(""));
    // Algorithms that are deliberately commented out must stay unavailable.
    EXPECT_FALSE(opt.set_algorithm("GN_DIRECT"));
    EXPECT_FALSE(opt.set_algorithm("LN_AUGLAG"));
}

TEST(NloptOutcome, DetailedOutcomeCoversEveryNloptResult)
{
    NLOPT_Optimizer<double> opt;
    const std::vector<int> codes = { nlopt::FAILURE, nlopt::INVALID_ARGS,
                                     nlopt::OUT_OF_MEMORY, nlopt::ROUNDOFF_LIMITED,
                                     nlopt::FORCED_STOP, nlopt::SUCCESS,
                                     nlopt::STOPVAL_REACHED, nlopt::FTOL_REACHED,
                                     nlopt::XTOL_REACHED, nlopt::MAXEVAL_REACHED,
                                     nlopt::MAXTIME_REACHED };

    for (int code : codes)
    {
        const std::string text = opt.detailed_outcome(code);
        EXPECT_FALSE(text.empty()) << "no text for nlopt code " << code;
        EXPECT_NE(text, "Unknown info status") << "unmapped nlopt code " << code;
    }
}

TEST(NloptOutcome, UnknownCodeFallsBack)
{
    NLOPT_Optimizer<double> opt;
    EXPECT_EQ(opt.detailed_outcome(12345), "Unknown info status");
}

TEST(NloptOutcome, LastDetailedOutcomeBeforeAnyRunReportsFailure)
{
    // The sentinel is -1, which happens to be nlopt::FAILURE.
    NLOPT_Optimizer<double> opt;
    EXPECT_EQ(opt.get_last_detailed_outcome(), opt.detailed_outcome(nlopt::FAILURE));
}

// ============================================================
// minimize / minimize_func error paths
// ============================================================

TEST_F(NloptFitTest, MinimizeWithNoFreeParametersStops)
{
    Fit_Parameters<double> fp = clean_params(_model);
    fp.set_all(E_Bound_Type::FIXED);

    OPTIMIZER_OUTCOME outcome = _optimizer.minimize(&fp, &_spectra, &_elements, _model,
                                                    full_range(), &_zero_background, false);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::STOPPED);
}

TEST_F(NloptFitTest, MinimizeFuncWithNoFreeParametersStops)
{
    Fit_Parameters<double> fp = clean_params(_model);
    fp.set_all(E_Bound_Type::FIXED);
    ArrayTr<double> background = ArrayTr<double>::Zero(kNumChannels);

    Gen_Func_Def<double> func = [](const Base_Model<double>&,
                                   const Fit_Parameters<double>* const,
                                   const Range* const, Spectra<double>* out)
    {
        out->setZero();
    };

    OPTIMIZER_OUTCOME outcome = _optimizer.minimize_func(_model, &fp, &_spectra,
                                                         full_range(), &background,
                                                         func, false);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::STOPPED);
}

TEST_F(NloptFitTest, MinimizeQuantificationWithEmptyMapStops)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("quantifier", 0.0, 10.0, 1.0, 0.1,
                                       E_Bound_Type::LIMITED_LO_HI));

    std::unordered_map<std::string, Element_Quant<double>*> quant_map;
    quantification::models::Quantification_Model<double> qmodel;

    OPTIMIZER_OUTCOME outcome = _optimizer.minimize_quantification(&fp, &quant_map, &qmodel);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::STOPPED);
}

TEST_F(NloptFitTest, MinimizeQuantificationWithNoFreeParametersStops)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("quantifier", 1.0));  // FIXED

    Element_Quant<double> quant(26);
    std::unordered_map<std::string, Element_Quant<double>*> quant_map;
    quant_map["Fe"] = &quant;
    quantification::models::Quantification_Model<double> qmodel;

    OPTIMIZER_OUTCOME outcome = _optimizer.minimize_quantification(&fp, &quant_map, &qmodel);

    EXPECT_EQ(outcome, OPTIMIZER_OUTCOME::STOPPED);
}

// ============================================================
// minimize / minimize_func behaviour
// ============================================================

TEST_F(NloptFitTest, MinimizeRecoversAKnownAmplitude)
{
    Fit_Parameters<double> fp = single_free_amplitude(2.0);

    OPTIMIZER_OUTCOME outcome = _optimizer.minimize(&fp, &_spectra, &_elements, _model,
                                                    full_range(), &_zero_background, false);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::FAILED);
    // Truth is log10(1000) == 3.0.
    EXPECT_NEAR(fp.value("Fe"), 3.0, 0.01);
}

TEST_F(NloptFitTest, MinimizeIsIdempotentOnAnAlreadyFittedSpectrum)
{
    Fit_Parameters<double> fp = single_free_amplitude(2.0);
    _optimizer.minimize(&fp, &_spectra, &_elements, _model, full_range(),
                        &_zero_background, false);
    const double first = fp.value("Fe");

    _optimizer.minimize(&fp, &_spectra, &_elements, _model, full_range(),
                        &_zero_background, false);
    const double second = fp.value("Fe");

    EXPECT_NEAR(second, first, 0.01);
}

TEST_F(NloptFitTest, MinimizeRecordsIterationsResidualAndFreeParameterCount)
{
    Fit_Parameters<double> fp = single_free_amplitude(2.0);
    ASSERT_FALSE(fp.contains(STR_NUM_ITR));
    ASSERT_FALSE(fp.contains(STR_RESIDUAL));
    ASSERT_FALSE(fp.contains(STR_FREE_PARS));

    _optimizer.minimize(&fp, &_spectra, &_elements, _model, full_range(),
                        &_zero_background, false);

    ASSERT_TRUE(fp.contains(STR_NUM_ITR));
    ASSERT_TRUE(fp.contains(STR_RESIDUAL));
    ASSERT_TRUE(fp.contains(STR_FREE_PARS));
    EXPECT_GT(fp.value(STR_NUM_ITR), 0.0);
    EXPECT_LE(fp.value(STR_NUM_ITR), 600.0);
    EXPECT_DOUBLE_EQ(fp.value(STR_FREE_PARS), 1.0);
    EXPECT_GE(fp.value(STR_RESIDUAL), 0.0);
}

TEST_F(NloptFitTest, MinimizeReducesTheResidual)
{
    Fit_Parameters<double> near_truth = single_free_amplitude(2.9);
    _optimizer.minimize(&near_truth, &_spectra, &_elements, _model, full_range(),
                        &_zero_background, false);

    Fit_Parameters<double> far_start = single_free_amplitude(1.0);
    far_start.add_parameter(Fit_Param<double>(STR_RESIDUAL, 0.0));
    // Stop almost immediately so the residual reflects a barely optimised fit.
    NLOPT_Optimizer<double> stingy;
    stingy.set_options({ { STR_OPT_MAXITER, 2.0 } });
    stingy.minimize(&far_start, &_spectra, &_elements, _model, full_range(),
                    &_zero_background, false);

    EXPECT_LT(near_truth.value(STR_RESIDUAL), far_start.value(STR_RESIDUAL));
}

TEST_F(NloptFitTest, MinimizeUpdatesLastDetailedOutcome)
{
    Fit_Parameters<double> fp = single_free_amplitude(2.0);
    _optimizer.minimize(&fp, &_spectra, &_elements, _model, full_range(),
                        &_zero_background, false);

    const std::string outcome = _optimizer.get_last_detailed_outcome();
    EXPECT_FALSE(outcome.empty());
    EXPECT_NE(outcome, "Unknown info status");
}

TEST_F(NloptFitTest, MinimizeInvokesTheStatusCallback)
{
    Fit_Parameters<double> fp = single_free_amplitude(2.0);

    size_t calls = 0;
    size_t last_total = 0;
    Callback_Func_Status_Def cb = [&calls, &last_total](size_t cur, size_t total)
    {
        calls++;
        last_total = total;
        EXPECT_GT(cur, (size_t)0);
    };

    _optimizer.minimize(&fp, &_spectra, &_elements, _model, full_range(),
                        &_zero_background, false, &cb);

    EXPECT_GT(calls, (size_t)0);
    EXPECT_EQ(last_total, (size_t)600);
}

TEST_F(NloptFitTest, MinimizeHonoursTheIterationCap)
{
    Fit_Parameters<double> fp = single_free_amplitude(2.0);

    NLOPT_Optimizer<double> capped;
    capped.set_options({ { STR_OPT_MAXITER, 5.0 }, { STR_OPT_XTOL, 1.0e-14 } });
    capped.minimize(&fp, &_spectra, &_elements, _model, full_range(),
                    &_zero_background, false);

    ASSERT_TRUE(fp.contains(STR_NUM_ITR));
    EXPECT_LE(fp.value(STR_NUM_ITR), 6.0);
}

TEST_F(NloptFitTest, MinimizeWorksThroughTheOptimizerBasePointer)
{
    Optimizer<double>* base = &_optimizer;
    Fit_Parameters<double> fp = single_free_amplitude(2.0);

    OPTIMIZER_OUTCOME outcome = base->minimize(&fp, &_spectra, &_elements, _model,
                                               full_range(), &_zero_background, false);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::FAILED);
    EXPECT_NEAR(fp.value("Fe"), 3.0, 0.01);
    EXPECT_TRUE(base->get_options().contains(STR_OPT_MAXITER));
    EXPECT_FALSE(base->get_algorithm_list().empty());
}

TEST_F(NloptFitTest, MinimizeFuncRecoversAScaleFactor)
{
    // A trivially separable problem: the model is template * 10^amplitude.
    ArrayTr<double> templ(kNumChannels);
    for (Eigen::Index i = 0; i < (Eigen::Index)kNumChannels; ++i)
    {
        templ[i] = 1.0 + std::sin((double)i * 0.05) * 0.5;
    }

    Spectra<double> target(kNumChannels);
    const double truth = 2.0;
    for (Eigen::Index i = 0; i < (Eigen::Index)kNumChannels; ++i)
    {
        target[i] = templ[i] * std::pow(10.0, truth);
    }

    Gen_Func_Def<double> func = [&templ](const Base_Model<double>&,
                                         const Fit_Parameters<double>* const fp,
                                         const Range* const,
                                         Spectra<double>* out)
    {
        const ArrayTr<double> modeled = templ * std::pow(10.0, fp->value("scale"));
        *out = Spectra<double>(modeled);
    };

    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("scale", -5.0, 5.0, 0.5, 0.2,
                                       E_Bound_Type::LIMITED_LO_HI));

    ArrayTr<double> background = ArrayTr<double>::Zero(kNumChannels);
    OPTIMIZER_OUTCOME outcome = _optimizer.minimize_func(_model, &fp, &target,
                                                         full_range(), &background,
                                                         func, false);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::FAILED);
    EXPECT_NEAR(fp.value("scale"), truth, 0.005);
    EXPECT_TRUE(fp.contains(STR_NUM_ITR));
    EXPECT_TRUE(fp.contains(STR_RESIDUAL));
    EXPECT_DOUBLE_EQ(fp.value(STR_FREE_PARS), 1.0);
}

TEST_F(NloptFitTest, MinimizeFuncHonoursTheIterationOverride)
{
    ArrayTr<double> templ = ArrayTr<double>::Constant(kNumChannels, 1.0);
    Spectra<double> target(kNumChannels);
    target.setConstant(100.0);

    Gen_Func_Def<double> func = [&templ](const Base_Model<double>&,
                                         const Fit_Parameters<double>* const fp,
                                         const Range* const,
                                         Spectra<double>* out)
    {
        const ArrayTr<double> modeled = templ * std::pow(10.0, fp->value("scale"));
        *out = Spectra<double>(modeled);
    };

    ArrayTr<double> background = ArrayTr<double>::Zero(kNumChannels);

    Fit_Parameters<double> capped;
    capped.add_parameter(Fit_Param<double>("scale", -5.0, 5.0, 0.0, 0.01,
                                           E_Bound_Type::LIMITED_LO_HI));
    _optimizer.minimize_func(_model, &capped, &target, full_range(), &background,
                             func, false, 4.0);
    ASSERT_TRUE(capped.contains(STR_NUM_ITR));
    EXPECT_LE(capped.value(STR_NUM_ITR), 5.0);

    Fit_Parameters<double> uncapped;
    uncapped.add_parameter(Fit_Param<double>("scale", -5.0, 5.0, 0.0, 0.01,
                                             E_Bound_Type::LIMITED_LO_HI));
    _optimizer.minimize_func(_model, &uncapped, &target, full_range(), &background,
                             func, false, 0.0);
    EXPECT_GT(uncapped.value(STR_NUM_ITR), capped.value(STR_NUM_ITR));
}

TEST_F(NloptFitTest, MinimizeFuncIgnoresANonFiniteIterationOverride)
{
    ArrayTr<double> templ = ArrayTr<double>::Constant(kNumChannels, 1.0);
    Spectra<double> target(kNumChannels);
    target.setConstant(100.0);

    Gen_Func_Def<double> func = [&templ](const Base_Model<double>&,
                                         const Fit_Parameters<double>* const fp,
                                         const Range* const,
                                         Spectra<double>* out)
    {
        const ArrayTr<double> modeled = templ * std::pow(10.0, fp->value("scale"));
        *out = Spectra<double>(modeled);
    };

    ArrayTr<double> background = ArrayTr<double>::Zero(kNumChannels);

    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("scale", -5.0, 5.0, 1.0, 0.2,
                                       E_Bound_Type::LIMITED_LO_HI));

    OPTIMIZER_OUTCOME outcome =
        _optimizer.minimize_func(_model, &fp, &target, full_range(), &background, func,
                                 false, std::numeric_limits<double>::quiet_NaN());

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::FAILED);
    EXPECT_NEAR(fp.value("scale"), 2.0, 0.005);
}

TEST_F(NloptFitTest, AllAlgorithmsProduceAFiniteResult)
{
    // Each enabled algorithm must at least run to completion and leave finite
    // parameters behind. Global algorithms are not expected to be accurate in
    // only a handful of evaluations, so only finiteness is asserted.
    NLOPT_Optimizer<double> opt;
    opt.set_options({ { STR_OPT_MAXITER, 60.0 } });

    for (const auto& name : opt.get_algorithm_list())
    {
        ASSERT_TRUE(opt.set_algorithm(name));

        Fit_Parameters<double> fp = single_free_amplitude(2.5);
        opt.minimize(&fp, &_spectra, &_elements, _model, full_range(),
                     &_zero_background, false);

        EXPECT_TRUE(std::isfinite(fp.value("Fe"))) << "algorithm " << name;
        EXPECT_GE(fp.value("Fe"), -11.0) << "algorithm " << name;
        EXPECT_LE(fp.value("Fe"), 20.0) << "algorithm " << name;
    }
}

TEST_F(NloptFitTest, MinimizeOnAnAllZeroSpectrumStaysFinite)
{
    Spectra<double> zeros(kNumChannels);
    zeros.setZero();

    Fit_Parameters<double> fp = single_free_amplitude(2.0);

    OPTIMIZER_OUTCOME outcome = _optimizer.minimize(&fp, &zeros, &_elements, _model,
                                                    full_range(), &_zero_background, false);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::CRASHED);
    EXPECT_TRUE(std::isfinite(fp.value("Fe")));
}

TEST_F(NloptFitTest, FloatSpecialisationRunsAFit)
{
    Gaussian_Model<float> fmodel;
    Fit_Parameters<float> cfg = clean_params(fmodel);
    fmodel.update_fit_params_values(&cfg);

    auto fe = make_single_line_element<float>("Fe", 26, 6.4f);
    Fit_Element_Map_Dict<float> elements;
    elements["Fe"] = fe;

    Fit_Parameters<float> truth = clean_params(fmodel);
    truth.add_parameter(Fit_Param<float>("Fe", 3.0f));
    Spectra<float> spectra = fmodel.model_spectrum(&truth, &elements, nullptr, full_range());

    Fit_Parameters<float> fp = clean_params(fmodel);
    fp.set_all(E_Bound_Type::FIXED);
    fp.add_parameter(Fit_Param<float>("Fe", -11.0f, 20.0f, 2.5f, 0.2f,
                                      E_Bound_Type::LIMITED_LO_HI));

    NLOPT_Optimizer<float> opt;
    opt.set_options({ { STR_OPT_MAXITER, 400.0f } });

    ArrayTr<float> background = ArrayTr<float>::Zero(kNumChannels);
    OPTIMIZER_OUTCOME outcome = opt.minimize(&fp, &spectra, &elements, fmodel,
                                             full_range(), &background, false);

    EXPECT_NE(outcome, OPTIMIZER_OUTCOME::FAILED);
    EXPECT_NEAR(fp.value("Fe"), 3.0f, 0.02f);
}
