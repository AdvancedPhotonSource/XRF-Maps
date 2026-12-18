// Unit tests for fitting::models::Gaussian_Model<T_real> and the
// fitting::models::Base_Model<T_real> interface it implements.
//
// Covers:
//   - construction / default fit parameters
//   - reset_to_default_fit_params(), update_fit_params_values(),
//     update_and_add_fit_params_values_gt_zero(), print_fit_params()
//   - set_fit_params_preset() for every Fit_Params_Preset value
//   - peak(), step(), tail()  (the analytic peak shapes)
//   - elastic_peak(), compton_peak(), escape_peak()
//   - model_spectrum_element(), model_spectrum(), model_spectrum_mp()
//   - dispatch through a Base_Model<T_real>& reference
//
// The tests never touch the reference/ data files or any dataset: synthetic
// Element_Info objects with a single K-alpha line are built in-process, so every
// number below is reproducible from the source alone.
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_gaussian_model
//   ./bin/test_gaussian_model

#include <gtest/gtest.h>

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
#include "fitting/models/base_model.h"
#include "fitting/models/gaussian_model.h"

using namespace data_struct;
using namespace fitting::models;

namespace
{

// Same literal the model uses, so analytic expectations match bit-for-bit math.
const double kSqrt2xPi = 2.506628275;

// Energy calibration used by every test: channel i sits at i * 0.02 keV, so the
// 500 channel spectrum spans 0 .. 9.98 keV.
const double kEnergyOffset = 0.0;
const double kEnergySlope = 0.02;
const size_t kNumChannels = 500;
const double kIncidentEnergy = 9.0;

// ------------------------------------------------------------------
// Synthetic element database
// ------------------------------------------------------------------

// Henke-style energy grid (eV) used to interpolate the detector scattering
// factor. Two points are enough: the generator only brackets the line energy.
std::vector<float>* synthetic_henke_grid()
{
    static std::vector<float> grid = { 10.0f, 30000.0f };
    return &grid;
}

// Element_Info objects are referenced by raw pointer from Fit_Element_Map, so
// they must outlive every element map. They are owned here for the life of the
// process and released at exit.
template<typename T>
std::vector<std::unique_ptr<Element_Info<T>>>& element_info_registry()
{
    static std::vector<std::unique_ptr<Element_Info<T>>> registry;
    return registry;
}

// "Si" has to be the detector name: the energy-ratio generator refuses any
// detector element missing from Henke_Compound_Density_Map.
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

// An element with exactly one non-zero K line. Lines whose energy is 0 are
// dropped by generate_energy_ratio(), so the result is a single Gaussian whose
// integral is analytically known.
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
    // Far below kIncidentEnergy so check_binding_energy() lets the line through.
    info->bindingE["K"] = (T)1.0;
    element_info_registry<T>().push_back(std::move(owned));

    auto element = std::make_shared<Fit_Element_Map<T>>(name, info);
    element->init_energy_ratio_for_detector_element(synthetic_detector_element<T>());
    return element;
}

// Fit parameters with the tail / step contributions switched off, so the modeled
// element peak is a pure Gaussian whose area is exactly 10^amplitude.
template<typename T>
Fit_Parameters<T> clean_params(Gaussian_Model<T>& model)
{
    Fit_Parameters<T> fp = model.fit_parameters();
    fp[STR_ENERGY_OFFSET].value = (T)kEnergyOffset;
    fp[STR_ENERGY_SLOPE].value = (T)kEnergySlope;
    fp[STR_ENERGY_QUADRATIC].value = (T)0.0;
    fp[STR_FWHM_OFFSET].value = (T)0.12;
    fp[STR_FWHM_FANOPRIME].value = (T)0.00012;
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

class GaussianModelTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        _params = clean_params(_model);
        _fe = make_single_line_element<double>("Fe", 26, 6.4);
        _ca = make_single_line_element<double>("Ca", 20, 3.69);
    }

    Gaussian_Model<double> _model;
    Fit_Parameters<double> _params;
    std::shared_ptr<Fit_Element_Map<double>> _fe;
    std::shared_ptr<Fit_Element_Map<double>> _ca;
};

} // namespace

// ============================================================
// Construction and default fit parameters
// ============================================================

TEST(GaussianModelConstruction, DefaultParametersArePopulated)
{
    Gaussian_Model<double> model;
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_GT(fp.size(), (size_t)20);
    EXPECT_TRUE(fp.contains(STR_ENERGY_OFFSET));
    EXPECT_TRUE(fp.contains(STR_ENERGY_SLOPE));
    EXPECT_TRUE(fp.contains(STR_ENERGY_QUADRATIC));
    EXPECT_TRUE(fp.contains(STR_FWHM_OFFSET));
    EXPECT_TRUE(fp.contains(STR_FWHM_FANOPRIME));
    EXPECT_TRUE(fp.contains(STR_COHERENT_SCT_ENERGY));
    EXPECT_TRUE(fp.contains(STR_COHERENT_SCT_AMPLITUDE));
    EXPECT_TRUE(fp.contains(STR_COMPTON_ANGLE));
    EXPECT_TRUE(fp.contains(STR_COMPTON_AMPLITUDE));
    EXPECT_TRUE(fp.contains(STR_SNIP_WIDTH));
    EXPECT_TRUE(fp.contains(STR_SI_ESCAPE));
    EXPECT_TRUE(fp.contains(STR_ESCAPE_LINEAR));
}

TEST(GaussianModelConstruction, SelectedDefaultValues)
{
    Gaussian_Model<double> model;
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_DOUBLE_EQ(fp.value(STR_ENERGY_OFFSET), 0.0);
    EXPECT_DOUBLE_EQ(fp.value(STR_ENERGY_SLOPE), 1.0);
    EXPECT_DOUBLE_EQ(fp.value(STR_ENERGY_QUADRATIC), 0.0);
    EXPECT_DOUBLE_EQ(fp.value(STR_FWHM_OFFSET), 0.12);
    EXPECT_DOUBLE_EQ(fp.value(STR_COMPTON_ANGLE), 90.0);
    EXPECT_DOUBLE_EQ(fp.value(STR_MIN_ENERGY_TO_FIT), 1.0);
    EXPECT_DOUBLE_EQ(fp.value(STR_MAX_ENERGY_TO_FIT), 11.0);
    EXPECT_DOUBLE_EQ(fp.value(STR_SI_ESCAPE), 0.0);
}

TEST(GaussianModelConstruction, EnergyParametersAreFreeByDefault)
{
    Gaussian_Model<double> model;
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_EQ(fp.at(STR_ENERGY_OFFSET).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_ENERGY_SLOPE).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_ENERGY_QUADRATIC).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_MIN_ENERGY_TO_FIT).bound_type, E_Bound_Type::FIXED);
}

TEST(GaussianModelConstruction, FloatInstantiationMatchesDouble)
{
    Gaussian_Model<float> fmodel;
    Gaussian_Model<double> dmodel;
    EXPECT_EQ(fmodel.fit_parameters().size(), dmodel.fit_parameters().size());
    EXPECT_FLOAT_EQ(fmodel.fit_parameters().value(STR_FWHM_OFFSET), 0.12f);
}

// ============================================================
// update / reset of fit parameters
// ============================================================

TEST(GaussianModelParams, UpdateFitParamsValues)
{
    Gaussian_Model<double> model;

    Fit_Parameters<double> override_fp = model.fit_parameters();
    override_fp[STR_ENERGY_SLOPE].value = 0.0123;
    model.update_fit_params_values(&override_fp);

    EXPECT_DOUBLE_EQ(model.fit_parameters().value(STR_ENERGY_SLOPE), 0.0123);
}

TEST(GaussianModelParams, UpdateIgnoresUnknownNames)
{
    Gaussian_Model<double> model;
    const size_t before = model.fit_parameters().size();

    Fit_Parameters<double> override_fp;
    override_fp.add_parameter(Fit_Param<double>("NOT_A_REAL_PARAM", 42.0));
    model.update_fit_params_values(&override_fp);

    EXPECT_EQ(model.fit_parameters().size(), before);
    EXPECT_FALSE(model.fit_parameters().contains("NOT_A_REAL_PARAM"));
}

TEST(GaussianModelParams, ResetRestoresDefaults)
{
    Gaussian_Model<double> model;

    Fit_Parameters<double> override_fp = model.fit_parameters();
    override_fp[STR_ENERGY_SLOPE].value = 7.5;
    model.update_fit_params_values(&override_fp);
    ASSERT_DOUBLE_EQ(model.fit_parameters().value(STR_ENERGY_SLOPE), 7.5);

    model.reset_to_default_fit_params();

    EXPECT_DOUBLE_EQ(model.fit_parameters().value(STR_ENERGY_SLOPE), 1.0);
}

TEST(GaussianModelParams, ResetAlsoDropsAddedParameters)
{
    Gaussian_Model<double> model;

    Fit_Parameters<double> extra;
    extra.add_parameter(Fit_Param<double>("Fe", 3.0));
    model.update_and_add_fit_params_values_gt_zero(&extra);
    ASSERT_TRUE(model.fit_parameters().contains("Fe"));

    model.reset_to_default_fit_params();

    EXPECT_FALSE(model.fit_parameters().contains("Fe"));
}

TEST(GaussianModelParams, UpdateAndAddOnlyKeepsPositiveValues)
{
    Gaussian_Model<double> model;

    Fit_Parameters<double> extra;
    extra.add_parameter(Fit_Param<double>("Fe", 3.0));
    extra.add_parameter(Fit_Param<double>("Ca", 0.0));
    extra.add_parameter(Fit_Param<double>("Zn", -1.0));
    model.update_and_add_fit_params_values_gt_zero(&extra);

    EXPECT_TRUE(model.fit_parameters().contains("Fe"));
    EXPECT_DOUBLE_EQ(model.fit_parameters().value("Fe"), 3.0);
    EXPECT_FALSE(model.fit_parameters().contains("Ca"));
    EXPECT_FALSE(model.fit_parameters().contains("Zn"));
}

TEST(GaussianModelParams, PrintFitParamsDoesNotThrow)
{
    Gaussian_Model<double> model;
    testing::internal::CaptureStdout();
    EXPECT_NO_THROW(model.print_fit_params());
    testing::internal::GetCapturedStdout();
}

// ============================================================
// set_fit_params_preset
// ============================================================

TEST(GaussianModelPreset, MatrixBatchFitFixesEverythingButAmplitudes)
{
    Gaussian_Model<double> model;
    model.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_EQ(fp.at(STR_ENERGY_OFFSET).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_ENERGY_SLOPE).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_FWHM_OFFSET).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_COHERENT_SCT_ENERGY).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_COHERENT_SCT_AMPLITUDE).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_COMPTON_AMPLITUDE).bound_type, E_Bound_Type::LIMITED_LO_HI);
}

TEST(GaussianModelPreset, NotSetBehavesLikeMatrixBatchFit)
{
    Gaussian_Model<double> a;
    Gaussian_Model<double> b;
    a.set_fit_params_preset(Fit_Params_Preset::NOT_SET);
    b.set_fit_params_preset(Fit_Params_Preset::MATRIX_BATCH_FIT);

    for (const auto& itr : a.fit_parameters())
    {
        ASSERT_TRUE(b.fit_parameters().contains(itr.first));
        EXPECT_EQ(itr.second.bound_type, b.fit_parameters().at(itr.first).bound_type)
            << "bound type differs for " << itr.first;
    }
}

TEST(GaussianModelPreset, BatchFitNoTailsFreesEnergyAndFwhmButFixesTails)
{
    Gaussian_Model<double> model;
    model.set_fit_params_preset(Fit_Params_Preset::BATCH_FIT_NO_TAILS);
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_EQ(fp.at(STR_ENERGY_OFFSET).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_ENERGY_SLOPE).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_ENERGY_QUADRATIC).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_FWHM_OFFSET).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_FWHM_FANOPRIME).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_F_TAIL_OFFSET).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_KB_F_TAIL_OFFSET).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_COMPTON_GAMMA).bound_type, E_Bound_Type::FIXED);
}

TEST(GaussianModelPreset, BatchFitWithTailsFreesTailParameters)
{
    Gaussian_Model<double> model;
    model.set_fit_params_preset(Fit_Params_Preset::BATCH_FIT_WITH_TAILS);
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_EQ(fp.at(STR_F_TAIL_OFFSET).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_F_TAIL_LINEAR).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_KB_F_TAIL_OFFSET).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_KB_F_TAIL_LINEAR).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_COMPTON_GAMMA).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_F_TAIL_QUADRATIC).bound_type, E_Bound_Type::FIXED);
}

TEST(GaussianModelPreset, BatchFitWithFreeEnergyFixesFwhm)
{
    Gaussian_Model<double> model;
    model.set_fit_params_preset(Fit_Params_Preset::BATCH_FIT_WITH_FREE_ENERGY);
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_EQ(fp.at(STR_ENERGY_OFFSET).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_ENERGY_SLOPE).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_FWHM_OFFSET).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_FWHM_FANOPRIME).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at(STR_COMPTON_ANGLE).bound_type, E_Bound_Type::FIXED);
}

TEST(GaussianModelPreset, BatchFitNoTailsEQuadFreesQuadratic)
{
    Gaussian_Model<double> model;
    model.set_fit_params_preset(Fit_Params_Preset::BATCH_FIT_NO_TAILS_E_QUAD);
    const Fit_Parameters<double>& fp = model.fit_parameters();

    EXPECT_EQ(fp.at(STR_ENERGY_QUADRATIC).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_ENERGY_OFFSET).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(fp.at(STR_COMPTON_F_TAIL).bound_type, E_Bound_Type::LIMITED_LO_HI);
}

TEST(GaussianModelPreset, PresetDoesNotChangeValues)
{
    Gaussian_Model<double> model;
    const double slope_before = model.fit_parameters().value(STR_ENERGY_SLOPE);

    model.set_fit_params_preset(Fit_Params_Preset::BATCH_FIT_WITH_TAILS);

    EXPECT_DOUBLE_EQ(model.fit_parameters().value(STR_ENERGY_SLOPE), slope_before);
}

// ============================================================
// peak()
// ============================================================

TEST(GaussianModelPeak, AmplitudeAtCentreMatchesFormula)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(5);
    de << -2.0, -1.0, 0.0, 1.0, 2.0;

    const double gain = 0.5;
    const double sigma = 1.5;
    ArrayTr<double> p = model.peak(gain, sigma, de);

    ASSERT_EQ(p.size(), 5);
    EXPECT_NEAR(p[2], gain / (sigma * kSqrt2xPi), 1e-12);
}

TEST(GaussianModelPeak, IsSymmetricAboutZeroDelta)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(5);
    de << -2.0, -1.0, 0.0, 1.0, 2.0;

    ArrayTr<double> p = model.peak(1.0, 1.0, de);

    EXPECT_NEAR(p[0], p[4], 1e-14);
    EXPECT_NEAR(p[1], p[3], 1e-14);
    EXPECT_GT(p[2], p[1]);
}

TEST(GaussianModelPeak, MatchesClosedFormAtEveryPoint)
{
    Gaussian_Model<double> model;
    const double gain = 0.02;
    const double sigma = 0.07;

    ArrayTr<double> de(7);
    de << -0.3, -0.2, -0.05, 0.0, 0.05, 0.2, 0.3;

    ArrayTr<double> p = model.peak(gain, sigma, de);

    for (Eigen::Index i = 0; i < de.size(); ++i)
    {
        const double expected = gain / (sigma * kSqrt2xPi)
                                * std::exp(-0.5 * (de[i] / sigma) * (de[i] / sigma));
        EXPECT_NEAR(p[i], expected, 1e-12) << "at index " << i;
    }
}

TEST(GaussianModelPeak, IntegralEqualsGainOverBinWidth)
{
    // Sum over a dense grid approximates gain / bin_width. With gain == the bin
    // width (the usual calibration, gain == ENERGY_SLOPE) the area is 1.
    Gaussian_Model<double> model;
    const double bin = 0.02;
    const double sigma = 0.1;

    ArrayTr<double> de(601);
    for (Eigen::Index i = 0; i < de.size(); ++i)
    {
        de[i] = (double)(i - 300) * bin;
    }

    ArrayTr<double> p = model.peak(bin, sigma, de);

    EXPECT_NEAR(p.sum(), 1.0, 1e-6);
}

TEST(GaussianModelPeak, NarrowerSigmaGivesTallerPeak)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(1);
    de << 0.0;

    EXPECT_GT(model.peak(1.0, 0.05, de)[0], model.peak(1.0, 0.1, de)[0]);
}

TEST(GaussianModelPeak, AllValuesArePositiveAndFinite)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(201);
    for (Eigen::Index i = 0; i < de.size(); ++i)
    {
        de[i] = (double)(i - 100) * 0.05;
    }

    ArrayTr<double> p = model.peak(0.02, 0.08, de);

    for (Eigen::Index i = 0; i < p.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(p[i]));
        EXPECT_GE(p[i], 0.0);
    }
}

// ============================================================
// step()
// ============================================================

TEST(GaussianModelStep, ValueAtZeroIsHalfPlateau)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(1);
    de << 0.0;

    const double gain = 0.02;
    const double peak_e = 6.4;
    ArrayTr<double> s = model.step(gain, 0.07, de, peak_e);

    EXPECT_NEAR(s[0], gain / 2.0 / peak_e, 1e-15);
}

TEST(GaussianModelStep, IsMonotonicallyDecreasing)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(41);
    for (Eigen::Index i = 0; i < de.size(); ++i)
    {
        de[i] = (double)(i - 20) * 0.02;
    }

    ArrayTr<double> s = model.step(0.02, 0.07, de, 6.4);

    for (Eigen::Index i = 1; i < s.size(); ++i)
    {
        EXPECT_LE(s[i], s[i - 1] + 1e-15) << "not decreasing at " << i;
    }
}

TEST(GaussianModelStep, SaturatesBelowAndVanishesAbove)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(2);
    de << -5.0, 5.0;

    const double gain = 0.02;
    const double peak_e = 6.4;
    ArrayTr<double> s = model.step(gain, 0.07, de, peak_e);

    EXPECT_NEAR(s[0], gain / peak_e, 1e-12);  // erfc(-inf) == 2
    EXPECT_NEAR(s[1], 0.0, 1e-12);            // erfc(+inf) == 0
}

TEST(GaussianModelStep, OutputSizeMatchesInput)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(17);
    de.setZero();
    EXPECT_EQ(model.step(1.0, 1.0, de, 1.0).size(), 17);
}

// ============================================================
// tail()
// ============================================================

TEST(GaussianModelTail, IsPositiveAndFinite)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(101);
    for (Eigen::Index i = 0; i < de.size(); ++i)
    {
        de[i] = (double)(i - 50) * 0.02;
    }

    ArrayTr<double> t = model.tail(0.02, 0.07, de, 2.2);

    for (Eigen::Index i = 0; i < t.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(t[i])) << "at " << i;
        EXPECT_GT(t[i], 0.0) << "at " << i;
    }
}

TEST(GaussianModelTail, IsContinuousAcrossTheBranchAtZero)
{
    // The lambda switches formula at delta_energy == 0 where exp(0) == 1, so the
    // two branches must agree in the limit.
    Gaussian_Model<double> model;
    ArrayTr<double> de(3);
    de << -1e-12, 0.0, 1e-12;

    ArrayTr<double> t = model.tail(0.02, 0.07, de, 2.2);

    // The function has a finite slope of order 1 here, so a 1e-12 step may only
    // move the value by ~1e-12; anything larger would be a real jump.
    EXPECT_NEAR(t[0], t[1], 1e-10);
    EXPECT_NEAR(t[1], t[2], 1e-10);
}

TEST(GaussianModelTail, DecreasesOnThePositiveSide)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(20);
    for (Eigen::Index i = 0; i < de.size(); ++i)
    {
        de[i] = (double)i * 0.01;
    }

    ArrayTr<double> t = model.tail(0.02, 0.07, de, 2.2);

    for (Eigen::Index i = 1; i < t.size(); ++i)
    {
        EXPECT_LT(t[i], t[i - 1]) << "not decreasing at " << i;
    }
}

TEST(GaussianModelTail, LargerGammaStretchesTheLowSide)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(1);
    de << -0.5;

    const double narrow = model.tail(0.02, 0.07, de, 1.0)[0];
    const double wide = model.tail(0.02, 0.07, de, 5.0)[0];

    EXPECT_GT(wide, narrow);
}

TEST(GaussianModelTail, OutputSizeMatchesInput)
{
    Gaussian_Model<double> model;
    ArrayTr<double> de(9);
    de.setZero();
    EXPECT_EQ(model.tail(1.0, 1.0, de, 1.0).size(), 9);
}

// ============================================================
// elastic_peak()
// ============================================================

TEST_F(GaussianModelTest, ElasticPeakIntegratesToTenToTheAmplitude)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params[STR_COHERENT_SCT_AMPLITUDE].value = 2.0;  // 100 counts

    ArrayTr<double> elastic = _model.elastic_peak(&_params, ev, kEnergySlope);

    ASSERT_EQ(elastic.size(), (Eigen::Index)kNumChannels);
    EXPECT_NEAR(elastic.sum(), 100.0, 100.0 * 1e-4);
}

TEST_F(GaussianModelTest, ElasticPeakIsCentredOnCoherentEnergy)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    ArrayTr<double> elastic = _model.elastic_peak(&_params, ev, kEnergySlope);

    Eigen::Index max_idx = 0;
    elastic.maxCoeff(&max_idx);

    EXPECT_NEAR(ev[max_idx], kIncidentEnergy, kEnergySlope);
}

TEST_F(GaussianModelTest, ElasticPeakScalesLogarithmically)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    _params[STR_COHERENT_SCT_AMPLITUDE].value = 2.0;
    const double a = _model.elastic_peak(&_params, ev, kEnergySlope).sum();
    _params[STR_COHERENT_SCT_AMPLITUDE].value = 3.0;
    const double b = _model.elastic_peak(&_params, ev, kEnergySlope).sum();

    EXPECT_NEAR(b / a, 10.0, 1e-6);
}

TEST_F(GaussianModelTest, ElasticPeakReturnsNanWhenSigmaIsNotFinite)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params[STR_FWHM_FANOPRIME].value = std::numeric_limits<double>::infinity();

    testing::internal::CaptureStdout();
    ArrayTr<double> elastic = _model.elastic_peak(&_params, ev, kEnergySlope);
    testing::internal::GetCapturedStdout();

    ASSERT_EQ(elastic.size(), (Eigen::Index)kNumChannels);
    for (Eigen::Index i = 0; i < elastic.size(); ++i)
    {
        EXPECT_TRUE(std::isnan(elastic[i])) << "at " << i;
    }
}

// ============================================================
// compton_peak()
// ============================================================

TEST_F(GaussianModelTest, ComptonPeakSitsBelowTheElasticPeak)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    ArrayTr<double> elastic = _model.elastic_peak(&_params, ev, kEnergySlope);
    ArrayTr<double> compton = _model.compton_peak(&_params, ev, kEnergySlope);

    Eigen::Index elastic_idx = 0;
    Eigen::Index compton_idx = 0;
    elastic.maxCoeff(&elastic_idx);
    compton.maxCoeff(&compton_idx);

    EXPECT_LT(compton_idx, elastic_idx);
}

TEST_F(GaussianModelTest, ComptonPeakIntegratesToTenToTheAmplitudeWithoutTails)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params[STR_COMPTON_AMPLITUDE].value = 2.0;

    ArrayTr<double> compton = _model.compton_peak(&_params, ev, kEnergySlope);

    EXPECT_NEAR(compton.sum(), 100.0, 100.0 * 1e-3);
}

TEST_F(GaussianModelTest, ComptonTailAddsCounts)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    const double without = _model.compton_peak(&_params, ev, kEnergySlope).sum();

    _params[STR_COMPTON_F_TAIL].value = 0.2;
    const double with = _model.compton_peak(&_params, ev, kEnergySlope).sum();

    EXPECT_GT(with, 0.0);
    EXPECT_GT(without, 0.0);
    // The tail is normalised into faktor, so switching it on redistributes but
    // never produces negative or non finite counts.
    ArrayTr<double> tailed = _model.compton_peak(&_params, ev, kEnergySlope);
    for (Eigen::Index i = 0; i < tailed.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(tailed[i]));
        EXPECT_GE(tailed[i], 0.0);
    }
}

TEST_F(GaussianModelTest, ComptonStepAndHighTailStayFinite)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params[STR_COMPTON_F_STEP].value = 0.1;
    _params[STR_COMPTON_F_TAIL].value = 0.1;
    _params[STR_COMPTON_HI_F_TAIL].value = 0.05;

    ArrayTr<double> compton = _model.compton_peak(&_params, ev, kEnergySlope);

    ASSERT_EQ(compton.size(), (Eigen::Index)kNumChannels);
    for (Eigen::Index i = 0; i < compton.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(compton[i])) << "at " << i;
        EXPECT_GE(compton[i], 0.0) << "at " << i;
    }
    EXPECT_GT(compton.sum(), 0.0);
}

TEST_F(GaussianModelTest, ComptonAngleZeroGivesNoEnergyShift)
{
    // cos(0) == 1, so the Compton energy collapses onto the incident energy.
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params[STR_COMPTON_ANGLE].value = 0.0;

    ArrayTr<double> compton = _model.compton_peak(&_params, ev, kEnergySlope);
    Eigen::Index idx = 0;
    compton.maxCoeff(&idx);

    EXPECT_NEAR(ev[idx], kIncidentEnergy, kEnergySlope);
}

TEST_F(GaussianModelTest, ComptonPeakReturnsNanWhenSigmaIsNotFinite)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params[STR_FWHM_OFFSET].value = std::numeric_limits<double>::infinity();

    testing::internal::CaptureStdout();
    ArrayTr<double> compton = _model.compton_peak(&_params, ev, kEnergySlope);
    testing::internal::GetCapturedStdout();

    for (Eigen::Index i = 0; i < compton.size(); ++i)
    {
        EXPECT_TRUE(std::isnan(compton[i])) << "at " << i;
    }
}

// ============================================================
// escape_peak()
// ============================================================

TEST_F(GaussianModelTest, EscapePeakIsShiftedDownBySiliconEscapeEnergy)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    ArrayTr<double> spectra(kNumChannels);
    spectra.setZero();
    const Eigen::Index spike = 300;
    spectra[spike] = 1000.0;

    ArrayTr<double> escape = _model.escape_peak(spectra, ev, 0.01, 0.0);

    ASSERT_EQ(escape.size(), (Eigen::Index)kNumChannels);
    Eigen::Index idx = 0;
    const double max_val = escape.maxCoeff(&idx);

    EXPECT_GT(max_val, 0.0);
    // 1.73998 keV is the Si K escape energy hard coded in the model.
    EXPECT_NEAR(ev[spike] - ev[idx], 1.73998, kEnergySlope);
}

TEST_F(GaussianModelTest, EscapePeakScalesWithFactor)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    ArrayTr<double> spectra(kNumChannels);
    spectra.setZero();
    spectra[300] = 1000.0;

    const double a = _model.escape_peak(spectra, ev, 0.01, 0.0).sum();
    const double b = _model.escape_peak(spectra, ev, 0.02, 0.0).sum();

    EXPECT_NEAR(b, 2.0 * a, 1e-9);
    EXPECT_NEAR(a, 10.0, 1e-9);
}

TEST_F(GaussianModelTest, EscapePeakIsZeroWhenFactorIsZero)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    ArrayTr<double> spectra(kNumChannels);
    spectra.setConstant(50.0);

    ArrayTr<double> escape = _model.escape_peak(spectra, ev, 0.0, 0.0);

    for (Eigen::Index i = 0; i < escape.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(escape[i], 0.0) << "at " << i;
    }
}

TEST_F(GaussianModelTest, EscapePeakNeverGoesNegative)
{
    // escape_linear is strongly negative, but the factor is clamped at zero.
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    ArrayTr<double> spectra(kNumChannels);
    spectra.setConstant(50.0);

    ArrayTr<double> escape = _model.escape_peak(spectra, ev, 0.01, -10.0);

    for (Eigen::Index i = 0; i < escape.size(); ++i)
    {
        EXPECT_GE(escape[i], 0.0) << "at " << i;
        EXPECT_TRUE(std::isfinite(escape[i])) << "at " << i;
    }
}

TEST_F(GaussianModelTest, EscapePeakTailChannelsAreZero)
{
    // The top ~1.74 keV of the range has no source channel to copy from.
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    ArrayTr<double> spectra(kNumChannels);
    spectra.setConstant(50.0);

    ArrayTr<double> escape = _model.escape_peak(spectra, ev, 0.01, 0.0);

    const Eigen::Index bins = (Eigen::Index)std::round(1.73998 / kEnergySlope);
    for (Eigen::Index i = escape.size() - bins + 1; i < escape.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(escape[i], 0.0) << "at " << i;
    }
}

// ============================================================
// model_spectrum_element()
// ============================================================

TEST_F(GaussianModelTest, ElementModelIntegratesToTenToTheAmplitude)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));  // 1000 counts

    Spectra<double> model_spec = _model.model_spectrum_element(&_params, _fe.get(), ev, nullptr);

    ASSERT_EQ(model_spec.size(), (Eigen::Index)kNumChannels);
    EXPECT_NEAR(model_spec.sum(), 1000.0, 1000.0 * 1e-4);
}

TEST_F(GaussianModelTest, ElementModelPeaksAtTheLineEnergy)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    Spectra<double> model_spec = _model.model_spectrum_element(&_params, _fe.get(), ev, nullptr);

    Eigen::Index idx = 0;
    model_spec.maxCoeff(&idx);
    EXPECT_NEAR(ev[idx], 6.4, kEnergySlope);
}

TEST_F(GaussianModelTest, ElementModelIsZeroWhenAmplitudeParameterIsMissing)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    ASSERT_FALSE(_params.contains("Fe"));

    Spectra<double> model_spec = _model.model_spectrum_element(&_params, _fe.get(), ev, nullptr);

    ASSERT_EQ(model_spec.size(), (Eigen::Index)kNumChannels);
    EXPECT_DOUBLE_EQ(model_spec.sum(), 0.0);
}

TEST_F(GaussianModelTest, ElementModelIsZeroAboveTheAbsorptionEdge)
{
    // A line whose binding energy exceeds the incident energy cannot be excited.
    auto heavy = make_single_line_element<double>("Zz", 90, 6.4);
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params.add_parameter(Fit_Param<double>("Zz", 3.0));
    _params[STR_COHERENT_SCT_ENERGY].value = 0.5;  // below the 1.0 keV binding E

    Spectra<double> model_spec = _model.model_spectrum_element(&_params, heavy.get(), ev, nullptr);

    EXPECT_DOUBLE_EQ(model_spec.sum(), 0.0);
}

TEST_F(GaussianModelTest, ElementModelFillsTheKAlphaLabel)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    std::unordered_map<std::string, ArrayTr<double>> labeled;
    labeled[STR_K_A_LINES] = ArrayTr<double>::Zero(kNumChannels);
    labeled[STR_PILEUP_LINES] = ArrayTr<double>::Zero(kNumChannels);

    Spectra<double> model_spec = _model.model_spectrum_element(&_params, _fe.get(), ev, &labeled);

    EXPECT_NEAR(labeled[STR_K_A_LINES].sum(), model_spec.sum(), 1e-9);
    EXPECT_DOUBLE_EQ(labeled[STR_PILEUP_LINES].sum(), 0.0);
}

TEST_F(GaussianModelTest, ElementModelReturnsNanOnOverflowingPrefactor)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    // 10^1e6 overflows to inf, which the model reports as an all NaN spectrum.
    _params.add_parameter(Fit_Param<double>("Fe", 1.0e6));

    testing::internal::CaptureStdout();
    Spectra<double> model_spec = _model.model_spectrum_element(&_params, _fe.get(), ev, nullptr);
    testing::internal::GetCapturedStdout();

    ASSERT_EQ(model_spec.size(), (Eigen::Index)kNumChannels);
    for (Eigen::Index i = 0; i < model_spec.size(); ++i)
    {
        EXPECT_TRUE(std::isnan(model_spec[i])) << "at " << i;
    }
}

TEST_F(GaussianModelTest, ElementModelAddsTailWhenTailFractionIsOn)
{
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    const double plain = _model.model_spectrum_element(&_params, _fe.get(), ev, nullptr).sum();

    _params[STR_F_TAIL_OFFSET].value = 0.1;
    Spectra<double> tailed = _model.model_spectrum_element(&_params, _fe.get(), ev, nullptr);

    EXPECT_NEAR(plain, 1000.0, 1.0);
    // The tail is normalised into faktor, so the result stays the same order of
    // magnitude but the distribution changes: total counts must stay positive
    // and finite, and the spectrum must differ from the pure Gaussian.
    EXPECT_GT(tailed.sum(), 0.0);
    EXPECT_TRUE(std::isfinite(tailed.sum()));
    EXPECT_NE(tailed.sum(), plain);
}

// ============================================================
// model_spectrum() / model_spectrum_mp()
// ============================================================

TEST_F(GaussianModelTest, ModelSpectrumSumsElementsAndScatter)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    elements["Ca"] = _ca;

    _params.add_parameter(Fit_Param<double>("Fe", 3.0));   // 1000 counts
    _params.add_parameter(Fit_Param<double>("Ca", 2.0));   //  100 counts
    _params[STR_COHERENT_SCT_AMPLITUDE].value = 1.0;       //   10 counts
    _params[STR_COMPTON_AMPLITUDE].value = 1.0;            //   10 counts

    Spectra<double> spec = _model.model_spectrum(&_params, &elements, nullptr, full_range());

    ASSERT_EQ(spec.size(), (Eigen::Index)kNumChannels);
    EXPECT_NEAR(spec.sum(), 1120.0, 1120.0 * 1e-3);
    for (Eigen::Index i = 0; i < spec.size(); ++i)
    {
        EXPECT_TRUE(std::isfinite(spec[i])) << "at " << i;
    }
}

TEST_F(GaussianModelTest, ModelSpectrumSkipsScatterAmplitudeEntriesInTheDict)
{
    // Entries keyed by the scatter amplitudes are handled by elastic_peak /
    // compton_peak, not by the element loop, so adding them must not double count.
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;

    Fit_Element_Map_Dict<double> with_scatter;
    with_scatter["Fe"] = _fe;
    with_scatter[STR_COHERENT_SCT_AMPLITUDE] = _ca;
    with_scatter[STR_COMPTON_AMPLITUDE] = _ca;

    _params.add_parameter(Fit_Param<double>("Fe", 3.0));
    _params.add_parameter(Fit_Param<double>("Ca", 3.0));

    const double a = _model.model_spectrum(&_params, &elements, nullptr, full_range()).sum();
    const double b = _model.model_spectrum(&_params, &with_scatter, nullptr, full_range()).sum();

    EXPECT_NEAR(a, b, 1e-6);
}

TEST_F(GaussianModelTest, ModelSpectrumPopulatesEveryLabel)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));
    _params[STR_COHERENT_SCT_AMPLITUDE].value = 1.0;
    _params[STR_COMPTON_AMPLITUDE].value = 1.0;

    std::unordered_map<std::string, ArrayTr<double>> labeled;
    Spectra<double> spec = _model.model_spectrum(&_params, &elements, &labeled, full_range());

    const std::vector<std::string> expected = { STR_K_A_LINES, STR_K_B_LINES, STR_L_LINES,
                                                STR_M_LINES, STR_STEP_LINES, STR_TAIL_LINES,
                                                STR_ELASTIC_LINES, STR_COMPTON_LINES,
                                                STR_PILEUP_LINES, STR_ESCAPE_LINES };
    for (const auto& label : expected)
    {
        ASSERT_TRUE(labeled.contains(label)) << "missing label " << label;
        EXPECT_EQ(labeled[label].size(), (Eigen::Index)kNumChannels);
    }

    EXPECT_NEAR(labeled[STR_K_A_LINES].sum(), 1000.0, 1.0);
    EXPECT_NEAR(labeled[STR_ELASTIC_LINES].sum(), 10.0, 0.1);
    EXPECT_NEAR(labeled[STR_COMPTON_LINES].sum(), 10.0, 0.1);
    EXPECT_DOUBLE_EQ(labeled[STR_L_LINES].sum(), 0.0);
    EXPECT_DOUBLE_EQ(labeled[STR_PILEUP_LINES].sum(), 0.0);
    EXPECT_NEAR(spec.sum(), 1020.0, 1.0);
}

TEST_F(GaussianModelTest, LabeledComponentsSumToTheAggregate)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    elements["Ca"] = _ca;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));
    _params.add_parameter(Fit_Param<double>("Ca", 2.5));
    _params[STR_COHERENT_SCT_AMPLITUDE].value = 1.5;
    _params[STR_COMPTON_AMPLITUDE].value = 1.5;

    std::unordered_map<std::string, ArrayTr<double>> labeled;
    Spectra<double> spec = _model.model_spectrum(&_params, &elements, &labeled, full_range());

    ArrayTr<double> recombined = ArrayTr<double>::Zero(kNumChannels);
    for (const auto& itr : labeled)
    {
        recombined += itr.second;
    }

    for (Eigen::Index i = 0; i < spec.size(); ++i)
    {
        EXPECT_NEAR(recombined[i], spec[i], 1e-9) << "at " << i;
    }
}

TEST_F(GaussianModelTest, LabeledCallMatchesUnlabeledCall)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    std::unordered_map<std::string, ArrayTr<double>> labeled;
    Spectra<double> with_labels = _model.model_spectrum(&_params, &elements, &labeled, full_range());
    Spectra<double> without_labels = _model.model_spectrum(&_params, &elements, nullptr, full_range());

    for (Eigen::Index i = 0; i < with_labels.size(); ++i)
    {
        EXPECT_NEAR(with_labels[i], without_labels[i], 1e-10) << "at " << i;
    }
}

TEST_F(GaussianModelTest, ModelSpectrumAddsEscapeWhenEnabled)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    const double without = _model.model_spectrum(&_params, &elements, nullptr, full_range()).sum();

    _params[STR_SI_ESCAPE].value = 0.05;
    const double with = _model.model_spectrum(&_params, &elements, nullptr, full_range()).sum();

    EXPECT_GT(with, without);
}

TEST_F(GaussianModelTest, ModelSpectrumMpMatchesSingleThreaded)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    elements["Ca"] = _ca;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));
    _params.add_parameter(Fit_Param<double>("Ca", 2.0));

    Spectra<double> single = _model.model_spectrum(&_params, &elements, nullptr, full_range());
    Spectra<double> multi = _model.model_spectrum_mp(&_params, &elements, full_range());

    ASSERT_EQ(single.size(), multi.size());
    for (Eigen::Index i = 0; i < single.size(); ++i)
    {
        EXPECT_NEAR(single[i], multi[i], 1e-9) << "at " << i;
    }
}

TEST_F(GaussianModelTest, ModelSpectrumIsDeterministic)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    Spectra<double> a = _model.model_spectrum(&_params, &elements, nullptr, full_range());
    Spectra<double> b = _model.model_spectrum(&_params, &elements, nullptr, full_range());

    for (Eigen::Index i = 0; i < a.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(a[i], b[i]) << "at " << i;
    }
}

TEST_F(GaussianModelTest, ModelSpectrumHonoursASubRange)
{
    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    Range sub(100, 399);
    Spectra<double> spec = _model.model_spectrum(&_params, &elements, nullptr, sub);

    EXPECT_EQ(spec.size(), (Eigen::Index)sub.count());
    // 6.4 keV sits inside channels 100..399, so nearly all the counts survive.
    EXPECT_NEAR(spec.sum(), 1000.0, 20.0);
}

TEST_F(GaussianModelTest, ModelSpectrumWithNoElementsIsJustScatter)
{
    Fit_Element_Map_Dict<double> empty;
    _params[STR_COHERENT_SCT_AMPLITUDE].value = 1.0;
    _params[STR_COMPTON_AMPLITUDE].value = 1.0;

    Spectra<double> spec = _model.model_spectrum(&_params, &empty, nullptr, full_range());

    ASSERT_EQ(spec.size(), (Eigen::Index)kNumChannels);
    EXPECT_NEAR(spec.sum(), 20.0, 0.2);
}

// ============================================================
// Base_Model interface
// ============================================================

TEST_F(GaussianModelTest, DispatchThroughBaseModelReference)
{
    Base_Model<double>& base = _model;

    Fit_Element_Map_Dict<double> elements;
    elements["Fe"] = _fe;
    _params.add_parameter(Fit_Param<double>("Fe", 3.0));

    Spectra<double> via_base = base.model_spectrum(&_params, &elements, nullptr, full_range());
    Spectra<double> via_derived = _model.model_spectrum(&_params, &elements, nullptr, full_range());

    ASSERT_EQ(via_base.size(), via_derived.size());
    for (Eigen::Index i = 0; i < via_base.size(); ++i)
    {
        EXPECT_DOUBLE_EQ(via_base[i], via_derived[i]) << "at " << i;
    }

    EXPECT_EQ(base.fit_parameters().size(), _model.fit_parameters().size());
}

TEST_F(GaussianModelTest, BaseModelExposesPeakHelpers)
{
    const Base_Model<double>& base = _model;
    const ArrayTr<double> ev = generate_energy_array(full_range(), &_params);

    ArrayTr<double> elastic = base.elastic_peak(&_params, ev, kEnergySlope);
    ArrayTr<double> compton = base.compton_peak(&_params, ev, kEnergySlope);
    ArrayTr<double> escape = base.escape_peak(elastic, ev, 0.01, 0.0);

    EXPECT_EQ(elastic.size(), (Eigen::Index)kNumChannels);
    EXPECT_EQ(compton.size(), (Eigen::Index)kNumChannels);
    EXPECT_EQ(escape.size(), (Eigen::Index)kNumChannels);
    EXPECT_GT(elastic.sum(), 0.0);
    EXPECT_GT(compton.sum(), 0.0);
}

TEST(GaussianModelBase, DeletingThroughBasePointerIsSafe)
{
    Base_Model<double>* model = new Gaussian_Model<double>();
    EXPECT_GT(model->fit_parameters().size(), (size_t)0);
    EXPECT_NO_THROW(delete model);
}

// ============================================================
// float instantiation
// ============================================================

TEST(GaussianModelFloat, ModelsASingleLineElement)
{
    Gaussian_Model<float> model;
    Fit_Parameters<float> fp = clean_params(model);
    fp.add_parameter(Fit_Param<float>("Fe", 3.0f));

    auto fe = make_single_line_element<float>("Fe", 26, 6.4f);

    Fit_Element_Map_Dict<float> elements;
    elements["Fe"] = fe;

    Spectra<float> spec = model.model_spectrum(&fp, &elements, nullptr, full_range());

    ASSERT_EQ(spec.size(), (Eigen::Index)kNumChannels);
    EXPECT_NEAR(spec.sum(), 1000.0f + 2.0f, 2.0f);
}
