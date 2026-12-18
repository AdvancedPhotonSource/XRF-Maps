// Unit tests for quantification::models::Quantification_Model
// (src/quantification/models/quantification_model.h / .cpp)
//
// Covers:
//   - transmission()  : exp(-4*pi*t*beta/lambda), including the degenerate inputs
//   - absorption()    : 1 - exp(-4*pi*t*shell_factor*beta/lambda), default shell_factor
//   - model_calibrationcurve(map, p)    : returns the per element calibration value
//   - model_calibrationcurve(vector*, p): writes calib_curve_val in place
//   - init_element_quant() for K / L / M shells, the unsupported-shell throw, an
//     unknown Z, the "incident energy below the absorption edge" branch, and the
//     detector-chip / airpath branches.
//
// Everything is driven off hand-computed values. The Henke tables are NOT loaded;
// instead a two point energy grid and a flat f2 are installed on the element table
// singleton in the fixture so calc_beta() has an exactly predictable answer, and the
// fixture puts the singleton back the way it found it.
//
// Build:
//   cmake -DBUILD_TESTS=ON .. && cmake --build . --target test_quantification_model
//   ./bin/test_quantification_model

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

#include "core/defines.h"
#include "data_struct/element_info.h"
#include "data_struct/element_quant.h"
#include "quantification/models/quantification_model.h"

using namespace data_struct;
using namespace quantification::models;

namespace
{

// Z used for the element-quant tests. 26 == Fe in the default element table.
constexpr int kTestZ = 26;

// Energy grid installed on the singleton. Any energy strictly between the two
// points interpolates, and because both f2 samples are 1.0 the log-log
// interpolation collapses to exactly 1.0 whatever the fraction is.
constexpr float kLowEnergy  = 1000.0f;
constexpr float kHighEnergy = 100000.0f;
constexpr double kFlatF2    = 1.0;

/// beta as Element_Info::calc_beta() computes it, for a flat f2 table.
double expected_beta(double density, double energy, int z, double f2)
{
    const double atwt = Element_Weight<double>.at(z);
    const double molecules_per_cc = density * AVOGADRO / atwt;
    const double wavelength_angstroms = HC_ANGSTROMS / energy;
    const double constant = RE * (1.0e-16 * wavelength_angstroms * wavelength_angstroms)
                            * molecules_per_cc / (2.0 * M_PI);
    return constant * f2;
}

double expected_transmission(double thickness, double beta, double llambda)
{
    return std::abs(std::exp(-4.0 * M_PI * thickness * beta / llambda));
}

double expected_absorption(double thickness, double beta, double llambda, double shell_factor)
{
    return 1.0 - std::abs(std::exp(-4.0 * M_PI * thickness * shell_factor * beta / llambda));
}

} // namespace

// ============================================================
// transmission() / absorption() -- pure maths, no global state
// ============================================================

TEST(QuantModelTransmission, ZeroThicknessIsFullyTransmitting)
{
    Quantification_Model<double> qm;
    EXPECT_DOUBLE_EQ(qm.transmission(0.0, 1.0e-6, 0.12), 1.0);
}

TEST(QuantModelTransmission, ZeroBetaIsFullyTransmitting)
{
    Quantification_Model<double> qm;
    EXPECT_DOUBLE_EQ(qm.transmission(1234.0, 0.0, 0.12), 1.0);
}

TEST(QuantModelTransmission, MatchesClosedForm)
{
    Quantification_Model<double> qm;
    const double t = 24000.0;    // Be window in nm
    const double beta = 3.5e-7;
    const double lam = 1239.852 / 6400.0;
    EXPECT_NEAR(qm.transmission(t, beta, lam), expected_transmission(t, beta, lam), 1e-15);
}

TEST(QuantModelTransmission, MonotonicallyDecreasesWithThickness)
{
    Quantification_Model<double> qm;
    const double beta = 1.0e-6;
    const double lam = 0.2;
    const double a = qm.transmission(10.0, beta, lam);
    const double b = qm.transmission(100.0, beta, lam);
    const double c = qm.transmission(1000.0, beta, lam);
    EXPECT_GT(a, b);
    EXPECT_GT(b, c);
    EXPECT_GT(c, 0.0);
    EXPECT_LT(a, 1.0);
}

TEST(QuantModelTransmission, NegativeThicknessGrowsPastOne)
{
    // std::abs() cannot fold a growing exponential back under 1; document it.
    Quantification_Model<double> qm;
    EXPECT_GT(qm.transmission(-1000.0, 1.0e-5, 0.12), 1.0);
}

TEST(QuantModelTransmission, ZeroWavelengthSaturatesToZero)
{
    Quantification_Model<double> qm;
    // -4*pi*t*beta/0 == -inf, exp(-inf) == 0
    EXPECT_DOUBLE_EQ(qm.transmission(100.0, 1.0e-6, 0.0), 0.0);
}

TEST(QuantModelTransmission, FloatSpecialisationAgreesWithDouble)
{
    Quantification_Model<float> qmf;
    Quantification_Model<double> qmd;
    const double t = 350.0, beta = 2.5e-6, lam = 0.19;
    EXPECT_NEAR((double)qmf.transmission((float)t, (float)beta, (float)lam),
                qmd.transmission(t, beta, lam), 1e-6);
}

TEST(QuantModelAbsorption, DefaultShellFactorIsOne)
{
    Quantification_Model<double> qm;
    const double t = 100.0, beta = 7.0e-8, lam = 0.1227;
    EXPECT_DOUBLE_EQ(qm.absorption(t, beta, lam), qm.absorption(t, beta, lam, 1.0));
}

TEST(QuantModelAbsorption, ZeroShellFactorAbsorbsNothing)
{
    Quantification_Model<double> qm;
    EXPECT_DOUBLE_EQ(qm.absorption(100.0, 7.0e-8, 0.1227, 0.0), 0.0);
}

TEST(QuantModelAbsorption, ZeroBetaAbsorbsNothing)
{
    Quantification_Model<double> qm;
    EXPECT_DOUBLE_EQ(qm.absorption(100.0, 0.0, 0.1227, 0.5), 0.0);
}

TEST(QuantModelAbsorption, MatchesClosedForm)
{
    Quantification_Model<double> qm;
    const double t = 100.0, beta = 7.287e-8, lam = 0.1227576, sf = 0.5;
    EXPECT_NEAR(qm.absorption(t, beta, lam, sf), expected_absorption(t, beta, lam, sf), 1e-15);
}

TEST(QuantModelAbsorption, IsOneMinusTransmissionOfTheSameArgument)
{
    Quantification_Model<double> qm;
    const double t = 500.0, beta = 1.0e-6, lam = 0.3, sf = 1.0;
    EXPECT_NEAR(qm.absorption(t, beta, lam, sf), 1.0 - qm.transmission(t, beta, lam), 1e-15);
}

TEST(QuantModelAbsorption, SaturatesTowardsOneForThickSamples)
{
    Quantification_Model<double> qm;
    const double a = qm.absorption(1.0e9, 1.0e-4, 0.12, 1.0);
    EXPECT_NEAR(a, 1.0, 1e-12);
    EXPECT_LE(a, 1.0);
}

// ============================================================
// model_calibrationcurve() -- map overload
// ============================================================

namespace
{
Element_Quant<double> make_quant(const std::string& name,
                                 double absorption,
                                 double t_be,
                                 double t_ge,
                                 double yield,
                                 double t_si_det,
                                 double t_air)
{
    Element_Quant<double> q;
    q.name = name;
    q.absorption = absorption;
    q.transmission_Be = t_be;
    q.transmission_Ge = t_ge;
    q.yield = yield;
    q.transmission_through_Si_detector = t_si_det;
    q.transmission_through_air = t_air;
    return q;
}
} // namespace

TEST(QuantModelCalibCurveMap, EmptyInputGivesEmptyOutput)
{
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    auto out = qm.model_calibrationcurve(in, 5.0);
    EXPECT_TRUE(out.empty());
}

TEST(QuantModelCalibCurveMap, HandComputedProduct)
{
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    // p * abs * tBe * tGe * yield * (1 - tSiDet) * tAir
    // 2 * 0.5 * 0.8 * 0.9 * 0.25 * (1 - 0.1) * 0.95
    in["Fe"] = make_quant("Fe", 0.5, 0.8, 0.9, 0.25, 0.1, 0.95);
    auto out = qm.model_calibrationcurve(in, 2.0);

    ASSERT_EQ(out.size(), 1u);
    ASSERT_TRUE(out.contains("Fe"));
    const double expected = 2.0 * 0.5 * 0.8 * 0.9 * 0.25 * (1.0 - 0.1) * 0.95;
    EXPECT_DOUBLE_EQ(out.at("Fe"), expected);
}

TEST(QuantModelCalibCurveMap, KeysArePreservedForEveryEntry)
{
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    in["Fe"] = make_quant("Fe", 0.5, 1.0, 1.0, 1.0, 0.0, 1.0);
    in["Cu"] = make_quant("Cu", 0.25, 1.0, 1.0, 1.0, 0.0, 1.0);
    in["Zn_L"] = make_quant("Zn", 0.125, 1.0, 1.0, 1.0, 0.0, 1.0);

    auto out = qm.model_calibrationcurve(in, 4.0);
    ASSERT_EQ(out.size(), 3u);
    EXPECT_DOUBLE_EQ(out.at("Fe"), 2.0);
    EXPECT_DOUBLE_EQ(out.at("Cu"), 1.0);
    EXPECT_DOUBLE_EQ(out.at("Zn_L"), 0.5);
}

TEST(QuantModelCalibCurveMap, ZeroQuantifierGivesZero)
{
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    in["Fe"] = make_quant("Fe", 0.5, 0.8, 0.9, 0.25, 0.1, 0.95);
    auto out = qm.model_calibrationcurve(in, 0.0);
    EXPECT_DOUBLE_EQ(out.at("Fe"), 0.0);
}

TEST(QuantModelCalibCurveMap, NegativeQuantifierFlipsSign)
{
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    in["Fe"] = make_quant("Fe", 0.5, 1.0, 1.0, 1.0, 0.0, 1.0);
    auto out = qm.model_calibrationcurve(in, -3.0);
    EXPECT_DOUBLE_EQ(out.at("Fe"), -1.5);
}

TEST(QuantModelCalibCurveMap, FullyAbsorbingDetectorChipGivesZero)
{
    // (1 - transmission_through_Si_detector) is the factor, so a transmission of 1
    // means the detector sees nothing.
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    in["Fe"] = make_quant("Fe", 0.5, 0.8, 0.9, 0.25, 1.0, 0.95);
    auto out = qm.model_calibrationcurve(in, 7.0);
    EXPECT_DOUBLE_EQ(out.at("Fe"), 0.0);
}

TEST(QuantModelCalibCurveMap, DefaultConstructedQuantGivesZero)
{
    // A default Element_Quant is all zeros, so (1 - 0) == 1 but every other factor is 0.
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    in["Fe"] = Element_Quant<double>(26);
    auto out = qm.model_calibrationcurve(in, 1.0);
    EXPECT_DOUBLE_EQ(out.at("Fe"), 0.0);
}

TEST(QuantModelCalibCurveMap, NonFiniteIsClampedTo90PercentOfMax)
{
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    in["nan"]  = make_quant("nan", std::numeric_limits<double>::quiet_NaN(), 1, 1, 1, 0, 1);
    in["inf"]  = make_quant("inf", std::numeric_limits<double>::infinity(), 1, 1, 1, 0, 1);
    in["good"] = make_quant("good", 0.5, 1, 1, 1, 0, 1);

    auto out = qm.model_calibrationcurve(in, 1.0);
    const double clamped = std::numeric_limits<double>::max() * .9;
    EXPECT_DOUBLE_EQ(out.at("nan"), clamped);
    EXPECT_DOUBLE_EQ(out.at("inf"), clamped);
    EXPECT_DOUBLE_EQ(out.at("good"), 0.5);
}

TEST(QuantModelCalibCurveMap, InputIsTakenByValueSoCallerIsUntouched)
{
    Quantification_Model<double> qm;
    std::unordered_map<std::string, Element_Quant<double>> in;
    in["Fe"] = make_quant("Fe", 0.5, 1.0, 1.0, 1.0, 0.0, 1.0);
    qm.model_calibrationcurve(in, 9.0);
    EXPECT_DOUBLE_EQ(in.at("Fe").calib_curve_val, 0.0);
    EXPECT_DOUBLE_EQ(in.at("Fe").absorption, 0.5);
}

TEST(QuantModelCalibCurveMap, FloatSpecialisation)
{
    Quantification_Model<float> qm;
    std::unordered_map<std::string, Element_Quant<float>> in;
    Element_Quant<float> q;
    q.name = "Fe";
    q.absorption = 0.5f;
    q.transmission_Be = 1.0f;
    q.transmission_Ge = 1.0f;
    q.yield = 1.0f;
    q.transmission_through_Si_detector = 0.0f;
    q.transmission_through_air = 1.0f;
    in["Fe"] = q;

    auto out = qm.model_calibrationcurve(in, 2.0f);
    EXPECT_FLOAT_EQ(out.at("Fe"), 1.0f);
}

// ============================================================
// model_calibrationcurve() -- vector overload (in place)
// ============================================================

TEST(QuantModelCalibCurveVec, EmptyVectorIsANoOp)
{
    Quantification_Model<double> qm;
    std::vector<Element_Quant<double>> v;
    EXPECT_NO_THROW(qm.model_calibrationcurve(&v, 3.0));
    EXPECT_TRUE(v.empty());
}

TEST(QuantModelCalibCurveVec, WritesCalibCurveValInPlace)
{
    Quantification_Model<double> qm;
    std::vector<Element_Quant<double>> v;
    v.push_back(make_quant("Fe", 0.5, 0.8, 0.9, 0.25, 0.1, 0.95));
    v.push_back(make_quant("Cu", 0.25, 1.0, 1.0, 1.0, 0.0, 1.0));

    qm.model_calibrationcurve(&v, 2.0);

    EXPECT_DOUBLE_EQ(v[0].calib_curve_val, 2.0 * 0.5 * 0.8 * 0.9 * 0.25 * 0.9 * 0.95);
    EXPECT_DOUBLE_EQ(v[1].calib_curve_val, 0.5);
    // nothing else is disturbed
    EXPECT_DOUBLE_EQ(v[0].absorption, 0.5);
    EXPECT_EQ(v[1].name, "Cu");
}

TEST(QuantModelCalibCurveVec, MatchesMapOverloadForTheSameInput)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q = make_quant("Fe", 0.31, 0.77, 0.88, 0.42, 0.17, 0.93);

    std::vector<Element_Quant<double>> v{q};
    std::unordered_map<std::string, Element_Quant<double>> m;
    m["Fe"] = q;

    qm.model_calibrationcurve(&v, 6.25);
    auto out = qm.model_calibrationcurve(m, 6.25);

    EXPECT_DOUBLE_EQ(v[0].calib_curve_val, out.at("Fe"));
}

TEST(QuantModelCalibCurveVec, NonFiniteIsClampedTo90PercentOfMax)
{
    Quantification_Model<double> qm;
    std::vector<Element_Quant<double>> v;
    v.push_back(make_quant("bad", 1.0, 1.0, 1.0,
                           std::numeric_limits<double>::infinity(), 0.0, 1.0));
    qm.model_calibrationcurve(&v, 1.0);
    EXPECT_DOUBLE_EQ(v[0].calib_curve_val, std::numeric_limits<double>::max() * .9);
}

TEST(QuantModelCalibCurveVec, RerunOverwritesRatherThanAccumulates)
{
    Quantification_Model<double> qm;
    std::vector<Element_Quant<double>> v;
    v.push_back(make_quant("Fe", 0.5, 1.0, 1.0, 1.0, 0.0, 1.0));

    qm.model_calibrationcurve(&v, 2.0);
    EXPECT_DOUBLE_EQ(v[0].calib_curve_val, 1.0);
    qm.model_calibrationcurve(&v, 4.0);
    EXPECT_DOUBLE_EQ(v[0].calib_curve_val, 2.0);
}

// ============================================================
// init_element_quant()
// ============================================================

/// Installs a deterministic two point Henke grid and a complete set of x-ray
/// properties on one element of the Element_Info_Map singleton, then puts the
/// singleton back as it was. Everything the quantification model reads for that
/// element then has a closed form.
class QuantModelElementTest : public ::testing::Test
{
protected:
    static constexpr double kDensity = 1.0;        // => thickness == 100 nm
    static constexpr double kIncidentEnergy = 10.0;  // keV
    static constexpr double kKa1 = 6.4;            // keV => ev == 6400
    static constexpr double kLa1 = 0.705;
    static constexpr double kMa1 = 0.1;

    void SetUp() override
    {
        _map = Element_Info_Map<double>::inst();
        ASSERT_NE(_map, nullptr);

        _saved_energies = _map->_energies;
        _map->_energies.clear();
        _map->_energies.push_back(kLowEnergy);
        _map->_energies.push_back(kHighEnergy);

        _element = _map->get_element(kTestZ);
        ASSERT_NE(_element, nullptr);

        _saved_density = _element->density;
        _saved_f2 = _element->f2_atomic_scattering_imaginary;
        _saved_xrf = _element->xrf;
        _saved_abs_yield = _element->xrf_abs_yield;
        _saved_yieldD = _element->yieldD;
        _saved_bindingE = _element->bindingE;
        _saved_jump = _element->jump;

        _element->density = (double)kDensity;
        _element->f2_atomic_scattering_imaginary.assign(2, (float)kFlatF2);
        _element->f1_atomic_scattering_real.assign(2, 1.0f);

        _element->xrf["ka1"] = kKa1;
        _element->xrf["la1"] = kLa1;
        _element->xrf["ma1"] = kMa1;
        _element->yieldD["k"] = 0.35;
        _element->xrf_abs_yield["la1"] = 0.21;
        _element->xrf_abs_yield["ma1"] = 0.07;
        _element->bindingE["K"] = 7.0;
        _element->bindingE["L1"] = 0.85;
        _element->bindingE["L2"] = 0.72;
        _element->bindingE["L3"] = 0.70;
        _element->jump["K"] = 2.0;
        _element->jump["L1"] = 1.2;
        _element->jump["L2"] = 1.4;
        _element->jump["L3"] = 3.0;
        _element->jump["M1"] = 1.1;
        _element->jump["M2"] = 1.2;
        _element->jump["M3"] = 1.3;
        _element->jump["M4"] = 1.4;
        _element->jump["M5"] = 5.0;
    }

    void TearDown() override
    {
        if (_element != nullptr)
        {
            _element->xrf = _saved_xrf;
            _element->xrf_abs_yield = _saved_abs_yield;
            _element->yieldD = _saved_yieldD;
            _element->bindingE = _saved_bindingE;
            _element->jump = _saved_jump;
            _element->density = _saved_density;
            _element->f2_atomic_scattering_imaginary = _saved_f2;
            _element->f1_atomic_scattering_real.clear();
        }
        if (_map != nullptr)
        {
            _map->_energies = _saved_energies;
        }
    }

    /// thickness used by init_element_quant for a 1 ug/cm2 standard
    double thickness() const { return 1.0 / (kDensity * 10.0) * 1000.0; }

    /// beta of the test element just above the incident energy
    double sample_beta() const
    {
        return expected_beta(kDensity, (kIncidentEnergy + 0.1) * 1000.0, kTestZ, kFlatF2);
    }

    double sample_lambda() const { return 1239.852 / ((kIncidentEnergy + 0.1) * 1000.0); }

    Element_Info_Map<double>* _map = nullptr;
    Element_Info<double>* _element = nullptr;
    std::vector<float> _saved_energies;
    std::vector<float> _saved_f2;
    std::unordered_map<std::string, double> _saved_xrf;
    std::unordered_map<std::string, double> _saved_abs_yield;
    std::unordered_map<std::string, double> _saved_yieldD;
    std::unordered_map<std::string, double> _saved_bindingE;
    std::unordered_map<std::string, double> _saved_jump;
    double _saved_density = 1.0;
};

TEST_F(QuantModelElementTest, KShellSetsNameZAndYield)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;

    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);

    EXPECT_EQ(q.Z, kTestZ);
    EXPECT_EQ(q.name, _element->name);
    EXPECT_DOUBLE_EQ(q.yield, 0.35);
}

TEST_F(QuantModelElementTest, KShellAbsorptionMatchesHandComputedValue)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;

    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);

    // incident 10 keV > bindingE K 7 keV, so jump_factor = 2 and, with no total
    // jump factor on the K shell, shell_factor = (2 - 1) / 2 = 0.5
    const double shell_factor = 0.5;
    const double expected = expected_absorption(thickness(), sample_beta(),
                                                sample_lambda(), shell_factor);
    EXPECT_NEAR(q.absorption, expected, 1e-15);
    EXPECT_GT(q.absorption, 0.0);
    EXPECT_LT(q.absorption, 1.0);
}

TEST_F(QuantModelElementTest, KShellBelowAbsorptionEdgeGivesZeroAbsorption)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;

    // 5 keV is under bindingE K == 7 keV, so jump_factor stays 0 and so does
    // shell_factor, which makes the absorption exactly 0.
    qm.init_element_quant(q, 5.0, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);
    EXPECT_DOUBLE_EQ(q.absorption, 0.0);
    EXPECT_DOUBLE_EQ(q.yield, 0.35);
}

TEST_F(QuantModelElementTest, LShellUsesLa1YieldAndCombinedJumpFactors)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;

    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::L_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);

    EXPECT_DOUBLE_EQ(q.yield, 0.21);
    // jump L3 == 3, total == jump L2 * jump L1 == 1.4 * 1.2 == 1.68
    const double shell_factor = (3.0 - 1.0) / 3.0 / (1.4 * 1.2);
    EXPECT_NEAR(q.absorption,
                expected_absorption(thickness(), sample_beta(), sample_lambda(), shell_factor),
                1e-15);
}

TEST_F(QuantModelElementTest, MShellUsesMa1YieldAndProductOfM1toM4)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;

    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::M_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);

    EXPECT_DOUBLE_EQ(q.yield, 0.07);
    const double total = 1.1 * 1.2 * 1.3 * 1.4;
    const double shell_factor = (5.0 - 1.0) / 5.0 / total;
    EXPECT_NEAR(q.absorption,
                expected_absorption(thickness(), sample_beta(), sample_lambda(), shell_factor),
                1e-15);
}

TEST_F(QuantModelElementTest, UnsupportedShellThrows)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;
    EXPECT_THROW(qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::N_SHELL,
                                       0.0, 0.0, 0.0, 0.0, kTestZ),
                 const char*);
}

TEST_F(QuantModelElementTest, UnknownZLeavesTheQuantUntouched)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q(7);
    q.name = "untouched";
    q.yield = 1.25;

    // The default element table stops below 1000, so get_element() returns null and
    // init_element_quant() bails out before writing anything.
    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, 1000);

    EXPECT_EQ(q.Z, 7);
    EXPECT_EQ(q.name, "untouched");
    EXPECT_DOUBLE_EQ(q.yield, 1.25);
    EXPECT_DOUBLE_EQ(q.absorption, 0.0);
}

TEST_F(QuantModelElementTest, BeAndGeTransmissionAreOneWhenTheirTablesAreEmpty)
{
    // Be and Ge carry no f2 samples here, so their beta is 0 and any thickness
    // transmits fully. This pins the "reference data not loaded" behaviour.
    Quantification_Model<double> qm;
    Element_Quant<double> q;

    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 24000.0, 500.0, kTestZ);

    EXPECT_DOUBLE_EQ(q.transmission_Be, 1.0);
    EXPECT_DOUBLE_EQ(q.transmission_Ge, 1.0);
}

TEST_F(QuantModelElementTest, NullDetectorElementGivesZeroChipTransmission)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;
    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 350000.0, 0.0, 0.0, kTestZ);
    EXPECT_DOUBLE_EQ(q.transmission_through_Si_detector, 0.0);
}

TEST_F(QuantModelElementTest, ZeroChipThicknessGivesZeroChipTransmission)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;
    Element_Info<double>* si = _map->get_element("Si");
    ASSERT_NE(si, nullptr);

    qm.init_element_quant(q, kIncidentEnergy, si, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);
    EXPECT_DOUBLE_EQ(q.transmission_through_Si_detector, 0.0);
}

TEST_F(QuantModelElementTest, SiDetectorWithThicknessUsesTheTransmissionBranch)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;
    Element_Info<double>* si = _map->get_element("Si");
    ASSERT_NE(si, nullptr);

    // Si is in Henke_Compound_Density_Map and the chip thickness is positive, so the
    // branch runs. Si has no f2 table loaded, hence beta 0 and transmission 1.
    qm.init_element_quant(q, kIncidentEnergy, si, Electron_Shell::K_SHELL,
                          0.0, 350000.0, 0.0, 0.0, kTestZ);
    EXPECT_DOUBLE_EQ(q.transmission_through_Si_detector, 1.0);
}

TEST_F(QuantModelElementTest, DetectorElementNotInHenkeMapFallsBackToZero)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;
    // Fe is a real element but is not one of the Henke compound densities, so the
    // detector chip branch is skipped.
    Element_Info<double>* fe = _map->get_element(kTestZ);
    ASSERT_NE(fe, nullptr);
    ASSERT_FALSE(Henke_Compound_Density_Map<double>.contains(fe->name));

    qm.init_element_quant(q, kIncidentEnergy, fe, Electron_Shell::K_SHELL,
                          0.0, 350000.0, 0.0, 0.0, kTestZ);
    EXPECT_DOUBLE_EQ(q.transmission_through_Si_detector, 0.0);
}

TEST_F(QuantModelElementTest, ZeroAirpathGivesFullAirTransmission)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;
    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);
    EXPECT_DOUBLE_EQ(q.transmission_through_air, 1.0);
}

TEST_F(QuantModelElementTest, PositiveAirpathStillProducesAFiniteTransmission)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;
    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          1.0e6, 0.0, 0.0, 0.0, kTestZ);
    EXPECT_TRUE(std::isfinite(q.transmission_through_air));
    EXPECT_GT(q.transmission_through_air, 0.0);
    EXPECT_LE(q.transmission_through_air, 1.0);
}

TEST_F(QuantModelElementTest, ReinitialisingOverwritesRatherThanAccumulates)
{
    Quantification_Model<double> qm;
    Element_Quant<double> q;

    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);
    const double first = q.absorption;
    qm.init_element_quant(q, kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);
    EXPECT_DOUBLE_EQ(q.absorption, first);
}

TEST_F(QuantModelElementTest, InitThenCalibrationCurveProducesAFiniteValue)
{
    // The two halves of the model used together, the way Detector drives them.
    Quantification_Model<double> qm;
    std::vector<Element_Quant<double>> v;
    v.push_back(Element_Quant<double>(kTestZ));

    qm.init_element_quant(v[0], kIncidentEnergy, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, kTestZ);
    qm.model_calibrationcurve(&v, 1.0e5);

    const double expected = 1.0e5 * v[0].absorption * v[0].transmission_Be
                            * v[0].transmission_Ge * v[0].yield
                            * (1.0 - v[0].transmission_through_Si_detector)
                            * v[0].transmission_through_air;
    EXPECT_TRUE(std::isfinite(v[0].calib_curve_val));
    EXPECT_DOUBLE_EQ(v[0].calib_curve_val, expected);
    EXPECT_GT(v[0].calib_curve_val, 0.0);
}

// ============================================================
// element info with no x-ray tables loaded
// ============================================================

TEST(QuantModelElementNoTables, DefaultElementGivesAnAllZeroQuantWithoutThrowing)
{
    // Element_Info seeds every x-ray key with zero, so init_element_quant() finds
    // what it reaches for even before the reference tables are read. The result is
    // a quant that contributes nothing rather than an exception.
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    Element_Info<double>* h = map->get_element(1);
    ASSERT_NE(h, nullptr);
    ASSERT_TRUE(h->xrf.contains("ka1"));
    ASSERT_DOUBLE_EQ(h->xrf.at("ka1"), 0.0);

    Quantification_Model<double> qm;
    Element_Quant<double> q;
    ASSERT_NO_THROW(qm.init_element_quant(q, 10.0, nullptr, Electron_Shell::K_SHELL,
                                          0.0, 0.0, 0.0, 0.0, 1));

    EXPECT_EQ(q.Z, 1);
    EXPECT_EQ(q.name, "H");
    EXPECT_DOUBLE_EQ(q.yield, 0.0);
    EXPECT_DOUBLE_EQ(q.absorption, 0.0);
    // ev is 0, so the Be / Ge transmission branch never runs and they stay at zero
    EXPECT_DOUBLE_EQ(q.transmission_Be, 0.0);
    EXPECT_DOUBLE_EQ(q.transmission_Ge, 0.0);
    EXPECT_DOUBLE_EQ(q.transmission_through_Si_detector, 0.0);
    EXPECT_DOUBLE_EQ(q.transmission_through_air, 1.0);
}

TEST(QuantModelElementNoTables, AnAllZeroQuantContributesNothingToTheCalibrationCurve)
{
    Quantification_Model<double> qm;
    std::vector<Element_Quant<double>> v;
    v.push_back(Element_Quant<double>(1));
    qm.init_element_quant(v[0], 10.0, nullptr, Electron_Shell::K_SHELL,
                          0.0, 0.0, 0.0, 0.0, 1);
    qm.model_calibrationcurve(&v, 1.0e5);
    EXPECT_DOUBLE_EQ(v[0].calib_curve_val, 0.0);
}
