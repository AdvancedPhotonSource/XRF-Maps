// Unit tests for data_struct::Fit_Element_Map<T>, data_struct::Element_Energy_Ratio<T>
// and the gen_element_map() helper in fit_element_map.h / fit_element_map.cpp
//
// Covers:
//   - Element_Energy_Ratio construction
//   - the Element_Param_Type <-> string <-> percent lookup tables
//   - Fit_Element_Map(name, Element_Info*)  : name parsing -> shell selection,
//     custom-multiplier vector sizing, symbol()/Z()/full_name()/has_element_info()
//   - Fit_Element_Map(name, center, width_multi) : the "no element info" flavour
//     used for Compton/elastic peaks, and the width formula
//   - set_custom_multiply_ratio / multiply_custom_multiply_ratio incl. out of range
//   - set_width_multi / width_multi
//   - init_energy_ratio_for_detector_element for K, L and M shells, with and
//     without the Ka/La lines disabled, plus the nullptr / unsupported-detector
//     and null-element-info error paths
//   - set_as_pileup and pileup energy ratio generation
//   - check_binding_energy for every shell and the pileup path
//   - generate_roi_centers_per_shell
//   - gen_element_map() including whitespace handling and unknown symbols
//
// The tests build their own Element_Info objects (with their own Henke energy grid)
// so nothing depends on reference/henke.xdr, reference/xrf_library.csv or on the
// Element_Info_Map singleton having been loaded.
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_fit_element_map
//   ./bin/test_fit_element_map

#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "data_struct/fit_element_map.h"
#include "data_struct/element_info.h"

using namespace data_struct;

namespace
{

/// Mirrors the width calculation inside Fit_Element_Map so the expectation and the
/// implementation stay in step if ENERGY_RES_* ever change.
template<typename T>
T expected_width(T center, T width_multi)
{
    T w = (T)(int)(std::sqrt(std::pow(ENERGY_RES_OFFSET, 2) +
                             std::pow((double)center * ENERGY_RES_SQRT, 2)));
    w /= (T)2000.0;
    w *= width_multi;
    return w;
}

} // anonymous namespace

// ============================================================
// Fixture: self contained element database
// ============================================================

template<typename T>
class ElementFixture
{
public:
    ElementFixture()
    {
        // A small monotonically increasing Henke-style energy grid in eV.
        energies = { 100.0f, 1000.0f, 5000.0f, 10000.0f, 20000.0f, 40000.0f };

        detector = make_element(14, "Si", (T)28.0855);
        fe = make_element(26, "Fe", (T)55.847);
        au = make_element(79, "Au", (T)196.9665);
        cu = make_element(29, "Cu", (T)63.546);

        // Fe K lines (keV)
        fe->xrf["ka1"] = (T)6.404;
        fe->xrf["ka2"] = (T)6.391;
        fe->xrf["kb1"] = (T)7.058;
        fe->xrf["kb2"] = (T)0.0;   // Fe has no Kb2 -> must be skipped
        fe->xrf_abs_yield["ka1"] = (T)0.2;
        fe->xrf_abs_yield["ka2"] = (T)0.1;
        fe->xrf_abs_yield["kb1"] = (T)0.03;
        fe->xrf_abs_yield["kb2"] = (T)0.0;
        fe->bindingE["K"] = (T)7.112;
        fe->bindingE["L1"] = (T)0.846;
        fe->bindingE["L2"] = (T)0.721;
        fe->bindingE["L3"] = (T)0.708;
        fe->bindingE["M1"] = (T)0.091;

        // Cu K lines
        cu->xrf["ka1"] = (T)8.046;
        cu->xrf["ka2"] = (T)8.027;
        cu->xrf["kb1"] = (T)8.904;
        cu->xrf["kb2"] = (T)0.0;
        cu->xrf_abs_yield["ka1"] = (T)0.4;
        cu->xrf_abs_yield["ka2"] = (T)0.2;
        cu->xrf_abs_yield["kb1"] = (T)0.06;
        cu->bindingE["K"] = (T)8.979;

        // Au L and M lines
        const char* l_keys[] = { "la1", "la2", "lb1", "lb2", "lb3", "lb4",
                                 "lg1", "lg2", "lg3", "lg4", "ll", "ln" };
        T l_energy = (T)9.713;
        for (const char* k : l_keys)
        {
            au->xrf[k] = l_energy;
            au->xrf_abs_yield[k] = (T)0.1;
            l_energy += (T)0.5;
        }
        au->xrf_abs_yield["la1"] = (T)0.5;

        au->xrf["ma1"] = (T)2.123;
        au->xrf["ma2"] = (T)2.118;
        au->xrf["mb"] = (T)2.205;
        au->xrf["mg"] = (T)2.410;
        au->xrf_abs_yield["ma1"] = (T)0.05;
        au->xrf_abs_yield["ma2"] = (T)0.025;
        au->xrf_abs_yield["mb"] = (T)0.0;   // exercises the zero-yield fallback
        au->xrf_abs_yield["mg"] = (T)0.0;   // exercises the zero-yield fallback

        au->bindingE["K"] = (T)80.725;
        au->bindingE["L1"] = (T)14.353;
        au->bindingE["L2"] = (T)13.734;
        au->bindingE["L3"] = (T)11.919;
        au->bindingE["M1"] = (T)3.425;
    }

    ~ElementFixture()
    {
        for (Element_Info<T>* e : owned)
        {
            delete e;
        }
    }

    Element_Info<T>* make_element(int z, const std::string& name, T mass)
    {
        Element_Info<T>* e = new Element_Info<T>();
        e->number = z;
        e->name = name;
        e->mass = mass;
        e->density = (T)1.0;
        e->energies = &energies;
        e->f1_atomic_scattering_real.assign(energies.size(), 1.0f);
        // strictly increasing, positive -> log/log interpolation is well defined
        e->f2_atomic_scattering_imaginary.assign(energies.size(), 0.0f);
        for (size_t i = 0; i < energies.size(); ++i)
        {
            e->f2_atomic_scattering_imaginary[i] = (float)(i + 1);
        }
        owned.push_back(e);
        return e;
    }

    std::vector<float> energies;
    Element_Info<T>* detector;
    Element_Info<T>* fe;
    Element_Info<T>* au;
    Element_Info<T>* cu;

private:
    std::vector<Element_Info<T>*> owned;
};

class FitElementMapTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        // Every test runs in Henke mode; nothing here flips the global flag, but
        // assert the starting state so a stray change elsewhere is obvious.
        ASSERT_FALSE(get_use_xraylib());
    }

    ElementFixture<float> f;
    ElementFixture<double> d;
};

// ============================================================
// Element_Energy_Ratio
// ============================================================

TEST(ElementEnergyRatio, StoresEveryField)
{
    Element_Energy_Ratio<double> r(6.4, 0.5, 0.25, Element_Param_Type::Kb1_Line);
    EXPECT_DOUBLE_EQ(r.energy, 6.4);
    EXPECT_DOUBLE_EQ(r.ratio, 0.5);
    EXPECT_DOUBLE_EQ(r.mu_fraction, 0.25);
    EXPECT_EQ(r.ptype, Element_Param_Type::Kb1_Line);
}

// ============================================================
// Element_Param_Type lookup tables
// ============================================================

TEST(ElementParamTables, ForwardAndReverseMapsAgree)
{
    ASSERT_EQ(Element_Param_Str_Map.size(), Str_Element_Param_Map.size());
    for (const auto& itr : Element_Param_Str_Map)
    {
        ASSERT_TRUE(Str_Element_Param_Map.count(itr.second) == 1)
            << "missing reverse entry for " << itr.second;
        EXPECT_EQ(Str_Element_Param_Map.at(itr.second), itr.first);
    }
}

TEST(ElementParamTables, PercentMapCoversEveryLine)
{
    EXPECT_EQ(Element_Param_Percent_Map.size(), Element_Param_Str_Map.size());
    for (const auto& itr : Element_Param_Str_Map)
    {
        ASSERT_EQ(Element_Param_Percent_Map.count(itr.first), (size_t)1)
            << "missing percent for " << itr.second;
        EXPECT_GT(Element_Param_Percent_Map.at(itr.first), 0.0f);
        EXPECT_LE(Element_Param_Percent_Map.at(itr.first), 1.0f);
    }
}

TEST(ElementParamTables, PrimaryLinesAreFullStrength)
{
    EXPECT_FLOAT_EQ(Element_Param_Percent_Map.at(Ka1_Line), 1.0f);
    EXPECT_FLOAT_EQ(Element_Param_Percent_Map.at(La1_Line), 1.0f);
    EXPECT_FLOAT_EQ(Element_Param_Percent_Map.at(Ma1_Line), 1.0f);
    EXPECT_EQ(Element_Param_Str_Map.at(Ka1_Line), "Ka1");
    EXPECT_EQ(Str_Element_Param_Map.at("Ln"), Ln_Line);
}

// ============================================================
// Name parsing / shell selection
// ============================================================

TEST_F(FitElementMapTest, PlainSymbolIsKShell)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    EXPECT_EQ(m.full_name(), "Fe");
    EXPECT_EQ(m.symbol(), "Fe");
    EXPECT_EQ(m.Z(), 26);
    EXPECT_EQ(m.shell_type(), Electron_Shell::K_SHELL);
    EXPECT_TRUE(m.has_element_info());
    EXPECT_EQ(m.energy_ratio_multipliers().size(), (size_t)4);
}

TEST_F(FitElementMapTest, LSuffixIsLShell)
{
    Fit_Element_Map<float> m("Au_L", f.au);
    EXPECT_EQ(m.full_name(), "Au_L");
    EXPECT_EQ(m.symbol(), "Au");
    EXPECT_EQ(m.Z(), 79);
    EXPECT_EQ(m.shell_type(), Electron_Shell::L_SHELL);
    EXPECT_EQ(m.energy_ratio_multipliers().size(), (size_t)12);
}

TEST_F(FitElementMapTest, MSuffixIsMShell)
{
    Fit_Element_Map<double> m("Au_M", d.au);
    EXPECT_EQ(m.shell_type(), Electron_Shell::M_SHELL);
    EXPECT_EQ(m.energy_ratio_multipliers().size(), (size_t)4);
}

TEST_F(FitElementMapTest, ExplicitKSuffixIsKShell)
{
    Fit_Element_Map<float> m("Fe_K", f.fe);
    EXPECT_EQ(m.shell_type(), Electron_Shell::K_SHELL);
    EXPECT_EQ(m.energy_ratio_multipliers().size(), (size_t)4);
}

TEST_F(FitElementMapTest, UnknownSuffixFallsBackToKShell)
{
    Fit_Element_Map<float> m("Fe_Q", f.fe);
    EXPECT_EQ(m.shell_type(), Electron_Shell::K_SHELL);
    EXPECT_EQ(m.energy_ratio_multipliers().size(), (size_t)4);
}

TEST_F(FitElementMapTest, LowerCaseSuffixIsNotRecognised)
{
    // only the exact strings "L" and "M" select the non-K shells
    Fit_Element_Map<float> m("Fe_l", f.fe);
    EXPECT_EQ(m.shell_type(), Electron_Shell::K_SHELL);
}

TEST_F(FitElementMapTest, OnlyTheLastUnderscoreCounts)
{
    Fit_Element_Map<float> m("Fe_Fe_L", f.fe);
    EXPECT_EQ(m.shell_type(), Electron_Shell::L_SHELL);
}

TEST_F(FitElementMapTest, NullElementInfoReportsNullptrSymbol)
{
    Fit_Element_Map<float> m("Compton", nullptr);
    EXPECT_EQ(m.symbol(), "NULLPTR");
    EXPECT_EQ(m.Z(), -1);
    EXPECT_FALSE(m.has_element_info());
}

TEST_F(FitElementMapTest, DefaultsAfterElementInfoConstructor)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    EXPECT_DOUBLE_EQ(m.center(), 0.0);
    EXPECT_DOUBLE_EQ(m.width(), 0.0);
    EXPECT_DOUBLE_EQ(m.width_multi(), 1.0);
    EXPECT_TRUE(m.energy_ratios().empty());
    EXPECT_EQ(m.pileup_element(), nullptr);
    for (double mult : m.energy_ratio_multipliers())
    {
        EXPECT_DOUBLE_EQ(mult, 1.0);
    }
}

// ============================================================
// Center/width constructor (Compton, elastic, ...)
// ============================================================

TEST(FitElementMapCenterCtor, SetsCenterWidthAndOneEnergyRatio)
{
    Fit_Element_Map<double> m("COMPTON_AMPLITUDE", 10.0, 1.0);

    EXPECT_EQ(m.full_name(), "COMPTON_AMPLITUDE");
    EXPECT_EQ(m.symbol(), "NULLPTR");
    EXPECT_EQ(m.Z(), -1);
    EXPECT_FALSE(m.has_element_info());
    EXPECT_DOUBLE_EQ(m.center(), 10.0);
    EXPECT_DOUBLE_EQ(m.width_multi(), 1.0);
    EXPECT_DOUBLE_EQ(m.width(), expected_width<double>(10.0, 1.0));

    ASSERT_EQ(m.energy_ratios().size(), (size_t)1);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].energy, 10.0);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].ratio, 1.0);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].mu_fraction, 0.0);
    EXPECT_EQ(m.energy_ratios()[0].ptype, Element_Param_Type::Ka1_Line);
    EXPECT_EQ(m.energy_ratio_multipliers().size(), (size_t)1);
}

TEST(FitElementMapCenterCtor, WidthScalesWithWidthMulti)
{
    Fit_Element_Map<float> a("peak", 10.0f, 1.0f);
    Fit_Element_Map<float> b("peak", 10.0f, 2.0f);
    EXPECT_FLOAT_EQ(b.width(), a.width() * 2.0f);
    EXPECT_FLOAT_EQ(b.width(), expected_width<float>(10.0f, 2.0f));
}

TEST(FitElementMapCenterCtor, ZeroCenterUsesTheResolutionOffsetOnly)
{
    Fit_Element_Map<double> m("peak", 0.0, 1.0);
    // int(sqrt(150^2)) / 2000 == 150/2000
    EXPECT_DOUBLE_EQ(m.center(), 0.0);
    EXPECT_DOUBLE_EQ(m.width(), 150.0 / 2000.0);
}

// ============================================================
// Custom multipliers
// ============================================================

TEST_F(FitElementMapTest, SetCustomMultiplyRatio)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    m.set_custom_multiply_ratio(2, 0.75f);

    ASSERT_EQ(m.energy_ratio_multipliers().size(), (size_t)4);
    EXPECT_FLOAT_EQ(m.energy_ratio_multipliers()[0], 1.0f);
    EXPECT_FLOAT_EQ(m.energy_ratio_multipliers()[2], 0.75f);
}

TEST_F(FitElementMapTest, SetCustomMultiplyRatioOutOfRangeIsIgnored)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    EXPECT_NO_THROW(m.set_custom_multiply_ratio(4, 5.0f));
    EXPECT_NO_THROW(m.set_custom_multiply_ratio(10000, 5.0f));

    ASSERT_EQ(m.energy_ratio_multipliers().size(), (size_t)4);
    for (float v : m.energy_ratio_multipliers())
    {
        EXPECT_FLOAT_EQ(v, 1.0f);
    }
}

TEST_F(FitElementMapTest, MultiplyCustomMultiplyRatioAccumulates)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.set_custom_multiply_ratio(1, 2.0);
    m.multiply_custom_multiply_ratio(1, 3.0);
    EXPECT_DOUBLE_EQ(m.energy_ratio_multipliers()[1], 6.0);
}

TEST_F(FitElementMapTest, MultiplyCustomMultiplyRatioOutOfRangeIsIgnored)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    EXPECT_NO_THROW(m.multiply_custom_multiply_ratio(99, 3.0));
    for (double v : m.energy_ratio_multipliers())
    {
        EXPECT_DOUBLE_EQ(v, 1.0);
    }
}

TEST_F(FitElementMapTest, SetWidthMulti)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    EXPECT_FLOAT_EQ(m.width_multi(), 1.0f);
    m.set_width_multi(2.5f);
    EXPECT_FLOAT_EQ(m.width_multi(), 2.5f);
}

// ============================================================
// init_energy_ratio_for_detector_element : error paths
// ============================================================

TEST_F(FitElementMapTest, InitWithNullElementInfoOnlyRecomputesWidth)
{
    Fit_Element_Map<double> m("COMPTON_AMPLITUDE", 10.0, 2.0);
    m.init_energy_ratio_for_detector_element(d.detector);

    // the single synthetic ratio from the ctor is kept (the function returns early)
    ASSERT_EQ(m.energy_ratios().size(), (size_t)1);
    EXPECT_DOUBLE_EQ(m.width(), expected_width<double>(10.0, 2.0));
}

TEST_F(FitElementMapTest, InitWithNullDetectorProducesNoRatios)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    m.init_energy_ratio_for_detector_element(nullptr);
    EXPECT_TRUE(m.energy_ratios().empty());
}

TEST_F(FitElementMapTest, InitWithUnsupportedDetectorProducesNoRatios)
{
    // "Fe" is not one of the Henke compound densities, so it cannot be a detector
    Fit_Element_Map<float> m("Fe", f.fe);
    m.init_energy_ratio_for_detector_element(f.fe);
    EXPECT_TRUE(m.energy_ratios().empty());
}

TEST_F(FitElementMapTest, InitClearsPreviousRatios)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    m.init_energy_ratio_for_detector_element(f.detector);
    const size_t first = m.energy_ratios().size();
    ASSERT_GT(first, (size_t)0);

    m.init_energy_ratio_for_detector_element(f.detector);
    EXPECT_EQ(m.energy_ratios().size(), first);
}

// ============================================================
// init_energy_ratio_for_detector_element : K shell
// ============================================================

TEST_F(FitElementMapTest, KShellRatios)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.init_energy_ratio_for_detector_element(d.detector);

    EXPECT_DOUBLE_EQ(m.center(), d.fe->xrf["ka1"]);

    // kb2 energy is 0 for Fe and is therefore skipped
    ASSERT_EQ(m.energy_ratios().size(), (size_t)3);

    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].energy, d.fe->xrf["ka1"]);
    EXPECT_EQ(m.energy_ratios()[0].ptype, Element_Param_Type::Ka1_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].ratio, 1.0);

    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].energy, d.fe->xrf["ka2"]);
    EXPECT_EQ(m.energy_ratios()[1].ptype, Element_Param_Type::Ka2_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].ratio, 0.1 / 0.2);

    EXPECT_DOUBLE_EQ(m.energy_ratios()[2].energy, d.fe->xrf["kb1"]);
    EXPECT_EQ(m.energy_ratios()[2].ptype, Element_Param_Type::Kb1_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[2].ratio, 0.03 / 0.2);

    for (const auto& r : m.energy_ratios())
    {
        EXPECT_TRUE(std::isfinite(r.mu_fraction));
        EXPECT_GE(r.mu_fraction, 0.0);
    }

    EXPECT_DOUBLE_EQ(m.width(), expected_width<double>(d.fe->xrf["ka1"], 1.0));
}

TEST_F(FitElementMapTest, KShellRatiosHonourCustomMultipliers)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.set_custom_multiply_ratio(0, 2.0);
    m.set_custom_multiply_ratio(1, 4.0);
    m.set_custom_multiply_ratio(2, 10.0);
    m.init_energy_ratio_for_detector_element(d.detector);

    ASSERT_EQ(m.energy_ratios().size(), (size_t)3);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].ratio, 2.0);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].ratio, (0.1 / 0.2) * 4.0);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[2].ratio, (0.03 / 0.2) * 10.0);
}

TEST_F(FitElementMapTest, KShellDisableKaDropsTheAlphaLines)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.init_energy_ratio_for_detector_element(d.detector, /*disable_Ka=*/true);

    // only kb1 survives (kb2 energy is 0)
    ASSERT_EQ(m.energy_ratios().size(), (size_t)1);
    EXPECT_EQ(m.energy_ratios()[0].ptype, Element_Param_Type::Kb1_Line);
    // the center is still the ka1 energy
    EXPECT_DOUBLE_EQ(m.center(), d.fe->xrf["ka1"]);
}

TEST_F(FitElementMapTest, KShellWidthMultiIsApplied)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.set_width_multi(3.0);
    m.init_energy_ratio_for_detector_element(d.detector);
    EXPECT_DOUBLE_EQ(m.width(), expected_width<double>(d.fe->xrf["ka1"], 3.0));
}

TEST_F(FitElementMapTest, ZeroMassElementStillProducesFiniteMuFraction)
{
    Element_Info<double>* zero_mass = d.make_element(27, "Co", 0.0);
    zero_mass->xrf["ka1"] = 6.93;
    zero_mass->xrf["ka2"] = 6.915;
    zero_mass->xrf["kb1"] = 7.649;
    zero_mass->xrf_abs_yield["ka1"] = 0.3;
    zero_mass->xrf_abs_yield["ka2"] = 0.15;
    zero_mass->xrf_abs_yield["kb1"] = 0.04;

    Fit_Element_Map<double> m("Co", zero_mass);
    m.init_energy_ratio_for_detector_element(d.detector);

    ASSERT_GT(m.energy_ratios().size(), (size_t)0);
    for (const auto& r : m.energy_ratios())
    {
        // molecules_per_cc collapses to 0 so beta, and therefore mu, is 0
        EXPECT_DOUBLE_EQ(r.mu_fraction, 0.0);
    }
}

// ============================================================
// init_energy_ratio_for_detector_element : L shell
// ============================================================

TEST_F(FitElementMapTest, LShellRatios)
{
    Fit_Element_Map<double> m("Au_L", d.au);
    m.init_energy_ratio_for_detector_element(d.detector);

    EXPECT_DOUBLE_EQ(m.center(), d.au->xrf["la1"]);
    ASSERT_EQ(m.energy_ratios().size(), (size_t)12);

    EXPECT_EQ(m.energy_ratios()[0].ptype, Element_Param_Type::La1_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].ratio, 1.0);
    EXPECT_EQ(m.energy_ratios()[1].ptype, Element_Param_Type::La2_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].ratio, 0.1 / 0.5);
    EXPECT_EQ(m.energy_ratios()[11].ptype, Element_Param_Type::Ln_Line);

    for (const auto& r : m.energy_ratios())
    {
        EXPECT_TRUE(std::isfinite(r.mu_fraction));
        EXPECT_TRUE(std::isfinite(r.ratio));
    }
}

TEST_F(FitElementMapTest, LShellDisableLaDropsTheAlpha1Line)
{
    Fit_Element_Map<double> m("Au_L", d.au);
    m.init_energy_ratio_for_detector_element(d.detector, false, /*disable_La=*/true);

    ASSERT_EQ(m.energy_ratios().size(), (size_t)11);
    EXPECT_EQ(m.energy_ratios()[0].ptype, Element_Param_Type::La2_Line);
}

TEST_F(FitElementMapTest, LShellLa1IgnoresItsCustomMultiplier)
{
    // la1 is generated with a hard coded ratio of 1.0; only la2..ln are scaled
    Fit_Element_Map<double> m("Au_L", d.au);
    m.set_custom_multiply_ratio(0, 7.0);
    m.set_custom_multiply_ratio(1, 3.0);
    m.init_energy_ratio_for_detector_element(d.detector);

    ASSERT_EQ(m.energy_ratios().size(), (size_t)12);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].ratio, 1.0);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].ratio, (0.1 / 0.5) * 3.0);
}

// ============================================================
// init_energy_ratio_for_detector_element : M shell
// ============================================================

TEST_F(FitElementMapTest, MShellRatios)
{
    Fit_Element_Map<double> m("Au_M", d.au);
    m.init_energy_ratio_for_detector_element(d.detector);

    EXPECT_DOUBLE_EQ(m.center(), d.au->xrf["ma1"]);
    ASSERT_EQ(m.energy_ratios().size(), (size_t)4);

    EXPECT_EQ(m.energy_ratios()[0].ptype, Element_Param_Type::Ma1_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].ratio, 1.0);

    EXPECT_EQ(m.energy_ratios()[1].ptype, Element_Param_Type::Ma2_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].ratio, 0.025 / 0.05);

    // mb and mg have a zero absolute yield, so the ratio is the raw multiplier
    EXPECT_EQ(m.energy_ratios()[2].ptype, Element_Param_Type::Mb_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[2].ratio, 1.0);
    EXPECT_EQ(m.energy_ratios()[3].ptype, Element_Param_Type::Mg_Line);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[3].ratio, 1.0);
}

TEST_F(FitElementMapTest, MShellZeroYieldFallbackUsesTheMultiplier)
{
    Fit_Element_Map<double> m("Au_M", d.au);
    m.set_custom_multiply_ratio(2, 0.25);
    m.set_custom_multiply_ratio(3, 0.125);
    m.init_energy_ratio_for_detector_element(d.detector);

    ASSERT_EQ(m.energy_ratios().size(), (size_t)4);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[2].ratio, 0.25);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[3].ratio, 0.125);
}

// ============================================================
// Pileups
// ============================================================

TEST_F(FitElementMapTest, SetAsPileupAppendsNameAndStoresElement)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    m.set_as_pileup("Cu", f.cu);

    EXPECT_EQ(m.full_name(), "Fe_Cu");
    EXPECT_EQ(m.pileup_element(), f.cu);
    // the shell type was decided by the original name and is not re-derived
    EXPECT_EQ(m.shell_type(), Electron_Shell::K_SHELL);
}

TEST_F(FitElementMapTest, SecondSetAsPileupIsRejected)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    m.set_as_pileup("Cu", f.cu);
    m.set_as_pileup("Au", f.au);

    EXPECT_EQ(m.full_name(), "Fe_Cu");
    EXPECT_EQ(m.pileup_element(), f.cu);
}

TEST_F(FitElementMapTest, PileupWithShellSuffix)
{
    Fit_Element_Map<float> m("Fe", f.fe);
    m.set_as_pileup("Au_L", f.au);
    EXPECT_EQ(m.full_name(), "Fe_Au_L");
    EXPECT_EQ(m.pileup_element(), f.au);
}

TEST_F(FitElementMapTest, PileupKShellRatios)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.set_as_pileup("Cu", d.cu);
    m.init_energy_ratio_for_detector_element(d.detector);

    const double fe_ka1 = d.fe->xrf["ka1"];
    const double fe_kb1 = d.fe->xrf["kb1"];
    const double cu_ka1 = d.cu->xrf["ka1"];
    const double cu_kb1 = d.cu->xrf["kb1"];

    EXPECT_DOUBLE_EQ(m.center(), fe_ka1 + cu_ka1);
    ASSERT_EQ(m.energy_ratios().size(), (size_t)4);

    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].energy, fe_ka1 + cu_ka1);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].energy, fe_ka1 + cu_kb1);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[2].energy, fe_kb1 + cu_kb1);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[3].energy, fe_kb1 + cu_ka1);

    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].ratio, 1.0);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].ratio, 0.06 / 0.4);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[2].ratio, (0.03 / 0.2) * (0.06 / 0.4));
    EXPECT_DOUBLE_EQ(m.energy_ratios()[3].ratio, 0.03 / 0.2);
}

TEST_F(FitElementMapTest, SelfPileupSkipsTheFourthLine)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.set_as_pileup("Fe", d.fe);
    m.init_energy_ratio_for_detector_element(d.detector);

    EXPECT_EQ(m.full_name(), "Fe_Fe");
    // the kb1+ka1 term is only generated when the two elements differ
    EXPECT_EQ(m.energy_ratios().size(), (size_t)3);
}

TEST_F(FitElementMapTest, PileupWithDisabledKaKeepsOnlyTheBetaTerms)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.set_as_pileup("Cu", d.cu);
    m.init_energy_ratio_for_detector_element(d.detector, /*disable_Ka=*/true);

    ASSERT_EQ(m.energy_ratios().size(), (size_t)2);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[0].energy, d.fe->xrf["kb1"] + d.cu->xrf["kb1"]);
    EXPECT_DOUBLE_EQ(m.energy_ratios()[1].energy, d.fe->xrf["kb1"] + d.cu->xrf["ka1"]);
}

// ============================================================
// check_binding_energy
// ============================================================

TEST_F(FitElementMapTest, CheckBindingEnergyKShell)
{
    Fit_Element_Map<double> m("Fe", d.fe);  // bindingE["K"] == 7.112
    EXPECT_TRUE(m.check_binding_energy(12.0, 0));
    EXPECT_FALSE(m.check_binding_energy(5.0, 0));
    EXPECT_FALSE(m.check_binding_energy(7.112, 0));  // strict less-than
}

TEST_F(FitElementMapTest, CheckBindingEnergyLShellUsesSubshellPerIndex)
{
    Fit_Element_Map<double> m("Au_L", d.au);
    // L1 = 14.353, L2 = 13.734, L3 = 11.919
    const double between_l3_and_l2 = 12.5;

    // L3 group
    for (size_t idx : { (size_t)0, (size_t)1, (size_t)3, (size_t)10 })
    {
        EXPECT_TRUE(m.check_binding_energy(between_l3_and_l2, idx)) << "idx " << idx;
    }
    // L2 group
    for (size_t idx : { (size_t)2, (size_t)6, (size_t)11 })
    {
        EXPECT_FALSE(m.check_binding_energy(between_l3_and_l2, idx)) << "idx " << idx;
        EXPECT_TRUE(m.check_binding_energy(14.0, idx)) << "idx " << idx;
    }
    // L1 group
    for (size_t idx : { (size_t)4, (size_t)5, (size_t)7, (size_t)8, (size_t)9 })
    {
        EXPECT_FALSE(m.check_binding_energy(14.0, idx)) << "idx " << idx;
        EXPECT_TRUE(m.check_binding_energy(15.0, idx)) << "idx " << idx;
    }
}

TEST_F(FitElementMapTest, CheckBindingEnergyLShellUnknownIndexIsFalse)
{
    Fit_Element_Map<double> m("Au_L", d.au);
    EXPECT_FALSE(m.check_binding_energy(100.0, 12));
    EXPECT_FALSE(m.check_binding_energy(100.0, 999));
}

TEST_F(FitElementMapTest, CheckBindingEnergyMShell)
{
    Fit_Element_Map<double> m("Au_M", d.au);  // bindingE["M1"] == 3.425
    EXPECT_TRUE(m.check_binding_energy(5.0, 0));
    EXPECT_FALSE(m.check_binding_energy(3.0, 0));
}

TEST_F(FitElementMapTest, CheckBindingEnergyPileupUsesCenter)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    m.set_as_pileup("Cu", d.cu);
    // before init the center is still 0, so any positive incident energy passes
    EXPECT_TRUE(m.check_binding_energy(1.0, 0));

    m.init_energy_ratio_for_detector_element(d.detector);
    const double center = m.center();  // ~14.45 keV
    EXPECT_TRUE(m.check_binding_energy(center + 1.0, 0));
    EXPECT_FALSE(m.check_binding_energy(center - 1.0, 0));
}

TEST_F(FitElementMapTest, CheckBindingEnergyWithoutElementInfoIsFalse)
{
    Fit_Element_Map<double> m("COMPTON_AMPLITUDE", 10.0, 1.0);
    EXPECT_FALSE(m.check_binding_energy(100.0, 0));
}

// ============================================================
// generate_roi_centers_per_shell
// ============================================================

TEST_F(FitElementMapTest, RoiCentersKShell)
{
    Fit_Element_Map<double> m("Fe", d.fe);
    auto centers = m.generate_roi_centers_per_shell();

    ASSERT_EQ(centers.size(), (size_t)3);
    EXPECT_DOUBLE_EQ(centers.at("ka2"), d.fe->xrf["ka2"]);
    EXPECT_DOUBLE_EQ(centers.at("kb1"), d.fe->xrf["kb1"]);
    EXPECT_DOUBLE_EQ(centers.at("kb2"), d.fe->xrf["kb2"]);
    EXPECT_EQ(centers.count("ka1"), (size_t)0);  // ka1 is the main ROI, not a sub-ROI
}

TEST_F(FitElementMapTest, RoiCentersLShell)
{
    Fit_Element_Map<double> m("Au_L", d.au);
    auto centers = m.generate_roi_centers_per_shell();

    ASSERT_EQ(centers.size(), (size_t)11);
    EXPECT_EQ(centers.count("la1"), (size_t)0);
    EXPECT_DOUBLE_EQ(centers.at("la2"), d.au->xrf["la2"]);
    EXPECT_DOUBLE_EQ(centers.at("ln"), d.au->xrf["ln"]);
}

TEST_F(FitElementMapTest, RoiCentersMShell)
{
    Fit_Element_Map<double> m("Au_M", d.au);
    auto centers = m.generate_roi_centers_per_shell();

    ASSERT_EQ(centers.size(), (size_t)4);
    EXPECT_DOUBLE_EQ(centers.at("ma1"), d.au->xrf["ma1"]);
    EXPECT_DOUBLE_EQ(centers.at("mg"), d.au->xrf["mg"]);
}

TEST_F(FitElementMapTest, RoiCentersWithoutElementInfoIsEmpty)
{
    Fit_Element_Map<double> m("COMPTON_AMPLITUDE", 10.0, 1.0);
    EXPECT_TRUE(m.generate_roi_centers_per_shell().empty());
}

// ============================================================
// gen_element_map (uses the Element_Info_Map singleton)
// ============================================================

TEST(GenElementMap, KnownSymbol)
{
    auto m = gen_element_map<float>("Fe");
    ASSERT_NE(m, nullptr);
    EXPECT_EQ(m->full_name(), "Fe");
    EXPECT_EQ(m->symbol(), "Fe");
    EXPECT_EQ(m->Z(), 26);
    EXPECT_EQ(m->shell_type(), Electron_Shell::K_SHELL);
}

TEST(GenElementMap, ShellSuffixKeepsFullNameButLooksUpTheBaseSymbol)
{
    auto l = gen_element_map<double>("Au_L");
    ASSERT_NE(l, nullptr);
    EXPECT_EQ(l->full_name(), "Au_L");
    EXPECT_EQ(l->symbol(), "Au");
    EXPECT_EQ(l->Z(), 79);
    EXPECT_EQ(l->shell_type(), Electron_Shell::L_SHELL);

    auto m = gen_element_map<double>("Au_M");
    ASSERT_NE(m, nullptr);
    EXPECT_EQ(m->shell_type(), Electron_Shell::M_SHELL);
}

TEST(GenElementMap, WhitespaceIsStripped)
{
    auto m = gen_element_map<float>("  Fe \t");
    ASSERT_NE(m, nullptr);
    EXPECT_EQ(m->full_name(), "Fe");
    EXPECT_EQ(m->Z(), 26);
}

TEST(GenElementMap, UnknownSymbolReturnsNull)
{
    EXPECT_EQ(gen_element_map<float>("Zz"), nullptr);
    EXPECT_EQ(gen_element_map<float>(""), nullptr);
}

TEST(GenElementMap, EachCallReturnsADistinctObject)
{
    auto a = gen_element_map<float>("Fe");
    auto b = gen_element_map<float>("Fe");
    ASSERT_NE(a, nullptr);
    ASSERT_NE(b, nullptr);
    EXPECT_NE(a.get(), b.get());
    // ...but they share the same Element_Info from the singleton
    EXPECT_EQ(a->Z(), b->Z());
}

TEST(GenElementMap, DictionaryUsage)
{
    Fit_Element_Map_Dict<float> dict;
    dict["Fe"] = gen_element_map<float>("Fe");
    dict["Au_L"] = gen_element_map<float>("Au_L");

    ASSERT_EQ(dict.size(), (size_t)2);
    ASSERT_NE(dict["Fe"], nullptr);
    EXPECT_EQ(dict["Fe"]->symbol(), "Fe");
    EXPECT_EQ(dict["Au_L"]->shell_type(), Electron_Shell::L_SHELL);

    // copying the dict shares ownership rather than duplicating
    Fit_Element_Map_Dict<float> copy = dict;
    EXPECT_EQ(copy["Fe"].get(), dict["Fe"].get());
    EXPECT_EQ(dict["Fe"].use_count(), 2);
}
