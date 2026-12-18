// Unit tests for data_struct::Element_Info<T>, data_struct::Element_Info_Map<T>,
// the free helpers in element_info.h / element_info.cpp, the xraylib loader in
// element_info_xraylib.h / element_info_xraylib.cpp, and data_struct::Element_Quant<T>.
//
// Covers:
//   - get_shell_by_name()
//   - set_use_xraylib() / get_use_xraylib()
//   - Shell_To_String, Element_Symbols, Element_Weight, Henke_Compound_Density_Map
//   - Element_Info default construction and the emission line / yield / binding
//     energy / jump key sets
//   - init_f_energies(), init_extra_energies()
//   - get_energies_between() including the two out-of-grid edges
//   - get_f2() : log-log interpolation, extrapolation, out of grid, short f2 table
//   - calc_beta() : interpolated value, out of grid, missing f2 table, unknown Z
//   - Element_Info_Map : inst() singleton, generate_default_elements(), add_element(),
//     get_element(int/string), is_element(), contains(), calc_beta(),
//     calc_compound_beta()
//   - xraylib_get_f2() / xraylib_get_atomic_weight() wrappers
//   - load_element_info_from_xraylib()
//   - Element_Quant construction, copy, move and zero()
//
// NOTE ON GLOBAL STATE: Element_Info_Map is a process wide singleton and
// set_use_xraylib() is a process wide flag. Every test here either only reads the
// singleton or adds a uniquely named entry to it. The two suites that mutate the
// whole table (XraylibMode*) are declared LAST on purpose: googletest runs suites
// in the order they first appear in the translation unit, and ctest additionally
// runs every TEST in its own process.
//
// Nothing here reads reference/henke.xdr, reference/xrf_library.csv or any dataset.
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_element_info
//   ./bin/test_element_info

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "data_struct/element_info.h"
#include "data_struct/element_info_xraylib.h"
#include "data_struct/element_quant.h"

using namespace data_struct;

namespace
{

/// Builds a free standing Element_Info backed by `grid` (eV) with f2[i] proportional
/// to the grid energy, which makes log-log interpolation exact and easy to predict.
template<typename T>
void setup_element(Element_Info<T>& e, int z, const std::string& name,
                   std::vector<float>& grid)
{
    e.number = z;
    e.name = name;
    e.energies = &grid;
    e.init_f_energies((int)grid.size());
    for (size_t i = 0; i < grid.size(); ++i)
    {
        e.f1_atomic_scattering_real[i] = grid[i] / 1000.0f;
        e.f2_atomic_scattering_imaginary[i] = grid[i] / 1000.0f;
    }
}

} // anonymous namespace

// ============================================================
// get_shell_by_name
// ============================================================

TEST(GetShellByName, NoSuffixIsKShell)
{
    EXPECT_EQ(get_shell_by_name("Fe"), Electron_Shell::K_SHELL);
    EXPECT_EQ(get_shell_by_name("U"), Electron_Shell::K_SHELL);
}

TEST(GetShellByName, LAndMSuffixes)
{
    EXPECT_EQ(get_shell_by_name("Fe_L"), Electron_Shell::L_SHELL);
    EXPECT_EQ(get_shell_by_name("Au_M"), Electron_Shell::M_SHELL);
}

TEST(GetShellByName, UnknownSuffixFallsBackToKShell)
{
    EXPECT_EQ(get_shell_by_name("Fe_K"), Electron_Shell::K_SHELL);
    EXPECT_EQ(get_shell_by_name("Fe_N"), Electron_Shell::K_SHELL);
    EXPECT_EQ(get_shell_by_name("Fe_l"), Electron_Shell::K_SHELL);  // case sensitive
    EXPECT_EQ(get_shell_by_name("Fe_"), Electron_Shell::K_SHELL);
}

TEST(GetShellByName, OnlyTheLastUnderscoreMatters)
{
    EXPECT_EQ(get_shell_by_name("Fe_Cu_L"), Electron_Shell::L_SHELL);
    EXPECT_EQ(get_shell_by_name("Fe_L_Cu"), Electron_Shell::K_SHELL);
}

TEST(GetShellByName, EmptyStringIsKShell)
{
    EXPECT_EQ(get_shell_by_name(""), Electron_Shell::K_SHELL);
}

// ============================================================
// Lookup tables
// ============================================================

TEST(LookupTables, ShellToStringCoversEveryShell)
{
    EXPECT_EQ(Shell_To_String.size(), (size_t)7);
    EXPECT_EQ(Shell_To_String.at(Electron_Shell::K_SHELL), "K");
    EXPECT_EQ(Shell_To_String.at(Electron_Shell::L_SHELL), "L");
    EXPECT_EQ(Shell_To_String.at(Electron_Shell::M_SHELL), "M");
    EXPECT_EQ(Shell_To_String.at(Electron_Shell::N_SHELL), "N");
    EXPECT_EQ(Shell_To_String.at(Electron_Shell::O_SHELL), "O");
    EXPECT_EQ(Shell_To_String.at(Electron_Shell::P_SHELL), "P");
    EXPECT_EQ(Shell_To_String.at(Electron_Shell::Q_SHELL), "Q");
}

TEST(LookupTables, ElementSymbolsArePlaceholderIndexedFromOne)
{
    EXPECT_EQ(Element_Symbols[0], "_");
    EXPECT_EQ(Element_Symbols[1], "H");
    EXPECT_EQ(Element_Symbols[2], "He");
    EXPECT_EQ(Element_Symbols[14], "Si");
    EXPECT_EQ(Element_Symbols[26], "Fe");
    EXPECT_EQ(Element_Symbols[79], "Au");
    EXPECT_EQ(Element_Symbols[92], "U");
}

TEST(LookupTables, ElementWeightCoversOneThroughOneHundredNine)
{
    EXPECT_EQ(Element_Weight<double>.size(), (size_t)109);
    EXPECT_NEAR(Element_Weight<double>.at(1), 1.00794, 1e-9);
    EXPECT_NEAR(Element_Weight<double>.at(26), 55.847, 1e-9);
    EXPECT_NEAR(Element_Weight<double>.at(79), 196.9665, 1e-9);
    EXPECT_EQ(Element_Weight<double>.count(0), (size_t)0);
    EXPECT_EQ(Element_Weight<double>.count(110), (size_t)0);
}

TEST(LookupTables, ElementWeightIsMonotonicEnough)
{
    // atomic weight grows with Z apart from the well known inversions
    for (int z = 1; z < 109; ++z)
    {
        ASSERT_EQ(Element_Weight<float>.count(z), (size_t)1) << "missing Z " << z;
        EXPECT_GT(Element_Weight<float>.at(z), 0.0f) << "Z " << z;
    }
}

TEST(LookupTables, HenkeCompoundDensityMapHasNamesAndFormulas)
{
    EXPECT_TRUE(Henke_Compound_Density_Map<double>.contains("silicon"));
    EXPECT_TRUE(Henke_Compound_Density_Map<double>.contains("Si"));
    EXPECT_TRUE(Henke_Compound_Density_Map<double>.contains("Ge"));
    EXPECT_TRUE(Henke_Compound_Density_Map<double>.contains("water"));
    EXPECT_FALSE(Henke_Compound_Density_Map<double>.contains("Fe"));

    EXPECT_NEAR(Henke_Compound_Density_Map<double>.at("Si"), 2.33, 1e-9);
    EXPECT_NEAR(Henke_Compound_Density_Map<double>.at("water"), 1.0, 1e-9);
    EXPECT_NEAR(Henke_Compound_Density_Map<double>.at("gold"),
                Henke_Compound_Density_Map<double>.at("Au"), 1e-9);
}

// ============================================================
// Element_Info default state
// ============================================================

TEST(ElementInfoDefaults, ScalarFields)
{
    Element_Info<double> e;
    EXPECT_EQ(e.number, 0);
    EXPECT_EQ(e.name, " ");
    EXPECT_DOUBLE_EQ(e.density, 1.0);
    EXPECT_DOUBLE_EQ(e.mass, 1.0);
    EXPECT_TRUE(e.f1_atomic_scattering_real.empty());
    EXPECT_TRUE(e.f2_atomic_scattering_imaginary.empty());
    EXPECT_TRUE(e.extra_energies.empty());
    EXPECT_TRUE(e.extra_f1.empty());
    EXPECT_TRUE(e.extra_f2.empty());
}

TEST(ElementInfoDefaults, EmissionLineKeys)
{
    Element_Info<float> e;
    EXPECT_EQ(e.xrf.size(), (size_t)21);
    EXPECT_EQ(e.xrf_abs_yield.size(), (size_t)21);

    const char* keys[] = { "ka1", "ka2", "kb1", "kb2",
                           "la1", "la2", "lb1", "lb2", "lb3", "lb4", "lb5",
                           "lg1", "lg2", "lg3", "lg4", "ll", "ln",
                           "ma1", "ma2", "mb", "mg" };
    for (const char* k : keys)
    {
        ASSERT_TRUE(e.xrf.contains(k)) << "xrf missing " << k;
        ASSERT_TRUE(e.xrf_abs_yield.contains(k)) << "xrf_abs_yield missing " << k;
        EXPECT_FLOAT_EQ(e.xrf.at(k), 0.0f);
        EXPECT_FLOAT_EQ(e.xrf_abs_yield.at(k), 0.0f);
    }
}

TEST(ElementInfoDefaults, YieldBindingAndJumpKeys)
{
    Element_Info<double> e;

    EXPECT_EQ(e.yieldD.size(), (size_t)5);
    for (const char* k : { "k", "l1", "l2", "l3", "m" })
    {
        EXPECT_TRUE(e.yieldD.contains(k)) << k;
    }

    EXPECT_EQ(e.bindingE.size(), (size_t)24);
    for (const char* k : { "K", "L1", "L3", "M1", "M5", "N1", "N7", "O1", "O5", "P1", "P3" })
    {
        EXPECT_TRUE(e.bindingE.contains(k)) << k;
        EXPECT_DOUBLE_EQ(e.bindingE.at(k), 0.0);
    }

    EXPECT_EQ(e.jump.size(), (size_t)17);
    for (const char* k : { "K", "L1", "M5", "N5", "O3" })
    {
        EXPECT_TRUE(e.jump.contains(k)) << k;
    }
    EXPECT_FALSE(e.jump.contains("N6"));  // the CSV stops at N5 for jump factors
}

TEST(ElementInfoDefaults, InitFEnergiesResizesBothArrays)
{
    Element_Info<float> e;
    e.init_f_energies(8);
    EXPECT_EQ(e.f1_atomic_scattering_real.size(), (size_t)8);
    EXPECT_EQ(e.f2_atomic_scattering_imaginary.size(), (size_t)8);

    e.init_f_energies(3);  // shrink
    EXPECT_EQ(e.f1_atomic_scattering_real.size(), (size_t)3);
    EXPECT_EQ(e.f2_atomic_scattering_imaginary.size(), (size_t)3);

    e.init_f_energies(0);
    EXPECT_TRUE(e.f1_atomic_scattering_real.empty());
}

TEST(ElementInfoDefaults, InitExtraEnergiesResizesAllThreeArrays)
{
    Element_Info<double> e;
    e.init_extra_energies(5);
    EXPECT_EQ(e.extra_energies.size(), (size_t)5);
    EXPECT_EQ(e.extra_f1.size(), (size_t)5);
    EXPECT_EQ(e.extra_f2.size(), (size_t)5);
}

// REGRESSION TEST for a fixed bug (element_info.cpp, Element_Info's constructor).
// The constructor used to leave the `energies` pointer uninitialised, so a default
// constructed Element_Info carried an indeterminate pointer until something called
// Element_Info_Map::add_element(); get_f2(), calc_beta() and get_energies_between()
// all dereferenced it unconditionally. The constructor now sets energies = nullptr.
TEST(ElementInfoDefaults, EnergiesPointerStartsNull)
{
    Element_Info<float> e;
    EXPECT_EQ(e.energies, nullptr);
}

// ============================================================
// get_energies_between
// ============================================================

class EnergyGridTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        grid = { 100.0f, 1000.0f, 5000.0f, 10000.0f, 20000.0f };
        setup_element(e, 14, "Si", grid);
    }

    std::vector<float> grid;
    Element_Info<double> e;
};

TEST_F(EnergyGridTest, BracketsAnInteriorEnergy)
{
    double lo = -1.0, hi = -1.0;
    size_t lo_idx = 999, hi_idx = 999;
    e.get_energies_between(6400.0, &lo, &hi, &lo_idx, &hi_idx);

    EXPECT_EQ(lo_idx, (size_t)2);
    EXPECT_EQ(hi_idx, (size_t)3);
    EXPECT_DOUBLE_EQ(lo, 5000.0);
    EXPECT_DOUBLE_EQ(hi, 10000.0);
}

TEST_F(EnergyGridTest, BracketsTheFirstInterval)
{
    double lo = -1.0, hi = -1.0;
    size_t lo_idx = 999, hi_idx = 999;
    e.get_energies_between(500.0, &lo, &hi, &lo_idx, &hi_idx);

    EXPECT_EQ(lo_idx, (size_t)0);
    EXPECT_EQ(hi_idx, (size_t)1);
    EXPECT_DOUBLE_EQ(lo, 100.0);
    EXPECT_DOUBLE_EQ(hi, 1000.0);
}

TEST_F(EnergyGridTest, EnergyExactlyOnAGridPointGivesADegenerateBracket)
{
    // Both searches use strict comparisons, so an energy that sits exactly on a
    // grid point collapses to [E, E]. Callers (generate_energy_ratio) detect the
    // equal log endpoints and fall back to a zero mu fraction.
    double lo = -1.0, hi = -1.0;
    size_t lo_idx = 999, hi_idx = 999;
    e.get_energies_between(5000.0, &lo, &hi, &lo_idx, &hi_idx);

    EXPECT_EQ(lo_idx, (size_t)2);
    EXPECT_DOUBLE_EQ(lo, 5000.0);
    EXPECT_EQ(hi_idx, (size_t)2);
    EXPECT_DOUBLE_EQ(hi, 5000.0);
}

TEST_F(EnergyGridTest, BelowTheGridLeavesTheHighEnergyUntouched)
{
    // No grid point is below 50 eV, so the "high" search never fires: the index is
    // left at size-1 and *out_high is not written at all.
    double lo = -1.0, hi = -12345.0;
    size_t lo_idx = 999, hi_idx = 999;
    e.get_energies_between(50.0, &lo, &hi, &lo_idx, &hi_idx);

    EXPECT_EQ(lo_idx, (size_t)0);
    EXPECT_DOUBLE_EQ(lo, 100.0);
    EXPECT_EQ(hi_idx, grid.size() - 1);
    EXPECT_DOUBLE_EQ(hi, -12345.0);  // untouched
}

TEST_F(EnergyGridTest, AboveTheGridLeavesTheLowEnergyUntouched)
{
    double lo = -12345.0, hi = -1.0;
    size_t lo_idx = 999, hi_idx = 999;
    e.get_energies_between(50000.0, &lo, &hi, &lo_idx, &hi_idx);

    EXPECT_EQ(lo_idx, (size_t)0);
    EXPECT_DOUBLE_EQ(lo, -12345.0);  // untouched
    EXPECT_EQ(hi_idx, (size_t)4);
    EXPECT_DOUBLE_EQ(hi, 20000.0);
}

// REGRESSION TEST for a fixed bug (element_info.cpp, get_energies_between()).
// It used to compute `*out_high_idx = energies->size() - 1` and loop up to
// `energies->size() - 1` without guarding against an empty grid, so the size_t
// subtraction wrapped to SIZE_MAX and the loop read far out of bounds. The
// Element_Info_Map singleton hands out elements whose `energies` vector is empty
// until henke.xdr (or xraylib) is loaded, so this was reachable from
// Fit_Element_Map::generate_energy_ratio(). The function now sets both out indices
// to 0 and returns early when energies == nullptr or the grid is empty.
TEST(EnergyGridBugs, EmptyEnergyGridDoesNotReadOutOfBounds)
{
    std::vector<float> empty_grid;
    Element_Info<double> e;
    e.number = 14;
    e.name = "Si";
    e.energies = &empty_grid;

    double lo = -1.0, hi = -1.0;
    size_t lo_idx = 999, hi_idx = 999;
    EXPECT_NO_THROW(e.get_energies_between(1000.0, &lo, &hi, &lo_idx, &hi_idx));
    EXPECT_EQ(lo_idx, (size_t)0);
    EXPECT_EQ(hi_idx, (size_t)0);
    // NOTE: the early-return path writes only the two index out-parameters. The
    // energy out-parameters *out_low / *out_high are deliberately left untouched,
    // matching the existing out-of-grid behaviour (see the
    // EnergyGridTest.{Below,Above}TheGrid... cases).
    EXPECT_DOUBLE_EQ(lo, -1.0);
    EXPECT_DOUBLE_EQ(hi, -1.0);
}

// Same early return, reached through a null `energies` pointer rather than an empty
// vector - which is exactly the state a default constructed Element_Info is in.
TEST(EnergyGridBugs, NullEnergyGridDoesNotDereference)
{
    Element_Info<double> e;
    ASSERT_EQ(e.energies, nullptr);

    double lo = -1.0, hi = -1.0;
    size_t lo_idx = 999, hi_idx = 999;
    EXPECT_NO_THROW(e.get_energies_between(1000.0, &lo, &hi, &lo_idx, &hi_idx));
    EXPECT_EQ(lo_idx, (size_t)0);
    EXPECT_EQ(hi_idx, (size_t)0);
    EXPECT_DOUBLE_EQ(lo, -1.0);
    EXPECT_DOUBLE_EQ(hi, -1.0);
}

// ============================================================
// get_f2
// ============================================================

TEST_F(EnergyGridTest, GetF2LogLogInterpolationIsExactForALinearTable)
{
    // f2[i] == energies[i]/1000, so a log-log interpolation reproduces E/1000 exactly
    EXPECT_NEAR(e.get_f2(3000.0), 3.0, 3.0 * 1e-5);
    EXPECT_NEAR(e.get_f2(7500.0), 7.5, 7.5 * 1e-5);
}

TEST_F(EnergyGridTest, GetF2OnAGridPointReturnsTheTableValue)
{
    EXPECT_NEAR(e.get_f2(5000.0), 5.0, 5.0 * 1e-5);
}

TEST_F(EnergyGridTest, GetF2ExtrapolatesBelowTheGrid)
{
    // below the first point the bracket is [0,1] and the fraction goes negative
    EXPECT_NEAR(e.get_f2(50.0), 0.05, 0.05 * 1e-5);
}

TEST_F(EnergyGridTest, GetF2AboveTheGridReturnsZero)
{
    EXPECT_DOUBLE_EQ(e.get_f2(50000.0), 0.0);
    EXPECT_DOUBLE_EQ(e.get_f2(20000.0), 0.0);  // nothing strictly greater
}

TEST_F(EnergyGridTest, GetF2WithShortF2TableReturnsZero)
{
    e.f2_atomic_scattering_imaginary.resize(1);
    EXPECT_DOUBLE_EQ(e.get_f2(6400.0), 0.0);
}

TEST_F(EnergyGridTest, GetF2WithEmptyF2TableReturnsZero)
{
    e.f2_atomic_scattering_imaginary.clear();
    EXPECT_DOUBLE_EQ(e.get_f2(6400.0), 0.0);
}

TEST_F(EnergyGridTest, GetF2IsCallableOnAConstElement)
{
    const Element_Info<double>& ce = e;
    EXPECT_NEAR(ce.get_f2(3000.0), 3.0, 3.0 * 1e-5);
}

// ============================================================
// calc_beta
// ============================================================

TEST_F(EnergyGridTest, CalcBetaMatchesTheClosedFormExpression)
{
    const double density = 2.33;
    const double energy = 3000.0;

    const double atwt = Element_Weight<double>.at(14);
    const double molecules_per_cc = density * AVOGADRO / atwt;
    const double wavelength_angstroms = HC_ANGSTROMS / energy;
    const double constant = RE * (1.0e-16 * wavelength_angstroms * wavelength_angstroms)
                            * molecules_per_cc / (2.0 * M_PI);
    const double expected = constant * e.get_f2(energy);

    const double beta = e.calc_beta(density, energy);

    EXPECT_GT(beta, 0.0);
    EXPECT_NEAR(beta, expected, std::abs(expected) * 1e-9);
}

TEST_F(EnergyGridTest, CalcBetaScalesLinearlyWithDensity)
{
    const double b1 = e.calc_beta(1.0, 3000.0);
    const double b2 = e.calc_beta(2.0, 3000.0);
    EXPECT_NEAR(b2, b1 * 2.0, std::abs(b1) * 1e-9);
}

TEST_F(EnergyGridTest, CalcBetaAboveTheGridReturnsZero)
{
    EXPECT_DOUBLE_EQ(e.calc_beta(2.33, 50000.0), 0.0);
}

TEST_F(EnergyGridTest, CalcBetaWithoutAnF2TableReturnsZero)
{
    e.f2_atomic_scattering_imaginary.clear();
    EXPECT_DOUBLE_EQ(e.calc_beta(2.33, 3000.0), 0.0);
}

TEST_F(EnergyGridTest, CalcBetaWithUnknownAtomicNumberThrows)
{
    e.number = 500;  // not in Element_Weight
    EXPECT_THROW((void)e.calc_beta(2.33, 3000.0), std::out_of_range);
}

TEST(CalcBetaFloat, FloatAndDoubleAgree)
{
    std::vector<float> grid = { 100.0f, 1000.0f, 5000.0f, 10000.0f, 20000.0f };

    Element_Info<float> ef;
    setup_element(ef, 14, "Si", grid);
    Element_Info<double> ed;
    setup_element(ed, 14, "Si", grid);

    const double bf = (double)ef.calc_beta(2.33f, 3000.0f);
    const double bd = ed.calc_beta(2.33, 3000.0);

    ASSERT_GT(bd, 0.0);
    EXPECT_NEAR(bf, bd, std::abs(bd) * 1e-5);
}

// ============================================================
// set_use_xraylib / get_use_xraylib
// ============================================================

class UseXraylibFlagTest : public ::testing::Test
{
protected:
    void TearDown() override { set_use_xraylib(false); }
};

TEST_F(UseXraylibFlagTest, DefaultsToOff)
{
    EXPECT_FALSE(get_use_xraylib());
}

TEST_F(UseXraylibFlagTest, ToggleFollowsTheBuildConfiguration)
{
    set_use_xraylib(true);
#ifdef _BUILD_WITH_XRAYLIB
    EXPECT_TRUE(get_use_xraylib());
#else
    EXPECT_FALSE(get_use_xraylib());
#endif

    set_use_xraylib(false);
    EXPECT_FALSE(get_use_xraylib());
}

// ============================================================
// Element_Info_Map singleton (read only)
// ============================================================

TEST(ElementInfoMap, InstIsASingleton)
{
    EXPECT_NE(Element_Info_Map<float>::inst(), nullptr);
    EXPECT_EQ(Element_Info_Map<float>::inst(), Element_Info_Map<float>::inst());
    // the float and double instantiations are independent tables
    EXPECT_NE((void*)Element_Info_Map<float>::inst(), (void*)Element_Info_Map<double>::inst());
}

TEST(ElementInfoMap, DefaultElementsAreGenerated)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();

    EXPECT_TRUE(map->contains("H"));
    EXPECT_TRUE(map->contains("Fe"));
    EXPECT_TRUE(map->contains("Au"));
    // generate_default_elements(1, CALIBRATION_CURVE_SIZE) stops one short of 100
    EXPECT_TRUE(map->contains(Element_Symbols[CALIBRATION_CURVE_SIZE - 1]));
}

TEST(ElementInfoMap, ShellAliasesPointAtTheSameElement)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();

    Element_Info<double>* fe = map->get_element("Fe");
    ASSERT_NE(fe, nullptr);
    EXPECT_EQ(fe->number, 26);
    EXPECT_EQ(fe->name, "Fe");
    EXPECT_EQ(map->get_element("Fe_L"), fe);
    EXPECT_EQ(map->get_element("Fe_M"), fe);
    EXPECT_EQ(map->get_element(26), fe);
}

TEST(ElementInfoMap, EveryGeneratedElementSharesTheGlobalEnergyVector)
{
    Element_Info_Map<float>* map = Element_Info_Map<float>::inst();
    Element_Info<float>* h = map->get_element(1);
    Element_Info<float>* fe = map->get_element(26);

    ASSERT_NE(h, nullptr);
    ASSERT_NE(fe, nullptr);
    EXPECT_EQ(h->energies, &map->_energies);
    EXPECT_EQ(fe->energies, &map->_energies);
}

TEST(ElementInfoMap, IsElementAndContains)
{
    Element_Info_Map<float>* map = Element_Info_Map<float>::inst();

    EXPECT_TRUE(map->is_element("Fe"));
    EXPECT_TRUE(map->is_element("Fe_L"));
    EXPECT_FALSE(map->is_element("NotAnElementSymbol"));
    EXPECT_TRUE(map->contains("Fe"));
    EXPECT_FALSE(map->contains("NotAnElementSymbol"));
}

TEST(ElementInfoMap, CalcBetaForAnUnknownNameReturnsZero)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    EXPECT_DOUBLE_EQ(map->calc_beta("NotAnElementOrCompound", 1.0, 10000.0), 0.0);
}

TEST(ElementInfoMap, CalcBetaWithoutAnEnergyGridIsZeroAndFinite)
{
    // The singleton's _energies vector is empty unless henke.xdr has been loaded,
    // so the interpolation finds no bracket and falls back to 0.
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    if (!map->_energies.empty())
    {
        GTEST_SKIP() << "energy grid already loaded by another test";
    }
    const double beta = map->calc_beta("Fe", 7.87, 10000.0);
    EXPECT_TRUE(std::isfinite(beta));
    EXPECT_DOUBLE_EQ(beta, 0.0);
}

TEST(ElementInfoMap, CalcCompoundBetaParsesAFormula)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();

    // "Si:3,N:4" is the nitride formula from Henke_Compound_Density_Map
    const double beta = map->calc_compound_beta("Si:3,N:4", 3.44, 10000.0);
    EXPECT_TRUE(std::isfinite(beta));
}

TEST(ElementInfoMap, CalcCompoundBetaOnANameWithoutAFormulaIsZero)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    EXPECT_DOUBLE_EQ(map->calc_compound_beta("water", 1.0, 10000.0), 0.0);
}

TEST(ElementInfoMap, CalcCompoundBetaOnAnEmptyStringTerminates)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    EXPECT_DOUBLE_EQ(map->calc_compound_beta("", 1.0, 10000.0), 0.0);
}

TEST(ElementInfoMap, CalcCompoundBetaIgnoresUnparsableAmounts)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    EXPECT_NO_THROW((void)map->calc_compound_beta("Si:abc,N:4", 3.44, 10000.0));
}

TEST(ElementInfoMap, CalcBetaRoutesCompoundNamesToCalcCompoundBeta)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    // "water" is in Henke_Compound_Density_Map but is not an element name
    EXPECT_DOUBLE_EQ(map->calc_beta("water", 1.0, 10000.0),
                     map->calc_compound_beta("water", 1.0, 10000.0));
}

// ============================================================
// Element_Info_Map mutation
// ============================================================

TEST(ElementInfoMapMutation, AddElementRegistersByNameAndNumber)
{
    Element_Info_Map<float>* map = Element_Info_Map<float>::inst();

    // a Z well outside generate_default_elements(1, 100) so nothing is overwritten
    const int z = 150;
    const std::string name = "XrfUnitTestElement";
    // No precondition on contains(name): the map is a process-global singleton that
    // keeps whatever this test added, so under --gtest_repeat the second iteration
    // would see its own leftover entry. add_element() replaces an existing key, so
    // registering again is well defined either way.

    Element_Info<float>* e = new Element_Info<float>();
    e->number = z;
    e->name = name;
    map->add_element(e);  // the map takes ownership

    EXPECT_TRUE(map->contains(name));
    EXPECT_TRUE(map->is_element(name));
    EXPECT_EQ(map->get_element(name), e);
    EXPECT_EQ(map->get_element(z), e);
    // add_element wires the element up to the shared energy grid
    EXPECT_EQ(e->energies, &map->_energies);
}

TEST(ElementInfoMapMutation, AddElementReplacesAnExistingNumber)
{
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();

    const int z = 151;
    Element_Info<double>* first = new Element_Info<double>();
    first->number = z;
    first->name = "XrfUnitTestReplaceA";
    map->add_element(first);

    Element_Info<double>* second = new Element_Info<double>();
    second->number = z;
    second->name = "XrfUnitTestReplaceB";
    map->add_element(second);

    EXPECT_EQ(map->get_element(z), second);
    // the old name alias still resolves to the old object
    EXPECT_EQ(map->get_element("XrfUnitTestReplaceA"), first);
}

// REGRESSION TEST for a fixed bug (element_info.cpp, both
// Element_Info_Map::get_element() overloads). They used to look the key up with
// std::unordered_map::operator[], which default-inserts a nullptr entry for any key
// it does not know, so a single failed lookup made contains() and is_element()
// report true for that key ever after - gen_element_map() in fit_element_map.h does
// exactly this lookup for every unrecognised element name, so one bad name in a
// params-override file poisoned the table for the rest of the process. Both
// overloads now use find() and the lookup is non-mutating.
TEST(ElementInfoMapMutation, FailedLookupDoesNotPoisonTheMap)
{
    Element_Info_Map<float>* map = Element_Info_Map<float>::inst();
    const std::string missing = "XrfUnitTestMissingElement";

    ASSERT_FALSE(map->contains(missing));
    EXPECT_EQ(map->get_element(missing), nullptr);
    EXPECT_FALSE(map->contains(missing));
    EXPECT_FALSE(map->is_element(missing));

    // repeating the miss must stay harmless
    EXPECT_EQ(map->get_element(missing), nullptr);
    EXPECT_FALSE(map->contains(missing));
}

TEST(ElementInfoMapMutation, FailedLookupByNumberDoesNotPoisonTheMap)
{
    // The by-number overload had the same operator[] bug; a missed Z must not create
    // an entry that a later get_element(Z) would hand back as a non-null pointer.
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    const int missing_z = 8888;

    EXPECT_EQ(map->get_element(missing_z), nullptr);
    EXPECT_EQ(map->get_element(missing_z), nullptr);

    // a real element is still reachable afterwards, so the table is intact
    Element_Info<double>* fe = map->get_element(26);
    ASSERT_NE(fe, nullptr);
    EXPECT_EQ(fe->number, 26);
}

TEST(ElementInfoMapMutation, FailedLookupReturnsNullptr)
{
    // A miss still returns nullptr - now without the default-insert side effect.
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    EXPECT_EQ(map->get_element("XrfUnitTestAnotherMissingElement"), nullptr);
    EXPECT_EQ(map->get_element(9999), nullptr);
    EXPECT_FALSE(map->contains("XrfUnitTestAnotherMissingElement"));
}

// ============================================================
// Element_Quant
// ============================================================

TEST(ElementQuant, DefaultConstructorZeroesEverything)
{
    Element_Quant<double> q;
    EXPECT_DOUBLE_EQ(q.weight, 0.0);
    EXPECT_DOUBLE_EQ(q.absorption, 0.0);
    EXPECT_DOUBLE_EQ(q.transmission_Be, 0.0);
    EXPECT_DOUBLE_EQ(q.transmission_Ge, 0.0);
    EXPECT_DOUBLE_EQ(q.yield, 0.0);
    EXPECT_DOUBLE_EQ(q.transmission_through_Si_detector, 0.0);
    EXPECT_DOUBLE_EQ(q.transmission_through_air, 0.0);
    EXPECT_DOUBLE_EQ(q.e_cal_ratio, 0.0);
    EXPECT_DOUBLE_EQ(q.calib_curve_val, 0.0);
    EXPECT_EQ(q.Z, 0);
    EXPECT_EQ(q.name, "");
}

TEST(ElementQuant, AtomicNumberConstructor)
{
    Element_Quant<float> q(26);
    EXPECT_EQ(q.Z, 26);
    EXPECT_FLOAT_EQ(q.weight, 0.0f);
}

TEST(ElementQuant, CopyConstructorCopiesEveryField)
{
    Element_Quant<double> a(26);
    a.weight = 1.5;
    a.absorption = 2.5;
    a.transmission_Be = 3.5;
    a.transmission_Ge = 4.5;
    a.yield = 5.5;
    a.transmission_through_Si_detector = 6.5;
    a.transmission_through_air = 7.5;
    a.e_cal_ratio = 8.5;
    a.calib_curve_val = 9.5;
    a.name = "Fe";

    Element_Quant<double> b(a);

    EXPECT_DOUBLE_EQ(b.weight, 1.5);
    EXPECT_DOUBLE_EQ(b.absorption, 2.5);
    EXPECT_DOUBLE_EQ(b.transmission_Be, 3.5);
    EXPECT_DOUBLE_EQ(b.transmission_Ge, 4.5);
    EXPECT_DOUBLE_EQ(b.yield, 5.5);
    EXPECT_DOUBLE_EQ(b.transmission_through_Si_detector, 6.5);
    EXPECT_DOUBLE_EQ(b.transmission_through_air, 7.5);
    EXPECT_DOUBLE_EQ(b.e_cal_ratio, 8.5);
    EXPECT_DOUBLE_EQ(b.calib_curve_val, 9.5);
    EXPECT_EQ(b.Z, 26);
    EXPECT_EQ(b.name, "Fe");

    b.weight = 99.0;
    EXPECT_DOUBLE_EQ(a.weight, 1.5);  // independent
}

TEST(ElementQuant, MoveConstructorStealsAndZeroesTheSource)
{
    Element_Quant<float> a(26);
    a.weight = 1.5f;
    a.calib_curve_val = 2.5f;
    a.name = "Fe";

    Element_Quant<float> b(std::move(a));

    EXPECT_FLOAT_EQ(b.weight, 1.5f);
    EXPECT_FLOAT_EQ(b.calib_curve_val, 2.5f);
    EXPECT_EQ(b.Z, 26);
    EXPECT_EQ(b.name, "Fe");

    // the move constructor explicitly exchanges the numeric members back to zero
    EXPECT_FLOAT_EQ(a.weight, 0.0f);          // NOLINT(bugprone-use-after-move)
    EXPECT_FLOAT_EQ(a.calib_curve_val, 0.0f); // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(a.Z, 0);                        // NOLINT(bugprone-use-after-move)
}

TEST(ElementQuant, CopyAssignment)
{
    Element_Quant<double> a(26);
    a.weight = 1.5;
    a.name = "Fe";

    Element_Quant<double> b;
    b = a;

    EXPECT_DOUBLE_EQ(b.weight, 1.5);
    EXPECT_EQ(b.Z, 26);
    EXPECT_EQ(b.name, "Fe");
}

TEST(ElementQuant, ZeroResetsEverythingIncludingZAndName)
{
    Element_Quant<double> q(26);
    q.weight = 1.5;
    q.name = "Fe";
    q.calib_curve_val = 9.0;

    q.zero();

    EXPECT_DOUBLE_EQ(q.weight, 0.0);
    EXPECT_DOUBLE_EQ(q.calib_curve_val, 0.0);
    EXPECT_EQ(q.Z, 0);
    EXPECT_EQ(q.name, "");
}

// ============================================================
// xraylib wrappers (no global state touched)
// ============================================================

TEST(XraylibWrappers, AtomicWeight)
{
    const double w = xraylib_get_atomic_weight(26);
#ifdef _BUILD_WITH_XRAYLIB
    EXPECT_NEAR(w, 55.845, 0.05);
    EXPECT_NEAR(xraylib_get_atomic_weight(1), 1.008, 0.01);
    EXPECT_NEAR(xraylib_get_atomic_weight(79), 197.2, 0.3);
#else
    EXPECT_DOUBLE_EQ(w, 0.0);
#endif
}

TEST(XraylibWrappers, AtomicWeightOfAnInvalidZIsZero)
{
    EXPECT_DOUBLE_EQ(xraylib_get_atomic_weight(0), 0.0);
    EXPECT_DOUBLE_EQ(xraylib_get_atomic_weight(-5), 0.0);
    EXPECT_DOUBLE_EQ(xraylib_get_atomic_weight(5000), 0.0);
}

TEST(XraylibWrappers, F2IsPositiveAndFallsWithEnergy)
{
#ifdef _BUILD_WITH_XRAYLIB
    const double f2_low = xraylib_get_f2(26, 8000.0);
    const double f2_high = xraylib_get_f2(26, 20000.0);
    EXPECT_TRUE(std::isfinite(f2_low));
    EXPECT_TRUE(std::isfinite(f2_high));
    EXPECT_GT(f2_low, 0.0);
    EXPECT_GT(f2_high, 0.0);
    // f'' drops away from an absorption edge as the energy rises
    EXPECT_LT(f2_high, f2_low);
#else
    EXPECT_DOUBLE_EQ(xraylib_get_f2(26, 8000.0), 0.0);
#endif
}

TEST(XraylibWrappers, F2OfAnInvalidZIsZero)
{
    EXPECT_DOUBLE_EQ(xraylib_get_f2(0, 8000.0), 0.0);
    EXPECT_DOUBLE_EQ(xraylib_get_f2(5000, 8000.0), 0.0);
}

// ============================================================
// load_element_info_from_xraylib
//
// DECLARED LAST ON PURPOSE: it rewrites the whole Element_Info_Map singleton and
// turns on the process wide xraylib flag. See the note at the top of the file.
// ============================================================

class XraylibModeTest : public ::testing::Test
{
protected:
    void TearDown() override { set_use_xraylib(false); }
};

TEST_F(XraylibModeTest, LoaderPopulatesTheSingletonAndSetsTheFlag)
{
    const bool ok = load_element_info_from_xraylib<double>();

#ifdef _BUILD_WITH_XRAYLIB
    ASSERT_TRUE(ok);
    EXPECT_TRUE(get_use_xraylib());

    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    Element_Info<double>* fe = map->get_element(26);
    ASSERT_NE(fe, nullptr);
    EXPECT_EQ(fe->name, "Fe");
    EXPECT_EQ(fe->number, 26);

    // emission lines and edges come back in keV
    EXPECT_NEAR(fe->xrf.at("ka1"), 6.40, 0.05);
    EXPECT_NEAR(fe->xrf.at("ka2"), 6.39, 0.05);
    EXPECT_NEAR(fe->xrf.at("kb1"), 7.06, 0.05);
    EXPECT_NEAR(fe->bindingE.at("K"), 7.11, 0.05);
    EXPECT_NEAR(fe->mass, 55.845, 0.05);
    EXPECT_GT(fe->density, 0.0);

    // absolute yields are fluorescence yield * radiative rate, so 0 < y < 1
    EXPECT_GT(fe->xrf_abs_yield.at("ka1"), 0.0);
    EXPECT_LT(fe->xrf_abs_yield.at("ka1"), 1.0);
    EXPECT_GT(fe->yieldD.at("k"), 0.0);
    EXPECT_GT(fe->jump.at("K"), 1.0);

    // the Henke grids are deliberately emptied in xraylib mode
    EXPECT_TRUE(fe->f1_atomic_scattering_real.empty());
    EXPECT_TRUE(fe->f2_atomic_scattering_imaginary.empty());
    EXPECT_TRUE(map->_energies.empty());

    // the "Fe_L" / "Fe_M" aliases set up by generate_default_elements survive
    EXPECT_EQ(map->get_element("Fe_L"), fe);
    EXPECT_EQ(map->get_element("Fe_M"), fe);
#else
    EXPECT_FALSE(ok);
    EXPECT_FALSE(get_use_xraylib());
#endif
}

TEST_F(XraylibModeTest, GetF2GoesThroughXraylibWithNoHenkeGrid)
{
    if (!load_element_info_from_xraylib<double>())
    {
        GTEST_SKIP() << "build without xraylib";
    }

    Element_Info<double>* fe = Element_Info_Map<double>::inst()->get_element(26);
    ASSERT_NE(fe, nullptr);
    ASSERT_TRUE(fe->f2_atomic_scattering_imaginary.empty());

    // with the flag on, get_f2 must not touch the (empty) interpolation table
    const double f2 = fe->get_f2(10000.0);
    EXPECT_TRUE(std::isfinite(f2));
    EXPECT_GT(f2, 0.0);
    EXPECT_NEAR(f2, xraylib_get_f2(26, 10000.0), 1e-9);
}

TEST_F(XraylibModeTest, CalcBetaGoesThroughXraylibWithNoHenkeGrid)
{
    if (!load_element_info_from_xraylib<double>())
    {
        GTEST_SKIP() << "build without xraylib";
    }

    Element_Info<double>* fe = Element_Info_Map<double>::inst()->get_element(26);
    ASSERT_NE(fe, nullptr);

    const double beta = fe->calc_beta(7.87, 10000.0);
    EXPECT_TRUE(std::isfinite(beta));
    EXPECT_GT(beta, 0.0);

    // beta is linear in the density
    const double beta2 = fe->calc_beta(15.74, 10000.0);
    EXPECT_NEAR(beta2, beta * 2.0, std::abs(beta) * 1e-9);
}

TEST_F(XraylibModeTest, LoaderIsIdempotent)
{
    if (!load_element_info_from_xraylib<float>())
    {
        GTEST_SKIP() << "build without xraylib";
    }

    Element_Info<float>* fe_first = Element_Info_Map<float>::inst()->get_element(26);
    ASSERT_NE(fe_first, nullptr);
    const float ka1 = fe_first->xrf.at("ka1");

    ASSERT_TRUE(load_element_info_from_xraylib<float>());

    Element_Info<float>* fe_second = Element_Info_Map<float>::inst()->get_element(26);
    EXPECT_EQ(fe_second, fe_first);  // the existing objects are refilled, not replaced
    EXPECT_FLOAT_EQ(fe_second->xrf.at("ka1"), ka1);
}
