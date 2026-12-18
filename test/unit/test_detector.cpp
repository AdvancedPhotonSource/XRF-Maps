// Unit tests for data_struct::Detector (src/data_struct/detector.h / .cpp) and the
// two structs it aggregates: data_struct::Params_Override (params_override.h) and
// data_struct::Scan_Info / Scaler_Map (scan_info.h).
//
// Covers:
//   - construction defaults, number(), move construction / move assignment
//   - append_element(): K / L / M shells, unknown element, unknown quant scaler,
//     the "keep the larger weight" rule, and the aliasing of the K/L/M_element_quants
//     pointer tables onto fitting_quant_map
//   - update_element_quants() / avg_element_quants() / update_calibration_curve()
//   - generate_avg_quantification_scalers()
//   - update_from_fit_parameters()
//   - Params_Override defaults, both constructors, get_custom_factor()
//   - Scan_Info scaler map helpers
//
// Self-contained: the element table is the one the Element_Info_Map singleton
// generates for itself, with x-ray properties filled in by the fixture where a test
// needs them and cleared again in TearDown. No files, no reference data.

#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "core/defines.h"
#include "data_struct/detector.h"
#include "data_struct/params_override.h"
#include "data_struct/scan_info.h"
#include "quantification/models/quantification_model.h"

using namespace data_struct;
using namespace quantification::models;

namespace
{

/// One element's x-ray property tables, saved so the singleton can be put back.
struct Saved_Element_Tables
{
    Element_Info<double>* element = nullptr;
    std::unordered_map<std::string, double> xrf;
    std::unordered_map<std::string, double> xrf_abs_yield;
    std::unordered_map<std::string, double> yieldD;
    std::unordered_map<std::string, double> bindingE;
    std::unordered_map<std::string, double> jump;
};

/// Gives every element in the singleton a complete, made-up set of x-ray properties
/// so the quantification model produces something non-degenerate for each of them.
/// Returns what was overwritten so TearDown can restore it.
std::vector<Saved_Element_Tables> populate_all_element_xray_tables()
{
    std::vector<Saved_Element_Tables> touched;
    Element_Info_Map<double>* map = Element_Info_Map<double>::inst();
    for (int z = 1; z <= CALIBRATION_CURVE_SIZE; z++)
    {
        Element_Info<double>* e = map->get_element(z);
        if (e == nullptr)
        {
            continue;
        }
        touched.push_back(Saved_Element_Tables{e, e->xrf, e->xrf_abs_yield,
                                               e->yieldD, e->bindingE, e->jump});
        e->xrf["ka1"] = 1.0 + 0.01 * z;
        e->xrf["la1"] = 0.5 + 0.01 * z;
        e->xrf["ma1"] = 0.1 + 0.01 * z;
        e->yieldD["k"] = 0.3;
        e->xrf_abs_yield["la1"] = 0.2;
        e->xrf_abs_yield["ma1"] = 0.1;
        e->bindingE["K"] = 1.0;
        e->bindingE["L1"] = 0.9;
        e->bindingE["L2"] = 0.8;
        e->bindingE["L3"] = 0.7;
        e->jump["K"] = 2.0;
        e->jump["L1"] = 1.2;
        e->jump["L2"] = 1.3;
        e->jump["L3"] = 3.0;
        e->jump["M1"] = 1.1;
        e->jump["M2"] = 1.2;
        e->jump["M3"] = 1.3;
        e->jump["M4"] = 1.4;
        e->jump["M5"] = 5.0;
    }
    return touched;
}

void restore_element_xray_tables(std::vector<Saved_Element_Tables>& touched)
{
    for (auto& s : touched)
    {
        s.element->xrf = s.xrf;
        s.element->xrf_abs_yield = s.xrf_abs_yield;
        s.element->yieldD = s.yieldD;
        s.element->bindingE = s.bindingE;
        s.element->jump = s.jump;
    }
    touched.clear();
}

} // namespace

// ============================================================
// Construction / identity / move
// ============================================================

TEST(DetectorCtor, DefaultsAreTheDocumentedStartingPoint)
{
    Detector<double> d(0);
    EXPECT_DOUBLE_EQ(d.beryllium_window_thickness, 0.0);
    EXPECT_DOUBLE_EQ(d.germanium_dead_layer, 0.0);
    EXPECT_DOUBLE_EQ(d.detector_chip_thickness, 0.0);
    EXPECT_DOUBLE_EQ(d.incident_energy, 10.0);
    EXPECT_DOUBLE_EQ(d.airpath, 0.0);
    EXPECT_EQ(d.number(), 0u);

    ASSERT_NE(d.detector_element, nullptr);
    EXPECT_EQ(d.detector_element->name, "Si");
    EXPECT_EQ(d.detector_element->number, 14);

    EXPECT_EQ(d.model, nullptr);
    EXPECT_TRUE(d.fit_routines.empty());
    EXPECT_TRUE(d.quantification_standards.empty());
    EXPECT_TRUE(d.fitting_quant_map.empty());
    EXPECT_TRUE(d.K_element_quants.empty());
    EXPECT_TRUE(d.L_element_quants.empty());
    EXPECT_TRUE(d.M_element_quants.empty());
    EXPECT_TRUE(d.avg_quantification_scaler_map.empty());
}

TEST(DetectorCtor, NumberIsStoredVerbatim)
{
    Detector<double> a(3);
    EXPECT_EQ(a.number(), 3u);
    Detector<double> b(7);
    EXPECT_EQ(b.number(), 7u);
}

TEST(DetectorCtor, DefaultNumberIsTheUnsignedWrapOfMinusOne)
{
    // Detector(unsigned int detector_num = -1) -- the sentinel for "not set".
    Detector<double> d;
    EXPECT_EQ(d.number(), (unsigned int)-1);
}

TEST(DetectorCtor, FloatSpecialisation)
{
    Detector<float> d(1);
    EXPECT_FLOAT_EQ(d.incident_energy, 10.0f);
    ASSERT_NE(d.detector_element, nullptr);
    EXPECT_EQ(d.detector_element->name, "Si");
}

TEST(DetectorMove, MoveConstructionCarriesStateOver)
{
    Detector<double> src(5);
    src.incident_energy = 12.5;
    src.airpath = 1000.0;
    src.quantification_standards["std0"].sr_current = 42.0;
    src.avg_quantification_scaler_map[STR_US_IC] = 3.0;

    Detector<double> dst(std::move(src));

    EXPECT_EQ(dst.number(), 5u);
    EXPECT_DOUBLE_EQ(dst.incident_energy, 12.5);
    EXPECT_DOUBLE_EQ(dst.airpath, 1000.0);
    ASSERT_TRUE(dst.quantification_standards.contains("std0"));
    EXPECT_DOUBLE_EQ(dst.quantification_standards.at("std0").sr_current, 42.0);
    EXPECT_DOUBLE_EQ(dst.avg_quantification_scaler_map.at(STR_US_IC), 3.0);
}

TEST(DetectorMove, MoveAssignmentCarriesStateOver)
{
    Detector<double> src(9);
    src.beryllium_window_thickness = 24000.0;
    src.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.5);

    Detector<double> dst(0);
    dst = std::move(src);

    EXPECT_EQ(dst.number(), 9u);
    EXPECT_DOUBLE_EQ(dst.beryllium_window_thickness, 24000.0);
    ASSERT_TRUE(dst.fitting_quant_map.contains(Fitting_Routines::ROI));
    EXPECT_DOUBLE_EQ(dst.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[25]
                         .weight,
                     1.5);
}

TEST(DetectorMove, IsMoveOnly)
{
    static_assert(!std::is_copy_constructible<Detector<double>>::value,
                  "Detector must stay move-only");
    static_assert(!std::is_copy_assignable<Detector<double>>::value,
                  "Detector must stay move-only");
    static_assert(std::is_move_constructible<Detector<double>>::value, "");
    static_assert(std::is_move_assignable<Detector<double>>::value, "");
    SUCCEED();
}

// ============================================================
// append_element
// ============================================================

TEST(DetectorAppendElement, CreatesTheFittingQuantStructOnFirstUse)
{
    Detector<double> d(0);
    EXPECT_FALSE(d.fitting_quant_map.contains(Fitting_Routines::ROI));

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);

    ASSERT_TRUE(d.fitting_quant_map.contains(Fitting_Routines::ROI));
    const auto& fq = d.fitting_quant_map.at(Fitting_Routines::ROI);
    EXPECT_EQ(fq.quant_scaler_map.size(), 4u);
    EXPECT_TRUE(fq.quant_scaler_map.contains(STR_SR_CURRENT));
    EXPECT_TRUE(fq.quant_scaler_map.contains(STR_DS_IC));
}

TEST(DetectorAppendElement, KShellWeightLandsInEveryScalerAtZMinusOne)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.25);

    const auto& fq = d.fitting_quant_map.at(Fitting_Routines::ROI);
    for (const auto& scaler : {STR_SR_CURRENT, STR_US_IC, STR_US_FM, STR_DS_IC})
    {
        const auto& k = fq.quant_scaler_map.at(scaler).curve_quant_map.at(Electron_Shell::K_SHELL);
        EXPECT_DOUBLE_EQ(k[25].weight, 2.25) << "scaler " << scaler;   // Fe is Z 26
        EXPECT_DOUBLE_EQ(k[24].weight, 0.0);
    }
    // only the K shell is touched for a plain element name
    EXPECT_DOUBLE_EQ(fq.quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::L_SHELL)[25].weight, 0.0);
}

TEST(DetectorAppendElement, KShellRegistersThePointerUnderTheRequestedScaler)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.25);

    ASSERT_TRUE(d.K_element_quants.contains(Fitting_Routines::ROI));
    ASSERT_TRUE(d.K_element_quants.at(Fitting_Routines::ROI).contains(STR_US_IC));
    ASSERT_TRUE(d.K_element_quants.at(Fitting_Routines::ROI).at(STR_US_IC).contains("Fe"));

    Element_Quant<double>* p = d.K_element_quants.at(Fitting_Routines::ROI).at(STR_US_IC).at("Fe");
    ASSERT_NE(p, nullptr);
    // the pointer must alias the entry inside fitting_quant_map, not a copy
    EXPECT_EQ(p, &(d.fitting_quant_map.at(Fitting_Routines::ROI)
                       .quant_scaler_map.at(STR_US_IC)
                       .curve_quant_map.at(Electron_Shell::K_SHELL)[25]));
    EXPECT_DOUBLE_EQ(p->weight, 2.25);
    EXPECT_EQ(p->Z, 26);

    p->e_cal_ratio = 11.0;
    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[25].e_cal_ratio,
                     11.0);

    EXPECT_TRUE(d.L_element_quants.empty());
    EXPECT_TRUE(d.M_element_quants.empty());
}

TEST(DetectorAppendElement, LShellSuffixRoutesToTheLTable)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::NNLS, STR_DS_IC, "Pb_L", 4.0);

    ASSERT_TRUE(d.L_element_quants.contains(Fitting_Routines::NNLS));
    ASSERT_TRUE(d.L_element_quants.at(Fitting_Routines::NNLS).at(STR_DS_IC).contains("Pb_L"));
    Element_Quant<double>* p = d.L_element_quants.at(Fitting_Routines::NNLS).at(STR_DS_IC).at("Pb_L");
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->Z, 82);   // Pb
    EXPECT_DOUBLE_EQ(p->weight, 4.0);

    const auto& fq = d.fitting_quant_map.at(Fitting_Routines::NNLS);
    EXPECT_DOUBLE_EQ(fq.quant_scaler_map.at(STR_DS_IC)
                         .curve_quant_map.at(Electron_Shell::L_SHELL)[81].weight, 4.0);
    EXPECT_DOUBLE_EQ(fq.quant_scaler_map.at(STR_DS_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[81].weight, 0.0);
    EXPECT_TRUE(d.K_element_quants.empty());
}

TEST(DetectorAppendElement, MShellSuffixRoutesToTheMTable)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_SR_CURRENT, "U_M", 0.5);

    ASSERT_TRUE(d.M_element_quants.contains(Fitting_Routines::ROI));
    Element_Quant<double>* p =
        d.M_element_quants.at(Fitting_Routines::ROI).at(STR_SR_CURRENT).at("U_M");
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->Z, 92);   // U
    EXPECT_DOUBLE_EQ(p->weight, 0.5);
    EXPECT_TRUE(d.K_element_quants.empty());
    EXPECT_TRUE(d.L_element_quants.empty());
}

TEST(DetectorAppendElement, UnknownElementIsIgnored)
{
    Detector<double> d(0);
    EXPECT_NO_THROW(d.append_element(Fitting_Routines::ROI, STR_US_IC, "Zzz", 1.0));

    // the struct is still created, but no weight and no pointer are recorded
    ASSERT_TRUE(d.fitting_quant_map.contains(Fitting_Routines::ROI));
    EXPECT_TRUE(d.K_element_quants.empty());
    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    for (const auto& q : k)
    {
        EXPECT_DOUBLE_EQ(q.weight, 0.0);
    }
}

TEST(DetectorAppendElement, UnknownQuantScalerStillUpdatesTheWeight)
{
    // The weight goes to every scaler the struct knows about; only the pointer
    // registration is skipped for a scaler name that does not exist.
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, "NOT_A_SCALER", "Fe", 3.0);

    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[25].weight,
                     3.0);
    EXPECT_TRUE(d.K_element_quants.empty());
}

TEST(DetectorAppendElement, SwappedScalerAndNameArgumentsMatchNothing)
{
    // Documented foot-gun on the signature: (quant_scaler, name) are both strings.
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, "Fe", STR_US_IC, 3.0);
    EXPECT_TRUE(d.K_element_quants.empty());
    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    for (const auto& q : k)
    {
        EXPECT_DOUBLE_EQ(q.weight, 0.0);
    }
}

TEST(DetectorAppendElement, KeepsTheLargerWeightAcrossStandards)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 5.0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    EXPECT_DOUBLE_EQ(d.K_element_quants.at(Fitting_Routines::ROI).at(STR_US_IC).at("Fe")->weight,
                     5.0);

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 8.0);
    EXPECT_DOUBLE_EQ(d.K_element_quants.at(Fitting_Routines::ROI).at(STR_US_IC).at("Fe")->weight,
                     8.0);
}

TEST(DetectorAppendElement, SeveralScalersAndRoutinesCoexist)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    d.append_element(Fitting_Routines::ROI, STR_DS_IC, "Fe", 1.0);
    d.append_element(Fitting_Routines::NNLS, STR_US_IC, "Cu", 2.0);

    EXPECT_EQ(d.fitting_quant_map.size(), 2u);
    EXPECT_EQ(d.K_element_quants.at(Fitting_Routines::ROI).size(), 2u);
    EXPECT_EQ(d.K_element_quants.at(Fitting_Routines::NNLS).size(), 1u);
    EXPECT_TRUE(d.K_element_quants.at(Fitting_Routines::NNLS).at(STR_US_IC).contains("Cu"));
    EXPECT_FALSE(d.K_element_quants.at(Fitting_Routines::NNLS).at(STR_US_IC).contains("Fe"));
}

TEST(DetectorAppendElement, PointersStayValidAfterAnotherRoutineIsAdded)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    Element_Quant<double>* before =
        d.K_element_quants.at(Fitting_Routines::ROI).at(STR_US_IC).at("Fe");

    for (auto routine : {Fitting_Routines::NNLS, Fitting_Routines::SVD,
                         Fitting_Routines::GAUSS_MATRIX, Fitting_Routines::GAUSS_TAILS})
    {
        d.append_element(routine, STR_US_IC, "Cu", 1.0);
    }

    EXPECT_EQ(d.K_element_quants.at(Fitting_Routines::ROI).at(STR_US_IC).at("Fe"), before);
    EXPECT_EQ(before, &(d.fitting_quant_map.at(Fitting_Routines::ROI)
                            .quant_scaler_map.at(STR_US_IC)
                            .curve_quant_map.at(Electron_Shell::K_SHELL)[25]));
}

TEST(DetectorAppendElement, HydrogenAtTheBottomOfTheRange)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "H", 1.0);
    Element_Quant<double>* p = d.K_element_quants.at(Fitting_Routines::ROI).at(STR_US_IC).at("H");
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->Z, 1);
}

// ============================================================
// generate_avg_quantification_scalers
// ============================================================

TEST(DetectorAvgScalers, NoStandardsFallsBackToTheHardcodedDefaults)
{
    Detector<double> d(0);
    d.generate_avg_quantification_scalers();

    ASSERT_EQ(d.avg_quantification_scaler_map.size(), 4u);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_SR_CURRENT), 100.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_IC), 1.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_FM), 1.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_DS_IC), 1.0);
}

TEST(DetectorAvgScalers, SingleStandardIsPassedThrough)
{
    Detector<double> d(0);
    auto& s = d.quantification_standards["a"];
    s.sr_current = 102.0;
    s.US_IC = 2.0;
    s.US_FM = 3.0;
    s.DS_IC = 4.0;

    d.generate_avg_quantification_scalers();

    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_SR_CURRENT), 102.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_IC), 2.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_FM), 3.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_DS_IC), 4.0);
}

TEST(DetectorAvgScalers, TwoStandardsAreAveraged)
{
    Detector<double> d(0);
    auto& a = d.quantification_standards["a"];
    a.sr_current = 100.0; a.US_IC = 2.0; a.US_FM = 4.0; a.DS_IC = 8.0;
    auto& b = d.quantification_standards["b"];
    b.sr_current = 200.0; b.US_IC = 4.0; b.US_FM = 8.0; b.DS_IC = 16.0;

    d.generate_avg_quantification_scalers();

    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_SR_CURRENT), 150.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_IC), 3.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_FM), 6.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_DS_IC), 12.0);
}

TEST(DetectorAvgScalers, ZeroValuesAreExcludedFromTheirAverage)
{
    Detector<double> d(0);
    auto& a = d.quantification_standards["a"];
    a.sr_current = 100.0; a.US_IC = 2.0; a.US_FM = 4.0; a.DS_IC = 8.0;
    auto& b = d.quantification_standards["b"];
    b.sr_current = 300.0; b.US_IC = 0.0; b.US_FM = 8.0; b.DS_IC = 16.0;

    d.generate_avg_quantification_scalers();

    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_SR_CURRENT), 200.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_IC), 2.0);  // only "a" counted
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_FM), 6.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_DS_IC), 12.0);
}

TEST(DetectorAvgScalers, NegativeValuesAreTreatedAsMissing)
{
    Detector<double> d(0);
    auto& a = d.quantification_standards["a"];
    a.sr_current = -5.0; a.US_IC = -1.0; a.US_FM = -1.0; a.DS_IC = -1.0;

    d.generate_avg_quantification_scalers();

    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_SR_CURRENT), 100.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_IC), 1.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_FM), 1.0);
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_DS_IC), 1.0);
}

TEST(DetectorAvgScalers, RerunOverwritesThePreviousAverages)
{
    Detector<double> d(0);
    d.quantification_standards["a"].US_IC = 2.0;
    d.generate_avg_quantification_scalers();
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_IC), 2.0);

    d.quantification_standards["a"].US_IC = 10.0;
    d.generate_avg_quantification_scalers();
    EXPECT_DOUBLE_EQ(d.avg_quantification_scaler_map.at(STR_US_IC), 10.0);
}

// ============================================================
// update_from_fit_parameters
// ============================================================

TEST(DetectorUpdateFromFitParams, DefaultOverrideDictAppliesTheApsDefaults)
{
    Detector<double> d(0);
    // Params_Override's own defaults: Si, 24 um Be, 350 um chip, 0 Ge, 0 airpath.
    d.update_from_fit_parameters();

    ASSERT_NE(d.detector_element, nullptr);
    EXPECT_EQ(d.detector_element->name, "Si");
    EXPECT_DOUBLE_EQ(d.beryllium_window_thickness, 24000.0);
    EXPECT_DOUBLE_EQ(d.detector_chip_thickness, 350000.0);
    EXPECT_DOUBLE_EQ(d.germanium_dead_layer, 0.0);
    EXPECT_DOUBLE_EQ(d.airpath, 0.0);
    EXPECT_DOUBLE_EQ(d.incident_energy, 10.0);  // untouched without COHERENT_SCT_ENERGY
}

TEST(DetectorUpdateFromFitParams, ThicknessesAreConvertedFromMicronsToNanometres)
{
    Detector<double> d(0);
    d.fit_params_override_dict.be_window_thickness = "12.5";
    d.fit_params_override_dict.ge_dead_layer = "0.75";
    d.fit_params_override_dict.det_chip_thickness = "500";
    d.fit_params_override_dict.airpath = "2.5";

    d.update_from_fit_parameters();

    EXPECT_DOUBLE_EQ(d.beryllium_window_thickness, 12500.0);
    EXPECT_DOUBLE_EQ(d.germanium_dead_layer, 750.0);
    EXPECT_DOUBLE_EQ(d.detector_chip_thickness, 500000.0);
    EXPECT_DOUBLE_EQ(d.airpath, 2500.0);
}

TEST(DetectorUpdateFromFitParams, EmptyStringsLeaveTheCurrentValueAlone)
{
    Detector<double> d(0);
    d.beryllium_window_thickness = 111.0;
    d.germanium_dead_layer = 222.0;
    d.detector_chip_thickness = 333.0;
    d.airpath = 444.0;

    d.fit_params_override_dict.be_window_thickness = "";
    d.fit_params_override_dict.ge_dead_layer = "";
    d.fit_params_override_dict.det_chip_thickness = "";
    d.fit_params_override_dict.airpath = "";

    d.update_from_fit_parameters();

    EXPECT_DOUBLE_EQ(d.beryllium_window_thickness, 111.0);
    EXPECT_DOUBLE_EQ(d.germanium_dead_layer, 222.0);
    EXPECT_DOUBLE_EQ(d.detector_chip_thickness, 333.0);
    EXPECT_DOUBLE_EQ(d.airpath, 444.0);
}

TEST(DetectorUpdateFromFitParams, DetectorElementCanBeSwitchedToGe)
{
    Detector<double> d(0);
    d.fit_params_override_dict.detector_element = "Ge";
    d.update_from_fit_parameters();

    ASSERT_NE(d.detector_element, nullptr);
    EXPECT_EQ(d.detector_element->name, "Ge");
    EXPECT_EQ(d.detector_element->number, 32);
}

TEST(DetectorUpdateFromFitParams, UnknownDetectorElementIsRejectedAndTheOldOneKept)
{
    Detector<double> d(0);
    Element_Info<double>* before = d.detector_element;
    d.fit_params_override_dict.detector_element = "Unobtainium";
    d.update_from_fit_parameters();
    EXPECT_EQ(d.detector_element, before);
    ASSERT_NE(d.detector_element, nullptr);
    EXPECT_EQ(d.detector_element->name, "Si");
}

TEST(DetectorUpdateFromFitParams, CoherentSctEnergySetsTheIncidentEnergy)
{
    Detector<double> d(0);
    d.fit_params_override_dict.fit_params.add_parameter(
        Fit_Param<double>(STR_COHERENT_SCT_ENERGY, 12.345));
    d.update_from_fit_parameters();
    EXPECT_DOUBLE_EQ(d.incident_energy, 12.345);
}

TEST(DetectorUpdateFromFitParams, OtherFitParamsDoNotChangeTheIncidentEnergy)
{
    Detector<double> d(0);
    d.fit_params_override_dict.fit_params.add_parameter(
        Fit_Param<double>(STR_ENERGY_SLOPE, 0.01));
    d.update_from_fit_parameters();
    EXPECT_DOUBLE_EQ(d.incident_energy, 10.0);
}

TEST(DetectorUpdateFromFitParams, IsIdempotent)
{
    Detector<double> d(0);
    d.fit_params_override_dict.be_window_thickness = "24.0";
    d.update_from_fit_parameters();
    const double once = d.beryllium_window_thickness;
    d.update_from_fit_parameters();
    EXPECT_DOUBLE_EQ(d.beryllium_window_thickness, once);
}

TEST(DetectorUpdateFromFitParams, AParamsOverrideFromTheTwoArgCtorLeavesThicknessesAlone)
{
    // Params_Override(dir, detector) never fills the thickness strings, so they stay
    // empty and update_from_fit_parameters() must not clobber the detector defaults.
    Detector<double> d(0);
    d.fit_params_override_dict = Params_Override<double>("/tmp/some_dir", 2);
    d.beryllium_window_thickness = 999.0;

    d.update_from_fit_parameters();

    EXPECT_DOUBLE_EQ(d.beryllium_window_thickness, 999.0);
    EXPECT_DOUBLE_EQ(d.detector_chip_thickness, 0.0);
    EXPECT_EQ(d.detector_element->name, "Si");
}

// ============================================================
// update_calibration_curve
// ============================================================

TEST(DetectorCalibrationCurve, StoresTheQuantifierAndFillsTheCurve)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);

    auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                  .quant_scaler_map.at(STR_US_IC)
                  .curve_quant_map.at(Electron_Shell::K_SHELL);
    k[25].absorption = 0.5;
    k[25].transmission_Be = 1.0;
    k[25].transmission_Ge = 1.0;
    k[25].yield = 0.25;
    k[25].transmission_through_Si_detector = 0.0;
    k[25].transmission_through_air = 1.0;

    d.update_calibration_curve(Fitting_Routines::ROI, STR_US_IC, &qm,
                               Electron_Shell::K_SHELL, 8.0);

    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI).quantifier_map.at(STR_US_IC),
                     8.0);
    EXPECT_DOUBLE_EQ(k[25].calib_curve_val, 8.0 * 0.5 * 0.25);
    // untouched elements stay at zero
    EXPECT_DOUBLE_EQ(k[24].calib_curve_val, 0.0);
    // and so does the shell we did not ask for
    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::L_SHELL)[25].calib_curve_val,
                     0.0);
}

TEST(DetectorCalibrationCurve, UnknownRoutineIsASilentNoOp)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);

    EXPECT_NO_THROW(d.update_calibration_curve(Fitting_Routines::SVD, STR_US_IC, &qm,
                                               Electron_Shell::K_SHELL, 8.0));
    EXPECT_FALSE(d.fitting_quant_map.contains(Fitting_Routines::SVD));
    EXPECT_TRUE(d.fitting_quant_map.at(Fitting_Routines::ROI).quantifier_map.empty());
}

TEST(DetectorCalibrationCurve, UnknownScalerIsASilentNoOp)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);

    EXPECT_NO_THROW(d.update_calibration_curve(Fitting_Routines::ROI, "NOPE", &qm,
                                               Electron_Shell::K_SHELL, 8.0));
    EXPECT_TRUE(d.fitting_quant_map.at(Fitting_Routines::ROI).quantifier_map.empty());
}

TEST(DetectorCalibrationCurve, EachScalerKeepsItsOwnQuantifier)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);

    d.update_calibration_curve(Fitting_Routines::ROI, STR_US_IC, &qm,
                               Electron_Shell::K_SHELL, 2.0);
    d.update_calibration_curve(Fitting_Routines::ROI, STR_DS_IC, &qm,
                               Electron_Shell::K_SHELL, 3.0);

    const auto& qmap = d.fitting_quant_map.at(Fitting_Routines::ROI).quantifier_map;
    EXPECT_DOUBLE_EQ(qmap.at(STR_US_IC), 2.0);
    EXPECT_DOUBLE_EQ(qmap.at(STR_DS_IC), 3.0);
}

// ============================================================
// update_element_quants / avg_element_quants
// ============================================================

/// These two walk every element on the calibration curve through the quantification
/// model, so the whole element table needs x-ray properties.
class DetectorQuantTest : public ::testing::Test
{
protected:
    void SetUp() override
    {
        _touched = populate_all_element_xray_tables();
        ASSERT_FALSE(_touched.empty());
    }

    void TearDown() override { restore_element_xray_tables(_touched); }

    std::vector<Saved_Element_Tables> _touched;
};

TEST_F(DetectorQuantTest, UpdateElementQuantsAccumulatesTheInverseECal)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    standard.element_counts[Fitting_Routines::ROI]["Fe"] = 4.0;

    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 3.0);

    // e_cal = (weight * ic_quantifier) / counts = (2 * 3) / 4 = 1.5; ratio += 1 / 1.5
    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_NEAR(k[25].e_cal_ratio, 1.0 / 1.5, 1e-12);
    // every other element has weight 0 so it is left alone
    EXPECT_DOUBLE_EQ(k[24].e_cal_ratio, 0.0);
    // but it did get initialised by the model
    EXPECT_EQ(k[24].Z, 25);
    EXPECT_FALSE(k[24].name.empty());
}

TEST_F(DetectorQuantTest, UpdateElementQuantsAccumulatesAcrossStandards)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> s1, s2;

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    s1.element_counts[Fitting_Routines::ROI]["Fe"] = 4.0;
    s2.element_counts[Fitting_Routines::ROI]["Fe"] = 4.0;

    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &s1, &qm, 3.0);
    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &s2, &qm, 3.0);

    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_NEAR(k[25].e_cal_ratio, 2.0 * (1.0 / 1.5), 1e-12);
}

TEST_F(DetectorQuantTest, ZeroIcQuantifierIsTreatedAsOne)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    standard.element_counts[Fitting_Routines::ROI]["Fe"] = 4.0;

    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 0.0);

    // e_cal = (2 * 1) / 4 = 0.5, so the ratio picks up 2.0
    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_NEAR(k[25].e_cal_ratio, 2.0, 1e-12);
}

TEST_F(DetectorQuantTest, ZeroCountsContributeTheTinyEpsilon)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    standard.element_counts[Fitting_Routines::ROI]["Fe"] = 0.0;

    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 3.0);

    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_DOUBLE_EQ(k[25].e_cal_ratio, 1.0e-10);
}

TEST_F(DetectorQuantTest, NegativeCountsAlsoTakeTheEpsilonPath)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    standard.element_counts[Fitting_Routines::ROI]["Fe"] = -7.0;

    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 3.0);

    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_DOUBLE_EQ(k[25].e_cal_ratio, 1.0e-10);
}

TEST_F(DetectorQuantTest, ElementWithoutCountsInTheStandardIsSkipped)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    // the standard was fitted for this routine but does not contain Fe
    standard.element_counts[Fitting_Routines::ROI]["Cu"] = 10.0;

    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 3.0);

    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_DOUBLE_EQ(k[25].e_cal_ratio, 0.0);
}

TEST_F(DetectorQuantTest, LShellCountsAreLookedUpWithTheShellSuffix)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;

    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Pb_L", 2.0);
    standard.element_counts[Fitting_Routines::ROI]["Pb_L"] = 4.0;

    d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 3.0);

    const auto& l = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::L_SHELL);
    EXPECT_NEAR(l[81].e_cal_ratio, 1.0 / 1.5, 1e-12);
    // the same Z on the K shell has no weight, so no contribution
    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[81].e_cal_ratio,
                     0.0);
}

TEST_F(DetectorQuantTest, UnknownRoutineIsASilentNoOp)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    standard.element_counts[Fitting_Routines::ROI]["Fe"] = 4.0;

    EXPECT_NO_THROW(
        d.update_element_quants(Fitting_Routines::NNLS, STR_US_IC, &standard, &qm, 3.0));

    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[25].e_cal_ratio,
                     0.0);
}

TEST_F(DetectorQuantTest, UnknownScalerIsASilentNoOp)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    standard.element_counts[Fitting_Routines::ROI]["Fe"] = 4.0;

    EXPECT_NO_THROW(d.update_element_quants(Fitting_Routines::ROI, "NOPE", &standard, &qm, 3.0));
    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[25].e_cal_ratio,
                     0.0);
}

// update_element_quants() used to check only that the element NAME was in
// standard->element_counts and then reach the routine with .at(routine) without
// checking it was there at all, so a standard that was never fitted with the
// requested routine threw std::out_of_range out of the middle of quantification.
// It now skips such a standard instead.  detector.cpp:170
TEST_F(DetectorQuantTest, StandardMissingTheRoutineIsSkippedInsteadOfThrowing)
{
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;   // element_counts entirely empty
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);

    EXPECT_NO_THROW(
        d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 3.0));

    // skipped, not silently contributing: the weighted element keeps its zero ratio
    const auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                        .quant_scaler_map.at(STR_US_IC)
                        .curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_DOUBLE_EQ(k[25].e_cal_ratio, 0.0);
    // the rest of the pass still ran, so the model initialised every entry
    EXPECT_EQ(k[25].Z, 26);
    EXPECT_FALSE(k[25].name.empty());
}

TEST_F(DetectorQuantTest, StandardWithADifferentRoutineOnlyIsSkipped)
{
    // Same guard, reached through a standard that does carry counts - just not for
    // the routine being quantified.
    Detector<double> d(0);
    Quantification_Model<double> qm;
    Quantification_Standard<double> standard;
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 2.0);
    standard.element_counts[Fitting_Routines::NNLS]["Fe"] = 4.0;

    EXPECT_NO_THROW(
        d.update_element_quants(Fitting_Routines::ROI, STR_US_IC, &standard, &qm, 3.0));

    EXPECT_DOUBLE_EQ(d.fitting_quant_map.at(Fitting_Routines::ROI)
                         .quant_scaler_map.at(STR_US_IC)
                         .curve_quant_map.at(Electron_Shell::K_SHELL)[25].e_cal_ratio,
                     0.0);
}

TEST(DetectorAvgElementQuants, DividesByTheCountOnEveryShell)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);

    auto& scaler = d.fitting_quant_map.at(Fitting_Routines::ROI).quant_scaler_map.at(STR_US_IC);
    for (const auto& shell : Shells_Quant_List)
    {
        scaler.curve_quant_map.at(shell)[25].e_cal_ratio = 8.0;
        scaler.curve_quant_map.at(shell)[24].e_cal_ratio = 8.0;
    }

    std::unordered_map<int, float> amt{{26, 2.0f}};
    d.avg_element_quants(Fitting_Routines::ROI, STR_US_IC, amt);

    for (const auto& shell : Shells_Quant_List)
    {
        EXPECT_DOUBLE_EQ(scaler.curve_quant_map.at(shell)[25].e_cal_ratio, 4.0);
        EXPECT_DOUBLE_EQ(scaler.curve_quant_map.at(shell)[24].e_cal_ratio, 8.0);
    }
}

TEST(DetectorAvgElementQuants, CountOfOneOrLessLeavesTheRatioAlone)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    auto& scaler = d.fitting_quant_map.at(Fitting_Routines::ROI).quant_scaler_map.at(STR_US_IC);
    scaler.curve_quant_map.at(Electron_Shell::K_SHELL)[25].e_cal_ratio = 8.0;

    std::unordered_map<int, float> amt{{26, 1.0f}};
    d.avg_element_quants(Fitting_Routines::ROI, STR_US_IC, amt);
    EXPECT_DOUBLE_EQ(scaler.curve_quant_map.at(Electron_Shell::K_SHELL)[25].e_cal_ratio, 8.0);

    amt[26] = 0.5f;
    d.avg_element_quants(Fitting_Routines::ROI, STR_US_IC, amt);
    EXPECT_DOUBLE_EQ(scaler.curve_quant_map.at(Electron_Shell::K_SHELL)[25].e_cal_ratio, 8.0);
}

TEST(DetectorAvgElementQuants, SeveralElementsAtOnce)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                  .quant_scaler_map.at(STR_US_IC)
                  .curve_quant_map.at(Electron_Shell::K_SHELL);
    k[25].e_cal_ratio = 9.0;   // Fe
    k[28].e_cal_ratio = 9.0;   // Cu
    k[29].e_cal_ratio = 9.0;   // Zn

    std::unordered_map<int, float> amt{{26, 3.0f}, {29, 1.5f}};
    d.avg_element_quants(Fitting_Routines::ROI, STR_US_IC, amt);

    EXPECT_DOUBLE_EQ(k[25].e_cal_ratio, 3.0);
    EXPECT_DOUBLE_EQ(k[28].e_cal_ratio, 6.0);
    EXPECT_DOUBLE_EQ(k[29].e_cal_ratio, 9.0);   // not in the dict
}

TEST(DetectorAvgElementQuants, EmptyDictIsANoOp)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                  .quant_scaler_map.at(STR_US_IC)
                  .curve_quant_map.at(Electron_Shell::K_SHELL);
    k[25].e_cal_ratio = 5.0;

    std::unordered_map<int, float> amt;
    EXPECT_NO_THROW(d.avg_element_quants(Fitting_Routines::ROI, STR_US_IC, amt));
    EXPECT_DOUBLE_EQ(k[25].e_cal_ratio, 5.0);
}

TEST(DetectorAvgElementQuants, UnknownRoutineOrScalerIsASilentNoOp)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    std::unordered_map<int, float> amt{{26, 2.0f}};

    EXPECT_NO_THROW(d.avg_element_quants(Fitting_Routines::SVD, STR_US_IC, amt));
    EXPECT_NO_THROW(d.avg_element_quants(Fitting_Routines::ROI, "NOPE", amt));
    EXPECT_FALSE(d.fitting_quant_map.contains(Fitting_Routines::SVD));
}

// avg_element_quants() used to index the per element vector with (Z - 1) straight
// from the caller's dictionary, with no range check: a Z of 0 indexed element -1 and
// a Z above the calibration curve size ran off the end, both out-of-bounds *writes*
// rather than a skipped entry. The index is now range checked and an out of range Z
// is logged and skipped.  detector.cpp:228
//
// This test was kept DISABLED while the bug was live, because running it performed
// the stray write itself. The write landed outside the vector, so no assertion here
// can observe it directly (only a sanitizer can); what this test pins instead is
// that the loop really is reached and that the range check rejects only the bad
// entries - the in-range Z in the same dictionary is still divided, and no in-range
// entry on any shell is disturbed.
TEST(DetectorAvgElementQuants, OutOfRangeZIsIgnored)
{
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                  .quant_scaler_map.at(STR_US_IC)
                  .curve_quant_map.at(Electron_Shell::K_SHELL);
    k[25].e_cal_ratio = 8.0;    // Fe, the one entry that is legitimately divided
    k.front().e_cal_ratio = 3.0;
    k.back().e_cal_ratio = 7.0;

    std::unordered_map<int, float> amt{{0, 2.0f},
                                       {-5, 2.0f},
                                       {CALIBRATION_CURVE_SIZE + 1, 2.0f},
                                       {CALIBRATION_CURVE_SIZE + 5, 2.0f},
                                       {26, 2.0f}};
    EXPECT_NO_THROW(d.avg_element_quants(Fitting_Routines::ROI, STR_US_IC, amt));

    // the in-range entry is still divided as before
    EXPECT_DOUBLE_EQ(k[25].e_cal_ratio, 4.0);
    // and the in-range neighbours of every rejected index are untouched
    EXPECT_DOUBLE_EQ(k.front().e_cal_ratio, 3.0);   // Z 1, what Z 0 would have run before
    EXPECT_DOUBLE_EQ(k.back().e_cal_ratio, 7.0);    // what the past-the-end writes bordered
    EXPECT_DOUBLE_EQ(k[24].e_cal_ratio, 0.0);
    EXPECT_DOUBLE_EQ(k[26].e_cal_ratio, 0.0);

    // the guard is per shell, so the other two must be intact as well
    for (const auto& shell : {Electron_Shell::L_SHELL, Electron_Shell::M_SHELL})
    {
        const auto& v = d.fitting_quant_map.at(Fitting_Routines::ROI)
                            .quant_scaler_map.at(STR_US_IC)
                            .curve_quant_map.at(shell);
        EXPECT_DOUBLE_EQ(v.front().e_cal_ratio, 0.0);
        EXPECT_DOUBLE_EQ(v.back().e_cal_ratio, 0.0);
    }
}

TEST(DetectorAvgElementQuants, TheLastZOnTheCurveIsStillInRange)
{
    // The guard rejects Z > size, so the very last element on the calibration curve
    // (index size - 1) must still be divided.
    Detector<double> d(0);
    d.append_element(Fitting_Routines::ROI, STR_US_IC, "Fe", 1.0);
    auto& k = d.fitting_quant_map.at(Fitting_Routines::ROI)
                  .quant_scaler_map.at(STR_US_IC)
                  .curve_quant_map.at(Electron_Shell::K_SHELL);
    k.front().e_cal_ratio = 6.0;
    k.back().e_cal_ratio = 6.0;

    std::unordered_map<int, float> amt{{1, 2.0f}, {CALIBRATION_CURVE_SIZE, 3.0f}};
    d.avg_element_quants(Fitting_Routines::ROI, STR_US_IC, amt);

    EXPECT_DOUBLE_EQ(k.front().e_cal_ratio, 3.0);
    EXPECT_DOUBLE_EQ(k.back().e_cal_ratio, 2.0);
}

// ============================================================
// Params_Override
// ============================================================

TEST(ParamsOverrideCtor, DefaultsMatchTheApsBeamline)
{
    Params_Override<double> p;
    EXPECT_EQ(p.dataset_directory, "");
    EXPECT_EQ(p.detector_num, -1);
    EXPECT_EQ(p.detector_element, "Si");
    EXPECT_FALSE(p.si_escape_enabled);
    EXPECT_DOUBLE_EQ(p.fit_snip_width, 0.5);
    EXPECT_EQ(p.be_window_thickness, "24.0");
    EXPECT_EQ(p.det_chip_thickness, "350.0");
    EXPECT_EQ(p.ge_dead_layer, "0.0");
    EXPECT_EQ(p.airpath, "0");
    EXPECT_EQ(p.theta_pv, "");
    EXPECT_EQ(p.polarity_pattern, "");
    EXPECT_EQ(p.isn_detector, ISN_XRF_DETECTOR::ME7);
    EXPECT_TRUE(p.fit_params.size() == 0);
    EXPECT_TRUE(p.elements_to_fit.empty());
    EXPECT_TRUE(p.branching_ratios.empty());
    EXPECT_TRUE(p.scaling_factors.empty());
}

TEST(ParamsOverrideCtor, DefaultAmpSensitivityFlagsStartUnset)
{
    Params_Override<double> p;
    EXPECT_DOUBLE_EQ(p.us_amp_sens_num, 1.0);
    EXPECT_DOUBLE_EQ(p.ds_amp_sens_num, 1.0);
    EXPECT_EQ(p.us_amp_sens_unit, "");
    EXPECT_EQ(p.ds_amp_sens_unit, "");
    EXPECT_FALSE(p.us_amp_sens_num_set);
    EXPECT_FALSE(p.us_amp_sens_unit_set);
    EXPECT_FALSE(p.ds_amp_sens_num_set);
    EXPECT_FALSE(p.ds_amp_sens_unit_set);
}

TEST(ParamsOverrideCtor, DefaultScalerValuesAreZero)
{
    Params_Override<double> p;
    EXPECT_DOUBLE_EQ(p.sr_current, 0.0);
    EXPECT_DOUBLE_EQ(p.US_IC, 0.0);
    EXPECT_DOUBLE_EQ(p.US_FM, 0.0);
    EXPECT_DOUBLE_EQ(p.DS_IC, 0.0);
}

TEST(ParamsOverrideCtor, TwoArgCtorLeavesTheThicknessStringsEmpty)
{
    Params_Override<double> p("/data/scan", 3);
    EXPECT_EQ(p.dataset_directory, "/data/scan");
    EXPECT_EQ(p.detector_num, 3);
    EXPECT_EQ(p.detector_element, "Si");
    EXPECT_DOUBLE_EQ(p.fit_snip_width, 0.0);
    EXPECT_EQ(p.be_window_thickness, "");
    EXPECT_EQ(p.det_chip_thickness, "");
    EXPECT_EQ(p.ge_dead_layer, "");
    EXPECT_EQ(p.airpath, "");
}

TEST(ParamsOverrideBranchingRatios, GetCustomFactorReturnsEmptyForUnknownElement)
{
    Params_Override<double> p;
    auto f = p.get_custom_factor("Fe");
    EXPECT_TRUE(f.empty());
}

TEST(ParamsOverrideBranchingRatios, KShellRatiosAreStoredAtIndexZeroToThree)
{
    Params_Override<double> p;
    p.branching_ratio_K = {"BRANCHING_RATIO_ADJUSTMENT_K: Fe, 1.0, 2.0, 3.0, 4.0"};
    p.parse_and_gen_branching_ratios();

    auto f = p.get_custom_factor("Fe");
    ASSERT_EQ(f.size(), 4u);
    EXPECT_DOUBLE_EQ(f.at(0), 1.0);
    EXPECT_DOUBLE_EQ(f.at(1), 2.0);
    EXPECT_DOUBLE_EQ(f.at(2), 3.0);
    EXPECT_DOUBLE_EQ(f.at(3), 4.0);
}

TEST(ParamsOverrideBranchingRatios, WhitespaceInTheElementNameIsStripped)
{
    Params_Override<double> p;
    p.branching_ratio_K = {"BRANCHING_RATIO_ADJUSTMENT_K:   C u , 1.0, 2.0, 3.0, 4.0"};
    p.parse_and_gen_branching_ratios();
    EXPECT_FALSE(p.get_custom_factor("Cu").empty());
}

TEST(ParamsOverrideBranchingRatios, LFamilyFansOutToTwelveIndices)
{
    Params_Override<double> p;
    p.branching_family_L = {"BRANCHING_FAMILY_ADJUSTMENT_L: Pb, 1.0, 2.0, 3.0"};
    p.parse_and_gen_branching_ratios();

    auto f = p.get_custom_factor("Pb");
    ASSERT_EQ(f.size(), 12u);
    for (int i : {4, 5, 7, 8, 9})   EXPECT_DOUBLE_EQ(f.at(i), 1.0) << "index " << i;
    for (int i : {2, 6, 11})        EXPECT_DOUBLE_EQ(f.at(i), 2.0) << "index " << i;
    for (int i : {0, 1, 3, 10})     EXPECT_DOUBLE_EQ(f.at(i), 3.0) << "index " << i;
}

TEST(ParamsOverrideBranchingRatios, ReparsingStartsFromScratch)
{
    Params_Override<double> p;
    p.branching_ratio_K = {"BRANCHING_RATIO_ADJUSTMENT_K: Fe, 1.0, 2.0, 3.0, 4.0"};
    p.parse_and_gen_branching_ratios();
    ASSERT_FALSE(p.get_custom_factor("Fe").empty());

    p.branching_ratio_K.clear();
    p.parse_and_gen_branching_ratios();
    EXPECT_TRUE(p.get_custom_factor("Fe").empty());
    EXPECT_TRUE(p.branching_ratios.empty());
}

TEST(ParamsOverrideBranchingRatios, MalformedEntriesAreDroppedWithoutPartialState)
{
    Params_Override<double> p;
    p.branching_ratio_K = {"BRANCHING_RATIO_ADJUSTMENT_K: Fe, 1.0, 2.0",          // too few
                           "BRANCHING_RATIO_ADJUSTMENT_K: Cu, 1.0, x, 3.0, 4.0",  // not a number
                           "no colon or commas"};
    EXPECT_NO_THROW(p.parse_and_gen_branching_ratios());
    EXPECT_TRUE(p.branching_ratios.empty());
}

TEST(ParamsOverrideBranchingRatios, CopyingKeepsTheRatios)
{
    Params_Override<double> p;
    p.branching_ratio_K = {"BRANCHING_RATIO_ADJUSTMENT_K: Fe, 1.0, 2.0, 3.0, 4.0"};
    p.parse_and_gen_branching_ratios();

    Params_Override<double> q = p;
    EXPECT_DOUBLE_EQ(q.get_custom_factor("Fe").at(2), 3.0);
}

// ============================================================
// Scan_Info / Scaler_Map
// ============================================================

TEST(ScalerMap, Constructors)
{
    Scaler_Map<double> a;
    EXPECT_EQ(a.name, "");
    EXPECT_EQ(a.unit, "");
    EXPECT_FALSE(a.time_normalized);
    EXPECT_EQ(a.values.size(), 0);

    Scaler_Map<double> b("US_IC");
    EXPECT_EQ(b.name, "US_IC");
    EXPECT_FALSE(b.time_normalized);

    Scaler_Map<double> c("DS_IC", 3, 4, true, "cts/s");
    EXPECT_EQ(c.name, "DS_IC");
    EXPECT_EQ(c.unit, "cts/s");
    EXPECT_TRUE(c.time_normalized);
    EXPECT_EQ(c.values.rows(), 3);
    EXPECT_EQ(c.values.cols(), 4);
    EXPECT_DOUBLE_EQ(c.values.sum(), 0.0);
}

TEST(ScanInfo, DefaultHasNoNetcdfAndNoScalers)
{
    Scan_Info<double> si;
    EXPECT_FALSE(si.has_netcdf);
    EXPECT_TRUE(si.scaler_maps.empty());
    EXPECT_TRUE(si.extra_pvs.empty());
    EXPECT_FALSE(si.amp_sens.has_us_num());
}

TEST(ScanInfo, ScalerAvgValueOfAnAbsentScalerIsZero)
{
    Scan_Info<double> si;
    EXPECT_DOUBLE_EQ(si.scaler_avg_value("US_IC"), 0.0);
}

TEST(ScanInfo, ScalerAvgValueIsTheMeanOfTheMap)
{
    Scan_Info<double> si;
    si.initialize_scaler_map_with_dims("US_IC", 2, 2, false, "cts");
    si.scaler_maps.at("US_IC")->values(0, 0) = 1.0;
    si.scaler_maps.at("US_IC")->values(0, 1) = 2.0;
    si.scaler_maps.at("US_IC")->values(1, 0) = 3.0;
    si.scaler_maps.at("US_IC")->values(1, 1) = 4.0;
    EXPECT_DOUBLE_EQ(si.scaler_avg_value("US_IC"), 2.5);
}

TEST(ScanInfo, InitializeScalerMapUsesTheRequestedScanDimensions)
{
    Scan_Info<double> si;
    si.meta_info.requested_rows = 5;
    si.meta_info.requested_cols = 7;
    si.initialize_scaler_map("SR_Current");

    ASSERT_TRUE(si.scaler_maps.contains("SR_Current"));
    EXPECT_EQ(si.scaler_maps.at("SR_Current")->values.rows(), 5);
    EXPECT_EQ(si.scaler_maps.at("SR_Current")->values.cols(), 7);
    EXPECT_EQ(si.scaler_maps.at("SR_Current")->unit, "");
    EXPECT_FALSE(si.scaler_maps.at("SR_Current")->time_normalized);
}

TEST(ScanInfo, InitializeScalerMapDoesNotOverwriteAnExistingOne)
{
    Scan_Info<double> si;
    si.meta_info.requested_rows = 2;
    si.meta_info.requested_cols = 2;
    si.initialize_scaler_map_with_dims("US_IC", 3, 3, true, "cts/s");
    si.scaler_maps.at("US_IC")->values(0, 0) = 99.0;

    si.initialize_scaler_map("US_IC");
    si.initialize_scaler_map_with_dims("US_IC", 8, 8, false, "other");

    EXPECT_EQ(si.scaler_maps.at("US_IC")->values.rows(), 3);
    EXPECT_EQ(si.scaler_maps.at("US_IC")->unit, "cts/s");
    EXPECT_TRUE(si.scaler_maps.at("US_IC")->time_normalized);
    EXPECT_DOUBLE_EQ(si.scaler_maps.at("US_IC")->values(0, 0), 99.0);
    EXPECT_EQ(si.scaler_maps.size(), 1u);
}

TEST(ScanInfo, ExtraPvsAreJustCarried)
{
    Scan_Info<double> si;
    si.extra_pvs.push_back(Extra_PV{"2xfm:scaler1", "desc", "1.5", "V"});
    ASSERT_EQ(si.extra_pvs.size(), 1u);
    EXPECT_EQ(si.extra_pvs[0].name, "2xfm:scaler1");
    EXPECT_EQ(si.extra_pvs[0].value, "1.5");
    EXPECT_EQ(si.extra_pvs[0].unit, "V");
}

// ============================================================
// get_shell_by_name -- the routing append_element depends on
// ============================================================

TEST(ShellByName, PlainNameIsTheKShell)
{
    EXPECT_EQ(get_shell_by_name("Fe"), Electron_Shell::K_SHELL);
    EXPECT_EQ(get_shell_by_name("H"), Electron_Shell::K_SHELL);
}

TEST(ShellByName, SuffixSelectsTheShell)
{
    EXPECT_EQ(get_shell_by_name("Pb_L"), Electron_Shell::L_SHELL);
    EXPECT_EQ(get_shell_by_name("U_M"), Electron_Shell::M_SHELL);
}

TEST(ShellByName, UnknownSuffixFallsBackToK)
{
    EXPECT_EQ(get_shell_by_name("Fe_Q"), Electron_Shell::K_SHELL);
    EXPECT_EQ(get_shell_by_name("Fe_l"), Electron_Shell::K_SHELL);  // case sensitive
}
