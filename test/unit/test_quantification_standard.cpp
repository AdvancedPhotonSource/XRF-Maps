// Unit tests for data_struct::Quantification_Standard and the amplifier-sensitivity
// support it carries (src/data_struct/quantification_standard.h / .cpp, plus
// Amp_Sensitivity and its helpers from src/data_struct/scan_info.h).
//
// Covers:
//   - all four constructors and init_defaults() / init_weights_struct()
//   - normalize_counts_by_time(), including the keys it must skip
//   - Quantification_Scaler_Struct / Fitting_Quantification_Struct construction,
//     update_weight() and update_weight_if_greater()
//   - Amp_Sensitivity: clear(), has_*(), us/ds_amps_per_volt(), equality
//   - the unit -> A/V conversions (by string and by mbbo menu index) that the
//     standard-vs-dataset amp normalization is built on, including the
//     "absent" (-1) and "zero" cases
//
// Self-contained: no files, no network, no reference data.

#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <unordered_map>
#include <vector>

#include "core/defines.h"
#include "data_struct/quantification_standard.h"
#include "data_struct/scan_info.h"

using namespace data_struct;

// ============================================================
// Constructors / init_defaults
// ============================================================

TEST(QuantStandardCtor, DefaultIsFullyZeroed)
{
    Quantification_Standard<double> qs;

    EXPECT_EQ(qs.standard_filename, "");
    EXPECT_TRUE(qs.element_standard_weights.empty());
    EXPECT_TRUE(qs.element_counts.empty());
    EXPECT_DOUBLE_EQ(qs.sr_current, 0.0);
    EXPECT_DOUBLE_EQ(qs.US_IC, 0.0);
    EXPECT_DOUBLE_EQ(qs.US_FM, 0.0);
    EXPECT_DOUBLE_EQ(qs.DS_IC, 0.0);
    EXPECT_FALSE(qs.disable_Ka_for_quantification);
    EXPECT_FALSE(qs.disable_La_for_quantification);
}

TEST(QuantStandardCtor, DefaultAmpSensIsCleared)
{
    Quantification_Standard<double> qs;
    EXPECT_DOUBLE_EQ(qs.amp_sens.us_num, -1.0);
    EXPECT_DOUBLE_EQ(qs.amp_sens.ds_num, -1.0);
    EXPECT_EQ(qs.amp_sens.us_unit, "");
    EXPECT_EQ(qs.amp_sens.ds_unit, "");
    EXPECT_FALSE(qs.amp_sens.has_us_num());
    EXPECT_FALSE(qs.amp_sens.has_ds_num());
    EXPECT_FALSE(qs.amp_sens.has_us_unit());
    EXPECT_FALSE(qs.amp_sens.has_ds_unit());
}

TEST(QuantStandardCtor, NamesAndWeightsVectors)
{
    std::vector<std::string> names{"Fe", "Cu", "Zn_L"};
    std::vector<double> weights{1.5, 2.5, 3.5};
    Quantification_Standard<double> qs("axo_std.mda", names, weights);

    EXPECT_EQ(qs.standard_filename, "axo_std.mda");
    ASSERT_EQ(qs.element_standard_weights.size(), 3u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 1.5);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Cu"), 2.5);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Zn_L"), 3.5);
    // defaults still applied
    EXPECT_DOUBLE_EQ(qs.sr_current, 0.0);
    EXPECT_FALSE(qs.disable_Ka_for_quantification);
}

TEST(QuantStandardCtor, EmptyNamesAndWeightsIsAllowed)
{
    std::vector<std::string> names;
    std::vector<double> weights;
    Quantification_Standard<double> qs("empty.mda", names, weights);
    EXPECT_EQ(qs.standard_filename, "empty.mda");
    EXPECT_TRUE(qs.element_standard_weights.empty());
}

TEST(QuantStandardCtor, MoreWeightsThanNamesIgnoresTheExtras)
{
    std::vector<std::string> names{"Fe"};
    std::vector<double> weights{1.0, 2.0, 3.0};
    Quantification_Standard<double> qs("f.mda", names, weights);
    ASSERT_EQ(qs.element_standard_weights.size(), 1u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 1.0);
}

TEST(QuantStandardCtor, DuplicateNamesKeepTheLastWeight)
{
    std::vector<std::string> names{"Fe", "Fe"};
    std::vector<double> weights{1.0, 9.0};
    Quantification_Standard<double> qs("f.mda", names, weights);
    ASSERT_EQ(qs.element_standard_weights.size(), 1u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 9.0);
}

TEST(QuantStandardCtor, WeightsMap)
{
    std::unordered_map<std::string, double> w{{"Fe", 1.25}, {"Ca", 4.0}};
    Quantification_Standard<double> qs("map_std.mda", w);

    EXPECT_EQ(qs.standard_filename, "map_std.mda");
    ASSERT_EQ(qs.element_standard_weights.size(), 2u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 1.25);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Ca"), 4.0);
    EXPECT_DOUBLE_EQ(qs.DS_IC, 0.0);
}

TEST(QuantStandardCtor, WeightsMapEmpty)
{
    std::unordered_map<std::string, double> w;
    Quantification_Standard<double> qs("map_std.mda", w);
    EXPECT_EQ(qs.standard_filename, "map_std.mda");
    EXPECT_TRUE(qs.element_standard_weights.empty());
}

TEST(QuantStandardCtor, DisableKaAndLaFlags)
{
    std::vector<std::string> names{"Pb_L"};
    std::vector<double> weights{7.0};

    Quantification_Standard<double> a("s.mda", names, weights, true, false);
    EXPECT_TRUE(a.disable_Ka_for_quantification);
    EXPECT_FALSE(a.disable_La_for_quantification);

    Quantification_Standard<double> b("s.mda", names, weights, false, true);
    EXPECT_FALSE(b.disable_Ka_for_quantification);
    EXPECT_TRUE(b.disable_La_for_quantification);

    Quantification_Standard<double> c("s.mda", names, weights, true, true);
    EXPECT_TRUE(c.disable_Ka_for_quantification);
    EXPECT_TRUE(c.disable_La_for_quantification);
    // the flags are set before init_weights_struct, which must still have run
    EXPECT_DOUBLE_EQ(c.element_standard_weights.at("Pb_L"), 7.0);
}

TEST(QuantStandardCtor, FloatSpecialisation)
{
    std::vector<std::string> names{"Fe"};
    std::vector<float> weights{2.5f};
    Quantification_Standard<float> qs("s.mda", names, weights);
    EXPECT_FLOAT_EQ(qs.element_standard_weights.at("Fe"), 2.5f);
    EXPECT_FLOAT_EQ(qs.amp_sens.us_num, -1.0f);
}

TEST(QuantStandardInit, InitDefaultsResetsEverythingItOwns)
{
    Quantification_Standard<double> qs;
    qs.sr_current = 10.0;
    qs.US_IC = 20.0;
    qs.US_FM = 30.0;
    qs.DS_IC = 40.0;
    qs.disable_Ka_for_quantification = true;
    qs.disable_La_for_quantification = true;
    qs.amp_sens.us_num = 200.0;
    qs.amp_sens.us_unit = "nA/V";
    qs.standard_filename = "keepme.mda";
    qs.element_standard_weights["Fe"] = 1.0;

    qs.init_defaults();

    EXPECT_DOUBLE_EQ(qs.sr_current, 0.0);
    EXPECT_DOUBLE_EQ(qs.US_IC, 0.0);
    EXPECT_DOUBLE_EQ(qs.US_FM, 0.0);
    EXPECT_DOUBLE_EQ(qs.DS_IC, 0.0);
    EXPECT_FALSE(qs.disable_Ka_for_quantification);
    EXPECT_FALSE(qs.disable_La_for_quantification);
    EXPECT_DOUBLE_EQ(qs.amp_sens.us_num, -1.0);
    EXPECT_EQ(qs.amp_sens.us_unit, "");
    // init_defaults deliberately leaves the identity and the weights alone
    EXPECT_EQ(qs.standard_filename, "keepme.mda");
    EXPECT_EQ(qs.element_standard_weights.size(), 1u);
}

TEST(QuantStandardInit, InitWeightsStructMergesIntoExistingWeights)
{
    Quantification_Standard<double> qs;
    qs.element_standard_weights["Fe"] = 1.0;
    qs.element_standard_weights["Ni"] = 2.0;

    std::vector<std::string> names{"Fe", "Cu"};
    std::vector<double> weights{5.0, 6.0};
    qs.init_weights_struct("second.mda", names, weights);

    EXPECT_EQ(qs.standard_filename, "second.mda");
    ASSERT_EQ(qs.element_standard_weights.size(), 3u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 5.0);  // overwritten
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Ni"), 2.0);  // untouched
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Cu"), 6.0);  // added
}

// init_weights_struct() used to walk element_names and index element_weights with
// the same counter without checking its length, so with fewer weights than names it
// read past the end of the weights vector. It now pairs the two off at
// min(names, weights) and warns when they differ.
// quantification_standard.cpp:129-132
TEST(QuantStandardInit, FewerWeightsThanNamesStopsAtTheShorterVector)
{
    Quantification_Standard<double> qs;
    std::vector<std::string> names{"Fe", "Cu", "Zn"};
    std::vector<double> weights{1.0};
    qs.init_weights_struct("bad.mda", names, weights);

    EXPECT_EQ(qs.standard_filename, "bad.mda");
    ASSERT_EQ(qs.element_standard_weights.size(), 1u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 1.0);
    EXPECT_FALSE(qs.element_standard_weights.contains("Cu"));
    EXPECT_FALSE(qs.element_standard_weights.contains("Zn"));
}

TEST(QuantStandardInit, FewerNamesThanWeightsStopsAtTheShorterVector)
{
    // The other direction of the same mismatch: the extra weights have no name to
    // go under and are dropped.
    Quantification_Standard<double> qs;
    std::vector<std::string> names{"Fe", "Cu"};
    std::vector<double> weights{1.0, 2.0, 3.0, 4.0};
    qs.init_weights_struct("bad2.mda", names, weights);

    ASSERT_EQ(qs.element_standard_weights.size(), 2u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 1.0);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Cu"), 2.0);
}

TEST(QuantStandardInit, NoWeightsAtAllAddsNothing)
{
    Quantification_Standard<double> qs;
    std::vector<std::string> names{"Fe", "Cu"};
    std::vector<double> weights;
    qs.init_weights_struct("none.mda", names, weights);

    EXPECT_EQ(qs.standard_filename, "none.mda");
    EXPECT_TRUE(qs.element_standard_weights.empty());
}

TEST(QuantStandardInit, EqualLengthVectorsArePairedInOrder)
{
    Quantification_Standard<double> qs;
    std::vector<std::string> names{"Fe", "Cu", "Zn_L"};
    std::vector<double> weights{1.0, 2.0, 3.0};
    qs.init_weights_struct("good.mda", names, weights);

    ASSERT_EQ(qs.element_standard_weights.size(), 3u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 1.0);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Cu"), 2.0);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Zn_L"), 3.0);
}

TEST(QuantStandardCtor, FewerWeightsThanNamesThroughTheVectorCtor)
{
    // The three-arg constructor forwards to init_weights_struct, so it inherits the
    // same pairing rule.
    std::vector<std::string> names{"Fe", "Cu", "Zn"};
    std::vector<double> weights{1.0, 2.0};
    Quantification_Standard<double> qs("short.mda", names, weights);

    ASSERT_EQ(qs.element_standard_weights.size(), 2u);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Fe"), 1.0);
    EXPECT_DOUBLE_EQ(qs.element_standard_weights.at("Cu"), 2.0);
    EXPECT_FALSE(qs.element_standard_weights.contains("Zn"));
}

// ============================================================
// normalize_counts_by_time
// ============================================================

TEST(QuantStandardNormalize, DividesCountsByLivetime)
{
    Quantification_Standard<double> qs;
    qs.integrated_spectra.elapsed_livetime(4.0);
    qs.element_counts[Fitting_Routines::ROI]["Fe"] = 100.0;
    qs.element_counts[Fitting_Routines::ROI]["Cu"] = 50.0;

    qs.normalize_counts_by_time(Fitting_Routines::ROI);

    EXPECT_DOUBLE_EQ(qs.element_counts.at(Fitting_Routines::ROI).at("Fe"), 25.0);
    EXPECT_DOUBLE_EQ(qs.element_counts.at(Fitting_Routines::ROI).at("Cu"), 12.5);
}

TEST(QuantStandardNormalize, SkipsBookkeepingKeys)
{
    Quantification_Standard<double> qs;
    qs.integrated_spectra.elapsed_livetime(10.0);
    qs.element_counts[Fitting_Routines::NNLS]["Fe"] = 100.0;
    qs.element_counts[Fitting_Routines::NNLS][STR_NUM_ITR] = 33.0;
    qs.element_counts[Fitting_Routines::NNLS][STR_RESIDUAL] = 44.0;
    qs.element_counts[Fitting_Routines::NNLS][STR_OUTCOME] = 55.0;

    qs.normalize_counts_by_time(Fitting_Routines::NNLS);

    const auto& m = qs.element_counts.at(Fitting_Routines::NNLS);
    EXPECT_DOUBLE_EQ(m.at("Fe"), 10.0);
    EXPECT_DOUBLE_EQ(m.at(STR_NUM_ITR), 33.0);
    EXPECT_DOUBLE_EQ(m.at(STR_RESIDUAL), 44.0);
    EXPECT_DOUBLE_EQ(m.at(STR_OUTCOME), 55.0);
}

TEST(QuantStandardNormalize, UnknownRoutineIsANoOp)
{
    Quantification_Standard<double> qs;
    qs.integrated_spectra.elapsed_livetime(4.0);
    qs.element_counts[Fitting_Routines::ROI]["Fe"] = 100.0;

    EXPECT_NO_THROW(qs.normalize_counts_by_time(Fitting_Routines::GAUSS_MATRIX));
    EXPECT_DOUBLE_EQ(qs.element_counts.at(Fitting_Routines::ROI).at("Fe"), 100.0);
    EXPECT_FALSE(qs.element_counts.contains(Fitting_Routines::GAUSS_MATRIX));
}

TEST(QuantStandardNormalize, OnlyTheRequestedRoutineIsTouched)
{
    Quantification_Standard<double> qs;
    qs.integrated_spectra.elapsed_livetime(2.0);
    qs.element_counts[Fitting_Routines::ROI]["Fe"] = 8.0;
    qs.element_counts[Fitting_Routines::NNLS]["Fe"] = 8.0;

    qs.normalize_counts_by_time(Fitting_Routines::ROI);

    EXPECT_DOUBLE_EQ(qs.element_counts.at(Fitting_Routines::ROI).at("Fe"), 4.0);
    EXPECT_DOUBLE_EQ(qs.element_counts.at(Fitting_Routines::NNLS).at("Fe"), 8.0);
}

TEST(QuantStandardNormalize, DefaultLivetimeBlowsCountsUp)
{
    // A spectra that was never given a livetime carries the 1e-9 sentinel, so the
    // normalization multiplies by 1e9 instead of being a no-op. Pinned so a future
    // guard against the sentinel is a deliberate change.
    Quantification_Standard<double> qs;
    qs.element_counts[Fitting_Routines::ROI]["Fe"] = 1.0;
    qs.normalize_counts_by_time(Fitting_Routines::ROI);
    EXPECT_NEAR(qs.element_counts.at(Fitting_Routines::ROI).at("Fe"), 1.0e9, 1.0);
}

TEST(QuantStandardNormalize, ZeroLivetimeYieldsInfinity)
{
    Quantification_Standard<double> qs;
    qs.integrated_spectra.elapsed_livetime(0.0);
    qs.element_counts[Fitting_Routines::ROI]["Fe"] = 1.0;

    qs.normalize_counts_by_time(Fitting_Routines::ROI);
    EXPECT_FALSE(std::isfinite(qs.element_counts.at(Fitting_Routines::ROI).at("Fe")));
}

TEST(QuantStandardNormalize, EmptyCountsMapForRoutineIsANoOp)
{
    Quantification_Standard<double> qs;
    qs.integrated_spectra.elapsed_livetime(2.0);
    qs.element_counts[Fitting_Routines::ROI];  // present but empty
    EXPECT_NO_THROW(qs.normalize_counts_by_time(Fitting_Routines::ROI));
    EXPECT_TRUE(qs.element_counts.at(Fitting_Routines::ROI).empty());
}

// ============================================================
// Quantification_Scaler_Struct / Fitting_Quantification_Struct
// ============================================================

TEST(QuantScalerStruct, DefaultHasAllThreeShellsSizedToTheCalibrationCurve)
{
    Quantification_Scaler_Struct<double> s;
    ASSERT_EQ(s.curve_quant_map.size(), 3u);
    for (const auto& shell : Shells_Quant_List)
    {
        ASSERT_TRUE(s.curve_quant_map.contains(shell));
        ASSERT_EQ(s.curve_quant_map.at(shell).size(), (size_t)CALIBRATION_CURVE_SIZE);
        // Z runs 1..CALIBRATION_CURVE_SIZE, so index == Z - 1
        EXPECT_EQ(s.curve_quant_map.at(shell).front().Z, 1);
        EXPECT_EQ(s.curve_quant_map.at(shell).back().Z, CALIBRATION_CURVE_SIZE);
        EXPECT_DOUBLE_EQ(s.curve_quant_map.at(shell).front().weight, 0.0);
        EXPECT_DOUBLE_EQ(s.curve_quant_map.at(shell).front().e_cal_ratio, 0.0);
    }
}

TEST(QuantScalerStruct, CustomMaxZ)
{
    Quantification_Scaler_Struct<double> s(5);
    for (const auto& shell : Shells_Quant_List)
    {
        ASSERT_EQ(s.curve_quant_map.at(shell).size(), 5u);
        EXPECT_EQ(s.curve_quant_map.at(shell)[4].Z, 5);
    }
}

TEST(QuantScalerStruct, ShellsAreIndependentCopies)
{
    Quantification_Scaler_Struct<double> s(4);
    s.curve_quant_map.at(Electron_Shell::K_SHELL)[0].weight = 9.0;
    EXPECT_DOUBLE_EQ(s.curve_quant_map.at(Electron_Shell::L_SHELL)[0].weight, 0.0);
    EXPECT_DOUBLE_EQ(s.curve_quant_map.at(Electron_Shell::M_SHELL)[0].weight, 0.0);
}

TEST(FittingQuantStruct, DefaultCarriesTheFourStandardScalers)
{
    Fitting_Quantification_Struct<double> f;
    ASSERT_EQ(f.quant_scaler_map.size(), 4u);
    EXPECT_TRUE(f.quant_scaler_map.contains(STR_SR_CURRENT));
    EXPECT_TRUE(f.quant_scaler_map.contains(STR_US_IC));
    EXPECT_TRUE(f.quant_scaler_map.contains(STR_US_FM));
    EXPECT_TRUE(f.quant_scaler_map.contains(STR_DS_IC));
    EXPECT_TRUE(f.quantifier_map.empty());
}

TEST(FittingQuantStruct, CustomScalerList)
{
    Fitting_Quantification_Struct<double> f({"A", "B"}, 3);
    ASSERT_EQ(f.quant_scaler_map.size(), 2u);
    EXPECT_TRUE(f.quant_scaler_map.contains("A"));
    EXPECT_FALSE(f.quant_scaler_map.contains(STR_US_IC));
    EXPECT_EQ(f.quant_scaler_map.at("B").curve_quant_map.at(Electron_Shell::K_SHELL).size(), 3u);
}

TEST(FittingQuantStruct, UpdateWeightTouchesEveryScalerForThatShellAndZ)
{
    Fitting_Quantification_Struct<double> f;
    f.update_weight(Electron_Shell::K_SHELL, 26, 3.5);

    for (const auto& name : {STR_SR_CURRENT, STR_US_IC, STR_US_FM, STR_DS_IC})
    {
        const auto& k = f.quant_scaler_map.at(name).curve_quant_map.at(Electron_Shell::K_SHELL);
        EXPECT_DOUBLE_EQ(k[25].weight, 3.5);
        EXPECT_DOUBLE_EQ(k[24].weight, 0.0);
        const auto& l = f.quant_scaler_map.at(name).curve_quant_map.at(Electron_Shell::L_SHELL);
        EXPECT_DOUBLE_EQ(l[25].weight, 0.0);
    }
}

TEST(FittingQuantStruct, UpdateWeightOverwritesWithASmallerValue)
{
    Fitting_Quantification_Struct<double> f;
    f.update_weight(Electron_Shell::K_SHELL, 26, 5.0);
    f.update_weight(Electron_Shell::K_SHELL, 26, 1.0);
    EXPECT_DOUBLE_EQ(
        f.quant_scaler_map.at(STR_US_IC).curve_quant_map.at(Electron_Shell::K_SHELL)[25].weight,
        1.0);
}

TEST(FittingQuantStruct, UpdateWeightIfGreaterKeepsTheLarger)
{
    Fitting_Quantification_Struct<double> f;
    f.update_weight_if_greater(Electron_Shell::K_SHELL, 26, 5.0);
    f.update_weight_if_greater(Electron_Shell::K_SHELL, 26, 1.0);
    EXPECT_DOUBLE_EQ(
        f.quant_scaler_map.at(STR_US_IC).curve_quant_map.at(Electron_Shell::K_SHELL)[25].weight,
        5.0);

    f.update_weight_if_greater(Electron_Shell::K_SHELL, 26, 7.5);
    EXPECT_DOUBLE_EQ(
        f.quant_scaler_map.at(STR_US_IC).curve_quant_map.at(Electron_Shell::K_SHELL)[25].weight,
        7.5);
}

TEST(FittingQuantStruct, UpdateWeightIfGreaterIgnoresNonPositiveWhenAlreadyZero)
{
    Fitting_Quantification_Struct<double> f;
    f.update_weight_if_greater(Electron_Shell::L_SHELL, 30, -1.0);
    EXPECT_DOUBLE_EQ(
        f.quant_scaler_map.at(STR_DS_IC).curve_quant_map.at(Electron_Shell::L_SHELL)[29].weight,
        0.0);
}

TEST(FittingQuantStruct, UpdateWeightAtTheEndsOfTheRange)
{
    Fitting_Quantification_Struct<double> f;
    EXPECT_NO_THROW(f.update_weight(Electron_Shell::K_SHELL, 1, 1.0));
    EXPECT_NO_THROW(f.update_weight(Electron_Shell::K_SHELL, CALIBRATION_CURVE_SIZE, 2.0));
    const auto& k = f.quant_scaler_map.at(STR_US_IC).curve_quant_map.at(Electron_Shell::K_SHELL);
    EXPECT_DOUBLE_EQ(k.front().weight, 1.0);
    EXPECT_DOUBLE_EQ(k.back().weight, 2.0);
}

TEST(FittingQuantStruct, UpdateWeightOutOfRangeThrows)
{
    Fitting_Quantification_Struct<double> f;
    EXPECT_THROW(f.update_weight(Electron_Shell::K_SHELL, CALIBRATION_CURVE_SIZE + 1, 1.0),
                 std::out_of_range);
    EXPECT_THROW(f.update_weight(Electron_Shell::N_SHELL, 26, 1.0), std::out_of_range);
}

// ============================================================
// Amplifier sensitivity: unit conversion helpers
// ============================================================

TEST(AmpSensUnits, KnownStringUnits)
{
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt("pA/V"), 1.0e-12);
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt("nA/V"), 1.0e-9);
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt("uA/V"), 1.0e-6);
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt("mA/V"), 1.0e-3);
}

TEST(AmpSensUnits, UnknownStringUnitsReportMinusOne)
{
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt(""), -1.0);
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt("A/V"), -1.0);
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt("NA/V"), -1.0);   // case sensitive
    EXPECT_DOUBLE_EQ(amp_sens_unit_to_amps_per_volt(" nA/V"), -1.0);  // not trimmed here
}

TEST(AmpSensUnits, MenuIndexesMatchTheStringUnits)
{
    EXPECT_DOUBLE_EQ(amp_sens_unit_idx_to_amps_per_volt(0),
                     amp_sens_unit_to_amps_per_volt("pA/V"));
    EXPECT_DOUBLE_EQ(amp_sens_unit_idx_to_amps_per_volt(1),
                     amp_sens_unit_to_amps_per_volt("nA/V"));
    EXPECT_DOUBLE_EQ(amp_sens_unit_idx_to_amps_per_volt(2),
                     amp_sens_unit_to_amps_per_volt("uA/V"));
    EXPECT_DOUBLE_EQ(amp_sens_unit_idx_to_amps_per_volt(3),
                     amp_sens_unit_to_amps_per_volt("mA/V"));
}

TEST(AmpSensUnits, OutOfRangeMenuIndexesReportMinusOne)
{
    EXPECT_DOUBLE_EQ(amp_sens_unit_idx_to_amps_per_volt(-1), -1.0);
    EXPECT_DOUBLE_EQ(amp_sens_unit_idx_to_amps_per_volt(4), -1.0);
    EXPECT_DOUBLE_EQ(amp_sens_unit_idx_to_amps_per_volt(99), -1.0);
}

TEST(AmpSensUnits, NumAndUnitCombined)
{
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt<double>(200.0, "nA/V"), 200.0 * 1.0e-9);
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt<double>(1.0, "uA/V"), 1.0e-6);
}

TEST(AmpSensUnits, AbsentNumOrUnitReportsMinusOne)
{
    // -1 is the "not recorded" sentinel on both halves
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt<double>(-1.0, "nA/V"), -1.0);
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt<double>(200.0, ""), -1.0);
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt<double>(-1.0, ""), -1.0);
}

TEST(AmpSensUnits, ZeroNumIsADistinctCaseFromAbsent)
{
    // A recorded sensitivity of 0 converts to 0 A/V, not to the -1 sentinel. Callers
    // gate on "> 0", so a zero amp is treated as unusable and the correction is
    // skipped rather than dividing by zero.
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt<double>(0.0, "nA/V"), 0.0);
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt_idx<double>(0.0, 1), 0.0);
}

TEST(AmpSensUnits, IndexedNumAndUnit)
{
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt_idx<double>(500.0, 0), 500.0e-12);
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt_idx<double>(-1.0, 1), -1.0);
    EXPECT_DOUBLE_EQ(amp_sens_to_amps_per_volt_idx<double>(5.0, 7), -1.0);
}

TEST(AmpSensUnits, FloatSpecialisation)
{
    EXPECT_FLOAT_EQ(amp_sens_to_amps_per_volt<float>(200.0f, "nA/V"), 200.0f * 1.0e-9f);
    EXPECT_FLOAT_EQ(amp_sens_to_amps_per_volt<float>(-1.0f, "nA/V"), -1.0f);
}

// ============================================================
// Amp_Sensitivity
// ============================================================

TEST(AmpSensitivity, DefaultIsAbsentOnBothSides)
{
    Amp_Sensitivity<double> a;
    EXPECT_FALSE(a.has_us_num());
    EXPECT_FALSE(a.has_ds_num());
    EXPECT_FALSE(a.has_us_unit());
    EXPECT_FALSE(a.has_ds_unit());
    EXPECT_DOUBLE_EQ(a.us_amps_per_volt(), -1.0);
    EXPECT_DOUBLE_EQ(a.ds_amps_per_volt(), -1.0);
}

TEST(AmpSensitivity, ClearRestoresTheAbsentState)
{
    Amp_Sensitivity<double> a;
    a.us_num = 200.0;
    a.us_unit = "nA/V";
    a.ds_num = 50.0;
    a.ds_unit = "uA/V";
    a.clear();
    EXPECT_DOUBLE_EQ(a.us_num, -1.0);
    EXPECT_DOUBLE_EQ(a.ds_num, -1.0);
    EXPECT_EQ(a.us_unit, "");
    EXPECT_EQ(a.ds_unit, "");
}

TEST(AmpSensitivity, HasNumAcceptsZeroButNotNegative)
{
    Amp_Sensitivity<double> a;
    a.us_num = 0.0;
    EXPECT_TRUE(a.has_us_num());
    a.us_num = -0.5;
    EXPECT_FALSE(a.has_us_num());
}

TEST(AmpSensitivity, AmpsPerVoltPerSide)
{
    Amp_Sensitivity<double> a;
    a.us_num = 200.0;
    a.us_unit = "nA/V";
    a.ds_num = 5.0;
    a.ds_unit = "uA/V";
    EXPECT_DOUBLE_EQ(a.us_amps_per_volt(), 200.0e-9);
    EXPECT_DOUBLE_EQ(a.ds_amps_per_volt(), 5.0e-6);
}

TEST(AmpSensitivity, OneSideKnownTheOtherAbsent)
{
    Amp_Sensitivity<double> a;
    a.us_num = 200.0;
    a.us_unit = "nA/V";
    EXPECT_GT(a.us_amps_per_volt(), 0.0);
    EXPECT_DOUBLE_EQ(a.ds_amps_per_volt(), -1.0);
}

TEST(AmpSensitivity, NumWithoutUnitIsUnusable)
{
    Amp_Sensitivity<double> a;
    a.us_num = 200.0;   // unit never arrived
    EXPECT_TRUE(a.has_us_num());
    EXPECT_FALSE(a.has_us_unit());
    EXPECT_DOUBLE_EQ(a.us_amps_per_volt(), -1.0);
}

TEST(AmpSensitivity, EqualityComparesAllFourFields)
{
    Amp_Sensitivity<double> a, b;
    EXPECT_TRUE(a == b);
    EXPECT_FALSE(a != b);

    a.us_num = 200.0; a.us_unit = "nA/V"; a.ds_num = 50.0; a.ds_unit = "nA/V";
    b = a;
    EXPECT_TRUE(a == b);

    b.ds_num = 51.0;
    EXPECT_FALSE(a == b);
    EXPECT_TRUE(a != b);

    b = a;
    b.us_unit = "uA/V";
    EXPECT_TRUE(a != b);
}

TEST(AmpSensitivity, EqualityIsNotPhysicalEquivalence)
{
    // 1000 nA/V and 1 uA/V are the same sensitivity but compare unequal; the csv
    // writer therefore refuses to apply a single correction across such standards.
    Amp_Sensitivity<double> a, b;
    a.us_num = 1000.0; a.us_unit = "nA/V";
    b.us_num = 1.0;    b.us_unit = "uA/V";
    EXPECT_TRUE(a != b);
    EXPECT_DOUBLE_EQ(a.us_amps_per_volt(), b.us_amps_per_volt());
}

// ============================================================
// Standard-vs-dataset amp normalization, exercised through the
// pieces the production code divides
// ============================================================

TEST(AmpNormalization, RatioIsStandardOverDataset)
{
    Amp_Sensitivity<double> standard, dataset;
    standard.us_num = 200.0; standard.us_unit = "nA/V";
    dataset.us_num  = 50.0;  dataset.us_unit  = "nA/V";

    const double factor = standard.us_amps_per_volt() / dataset.us_amps_per_volt();
    EXPECT_DOUBLE_EQ(factor, 4.0);
}

TEST(AmpNormalization, MatchingSettingsGiveUnity)
{
    Amp_Sensitivity<double> standard, dataset;
    standard.ds_num = 20.0; standard.ds_unit = "pA/V";
    dataset.ds_num  = 20.0; dataset.ds_unit  = "pA/V";
    EXPECT_DOUBLE_EQ(standard.ds_amps_per_volt() / dataset.ds_amps_per_volt(), 1.0);
}

TEST(AmpNormalization, CrossUnitSettingsStillCancel)
{
    Amp_Sensitivity<double> standard, dataset;
    standard.us_num = 1.0;    standard.us_unit = "uA/V";
    dataset.us_num  = 1000.0; dataset.us_unit  = "nA/V";
    EXPECT_DOUBLE_EQ(standard.us_amps_per_volt() / dataset.us_amps_per_volt(), 1.0);
}

TEST(AmpNormalization, MixedUnitsScaleByThePowerOfTen)
{
    Amp_Sensitivity<double> standard, dataset;
    standard.ds_num = 1.0; standard.ds_unit = "mA/V";
    dataset.ds_num  = 1.0; dataset.ds_unit  = "uA/V";
    EXPECT_DOUBLE_EQ(standard.ds_amps_per_volt() / dataset.ds_amps_per_volt(), 1000.0);
}

TEST(AmpNormalization, AbsentOnEitherSideIsDetectableBeforeDividing)
{
    // The production guard is "both > 0 or skip". Check both sentinels trip it.
    Amp_Sensitivity<double> standard, dataset;
    standard.us_num = 200.0; standard.us_unit = "nA/V";
    EXPECT_GT(standard.us_amps_per_volt(), 0.0);
    EXPECT_LE(dataset.us_amps_per_volt(), 0.0);

    dataset.us_num = 200.0; dataset.us_unit = "nA/V";
    standard.clear();
    EXPECT_LE(standard.us_amps_per_volt(), 0.0);
    EXPECT_GT(dataset.us_amps_per_volt(), 0.0);
}

TEST(AmpNormalization, ZeroSensitivityTripsTheSameGuardAsAbsent)
{
    Amp_Sensitivity<double> dataset;
    dataset.us_num = 0.0;
    dataset.us_unit = "nA/V";
    EXPECT_DOUBLE_EQ(dataset.us_amps_per_volt(), 0.0);
    EXPECT_FALSE(dataset.us_amps_per_volt() > 0.0);  // so no division by zero happens
}

TEST(AmpNormalization, StandardsCarryTheirOwnAmpsIndependently)
{
    // Each Quantification_Standard keeps the amps of its own scan; a standard taken
    // at a different gain must not leak into another.
    Quantification_Standard<double> a, b;
    a.amp_sens.us_num = 200.0; a.amp_sens.us_unit = "nA/V";
    b.amp_sens.us_num = 50.0;  b.amp_sens.us_unit = "nA/V";

    EXPECT_DOUBLE_EQ(a.amp_sens.us_amps_per_volt(), 200.0e-9);
    EXPECT_DOUBLE_EQ(b.amp_sens.us_amps_per_volt(), 50.0e-9);
    EXPECT_TRUE(a.amp_sens != b.amp_sens);
}

TEST(AmpNormalization, ConsistencyCheckAcrossSeveralStandards)
{
    // Mirrors the "do all standards agree" test in the csv writer: the first
    // standard seeds the value and any difference disables the correction.
    std::vector<Quantification_Standard<double>> standards(3);
    for (auto& s : standards)
    {
        s.amp_sens.us_num = 200.0;
        s.amp_sens.us_unit = "nA/V";
        s.amp_sens.ds_num = 20.0;
        s.amp_sens.ds_unit = "nA/V";
    }

    Amp_Sensitivity<double> first = standards.front().amp_sens;
    bool consistent = true;
    for (const auto& s : standards)
    {
        if (first != s.amp_sens)
        {
            consistent = false;
        }
    }
    EXPECT_TRUE(consistent);

    standards[2].amp_sens.ds_num = 21.0;
    consistent = true;
    for (const auto& s : standards)
    {
        if (first != s.amp_sens)
        {
            consistent = false;
        }
    }
    EXPECT_FALSE(consistent);
}
