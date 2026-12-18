// Unit tests for data_struct::Scaler_Lookup (src/data_struct/scaler_lookup.h/.cpp)
//
// Scaler_Lookup is a process-wide singleton holding, per beamline:
//   - a PV -> label map for plain scalers
//   - a PV -> label map for time-normalized scalers
//   - a time-PV -> clock map
//   - an ordered list of summed-scaler definitions
//
// Because the state is global, every test runs through a fixture that calls
// clear() before and after, and tests that care about beamline-map *keys* use
// their own unique beamline names: clear() wipes each beamline's contents but
// does not erase the beamline keys themselves (covered explicitly below).
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_scaler_lookup
//   ./bin/test_scaler_lookup

#include <gtest/gtest.h>

#include <string>
#include <unordered_map>
#include <vector>

#include "data_struct/scaler_lookup.h"
#include "core/defines.h"

using namespace data_struct;

namespace
{

class ScalerLookupTest : public ::testing::Test
{
protected:
    void SetUp() override { Scaler_Lookup::inst()->clear(); }
    void TearDown() override { Scaler_Lookup::inst()->clear(); }
};

} // namespace

// ============================================================
// Singleton
// ============================================================

TEST_F(ScalerLookupTest, InstIsNonNullAndStable)
{
    Scaler_Lookup* a = Scaler_Lookup::inst();
    Scaler_Lookup* b = Scaler_Lookup::inst();
    ASSERT_NE(a, nullptr);
    EXPECT_EQ(a, b);
}

TEST_F(ScalerLookupTest, StateIsSharedThroughTheSingleton)
{
    Scaler_Lookup::inst()->add_beamline_scaler("SharedBL", "US_IC", "PV:SHARED:1", false);

    std::string label;
    std::string beamline;
    bool normalized = true;
    // Fetch the instance again - it must observe the write above.
    EXPECT_TRUE(Scaler_Lookup::inst()->search_pv("PV:SHARED:1", label, normalized, beamline));
    EXPECT_EQ(label, "US_IC");
    EXPECT_FALSE(normalized);
    EXPECT_EQ(beamline, "SharedBL");
}

// ============================================================
// add_beamline_scaler / search_pv
// ============================================================

TEST_F(ScalerLookupTest, SearchPvFindsPlainScaler)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "DS_IC", "2idXRF:scaler1_cts1.B", false);

    std::string label = "untouched";
    std::string beamline = "untouched";
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("2idXRF:scaler1_cts1.B", label, normalized, beamline));
    EXPECT_EQ(label, "DS_IC");
    EXPECT_FALSE(normalized);
    EXPECT_EQ(beamline, "2-ID-E");
}

TEST_F(ScalerLookupTest, SearchPvFindsTimeNormalizedScaler)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "SR_Current", "S:SRcurrentAI", true);

    std::string label;
    std::string beamline;
    bool normalized = false;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("S:SRcurrentAI", label, normalized, beamline));
    EXPECT_EQ(label, "SR_Current");
    EXPECT_TRUE(normalized);
    EXPECT_EQ(beamline, "2-ID-E");
}

TEST_F(ScalerLookupTest, SearchPvUnknownReturnsFalseAndLeavesOutputsAlone)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "DS_IC", "PV:KNOWN", false);

    std::string label = "sentinel_label";
    std::string beamline = "sentinel_beamline";
    bool normalized = true;

    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("PV:MISSING", label, normalized, beamline));
    EXPECT_EQ(label, "sentinel_label");
    EXPECT_EQ(beamline, "sentinel_beamline");
    EXPECT_TRUE(normalized);
}

TEST_F(ScalerLookupTest, SearchPvOnEmptyLookupReturnsFalse)
{
    std::string label;
    std::string beamline;
    bool normalized = false;
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("anything", label, normalized, beamline));
}

TEST_F(ScalerLookupTest, SearchPvIsCaseAndWhitespaceSensitive)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "DS_IC", "PV:Mixed:Case", false);

    std::string label;
    std::string beamline;
    bool normalized = false;

    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("pv:mixed:case", label, normalized, beamline));
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv(" PV:Mixed:Case", label, normalized, beamline));
    EXPECT_TRUE(Scaler_Lookup::inst()->search_pv("PV:Mixed:Case", label, normalized, beamline));
}

TEST_F(ScalerLookupTest, EmptyPvAndLabelAreStoredVerbatim)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "", "", false);

    std::string label = "sentinel";
    std::string beamline;
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("", label, normalized, beamline));
    EXPECT_EQ(label, "");
    EXPECT_FALSE(normalized);
}

TEST_F(ScalerLookupTest, RegisteringSamePvTwiceKeepsTheLastLabel)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "First", "PV:DUP", false);
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "Second", "PV:DUP", false);

    std::string label;
    std::string beamline;
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:DUP", label, normalized, beamline));
    EXPECT_EQ(label, "Second");
}

TEST_F(ScalerLookupTest, TimeNormalizedMapIsSearchedBeforePlainMap)
{
    // The same PV registered in both maps of one beamline: search_pv checks the
    // time-normalized map first, so that entry wins.
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "PlainLabel", "PV:BOTH", false);
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "NormalizedLabel", "PV:BOTH", true);

    std::string label;
    std::string beamline;
    bool normalized = false;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:BOTH", label, normalized, beamline));
    EXPECT_EQ(label, "NormalizedLabel");
    EXPECT_TRUE(normalized);
}

TEST_F(ScalerLookupTest, TheTwoMapsAreIndependentPerPv)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "Plain", "PV:PLAIN", false);
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "Norm", "PV:NORM", true);

    std::string label;
    std::string beamline;
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:PLAIN", label, normalized, beamline));
    EXPECT_EQ(label, "Plain");
    EXPECT_FALSE(normalized);

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:NORM", label, normalized, beamline));
    EXPECT_EQ(label, "Norm");
    EXPECT_TRUE(normalized);
}

TEST_F(ScalerLookupTest, GeneralBeamlineMatchDoesNotSetOutBeamline)
{
    // A hit on STR_GENERAL_BEAMLINE deliberately leaves out_beamline alone so a
    // caller can keep whatever beamline it had already determined.
    Scaler_Lookup::inst()->add_beamline_scaler(STR_GENERAL_BEAMLINE, "US_IC", "PV:GENERAL", false);

    std::string label;
    std::string beamline = "caller_supplied";
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:GENERAL", label, normalized, beamline));
    EXPECT_EQ(label, "US_IC");
    EXPECT_FALSE(normalized);
    EXPECT_EQ(beamline, "caller_supplied");
}

TEST_F(ScalerLookupTest, SeparateBeamlinesKeepSeparatePvTables)
{
    Scaler_Lookup::inst()->add_beamline_scaler("BL_A", "LabelA", "PV:A", false);
    Scaler_Lookup::inst()->add_beamline_scaler("BL_B", "LabelB", "PV:B", false);

    std::string label;
    std::string beamline;
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:A", label, normalized, beamline));
    EXPECT_EQ(label, "LabelA");
    EXPECT_EQ(beamline, "BL_A");

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:B", label, normalized, beamline));
    EXPECT_EQ(label, "LabelB");
    EXPECT_EQ(beamline, "BL_B");
}

TEST_F(ScalerLookupTest, DuplicatePvAcrossBeamlinesResolvesInBeamlineNameOrder)
{
    // _beamline_map is a std::map, so iteration is lexicographic by beamline
    // name and the alphabetically first beamline wins a duplicate PV.
    Scaler_Lookup::inst()->add_beamline_scaler("ZZZ_BL", "FromZ", "PV:SHARED", false);
    Scaler_Lookup::inst()->add_beamline_scaler("AAA_BL", "FromA", "PV:SHARED", false);

    std::string label;
    std::string beamline;
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:SHARED", label, normalized, beamline));
    EXPECT_EQ(label, "FromA");
    EXPECT_EQ(beamline, "AAA_BL");
}

// ============================================================
// add_timing_info / search_for_timing_info
// ============================================================

TEST_F(ScalerLookupTest, SearchTimingInfoVectorFindsRegisteredPv)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "2idXRF:scaler1.TP", 25000000.0);

    std::string pv;
    std::string beamline;
    double clock = -1.0;

    std::vector<std::string> pvs = {"PV:OTHER", "2idXRF:scaler1.TP", "PV:ANOTHER"};
    ASSERT_TRUE(Scaler_Lookup::inst()->search_for_timing_info(pvs, pv, clock, beamline));
    EXPECT_EQ(pv, "2idXRF:scaler1.TP");
    EXPECT_DOUBLE_EQ(clock, 25000000.0);
    EXPECT_EQ(beamline, "2-ID-E");
}

TEST_F(ScalerLookupTest, SearchTimingInfoVectorUnknownReturnsFalse)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME", 1000.0);

    std::string pv = "sentinel";
    std::string beamline = "sentinel";
    double clock = -1.0;

    std::vector<std::string> pvs = {"PV:NOPE", "PV:ALSO_NOPE"};
    EXPECT_FALSE(Scaler_Lookup::inst()->search_for_timing_info(pvs, pv, clock, beamline));
    EXPECT_EQ(pv, "sentinel");
    EXPECT_EQ(beamline, "sentinel");
    EXPECT_DOUBLE_EQ(clock, -1.0);
}

TEST_F(ScalerLookupTest, SearchTimingInfoVectorEmptyListReturnsFalse)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME", 1000.0);

    std::string pv;
    std::string beamline;
    double clock = 0.0;
    std::vector<std::string> pvs;
    EXPECT_FALSE(Scaler_Lookup::inst()->search_for_timing_info(pvs, pv, clock, beamline));
}

TEST_F(ScalerLookupTest, SearchTimingInfoVectorPrefersEarlierPvInTheList)
{
    // The outer loop is over the caller's pv_list, so list order - not beamline
    // order - decides which of two registered PVs is returned.
    Scaler_Lookup::inst()->add_timing_info("BL_1", "PV:TIME_1", 1.0);
    Scaler_Lookup::inst()->add_timing_info("BL_2", "PV:TIME_2", 2.0);

    std::string pv;
    std::string beamline;
    double clock = 0.0;

    std::vector<std::string> pvs = {"PV:TIME_2", "PV:TIME_1"};
    ASSERT_TRUE(Scaler_Lookup::inst()->search_for_timing_info(pvs, pv, clock, beamline));
    EXPECT_EQ(pv, "PV:TIME_2");
    EXPECT_DOUBLE_EQ(clock, 2.0);
    EXPECT_EQ(beamline, "BL_2");
}

TEST_F(ScalerLookupTest, SearchTimingInfoMapFindsRegisteredPv)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME_MAP", 1e7);

    std::string pv;
    std::string beamline;
    double clock = -1.0;

    // Only one entry can match, so the unordered_map iteration order cannot
    // make this test flaky.
    std::unordered_map<std::string, double> pv_map;
    pv_map["PV:TIME_MAP"] = 0.0;
    pv_map["PV:UNRELATED"] = 0.0;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_for_timing_info(pv_map, pv, clock, beamline));
    EXPECT_EQ(pv, "PV:TIME_MAP");
    EXPECT_DOUBLE_EQ(clock, 1e7);
    EXPECT_EQ(beamline, "2-ID-E");
}

TEST_F(ScalerLookupTest, SearchTimingInfoMapUnknownReturnsFalse)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME_MAP", 1e7);

    std::string pv = "sentinel";
    std::string beamline = "sentinel";
    double clock = -1.0;

    std::unordered_map<std::string, double> pv_map;
    pv_map["PV:NOPE"] = 3.0;

    EXPECT_FALSE(Scaler_Lookup::inst()->search_for_timing_info(pv_map, pv, clock, beamline));
    EXPECT_EQ(pv, "sentinel");
    EXPECT_DOUBLE_EQ(clock, -1.0);
}

TEST_F(ScalerLookupTest, SearchTimingInfoMapEmptyReturnsFalse)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME_MAP", 1e7);

    std::string pv;
    std::string beamline;
    double clock = 0.0;
    std::unordered_map<std::string, double> pv_map;
    EXPECT_FALSE(Scaler_Lookup::inst()->search_for_timing_info(pv_map, pv, clock, beamline));
}

TEST_F(ScalerLookupTest, TimingInfoIsOverwrittenForTheSamePv)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME", 1000.0);
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME", 2000.0);

    std::string pv;
    std::string beamline;
    double clock = 0.0;
    std::vector<std::string> pvs = {"PV:TIME"};

    ASSERT_TRUE(Scaler_Lookup::inst()->search_for_timing_info(pvs, pv, clock, beamline));
    EXPECT_DOUBLE_EQ(clock, 2000.0);
}

TEST_F(ScalerLookupTest, TimingPvsAreNotVisibleToSearchPv)
{
    Scaler_Lookup::inst()->add_timing_info("2-ID-E", "PV:TIME_ONLY", 1000.0);

    std::string label;
    std::string beamline;
    bool normalized = false;
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("PV:TIME_ONLY", label, normalized, beamline));
}

TEST_F(ScalerLookupTest, ScalerPvsAreNotVisibleToSearchForTimingInfo)
{
    Scaler_Lookup::inst()->add_beamline_scaler("2-ID-E", "US_IC", "PV:SCALER_ONLY", false);

    std::string pv;
    std::string beamline;
    double clock = 0.0;
    std::vector<std::string> pvs = {"PV:SCALER_ONLY"};
    EXPECT_FALSE(Scaler_Lookup::inst()->search_for_timing_info(pvs, pv, clock, beamline));
}

// ============================================================
// add_summed_scaler / get_summed_scaler_list
// ============================================================

TEST_F(ScalerLookupTest, SummedScalerListIsReturnedInInsertionOrder)
{
    Scaler_Lookup::inst()->add_summed_scaler("SumBL1", "US_IC_SUM", {"a", "b", "c"});
    Scaler_Lookup::inst()->add_summed_scaler("SumBL1", "DS_IC_SUM", {"d"});

    const std::vector<struct Summed_Scaler>* list =
        Scaler_Lookup::inst()->get_summed_scaler_list("SumBL1");

    ASSERT_NE(list, nullptr);
    ASSERT_EQ(list->size(), (size_t)2);
    EXPECT_EQ(list->at(0).scaler_name, "US_IC_SUM");
    ASSERT_EQ(list->at(0).scalers_to_sum.size(), (size_t)3);
    EXPECT_EQ(list->at(0).scalers_to_sum[0], "a");
    EXPECT_EQ(list->at(0).scalers_to_sum[1], "b");
    EXPECT_EQ(list->at(0).scalers_to_sum[2], "c");
    EXPECT_EQ(list->at(1).scaler_name, "DS_IC_SUM");
    ASSERT_EQ(list->at(1).scalers_to_sum.size(), (size_t)1);
    EXPECT_EQ(list->at(1).scalers_to_sum[0], "d");
}

TEST_F(ScalerLookupTest, SummedScalerDuplicateLabelsAreAppendedNotMerged)
{
    Scaler_Lookup::inst()->add_summed_scaler("SumBL2", "SAME", {"a"});
    Scaler_Lookup::inst()->add_summed_scaler("SumBL2", "SAME", {"b"});

    const std::vector<struct Summed_Scaler>* list =
        Scaler_Lookup::inst()->get_summed_scaler_list("SumBL2");
    ASSERT_NE(list, nullptr);
    EXPECT_EQ(list->size(), (size_t)2);
}

TEST_F(ScalerLookupTest, SummedScalerEmptySourceListIsAllowed)
{
    Scaler_Lookup::inst()->add_summed_scaler("SumBL3", "EMPTY", {});

    const std::vector<struct Summed_Scaler>* list =
        Scaler_Lookup::inst()->get_summed_scaler_list("SumBL3");
    ASSERT_NE(list, nullptr);
    ASSERT_EQ(list->size(), (size_t)1);
    EXPECT_EQ(list->at(0).scaler_name, "EMPTY");
    EXPECT_TRUE(list->at(0).scalers_to_sum.empty());
}

TEST_F(ScalerLookupTest, SummedScalerListsAreScopedPerBeamline)
{
    Scaler_Lookup::inst()->add_summed_scaler("SumBL_A", "A_SUM", {"a"});
    Scaler_Lookup::inst()->add_summed_scaler("SumBL_B", "B_SUM", {"b"});

    const std::vector<struct Summed_Scaler>* la =
        Scaler_Lookup::inst()->get_summed_scaler_list("SumBL_A");
    const std::vector<struct Summed_Scaler>* lb =
        Scaler_Lookup::inst()->get_summed_scaler_list("SumBL_B");

    ASSERT_NE(la, nullptr);
    ASSERT_NE(lb, nullptr);
    ASSERT_EQ(la->size(), (size_t)1);
    ASSERT_EQ(lb->size(), (size_t)1);
    EXPECT_EQ(la->at(0).scaler_name, "A_SUM");
    EXPECT_EQ(lb->at(0).scaler_name, "B_SUM");
}

TEST_F(ScalerLookupTest, GetSummedScalerListForUnknownBeamlineReturnsNull)
{
    // A beamline name no other test in this file registers.
    EXPECT_EQ(Scaler_Lookup::inst()->get_summed_scaler_list("NeverRegisteredBeamline"), nullptr);
}

TEST_F(ScalerLookupTest, AddingAnyEntryCreatesTheBeamlineEntry)
{
    // add_beamline_scaler() default-constructs the BeamLine, so the (empty)
    // summed-scaler list becomes reachable even though none was ever added.
    Scaler_Lookup::inst()->add_beamline_scaler("CreatedByScaler", "L", "PV:CREATE", false);

    const std::vector<struct Summed_Scaler>* list =
        Scaler_Lookup::inst()->get_summed_scaler_list("CreatedByScaler");
    ASSERT_NE(list, nullptr);
    EXPECT_TRUE(list->empty());
}

// ============================================================
// clear()
// ============================================================

TEST_F(ScalerLookupTest, ClearRemovesAllLookupEntries)
{
    Scaler_Lookup::inst()->add_beamline_scaler("ClearBL", "L1", "PV:C1", false);
    Scaler_Lookup::inst()->add_beamline_scaler("ClearBL", "L2", "PV:C2", true);
    Scaler_Lookup::inst()->add_timing_info("ClearBL", "PV:CT", 500.0);
    Scaler_Lookup::inst()->add_summed_scaler("ClearBL", "CSUM", {"x"});

    Scaler_Lookup::inst()->clear();

    std::string label;
    std::string beamline;
    bool normalized = false;
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("PV:C1", label, normalized, beamline));
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("PV:C2", label, normalized, beamline));

    std::string pv;
    double clock = 0.0;
    std::vector<std::string> pvs = {"PV:CT"};
    EXPECT_FALSE(Scaler_Lookup::inst()->search_for_timing_info(pvs, pv, clock, beamline));

    const std::vector<struct Summed_Scaler>* list =
        Scaler_Lookup::inst()->get_summed_scaler_list("ClearBL");
    ASSERT_NE(list, nullptr);
    EXPECT_TRUE(list->empty());
}

TEST_F(ScalerLookupTest, ClearKeepsBeamlineKeysSoListsBecomeEmptyNotNull)
{
    // Documented consequence of clear() only wiping each BeamLine's members:
    // get_summed_scaler_list() still returns a (now empty) vector afterwards,
    // never nullptr, for any beamline that was ever registered.
    Scaler_Lookup::inst()->add_summed_scaler("ClearKeyBL", "S", {"x"});
    ASSERT_NE(Scaler_Lookup::inst()->get_summed_scaler_list("ClearKeyBL"), nullptr);

    Scaler_Lookup::inst()->clear();

    const std::vector<struct Summed_Scaler>* list =
        Scaler_Lookup::inst()->get_summed_scaler_list("ClearKeyBL");
    ASSERT_NE(list, nullptr);
    EXPECT_TRUE(list->empty());
}

TEST_F(ScalerLookupTest, ClearOnEmptyLookupIsSafeAndRepeatable)
{
    Scaler_Lookup::inst()->clear();
    Scaler_Lookup::inst()->clear();

    std::string label;
    std::string beamline;
    bool normalized = false;
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("anything", label, normalized, beamline));
}

TEST_F(ScalerLookupTest, EntriesCanBeReAddedAfterClear)
{
    Scaler_Lookup::inst()->add_beamline_scaler("ReAddBL", "L", "PV:READD", false);
    Scaler_Lookup::inst()->clear();
    Scaler_Lookup::inst()->add_beamline_scaler("ReAddBL", "L2", "PV:READD", false);

    std::string label;
    std::string beamline;
    bool normalized = true;
    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:READD", label, normalized, beamline));
    EXPECT_EQ(label, "L2");
}

// ============================================================
// add_override_beamline_scaler
// ============================================================

TEST_F(ScalerLookupTest, OverrideAddsTheScalerWhenNothingWasRegistered)
{
    Scaler_Lookup::inst()->add_override_beamline_scaler("OvrBL", "US_IC", "PV:OVR_NEW", false);

    std::string label;
    std::string beamline;
    bool normalized = true;
    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:OVR_NEW", label, normalized, beamline));
    EXPECT_EQ(label, "US_IC");
    EXPECT_FALSE(normalized);
    EXPECT_EQ(beamline, "OvrBL");
}

TEST_F(ScalerLookupTest, OverrideAddsTimeNormalizedScaler)
{
    Scaler_Lookup::inst()->add_override_beamline_scaler("OvrBL", "SRC", "PV:OVR_NORM", true);

    std::string label;
    std::string beamline;
    bool normalized = false;
    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:OVR_NORM", label, normalized, beamline));
    EXPECT_EQ(label, "SRC");
    EXPECT_TRUE(normalized);
}

TEST_F(ScalerLookupTest, OverrideReplacesTheLabelWhenReusingTheSamePv)
{
    Scaler_Lookup::inst()->add_beamline_scaler("OvrBL", "Old", "PV:OVR_SAME", false);
    Scaler_Lookup::inst()->add_override_beamline_scaler("OvrBL", "New", "PV:OVR_SAME", false);

    std::string label;
    std::string beamline;
    bool normalized = true;
    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:OVR_SAME", label, normalized, beamline));
    EXPECT_EQ(label, "New");
}

TEST_F(ScalerLookupTest, OverrideOnlyRemovesPvsForTheLabelBeingOverridden)
{
    // The erase is by label, so other labels in the same map - and the whole
    // other (time-normalized) map - must be left alone. Before the fix the
    // non-time-normalized branch walked time_normalized_scaler_pv_label_map
    // while erasing from scaler_pv_label_map, i.e. the wrong container.
    Scaler_Lookup::inst()->add_beamline_scaler("OvrBL", "US_IC", "PV:OVR_OLD", false);
    Scaler_Lookup::inst()->add_beamline_scaler("OvrBL", "DS_IC", "PV:OVR_OTHER", false);
    Scaler_Lookup::inst()->add_beamline_scaler("OvrBL", "US_IC", "PV:OVR_NORM_KEEP", true);

    Scaler_Lookup::inst()->add_override_beamline_scaler("OvrBL", "US_IC", "PV:OVR_REPL", false);

    std::string label;
    std::string beamline;
    bool normalized = true;

    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:OVR_REPL", label, normalized, beamline));
    EXPECT_EQ(label, "US_IC");
    EXPECT_FALSE(normalized);

    // The superseded PV for US_IC is gone...
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("PV:OVR_OLD", label, normalized, beamline));

    // ...but a different label in the same map survives...
    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:OVR_OTHER", label, normalized, beamline));
    EXPECT_EQ(label, "DS_IC");

    // ...and so does the same label in the time-normalized map.
    ASSERT_TRUE(Scaler_Lookup::inst()->search_pv("PV:OVR_NORM_KEEP", label, normalized, beamline));
    EXPECT_EQ(label, "US_IC");
    EXPECT_TRUE(normalized);
}

// REGRESSION (fixed in src/data_struct/scaler_lookup.cpp):
// add_override_beamline_scaler used to try to drop the label's previous PV with
//   map.erase(scaler_label)
// but both maps are keyed by *PV*, not by label, so the erase almost never
// matched anything. The non-time-normalized branch additionally iterated
// time_normalized_scaler_pv_label_map while erasing from scaler_pv_label_map,
// so it looped over the wrong container entirely. The net effect was that
// "override" behaved exactly like add_beamline_scaler and the superseded PV
// kept resolving to the overridden label.
// It now erases by value with std::erase_if on the correct map before inserting.
TEST_F(ScalerLookupTest, OverrideRemovesThePreviousPvForThatLabel)
{
    Scaler_Lookup::inst()->add_beamline_scaler("OvrBugBL", "US_IC", "PV:BUG_OLD", false);
    Scaler_Lookup::inst()->add_override_beamline_scaler("OvrBugBL", "US_IC", "PV:BUG_NEW", false);

    std::string label;
    std::string beamline;
    bool normalized = true;

    EXPECT_TRUE(Scaler_Lookup::inst()->search_pv("PV:BUG_NEW", label, normalized, beamline));
    // The old PV no longer maps to US_IC.
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("PV:BUG_OLD", label, normalized, beamline));
}

// Same fix, time-normalized map.
TEST_F(ScalerLookupTest, OverrideRemovesThePreviousTimeNormalizedPvForThatLabel)
{
    Scaler_Lookup::inst()->add_beamline_scaler("OvrBugBL2", "SRC", "PV:BUG_NORM_OLD", true);
    Scaler_Lookup::inst()->add_override_beamline_scaler("OvrBugBL2", "SRC", "PV:BUG_NORM_NEW", true);

    std::string label;
    std::string beamline;
    bool normalized = false;

    EXPECT_TRUE(Scaler_Lookup::inst()->search_pv("PV:BUG_NORM_NEW", label, normalized, beamline));
    EXPECT_FALSE(Scaler_Lookup::inst()->search_pv("PV:BUG_NORM_OLD", label, normalized, beamline));
}
