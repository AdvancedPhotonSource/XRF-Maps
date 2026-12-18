// Unit tests for the APS import helpers:
//   src/io/file/aps/aps_fit_params_import.h  (maps_fit_parameters_override.txt)
//   src/io/file/aps/aps_roi.{h,cpp}          (v9 binary ROI masks, v10 JSON ROIs)
//
// Every input is written by the test itself into a temp directory; nothing is
// read from reference/ or test/2_ID_E_dataset at runtime. The override-file
// excerpts below follow the layout of reference/override_parameters/*.txt.

#include <gtest/gtest.h>

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "io/file/aps/aps_fit_params_import.h"
#include "io/file/aps/aps_roi.h"
#include "data_struct/params_override.h"
#include "data_struct/element_info.h"
#include "data_struct/scaler_lookup.h"
#include "data_struct/spectra.h"

namespace fs = std::filesystem;
using namespace io::file::aps;

// ============================================================
// Fixture
// ============================================================

class APS_Import_Test : public ::testing::Test
{
protected:
    fs::path tmp_dir;

    void SetUp() override
    {
        tmp_dir = fs::temp_directory_path() / "xrf_aps_import_tests";
        std::error_code ec;
        fs::remove_all(tmp_dir, ec);
        fs::create_directories(tmp_dir);
        // The Element_Info_Map constructor already generates the default
        // elements; touching inst() here makes the dependency explicit.
        ASSERT_NE(data_struct::Element_Info_Map<float>::inst(), nullptr);
    }

    void TearDown() override
    {
        std::error_code ec;
        fs::remove_all(tmp_dir, ec);
    }

    std::string tmp(const std::string& name) const
    {
        return (tmp_dir / name).string();
    }

    std::string write_text(const std::string& name, const std::string& content) const
    {
        std::string path = tmp(name);
        std::ofstream out(path, std::ios::binary);
        out << content;
        out.close();
        return path;
    }

    static void write_be32(std::ofstream& out, uint32_t v)
    {
        char b[4];
        b[0] = static_cast<char>((v >> 24) & 0xFF);
        b[1] = static_cast<char>((v >> 16) & 0xFF);
        b[2] = static_cast<char>((v >> 8) & 0xFF);
        b[3] = static_cast<char>(v & 0xFF);
        out.write(b, 4);
    }

    // width, height then width*height big-endian masks, exactly what
    // load_v9_rois byte-swaps back.
    std::string write_v9(const std::string& name,
                         uint32_t width,
                         uint32_t height,
                         const std::vector<uint32_t>& masks,
                         size_t truncate_values = 0) const
    {
        std::string path = tmp(name);
        std::ofstream out(path, std::ios::binary);
        write_be32(out, width);
        write_be32(out, height);
        size_t count = masks.size();
        if (truncate_values > 0 && truncate_values < count)
        {
            count = truncate_values;
        }
        for (size_t i = 0; i < count; ++i)
        {
            write_be32(out, masks[i]);
        }
        out.close();
        return path;
    }
};

// A minimal but complete-enough override file. Only the tags a given test
// cares about matter; the others exercise the "recognized and ignored" paths.
static const char* kMinimalOverride =
    "   this is a comment line that has no colon and must be ignored\n"
    "VERSION: 5.00000\n"
    "DATE: \n"
    "DETECTOR_ELEMENTS:       1\n"
    "\n"
    "CAL_OFFSET_[E_OFFSET]: -0.0041840752\n"
    "CAL_OFFSET_[E_OFFSET]_MAX: 0.5\n"
    "CAL_OFFSET_[E_OFFSET]_MIN: -0.5\n"
    "CAL_SLOPE_[E_LINEAR]: 0.0099411\n"
    "CAL_QUAD_[E_QUADRATIC]: 0.0\n"
    "FWHM_OFFSET: 0.12\n"
    "FWHM_FANOPRIME: 0.00012\n"
    "COHERENT_SCT_ENERGY: 10.0\n"
    "\n";

// ============================================================
// translate_sens_num
// ============================================================

TEST_F(APS_Import_Test, TranslateSensNum_KnownIndices)
{
    EXPECT_FLOAT_EQ(translate_sens_num<float>("0"), 1.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("1"), 2.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("2"), 5.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("3"), 10.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("4"), 20.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("5"), 50.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("6"), 100.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("7"), 200.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("8"), 500.0f);
}

TEST_F(APS_Import_Test, TranslateSensNum_UnknownReturnsMinusOne)
{
    EXPECT_FLOAT_EQ(translate_sens_num<float>("9"), -1.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>(""), -1.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>("garbage"), -1.0f);
    EXPECT_FLOAT_EQ(translate_sens_num<float>(" 0"), -1.0f) << "comparison is exact";
}

TEST_F(APS_Import_Test, TranslateSensNum_DoubleInstantiation)
{
    EXPECT_DOUBLE_EQ(translate_sens_num<double>("8"), 500.0);
    EXPECT_DOUBLE_EQ(translate_sens_num<double>("x"), -1.0);
}

// ============================================================
// translate_sens_unit
// ============================================================

TEST_F(APS_Import_Test, TranslateSensUnit_KnownAndUnknown)
{
    EXPECT_EQ(translate_sens_unit("0"), "pA/V");
    EXPECT_EQ(translate_sens_unit("1"), "nA/V");
    EXPECT_EQ(translate_sens_unit("2"), "uA/V");
    EXPECT_EQ(translate_sens_unit("3"), "mA/V");
    EXPECT_EQ(translate_sens_unit("4"), "");
    EXPECT_EQ(translate_sens_unit(""), "");
    EXPECT_EQ(translate_sens_unit("pA/V"), "");
}

// ============================================================
// init_tags
// ============================================================

TEST_F(APS_Import_Test, InitTags_ContainsBaseTagsAndAllSuffixes)
{
    auto tags = init_tags<float>();

    ASSERT_TRUE(tags.contains("CAL_OFFSET_[E_OFFSET]"));
    EXPECT_EQ(tags.at("CAL_OFFSET_[E_OFFSET]"), STR_ENERGY_OFFSET);

    for (const std::string suffix : { "_MIN", "_MAX", "_STEPSIZE", "_FITTING" })
    {
        const std::string key = "CAL_OFFSET_[E_OFFSET]" + suffix;
        ASSERT_TRUE(tags.contains(key)) << key;
        EXPECT_EQ(tags.at(key), STR_ENERGY_OFFSET) << key;
    }
}

TEST_F(APS_Import_Test, InitTags_ContainsLowerCaseAliases)
{
    auto tags = init_tags<float>();
    EXPECT_EQ(tags.at("e_offset"), STR_ENERGY_OFFSET);
    EXPECT_EQ(tags.at("e_linear"), STR_ENERGY_SLOPE);
    EXPECT_EQ(tags.at("e_quadratic"), STR_ENERGY_QUADRATIC);
    EXPECT_EQ(tags.at("snip_width"), STR_SNIP_WIDTH);
}

TEST_F(APS_Import_Test, InitTags_ContainsExtrasWithoutSuffixes)
{
    auto tags = init_tags<float>();
    EXPECT_EQ(tags.at("SI_ESCAPE_FACTOR"), STR_SI_ESCAPE);
    EXPECT_EQ(tags.at("GE_ESCAPE_FACTOR"), STR_GE_ESCAPE);
    EXPECT_EQ(tags.at("LINEAR_ESCAPE_FACTOR"), STR_ESCAPE_LINEAR);
    EXPECT_EQ(tags.at("MAX_ENERGY_TO_FIT"), STR_MAX_ENERGY_TO_FIT);
    EXPECT_EQ(tags.at("MIN_ENERGY_TO_FIT"), STR_MIN_ENERGY_TO_FIT);

    EXPECT_FALSE(tags.contains("MAX_ENERGY_TO_FIT_MIN"));
    EXPECT_FALSE(tags.contains("SI_ESCAPE_FACTOR_FITTING"));
}

TEST_F(APS_Import_Test, InitTags_UnknownKeyIsAbsent)
{
    auto tags = init_tags<float>();
    EXPECT_FALSE(tags.contains("TOTALLY_MADE_UP_TAG"));
    EXPECT_FALSE(tags.contains(""));
}

TEST_F(APS_Import_Test, InitTags_SizeMatchesFiveVariantsPlusFiveExtras)
{
    auto tags = init_tags<float>();
    EXPECT_EQ(tags.size(), (BASE_FILE_TAGS_TRANSLATION.size() * 5) + 5);
}

// ============================================================
// load_parameters_override - error paths
// ============================================================

TEST_F(APS_Import_Test, LoadOverride_NonExistentFile_ReturnsFalse)
{
    data_struct::Params_Override<float> po;
    EXPECT_FALSE(load_parameters_override<float>(tmp("missing_override.txt"), po));
    EXPECT_EQ(po.fit_params.size(), 0u);
}

TEST_F(APS_Import_Test, LoadOverride_DirectoryPath_ReturnsFalse)
{
    data_struct::Params_Override<float> po;
    EXPECT_FALSE(load_parameters_override<float>(tmp_dir.string(), po));
}

TEST_F(APS_Import_Test, LoadOverride_EmptyFile_ReturnsFalse)
{
    std::string path = write_text("empty.txt", "");
    data_struct::Params_Override<float> po;
    EXPECT_FALSE(load_parameters_override<float>(path, po))
        << "a file that yields no fit parameters is a failure";
}

TEST_F(APS_Import_Test, LoadOverride_OnlyCommentsAndBlankLines_ReturnsFalse)
{
    std::string path = write_text("comments.txt",
        "   this is prose, not a tag\n"
        "\n"
        "\r\n"
        "   another comment\n");
    data_struct::Params_Override<float> po;
    EXPECT_FALSE(load_parameters_override<float>(path, po));
    EXPECT_EQ(po.fit_params.size(), 0u);
}

TEST_F(APS_Import_Test, LoadOverride_UnknownKeywordIsIgnored)
{
    std::string path = write_text("unknown.txt",
        std::string(kMinimalOverride) + "COMPLETELY_UNKNOWN_TAG: 1234\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FALSE(po.fit_params.contains("COMPLETELY_UNKNOWN_TAG"));
    // The known tags around it still loaded.
    EXPECT_TRUE(po.fit_params.contains(STR_ENERGY_OFFSET));
}

TEST_F(APS_Import_Test, LoadOverride_KeywordWithMissingValue_ParamExistsAtDefault)
{
    // "FWHM_OFFSET:" with no value: parse_input_real throws, the per-line
    // catch swallows it, and the parameter is left at its default value.
    std::string path = write_text("missing_value.txt",
        std::string(kMinimalOverride) + "GAMMA_OFFSET:\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    ASSERT_TRUE(po.fit_params.contains(STR_GAMMA_OFFSET));
    EXPECT_TRUE(std::isnan(po.fit_params.at(STR_GAMMA_OFFSET).value))
        << "the parameter is registered but keeps Fit_Param's NaN default";
    EXPECT_EQ(po.fit_params.at(STR_GAMMA_OFFSET).bound_type, E_Bound_Type::NOT_INIT);
    // Parsing continued past the bad line.
    EXPECT_TRUE(po.fit_params.contains(STR_COHERENT_SCT_ENERGY));
}

TEST_F(APS_Import_Test, LoadOverride_NonNumericValue_DoesNotAbortParsing)
{
    std::string path = write_text("bad_number.txt",
        "CAL_OFFSET_[E_OFFSET]: not_a_number\n"
        "CAL_SLOPE_[E_LINEAR]: 0.01\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_SLOPE).value, 0.01f);
}

TEST_F(APS_Import_Test, LoadOverride_LineWithoutColon_IsIgnored)
{
    std::string path = write_text("no_colon.txt",
        "CAL_OFFSET_[E_OFFSET] 0.5\n"
        "CAL_SLOPE_[E_LINEAR]: 0.01\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FALSE(po.fit_params.contains(STR_ENERGY_OFFSET));
    EXPECT_TRUE(po.fit_params.contains(STR_ENERGY_SLOPE));
}

// ============================================================
// load_parameters_override - fit parameter values
// ============================================================

TEST_F(APS_Import_Test, LoadOverride_ReadsValueMinMax)
{
    std::string path = write_text("values.txt", kMinimalOverride);
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    ASSERT_TRUE(po.fit_params.contains(STR_ENERGY_OFFSET));
    EXPECT_NEAR(po.fit_params.at(STR_ENERGY_OFFSET).value, -0.0041840752f, 1e-9f);
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).max_val, 0.5f);
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).min_val, -0.5f);

    EXPECT_NEAR(po.fit_params.at(STR_ENERGY_SLOPE).value, 0.0099411f, 1e-9f);
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_FWHM_OFFSET).value, 0.12f);
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_COHERENT_SCT_ENERGY).value, 10.0f);
}

TEST_F(APS_Import_Test, LoadOverride_ReadsStepSize)
{
    std::string path = write_text("step.txt",
        "FWHM_OFFSET: 0.12\n"
        "FWHM_OFFSET_STEPSIZE: 0.004\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_FWHM_OFFSET).step_size, 0.004f);
}

TEST_F(APS_Import_Test, LoadOverride_ReadsEveryBoundType)
{
    std::string path = write_text("bounds.txt",
        "CAL_OFFSET_[E_OFFSET]: 0.0\n"
        "CAL_OFFSET_[E_OFFSET]_FITTING: " + STR_FIXED + "\n"
        "CAL_SLOPE_[E_LINEAR]: 0.01\n"
        "CAL_SLOPE_[E_LINEAR]_FITTING: " + STR_LIMITED_LO_HI + "\n"
        "FWHM_OFFSET: 0.1\n"
        "FWHM_OFFSET_FITTING: " + STR_LIMITED_LO + "\n"
        "FWHM_FANOPRIME: 0.0001\n"
        "FWHM_FANOPRIME_FITTING: " + STR_LIMITED_HI + "\n"
        "COMPTON_ANGLE: 90\n"
        "COMPTON_ANGLE_FITTING: " + STR_FIT + "\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    EXPECT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(po.fit_params.at(STR_ENERGY_SLOPE).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(po.fit_params.at(STR_FWHM_OFFSET).bound_type, E_Bound_Type::LIMITED_LO);
    EXPECT_EQ(po.fit_params.at(STR_FWHM_FANOPRIME).bound_type, E_Bound_Type::LIMITED_HI);
    EXPECT_EQ(po.fit_params.at(STR_COMPTON_ANGLE).bound_type, E_Bound_Type::FIT);
}

TEST_F(APS_Import_Test, LoadOverride_FittingValueIsCaseInsensitive)
{
    std::string path = write_text("bounds_case.txt",
        "CAL_OFFSET_[E_OFFSET]: 0.0\n"
        "CAL_OFFSET_[E_OFFSET]_FITTING:   FIXED  \n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).bound_type, E_Bound_Type::FIXED);
}

TEST_F(APS_Import_Test, LoadOverride_UnrecognizedFittingValueLeavesBoundTypeAlone)
{
    std::string path = write_text("bounds_bad.txt",
        "CAL_OFFSET_[E_OFFSET]: 0.0\n"
        "CAL_OFFSET_[E_OFFSET]_FITTING: nonsense\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).bound_type,
              data_struct::Fit_Param<float>(STR_ENERGY_OFFSET).bound_type);
}

TEST_F(APS_Import_Test, LoadOverride_QuadraticMinIsDeliberatelySkipped)
{
    std::string path = write_text("quad_min.txt",
        "CAL_QUAD_[E_QUADRATIC]: 0.0\n"
        "CAL_QUAD_[E_QUADRATIC]_MIN: -9.0\n"
        "CAL_QUAD_[E_QUADRATIC]_MAX: 1.0\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_QUADRATIC).max_val, 1.0f);
    EXPECT_NE(po.fit_params.at(STR_ENERGY_QUADRATIC).min_val, -9.0f)
        << "CAL_QUAD_[E_QUADRATIC]_MIN must be ignored so the min stays >= 0";
}

TEST_F(APS_Import_Test, LoadOverride_DuplicateKeyword_LastOneWins)
{
    std::string path = write_text("dupe.txt",
        "CAL_OFFSET_[E_OFFSET]: 1.0\n"
        "CAL_OFFSET_[E_OFFSET]: 2.0\n"
        "CAL_OFFSET_[E_OFFSET]: 3.0\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).value, 3.0f);
    EXPECT_EQ(po.fit_params.size(), 1u) << "duplicates must not add a second parameter";
}

TEST_F(APS_Import_Test, LoadOverride_LowerCaseAliasMapsToSameParameter)
{
    std::string path = write_text("alias.txt",
        "e_offset: 0.25\n"
        "e_linear: 0.01\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).value, 0.25f);
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_SLOPE).value, 0.01f);
}

TEST_F(APS_Import_Test, LoadOverride_WhitespaceAroundValuesIsStripped)
{
    std::string path = write_text("ws.txt", "CAL_OFFSET_[E_OFFSET]:      0.75   \n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).value, 0.75f);
}

TEST_F(APS_Import_Test, LoadOverride_CarriageReturnsAreTolerated)
{
    std::string path = write_text("crlf.txt",
        "CAL_OFFSET_[E_OFFSET]: 0.5\r\n"
        "CAL_SLOPE_[E_LINEAR]: 0.01\r\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_OFFSET).value, 0.5f);
    EXPECT_FLOAT_EQ(po.fit_params.at(STR_ENERGY_SLOPE).value, 0.01f);
}

TEST_F(APS_Import_Test, LoadOverride_DoubleInstantiationWorks)
{
    std::string path = write_text("dbl.txt", kMinimalOverride);
    data_struct::Params_Override<double> po;
    ASSERT_TRUE(load_parameters_override<double>(path, po));
    EXPECT_NEAR(po.fit_params.at(STR_ENERGY_OFFSET).value, -0.0041840752, 1e-12);
}

// ============================================================
// load_parameters_override - elements
// ============================================================

TEST_F(APS_Import_Test, LoadOverride_ElementsToFit)
{
    std::string path = write_text("elements.txt",
        std::string(kMinimalOverride) + "ELEMENTS_TO_FIT: Si, P, S, Fe, Au_L, Pb_M\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    EXPECT_TRUE(po.elements_to_fit.contains("Si"));
    EXPECT_TRUE(po.elements_to_fit.contains("P"));
    EXPECT_TRUE(po.elements_to_fit.contains("S"));
    EXPECT_TRUE(po.elements_to_fit.contains("Fe"));
    EXPECT_TRUE(po.elements_to_fit.contains("Au_L"));
    EXPECT_TRUE(po.elements_to_fit.contains("Pb_M"));
    EXPECT_EQ(po.elements_to_fit.size(), 6u);

    ASSERT_NE(po.elements_to_fit["Au_L"], nullptr);
    EXPECT_EQ(po.elements_to_fit["Au_L"]->full_name(), "Au_L");
}

TEST_F(APS_Import_Test, LoadOverride_ElementsToFit_UnknownSymbolIsSkipped)
{
    std::string path = write_text("bad_element.txt",
        std::string(kMinimalOverride) + "ELEMENTS_TO_FIT: Fe, Zz, Cu\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_TRUE(po.elements_to_fit.contains("Fe"));
    EXPECT_TRUE(po.elements_to_fit.contains("Cu"));
    EXPECT_FALSE(po.elements_to_fit.contains("Zz"));
}

TEST_F(APS_Import_Test, LoadOverride_ElementsToFit_EmptyListIsHarmless)
{
    std::string path = write_text("no_elements.txt",
        std::string(kMinimalOverride) + "ELEMENTS_TO_FIT: \n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_TRUE(po.elements_to_fit.empty());
}

TEST_F(APS_Import_Test, LoadOverride_ElementsToFit_DuplicatesCollapse)
{
    std::string path = write_text("dupe_elements.txt",
        std::string(kMinimalOverride) + "ELEMENTS_TO_FIT: Fe, Fe, Fe\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_EQ(po.elements_to_fit.size(), 1u);
}

TEST_F(APS_Import_Test, LoadOverride_ElementsWithPileup)
{
    std::string path = write_text("pileup.txt",
        std::string(kMinimalOverride) + "ELEMENTS_WITH_PILEUP: Si_Si, Si_Cl\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    ASSERT_TRUE(po.elements_to_fit.contains("Si_Si"));
    ASSERT_TRUE(po.elements_to_fit.contains("Si_Cl"));
    EXPECT_NE(po.elements_to_fit["Si_Si"]->pileup_element(), nullptr);
    EXPECT_NE(po.elements_to_fit["Si_Cl"]->pileup_element(), nullptr);
}

TEST_F(APS_Import_Test, LoadOverride_ElementsWithPileup_UnparseableIsSkipped)
{
    std::string path = write_text("pileup_bad.txt",
        std::string(kMinimalOverride) + "ELEMENTS_WITH_PILEUP: Qq_Ww, Si_Cl\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FALSE(po.elements_to_fit.contains("Qq_Ww"));
    EXPECT_TRUE(po.elements_to_fit.contains("Si_Cl"));
}

TEST_F(APS_Import_Test, LoadOverride_ElementsWithPileup_EmptyListIsHarmless)
{
    std::string path = write_text("pileup_empty.txt",
        std::string(kMinimalOverride) + "ELEMENTS_WITH_PILEUP: \n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_TRUE(po.elements_to_fit.empty());
}

TEST_F(APS_Import_Test, LoadOverride_CustomElementRegion)
{
    std::string path = write_text("custom_region.txt",
        std::string(kMinimalOverride) + STR_CUSTOM_EL_REGION + ": my_roi,7.5,2.0\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    ASSERT_TRUE(po.elements_to_fit.contains("my_roi"));
    EXPECT_FLOAT_EQ(po.elements_to_fit["my_roi"]->center(), 7.5f);
    EXPECT_FLOAT_EQ(po.elements_to_fit["my_roi"]->width_multi(), 2.0f);
    EXPECT_FALSE(po.elements_to_fit["my_roi"]->has_element_info());
}

TEST_F(APS_Import_Test, LoadOverride_WidthMultiplier_AppliesToAlreadyListedElement)
{
    std::string path = write_text("width_multi.txt",
        std::string(kMinimalOverride) +
        "ELEMENTS_TO_FIT: Fe\n"
        "WIDTH_MULTIPLIER: Fe, 1.75\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    ASSERT_TRUE(po.elements_to_fit.contains("Fe"));
    EXPECT_FLOAT_EQ(po.elements_to_fit["Fe"]->width_multi(), 1.75f);
}

TEST_F(APS_Import_Test, LoadOverride_WidthMultiplier_UnknownElementIsIgnored)
{
    std::string path = write_text("width_multi_unknown.txt",
        std::string(kMinimalOverride) + "WIDTH_MULTIPLIER: Fe, 1.75\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FALSE(po.elements_to_fit.contains("Fe"));
}

// ============================================================
// load_parameters_override - branching ratios
// ============================================================

TEST_F(APS_Import_Test, LoadOverride_BranchingFamilyL)
{
    std::string path = write_text("branch_family.txt",
        std::string(kMinimalOverride) +
        "ELEMENTS_TO_FIT: Pt_L\n"
        "BRANCHING_FAMILY_ADJUSTMENT_L: Pt_L, 0., 0.5, 1.\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    ASSERT_EQ(po.branching_family_L.size(), 1u);
    auto factors = po.get_custom_factor("Pt_L");
    ASSERT_FALSE(factors.empty());
    EXPECT_FLOAT_EQ(factors[4], 0.0f);
    EXPECT_FLOAT_EQ(factors[5], 0.0f);
    EXPECT_FLOAT_EQ(factors[2], 0.5f);
    EXPECT_FLOAT_EQ(factors[6], 0.5f);
    EXPECT_FLOAT_EQ(factors[0], 1.0f);
    EXPECT_FLOAT_EQ(factors[10], 1.0f);
}

TEST_F(APS_Import_Test, LoadOverride_BranchingRatioK)
{
    std::string path = write_text("branch_k.txt",
        std::string(kMinimalOverride) +
        "ELEMENTS_TO_FIT: Si\n"
        "BRANCHING_RATIO_ADJUSTMENT_K: Si, 1., 1., 2.9, 1.\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    ASSERT_EQ(po.branching_ratio_K.size(), 1u);
    auto factors = po.get_custom_factor("Si");
    ASSERT_EQ(factors.size(), 4u);
    EXPECT_FLOAT_EQ(factors[0], 1.0f);
    EXPECT_FLOAT_EQ(factors[2], 2.9f);
}

TEST_F(APS_Import_Test, LoadOverride_BranchingRatioLAndM)
{
    std::string path = write_text("branch_lm.txt",
        std::string(kMinimalOverride) +
        "ELEMENTS_TO_FIT: Pb_L, U_M\n"
        "BRANCHING_RATIO_ADJUSTMENT_L: Pb_L, 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 0.25\n"
        "BRANCHING_RATIO_ADJUSTMENT_M: U_M, 1., 0.5, 1., 1.\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    EXPECT_EQ(po.branching_ratio_L.size(), 1u);
    EXPECT_EQ(po.branching_ratio_M.size(), 1u);

    auto pb = po.get_custom_factor("Pb_L");
    ASSERT_EQ(pb.size(), 12u);
    EXPECT_FLOAT_EQ(pb[11], 0.25f);

    auto u = po.get_custom_factor("U_M");
    ASSERT_EQ(u.size(), 4u);
    EXPECT_FLOAT_EQ(u[1], 0.5f);
}

TEST_F(APS_Import_Test, LoadOverride_BranchingRatio_MalformedEntryIsDropped)
{
    // Too few factors for a K adjustment: parse_and_gen_branching_ratios rejects it.
    std::string path = write_text("branch_bad.txt",
        std::string(kMinimalOverride) +
        "ELEMENTS_TO_FIT: Si\n"
        "BRANCHING_RATIO_ADJUSTMENT_K: Si, 1., 1.\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_TRUE(po.get_custom_factor("Si").empty());
}

TEST_F(APS_Import_Test, LoadOverride_BranchingRatio_UnlistedElementStillRecordsTheLine)
{
    // The raw line is always appended; only the per-element multipliers need
    // the element to be present in elements_to_fit.
    std::string path = write_text("branch_unlisted.txt",
        std::string(kMinimalOverride) +
        "BRANCHING_RATIO_ADJUSTMENT_K: Si, 1., 1., 2.9, 1.\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_EQ(po.branching_ratio_K.size(), 1u);
    EXPECT_FALSE(po.get_custom_factor("Si").empty());
}

// ============================================================
// load_parameters_override - scalar/string settings
// ============================================================

TEST_F(APS_Import_Test, LoadOverride_DetectorMaterial)
{
    data_struct::Params_Override<float> ge;
    ASSERT_TRUE(load_parameters_override<float>(
        write_text("det_ge.txt", std::string(kMinimalOverride) + "DETECTOR_MATERIAL: 0\n"), ge));
    EXPECT_EQ(ge.detector_element, "Ge");

    data_struct::Params_Override<float> si;
    ASSERT_TRUE(load_parameters_override<float>(
        write_text("det_si.txt", std::string(kMinimalOverride) + "DETECTOR_MATERIAL: 1\n"), si));
    EXPECT_EQ(si.detector_element, "Si");

    data_struct::Params_Override<float> other;
    ASSERT_TRUE(load_parameters_override<float>(
        write_text("det_other.txt", std::string(kMinimalOverride) + "DETECTOR_MATERIAL: CdTe\n"), other));
    EXPECT_EQ(other.detector_element, "CdTe") << "unrecognized values pass through verbatim";
}

TEST_F(APS_Import_Test, LoadOverride_AmpSensitivityIndices)
{
    std::string path = write_text("amps.txt",
        std::string(kMinimalOverride) +
        "US_AMP_SENS_NUM: 3\n"
        "US_AMP_SENS_UNIT: 1\n"
        "DS_AMP_SENS_NUM: 6\n"
        "DS_AMP_SENS_UNIT: 2\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    EXPECT_FLOAT_EQ(po.us_amp_sens_num, 10.0f);
    EXPECT_EQ(po.us_amp_sens_unit, "nA/V");
    EXPECT_FLOAT_EQ(po.ds_amp_sens_num, 100.0f);
    EXPECT_EQ(po.ds_amp_sens_unit, "uA/V");
    EXPECT_TRUE(po.us_amp_sens_num_set);
    EXPECT_TRUE(po.us_amp_sens_unit_set);
    EXPECT_TRUE(po.ds_amp_sens_num_set);
    EXPECT_TRUE(po.ds_amp_sens_unit_set);
}

TEST_F(APS_Import_Test, LoadOverride_AmpSensitivityUnit_UnknownIndexLeavesUnitUnset)
{
    std::string path = write_text("amps_bad_unit.txt",
        std::string(kMinimalOverride) + "US_AMP_SENS_UNIT: 9\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FALSE(po.us_amp_sens_unit_set);
    EXPECT_EQ(po.us_amp_sens_unit, "");
}

TEST_F(APS_Import_Test, LoadOverride_DirectAmpNumbersAndUnits)
{
    std::string path = write_text("amps_direct.txt",
        std::string(kMinimalOverride) +
        "US_AMP_NUM: 25.5\n"
        "US_AMP_UNIT: nA/V\n"
        "DS_AMP_NUM: 7\n"
        "DS_AMP_UNIT: pA/V\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    EXPECT_FLOAT_EQ(po.us_amp_sens_num, 25.5f);
    EXPECT_EQ(po.us_amp_sens_unit, "nA/V");
    EXPECT_FLOAT_EQ(po.ds_amp_sens_num, 7.0f);
    EXPECT_EQ(po.ds_amp_sens_unit, "pA/V");
}

TEST_F(APS_Import_Test, LoadOverride_DetectorGeometryStringsAreStoredRaw)
{
    std::string path = write_text("geom.txt",
        std::string(kMinimalOverride) +
        "BE_WINDOW_THICKNESS: 24.0\n"
        "DET_CHIP_THICKNESS: 350.0\n"
        "GE_DEAD_LAYER: 0.5\n"
        "AIRPATH: 12\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    EXPECT_EQ(po.be_window_thickness, "24.0");
    EXPECT_EQ(po.det_chip_thickness, "350.0");
    EXPECT_EQ(po.ge_dead_layer, "0.5");
    EXPECT_EQ(po.airpath, "12");
}

TEST_F(APS_Import_Test, LoadOverride_ThetaPvAndPolarityPattern)
{
    std::string path = write_text("pvs.txt",
        std::string(kMinimalOverride) +
        "THETA_PV: 2xfm:m58.VAL\n"
        "POLARITY_PATTERN: ++--\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_EQ(po.theta_pv, "2xfm:m58.VAL");
    EXPECT_EQ(po.polarity_pattern, "++--");
}

TEST_F(APS_Import_Test, LoadOverride_ThetaPvValueIsTruncatedAtTheFirstColon)
{
    // The tag itself is split on ':', so the stored PV keeps everything after
    // the first colon. Verify the documented behaviour rather than guessing.
    std::string path = write_text("theta_only.txt",
        std::string(kMinimalOverride) + "THETA_PV: simple_name\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_EQ(po.theta_pv, "simple_name");
}

TEST_F(APS_Import_Test, LoadOverride_ScalingFactor)
{
    std::string path = write_text("scaling.txt",
        std::string(kMinimalOverride) +
        "SCALING_FACTOR: SRCURRENT, 2.5\n"
        "SCALING_FACTOR: US_IC, 0.5\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    ASSERT_TRUE(po.scaling_factors.contains("SRCURRENT"));
    EXPECT_FLOAT_EQ(po.scaling_factors.at("SRCURRENT"), 2.5f);
    ASSERT_TRUE(po.scaling_factors.contains("US_IC"));
    EXPECT_FLOAT_EQ(po.scaling_factors.at("US_IC"), 0.5f);
}

TEST_F(APS_Import_Test, LoadOverride_IsnDetector)
{
    data_struct::Params_Override<float> me7;
    ASSERT_TRUE(load_parameters_override<float>(
        write_text("isn_me7.txt", std::string(kMinimalOverride) +
            STR_ISN_DETECTOR + ": " + STR_ISN_DETECTOR_ME7 + "\n"), me7));
    EXPECT_EQ(me7.isn_detector, data_struct::ISN_XRF_DETECTOR::ME7);

    data_struct::Params_Override<float> ray;
    ASSERT_TRUE(load_parameters_override<float>(
        write_text("isn_ray.txt", std::string(kMinimalOverride) +
            STR_ISN_DETECTOR + ": " + STR_ISN_DETECTOR_RAYSPEC + "\n"), ray));
    EXPECT_EQ(ray.isn_detector, data_struct::ISN_XRF_DETECTOR::RAYSPEC);

    data_struct::Params_Override<float> unknown;
    ASSERT_TRUE(load_parameters_override<float>(
        write_text("isn_bad.txt", std::string(kMinimalOverride) +
            STR_ISN_DETECTOR + ": SOMETHING_ELSE\n"), unknown));
    EXPECT_EQ(unknown.isn_detector, data_struct::ISN_XRF_DETECTOR::ME7)
        << "unknown values leave the constructor default in place";
}

TEST_F(APS_Import_Test, LoadOverride_FitSnipWidth_PositiveEnablesFitting)
{
    std::string path = write_text("snip_on.txt",
        std::string(kMinimalOverride) + STR_FIT_SNIP_WIDTH + ": 1\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_snip_width, 1.0f);
    ASSERT_TRUE(po.fit_params.contains(STR_SNIP_WIDTH));
    EXPECT_EQ(po.fit_params.at(STR_SNIP_WIDTH).bound_type, E_Bound_Type::FIT);
}

TEST_F(APS_Import_Test, LoadOverride_FitSnipWidth_ZeroFixesTheParameter)
{
    std::string path = write_text("snip_off.txt",
        std::string(kMinimalOverride) + STR_FIT_SNIP_WIDTH + ": 0\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FLOAT_EQ(po.fit_snip_width, 0.0f);
    EXPECT_EQ(po.fit_params.at(STR_SNIP_WIDTH).bound_type, E_Bound_Type::FIXED);
}

TEST_F(APS_Import_Test, LoadOverride_SiEscapeEnable_PromotesEscapeParametersToLimited)
{
    std::string path = write_text("si_escape.txt",
        std::string(kMinimalOverride) +
        "SI_ESCAPE_FACTOR: 0.01\n"
        "LINEAR_ESCAPE_FACTOR: 0.002\n"
        "SI_ESCAPE_ENABLE: 1\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    EXPECT_TRUE(po.si_escape_enabled);
    EXPECT_EQ(po.fit_params.at(STR_SI_ESCAPE).bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(po.fit_params.at(STR_ESCAPE_LINEAR).bound_type, E_Bound_Type::LIMITED_LO_HI);
}

TEST_F(APS_Import_Test, LoadOverride_SiEscapeDisabled_LeavesBoundTypesAlone)
{
    std::string path = write_text("si_escape_off.txt",
        std::string(kMinimalOverride) +
        "SI_ESCAPE_FACTOR: 0.01\n"
        "SI_ESCAPE_ENABLE: 0\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_FALSE(po.si_escape_enabled);
    EXPECT_NE(po.fit_params.at(STR_SI_ESCAPE).bound_type, E_Bound_Type::LIMITED_LO_HI);
}

TEST_F(APS_Import_Test, LoadOverride_IgnoredButRecognizedTagsDoNotBreakParsing)
{
    std::string path = write_text("ignored.txt",
        std::string(kMinimalOverride) +
        "GE_ESCAPE_ENABLE: 1\n"
        "TAIL_FRACTION_ADJUST_SI: 1.0\n"
        "TAIL_WIDTH_ADJUST_SI: 1.0\n"
        "IDENTIFYING_NAME_[WHATEVERE_YOU_LIKE]: automatic\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));
    EXPECT_TRUE(po.fit_params.contains(STR_ENERGY_OFFSET));
}

TEST_F(APS_Import_Test, LoadOverride_ScalerOverridesReachTheScalerLookup)
{
    data_struct::Scaler_Lookup::inst()->clear();

    std::string path = write_text("scaler_override.txt",
        std::string(kMinimalOverride) +
        STR_SCALER_OVERRIDE + ": 2-ID-E, TEST_LABEL, 2xfm:scaler1_cts1.A\n" +
        STR_TIME_NORM_SCALER_OVERRIDE + ": 2-ID-E, TEST_TIME_LABEL, 2xfm:scaler1_cts1.B\n");
    data_struct::Params_Override<float> po;
    ASSERT_TRUE(load_parameters_override<float>(path, po));

    std::string label;
    std::string beamline;
    bool is_time_norm = true;
    ASSERT_TRUE(data_struct::Scaler_Lookup::inst()->search_pv(
        "2xfm:scaler1_cts1.A", label, is_time_norm, beamline));
    EXPECT_EQ(label, "TEST_LABEL");
    EXPECT_EQ(beamline, "2-ID-E");
    EXPECT_FALSE(is_time_norm);

    ASSERT_TRUE(data_struct::Scaler_Lookup::inst()->search_pv(
        "2xfm:scaler1_cts1.B", label, is_time_norm, beamline));
    EXPECT_EQ(label, "TEST_TIME_LABEL");
    EXPECT_TRUE(is_time_norm);

    data_struct::Scaler_Lookup::inst()->clear();
}

// ============================================================
// save_fit_parameters_override
// ============================================================

TEST_F(APS_Import_Test, SaveFitParametersOverride_WritesResultAndEveryParameter)
{
    data_struct::Fit_Parameters<float> fp;
    fp.add_parameter(data_struct::Fit_Param<float>(STR_ENERGY_OFFSET, 0.125f));
    fp.add_parameter(data_struct::Fit_Param<float>(STR_ENERGY_SLOPE, 0.01f));

    std::string path = tmp("fit_result.csv");
    ASSERT_TRUE(save_fit_parameters_override<float>(path, fp, "CONVERGED"));

    std::ifstream in(path);
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    EXPECT_NE(content.find("Fitting_Result,CONVERGED"), std::string::npos);
    EXPECT_NE(content.find(STR_ENERGY_OFFSET + ",0.125"), std::string::npos);
    EXPECT_NE(content.find(STR_ENERGY_SLOPE + ","), std::string::npos);
}

TEST_F(APS_Import_Test, SaveFitParametersOverride_EmptyParameterSetStillWritesHeader)
{
    data_struct::Fit_Parameters<float> fp;
    std::string path = tmp("fit_result_empty.csv");
    ASSERT_TRUE(save_fit_parameters_override<float>(path, fp, ""));

    std::ifstream in(path);
    std::string line;
    ASSERT_TRUE(std::getline(in, line));
    EXPECT_EQ(line, "Fitting_Result,");
    EXPECT_FALSE(std::getline(in, line));
}

TEST_F(APS_Import_Test, SaveFitParametersOverride_UnwritablePathReturnsFalse)
{
    data_struct::Fit_Parameters<float> fp;
    std::string path = (tmp_dir / "no_such_dir" / "out.csv").string();
    EXPECT_FALSE(save_fit_parameters_override<float>(path, fp, "x"));
}

// ============================================================
// save_parameters_override
// ============================================================

namespace
{
    // save_parameters_override uses fit_params.at() for a fixed list of names;
    // a Params_Override missing any of them would throw. Build a complete one.
    template<typename T_real>
    void fill_required_params(data_struct::Params_Override<T_real>& po)
    {
        const std::vector<std::string> required = {
            STR_ENERGY_OFFSET, STR_ENERGY_SLOPE, STR_ENERGY_QUADRATIC,
            STR_FWHM_OFFSET, STR_FWHM_FANOPRIME,
            STR_COHERENT_SCT_ENERGY, STR_COMPTON_ANGLE, STR_COMPTON_FWHM_CORR,
            STR_COMPTON_F_STEP, STR_COMPTON_F_TAIL, STR_COMPTON_GAMMA,
            STR_COMPTON_HI_F_TAIL, STR_COMPTON_HI_GAMMA,
            STR_F_STEP_OFFSET, STR_F_STEP_LINEAR, STR_F_STEP_QUADRATIC,
            STR_F_TAIL_OFFSET, STR_F_TAIL_LINEAR, STR_F_TAIL_QUADRATIC,
            STR_KB_F_TAIL_OFFSET, STR_KB_F_TAIL_LINEAR, STR_KB_F_TAIL_QUADRATIC,
            STR_GAMMA_OFFSET, STR_GAMMA_LINEAR, STR_GAMMA_QUADRATIC,
            STR_SNIP_WIDTH, STR_SI_ESCAPE,
            STR_MAX_ENERGY_TO_FIT, STR_MIN_ENERGY_TO_FIT
        };
        for (const auto& name : required)
        {
            po.fit_params.add_parameter(data_struct::Fit_Param<T_real>(name, (T_real)0.0));
        }
    }
}

TEST_F(APS_Import_Test, SaveParametersOverride_RoundTripsFitParameterValues)
{
    data_struct::Params_Override<float> po;
    fill_required_params(po);
    po.fit_params[STR_ENERGY_OFFSET].value = -0.004f;
    po.fit_params[STR_ENERGY_SLOPE].value = 0.0099f;
    po.fit_params[STR_COHERENT_SCT_ENERGY].value = 12.0f;
    po.fit_params[STR_COMPTON_ANGLE].value = 90.0f;
    po.theta_pv = "2xfm:m58.VAL";

    std::string path = tmp("saved_override.txt");
    ASSERT_TRUE(save_parameters_override<float>(path, &po));
    ASSERT_TRUE(fs::exists(path));

    data_struct::Params_Override<float> reloaded;
    ASSERT_TRUE(load_parameters_override<float>(path, reloaded));
    EXPECT_NEAR(reloaded.fit_params.at(STR_ENERGY_OFFSET).value, -0.004f, 1e-5f);
    EXPECT_NEAR(reloaded.fit_params.at(STR_ENERGY_SLOPE).value, 0.0099f, 1e-6f);
    EXPECT_NEAR(reloaded.fit_params.at(STR_COHERENT_SCT_ENERGY).value, 12.0f, 1e-4f);
    EXPECT_NEAR(reloaded.fit_params.at(STR_COMPTON_ANGLE).value, 90.0f, 1e-3f);
    EXPECT_EQ(reloaded.theta_pv, "2xfm:m58.VAL");
}

TEST_F(APS_Import_Test, SaveParametersOverride_WritesElementsAndPileups)
{
    data_struct::Params_Override<float> po;
    fill_required_params(po);

    auto* el_map = data_struct::Element_Info_Map<float>::inst();
    po.elements_to_fit["Fe"] =
        std::make_shared<data_struct::Fit_Element_Map<float>>("Fe", el_map->get_element("Fe"));
    auto pileup = std::make_shared<data_struct::Fit_Element_Map<float>>("Si", el_map->get_element("Si"));
    pileup->set_as_pileup("Cl", el_map->get_element("Cl"));
    po.elements_to_fit["Si_Cl"] = pileup;

    std::string path = tmp("saved_elements.txt");
    ASSERT_TRUE(save_parameters_override<float>(path, &po));

    data_struct::Params_Override<float> reloaded;
    ASSERT_TRUE(load_parameters_override<float>(path, reloaded));
    EXPECT_TRUE(reloaded.elements_to_fit.contains("Fe"));
    EXPECT_TRUE(reloaded.elements_to_fit.contains("Si_Cl"));
    ASSERT_NE(reloaded.elements_to_fit["Si_Cl"], nullptr);
    EXPECT_NE(reloaded.elements_to_fit["Si_Cl"]->pileup_element(), nullptr);
}

TEST_F(APS_Import_Test, SaveParametersOverride_WritesCustomElementRegions)
{
    data_struct::Params_Override<float> po;
    fill_required_params(po);
    po.elements_to_fit["my_roi"] =
        std::make_shared<data_struct::Fit_Element_Map<float>>("my_roi", 7.5f, 2.0f);

    std::string path = tmp("saved_custom.txt");
    ASSERT_TRUE(save_parameters_override<float>(path, &po));

    data_struct::Params_Override<float> reloaded;
    ASSERT_TRUE(load_parameters_override<float>(path, reloaded));
    ASSERT_TRUE(reloaded.elements_to_fit.contains("my_roi"));
    EXPECT_NEAR(reloaded.elements_to_fit["my_roi"]->center(), 7.5f, 1e-4f);
}

TEST_F(APS_Import_Test, SaveParametersOverride_UnwritablePathReturnsFalse)
{
    data_struct::Params_Override<float> po;
    fill_required_params(po);
    EXPECT_FALSE(save_parameters_override<float>(
        (tmp_dir / "missing_dir" / "o.txt").string(), &po));
}

TEST_F(APS_Import_Test, SaveParametersOverride_NullParamsOverrideReturnsFalse)
{
    EXPECT_FALSE(save_parameters_override<float>(tmp("never_written.txt"), nullptr));
    EXPECT_FALSE(fs::exists(tmp("never_written.txt")));
}

TEST_F(APS_Import_Test, SaveParametersOverride_NullFitElementIsRejectedBeforeWriting)
{
    data_struct::Params_Override<float> po;
    fill_required_params(po);
    po.elements_to_fit["bad"] = nullptr;

    std::string path = tmp("null_element.txt");
    EXPECT_FALSE(save_parameters_override<float>(path, &po));
    EXPECT_FALSE(fs::exists(path)) << "the guard runs before the output stream is opened";
}

// ============================================================
// create_detector_fit_params_from_avg
// ============================================================

TEST_F(APS_Import_Test, CreateDetectorFitParams_SubstitutesUpdatableTags)
{
    std::string src = write_text("avg_src.txt",
        "VERSION: 5.00000\n"
        "DATE: old date\n"
        "CAL_OFFSET_[E_OFFSET]: 0.0\n"
        "CAL_SLOPE_[E_LINEAR]: 0.0\n"
        "SOME_UNRELATED_TAG: keep me\n");

    data_struct::Fit_Parameters<float> fp;
    fp.add_parameter(data_struct::Fit_Param<float>(STR_ENERGY_OFFSET, 0.25f));
    fp.add_parameter(data_struct::Fit_Param<float>(STR_ENERGY_SLOPE, 0.0099f));

    ASSERT_TRUE(create_detector_fit_params_from_avg<float>(src, fp, 2));

    std::string out_path = src + "2";
    ASSERT_TRUE(fs::exists(out_path));
    std::ifstream in(out_path);
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());

    EXPECT_NE(content.find("CAL_OFFSET_[E_OFFSET]: 0.250000"), std::string::npos);
    EXPECT_NE(content.find("CAL_SLOPE_[E_LINEAR]: 0.009900"), std::string::npos);
    EXPECT_NE(content.find("SOME_UNRELATED_TAG: keep me"), std::string::npos);
    EXPECT_EQ(content.find("DATE: old date"), std::string::npos)
        << "DATE must be rewritten with the current timestamp";
}

TEST_F(APS_Import_Test, CreateDetectorFitParams_UpdatableTagNotInFitParams_LineIsCopied)
{
    std::string src = write_text("avg_keep.txt", "FWHM_OFFSET: 0.123\n");
    data_struct::Fit_Parameters<float> fp;   // intentionally empty

    ASSERT_TRUE(create_detector_fit_params_from_avg<float>(src, fp, 0));

    std::ifstream in(src + "0");
    std::string line;
    ASSERT_TRUE(std::getline(in, line));
    EXPECT_EQ(line, "FWHM_OFFSET: 0.123");
}

TEST_F(APS_Import_Test, CreateDetectorFitParams_RewritesDetectorDependentPvs)
{
    std::string src = write_text("avg_pvs.txt",
        "ELT1: dxpXMAP2xfm3:mca1.ELTM\n"
        "ERT1: dxpXMAP2xfm3:mca1.ERTM\n"
        "ICR1: dxpXMAP2xfm3:dxp1:InputCountRate\n"
        "OCR1: dxpXMAP2xfm3:dxp1:OutputCountRate\n");
    data_struct::Fit_Parameters<float> fp;

    ASSERT_TRUE(create_detector_fit_params_from_avg<float>(src, fp, 1));

    std::ifstream in(src + "1");
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    EXPECT_NE(content.find("mca2.ELTM"), std::string::npos) << "detector_num+1 == 2";
    EXPECT_NE(content.find("mca2.ERTM"), std::string::npos);
    EXPECT_NE(content.find("dxp2:InputCountRate"), std::string::npos);
    EXPECT_NE(content.find("dxp2:OutputCountRate"), std::string::npos);
}

TEST_F(APS_Import_Test, CreateDetectorFitParams_MissingInputReturnsFalse)
{
    data_struct::Fit_Parameters<float> fp;
    EXPECT_FALSE(create_detector_fit_params_from_avg<float>(tmp("nope.txt"), fp, 0));
    // The output ofstream is constructed before the input is checked, so an
    // empty <path><detector_num> file is left behind even on failure.
    EXPECT_TRUE(fs::exists(tmp("nope.txt0")));
    EXPECT_EQ(fs::file_size(tmp("nope.txt0")), 0u);
}

TEST_F(APS_Import_Test, CreateDetectorFitParams_EmptyInputProducesEmptyOutput)
{
    std::string src = write_text("avg_empty.txt", "");
    data_struct::Fit_Parameters<float> fp;
    ASSERT_TRUE(create_detector_fit_params_from_avg<float>(src, fp, 3));
    ASSERT_TRUE(fs::exists(src + "3"));
    EXPECT_EQ(fs::file_size(src + "3"), 0u);
}

// ============================================================
// aps_roi: load_v9_rois
// ============================================================

TEST_F(APS_Import_Test, LoadV9Rois_MissingFileReturnsFalse)
{
    std::map<std::string, std::vector<int_point>> rois;
    EXPECT_FALSE(load_v9_rois(tmp("no_such.roi"), rois));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV9Rois_EmptyFileReturnsFalse)
{
    std::string path = write_text("empty.roi", "");
    std::map<std::string, std::vector<int_point>> rois;
    EXPECT_FALSE(load_v9_rois(path, rois));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV9Rois_ZeroDimensionsReturnFalse)
{
    std::map<std::string, std::vector<int_point>> rois;
    EXPECT_FALSE(load_v9_rois(write_v9("zero_w.roi", 0, 4, {}), rois));
    EXPECT_FALSE(load_v9_rois(write_v9("zero_h.roi", 4, 0, {}), rois));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV9Rois_TruncatedPayloadReturnsFalse)
{
    // Claims 4x4 (16 masks) but only writes 3.
    std::string path = write_v9("trunc.roi", 4, 4, std::vector<uint32_t>(16, 1u), 3);
    std::map<std::string, std::vector<int_point>> rois;
    EXPECT_FALSE(load_v9_rois(path, rois));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV9Rois_AllZeroMasksProducesNoRois)
{
    std::string path = write_v9("all_zero.roi", 2, 2, { 0u, 0u, 0u, 0u });
    std::map<std::string, std::vector<int_point>> rois;
    EXPECT_TRUE(load_v9_rois(path, rois));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV9Rois_DecodesBitmasksIntoPixelLists)
{
    // Row-major, width 2, height 2:
    //  (0,0) no bits, (1,0) bit0, (0,1) bit1, (1,1) bits 0 and 1
    std::string path = write_v9("masks.roi", 2, 2, { 0u, 0x1u, 0x2u, 0x3u });

    std::map<std::string, std::vector<int_point>> rois;
    ASSERT_TRUE(load_v9_rois(path, rois));

    ASSERT_TRUE(rois.contains("0"));
    ASSERT_TRUE(rois.contains("1"));
    EXPECT_EQ(rois.size(), 2u);

    ASSERT_EQ(rois["0"].size(), 2u);
    EXPECT_EQ(rois["0"][0], int_point(1, 0));
    EXPECT_EQ(rois["0"][1], int_point(1, 1));

    ASSERT_EQ(rois["1"].size(), 2u);
    EXPECT_EQ(rois["1"][0], int_point(0, 1));
    EXPECT_EQ(rois["1"][1], int_point(1, 1));
}

TEST_F(APS_Import_Test, LoadV9Rois_OnlyElevenBitsAreDecoded)
{
    // Bit 10 is the highest the loop reaches (idx 1..11 -> keys "0".."10").
    // Bit 11 (0x800) must be ignored.
    std::string path = write_v9("high_bits.roi", 1, 1, { 0x400u | 0x800u });
    std::map<std::string, std::vector<int_point>> rois;
    ASSERT_TRUE(load_v9_rois(path, rois));
    EXPECT_TRUE(rois.contains("10"));
    EXPECT_FALSE(rois.contains("11"));
    EXPECT_EQ(rois.size(), 1u);
}

TEST_F(APS_Import_Test, LoadV9Rois_ExtraTrailingBytesAreIgnored)
{
    std::string path = write_v9("extra.roi", 1, 1, { 0x1u, 0x2u, 0x4u });
    std::map<std::string, std::vector<int_point>> rois;
    ASSERT_TRUE(load_v9_rois(path, rois));
    ASSERT_TRUE(rois.contains("0"));
    EXPECT_EQ(rois["0"].size(), 1u);
    EXPECT_EQ(rois.size(), 1u);
}

TEST_F(APS_Import_Test, LoadV9Rois_AppendsToAnExistingMap)
{
    std::string path = write_v9("append.roi", 1, 1, { 0x1u });
    std::map<std::string, std::vector<int_point>> rois;
    ASSERT_TRUE(load_v9_rois(path, rois));
    ASSERT_TRUE(load_v9_rois(path, rois));
    EXPECT_EQ(rois["0"].size(), 2u) << "the output map is not cleared on entry";
}

// ============================================================
// aps_roi: load_v10_rois (JSON)
// ============================================================

TEST_F(APS_Import_Test, LoadV10Rois_MissingFileReturnsFalse)
{
    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    EXPECT_FALSE(load_v10_rois<float>(tmp("nope.json"), rois, specs));
}

TEST_F(APS_Import_Test, LoadV10Rois_MalformedJsonReturnsFalse)
{
    std::string path = write_text("bad.json", "{ this is not json ");
    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    EXPECT_FALSE(load_v10_rois<float>(path, rois, specs));
}

TEST_F(APS_Import_Test, LoadV10Rois_MissingRootKeyReturnsFalse)
{
    std::string path = write_text("no_key.json", "{ \"SomethingElse\": [] }");
    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    EXPECT_FALSE(load_v10_rois<float>(path, rois, specs));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV10Rois_RootKeyNotAnArrayReturnsFalse)
{
    std::string path = write_text("not_array.json",
        "{ \"" + STR_MAPS_ROIS + "\": 42 }");
    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    EXPECT_FALSE(load_v10_rois<float>(path, rois, specs));
}

TEST_F(APS_Import_Test, LoadV10Rois_EmptyArrayIsSuccessWithNoRois)
{
    std::string path = write_text("empty_array.json",
        "{ \"" + STR_MAPS_ROIS + "\": [] }");
    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    EXPECT_TRUE(load_v10_rois<float>(path, rois, specs));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV10Rois_ReadsNamedRoiPixelLocations)
{
    std::string path = write_text("rois.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_NAME + "\": \"hot_spot\","
        "    \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[1,2],[3,4],[5,6]] }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));

    ASSERT_TRUE(rois.contains("hot_spot"));
    ASSERT_EQ(rois["hot_spot"].size(), 3u);
    EXPECT_EQ(rois["hot_spot"][0], int_point(1, 2));
    EXPECT_EQ(rois["hot_spot"][2], int_point(5, 6));
}

TEST_F(APS_Import_Test, LoadV10Rois_UnnamedRoiUsesItsIndex)
{
    std::string path = write_text("unnamed.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[0,0]] },"
        "  { \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[1,1]] }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));
    EXPECT_TRUE(rois.contains("0"));
    EXPECT_TRUE(rois.contains("1"));
}

TEST_F(APS_Import_Test, LoadV10Rois_MalformedPixelPairsAreSkipped)
{
    std::string path = write_text("bad_pixels.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_NAME + "\": \"r\","
        "    \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[1,2],[3],\"nope\",[4,5,6],[7,8]] }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));
    ASSERT_TRUE(rois.contains("r"));
    ASSERT_EQ(rois["r"].size(), 2u);
    EXPECT_EQ(rois["r"][0], int_point(1, 2));
    EXPECT_EQ(rois["r"][1], int_point(7, 8));
}

TEST_F(APS_Import_Test, LoadV10Rois_PixelLocationsNotAnArray_RoiIsSkipped)
{
    std::string path = write_text("pixels_not_array.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_NAME + "\": \"r\","
        "    \"" + STR_MAP_ROI_PIXEL_LOC + "\": 5 }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));
    EXPECT_FALSE(rois.contains("r"));
}

TEST_F(APS_Import_Test, LoadV10Rois_MissingPixelLocationsKeyIsTolerated)
{
    std::string path = write_text("no_pixels.json",
        "{ \"" + STR_MAPS_ROIS + "\": [ { \"" + STR_MAP_ROI_NAME + "\": \"r\" } ] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));
    EXPECT_TRUE(rois.empty());
}

TEST_F(APS_Import_Test, LoadV10Rois_ReadsIntegratedSpectra)
{
    std::string path = write_text("int_specs.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_NAME + "\": \"roiA\","
        "    \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[0,0]],"
        "    \"" + STR_MAP_ROI_INT_SPEC + "\": ["
        "      { \"" + STR_MAP_ROI_INT_SPEC_FILENAME + "\": \"scan1.h5\","
        "        \"" + STR_SPECTRA + "\": [1.0, 2.0, 3.0, 4.0],"
        "        \"" + STR_ELT + "\": 0.9,"
        "        \"" + STR_ERT + "\": 1.0,"
        "        \"" + STR_ICR + "\": 1000.0,"
        "        \"" + STR_OCR + "\": 900.0 }"
        "    ] }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));

    const std::string key = "scan1.h5roiA";
    ASSERT_TRUE(specs.contains(key)) << "the key is filename + roi name";
    ASSERT_EQ(specs[key].size(), 4);
    EXPECT_FLOAT_EQ(specs[key](0), 1.0f);
    EXPECT_FLOAT_EQ(specs[key](3), 4.0f);
    EXPECT_FLOAT_EQ(specs[key].elapsed_livetime(), 0.9f);
    EXPECT_FLOAT_EQ(specs[key].elapsed_realtime(), 1.0f);
    EXPECT_FLOAT_EQ(specs[key].input_counts(), 1000.0f);
    EXPECT_FLOAT_EQ(specs[key].output_counts(), 900.0f);
}

TEST_F(APS_Import_Test, LoadV10Rois_IntegratedSpectraMissingFieldsAreSkipped)
{
    std::string path = write_text("int_specs_partial.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_NAME + "\": \"roiA\","
        "    \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[0,0]],"
        "    \"" + STR_MAP_ROI_INT_SPEC + "\": ["
        "      { \"" + STR_MAP_ROI_INT_SPEC_FILENAME + "\": \"scan1.h5\","
        "        \"" + STR_SPECTRA + "\": [1.0, 2.0] }"
        "    ] }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));
    EXPECT_TRUE(specs.empty()) << "entries missing ELT/ERT/ICR/OCR are ignored";
    EXPECT_EQ(rois["roiA"].size(), 1u);
}

TEST_F(APS_Import_Test, LoadV10Rois_IntegratedSpectraNotAnArray_RoiIsSkipped)
{
    std::string path = write_text("int_specs_bad.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_NAME + "\": \"roiA\","
        "    \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[0,0]],"
        "    \"" + STR_MAP_ROI_INT_SPEC + "\": 7 }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<float>> specs;
    ASSERT_TRUE(load_v10_rois<float>(path, rois, specs));
    EXPECT_TRUE(specs.empty());
    EXPECT_EQ(rois["roiA"].size(), 1u) << "pixel locations were read before the bad key";
}

TEST_F(APS_Import_Test, LoadV10Rois_DoubleInstantiation)
{
    std::string path = write_text("dbl_rois.json",
        "{ \"" + STR_MAPS_ROIS + "\": ["
        "  { \"" + STR_MAP_ROI_NAME + "\": \"d\","
        "    \"" + STR_MAP_ROI_PIXEL_LOC + "\": [[9,9]] }"
        "] }");

    std::map<std::string, std::vector<int_point>> rois;
    std::unordered_map<std::string, data_struct::Spectra<double>> specs;
    ASSERT_TRUE(load_v10_rois<double>(path, rois, specs));
    ASSERT_TRUE(rois.contains("d"));
    EXPECT_EQ(rois["d"][0], int_point(9, 9));
}
