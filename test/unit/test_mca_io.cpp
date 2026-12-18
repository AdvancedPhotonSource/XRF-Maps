// Unit tests for io::file::mca (src/io/file/mca_io.h)
//
// The MCA format is a plain text "TAG: value" header followed by a DATA: tag
// and one channel value per line.  Every input file used here is written by the
// test itself into a unique temp directory, so the suite is self contained and
// deterministic.
//
// Build with BUILD_TESTS=ON:
//   cmake -DBUILD_TESTS=ON ..
//   cmake --build . --target test_mca_io
//   ctest  (or ./bin/test_mca_io)

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "data_struct/scaler_lookup.h"
#include "io/file/mca_io.h"
#include "data_struct/spectra.h"

namespace
{

// ============================================================
// Helpers
// ============================================================

// Write raw bytes to disk exactly as given (no newline translation).
void write_raw(const std::string& path, const std::string& contents)
{
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out.write(contents.data(), static_cast<std::streamsize>(contents.size()));
    out.close();
}

std::string read_raw(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

// Build a minimal, well formed MCA file body with `n` channels whose values are
// supplied by the caller.
std::string make_mca(const std::vector<float>& data,
                     float real_time = 1.25f,
                     float live_time = 1.0f,
                     bool include_live_time = true,
                     bool include_channels = true)
{
    std::ostringstream ss;
    ss << "VERSION: 3.1\n";
    ss << "ELEMENTS: 1\n";
    ss << "DATE: \n";
    if (include_channels)
    {
        ss << "CHANNELS: " << data.size() << "\n";
    }
    ss << "REAL_TIME: " << real_time << "\n";
    if (include_live_time)
    {
        ss << "LIVE_TIME: " << live_time << "\n";
    }
    ss << "CAL_OFFSET: 0.5\n";
    ss << "CAL_SLOPE: 0.01\n";
    ss << "CAL_QUAD: 0.0\n";
    ss << "DATA: \n";
    for (float v : data)
    {
        ss << v << "\n";
    }
    return ss.str();
}

// Find the value that follows "TAG: " on its own line.
std::string find_tag_value(const std::string& contents, const std::string& tag)
{
    std::istringstream ss(contents);
    for (std::string line; std::getline(ss, line); )
    {
        if (line.rfind(tag + ":", 0) == 0)
        {
            std::string v = line.substr(tag.size() + 1);
            while (!v.empty() && (v.front() == ' ' || v.front() == '\t')) v.erase(v.begin());
            while (!v.empty() && (v.back() == ' ' || v.back() == '\r')) v.pop_back();
            return v;
        }
    }
    return "<not found>";
}

// ============================================================
// Fixture
// ============================================================

class MCA_IO_Test : public ::testing::Test
{
protected:
    std::filesystem::path tmp_dir;

    void SetUp() override
    {
        tmp_dir = std::filesystem::temp_directory_path() / "xrf_mca_io_tests";
        std::filesystem::remove_all(tmp_dir);
        std::filesystem::create_directories(tmp_dir);
    }

    void TearDown() override
    {
        std::error_code ec;
        std::filesystem::remove_all(tmp_dir, ec);
    }

    std::string tmp(const std::string& name) const
    {
        return (tmp_dir / name).string();
    }

    // Convenience: write `contents` into tmp_dir/name and return the full path.
    std::string make_file(const std::string& name, const std::string& contents) const
    {
        std::string p = tmp(name);
        write_raw(p, contents);
        return p;
    }
};

// ============================================================
// load_integrated_spectra - bad paths / malformed input
// ============================================================

TEST_F(MCA_IO_Test, Load_NonExistentFile_ReturnsFalse)
{
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(tmp("nope.mca"), spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_DirectoryPath_ReturnsFalse)
{
    std::filesystem::create_directories(tmp_dir / "a_dir");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(tmp("a_dir"), spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_ZeroLengthFile_ReturnsFalse)
{
    std::string p = make_file("empty.mca", "");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_HeaderWithNoDataTag_ReturnsFalse)
{
    std::string p = make_file("no_data.mca",
        "VERSION: 3.1\nELEMENTS: 1\nCHANNELS: 4\nREAL_TIME: 1\nLIVE_TIME: 1\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_MissingChannelsTag_ReturnsFalse)
{
    // DATA: appears but CHANNELS: never did, so there is no declared size.
    std::string p = make_file("no_channels.mca",
        "VERSION: 3.1\nELEMENTS: 1\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\n2\n3\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_DataBeforeChannels_ReturnsFalse)
{
    std::string p = make_file("data_first.mca",
        "VERSION: 3.1\nDATA: \n1\n2\nCHANNELS: 2\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_ZeroChannels_ReturnsFalse)
{
    std::string p = make_file("zero_ch.mca",
        "VERSION: 3.1\nCHANNELS: 0\nDATA: \n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_NegativeChannels_ReturnsFalse)
{
    std::string p = make_file("neg_ch.mca",
        "VERSION: 3.1\nCHANNELS: -8\nDATA: \n1\n2\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_NonNumericChannels_ReturnsFalse)
{
    std::string p = make_file("bad_ch.mca",
        "VERSION: 3.1\nCHANNELS: lots\nDATA: \n1\n2\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_NonNumericElements_ReturnsFalse)
{
    std::string p = make_file("bad_elem.mca",
        "VERSION: 3.1\nELEMENTS: many\nCHANNELS: 2\nDATA: \n1\n2\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_TruncatedData_ReturnsFalse)
{
    // Declares 8 channels but only supplies 3 before EOF.
    std::string p = make_file("short_data.mca",
        "VERSION: 3.1\nCHANNELS: 8\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\n2\n3\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_NonNumericDataValue_ReturnsFalse)
{
    std::string p = make_file("bad_data.mca",
        "VERSION: 3.1\nCHANNELS: 3\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\nxyz\n3\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_EmptyDataValueLine_ReturnsFalse)
{
    std::string p = make_file("blank_data.mca",
        "VERSION: 3.1\nCHANNELS: 3\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\n\n3\n");
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

TEST_F(MCA_IO_Test, Load_EveryTruncatedPrefixOfValidFile_NeverCrashes)
{
    // Chop a valid file at every possible length; nothing may crash, and no
    // prefix that loses part of the data block may claim success.  The very
    // last prefix only drops the trailing newline, so it legitimately loads.
    const std::vector<float> data = {1, 2, 3, 4, 5, 6, 7, 8};
    const std::string full = make_mca(data);
    ASSERT_GT(full.size(), 2u);

    for (size_t len = 0; len + 1 < full.size(); ++len)
    {
        std::string p = make_file("prefix.mca", full.substr(0, len));
        data_struct::Spectra<float> spectra;
        std::unordered_map<std::string, float> pv_map;
        EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map))
            << "prefix length " << len << " should not load";
    }

    {
        // Missing only the final newline is still a complete spectra.
        std::string p = make_file("prefix.mca", full.substr(0, full.size() - 1));
        data_struct::Spectra<float> spectra;
        std::unordered_map<std::string, float> pv_map;
        EXPECT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    }

    // The full file, by contrast, loads.
    std::string p = make_file("prefix.mca", full);
    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

// ============================================================
// load_integrated_spectra - happy paths
// ============================================================

TEST_F(MCA_IO_Test, Load_ValidFile_ReturnsTrueAndLoadsValues)
{
    const std::vector<float> data = {0, 10, 20, 30, 40, 50};
    std::string p = make_file("good.mca", make_mca(data));

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    ASSERT_EQ(static_cast<size_t>(spectra.size()), data.size());
    for (size_t i = 0; i < data.size(); ++i)
    {
        EXPECT_FLOAT_EQ(spectra[static_cast<Eigen::Index>(i)], data[i]) << "i=" << i;
    }
}

TEST_F(MCA_IO_Test, Load_ValidFile_PopulatesPvMap)
{
    std::string p = make_file("pv.mca", make_mca({1, 2}));

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    ASSERT_TRUE(pv_map.contains("VERSION"));
    EXPECT_FLOAT_EQ(pv_map.at("VERSION"), 3.1f);
    ASSERT_TRUE(pv_map.contains("CHANNELS"));
    EXPECT_FLOAT_EQ(pv_map.at("CHANNELS"), 2.0f);
    ASSERT_TRUE(pv_map.contains("CAL_OFFSET"));
    EXPECT_FLOAT_EQ(pv_map.at("CAL_OFFSET"), 0.5f);
    ASSERT_TRUE(pv_map.contains("CAL_SLOPE"));
    EXPECT_FLOAT_EQ(pv_map.at("CAL_SLOPE"), 0.01f);
    ASSERT_TRUE(pv_map.contains("CAL_QUAD"));
    EXPECT_FLOAT_EQ(pv_map.at("CAL_QUAD"), 0.0f);
}

TEST_F(MCA_IO_Test, Load_ValidFile_SetsRealAndLiveTime)
{
    std::string p = make_file("times.mca", make_mca({1, 2, 3}, 2.5f, 2.0f));

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    EXPECT_FLOAT_EQ(spectra.elapsed_realtime(), 2.5f);
    EXPECT_FLOAT_EQ(spectra.elapsed_livetime(), 2.0f);
}

TEST_F(MCA_IO_Test, Load_NoLiveTimeTag_RecalculatesLivetimeFromRealtime)
{
    // With no ICR/OCR, recalc_elapsed_livetime() copies realtime into livetime.
    std::string p = make_file("no_lt.mca", make_mca({1, 2, 3}, 3.5f, 0.0f, false));

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    EXPECT_FLOAT_EQ(spectra.elapsed_realtime(), 3.5f);
    EXPECT_FLOAT_EQ(spectra.elapsed_livetime(), 3.5f);
}

TEST_F(MCA_IO_Test, Load_SingleChannel_Works)
{
    std::string p = make_file("one.mca", make_mca({42}));

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    ASSERT_EQ(spectra.size(), 1);
    EXPECT_FLOAT_EQ(spectra[0], 42.0f);
}

TEST_F(MCA_IO_Test, Load_NegativeAndLargeValues_Preserved)
{
    std::string p = make_file("extremes.mca",
        "VERSION: 3.1\nCHANNELS: 4\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n"
        "-1234.5\n0\n1e20\n-1e-20\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    ASSERT_EQ(spectra.size(), 4);
    EXPECT_FLOAT_EQ(spectra[0], -1234.5f);
    EXPECT_FLOAT_EQ(spectra[1], 0.0f);
    EXPECT_FLOAT_EQ(spectra[2], 1e20f);
    EXPECT_FLOAT_EQ(spectra[3], -1e-20f);
}

TEST_F(MCA_IO_Test, Load_CrLfLineEndings_Handled)
{
    std::string p = make_file("crlf.mca",
        "VERSION: 3.1\r\nCHANNELS: 3\r\nREAL_TIME: 2\r\nLIVE_TIME: 1\r\nDATA: \r\n7\r\n8\r\n9\r\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    ASSERT_EQ(spectra.size(), 3);
    EXPECT_FLOAT_EQ(spectra[0], 7.0f);
    EXPECT_FLOAT_EQ(spectra[1], 8.0f);
    EXPECT_FLOAT_EQ(spectra[2], 9.0f);
    EXPECT_FLOAT_EQ(spectra.elapsed_realtime(), 2.0f);
}

TEST_F(MCA_IO_Test, Load_UnknownTagsAreIgnored)
{
    std::string p = make_file("unknown.mca",
        "VERSION: 3.1\nSOMETHING_ELSE: hello world\nCHANNELS: 2\n"
        "REAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n5\n6\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    EXPECT_FALSE(pv_map.contains("SOMETHING_ELSE"));
    EXPECT_FLOAT_EQ(spectra[0], 5.0f);
}

TEST_F(MCA_IO_Test, Load_UnsupportedVersion_StillLoads)
{
    std::string p = make_file("v2.mca",
        "VERSION: 2.0\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    EXPECT_FLOAT_EQ(pv_map.at("VERSION"), 2.0f);
}

TEST_F(MCA_IO_Test, Load_NonNumericVersion_DefaultsToZero)
{
    std::string p = make_file("badver.mca",
        "VERSION: alpha\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    ASSERT_TRUE(pv_map.contains("VERSION"));
    EXPECT_FLOAT_EQ(pv_map.at("VERSION"), 0.0f);
}

TEST_F(MCA_IO_Test, Load_NonNumericCalibration_DefaultsToZero)
{
    std::string p = make_file("badcal.mca",
        "VERSION: 3.1\nCHANNELS: 2\nCAL_OFFSET: n/a\nCAL_SLOPE: n/a\nCAL_QUAD: n/a\n"
        "REAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    EXPECT_FLOAT_EQ(pv_map.at("CAL_OFFSET"), 0.0f);
    EXPECT_FLOAT_EQ(pv_map.at("CAL_SLOPE"), 0.0f);
    EXPECT_FLOAT_EQ(pv_map.at("CAL_QUAD"), 0.0f);
}

TEST_F(MCA_IO_Test, Load_MultipleElementsTag_WarnsButLoads)
{
    std::string p = make_file("four_elem.mca",
        "VERSION: 3.1\nELEMENTS: 4\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\nDATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    EXPECT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
}

// ============================================================
// load_integrated_spectra - ENVIRONMENT handling
// ============================================================

TEST_F(MCA_IO_Test, Load_EnvironmentEntries_StoredInPvMap)
{
    std::string p = make_file("env.mca",
        "VERSION: 3.1\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\n"
        "ENVIRONMENT: SR_CURRENT=\"102.25\"\n"
        "ENVIRONMENT: UPSTREAM_IONCHAMBER=\"7.5\"\n"
        "DATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    ASSERT_TRUE(pv_map.contains("SR_CURRENT"));
    EXPECT_FLOAT_EQ(pv_map.at("SR_CURRENT"), 102.25f);
    ASSERT_TRUE(pv_map.contains("UPSTREAM_IONCHAMBER"));
    EXPECT_FLOAT_EQ(pv_map.at("UPSTREAM_IONCHAMBER"), 7.5f);
}

TEST_F(MCA_IO_Test, Load_EnvironmentIcrOcr_UpdateSpectraCounts)
{
    std::string p = make_file("icr.mca",
        "VERSION: 3.1\nCHANNELS: 2\nREAL_TIME: 2\nLIVE_TIME: 1\n"
        "ENVIRONMENT: ICR1=\"5000\"\n"
        "ENVIRONMENT: OCR1=\"4000\"\n"
        "DATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    EXPECT_FLOAT_EQ(spectra.input_counts(), 5000.0f);
    EXPECT_FLOAT_EQ(spectra.output_counts(), 4000.0f);
}

TEST_F(MCA_IO_Test, Load_EnvironmentIcrOcrWithoutLiveTime_RecalculatesLivetime)
{
    // livetime = realtime * ocr / icr = 2.0 * 4000 / 5000 = 1.6
    std::string p = make_file("icr_recalc.mca",
        "VERSION: 3.1\nCHANNELS: 2\nREAL_TIME: 2\n"
        "ENVIRONMENT: ICR1=\"5000\"\n"
        "ENVIRONMENT: OCR1=\"4000\"\n"
        "DATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));

    EXPECT_FLOAT_EQ(spectra.elapsed_livetime(), 1.6f);
}

TEST_F(MCA_IO_Test, Load_EnvironmentWithoutEquals_Ignored)
{
    std::string p = make_file("env_noeq.mca",
        "VERSION: 3.1\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\n"
        "ENVIRONMENT: justsometext\n"
        "DATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    EXPECT_FALSE(pv_map.contains("justsometext"));
}

TEST_F(MCA_IO_Test, Load_EnvironmentWithUnquotedValue_Ignored)
{
    std::string p = make_file("env_unquoted.mca",
        "VERSION: 3.1\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\n"
        "ENVIRONMENT: SOME_PV=3.5\n"
        "DATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    EXPECT_FALSE(pv_map.contains("SOME_PV"));
}

TEST_F(MCA_IO_Test, Load_EnvironmentWithNonNumericValue_DefaultsToZero)
{
    std::string p = make_file("env_bad.mca",
        "VERSION: 3.1\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\n"
        "ENVIRONMENT: SOME_PV=\"notanumber\"\n"
        "DATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    ASSERT_TRUE(pv_map.contains("SOME_PV"));
    EXPECT_FLOAT_EQ(pv_map.at("SOME_PV"), 0.0f);
}

TEST_F(MCA_IO_Test, Load_EnvironmentWithUnterminatedQuote_Ignored)
{
    std::string p = make_file("env_quote.mca",
        "VERSION: 3.1\nCHANNELS: 2\nREAL_TIME: 1\nLIVE_TIME: 1\n"
        "ENVIRONMENT: SOME_PV=\"3.5\n"
        "DATA: \n1\n2\n");

    data_struct::Spectra<float> spectra;
    std::unordered_map<std::string, float> pv_map;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, spectra, pv_map));
    EXPECT_FALSE(pv_map.contains("SOME_PV"));
}

// ============================================================
// save_integrated_spectra
// ============================================================

TEST_F(MCA_IO_Test, Save_NullSpectra_ReturnsFalse)
{
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::save_integrated_spectra<float>(tmp("null.mca"), nullptr, pv_map));
}

TEST_F(MCA_IO_Test, Save_UnwritablePath_ReturnsFalse)
{
    data_struct::Spectra<float> spectra(4);
    spectra.setZero();
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::save_integrated_spectra<float>(
        tmp("no_such_dir/out.mca"), &spectra, pv_map));
}

TEST_F(MCA_IO_Test, Save_DirectoryPath_ReturnsFalse)
{
    std::filesystem::create_directories(tmp_dir / "out_dir");
    data_struct::Spectra<float> spectra(4);
    spectra.setZero();
    std::unordered_map<std::string, float> pv_map;
    EXPECT_FALSE(io::file::mca::save_integrated_spectra<float>(tmp("out_dir"), &spectra, pv_map));
}

TEST_F(MCA_IO_Test, Save_WritesExpectedHeaderTags)
{
    data_struct::Spectra<float> spectra(3);
    spectra[0] = 1; spectra[1] = 2; spectra[2] = 3;
    spectra.elapsed_realtime(2.5f);
    spectra.elapsed_livetime(2.0f);

    std::unordered_map<std::string, float> pv_map;
    std::string p = tmp("saved.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &spectra, pv_map));

    std::string contents = read_raw(p);
    EXPECT_EQ(find_tag_value(contents, "VERSION"), "3.1");
    EXPECT_EQ(find_tag_value(contents, "ELEMENTS"), "1");
    EXPECT_EQ(find_tag_value(contents, "CHANNELS"), "3");
    EXPECT_EQ(find_tag_value(contents, "REAL_TIME"), "2.5");
    EXPECT_EQ(find_tag_value(contents, "LIVE_TIME"), "2");
    EXPECT_NE(contents.find("DATA:"), std::string::npos);
}

TEST_F(MCA_IO_Test, Save_WritesCalibrationAndIonChambersFromPvMap)
{
    data_struct::Spectra<float> spectra(2);
    spectra.setZero();

    std::unordered_map<std::string, float> pv_map;
    pv_map[STR_ENERGY_OFFSET]    = 0.25f;
    pv_map[STR_ENERGY_SLOPE]     = 0.01f;
    pv_map[STR_ENERGY_QUADRATIC] = 0.5f;
    pv_map[STR_SR_CURRENT]       = 101.5f;
    pv_map[STR_US_IC]            = 11.0f;
    pv_map[STR_US_FM]            = 12.0f;
    pv_map[STR_DS_IC]            = 13.0f;

    std::string p = tmp("saved_cal.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &spectra, pv_map));

    std::string contents = read_raw(p);
    EXPECT_EQ(find_tag_value(contents, "CAL_OFFSET"), "0.25");
    EXPECT_EQ(find_tag_value(contents, "CAL_SLOPE"), "0.01");
    EXPECT_EQ(find_tag_value(contents, "CAL_QUAD"), "0.5");
    EXPECT_NE(contents.find("SRCURRENT=\"101.5\""), std::string::npos);
    EXPECT_NE(contents.find("UPSTREAM_IONCHAMBER=\"11\""), std::string::npos);
    EXPECT_NE(contents.find("DOWNSTREAM_IONCHAMBER=\"13\""), std::string::npos);
    EXPECT_NE(contents.find("UPSTREAM_FLUX_MONITOR=\"12\""), std::string::npos);
}

TEST_F(MCA_IO_Test, Save_MissingPvMapEntries_DefaultToZero)
{
    data_struct::Spectra<float> spectra(1);
    spectra.setZero();
    std::unordered_map<std::string, float> pv_map; // deliberately empty

    std::string p = tmp("saved_defaults.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &spectra, pv_map));

    std::string contents = read_raw(p);
    EXPECT_EQ(find_tag_value(contents, "CAL_OFFSET"), "0");
    EXPECT_EQ(find_tag_value(contents, "CAL_SLOPE"), "0");
    EXPECT_EQ(find_tag_value(contents, "CAL_QUAD"), "0");
    EXPECT_NE(contents.find("SRCURRENT=\"0\""), std::string::npos);
}

// ============================================================
// Round trip: save -> load
// ============================================================

TEST_F(MCA_IO_Test, RoundTrip_SpectraValuesAndTimesPreserved)
{
    const int n = 64;
    data_struct::Spectra<float> original(n);
    for (int i = 0; i < n; ++i)
    {
        original[i] = static_cast<float>(i * 3);
    }
    original.elapsed_realtime(5.25f);
    original.elapsed_livetime(4.5f);

    std::unordered_map<std::string, float> save_pvs;
    save_pvs[STR_ENERGY_OFFSET] = 0.125f;
    save_pvs[STR_ENERGY_SLOPE]  = 0.025f;

    std::string p = tmp("roundtrip.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &original, save_pvs));

    data_struct::Spectra<float> loaded;
    std::unordered_map<std::string, float> load_pvs;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, loaded, load_pvs));

    ASSERT_EQ(loaded.size(), original.size());
    for (int i = 0; i < n; ++i)
    {
        EXPECT_FLOAT_EQ(loaded[i], original[i]) << "i=" << i;
    }
    EXPECT_FLOAT_EQ(loaded.elapsed_realtime(), 5.25f);
    EXPECT_FLOAT_EQ(loaded.elapsed_livetime(), 4.5f);
    EXPECT_FLOAT_EQ(load_pvs.at("CHANNELS"), static_cast<float>(n));
    EXPECT_FLOAT_EQ(load_pvs.at("CAL_OFFSET"), 0.125f);
    EXPECT_FLOAT_EQ(load_pvs.at("CAL_SLOPE"), 0.025f);
}

TEST_F(MCA_IO_Test, RoundTrip_SingleChannel)
{
    data_struct::Spectra<float> original(1);
    original[0] = 123.5f;
    original.elapsed_realtime(1.0f);
    original.elapsed_livetime(1.0f);

    std::unordered_map<std::string, float> pvs;
    std::string p = tmp("roundtrip1.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &original, pvs));

    data_struct::Spectra<float> loaded;
    std::unordered_map<std::string, float> load_pvs;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, loaded, load_pvs));
    ASSERT_EQ(loaded.size(), 1);
    EXPECT_FLOAT_EQ(loaded[0], 123.5f);
}

TEST_F(MCA_IO_Test, RoundTrip_NegativeValuesPreserved)
{
    data_struct::Spectra<float> original(4);
    original[0] = -1.5f; original[1] = 0.0f; original[2] = 2.25f; original[3] = -1000.0f;
    original.elapsed_realtime(1.0f);
    original.elapsed_livetime(1.0f);

    std::unordered_map<std::string, float> pvs;
    std::string p = tmp("roundtrip_neg.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &original, pvs));

    data_struct::Spectra<float> loaded;
    std::unordered_map<std::string, float> load_pvs;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, loaded, load_pvs));
    ASSERT_EQ(loaded.size(), 4);
    EXPECT_FLOAT_EQ(loaded[0], -1.5f);
    EXPECT_FLOAT_EQ(loaded[3], -1000.0f);
}

TEST_F(MCA_IO_Test, RoundTrip_EmptySpectraWritesZeroChannelsWhichWillNotReload)
{
    // A zero length spectra is writable, but "CHANNELS: 0" is rejected on load.
    // Documented here so the asymmetry is visible rather than surprising.
    data_struct::Spectra<float> original;
    std::unordered_map<std::string, float> pvs;
    std::string p = tmp("roundtrip_empty.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &original, pvs));
    EXPECT_EQ(find_tag_value(read_raw(p), "CHANNELS"), "0");

    data_struct::Spectra<float> loaded;
    std::unordered_map<std::string, float> load_pvs;
    EXPECT_FALSE(io::file::mca::load_integrated_spectra<float>(p, loaded, load_pvs));
}

TEST_F(MCA_IO_Test, RoundTrip_DoublePrecisionInstantiation)
{
    // Exercise the T_real = double instantiation of both functions.
    data_struct::Spectra<double> original(8);
    for (int i = 0; i < 8; ++i)
    {
        original[i] = i * 1.5;
    }
    original.elapsed_realtime(1.5);
    original.elapsed_livetime(1.25);

    std::unordered_map<std::string, double> pvs;
    std::string p = tmp("roundtrip_d.mca");
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<double>(p, &original, pvs));

    data_struct::Spectra<double> loaded;
    std::unordered_map<std::string, double> load_pvs;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<double>(p, loaded, load_pvs));

    ASSERT_EQ(loaded.size(), 8);
    for (int i = 0; i < 8; ++i)
    {
        EXPECT_DOUBLE_EQ(loaded[i], original[i]) << "i=" << i;
    }
    EXPECT_DOUBLE_EQ(loaded.elapsed_realtime(), 1.5);
    EXPECT_DOUBLE_EQ(loaded.elapsed_livetime(), 1.25);
}

// ============================================================
// Known defects (disabled)
// ============================================================

// save_integrated_spectra writes the ion chamber readings under the EPICS PV
// names (SRCURRENT / UPSTREAM_IONCHAMBER / DOWNSTREAM_IONCHAMBER /
// UPSTREAM_FLUX_MONITOR) but reads them out of the pv_map under the internal
// STR_* names ("SR_Current", "US_IC", "DS_IC", "US_FM").  load_integrated_spectra
// then stores them back under the PV names, so the ion chamber values do not
// survive a save/load/save cycle.
TEST_F(MCA_IO_Test, DISABLED_RoundTrip_IonChamberValuesSurviveSaveThenLoad)
{
    data_struct::Spectra<float> original(2);
    original.setZero();

    std::unordered_map<std::string, float> save_pvs;
    save_pvs[STR_SR_CURRENT] = 101.5f;
    save_pvs[STR_US_IC]      = 11.0f;
    save_pvs[STR_DS_IC]      = 13.0f;
    save_pvs[STR_US_FM]      = 12.0f;

    std::string p = (std::filesystem::temp_directory_path() / "xrf_mca_ic_roundtrip.mca").string();
    ASSERT_TRUE(io::file::mca::save_integrated_spectra<float>(p, &original, save_pvs));

    data_struct::Spectra<float> loaded;
    std::unordered_map<std::string, float> load_pvs;
    ASSERT_TRUE(io::file::mca::load_integrated_spectra<float>(p, loaded, load_pvs));
    std::filesystem::remove(p);

    EXPECT_TRUE(load_pvs.contains(STR_SR_CURRENT));
    EXPECT_TRUE(load_pvs.contains(STR_US_IC));
    EXPECT_TRUE(load_pvs.contains(STR_DS_IC));
    EXPECT_TRUE(load_pvs.contains(STR_US_FM));
}

} // namespace
