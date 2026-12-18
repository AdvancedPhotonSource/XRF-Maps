// Unit tests for io::file::csv (src/io/file/csv_io.h)
//
// csv_io.h is a header-only collection of plain text readers and writers.  Each
// test builds its own input in a unique temp directory and, for the writers,
// parses the produced file back to check the values that were written.
//
// Build with BUILD_TESTS=ON:
//   cmake -DBUILD_TESTS=ON ..
//   cmake --build . --target test_csv_io
//   ctest  (or ./bin/test_csv_io)

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "io/file/csv_io.h"
#include "data_struct/detector.h"
#include "data_struct/element_info.h"
#include "data_struct/fit_parameters.h"
#include "data_struct/quantification_standard.h"

namespace
{

// ============================================================
// Helpers
// ============================================================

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

std::vector<std::string> split_lines(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream ss(text);
    for (std::string line; std::getline(ss, line); )
    {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        out.push_back(line);
    }
    return out;
}

std::vector<std::string> split_fields(const std::string& line)
{
    std::vector<std::string> out;
    std::istringstream ss(line);
    for (std::string f; std::getline(ss, f, ','); )
    {
        while (!f.empty() && (f.front() == ' ' || f.front() == '\t')) f.erase(f.begin());
        while (!f.empty() && (f.back() == ' ' || f.back() == '\t' || f.back() == '\r')) f.pop_back();
        out.push_back(f);
    }
    return out;
}

// First line whose first comma separated field equals `name`.
std::vector<std::string> find_row(const std::string& text, const std::string& name)
{
    for (const auto& line : split_lines(text))
    {
        auto fields = split_fields(line);
        if (!fields.empty() && fields[0] == name)
        {
            return fields;
        }
    }
    return {};
}

// "key : value" / "key: value" style scalar lines written by the save_* helpers.
std::string find_labeled(const std::string& text, const std::string& label)
{
    for (const auto& line : split_lines(text))
    {
        size_t pos = line.find(label);
        if (pos == 0)
        {
            std::string v = line.substr(label.size());
            while (!v.empty() && (v.front() == ' ' || v.front() == ':' || v.front() == ',')) v.erase(v.begin());
            while (!v.empty() && (v.back() == ' ')) v.pop_back();
            return v;
        }
    }
    return "<not found>";
}

// Fit_Parameters pre-populated with every parameter save_v9_specfit dereferences
// unconditionally with .at().
data_struct::Fit_Parameters<float> make_required_fit_params()
{
    const std::vector<std::string> required = {
        STR_ENERGY_OFFSET, STR_ENERGY_SLOPE, STR_ENERGY_QUADRATIC,
        STR_FWHM_OFFSET, STR_FWHM_FANOPRIME,
        STR_COHERENT_SCT_ENERGY, STR_COHERENT_SCT_AMPLITUDE,
        STR_COMPTON_ANGLE, STR_COMPTON_FWHM_CORR, STR_COMPTON_AMPLITUDE,
        STR_COMPTON_F_STEP, STR_COMPTON_F_TAIL, STR_COMPTON_GAMMA,
        STR_COMPTON_HI_F_TAIL, STR_COMPTON_HI_GAMMA, STR_SNIP_WIDTH,
        STR_F_STEP_OFFSET, STR_F_STEP_LINEAR, STR_F_STEP_QUADRATIC,
        STR_F_TAIL_OFFSET, STR_F_TAIL_LINEAR, STR_F_TAIL_QUADRATIC,
        STR_GAMMA_OFFSET, STR_GAMMA_LINEAR, STR_GAMMA_QUADRATIC,
        STR_KB_F_TAIL_OFFSET, STR_KB_F_TAIL_LINEAR, STR_KB_F_TAIL_QUADRATIC
    };
    data_struct::Fit_Parameters<float> fp;
    float v = 1.0f;
    for (const auto& n : required)
    {
        fp.add_parameter(data_struct::Fit_Param<float>(n, v));
        v += 1.0f;
    }
    return fp;
}

// ============================================================
// Fixture
// ============================================================

class CSV_IO_Test : public ::testing::Test
{
protected:
    std::filesystem::path tmp_dir;

    void SetUp() override
    {
        tmp_dir = std::filesystem::temp_directory_path() / "xrf_csv_io_tests";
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

    std::string make_file(const std::string& name, const std::string& contents) const
    {
        std::string p = tmp(name);
        write_raw(p, contents);
        return p;
    }
};

// ============================================================
// translate_sens_unit
// ============================================================

TEST_F(CSV_IO_Test, TranslateSensUnit_KnownIndices)
{
    EXPECT_EQ(io::file::csv::translate_sens_unit<float>(0), "pA/V");
    EXPECT_EQ(io::file::csv::translate_sens_unit<float>(1), "nA/V");
    EXPECT_EQ(io::file::csv::translate_sens_unit<float>(2), "uA/V");
    EXPECT_EQ(io::file::csv::translate_sens_unit<float>(3), "mA/V");
}

TEST_F(CSV_IO_Test, TranslateSensUnit_UnknownIndicesReturnEmpty)
{
    EXPECT_EQ(io::file::csv::translate_sens_unit<float>(-1), "");
    EXPECT_EQ(io::file::csv::translate_sens_unit<float>(4), "");
    EXPECT_EQ(io::file::csv::translate_sens_unit<float>(9999), "");
    EXPECT_EQ(io::file::csv::translate_sens_unit<double>(2), "uA/V");
}

// ============================================================
// load_raw_spectra
// ============================================================

TEST_F(CSV_IO_Test, LoadRawSpectra_NonExistentFile_ReturnsFalse)
{
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(tmp("nope.csv"), data));
    EXPECT_TRUE(data.empty());
}

TEST_F(CSV_IO_Test, LoadRawSpectra_DirectoryPath_ReturnsFalse)
{
    std::filesystem::create_directories(tmp_dir / "a_dir");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(tmp("a_dir"), data));
}

TEST_F(CSV_IO_Test, LoadRawSpectra_ZeroLengthFile_ReturnsFalse)
{
    std::string p = make_file("empty.csv", "");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(p, data));
}

TEST_F(CSV_IO_Test, LoadRawSpectra_HeaderOnly_ReturnsTrueWithEmptyColumns)
{
    std::string p = make_file("header_only.csv", "a,b,c\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    ASSERT_TRUE(io::file::csv::load_raw_spectra<float>(p, data));

    ASSERT_EQ(data.size(), 3u);
    EXPECT_EQ(data.at("a").size(), 0);
    EXPECT_EQ(data.at("b").size(), 0);
    EXPECT_EQ(data.at("c").size(), 0);
}

TEST_F(CSV_IO_Test, LoadRawSpectra_ValidFile_LoadsAllColumns)
{
    std::string p = make_file("good.csv",
        "det0,det1\n"
        "1,10\n"
        "2,20\n"
        "3,30\n");

    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    ASSERT_TRUE(io::file::csv::load_raw_spectra<float>(p, data));

    ASSERT_EQ(data.size(), 2u);
    ASSERT_EQ(data.at("det0").size(), 3);
    ASSERT_EQ(data.at("det1").size(), 3);
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_FLOAT_EQ(data.at("det0")(i), static_cast<float>(i + 1)) << "i=" << i;
        EXPECT_FLOAT_EQ(data.at("det1")(i), static_cast<float>((i + 1) * 10)) << "i=" << i;
    }
}

TEST_F(CSV_IO_Test, LoadRawSpectra_SingleColumnSingleRow)
{
    std::string p = make_file("one.csv", "only\n42.5\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    ASSERT_TRUE(io::file::csv::load_raw_spectra<float>(p, data));
    ASSERT_EQ(data.size(), 1u);
    ASSERT_EQ(data.at("only").size(), 1);
    EXPECT_FLOAT_EQ(data.at("only")(0), 42.5f);
}

TEST_F(CSV_IO_Test, LoadRawSpectra_NegativeAndScientificValues)
{
    std::string p = make_file("extremes.csv",
        "v\n-1.5\n1e20\n-2.5e-10\n0\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    ASSERT_TRUE(io::file::csv::load_raw_spectra<float>(p, data));

    ASSERT_EQ(data.at("v").size(), 4);
    EXPECT_FLOAT_EQ(data.at("v")(0), -1.5f);
    EXPECT_FLOAT_EQ(data.at("v")(1), 1e20f);
    EXPECT_FLOAT_EQ(data.at("v")(2), -2.5e-10f);
    EXPECT_FLOAT_EQ(data.at("v")(3), 0.0f);
}

TEST_F(CSV_IO_Test, LoadRawSpectra_EmptyColumnName_ReturnsFalse)
{
    std::string p = make_file("empty_name.csv", "a,,c\n1,2,3\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(p, data));
}

TEST_F(CSV_IO_Test, LoadRawSpectra_TooFewColumnsOnDataRow_ReturnsFalse)
{
    std::string p = make_file("short_row.csv", "a,b\n1,2\n3\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(p, data));
}

TEST_F(CSV_IO_Test, LoadRawSpectra_TooManyColumnsOnDataRow_ReturnsFalse)
{
    std::string p = make_file("long_row.csv", "a,b\n1,2,3\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(p, data));
}

TEST_F(CSV_IO_Test, LoadRawSpectra_NonNumericValue_ReturnsFalse)
{
    std::string p = make_file("non_numeric.csv", "a,b\n1,2\nx,4\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(p, data));
}

TEST_F(CSV_IO_Test, LoadRawSpectra_EmptyValueField_ReturnsFalse)
{
    std::string p = make_file("empty_val.csv", "a,b\n1,\n");
    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    EXPECT_FALSE(io::file::csv::load_raw_spectra<float>(p, data));
}

TEST_F(CSV_IO_Test, LoadRawSpectra_EveryTruncatedPrefix_NeverCrashes)
{
    const std::string full = "aa,bb\n1,2\n3,4\n5,6\n";
    for (size_t len = 0; len <= full.size(); ++len)
    {
        std::string p = make_file("prefix.csv", full.substr(0, len));
        std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
        // Only "does not crash / does not read out of bounds" is asserted for the
        // arbitrary prefixes; a prefix that happens to end on a row boundary is a
        // legitimately complete file.
        bool ok = io::file::csv::load_raw_spectra<float>(p, data);
        if (ok)
        {
            for (const auto& itr : data)
            {
                EXPECT_GE(itr.second.size(), 0);
            }
        }
    }
}

TEST_F(CSV_IO_Test, LoadRawSpectra_DoublePrecisionInstantiation)
{
    std::string p = make_file("d.csv", "v\n0.1\n0.2\n");
    std::unordered_map<std::string, data_struct::ArrayTr<double>> data;
    ASSERT_TRUE(io::file::csv::load_raw_spectra<double>(p, data));
    EXPECT_DOUBLE_EQ(data.at("v")(0), 0.1);
    EXPECT_DOUBLE_EQ(data.at("v")(1), 0.2);
}

// ============================================================
// save_fit_and_int_spectra_labeled / save_fit_and_int_spectra
// ============================================================

namespace
{
data_struct::ArrayTr<float> ramp(int n, float start, float step)
{
    data_struct::ArrayTr<float> a(n);
    for (int i = 0; i < n; ++i) a(i) = start + step * static_cast<float>(i);
    return a;
}
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_NullArguments_ReturnFalse)
{
    auto e = ramp(4, 1.0f, 1.0f);
    auto s = ramp(4, 10.0f, 1.0f);
    auto m = ramp(4, 20.0f, 1.0f);
    auto b = ramp(4, 30.0f, 1.0f);
    std::string p = tmp("null.csv");

    EXPECT_FALSE(io::file::csv::save_fit_and_int_spectra<float>(p, nullptr, &s, &m, &b));
    EXPECT_FALSE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, nullptr, &m, &b));
    EXPECT_FALSE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, &s, nullptr, &b));
    EXPECT_FALSE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, &s, &m, nullptr));
    EXPECT_FALSE(std::filesystem::exists(p));
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_MismatchedSizes_ReturnsFalse)
{
    auto e = ramp(4, 1.0f, 1.0f);
    auto s = ramp(3, 10.0f, 1.0f);   // wrong length
    auto m = ramp(4, 20.0f, 1.0f);
    auto b = ramp(4, 30.0f, 1.0f);
    EXPECT_FALSE(io::file::csv::save_fit_and_int_spectra<float>(tmp("mismatch.csv"), &e, &s, &m, &b));
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_MismatchedLabeledSpectra_ReturnsFalse)
{
    auto e = ramp(4, 1.0f, 1.0f);
    auto s = ramp(4, 10.0f, 1.0f);
    auto m = ramp(4, 20.0f, 1.0f);
    auto b = ramp(4, 30.0f, 1.0f);

    std::unordered_map<std::string, data_struct::ArrayTr<float>> labeled;
    labeled[STR_K_A_LINES] = ramp(2, 1.0f, 1.0f);   // wrong length

    EXPECT_FALSE(io::file::csv::save_fit_and_int_spectra_labeled<float>(
        tmp("bad_labeled.csv"), &e, &s, &m, &b, &labeled));
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_UnwritablePath_ReturnsFalse)
{
    auto e = ramp(2, 1.0f, 1.0f);
    auto s = ramp(2, 1.0f, 1.0f);
    auto m = ramp(2, 1.0f, 1.0f);
    auto b = ramp(2, 1.0f, 1.0f);
    EXPECT_FALSE(io::file::csv::save_fit_and_int_spectra<float>(
        tmp("missing_dir/out.csv"), &e, &s, &m, &b));
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_NoLabels_WritesHeaderAndZeroedLabelColumns)
{
    auto e = ramp(3, 1.0f, 1.0f);
    auto s = ramp(3, 10.0f, 1.0f);
    auto m = ramp(3, 20.0f, 1.0f);
    auto b = ramp(3, 30.0f, 1.0f);

    std::string p = tmp("spectra.csv");
    ASSERT_TRUE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, &s, &m, &b));

    auto lines = split_lines(read_raw(p));
    ASSERT_EQ(lines.size(), 4u);  // header + 3 rows
    EXPECT_EQ(lines[0].rfind("Energy,Spectrum,Fitted,Background,", 0), 0u);

    for (int i = 0; i < 3; ++i)
    {
        auto f = split_fields(lines[i + 1]);
        ASSERT_EQ(f.size(), 14u) << "row " << i;
        EXPECT_FLOAT_EQ(std::stof(f[0]), e(i));
        EXPECT_FLOAT_EQ(std::stof(f[1]), s(i));
        EXPECT_FLOAT_EQ(std::stof(f[2]), m(i));
        EXPECT_FLOAT_EQ(std::stof(f[3]), b(i));
        for (size_t k = 4; k < 14; ++k)
        {
            EXPECT_FLOAT_EQ(std::stof(f[k]), 0.0f) << "row " << i << " col " << k;
        }
    }
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_WithLabels_WritesLabeledColumns)
{
    const int n = 2;
    auto e = ramp(n, 1.0f, 1.0f);
    auto s = ramp(n, 10.0f, 1.0f);
    auto m = ramp(n, 20.0f, 1.0f);
    auto b = ramp(n, 30.0f, 1.0f);

    std::unordered_map<std::string, data_struct::ArrayTr<float>> labeled;
    const std::vector<std::string> names = {
        STR_K_A_LINES, STR_K_B_LINES, STR_L_LINES, STR_M_LINES, STR_STEP_LINES,
        STR_TAIL_LINES, STR_ELASTIC_LINES, STR_COMPTON_LINES, STR_PILEUP_LINES,
        STR_ESCAPE_LINES };
    for (size_t k = 0; k < names.size(); ++k)
    {
        labeled[names[k]] = ramp(n, 100.0f * static_cast<float>(k + 1), 1.0f);
    }

    std::string p = tmp("labeled.csv");
    ASSERT_TRUE(io::file::csv::save_fit_and_int_spectra_labeled<float>(p, &e, &s, &m, &b, &labeled));

    auto lines = split_lines(read_raw(p));
    ASSERT_EQ(lines.size(), static_cast<size_t>(n + 1));
    for (int i = 0; i < n; ++i)
    {
        auto f = split_fields(lines[i + 1]);
        ASSERT_EQ(f.size(), 14u);
        for (size_t k = 0; k < names.size(); ++k)
        {
            EXPECT_FLOAT_EQ(std::stof(f[4 + k]), labeled.at(names[k])(i))
                << "row " << i << " label " << names[k];
        }
    }
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_PartialLabels_OnlyPresentOnesAreWritten)
{
    const int n = 1;
    auto e = ramp(n, 1.0f, 1.0f);
    auto s = ramp(n, 2.0f, 1.0f);
    auto m = ramp(n, 3.0f, 1.0f);
    auto b = ramp(n, 4.0f, 1.0f);

    std::unordered_map<std::string, data_struct::ArrayTr<float>> labeled;
    labeled[STR_ELASTIC_LINES] = ramp(n, 77.0f, 0.0f);

    std::string p = tmp("partial.csv");
    ASSERT_TRUE(io::file::csv::save_fit_and_int_spectra_labeled<float>(p, &e, &s, &m, &b, &labeled));

    auto lines = split_lines(read_raw(p));
    ASSERT_EQ(lines.size(), 2u);
    auto f = split_fields(lines[1]);
    ASSERT_EQ(f.size(), 14u);
    EXPECT_FLOAT_EQ(std::stof(f[10]), 77.0f);  // elastic is the 7th label column
    EXPECT_FLOAT_EQ(std::stof(f[4]), 0.0f);    // K alpha untouched
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_EmptySpectra_WritesHeaderOnly)
{
    data_struct::ArrayTr<float> e(0), s(0), m(0), b(0);
    std::string p = tmp("empty_spectra.csv");
    ASSERT_TRUE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, &s, &m, &b));

    auto lines = split_lines(read_raw(p));
    ASSERT_EQ(lines.size(), 1u);
    EXPECT_EQ(lines[0].rfind("Energy,", 0), 0u);
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_SingleChannel)
{
    auto e = ramp(1, 5.5f, 0.0f);
    auto s = ramp(1, 6.5f, 0.0f);
    auto m = ramp(1, 7.5f, 0.0f);
    auto b = ramp(1, 8.5f, 0.0f);

    std::string p = tmp("single.csv");
    ASSERT_TRUE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, &s, &m, &b));

    auto lines = split_lines(read_raw(p));
    ASSERT_EQ(lines.size(), 2u);
    auto f = split_fields(lines[1]);
    EXPECT_FLOAT_EQ(std::stof(f[0]), 5.5f);
    EXPECT_FLOAT_EQ(std::stof(f[3]), 8.5f);
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_NegativeValuesPreserved)
{
    auto e = ramp(2, -5.0f, 1.0f);
    auto s = ramp(2, -100.0f, 1.0f);
    auto m = ramp(2, 0.0f, -1.0f);
    auto b = ramp(2, 0.0f, 0.0f);

    std::string p = tmp("neg.csv");
    ASSERT_TRUE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, &s, &m, &b));

    auto lines = split_lines(read_raw(p));
    auto f = split_fields(lines[1]);
    EXPECT_FLOAT_EQ(std::stof(f[0]), -5.0f);
    EXPECT_FLOAT_EQ(std::stof(f[1]), -100.0f);
}

TEST_F(CSV_IO_Test, SaveFitAndIntSpectra_RoundTripsThroughLoadRawSpectra)
{
    // The written file is itself a valid "named columns" CSV, so load_raw_spectra
    // can read it back; this is the closest thing csv_io has to a round trip.
    const int n = 5;
    auto e = ramp(n, 0.0f, 0.5f);
    auto s = ramp(n, 100.0f, 10.0f);
    auto m = ramp(n, 200.0f, 10.0f);
    auto b = ramp(n, 1.0f, 1.0f);

    std::string p = tmp("roundtrip.csv");
    ASSERT_TRUE(io::file::csv::save_fit_and_int_spectra<float>(p, &e, &s, &m, &b));

    std::unordered_map<std::string, data_struct::ArrayTr<float>> data;
    ASSERT_TRUE(io::file::csv::load_raw_spectra<float>(p, data));

    ASSERT_TRUE(data.contains("Energy"));
    ASSERT_TRUE(data.contains("Spectrum"));
    ASSERT_TRUE(data.contains("Fitted"));
    ASSERT_TRUE(data.contains("Background"));
    ASSERT_EQ(data.at("Energy").size(), n);
    for (int i = 0; i < n; ++i)
    {
        EXPECT_FLOAT_EQ(data.at("Energy")(i), e(i)) << "i=" << i;
        EXPECT_FLOAT_EQ(data.at("Spectrum")(i), s(i)) << "i=" << i;
        EXPECT_FLOAT_EQ(data.at("Fitted")(i), m(i)) << "i=" << i;
        EXPECT_FLOAT_EQ(data.at("Background")(i), b(i)) << "i=" << i;
    }
}

// ============================================================
// save_calibration_curve
// ============================================================

TEST_F(CSV_IO_Test, SaveCalibrationCurve_NullArguments_ReturnFalse)
{
    data_struct::Detector<float> det(0);
    std::map<std::string, data_struct::Quantification_Standard<float>> standards;
    data_struct::Quantification_Scaler_Struct<float> quants;
    std::string p = tmp("calib.csv");

    EXPECT_FALSE(io::file::csv::save_calibration_curve<float>(
        p, nullptr, &standards, data_struct::Fitting_Routines::ROI, STR_DS_IC, &quants));
    EXPECT_FALSE(io::file::csv::save_calibration_curve<float>(
        p, &det, nullptr, data_struct::Fitting_Routines::ROI, STR_DS_IC, &quants));
    EXPECT_FALSE(io::file::csv::save_calibration_curve<float>(
        p, &det, &standards, data_struct::Fitting_Routines::ROI, STR_DS_IC, nullptr));
    EXPECT_FALSE(std::filesystem::exists(p));
}

TEST_F(CSV_IO_Test, SaveCalibrationCurve_NullDetectorElement_ReturnsFalse)
{
    data_struct::Detector<float> det(0);
    det.detector_element = nullptr;
    std::map<std::string, data_struct::Quantification_Standard<float>> standards;
    data_struct::Quantification_Scaler_Struct<float> quants;

    EXPECT_FALSE(io::file::csv::save_calibration_curve<float>(
        tmp("calib.csv"), &det, &standards, data_struct::Fitting_Routines::ROI, STR_DS_IC, &quants));
}

TEST_F(CSV_IO_Test, SaveCalibrationCurve_UnwritablePath_ReturnsFalse)
{
    data_struct::Detector<float> det(0);
    std::map<std::string, data_struct::Quantification_Standard<float>> standards;
    data_struct::Quantification_Scaler_Struct<float> quants;

    EXPECT_FALSE(io::file::csv::save_calibration_curve<float>(
        tmp("no_dir/calib.csv"), &det, &standards,
        data_struct::Fitting_Routines::ROI, STR_DS_IC, &quants));
}

TEST_F(CSV_IO_Test, SaveCalibrationCurve_WritesDetectorSettingsAndStandards)
{
    data_struct::Detector<float> det(0);
    det.beryllium_window_thickness = 24.0f;
    det.germanium_dead_layer = 1.5f;
    det.detector_chip_thickness = 350.0f;
    det.incident_energy = 12.0f;
    det.airpath = 2.5f;
    det.avg_quantification_scaler_map[STR_DS_IC] = 7.5f;

    data_struct::Quantification_Standard<float> std1;
    std1.sr_current = 101.0f;
    std1.US_IC = 11.0f;
    std1.US_FM = 12.0f;
    std1.DS_IC = 13.0f;
    det.quantification_standards["std_a.mda"] = std1;

    std::map<std::string, data_struct::Quantification_Standard<float>> standards;
    standards["std_a.mda"] = std1;

    data_struct::Quantification_Scaler_Struct<float> quants;
    quants.curve_quant_map[data_struct::Electron_Shell::K_SHELL][25].name = "Fe";
    quants.curve_quant_map[data_struct::Electron_Shell::K_SHELL][25].calib_curve_val = 3.25f;

    std::string p = tmp("calib_ok.csv");
    ASSERT_TRUE(io::file::csv::save_calibration_curve<float>(
        p, &det, &standards, data_struct::Fitting_Routines::ROI, STR_DS_IC, &quants));

    std::string contents = read_raw(p);
    EXPECT_NE(contents.find("Standard Filename: std_a.mda"), std::string::npos);
    EXPECT_EQ(find_labeled(contents, " SR_Current"), "101");
    EXPECT_EQ(find_labeled(contents, " US_IC"), "11");
    EXPECT_EQ(find_labeled(contents, " DS_IC"), "13");
    EXPECT_EQ(find_labeled(contents, "beryllium_window_thickness"), "24");
    EXPECT_EQ(find_labeled(contents, "germanium_dead_layer"), "1.5");
    EXPECT_EQ(find_labeled(contents, "detector_chip_thickness"), "350");
    EXPECT_EQ(find_labeled(contents, "incident_energy"), "12");
    EXPECT_EQ(find_labeled(contents, "airpath"), "2.5");
    EXPECT_EQ(find_labeled(contents, "detector_element"), "Si");
    EXPECT_EQ(find_labeled(contents, STR_DS_IC), "7.5");
    EXPECT_NE(contents.find("Element,Z,K Shell,L Shell,M Shell"), std::string::npos);
}

TEST_F(CSV_IO_Test, SaveCalibrationCurve_WritesPerShellCountsFromStandards)
{
    data_struct::Detector<float> det(0);

    data_struct::Quantification_Standard<float> std1;
    std1.element_counts[data_struct::Fitting_Routines::ROI]["Fe"] = 1234.0f;
    std::map<std::string, data_struct::Quantification_Standard<float>> standards;
    standards["s"] = std1;

    data_struct::Quantification_Scaler_Struct<float> quants;
    auto& k = quants.curve_quant_map[data_struct::Electron_Shell::K_SHELL];
    k[25].name = "Fe";
    k[25].Z = 26;
    k[25].e_cal_ratio = 0.5f;
    k[25].weight = 0.25f;
    k[25].calib_curve_val = 9.0f;
    quants.curve_quant_map[data_struct::Electron_Shell::L_SHELL][25].name = "Fe";
    quants.curve_quant_map[data_struct::Electron_Shell::M_SHELL][25].name = "Fe";

    std::string p = tmp("calib_counts.csv");
    ASSERT_TRUE(io::file::csv::save_calibration_curve<float>(
        p, &det, &standards, data_struct::Fitting_Routines::ROI, STR_DS_IC, &quants));

    std::string contents = read_raw(p);
    auto fe = find_row(contents, "Fe");
    ASSERT_FALSE(fe.empty());
    EXPECT_EQ(fe[1], "26");       // Z
    EXPECT_EQ(fe[2], "1234");     // counts taken from the standard
    EXPECT_EQ(fe[3], "0.5");      // e_cal_ratio

    // The L and M shell blocks append "_L" / "_M" to the element name.
    EXPECT_NE(contents.find("Fe_L"), std::string::npos);
    EXPECT_NE(contents.find("Fe_M"), std::string::npos);
}

TEST_F(CSV_IO_Test, SaveCalibrationCurve_StandardMissingRoutine_WritesZeroCounts)
{
    data_struct::Detector<float> det(0);
    data_struct::Quantification_Standard<float> std1;  // no element_counts at all
    std::map<std::string, data_struct::Quantification_Standard<float>> standards;
    standards["s"] = std1;

    data_struct::Quantification_Scaler_Struct<float> quants;
    quants.curve_quant_map[data_struct::Electron_Shell::K_SHELL][25].name = "Fe";
    quants.curve_quant_map[data_struct::Electron_Shell::K_SHELL][25].Z = 26;

    std::string p = tmp("calib_nocounts.csv");
    ASSERT_TRUE(io::file::csv::save_calibration_curve<float>(
        p, &det, &standards, data_struct::Fitting_Routines::NNLS, STR_DS_IC, &quants));

    auto fe = find_row(read_raw(p), "Fe");
    ASSERT_GE(fe.size(), 3u);
    EXPECT_EQ(fe[2], "0");
}

TEST_F(CSV_IO_Test, SaveCalibrationCurve_ShellSizeMismatch_ReturnsFalse)
{
    data_struct::Detector<float> det(0);
    std::map<std::string, data_struct::Quantification_Standard<float>> standards;

    data_struct::Quantification_Scaler_Struct<float> quants;
    // Shrink the L shell curve so it no longer lines up with the K shell curve.
    quants.curve_quant_map[data_struct::Electron_Shell::L_SHELL].resize(10);

    EXPECT_FALSE(io::file::csv::save_calibration_curve<float>(
        tmp("calib_mismatch.csv"), &det, &standards,
        data_struct::Fitting_Routines::ROI, STR_DS_IC, &quants));
}

TEST_F(CSV_IO_Test, SaveCalibrationCurve_UnknownQuantifierScalerIsOmitted)
{
    data_struct::Detector<float> det(0);
    std::map<std::string, data_struct::Quantification_Standard<float>> standards;
    data_struct::Quantification_Scaler_Struct<float> quants;

    std::string p = tmp("calib_noscaler.csv");
    ASSERT_TRUE(io::file::csv::save_calibration_curve<float>(
        p, &det, &standards, data_struct::Fitting_Routines::ROI, "NOT_A_SCALER", &quants));

    EXPECT_EQ(read_raw(p).find("NOT_A_SCALER"), std::string::npos);
}

// ============================================================
// save_quantification
// ============================================================

TEST_F(CSV_IO_Test, SaveQuantification_NullDetector_DoesNotCrash)
{
    EXPECT_NO_THROW(io::file::csv::save_quantification<float>(tmp("q_"), nullptr));
}

TEST_F(CSV_IO_Test, SaveQuantification_EmptyFittingQuantMap_WritesNothing)
{
    data_struct::Detector<float> det(0);
    io::file::csv::save_quantification<float>((tmp_dir / "").string(), &det);

    size_t count = 0;
    for (const auto& e : std::filesystem::directory_iterator(tmp_dir)) { (void)e; ++count; }
    EXPECT_EQ(count, 0u);
}

TEST_F(CSV_IO_Test, SaveQuantification_WritesOneFilePerRoutineAndScaler)
{
    data_struct::Detector<float> det(3);
    det.fitting_quant_map[data_struct::Fitting_Routines::ROI] =
        data_struct::Fitting_Quantification_Struct<float>();

    const std::string prefix = (tmp_dir / "").string();
    io::file::csv::save_quantification<float>(prefix, &det);

    // The default Fitting_Quantification_Struct carries four quantifier scalers.
    for (const std::string& scaler : {STR_SR_CURRENT, STR_US_IC, STR_US_FM, STR_DS_IC})
    {
        std::string expected = prefix + "calib_" + STR_FIT_ROI + "_" + scaler + "_K_det3.csv";
        EXPECT_TRUE(std::filesystem::exists(expected)) << expected;
    }
}

TEST_F(CSV_IO_Test, SaveQuantification_UnnumberedDetectorOmitsDetectorSuffix)
{
    data_struct::Detector<float> det;  // default number is (unsigned)-1
    det.fitting_quant_map[data_struct::Fitting_Routines::NNLS] =
        data_struct::Fitting_Quantification_Struct<float>();

    const std::string prefix = (tmp_dir / "").string();
    io::file::csv::save_quantification<float>(prefix, &det);

    EXPECT_TRUE(std::filesystem::exists(
        prefix + "calib_" + STR_FIT_NNLS + "_" + STR_DS_IC + "_K_det.csv"));
}

// ============================================================
// save_v9_specfit
// ============================================================

TEST_F(CSV_IO_Test, SaveV9Specfit_EmptyMap_WritesHeaderOnly)
{
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    std::string p = tmp("v9_empty.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit<float>(p, rois));

    auto lines = split_lines(read_raw(p));
    ASSERT_EQ(lines.size(), 1u);
    EXPECT_EQ(lines[0].rfind("spec_name,", 0), 0u);
}

TEST_F(CSV_IO_Test, SaveV9Specfit_UnwritablePath_ReturnsFalse)
{
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    EXPECT_FALSE(io::file::csv::save_v9_specfit<float>(tmp("no_dir/v9.csv"), rois));
}

TEST_F(CSV_IO_Test, SaveV9Specfit_WritesModelParametersInHeaderOrder)
{
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = make_required_fit_params();

    std::string p = tmp("v9.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit<float>(p, rois));

    auto row = find_row(read_raw(p), "roi_one");
    ASSERT_GE(row.size(), 17u);
    // make_required_fit_params numbers the model parameters 1..28 in the same
    // order the writer emits them.
    EXPECT_EQ(row[1], "1");    // e_offset
    EXPECT_EQ(row[2], "2");    // e_linear
    EXPECT_EQ(row[3], "3");    // e_quadratic
    EXPECT_EQ(row[16], "16");  // snip_width
    // Then twelve literal zeros for escape / linear / pileup slots.
    for (size_t i = 17; i < 29; ++i)
    {
        EXPECT_EQ(row[i], "0") << "col " << i;
    }
    EXPECT_EQ(row[29], "17");  // f_step_offset
    EXPECT_EQ(row[40], "28");  // kb_f_tail_quadratic
}

TEST_F(CSV_IO_Test, SaveV9Specfit_MissingElementsWrittenAsSentinel)
{
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = make_required_fit_params();  // no element amplitudes at all

    std::string p = tmp("v9_sentinel.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit<float>(p, rois));

    auto row = find_row(read_raw(p), "roi_one");
    ASSERT_GT(row.size(), 45u);
    EXPECT_EQ(row[41], "1.0e-10");  // Na: absent
    EXPECT_EQ(row[42], "1.0e-10");  // Mg: absent
}

TEST_F(CSV_IO_Test, SaveV9Specfit_PresentElementsAreWritten)
{
    auto fp = make_required_fit_params();
    fp.add_parameter(data_struct::Fit_Param<float>("Fe", 5555.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("perror_Fe", 1.5f));
    fp.add_parameter(data_struct::Fit_Param<float>("chisquare", 0.125f));

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = fp;

    std::string p = tmp("v9_elements.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit<float>(p, rois));

    std::string contents = read_raw(p);
    auto row = find_row(contents, "roi_one");
    ASSERT_FALSE(row.empty());
    EXPECT_NE(std::find(row.begin(), row.end(), std::string("5555")), row.end());
    EXPECT_NE(std::find(row.begin(), row.end(), std::string("1.5")), row.end());
    EXPECT_NE(std::find(row.begin(), row.end(), std::string("0.125")), row.end());
}

TEST_F(CSV_IO_Test, SaveV9Specfit_AmpSensitivityUnitsAreTranslated)
{
    auto fp = make_required_fit_params();
    fp.add_parameter(data_struct::Fit_Param<float>("US_num", 200.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("US_unit", 1.0f));  // nA/V
    fp.add_parameter(data_struct::Fit_Param<float>("DS_num", 50.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("DS_unit", 2.0f));  // uA/V

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = fp;

    std::string p = tmp("v9_units.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit<float>(p, rois));

    auto row = find_row(read_raw(p), "roi_one");
    ASSERT_FALSE(row.empty());
    EXPECT_NE(std::find(row.begin(), row.end(), std::string("nA/V")), row.end());
    EXPECT_NE(std::find(row.begin(), row.end(), std::string("uA/V")), row.end());
    EXPECT_NE(std::find(row.begin(), row.end(), std::string("200")), row.end());
    EXPECT_NE(std::find(row.begin(), row.end(), std::string("50")), row.end());
}

TEST_F(CSV_IO_Test, SaveV9Specfit_MultipleRoisWriteOneRowEach)
{
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_a"] = make_required_fit_params();
    rois["roi_b"] = make_required_fit_params();
    rois["roi_c"] = make_required_fit_params();

    std::string p = tmp("v9_multi.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit<float>(p, rois));

    auto lines = split_lines(read_raw(p));
    ASSERT_EQ(lines.size(), 4u);
    EXPECT_EQ(split_fields(lines[1])[0], "roi_a");
    EXPECT_EQ(split_fields(lines[2])[0], "roi_b");
    EXPECT_EQ(split_fields(lines[3])[0], "roi_c");
}

// save_v9_specfit reads the 28 model parameters with Fit_Parameters::at(),
// which throws std::out_of_range when one is absent.  Nothing in the function
// used to catch it, so the exception propagated out to the caller while every
// other entry point in csv_io.h reported a problem by returning false.  The
// row-writing loop is now wrapped in a try/catch that logs, closes the stream
// and returns false, matching the rest of the file.
TEST_F(CSV_IO_Test, SaveV9Specfit_MissingModelParameter_ReturnsFalse)
{
    auto fp = make_required_fit_params();
    fp.remove(STR_SNIP_WIDTH);

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = fp;
    EXPECT_NO_THROW({
        EXPECT_FALSE(io::file::csv::save_v9_specfit<float>(tmp("v9_missing.csv"), rois));
    });
}

// A missing parameter in one ROI fails the whole call, not just that row.
TEST_F(CSV_IO_Test, SaveV9Specfit_OneBadRoiAmongGoodOnes_ReturnsFalse)
{
    auto bad = make_required_fit_params();
    bad.remove(STR_COMPTON_ANGLE);

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_a"] = make_required_fit_params();
    rois["roi_b"] = bad;
    rois["roi_c"] = make_required_fit_params();

    EXPECT_NO_THROW({
        EXPECT_FALSE(io::file::csv::save_v9_specfit<float>(tmp("v9_one_bad.csv"), rois));
    });
}

// ============================================================
// save_v9_specfit_quantified
// ============================================================

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_NullDetector_ReturnsFalse)
{
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};
    EXPECT_FALSE(io::file::csv::save_v9_specfit_quantified<float>(
        tmp("q.csv"), nullptr, routines, rois));
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_NullDetectorElement_ReturnsFalse)
{
    data_struct::Detector<float> det(0);
    det.detector_element = nullptr;
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};
    EXPECT_FALSE(io::file::csv::save_v9_specfit_quantified<float>(
        tmp("q.csv"), &det, routines, rois));
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_UnwritablePath_ReturnsFalse)
{
    data_struct::Detector<float> det(0);
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};
    EXPECT_FALSE(io::file::csv::save_v9_specfit_quantified<float>(
        tmp("no_dir/q.csv"), &det, routines, rois));
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_WritesStandardInformationBlock)
{
    data_struct::Detector<float> det(0);
    det.beryllium_window_thickness = 8.0f;
    det.incident_energy = 11.5f;

    data_struct::Quantification_Standard<float> std1;
    std1.sr_current = 100.0f;
    std1.US_IC = 1.0f;
    std1.US_FM = 2.0f;
    std1.DS_IC = 3.0f;
    std1.amp_sens.us_num = 200.0f;
    std1.amp_sens.us_unit = "nA/V";
    std1.amp_sens.ds_num = 50.0f;
    std1.amp_sens.ds_unit = "nA/V";
    det.quantification_standards["std_a.mda"] = std1;

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};

    std::string p = tmp("q_std.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit_quantified<float>(p, &det, routines, rois));

    std::string contents = read_raw(p);
    EXPECT_NE(contents.find("standard information"), std::string::npos);
    EXPECT_NE(contents.find("Standard Filename: std_a.mda"), std::string::npos);
    EXPECT_NE(contents.find("US_AMPS[num,unit]:, 200,nA/V"), std::string::npos);
    EXPECT_NE(contents.find("DS_AMPS[num,unit]:, 50,nA/V"), std::string::npos);
    EXPECT_EQ(find_labeled(contents, "beryllium_window_thickness"), "8");
    EXPECT_EQ(find_labeled(contents, "incident_energy"), "11.5");
    EXPECT_EQ(find_labeled(contents, "detector_element"), "Si");
    // One normalization block per entry in normalize_by_map.
    EXPECT_NE(contents.find("DOWNSTREAM ionchamber"), std::string::npos);
    EXPECT_NE(contents.find("UPSTREAM ionchamber"), std::string::npos);
    EXPECT_NE(contents.find("SR_CURRENT ionchamber"), std::string::npos);
    EXPECT_NE(contents.find("Counts Per Sec ionchamber"), std::string::npos);
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_WritesRowScalars)
{
    data_struct::Detector<float> det(0);

    data_struct::Fit_Parameters<float> fp;
    fp.add_parameter(data_struct::Fit_Param<float>("roi_pixels", 64.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("roi_areas", 32.0f));
    fp.add_parameter(data_struct::Fit_Param<float>(STR_US_IC, 11.0f));
    fp.add_parameter(data_struct::Fit_Param<float>(STR_DS_IC, 13.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("real_time", 5.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("live_time", 4.0f));

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = fp;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};

    std::string p = tmp("q_rows.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit_quantified<float>(p, &det, routines, rois));

    auto row = find_row(read_raw(p), "roi_one");
    ASSERT_GE(row.size(), 9u);
    EXPECT_EQ(row[1], "13");  // DS_IC
    EXPECT_EQ(row[2], "1");   // ds_IC_amp_factor, no standard amps recorded
    EXPECT_EQ(row[3], "11");  // US_IC
    EXPECT_EQ(row[4], "1");   // us_IC_amp_factor
    EXPECT_EQ(row[5], "4");   // live_time
    EXPECT_EQ(row[6], "5");   // real_time
    EXPECT_EQ(row[7], "64");  // roi_pixels
    EXPECT_EQ(row[8], "32");  // roi_areas
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_MissingRowScalarsUseSentinel)
{
    data_struct::Detector<float> det(0);
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["bare"] = data_struct::Fit_Parameters<float>();  // nothing at all
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};

    std::string p = tmp("q_bare.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit_quantified<float>(p, &det, routines, rois));

    auto row = find_row(read_raw(p), "bare");
    ASSERT_GE(row.size(), 9u);
    EXPECT_FLOAT_EQ(std::stof(row[1]), 1.0e-10f);
    EXPECT_FLOAT_EQ(std::stof(row[7]), 1.0e-10f);
    EXPECT_FLOAT_EQ(std::stof(row[9]), 1.0e-10f);  // Na, absent
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_AmpFactorCorrectsForSensitivityDifference)
{
    data_struct::Detector<float> det(0);

    // Standard ran at 200 nA/V upstream, 100 nA/V downstream.
    data_struct::Quantification_Standard<float> std1;
    std1.amp_sens.us_num = 200.0f;
    std1.amp_sens.us_unit = "nA/V";
    std1.amp_sens.ds_num = 100.0f;
    std1.amp_sens.ds_unit = "nA/V";
    det.quantification_standards["s"] = std1;

    // The dataset ran at 100 nA/V upstream (factor 2) and 50 nA/V down (factor 2).
    data_struct::Fit_Parameters<float> fp;
    fp.add_parameter(data_struct::Fit_Param<float>("US_num", 100.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("US_unit", 1.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("DS_num", 50.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("DS_unit", 1.0f));

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = fp;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};

    std::string p = tmp("q_amps.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit_quantified<float>(p, &det, routines, rois));

    // Every normalization block repeats the same per-row amp factors.
    size_t rows_seen = 0;
    for (const auto& line : split_lines(read_raw(p)))
    {
        auto f = split_fields(line);
        if (f.size() > 4 && f[0] == "roi_one")
        {
            ++rows_seen;
            EXPECT_FLOAT_EQ(std::stof(f[2]), 2.0f) << "ds_IC_amp_factor";
            EXPECT_FLOAT_EQ(std::stof(f[4]), 2.0f) << "us_IC_amp_factor";
        }
    }
    EXPECT_EQ(rows_seen, 4u);  // one per entry of normalize_by_map
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_InconsistentStandardAmpsSkipsCorrection)
{
    data_struct::Detector<float> det(0);

    data_struct::Quantification_Standard<float> a;
    a.amp_sens.us_num = 200.0f;  a.amp_sens.us_unit = "nA/V";
    a.amp_sens.ds_num = 100.0f;  a.amp_sens.ds_unit = "nA/V";
    data_struct::Quantification_Standard<float> b;
    b.amp_sens.us_num = 500.0f;  b.amp_sens.us_unit = "nA/V";
    b.amp_sens.ds_num = 100.0f;  b.amp_sens.ds_unit = "nA/V";
    det.quantification_standards["a"] = a;
    det.quantification_standards["b"] = b;

    data_struct::Fit_Parameters<float> fp;
    fp.add_parameter(data_struct::Fit_Param<float>("US_num", 100.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("US_unit", 1.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("DS_num", 50.0f));
    fp.add_parameter(data_struct::Fit_Param<float>("DS_unit", 1.0f));

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = fp;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};

    std::string p = tmp("q_amps_bad.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit_quantified<float>(p, &det, routines, rois));

    auto row = find_row(read_raw(p), "roi_one");
    ASSERT_GE(row.size(), 5u);
    EXPECT_FLOAT_EQ(std::stof(row[2]), 1.0f);
    EXPECT_FLOAT_EQ(std::stof(row[4]), 1.0f);
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_ElementValuesDividedByNormalizerAndCalibCurve)
{
    data_struct::Detector<float> det(0);

    // Calibration curve for the ROI routine, normalized by DS_IC.
    data_struct::Fitting_Quantification_Struct<float> fq;
    auto& k_curve = fq.quant_scaler_map.at(STR_DS_IC)
                      .curve_quant_map.at(data_struct::Electron_Shell::K_SHELL);
    k_curve[25].calib_curve_val = 4.0f;  // Fe is Z 26 -> index 25
    det.fitting_quant_map[data_struct::Fitting_Routines::ROI] = fq;

    data_struct::Fit_Parameters<float> fp;
    fp.add_parameter(data_struct::Fit_Param<float>("Fe", 800.0f));
    fp.add_parameter(data_struct::Fit_Param<float>(STR_DS_IC, 2.0f));

    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    rois["roi_one"] = fp;
    std::vector<data_struct::Fitting_Routines> routines = {data_struct::Fitting_Routines::ROI};

    std::string p = tmp("q_calib.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit_quantified<float>(p, &det, routines, rois));

    // The DOWNSTREAM block is written first: 800 / 2 (DS_IC) / 4 (calib) = 100.
    auto row = find_row(read_raw(p), "roi_one");
    ASSERT_GT(row.size(), 24u);
    // 9 leading scalars, then e_list which starts at Na; Fe is e_list index 15.
    const size_t fe_col = 9 + 15;
    EXPECT_FLOAT_EQ(std::stof(row[fe_col]), 100.0f);

    EXPECT_NE(read_raw(p).find("Quantification Calibration Curve"), std::string::npos);
}

TEST_F(CSV_IO_Test, SaveV9SpecfitQuantified_NoFittingRoutines_StillWritesHeader)
{
    data_struct::Detector<float> det(0);
    std::map<std::string, data_struct::Fit_Parameters<float>> rois;
    std::vector<data_struct::Fitting_Routines> routines;  // empty

    std::string p = tmp("q_noroutines.csv");
    ASSERT_TRUE(io::file::csv::save_v9_specfit_quantified<float>(p, &det, routines, rois));
    EXPECT_NE(read_raw(p).find("standard information"), std::string::npos);
}

// ============================================================
// load_element_info
// ============================================================

namespace
{
// Build one element_info CSV line: Z, name, then the 88 numeric columns the
// reader consumes, filled with 1..88 so each destination is distinguishable.
std::string make_element_info_line(int z, const std::string& name)
{
    std::ostringstream ss;
    ss << z << "," << name;
    for (int i = 1; i <= 88; ++i)
    {
        ss << "," << i;
    }
    ss << "\n";
    return ss.str();
}
}

TEST_F(CSV_IO_Test, LoadElementInfo_NonExistentFile_ReturnsFalse)
{
    EXPECT_FALSE(io::file::csv::load_element_info<float>(tmp("nope.csv")));
}

TEST_F(CSV_IO_Test, LoadElementInfo_EmptyFile_ReturnsTrue)
{
    std::string p = make_file("empty_el.csv", "");
    EXPECT_TRUE(io::file::csv::load_element_info<float>(p));
}

TEST_F(CSV_IO_Test, LoadElementInfo_CommentAndHeaderLinesAreSkipped)
{
    // Only lines whose first field starts with a digit are parsed.
    std::string p = make_file("headers.csv",
        "# a comment\n"
        "Z,name,ka1,ka2\n"
        "\n");
    EXPECT_TRUE(io::file::csv::load_element_info<float>(p));
}

TEST_F(CSV_IO_Test, LoadElementInfo_ValidLine_PopulatesElement)
{
    // Americium (Z 95) is not touched by any other test in this binary.
    std::string p = make_file("elements.csv", make_element_info_line(95, "Am"));
    ASSERT_TRUE(io::file::csv::load_element_info<float>(p));

    auto* el = data_struct::Element_Info_Map<float>::inst()->get_element(95);
    ASSERT_NE(el, nullptr);
    EXPECT_EQ(el->number, 95);
    EXPECT_EQ(el->name, "Am");

    // 20 xrf lines first
    EXPECT_FLOAT_EQ(el->xrf.at("ka1"), 1.0f);
    EXPECT_FLOAT_EQ(el->xrf.at("ka2"), 2.0f);
    EXPECT_FLOAT_EQ(el->xrf.at("mg"), 20.0f);
    // then 5 fluorescence yields
    EXPECT_FLOAT_EQ(el->yieldD.at("k"), 21.0f);
    EXPECT_FLOAT_EQ(el->yieldD.at("m"), 25.0f);
    // then 20 absolute yields
    EXPECT_FLOAT_EQ(el->xrf_abs_yield.at("ka1"), 26.0f);
    EXPECT_FLOAT_EQ(el->xrf_abs_yield.at("mg"), 45.0f);
    // density, mass
    EXPECT_FLOAT_EQ(el->density, 46.0f);
    EXPECT_FLOAT_EQ(el->mass, 47.0f);
    // 24 binding energies
    EXPECT_FLOAT_EQ(el->bindingE.at("K"), 48.0f);
    EXPECT_FLOAT_EQ(el->bindingE.at("L1"), 49.0f);
    EXPECT_FLOAT_EQ(el->bindingE.at("P3"), 71.0f);
    // 17 jump ratios
    EXPECT_FLOAT_EQ(el->jump.at("K"), 72.0f);
    EXPECT_FLOAT_EQ(el->jump.at("O3"), 88.0f);
}

TEST_F(CSV_IO_Test, LoadElementInfo_UnknownElementNumberIsAdded)
{
    // The default map only generates Z 1..99, so 120 is created by the reader.
    // (Written so a repeated run, where 120 already exists, still holds.)
    std::string p = make_file("new_el.csv", make_element_info_line(120, "Xx"));
    ASSERT_TRUE(io::file::csv::load_element_info<float>(p));

    auto* el = data_struct::Element_Info_Map<float>::inst()->get_element(120);
    ASSERT_NE(el, nullptr);
    EXPECT_EQ(el->name, "Xx");
    EXPECT_FLOAT_EQ(el->xrf.at("ka1"), 1.0f);
}

// csv_io.h declares `std::string value;` outside the per-line loop and then
// reads every column with `std::getline(strstream, value, ',')`.  Once the line
// ran out of columns the stream was already in a failed state, so getline's
// sentry failed and - per [string.io] - the target string was NOT cleared.
// Every remaining field therefore silently re-used the last value that had been
// read, and a truncated line was accepted with that value repeated into the
// element.  load_element_info now counts the commas up front and rejects any
// data line with fewer than 90 comma separated fields.
TEST_F(CSV_IO_Test, LoadElementInfo_TruncatedLine_ReturnsFalse)
{
    std::string p = make_file("truncated.csv", "94,Pu,1.0,2.0\n");
    EXPECT_FALSE(io::file::csv::load_element_info<float>(p));
}

// The length check happens before the element is created or mutated, so a
// rejected line cannot leave the previous value smeared across the element.
TEST_F(CSV_IO_Test, LoadElementInfo_TruncatedLine_LeavesElementUntouched)
{
    // Seed element 94 from a complete line...
    std::string good = make_file("pu_full.csv", make_element_info_line(94, "Pu"));
    ASSERT_TRUE(io::file::csv::load_element_info<float>(good));

    auto* el = data_struct::Element_Info_Map<float>::inst()->get_element(94);
    ASSERT_NE(el, nullptr);
    ASSERT_FLOAT_EQ(el->jump.at("O3"), 88.0f);

    // ...then feed it a short line and confirm nothing was overwritten.
    std::string bad = make_file("pu_short.csv", "94,Pu,1.0,2.5\n");
    EXPECT_FALSE(io::file::csv::load_element_info<float>(bad));

    EXPECT_EQ(el->name, "Pu");
    EXPECT_FLOAT_EQ(el->xrf.at("ka1"), 1.0f);
    EXPECT_FLOAT_EQ(el->xrf.at("ka2"), 2.0f);
    EXPECT_FLOAT_EQ(el->xrf.at("kb1"), 3.0f);
    EXPECT_FLOAT_EQ(el->jump.at("O3"), 88.0f);
}

// Boundary: exactly 90 fields (Z, name, 88 values) is a real row and is kept;
// one field fewer is rejected.
TEST_F(CSV_IO_Test, LoadElementInfo_ExactlyNinetyFields_IsAccepted)
{
    std::string line = make_element_info_line(97, "Bk");
    ASSERT_EQ(std::count(line.begin(), line.end(), ',') + 1, 90);

    std::string p = make_file("ninety.csv", line);
    ASSERT_TRUE(io::file::csv::load_element_info<float>(p));

    auto* el = data_struct::Element_Info_Map<float>::inst()->get_element(97);
    ASSERT_NE(el, nullptr);
    EXPECT_EQ(el->name, "Bk");
    EXPECT_FLOAT_EQ(el->jump.at("O3"), 88.0f);
}

TEST_F(CSV_IO_Test, LoadElementInfo_EightyNineFields_IsRejected)
{
    // Drop the final column, leaving 89 fields.
    std::string line = make_element_info_line(98, "Cf");
    line.pop_back();                          // '\n'
    line.erase(line.rfind(','));              // last value
    line += "\n";
    ASSERT_EQ(std::count(line.begin(), line.end(), ',') + 1, 89);

    std::string p = make_file("eightynine.csv", line);
    EXPECT_FALSE(io::file::csv::load_element_info<float>(p));
}

// The real reference table is the thing the new field-count guard must not
// reject; every one of its rows has exactly 90 fields.
TEST_F(CSV_IO_Test, LoadElementInfo_ReferenceLibraryStillLoads)
{
    // The test binary's working directory is not fixed, so walk up looking for
    // the repository's reference/ directory.
    std::filesystem::path ref;
    std::filesystem::path dir = std::filesystem::current_path();
    for (int i = 0; i < 6; ++i)
    {
        std::filesystem::path candidate = dir / "reference" / "xrf_library.csv";
        if (std::filesystem::exists(candidate))
        {
            ref = candidate;
            break;
        }
        if (!dir.has_parent_path() || dir.parent_path() == dir) break;
        dir = dir.parent_path();
    }
    if (ref.empty())
    {
        GTEST_SKIP() << "reference/xrf_library.csv not found above "
                     << std::filesystem::current_path().string();
    }
    EXPECT_TRUE(io::file::csv::load_element_info<float>(ref.string()));
}

TEST_F(CSV_IO_Test, LoadElementInfo_NonNumericField_ReturnsFalse)
{
    std::string line = make_element_info_line(93, "Np");
    size_t pos = line.find(",1,");
    ASSERT_NE(pos, std::string::npos);
    line.replace(pos, 3, ",oops,");

    std::string p = make_file("bad_field.csv", line);
    EXPECT_FALSE(io::file::csv::load_element_info<float>(p));
}

TEST_F(CSV_IO_Test, LoadElementInfo_EveryTruncatedPrefix_NeverCrashes)
{
    // A truncated prefix is now rejected by the field-count guard rather than
    // silently accepted; what is asserted here is that no prefix throws,
    // crashes or reads out of bounds.
    const std::string full = make_element_info_line(96, "Cm");
    for (size_t len = 0; len <= full.size(); ++len)
    {
        std::string p = make_file("prefix_el.csv", full.substr(0, len));
        EXPECT_NO_THROW(io::file::csv::load_element_info<float>(p)) << "prefix length " << len;
    }

    // Element 96 still parses correctly from the complete line.
    std::string p = make_file("prefix_el.csv", full);
    ASSERT_TRUE(io::file::csv::load_element_info<float>(p));
    auto* el = data_struct::Element_Info_Map<float>::inst()->get_element(96);
    ASSERT_NE(el, nullptr);
    EXPECT_FLOAT_EQ(el->xrf.at("ka1"), 1.0f);
    EXPECT_FLOAT_EQ(el->jump.at("O3"), 88.0f);
}

} // namespace
