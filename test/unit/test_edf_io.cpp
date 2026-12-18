// Unit tests for io::file::edf (src/io/file/esrf/edf_io.h)
//
// An EDF file is an ASCII header that starts with '{', holds "key = value ;"
// lines, is padded with spaces to a block boundary and closed with '}', and is
// followed immediately by a raw binary payload.  Every file used here is built
// byte for byte by the test itself in a unique temp directory.
//
// Build with BUILD_TESTS=ON:
//   cmake -DBUILD_TESTS=ON ..
//   cmake --build . --target test_edf_io
//   ctest  (or ./bin/test_edf_io)

#include <gtest/gtest.h>

#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "io/file/esrf/edf_io.h"
#include "data_struct/spectra_line.h"
#include "data_struct/scan_info.h"

namespace
{

// ============================================================
// File builders
// ============================================================

using KeyVals = std::vector<std::pair<std::string, std::string>>;

// Build an ASCII EDF header: '{' <eol> "key = value ;"<eol>... padding '}' <eol>
// padded out to `block` bytes total.
std::string make_edf_header(const KeyVals& kv,
                            size_t block = 512,
                            const std::string& eol = "\n")
{
    std::string body = "{" + eol;
    for (const auto& p : kv)
    {
        body += p.first + " = " + p.second + " ;" + eol;
    }
    const std::string tail = "}" + eol;
    if (body.size() + tail.size() < block)
    {
        body += std::string(block - body.size() - tail.size(), ' ');
    }
    return body + tail;
}

template<typename T>
std::string to_bytes(const std::vector<T>& vals)
{
    std::string out;
    out.resize(vals.size() * sizeof(T));
    if (!vals.empty())
    {
        std::memcpy(out.data(), vals.data(), out.size());
    }
    return out;
}

void write_raw(const std::string& path, const std::string& contents)
{
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    out.write(contents.data(), static_cast<std::streamsize>(contents.size()));
    out.close();
}

// A plausible-looking set of EDF header entries.
KeyVals default_header_kv(int dim1 = 2048, int dim2 = 1)
{
    return {
        {"HeaderID",      "EH:000001:000000:000000"},
        {"Image",         "1"},
        {"ByteOrder",     "LowByteFirst"},
        {"DataType",      "SignedInteger"},
        {"Dim_1",         std::to_string(dim1)},
        {"Dim_2",         std::to_string(dim2)},
        {"Size",          std::to_string(dim1 * dim2 * 4)},
    };
}

// ============================================================
// Fixture
// ============================================================

class EDF_IO_Test : public ::testing::Test
{
protected:
    std::filesystem::path tmp_dir;

    void SetUp() override
    {
        tmp_dir = std::filesystem::temp_directory_path() / "xrf_edf_io_tests";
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

    // header block + binary payload
    std::string make_edf(const std::string& name,
                         const std::string& payload,
                         const KeyVals& kv = default_header_kv(),
                         size_t block = 512,
                         const std::string& eol = "\n") const
    {
        return make_file(name, make_edf_header(kv, block, eol) + payload);
    }

    static std::shared_ptr<data_struct::Scaler_Map<float>> make_map(size_t rows, size_t cols)
    {
        return std::make_shared<data_struct::Scaler_Map<float>>("m", rows, cols, false, "u");
    }
};

// ============================================================
// check_header_and_load - bad input
// ============================================================

TEST_F(EDF_IO_Test, CheckHeader_NullBufferPointer_ReturnsFalse)
{
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(
        tmp("anything.edf"), nullptr, length, idx, header));
}

TEST_F(EDF_IO_Test, CheckHeader_NonExistentFile_ReturnsFalse)
{
    char* buf = reinterpret_cast<char*>(1); // must be overwritten with nullptr
    int length = 7, idx = 7;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(
        tmp("missing.edf"), &buf, length, idx, header));
    EXPECT_EQ(buf, nullptr);
    EXPECT_EQ(length, 0);
    EXPECT_EQ(idx, 0);
}

TEST_F(EDF_IO_Test, CheckHeader_DirectoryPath_ReturnsFalse)
{
    std::filesystem::create_directories(tmp_dir / "a_dir");
    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(
        tmp("a_dir"), &buf, length, idx, header));
    EXPECT_EQ(buf, nullptr);
}

TEST_F(EDF_IO_Test, CheckHeader_ZeroLengthFile_ReturnsFalse)
{
    std::string p = make_file("zero.edf", "");
    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));
    EXPECT_EQ(buf, nullptr);
}

TEST_F(EDF_IO_Test, CheckHeader_FileShorterThanMinimum_ReturnsFalse)
{
    // Well formed but only 255 bytes: below the 256 byte floor.
    std::string contents = "{\nDim_1 = 4 ;\n";
    contents += std::string(255 - contents.size() - 2, ' ');
    contents += "}\n";
    ASSERT_EQ(contents.size(), 255u);

    std::string p = make_file("tiny.edf", contents);
    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));
    EXPECT_EQ(buf, nullptr);
}

TEST_F(EDF_IO_Test, CheckHeader_WrongFirstByte_ReturnsFalse)
{
    std::string contents = make_edf_header(default_header_kv()) + std::string(64, '\0');
    contents[0] = '[';  // not '{'
    std::string p = make_file("bad_magic.edf", contents);

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));
    EXPECT_EQ(buf, nullptr);
}

TEST_F(EDF_IO_Test, CheckHeader_NoClosingBrace_ReturnsFalse)
{
    std::string contents = "{\nDim_1 = 2048 ;\n";
    contents += std::string(1024 - contents.size(), ' ');  // never closed
    std::string p = make_file("unterminated.edf", contents);

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));
    EXPECT_EQ(buf, nullptr);
}

TEST_F(EDF_IO_Test, CheckHeader_HeaderWithNoPayload_ReturnsFalse)
{
    // Closing brace is the very last byte, so there is nothing after it.
    std::string contents = make_edf_header(default_header_kv(), 512, "\n");
    contents.pop_back();  // drop the newline after '}'
    ASSERT_EQ(contents.back(), '}');

    std::string p = make_file("no_payload.edf", contents);
    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    EXPECT_FALSE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));
    EXPECT_EQ(buf, nullptr);
}

TEST_F(EDF_IO_Test, CheckHeader_EveryTruncatedPrefix_NeverCrashesAndShortOnesFail)
{
    const std::string full = make_edf_header(default_header_kv()) +
                             to_bytes(std::vector<int>(64, 7));

    for (size_t len = 0; len <= full.size(); ++len)
    {
        std::string p = make_file("prefix.edf", full.substr(0, len));
        char* buf = nullptr;
        int length = 0, idx = 0;
        std::map<std::string, std::string> header;
        bool ok = io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header);
        if (len < 256)
        {
            EXPECT_FALSE(ok) << "prefix length " << len << " is under the 256 byte floor";
        }
        if (ok)
        {
            ASSERT_NE(buf, nullptr);
            EXPECT_EQ(length, static_cast<int>(len));
            EXPECT_GT(idx, 0);
            EXPECT_LT(idx, length);
            delete[] buf;
        }
        else
        {
            EXPECT_EQ(buf, nullptr);
        }
    }
}

// ============================================================
// check_header_and_load - header parsing
// ============================================================

TEST_F(EDF_IO_Test, CheckHeader_ValidFile_ParsesKeyValuePairs)
{
    std::string p = make_edf("ok.edf", to_bytes(std::vector<int>(32, 0)));

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    ASSERT_TRUE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));
    ASSERT_NE(buf, nullptr);

    EXPECT_EQ(header["Dim_1"], "2048");
    EXPECT_EQ(header["Dim_2"], "1");
    EXPECT_EQ(header["DataType"], "SignedInteger");
    EXPECT_EQ(header["ByteOrder"], "LowByteFirst");
    EXPECT_EQ(header["Image"], "1");
    EXPECT_EQ(header["Size"], "8192");

    delete[] buf;
}

TEST_F(EDF_IO_Test, CheckHeader_ValidFile_ReportsLengthAndPayloadOffset)
{
    const std::string head = make_edf_header(default_header_kv(), 512, "\n");
    const std::string payload = to_bytes(std::vector<int>(32, 3));
    std::string p = make_file("offsets.edf", head + payload);

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    ASSERT_TRUE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));

    EXPECT_EQ(length, static_cast<int>(head.size() + payload.size()));
    EXPECT_EQ(idx, static_cast<int>(head.size()));  // just past "}\n"
    // Payload is reachable at buf + idx.
    int first = 0;
    std::memcpy(&first, buf + idx, sizeof(first));
    EXPECT_EQ(first, 3);

    delete[] buf;
}

TEST_F(EDF_IO_Test, CheckHeader_CrLfHeader_SkipsBothLineEndingBytes)
{
    const std::string head = make_edf_header(default_header_kv(), 512, "\r\n");
    const std::string payload = to_bytes(std::vector<int>(32, 9));
    std::string p = make_file("crlf.edf", head + payload);

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    ASSERT_TRUE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));

    EXPECT_EQ(idx, static_cast<int>(head.size()));
    EXPECT_EQ(header["Dim_1"], "2048");
    int first = 0;
    std::memcpy(&first, buf + idx, sizeof(first));
    EXPECT_EQ(first, 9);

    delete[] buf;
}

TEST_F(EDF_IO_Test, CheckHeader_StripsSpacesAndSemicolonsFromValues)
{
    KeyVals kv = default_header_kv();
    kv.push_back({"Title", "a long scan name"});
    kv.push_back({"Note", "semi;colons;everywhere"});
    std::string p = make_edf("strip.edf", to_bytes(std::vector<int>(32, 0)), kv);

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    ASSERT_TRUE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));

    EXPECT_EQ(header["Title"], "alongscanname");
    EXPECT_EQ(header["Note"], "semicolonseverywhere");

    delete[] buf;
}

TEST_F(EDF_IO_Test, CheckHeader_LinesWithoutEqualsAreSkipped)
{
    std::string head = "{\n";
    head += "this line has no assignment\n";
    head += "Dim_1 = 16 ;\n";
    head += std::string(512 - head.size() - 2, ' ');
    head += "}\n";
    std::string p = make_file("noeq.edf", head + to_bytes(std::vector<int>(32, 0)));

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    ASSERT_TRUE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));

    EXPECT_EQ(header.size(), 1u);
    EXPECT_EQ(header["Dim_1"], "16");

    delete[] buf;
}

TEST_F(EDF_IO_Test, CheckHeader_DuplicateKey_LastValueWins)
{
    KeyVals kv = { {"Dim_1", "128"}, {"Dim_1", "256"} };
    std::string p = make_edf("dup.edf", to_bytes(std::vector<int>(32, 0)), kv);

    char* buf = nullptr;
    int length = 0, idx = 0;
    std::map<std::string, std::string> header;
    ASSERT_TRUE(io::file::edf::check_header_and_load<float>(p, &buf, length, idx, header));
    EXPECT_EQ(header["Dim_1"], "256");
    delete[] buf;
}

// ============================================================
// load_spectra_line
// ============================================================

TEST_F(EDF_IO_Test, LoadSpectraLine_NullSpectraLine_ReturnsFalse)
{
    EXPECT_FALSE(io::file::edf::load_spectra_line<float>(tmp("x.edf"), nullptr));
}

TEST_F(EDF_IO_Test, LoadSpectraLine_NonExistentFile_ReturnsFalse)
{
    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(1, 2048);
    EXPECT_FALSE(io::file::edf::load_spectra_line<float>(tmp("missing.edf"), &line));
}

TEST_F(EDF_IO_Test, LoadSpectraLine_PayloadTooShort_ReturnsFalse)
{
    // Needs 2 * 2048 * 4 = 16384 payload bytes; supply only 128.
    std::string p = make_edf("short.edf", std::string(128, '\0'));
    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    EXPECT_FALSE(io::file::edf::load_spectra_line<float>(p, &line));
}

TEST_F(EDF_IO_Test, LoadSpectraLine_OneByteShortOfRequired_ReturnsFalse)
{
    const size_t needed = 1 * 2048 * sizeof(int);
    std::string p = make_edf("off_by_one.edf", std::string(needed - 1, '\0'));
    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(1, 2048);
    EXPECT_FALSE(io::file::edf::load_spectra_line<float>(p, &line));
}

TEST_F(EDF_IO_Test, LoadSpectraLine_ValidPayload_LoadsAllChannels)
{
    const size_t cols = 3;
    const size_t samples = 2048;
    std::vector<int> payload(cols * samples);
    for (size_t c = 0; c < cols; ++c)
    {
        for (size_t s = 0; s < samples; ++s)
        {
            payload[c * samples + s] = static_cast<int>(c * 10000 + s);
        }
    }
    std::string p = make_edf("spectra.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(cols, samples);
    ASSERT_TRUE(io::file::edf::load_spectra_line<float>(p, &line));

    ASSERT_EQ(line.size(), cols);
    for (size_t c = 0; c < cols; ++c)
    {
        ASSERT_EQ(static_cast<size_t>(line[c].size()), samples);
        for (size_t s = 0; s < samples; ++s)
        {
            ASSERT_FLOAT_EQ(line[c][static_cast<Eigen::Index>(s)],
                            static_cast<float>(c * 10000 + s)) << "c=" << c << " s=" << s;
        }
    }
}

TEST_F(EDF_IO_Test, LoadSpectraLine_ResizesUndersizedSpectra)
{
    // Caller allocated only 16 samples per column; the reader must grow them to 2048.
    const size_t cols = 1;
    std::vector<int> payload(cols * 2048, 5);
    std::string p = make_edf("resize.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(cols, 16);
    ASSERT_TRUE(io::file::edf::load_spectra_line<float>(p, &line));

    EXPECT_EQ(line[0].size(), 2048);
    EXPECT_FLOAT_EQ(line[0][2047], 5.0f);
}

TEST_F(EDF_IO_Test, LoadSpectraLine_NegativeAndExtremeValues)
{
    std::vector<int> payload(2048, 0);
    payload[0] = -1;
    payload[1] = std::numeric_limits<int>::min();
    payload[2] = std::numeric_limits<int>::max();
    payload[3] = 0;
    std::string p = make_edf("extremes.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(1, 2048);
    ASSERT_TRUE(io::file::edf::load_spectra_line<float>(p, &line));

    EXPECT_FLOAT_EQ(line[0][0], -1.0f);
    EXPECT_FLOAT_EQ(line[0][1], static_cast<float>(std::numeric_limits<int>::min()));
    EXPECT_FLOAT_EQ(line[0][2], static_cast<float>(std::numeric_limits<int>::max()));
    EXPECT_FLOAT_EQ(line[0][3], 0.0f);
}

TEST_F(EDF_IO_Test, LoadSpectraLine_ZeroColumns_ReturnsTrueAndReadsNothing)
{
    std::string p = make_edf("zero_cols.edf", std::string(64, '\0'));
    data_struct::Spectra_Line<float> line;  // size() == 0
    EXPECT_TRUE(io::file::edf::load_spectra_line<float>(p, &line));
    EXPECT_EQ(line.size(), 0u);
}

TEST_F(EDF_IO_Test, LoadSpectraLine_ExtraPayloadIsIgnored)
{
    std::vector<int> payload(2048 * 4, 11);  // four columns' worth
    std::string p = make_edf("extra.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(1, 2048);  // only ask for one
    ASSERT_TRUE(io::file::edf::load_spectra_line<float>(p, &line));
    EXPECT_EQ(line.size(), 1u);
    EXPECT_FLOAT_EQ(line[0][0], 11.0f);
}

TEST_F(EDF_IO_Test, LoadSpectraLine_DoublePrecisionInstantiation)
{
    std::vector<int> payload(2048, 17);
    std::string p = make_edf("double.edf", to_bytes(payload));

    data_struct::Spectra_Line<double> line;
    line.resize_and_zero(1, 2048);
    ASSERT_TRUE(io::file::edf::load_spectra_line<double>(p, &line));
    EXPECT_DOUBLE_EQ(line[0][0], 17.0);
}

// ============================================================
// load_spectra_line_meta
// ============================================================

// One metadata record: chnum, output, icr, ocr, livetime(ms), deadtime
std::vector<double> meta_record(double det, double output, double icr,
                                double ocr, double livetime_ms, double deadtime)
{
    return { det, output, icr, ocr, livetime_ms, deadtime };
}

void append(std::vector<double>& dst, const std::vector<double>& src)
{
    dst.insert(dst.end(), src.begin(), src.end());
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_NullSpectraLine_ReturnsFalse)
{
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);
    EXPECT_FALSE(io::file::edf::load_spectra_line_meta<float>(tmp("x.edf"), 0, 0, nullptr, dt, out));
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_NullMaps_ReturnsFalse)
{
    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    std::shared_ptr<data_struct::Scaler_Map<float>> null_map;
    auto good = make_map(1, 2);

    EXPECT_FALSE(io::file::edf::load_spectra_line_meta<float>(tmp("x.edf"), 0, 0, &line, null_map, good));
    EXPECT_FALSE(io::file::edf::load_spectra_line_meta<float>(tmp("x.edf"), 0, 0, &line, good, null_map));
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_NegativeRow_ReturnsFalse)
{
    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);
    EXPECT_FALSE(io::file::edf::load_spectra_line_meta<float>(tmp("x.edf"), 0, -1, &line, dt, out));
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_RowOutOfBounds_ReturnsFalse)
{
    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(2, 2);
    auto out = make_map(2, 2);
    EXPECT_FALSE(io::file::edf::load_spectra_line_meta<float>(tmp("x.edf"), 0, 5, &line, dt, out));
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_NonExistentFile_ReturnsFalse)
{
    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);
    EXPECT_FALSE(io::file::edf::load_spectra_line_meta<float>(tmp("missing.edf"), 0, 0, &line, dt, out));
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_ValidRecords_PopulateMapsAndSpectra)
{
    std::vector<double> payload;
    append(payload, meta_record(0, 100, 1000, 900, 500 /*ms*/, 0.10));
    append(payload, meta_record(0, 200, 2000, 1800, 250 /*ms*/, 0.20));
    std::string p = make_edf("meta.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);

    ASSERT_TRUE(io::file::edf::load_spectra_line_meta<float>(p, 0, 0, &line, dt, out));

    EXPECT_FLOAT_EQ(out->values(0, 0), 100.0f);
    EXPECT_FLOAT_EQ(out->values(0, 1), 200.0f);
    EXPECT_FLOAT_EQ(dt->values(0, 0), 0.10f);
    EXPECT_FLOAT_EQ(dt->values(0, 1), 0.20f);

    // livetime is milliseconds in the file and seconds in the spectra
    EXPECT_FLOAT_EQ(line[0].elapsed_livetime(), 0.5f);
    EXPECT_FLOAT_EQ(line[0].elapsed_realtime(), 0.5f);
    EXPECT_FLOAT_EQ(line[1].elapsed_livetime(), 0.25f);
    EXPECT_FLOAT_EQ(line[0].input_counts(), 1000.0f);
    EXPECT_FLOAT_EQ(line[0].output_counts(), 900.0f);
    EXPECT_FLOAT_EQ(line[1].input_counts(), 2000.0f);
    EXPECT_FLOAT_EQ(line[1].output_counts(), 1800.0f);
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_OnlyMatchingDetectorRecordsAreUsed)
{
    std::vector<double> payload;
    append(payload, meta_record(0, 10, 1, 1, 1000, 0.01));
    append(payload, meta_record(1, 20, 2, 2, 2000, 0.02));
    append(payload, meta_record(0, 30, 3, 3, 3000, 0.03));
    append(payload, meta_record(1, 40, 4, 4, 4000, 0.04));
    std::string p = make_edf("meta_det.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);

    ASSERT_TRUE(io::file::edf::load_spectra_line_meta<float>(p, 1, 0, &line, dt, out));

    // Detector 1's two records collapse into columns 0 and 1.
    EXPECT_FLOAT_EQ(out->values(0, 0), 20.0f);
    EXPECT_FLOAT_EQ(out->values(0, 1), 40.0f);
    EXPECT_FLOAT_EQ(dt->values(0, 0), 0.02f);
    EXPECT_FLOAT_EQ(dt->values(0, 1), 0.04f);
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_NoMatchingDetector_LeavesMapsUntouched)
{
    std::vector<double> payload;
    append(payload, meta_record(0, 10, 1, 1, 1000, 0.01));
    std::string p = make_edf("meta_nomatch.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);

    EXPECT_TRUE(io::file::edf::load_spectra_line_meta<float>(p, 7, 0, &line, dt, out));
    EXPECT_FLOAT_EQ(out->values(0, 0), 0.0f);
    EXPECT_FLOAT_EQ(dt->values(0, 0), 0.0f);
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_MoreRecordsThanColumns_ReturnsFalse)
{
    std::vector<double> payload;
    for (int i = 0; i < 4; ++i)
    {
        append(payload, meta_record(0, 10 * i, 1, 1, 1000, 0.01));
    }
    std::string p = make_edf("meta_overflow.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);  // only 2 columns of storage
    auto out = make_map(1, 2);

    EXPECT_FALSE(io::file::edf::load_spectra_line_meta<float>(p, 0, 0, &line, dt, out));
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_TrailingPartialRecordIgnored)
{
    std::vector<double> payload;
    append(payload, meta_record(0, 10, 1, 1, 1000, 0.05));
    payload.push_back(0.0);  // 3 stray doubles: not a whole record
    payload.push_back(0.0);
    payload.push_back(0.0);
    std::string p = make_edf("meta_partial.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);

    ASSERT_TRUE(io::file::edf::load_spectra_line_meta<float>(p, 0, 0, &line, dt, out));
    EXPECT_FLOAT_EQ(out->values(0, 0), 10.0f);
    EXPECT_FLOAT_EQ(out->values(0, 1), 0.0f);  // second column never written
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_EmptyPayload_ReturnsTrue)
{
    // Header block plus a single padding byte: valid header, no whole record.
    std::string p = make_edf("meta_empty.edf", std::string(1, '\0'));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(1, 2);
    auto out = make_map(1, 2);

    EXPECT_TRUE(io::file::edf::load_spectra_line_meta<float>(p, 0, 0, &line, dt, out));
}

TEST_F(EDF_IO_Test, LoadSpectraLineMeta_NonZeroRowWritesToThatRowOnly)
{
    std::vector<double> payload;
    append(payload, meta_record(0, 55, 1, 1, 1000, 0.5));
    std::string p = make_edf("meta_row.edf", to_bytes(payload));

    data_struct::Spectra_Line<float> line;
    line.resize_and_zero(2, 2048);
    auto dt = make_map(3, 2);
    auto out = make_map(3, 2);

    ASSERT_TRUE(io::file::edf::load_spectra_line_meta<float>(p, 0, 2, &line, dt, out));
    EXPECT_FLOAT_EQ(out->values(2, 0), 55.0f);
    EXPECT_FLOAT_EQ(out->values(0, 0), 0.0f);
    EXPECT_FLOAT_EQ(out->values(1, 0), 0.0f);
}

// ============================================================
// load_scaler
// ============================================================

TEST_F(EDF_IO_Test, LoadScaler_NullMap_ReturnsFalse)
{
    std::shared_ptr<data_struct::Scaler_Map<float>> null_map;
    EXPECT_FALSE(io::file::edf::load_scaler<float>(tmp("x.edf"), null_map));
}

TEST_F(EDF_IO_Test, LoadScaler_NonExistentFile_ReturnsFalse)
{
    auto m = make_map(2, 2);
    EXPECT_FALSE(io::file::edf::load_scaler<float>(tmp("missing.edf"), m));
}

TEST_F(EDF_IO_Test, LoadScaler_PayloadTooShort_ReturnsFalse)
{
    // 4x4 floats needed = 64 bytes; supply 8.
    std::string p = make_edf("scaler_short.edf", std::string(8, '\0'));
    auto m = make_map(4, 4);
    EXPECT_FALSE(io::file::edf::load_scaler<float>(p, m));
}

TEST_F(EDF_IO_Test, LoadScaler_ValidPayload_ReadsColumnMajor)
{
    // values(row, col) comes from payload[col * rows + row]
    const size_t rows = 3, cols = 2;
    std::vector<float> payload(rows * cols);
    for (size_t c = 0; c < cols; ++c)
    {
        for (size_t r = 0; r < rows; ++r)
        {
            payload[c * rows + r] = static_cast<float>(c * 100 + r);
        }
    }
    std::string p = make_edf("scaler.edf", to_bytes(payload));

    auto m = make_map(rows, cols);
    ASSERT_TRUE(io::file::edf::load_scaler<float>(p, m));

    for (size_t c = 0; c < cols; ++c)
    {
        for (size_t r = 0; r < rows; ++r)
        {
            EXPECT_FLOAT_EQ(m->values(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(c)),
                            static_cast<float>(c * 100 + r)) << "r=" << r << " c=" << c;
        }
    }
}

TEST_F(EDF_IO_Test, LoadScaler_NegativeAndLargeValues)
{
    std::vector<float> payload = {-1.5f, 0.0f, 1e20f, -1e-20f};
    std::string p = make_edf("scaler_extremes.edf", to_bytes(payload));

    auto m = make_map(2, 2);
    ASSERT_TRUE(io::file::edf::load_scaler<float>(p, m));
    EXPECT_FLOAT_EQ(m->values(0, 0), -1.5f);
    EXPECT_FLOAT_EQ(m->values(1, 0), 0.0f);
    EXPECT_FLOAT_EQ(m->values(0, 1), 1e20f);
    EXPECT_FLOAT_EQ(m->values(1, 1), -1e-20f);
}

TEST_F(EDF_IO_Test, LoadScaler_SingleValue)
{
    std::vector<float> payload = {7.25f};
    std::string p = make_edf("scaler_one.edf", to_bytes(payload));

    auto m = make_map(1, 1);
    ASSERT_TRUE(io::file::edf::load_scaler<float>(p, m));
    EXPECT_FLOAT_EQ(m->values(0, 0), 7.25f);
}

TEST_F(EDF_IO_Test, LoadScaler_ZeroSizedMap_ReturnsTrue)
{
    std::string p = make_edf("scaler_zero.edf", std::string(64, '\0'));
    auto m = std::make_shared<data_struct::Scaler_Map<float>>("m", 0, 0, false, "u");
    EXPECT_TRUE(io::file::edf::load_scaler<float>(p, m));
}

TEST_F(EDF_IO_Test, LoadScaler_ExtraPayloadIgnored)
{
    std::vector<float> payload(64, 2.5f);
    std::string p = make_edf("scaler_extra.edf", to_bytes(payload));

    auto m = make_map(2, 2);
    ASSERT_TRUE(io::file::edf::load_scaler<float>(p, m));
    EXPECT_FLOAT_EQ(m->values(1, 1), 2.5f);
}

TEST_F(EDF_IO_Test, LoadScaler_DoublePrecisionInstantiation)
{
    // The payload is always 32 bit floats regardless of the T_real used.
    std::vector<float> payload = {1.5f, 2.5f, 3.5f, 4.5f};
    std::string p = make_edf("scaler_d.edf", to_bytes(payload));

    auto m = std::make_shared<data_struct::Scaler_Map<double>>("m", 2, 2, false, "u");
    ASSERT_TRUE(io::file::edf::load_scaler<double>(p, m));
    EXPECT_DOUBLE_EQ(m->values(0, 0), 1.5);
    EXPECT_DOUBLE_EQ(m->values(1, 1), 4.5);
}

TEST_F(EDF_IO_Test, LoadScaler_MalformedHeaderPropagatesFailure)
{
    std::string contents = make_edf_header(default_header_kv()) + to_bytes(std::vector<float>(64, 1.0f));
    contents[0] = 'X';
    std::string p = make_file("scaler_bad_hdr.edf", contents);

    auto m = make_map(2, 2);
    EXPECT_FALSE(io::file::edf::load_scaler<float>(p, m));
}

} // namespace
