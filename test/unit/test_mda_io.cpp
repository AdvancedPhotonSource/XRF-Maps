// Unit tests for io::file::MDA_IO and the free helpers in
// src/io/file/mda_io.{h,cpp}.
//
// MDA is an XDR-encoded binary format. The *header* is small and well defined
// (see header_read() in support/MDA_Utilities/src/mda_loader.c), so these tests
// synthesize real headers byte by byte and drive mda_get_multiplied_dims() and
// mda_get_rank_and_dims() with them. The full scan tree is far too large to
// hand-build, so the loader entry points are covered on their failure paths:
// the contract exercised there is "report failure, do not crash".
//
// XDR layout used below (all big-endian, every scalar occupies 4 bytes):
//   float   version          (must be 1.2, 1.3 or 1.4)
//   int32   scan_number
//   int16   data_rank        (padded to 4 bytes)
//   int32   dimensions[rank]
//   int16   regular          (padded to 4 bytes)
//   int32   extra_pvs_offset

#include <gtest/gtest.h>

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "io/file/mda_io.h"
#include "data_struct/spectra.h"
#include "data_struct/spectra_volume.h"
#include "data_struct/params_override.h"
#include "data_struct/analysis_job.h"

namespace fs = std::filesystem;

// ============================================================
// XDR header writer
// ============================================================

namespace
{
    void put_be32(std::vector<char>& buf, uint32_t v)
    {
        buf.push_back(static_cast<char>((v >> 24) & 0xFF));
        buf.push_back(static_cast<char>((v >> 16) & 0xFF));
        buf.push_back(static_cast<char>((v >> 8) & 0xFF));
        buf.push_back(static_cast<char>(v & 0xFF));
    }

    void put_be_float(std::vector<char>& buf, float f)
    {
        uint32_t bits = 0;
        std::memcpy(&bits, &f, sizeof(bits));
        put_be32(buf, bits);
    }

    // Encode only the MDA header. The resulting file is a valid input for
    // mda_header_load() but not for mda_load(), which also needs a scan tree.
    std::vector<char> make_header_bytes(float version,
                                        int32_t scan_number,
                                        int16_t data_rank,
                                        const std::vector<int32_t>& dims,
                                        int16_t regular = 1,
                                        int32_t extra_pvs_offset = 0)
    {
        std::vector<char> buf;
        put_be_float(buf, version);
        put_be32(buf, static_cast<uint32_t>(scan_number));
        put_be32(buf, static_cast<uint32_t>(static_cast<uint16_t>(data_rank)));
        for (int32_t d : dims)
        {
            put_be32(buf, static_cast<uint32_t>(d));
        }
        put_be32(buf, static_cast<uint32_t>(static_cast<uint16_t>(regular)));
        put_be32(buf, static_cast<uint32_t>(extra_pvs_offset));
        return buf;
    }
}

// ============================================================
// Fixture
// ============================================================

class MDA_IO_Test : public ::testing::Test
{
protected:
    fs::path tmp_dir;

    void SetUp() override
    {
        tmp_dir = fs::temp_directory_path() / "xrf_mda_io_tests";
        std::error_code ec;
        fs::remove_all(tmp_dir, ec);
        fs::create_directories(tmp_dir);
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

    std::string write_bytes(const std::string& name, const std::vector<char>& bytes) const
    {
        std::string path = tmp(name);
        std::ofstream out(path, std::ios::binary);
        if (!bytes.empty())
        {
            out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        }
        out.close();
        return path;
    }

    // Header-only MDA file; add `pad` trailing zero bytes when a test needs the
    // file to be long enough for the bad-header repair path (>= 36 bytes).
    std::string write_header(const std::string& name,
                             int16_t rank,
                             const std::vector<int32_t>& dims,
                             float version = 1.3f,
                             size_t pad = 0) const
    {
        std::vector<char> bytes = make_header_bytes(version, 7, rank, dims);
        bytes.insert(bytes.end(), pad, '\0');
        return write_bytes(name, bytes);
    }
};

// ============================================================
// mda_get_multiplied_dims
// ============================================================

TEST_F(MDA_IO_Test, MultipliedDims_Rank1_ReturnsFirstDimension)
{
    std::string path = write_header("rank1.mda", 1, { 64 });
    EXPECT_EQ(io::file::mda_get_multiplied_dims(path), 64);
}

TEST_F(MDA_IO_Test, MultipliedDims_Rank2_ReturnsProductOfFirstTwo)
{
    std::string path = write_header("rank2.mda", 2, { 11, 21 });
    EXPECT_EQ(io::file::mda_get_multiplied_dims(path), 11 * 21);
}

TEST_F(MDA_IO_Test, MultipliedDims_Rank3_ReturnsProductOfFirstTwo)
{
    std::string path = write_header("rank3.mda", 3, { 5, 7, 2048 });
    EXPECT_EQ(io::file::mda_get_multiplied_dims(path), 35)
        << "the sample axis is deliberately excluded";
}

TEST_F(MDA_IO_Test, MultipliedDims_UnsupportedRank_ReturnsMinusOne)
{
    std::string path = write_header("rank4.mda", 4, { 2, 3, 4, 5 });
    EXPECT_EQ(io::file::mda_get_multiplied_dims(path), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_OverflowIsRejected)
{
    // 100000 * 100000 overflows int; the guard must return -1 rather than wrap.
    std::string path = write_header("overflow.mda", 2, { 100000, 100000 });
    EXPECT_EQ(io::file::mda_get_multiplied_dims(path), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_AcceptsAllSupportedVersions)
{
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_header("v12.mda", 1, { 3 }, 1.2f)), 3);
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_header("v13.mda", 1, { 3 }, 1.3f)), 3);
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_header("v14.mda", 1, { 3 }, 1.4f)), 3);
}

TEST_F(MDA_IO_Test, MultipliedDims_RejectsUnknownVersion)
{
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_header("v99.mda", 1, { 3 }, 9.9f)), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_RejectsNonPositiveDimension)
{
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_header("zero_dim.mda", 2, { 0, 5 })), -1);
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_header("neg_dim.mda", 2, { 5, -1 })), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_RejectsRankZero)
{
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_header("rank0.mda", 0, {})), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_NonExistentFile_ReturnsMinusOne)
{
    EXPECT_EQ(io::file::mda_get_multiplied_dims(tmp("no_such_file.mda")), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_EmptyFile_ReturnsMinusOne)
{
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_bytes("empty.mda", {})), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_GarbageFile_ReturnsMinusOne)
{
    std::vector<char> junk(512);
    for (size_t i = 0; i < junk.size(); ++i)
    {
        junk[i] = static_cast<char>(i * 7 + 3);
    }
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_bytes("junk.mda", junk)), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_TruncatedHeader_ReturnsMinusOne)
{
    std::vector<char> bytes = make_header_bytes(1.3f, 1, 2, { 4, 4 });
    bytes.resize(10);  // cut off mid-header
    EXPECT_EQ(io::file::mda_get_multiplied_dims(write_bytes("short.mda", bytes)), -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_DirectoryPath_DoesNotCrash)
{
    int result = -2;
    ASSERT_NO_THROW(result = io::file::mda_get_multiplied_dims(tmp_dir.string()));
    EXPECT_EQ(result, -1);
}

TEST_F(MDA_IO_Test, MultipliedDims_EmptyPath_ReturnsMinusOne)
{
    EXPECT_EQ(io::file::mda_get_multiplied_dims(""), -1);
}

// ============================================================
// mda_get_rank_and_dims
// ============================================================

TEST_F(MDA_IO_Test, RankAndDims_Rank1)
{
    size_t dims[3] = { 0, 0, 0 };
    std::string path = write_header("rd1.mda", 1, { 32 });
    EXPECT_EQ(io::file::mda_get_rank_and_dims(path, dims), 1);
    EXPECT_EQ(dims[0], 32u);
}

TEST_F(MDA_IO_Test, RankAndDims_Rank2)
{
    size_t dims[3] = { 0, 0, 0 };
    std::string path = write_header("rd2.mda", 2, { 11, 21 });
    EXPECT_EQ(io::file::mda_get_rank_and_dims(path, dims), 2);
    EXPECT_EQ(dims[0], 11u);
    EXPECT_EQ(dims[1], 21u);
}

TEST_F(MDA_IO_Test, RankAndDims_Rank3)
{
    size_t dims[3] = { 0, 0, 0 };
    std::string path = write_header("rd3.mda", 3, { 5, 7, 2048 });
    EXPECT_EQ(io::file::mda_get_rank_and_dims(path, dims), 3);
    EXPECT_EQ(dims[0], 5u);
    EXPECT_EQ(dims[1], 7u);
    EXPECT_EQ(dims[2], 2048u);
}

TEST_F(MDA_IO_Test, RankAndDims_UnsupportedRank_ReturnsRankButLeavesDimsUntouched)
{
    size_t dims[4] = { 99, 99, 99, 99 };
    std::string path = write_header("rd4.mda", 4, { 2, 3, 4, 5 });
    EXPECT_EQ(io::file::mda_get_rank_and_dims(path, dims), 4);
    EXPECT_EQ(dims[0], 99u) << "ranks above 3 are not unpacked";
}

TEST_F(MDA_IO_Test, RankAndDims_NullDimsPointer_ReturnsMinusOne)
{
    std::string path = write_header("rd_null.mda", 2, { 4, 4 });
    EXPECT_EQ(io::file::mda_get_rank_and_dims(path, nullptr), -1);
}

TEST_F(MDA_IO_Test, RankAndDims_NonExistentFile_ReturnsMinusOne)
{
    size_t dims[3] = { 0, 0, 0 };
    EXPECT_EQ(io::file::mda_get_rank_and_dims(tmp("gone.mda"), dims), -1);
}

TEST_F(MDA_IO_Test, RankAndDims_EmptyFile_ReturnsMinusOne)
{
    size_t dims[3] = { 0, 0, 0 };
    EXPECT_EQ(io::file::mda_get_rank_and_dims(write_bytes("rd_empty.mda", {}), dims), -1);
}

TEST_F(MDA_IO_Test, RankAndDims_GarbageFile_ReturnsMinusOne)
{
    size_t dims[3] = { 0, 0, 0 };
    std::vector<char> junk(256, static_cast<char>(0xAB));
    EXPECT_EQ(io::file::mda_get_rank_and_dims(write_bytes("rd_junk.mda", junk), dims), -1);
}

TEST_F(MDA_IO_Test, RankAndDims_DirectoryPath_DoesNotCrash)
{
    size_t dims[3] = { 0, 0, 0 };
    int rank = -2;
    ASSERT_NO_THROW(rank = io::file::mda_get_rank_and_dims(tmp_dir.string(), dims));
    EXPECT_EQ(rank, -1);
}

TEST_F(MDA_IO_Test, RankAndDims_AgreesWithMultipliedDims)
{
    std::string path = write_header("agree.mda", 2, { 13, 17 });
    size_t dims[2] = { 0, 0 };
    ASSERT_EQ(io::file::mda_get_rank_and_dims(path, dims), 2);
    EXPECT_EQ(io::file::mda_get_multiplied_dims(path),
              static_cast<int>(dims[0] * dims[1]));
}

// ============================================================
// MDA_IO lifecycle
// ============================================================

TEST_F(MDA_IO_Test, FreshObject_HasNoIntegratedSpectra)
{
    io::file::MDA_IO<float> mda;
    EXPECT_EQ(mda.get_num_integreated_spectra(), 0u);
    EXPECT_EQ(mda.get_integrated_spectra(0), nullptr);
    EXPECT_EQ(mda.get_integrated_spectra(7), nullptr);
}

TEST_F(MDA_IO_Test, FreshObject_ScanInfoPointerIsUsable)
{
    io::file::MDA_IO<float> mda;
    data_struct::Scan_Info<float>* info = mda.get_scan_info();
    ASSERT_NE(info, nullptr);
    EXPECT_TRUE(info->scaler_maps.empty());
    // Same object on every call.
    EXPECT_EQ(info, mda.get_scan_info());
}

TEST_F(MDA_IO_Test, Unload_OnFreshObject_IsSafeAndRepeatable)
{
    io::file::MDA_IO<float> mda;
    ASSERT_NO_THROW(mda.unload());
    ASSERT_NO_THROW(mda.unload());
    ASSERT_NO_THROW(mda.unload());
}

TEST_F(MDA_IO_Test, UnloadIntSpectra_OnFreshObject_IsSafe)
{
    io::file::MDA_IO<float> mda;
    ASSERT_NO_THROW(mda.unload_int_spectra());
    EXPECT_EQ(mda.get_num_integreated_spectra(), 0u);
}

TEST_F(MDA_IO_Test, DoubleInstantiationCompilesAndBehavesTheSame)
{
    io::file::MDA_IO<double> mda;
    EXPECT_EQ(mda.get_num_integreated_spectra(), 0u);
    EXPECT_EQ(mda.get_integrated_spectra(0), nullptr);
    EXPECT_FALSE(mda.load_scalers(tmp("missing_double.mda")));
}

// ============================================================
// load_scalers - failure paths
// ============================================================

TEST_F(MDA_IO_Test, LoadScalers_NonExistentFile_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_scalers(tmp("absent.mda")));
}

TEST_F(MDA_IO_Test, LoadScalers_EmptyFile_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_scalers(write_bytes("ls_empty.mda", {})));
}

TEST_F(MDA_IO_Test, LoadScalers_GarbageFile_ReturnsFalseWithoutCrashing)
{
    std::vector<char> junk(1024);
    for (size_t i = 0; i < junk.size(); ++i)
    {
        junk[i] = static_cast<char>((i * 31) ^ 0x5A);
    }
    io::file::MDA_IO<float> mda;
    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_scalers(write_bytes("ls_junk.mda", junk)));
    EXPECT_FALSE(ok);
}

TEST_F(MDA_IO_Test, LoadScalers_AllZeroFile_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    std::vector<char> zeros(4096, '\0');
    EXPECT_FALSE(mda.load_scalers(write_bytes("ls_zero.mda", zeros)));
}

TEST_F(MDA_IO_Test, LoadScalers_HeaderOnly_ReturnsFalse)
{
    // Valid header, no scan tree: mda_load() must fail cleanly.
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_scalers(write_header("ls_header.mda", 2, { 4, 8 })));
}

TEST_F(MDA_IO_Test, LoadScalers_HeaderOnlyLongEnoughForRepairPath_ReturnsFalse)
{
    // >= 36 bytes so _check_and_fix_bad_header() runs its repair logic.
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_scalers(write_header("ls_pad.mda", 2, { 4, 8 }, 1.3f, 64)));
}

TEST_F(MDA_IO_Test, LoadScalers_CorruptDimensionMarker_TakesRepairPathWithoutCrashing)
{
    // Bytes 12..15 are the first dimension. 0xffffffff is the corruption the
    // repair path looks for; it copies bytes 32..35 over them and retries.
    std::vector<char> bytes = make_header_bytes(1.3f, 7, 2, { 4, 8 });
    ASSERT_GE(bytes.size(), 16u);
    bytes[12] = static_cast<char>(0xff);
    bytes[13] = static_cast<char>(0xff);
    bytes[14] = static_cast<char>(0xff);
    bytes[15] = static_cast<char>(0xff);
    bytes.resize(128, '\0');
    bytes[32] = 0x00; bytes[33] = 0x00; bytes[34] = 0x00; bytes[35] = 0x04;

    io::file::MDA_IO<float> mda;
    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_scalers(write_bytes("ls_repair.mda", bytes)));
    EXPECT_FALSE(ok) << "the scan tree is still missing, so the load must fail";
}

TEST_F(MDA_IO_Test, LoadScalers_DirectoryPath_DoesNotCrash)
{
    io::file::MDA_IO<float> mda;
    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_scalers(tmp_dir.string()));
    EXPECT_FALSE(ok);
}

TEST_F(MDA_IO_Test, LoadScalers_RepeatedFailedCallsAreSafe)
{
    io::file::MDA_IO<float> mda;
    std::string path = write_header("ls_repeat.mda", 2, { 4, 8 });
    for (int i = 0; i < 5; ++i)
    {
        EXPECT_FALSE(mda.load_scalers(path));
    }
    EXPECT_EQ(mda.get_num_integreated_spectra(), 0u);
}

// ============================================================
// load_spectra_volume - failure paths
// ============================================================

TEST_F(MDA_IO_Test, LoadSpectraVolume_NonExistentFile_ReturnsFailed)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra_Volume<float> vol;
    EXPECT_EQ(mda.load_spectra_volume(tmp("absent.mda"), 0, &vol, false, false),
              io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadSpectraVolume_NullVolume_ReturnsFailed)
{
    io::file::MDA_IO<float> mda;
    EXPECT_EQ(mda.load_spectra_volume(write_header("sv_null.mda", 3, { 2, 2, 16 }),
                                      0, nullptr, false, false),
              io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadSpectraVolume_EmptyFile_ReturnsFailed)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra_Volume<float> vol;
    EXPECT_EQ(mda.load_spectra_volume(write_bytes("sv_empty.mda", {}), 0, &vol, false, false),
              io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadSpectraVolume_GarbageFile_ReturnsFailedWithoutCrashing)
{
    std::vector<char> junk(2048);
    for (size_t i = 0; i < junk.size(); ++i)
    {
        junk[i] = static_cast<char>(i % 251);
    }
    io::file::MDA_IO<float> mda;
    data_struct::Spectra_Volume<float> vol;
    io::file::Load_Status st = io::file::Load_Status::Loaded;
    ASSERT_NO_THROW(st = mda.load_spectra_volume(write_bytes("sv_junk.mda", junk),
                                                 0, &vol, false, false));
    EXPECT_EQ(st, io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadSpectraVolume_HeaderOnly_ReturnsFailed)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra_Volume<float> vol;
    EXPECT_EQ(mda.load_spectra_volume(write_header("sv_header.mda", 3, { 4, 4, 2048 }),
                                      0, &vol, false, false),
              io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadSpectraVolume_DirectoryPath_DoesNotCrash)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra_Volume<float> vol;
    io::file::Load_Status st = io::file::Load_Status::Loaded;
    ASSERT_NO_THROW(st = mda.load_spectra_volume(tmp_dir.string(), 0, &vol, false, false));
    EXPECT_EQ(st, io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadSpectraVolume_SubtractTwoColsFlagDoesNotChangeFailureHandling)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra_Volume<float> vol;
    std::string path = write_header("sv_flags.mda", 3, { 4, 4, 2048 });
    EXPECT_EQ(mda.load_spectra_volume(path, 0, &vol, true, true), io::file::Load_Status::Failed);
    EXPECT_EQ(mda.load_spectra_volume(path, 0, &vol, false, true), io::file::Load_Status::Failed);
    EXPECT_EQ(mda.load_spectra_volume(path, 0, &vol, true, false), io::file::Load_Status::Failed);
}

// ============================================================
// load_integrated_spectra - failure paths
// ============================================================

TEST_F(MDA_IO_Test, LoadIntegratedSpectra_NonExistentFile_ReturnsFailed)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra<float> spec;
    EXPECT_EQ(mda.load_integrated_spectra(tmp("absent.mda"), 0, &spec, false),
              io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadIntegratedSpectra_NullOutput_ReturnsFailed)
{
    io::file::MDA_IO<float> mda;
    EXPECT_EQ(mda.load_integrated_spectra(write_header("is_null.mda", 3, { 2, 2, 16 }),
                                          0, nullptr, false),
              io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadIntegratedSpectra_GarbageFile_ReturnsFailedWithoutCrashing)
{
    std::vector<char> junk(777, static_cast<char>(0x7F));
    io::file::MDA_IO<float> mda;
    data_struct::Spectra<float> spec;
    io::file::Load_Status st = io::file::Load_Status::Loaded;
    ASSERT_NO_THROW(st = mda.load_integrated_spectra(write_bytes("is_junk.mda", junk),
                                                     0, &spec, false));
    EXPECT_EQ(st, io::file::Load_Status::Failed);
}

TEST_F(MDA_IO_Test, LoadIntegratedSpectra_HeaderOnly_ReturnsFailed)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra<float> spec;
    EXPECT_EQ(mda.load_integrated_spectra(write_header("is_header.mda", 3, { 2, 2, 16 }),
                                          0, &spec, false),
              io::file::Load_Status::Failed);
    EXPECT_EQ(mda.get_num_integreated_spectra(), 0u);
}

TEST_F(MDA_IO_Test, LoadIntegratedSpectra_DirectoryPath_DoesNotCrash)
{
    io::file::MDA_IO<float> mda;
    data_struct::Spectra<float> spec;
    io::file::Load_Status st = io::file::Load_Status::Loaded;
    ASSERT_NO_THROW(st = mda.load_integrated_spectra(tmp_dir.string(), 0, &spec, false));
    EXPECT_EQ(st, io::file::Load_Status::Failed);
}

// ============================================================
// load_quantification_scalers
// ============================================================

TEST_F(MDA_IO_Test, LoadQuantificationScalers_NullOverrideValues_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_quantification_scalers(write_header("qs.mda", 2, { 4, 4 }),
                                                 nullptr, false));
}

TEST_F(MDA_IO_Test, LoadQuantificationScalers_NonExistentFile_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    data_struct::Params_Override<float> po;
    EXPECT_FALSE(mda.load_quantification_scalers(tmp("absent.mda"), &po, false));
}

TEST_F(MDA_IO_Test, LoadQuantificationScalers_GarbageFile_ReturnsFalseWithoutCrashing)
{
    std::vector<char> junk(640, static_cast<char>(0x11));
    io::file::MDA_IO<float> mda;
    data_struct::Params_Override<float> po;
    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_quantification_scalers(write_bytes("qs_junk.mda", junk),
                                                         &po, false));
    EXPECT_FALSE(ok);
}

TEST_F(MDA_IO_Test, LoadQuantificationScalers_HeaderOnly_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    data_struct::Params_Override<float> po;
    EXPECT_FALSE(mda.load_quantification_scalers(write_header("qs_header.mda", 2, { 4, 4 }),
                                                 &po, false));
}

// ============================================================
// load_spectra_volume_with_callback
// ============================================================

TEST_F(MDA_IO_Test, LoadWithCallback_NullCallback_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    std::vector<size_t> dets = { 0 };
    size_t rows = 0;
    size_t cols = 0;
    EXPECT_FALSE(mda.load_spectra_volume_with_callback(
        write_header("cb_null.mda", 3, { 2, 2, 16 }), dets, false, nullptr,
        rows, cols, nullptr, nullptr));
}

TEST_F(MDA_IO_Test, LoadWithCallback_EmptyDetectorList_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    std::vector<size_t> dets;
    size_t rows = 0;
    size_t cols = 0;
    int calls = 0;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&calls](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>*, void*)
        {
            ++calls;
        };

    EXPECT_FALSE(mda.load_spectra_volume_with_callback(
        write_header("cb_empty.mda", 3, { 2, 2, 16 }), dets, false, nullptr,
        rows, cols, cb, nullptr));
    EXPECT_EQ(calls, 0);
}

TEST_F(MDA_IO_Test, LoadWithCallback_NonExistentFile_ReturnsFalseAndNeverCallsBack)
{
    io::file::MDA_IO<float> mda;
    std::vector<size_t> dets = { 0 };
    size_t rows = 0;
    size_t cols = 0;
    int calls = 0;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&calls](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>*, void*)
        {
            ++calls;
        };

    EXPECT_FALSE(mda.load_spectra_volume_with_callback(
        tmp("cb_absent.mda"), dets, false, nullptr, rows, cols, cb, nullptr));
    EXPECT_EQ(calls, 0);
}

TEST_F(MDA_IO_Test, LoadWithCallback_GarbageFile_ReturnsFalseWithoutCrashing)
{
    std::vector<char> junk(900);
    for (size_t i = 0; i < junk.size(); ++i)
    {
        junk[i] = static_cast<char>(255 - (i % 256));
    }
    io::file::MDA_IO<float> mda;
    std::vector<size_t> dets = { 0, 1 };
    size_t rows = 0;
    size_t cols = 0;
    int calls = 0;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&calls](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>*, void*)
        {
            ++calls;
        };

    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_spectra_volume_with_callback(
        write_bytes("cb_junk.mda", junk), dets, false, nullptr, rows, cols, cb, nullptr));
    EXPECT_FALSE(ok);
    EXPECT_EQ(calls, 0);
}

TEST_F(MDA_IO_Test, LoadWithCallback_HeaderOnly_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    std::vector<size_t> dets = { 0 };
    size_t rows = 0;
    size_t cols = 0;
    data_struct::IO_Callback_Func_Def<float> cb =
        [](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>*, void*) {};

    EXPECT_FALSE(mda.load_spectra_volume_with_callback(
        write_header("cb_header.mda", 3, { 2, 2, 16 }), dets, false, nullptr,
        rows, cols, cb, nullptr));
}

// ============================================================
// load_henke_from_xdr
// ============================================================

TEST_F(MDA_IO_Test, LoadHenke_NonExistentFile_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_henke_from_xdr(tmp("no_henke.xdr")));
}

TEST_F(MDA_IO_Test, LoadHenke_EmptyFile_ReturnsFalse)
{
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_henke_from_xdr(write_bytes("henke_empty.xdr", {})));
}

TEST_F(MDA_IO_Test, LoadHenke_ZeroCounts_ReturnsFalse)
{
    // num_elements == 0 and num_energies == 0 must be rejected by the guard.
    std::vector<char> bytes;
    put_be32(bytes, 0);
    put_be32(bytes, 0);
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_henke_from_xdr(write_bytes("henke_zero.xdr", bytes)));
}

TEST_F(MDA_IO_Test, LoadHenke_AbsurdCounts_ReturnsFalse)
{
    // Far more elements than Element_Symbols has, and more energies than
    // UINT16_MAX: both are rejected before any allocation.
    std::vector<char> bytes;
    put_be32(bytes, 1000000u);
    put_be32(bytes, 1000000u);
    bytes.resize(256, '\0');
    io::file::MDA_IO<float> mda;
    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_henke_from_xdr(write_bytes("henke_big.xdr", bytes)));
    EXPECT_FALSE(ok);
}

TEST_F(MDA_IO_Test, LoadHenke_NegativeCounts_ReturnsFalse)
{
    std::vector<char> bytes;
    put_be32(bytes, static_cast<uint32_t>(-5));
    put_be32(bytes, static_cast<uint32_t>(-5));
    bytes.resize(64, '\0');
    io::file::MDA_IO<float> mda;
    EXPECT_FALSE(mda.load_henke_from_xdr(write_bytes("henke_neg.xdr", bytes)));
}

TEST_F(MDA_IO_Test, LoadHenke_TruncatedAfterCounts_ReturnsFalse)
{
    // Plausible counts but no payload: the vector reads must fail.
    std::vector<char> bytes;
    put_be32(bytes, 4u);
    put_be32(bytes, 8u);
    io::file::MDA_IO<float> mda;
    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_henke_from_xdr(write_bytes("henke_trunc.xdr", bytes)));
    EXPECT_FALSE(ok);
}

TEST_F(MDA_IO_Test, LoadHenke_DirectoryPath_DoesNotCrash)
{
    io::file::MDA_IO<float> mda;
    bool ok = true;
    ASSERT_NO_THROW(ok = mda.load_henke_from_xdr(tmp_dir.string()));
    EXPECT_FALSE(ok);
}

// ============================================================
// Load_Status enum
// ============================================================

TEST_F(MDA_IO_Test, LoadStatusValuesAreDistinct)
{
    EXPECT_NE(io::file::Load_Status::Failed, io::file::Load_Status::Loaded);
    EXPECT_NE(io::file::Load_Status::Failed, io::file::Load_Status::Half_need_spectra);
    EXPECT_NE(io::file::Load_Status::Loaded, io::file::Load_Status::Half_need_spectra);
}
