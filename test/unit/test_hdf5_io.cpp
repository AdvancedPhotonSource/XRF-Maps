// Unit tests for io::file::HDF5_IO and the free template helpers in hdf5_io.h
//
// Covers:
//   - parse_str_val_to_int<T>     (pure string-parsing logic, no I/O)
//   - translate_back_sens_num<T>  (lookup table, no I/O)
//   - translate_back_sens_unit<T> (lookup table, no I/O)
//   - HDF5_IO::load_spectra_volume           (error and success paths)
//   - HDF5_IO::load_spectra_volume_with_callback (error and success paths)
//
// Build with BUILD_TESTS=ON:
//   cmake -DBUILD_TESTS=ON ..
//   cmake --build . --target test_hdf5_io
//   ctest  (or ./bin/test_hdf5_io)

#include <gtest/gtest.h>
#include <hdf5.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <vector>

#include "core/element_statistics.h"
#include "io/file/hdf5_io.h"
#include "data_struct/spectra_volume.h"
#include "data_struct/spectra.h"

using namespace io::file;

// ============================================================
// Helpers — create minimal MAPS_RAW-layout HDF5 files
// ============================================================

struct MapsRawParams
{
    size_t spectra_size  = 16;   // small to keep tests fast
    size_t rows          = 2;
    size_t cols          = 3;
    size_t n_detectors   = 4;
    size_t detector_num  = 0;
    float  livetime      = 0.10f;
    float  realtime      = 0.12f;
    float  input_counts  = 100.0f;
    float  output_counts = 100.0f;
    // When true, the spectra data[s,row,col] = float(s+1); otherwise uniform 5.0f
    bool   channel_ramp  = false;
};

static const char* detector_dset_name(size_t det)
{
    switch (det)
    {
        case 0: return "data_a";
        case 1: return "data_b";
        case 2: return "data_c";
        case 3: return "data_d";
        default: return "";
    }
}

// Returns 0 on success, negative on failure.
static int make_maps_raw_h5(const std::string& path, const MapsRawParams& p)
{
    hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (fid < 0) return -1;

    hid_t grp = H5Gcreate2(fid, "MAPS_RAW", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (grp < 0) { H5Fclose(fid); return -1; }

    // --- spectra dataset [spectra_size, rows, cols] ---
    {
        hsize_t dims[3] = { p.spectra_size, p.rows, p.cols };
        hid_t space = H5Screate_simple(3, dims, nullptr);
        const char* dname = detector_dset_name(p.detector_num);
        hid_t dset = H5Dcreate2(grp, dname, H5T_NATIVE_FLOAT, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

        size_t total = p.spectra_size * p.rows * p.cols;
        std::vector<float> buf(total);
        for (size_t s = 0; s < p.spectra_size; ++s)
            for (size_t r = 0; r < p.rows; ++r)
                for (size_t c = 0; c < p.cols; ++c)
                {
                    size_t idx = s * p.rows * p.cols + r * p.cols + c;
                    buf[idx] = p.channel_ramp ? float(s + 1) : 5.0f;
                }

        H5Dwrite(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
        H5Dclose(dset);
        H5Sclose(space);
    }

    // --- metadata datasets [n_detectors, rows, cols] ---
    auto write_meta = [&](const char* name, float value) -> int
    {
        hsize_t dims[3] = { p.n_detectors, p.rows, p.cols };
        hid_t space = H5Screate_simple(3, dims, nullptr);
        hid_t dset  = H5Dcreate2(grp, name, H5T_NATIVE_FLOAT, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        std::vector<float> buf(p.n_detectors * p.rows * p.cols, value);
        H5Dwrite(dset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
        H5Dclose(dset);
        H5Sclose(space);
        return 0;
    };

    write_meta("livetime",     p.livetime);
    write_meta("realtime",     p.realtime);
    write_meta("inputcounts",  p.input_counts);
    write_meta("ouputcounts",  p.output_counts); // typo preserved from production code

    H5Gclose(grp);
    H5Fclose(fid);
    return 0;
}

static hid_t make_group(hid_t parent, const char* name)
{
    return H5Gcreate2(parent, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
}

static int write_fixed_strings(hid_t parent, const char* name,
                               const std::vector<std::string>& values,
                               const std::vector<hsize_t>& dims)
{
    hid_t type = H5Tcopy(H5T_C_S1);
    if (type < 0 || H5Tset_size(type, 16) < 0) return -1;
    hid_t space = H5Screate_simple(static_cast<int>(dims.size()), dims.data(), nullptr);
    hid_t dataset = H5Dcreate2(parent, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    std::vector<char> data(values.size() * 16, 0);
    for (size_t i = 0; i < values.size(); i++)
        values[i].copy(data.data() + i * 16, 15);
    int result = dataset < 0 ? -1 : H5Dwrite(dataset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data());
    if (dataset >= 0) H5Dclose(dataset);
    if (space >= 0) H5Sclose(space);
    H5Tclose(type);
    return result;
}

static int write_double_dataset(hid_t parent, const char* name,
                                const std::vector<double>& values,
                                const std::vector<hsize_t>& dims)
{
    hid_t space = H5Screate_simple(static_cast<int>(dims.size()), dims.data(), nullptr);
    hid_t dataset = H5Dcreate2(parent, name, H5T_NATIVE_DOUBLE, space,
                               H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int result = dataset < 0 ? -1 : H5Dwrite(dataset, H5T_NATIVE_DOUBLE,
                                              H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data());
    if (dataset >= 0) H5Dclose(dataset);
    if (space >= 0) H5Sclose(space);
    return result;
}

static int make_analyzed_statistics_h5(const std::string& path)
{
    hid_t file = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0) return -1;
    hid_t maps = make_group(file, "MAPS");
    hid_t analyzed = make_group(maps, "XRF_Analyzed");
    hid_t fitted = make_group(analyzed, "Fitted");
    hid_t scalers = make_group(maps, "Scalers");
    hid_t quantification = make_group(maps, "Quantification");
    hid_t calibration = make_group(quantification, "Calibration");
    hid_t quant_fitted = make_group(calibration, "Fitted");
    if (maps < 0 || analyzed < 0 || fitted < 0 || scalers < 0 || quantification < 0 ||
        calibration < 0 || quant_fitted < 0)
    {
        H5Fclose(file);
        return -1;
    }

    int result = 0;
    result |= write_fixed_strings(fitted, "Channel_Names", {"Fe", "Compton"}, {2});
    result |= write_double_dataset(fitted, "Counts_Per_Sec",
                                   {2, 4, 6, 8, 100, 100, 100, 100}, {2, 2, 2});
    result |= write_fixed_strings(scalers, "Names", {"SR_Current", "US_IC", "DS_IC"}, {3});
    result |= write_double_dataset(scalers, "Values",
                                   {1, 1, 1, 1, 2, 2, 2, 2, 4, 4, 4, 4}, {3, 2, 2});

    const std::vector<std::string> labels = {"Fe", "", "", "", "", ""};
    result |= write_fixed_strings(quant_fitted, "Calibration_Curve_Labels", labels, {3, 2});
    result |= write_double_dataset(quant_fitted, "Calibration_Curve_SR_Current",
                                   {2, 0, 0, 0, 0, 0}, {3, 2});
    result |= write_double_dataset(quant_fitted, "Calibration_Curve_US_IC",
                                   {2, 0, 0, 0, 0, 0}, {3, 2});
    result |= write_double_dataset(quant_fitted, "Calibration_Curve_DS_IC",
                                   {2, 0, 0, 0, 0, 0}, {3, 2});

    H5Gclose(quant_fitted);
    H5Gclose(calibration);
    H5Gclose(quantification);
    H5Gclose(scalers);
    H5Gclose(fitted);
    H5Gclose(analyzed);
    H5Gclose(maps);
    H5Fclose(file);
    return result;
}

// ============================================================
// Test fixture
// ============================================================

class HDF5_IO_Test : public ::testing::Test
{
protected:
    std::filesystem::path tmp_dir;

    void SetUp() override
    {
        tmp_dir = std::filesystem::temp_directory_path() / "xrf_hdf5_io_tests";
        std::filesystem::create_directories(tmp_dir);
    }

    void TearDown() override
    {
        std::filesystem::remove_all(tmp_dir);
    }

    std::string tmp(const std::string& name) const
    {
        return (tmp_dir / name).string();
    }

    static HDF5_IO* io() { return HDF5_IO::inst(); }
};

// ============================================================
// parse_str_val_to_int — free template function
// ============================================================

TEST(ParseStrValToInt, ReturnsNegOneWhenStartDelimiterMissing)
{
    EXPECT_EQ((parse_str_val_to_int<float>("START:", "\"", "no start here")), -1);
}

TEST(ParseStrValToInt, ReturnsNegOneWhenEndDelimiterMissing)
{
    // Start delimiter is found but end delimiter never appears
    EXPECT_EQ((parse_str_val_to_int<float>("\"", "\"", "\"42")), -1);
}

TEST(ParseStrValToInt, ParsesValueBetweenDelimiters)
{
    EXPECT_EQ((parse_str_val_to_int<float>("\"", "\"", "\"42\"rest")), 42);
}

TEST(ParseStrValToInt, ParsesValueWithCustomDelimiters)
{
    EXPECT_EQ((parse_str_val_to_int<float>("[", "]", "prefix[123]suffix")), 123);
}

TEST(ParseStrValToInt, ParsesZero)
{
    EXPECT_EQ((parse_str_val_to_int<float>("=", ";", "val=0;end")), 0);
}

// ============================================================
// translate_back_sens_num — free template function
// ============================================================

TEST(TranslateBackSensNum, AllValidInputsMappedCorrectly)
{
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(1)),   0.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(2)),   1.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(5)),   2.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(10)),  3.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(20)),  4.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(50)),  5.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(100)), 6.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(200)), 7.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(500)), 8.f);
}

TEST(TranslateBackSensNum, InvalidInputReturnsNegOne)
{
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(0)),   -1.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(3)),   -1.f);
    EXPECT_FLOAT_EQ((translate_back_sens_num<float>(999)), -1.f);
}

TEST(TranslateBackSensNum, WorksWithDoubleType)
{
    EXPECT_DOUBLE_EQ((translate_back_sens_num<double>(100)), 6.0);
    EXPECT_DOUBLE_EQ((translate_back_sens_num<double>(7)),   -1.0);
}

// ============================================================
// translate_back_sens_unit — free template function
// ============================================================

TEST(TranslateBackSensUnit, AllValidUnitsMappedCorrectly)
{
    EXPECT_FLOAT_EQ((translate_back_sens_unit<float>("pA/V")), 0.f);
    EXPECT_FLOAT_EQ((translate_back_sens_unit<float>("nA/V")), 1.f);
    EXPECT_FLOAT_EQ((translate_back_sens_unit<float>("uA/V")), 2.f);
    EXPECT_FLOAT_EQ((translate_back_sens_unit<float>("mA/V")), 3.f);
}

TEST(TranslateBackSensUnit, UnknownUnitReturnsNegOne)
{
    EXPECT_FLOAT_EQ((translate_back_sens_unit<float>("")),        -1.f);
    EXPECT_FLOAT_EQ((translate_back_sens_unit<float>("kA/V")),    -1.f);
    EXPECT_FLOAT_EQ((translate_back_sens_unit<float>("unknown")), -1.f);
}

TEST(TranslateBackSensUnit, WorksWithDoubleType)
{
    EXPECT_DOUBLE_EQ((translate_back_sens_unit<double>("nA/V")),    1.0);
    EXPECT_DOUBLE_EQ((translate_back_sens_unit<double>("invalid")), -1.0);
}

// ============================================================
// load_spectra_volume — error paths
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolume_NonExistentFile_ReturnsFalse)
{
    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 3, 16);
    EXPECT_FALSE(io()->load_spectra_volume("/no/such/file.h5", 0, &vol));
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_MissingMapsRawGroup_ReturnsFalse)
{
    // Create a valid HDF5 file but without the /MAPS_RAW group
    std::string path = tmp("no_maps_raw.h5");
    hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    ASSERT_GE(fid, 0);
    H5Fclose(fid);

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 3, 16);
    EXPECT_FALSE(io()->load_spectra_volume(path, 0, &vol));
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_MissingDetectorDataset_ReturnsFalse)
{
    // /MAPS_RAW exists but the detector dataset (data_a) is absent
    std::string path = tmp("no_data_a.h5");
    hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    ASSERT_GE(fid, 0);
    hid_t grp = H5Gcreate2(fid, "MAPS_RAW", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Gclose(grp);
    H5Fclose(fid);

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 3, 16);
    EXPECT_FALSE(io()->load_spectra_volume(path, 0, &vol));
}

// ============================================================
// load_spectra_volume — success paths
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolume_ValidFile_ReturnsTrue)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    std::string path = tmp("maps_raw_ok.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    EXPECT_TRUE(io()->load_spectra_volume(path, 0, &vol));
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_ValidFile_CorrectDimensions)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    std::string path = tmp("maps_raw_dims.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 0, &vol));

    EXPECT_EQ(vol.rows(), p.rows);
    EXPECT_EQ(vol.cols(), p.cols);
    EXPECT_EQ(vol.samples_size(), p.spectra_size);
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_UniformFill_CorrectSpectraValues)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    p.channel_ramp = false;  // all channels = 5.0f
    std::string path = tmp("maps_raw_uniform.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 0, &vol));

    for (size_t row = 0; row < p.rows; ++row)
        for (size_t col = 0; col < p.cols; ++col)
            for (size_t s = 0; s < p.spectra_size; ++s)
                EXPECT_FLOAT_EQ(vol[row][col][s], 5.0f)
                    << "row=" << row << " col=" << col << " s=" << s;
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_ChannelRamp_CorrectSpectraValues)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    p.channel_ramp = true;  // channel s has value float(s+1)
    std::string path = tmp("maps_raw_ramp.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 0, &vol));

    for (size_t row = 0; row < p.rows; ++row)
        for (size_t col = 0; col < p.cols; ++col)
            for (size_t s = 0; s < p.spectra_size; ++s)
                EXPECT_FLOAT_EQ(vol[row][col][s], float(s + 1))
                    << "row=" << row << " col=" << col << " s=" << s;
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_ValidFile_CorrectRealtime)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    p.realtime = 0.12f;
    p.input_counts = 100.0f;  p.output_counts = 100.0f;  // equal → livetime == realtime
    std::string path = tmp("maps_raw_timing.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 0, &vol));

    for (size_t row = 0; row < p.rows; ++row)
        for (size_t col = 0; col < p.cols; ++col)
            EXPECT_NEAR(vol[row][col].elapsed_realtime(), p.realtime, 1e-5f)
                << "row=" << row << " col=" << col;
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_EqualInOut_LivetimeEqualsRealtime)
{
    // recalc_elapsed_livetime: lt = rt * out/in; equal in/out → lt == rt
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    p.realtime = 0.12f;  p.livetime = 0.10f;
    p.input_counts = 200.0f;  p.output_counts = 200.0f;
    std::string path = tmp("maps_raw_lt_recalc.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 0, &vol));

    for (size_t row = 0; row < p.rows; ++row)
        for (size_t col = 0; col < p.cols; ++col)
            // After recalc: livetime = realtime * out/in = 0.12 * 1.0 = 0.12
            EXPECT_NEAR(vol[row][col].elapsed_livetime(), p.realtime, 1e-5f)
                << "row=" << row << " col=" << col;
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_Detector1_LoadsData)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 1;
    p.channel_ramp = true;
    std::string path = tmp("maps_raw_det1.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 1, &vol));

    for (size_t s = 0; s < p.spectra_size; ++s)
        EXPECT_FLOAT_EQ(vol[0][0][s], float(s + 1)) << "s=" << s;
}

// ============================================================
// load_spectra_volume_with_callback — error paths
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_NonExistentFile_ReturnsFalse)
{
    data_struct::IO_Callback_Func_Def<float> cb =
        [](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>*, void*) {};

    EXPECT_FALSE(io()->load_spectra_volume_with_callback("/no/such/file.h5", {0}, cb, nullptr));
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_MissingMapsRawGroup_ReturnsFalse)
{
    std::string path = tmp("cb_no_maps_raw.h5");
    hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    ASSERT_GE(fid, 0);
    H5Fclose(fid);

    data_struct::IO_Callback_Func_Def<float> cb =
        [](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>*, void*) {};

    EXPECT_FALSE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
}

// ============================================================
// load_spectra_volume_with_callback — success paths
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_ValidFile_ReturnsTrue)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    std::string path = tmp("cb_ok.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::IO_Callback_Func_Def<float> cb =
        [](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*)
        { delete s; };

    EXPECT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_CallbackInvokedRowsTimesCols)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 3;  p.cols = 4;  p.detector_num = 0;
    std::string path = tmp("cb_count.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    size_t call_count = 0;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*)
        { ++call_count; delete s; };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
    EXPECT_EQ(call_count, p.rows * p.cols);
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_MultipleDetectors_CallbackCountScales)
{
    // Create two detector datasets in one file and request both.
    const size_t rows = 2, cols = 3, spectra_size = 16;

    std::string path = tmp("cb_multi_det.h5");
    hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    ASSERT_GE(fid, 0);
    hid_t grp = H5Gcreate2(fid, "MAPS_RAW", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    // Write data_a and data_b
    {
        hsize_t dims[3] = { spectra_size, rows, cols };
        hid_t space = H5Screate_simple(3, dims, nullptr);
        std::vector<float> buf(spectra_size * rows * cols, 1.0f);
        for (const char* nm : {"data_a", "data_b"})
        {
            hid_t d = H5Dcreate2(grp, nm, H5T_NATIVE_FLOAT, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            H5Dwrite(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
            H5Dclose(d);
        }
        H5Sclose(space);
    }

    // Write metadata [4, rows, cols]
    {
        hsize_t dims[3] = { 4, rows, cols };
        hid_t space = H5Screate_simple(3, dims, nullptr);
        std::vector<float> buf(4 * rows * cols, 0.1f);
        for (const char* nm : {"livetime", "realtime", "inputcounts", "ouputcounts"})
        {
            hid_t d = H5Dcreate2(grp, nm, H5T_NATIVE_FLOAT, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            H5Dwrite(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
            H5Dclose(d);
        }
        H5Sclose(space);
    }

    H5Gclose(grp);
    H5Fclose(fid);

    size_t call_count = 0;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*)
        { ++call_count; delete s; };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0, 1}, cb, nullptr));
    // rows * cols * n_detectors = 2 * 3 * 2 = 12
    EXPECT_EQ(call_count, rows * cols * 2u);
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_CorrectDetectorIdInCallback)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    std::string path = tmp("cb_det_id.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    std::vector<size_t> det_ids;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t, size_t, size_t, size_t, size_t det, data_struct::Spectra<float>* s, void*)
        { det_ids.push_back(det); delete s; };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
    ASSERT_FALSE(det_ids.empty());
    for (size_t id : det_ids)
        EXPECT_EQ(id, 0u);
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_CorrectRowColIndices)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    std::string path = tmp("cb_rowcol.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    std::vector<std::pair<size_t, size_t>> row_cols;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t row, size_t col, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*)
        { row_cols.emplace_back(row, col); delete s; };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
    ASSERT_EQ(row_cols.size(), p.rows * p.cols);

    size_t idx = 0;
    for (size_t r = 0; r < p.rows; ++r)
        for (size_t c = 0; c < p.cols; ++c, ++idx)
        {
            EXPECT_EQ(row_cols[idx].first,  r) << "idx=" << idx;
            EXPECT_EQ(row_cols[idx].second, c) << "idx=" << idx;
        }
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_CorrectSpectraDataInCallback)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    p.channel_ramp = true;
    std::string path = tmp("cb_spectra.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    std::vector<data_struct::Spectra<float>> received;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*)
        {
            if (s) { received.push_back(*s); delete s; }
        };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
    ASSERT_FALSE(received.empty());

    for (auto& spec : received)
        for (size_t s = 0; s < p.spectra_size; ++s)
            EXPECT_FLOAT_EQ(spec[s], float(s + 1)) << "s=" << s;
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_UserDataPassedThrough)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 1;  p.cols = 1;  p.detector_num = 0;
    std::string path = tmp("cb_userdata.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    int sentinel = 42;
    int* received_ptr = nullptr;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void* ud)
        { received_ptr = static_cast<int*>(ud); delete s; };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, &sentinel));
    ASSERT_NE(received_ptr, nullptr);
    EXPECT_EQ(*received_ptr, 42);
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_TotalDimensionsPassedCorrectly)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 3;  p.cols = 5;  p.detector_num = 0;
    std::string path = tmp("cb_total_dims.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    size_t obs_total_rows = 0, obs_total_cols = 0;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t, size_t, size_t tr, size_t tc, size_t, data_struct::Spectra<float>* s, void*)
        { obs_total_rows = tr;  obs_total_cols = tc;  delete s; };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
    EXPECT_EQ(obs_total_rows, p.rows);
    EXPECT_EQ(obs_total_cols, p.cols);
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_TimingMetadataCorrect)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 1;  p.cols = 1;  p.detector_num = 0;
    p.realtime = 0.25f;  p.input_counts = 500.0f;  p.output_counts = 500.0f;
    std::string path = tmp("cb_timing.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    float obs_rt = -1.f;
    data_struct::IO_Callback_Func_Def<float> cb =
        [&](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*)
        { if (s) { obs_rt = s->elapsed_realtime(); delete s; } };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
    EXPECT_NEAR(obs_rt, p.realtime, 1e-5f);
}

// ============================================================
// load_spectra_volume — remaining detectors (2 and 3)
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolume_Detector2_LoadsData)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 2;
    p.channel_ramp = true;
    std::string path = tmp("maps_raw_det2.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 2, &vol));

    for (size_t s = 0; s < p.spectra_size; ++s)
        EXPECT_FLOAT_EQ(vol[0][0][s], float(s + 1)) << "s=" << s;
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_Detector3_LoadsData)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 3;
    p.channel_ramp = true;
    std::string path = tmp("maps_raw_det3.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<float> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 3, &vol));

    for (size_t s = 0; s < p.spectra_size; ++s)
        EXPECT_FLOAT_EQ(vol[0][0][s], float(s + 1)) << "s=" << s;
}

// ============================================================
// load_spectra_volume — double precision type
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolume_Double_ChannelRamp)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    p.channel_ramp = true;
    std::string path = tmp("maps_raw_double.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    data_struct::Spectra_Volume<double> vol;
    vol.resize_and_zero(p.rows, p.cols, p.spectra_size);
    ASSERT_TRUE(io()->load_spectra_volume(path, 0, &vol));

    for (size_t s = 0; s < p.spectra_size; ++s)
        EXPECT_NEAR(vol[0][0][s], double(s + 1), 1e-6) << "s=" << s;
}

TEST_F(HDF5_IO_Test, LoadSpectraVolume_Double_NonExistentFile_ReturnsFalse)
{
    data_struct::Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 3, 16);
    EXPECT_FALSE(io()->load_spectra_volume<double>("/no/such/file.h5", 0, &vol));
}

// ============================================================
// load_spectra_volume_with_callback — double precision type
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolumeWithCallback_Double_ChannelRamp)
{
    MapsRawParams p;
    p.spectra_size = 16;  p.rows = 2;  p.cols = 3;  p.detector_num = 0;
    p.channel_ramp = true;
    std::string path = tmp("cb_double.h5");
    ASSERT_EQ(0, make_maps_raw_h5(path, p));

    std::vector<data_struct::Spectra<double>> received;
    data_struct::IO_Callback_Func_Def<double> cb =
        [&](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<double>* s, void*)
        { if (s) { received.push_back(*s); delete s; } };

    ASSERT_TRUE(io()->load_spectra_volume_with_callback(path, {0}, cb, nullptr));
    ASSERT_FALSE(received.empty());

    for (auto& spec : received)
        for (size_t s = 0; s < p.spectra_size; ++s)
            EXPECT_NEAR(spec[s], double(s + 1), 1e-6) << "s=" << s;
}

// ============================================================
// parse_str_val_to_int — additional edge cases
// ============================================================

TEST(ParseStrValToInt, ParsesNegativeValue)
{
    EXPECT_EQ((parse_str_val_to_int<float>("[", "]", "val[-7]end")), -7);
}

TEST(ParseStrValToInt, ParsesMultiDigitValue)
{
    EXPECT_EQ((parse_str_val_to_int<float>("<", ">", "size<2048>px")), 2048);
}

TEST(ParseStrValToInt, StartDelimiterAtEndOfString_ReturnsFalse)
{
    // Start delimiter found but nothing after it
    EXPECT_EQ((parse_str_val_to_int<float>("[", "]", "value[")), -1);
}

// ============================================================
// load_spectra_volume_emd_with_callback — error paths
// ============================================================

TEST_F(HDF5_IO_Test, LoadSpectraVolumeEmdWithCallback_NonExistentFile_ReturnsFalse)
{
    data_struct::IO_Callback_Func_Def<float> cb =
        [](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*) { delete s; };

    EXPECT_FALSE(io()->load_spectra_volume_emd_with_callback("/no/such/file.emd", {0}, cb, nullptr));
}

TEST_F(HDF5_IO_Test, LoadSpectraVolumeEmdWithCallback_EmptyH5File_ReturnsFalse)
{
    std::string path = tmp("empty_emd.h5");
    hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    ASSERT_GE(fid, 0);
    H5Fclose(fid);

    data_struct::IO_Callback_Func_Def<float> cb =
        [](size_t, size_t, size_t, size_t, size_t, data_struct::Spectra<float>* s, void*) { delete s; };

    EXPECT_FALSE(io()->load_spectra_volume_emd_with_callback(path, {0}, cb, nullptr));
}

// ============================================================
// generate_element_statistics
// ============================================================

TEST_F(HDF5_IO_Test, GenerateElementStatistics_FullMapAndRoiWithThreeNormalizers)
{
    std::filesystem::create_directories(tmp_dir / "img.dat");
    std::filesystem::create_directories(tmp_dir / "rois");
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/scan.mda.h50").string()));

    {
        std::ofstream roi(tmp_dir / "rois/scan.r0i");
        ASSERT_TRUE(roi.is_open());
        roi << R"({"MAPS_ROIS":[{"Name":"selected","Pixel_Loc":[[0,0],[1,1],[0,0],[99,99]]}]})";
    }

    data_struct::Analysis_Job<double> job;
    job.output_dir = tmp_dir.string() + DIR_END_CHAR;
    job.dataset_files = { "scan.mda" };
    job.detector_num_arr = { 0 };
    ASSERT_TRUE(generate_element_statistics(job));

    std::ifstream csv(tmp_dir / "element_statistics.csv");
    ASSERT_TRUE(csv.is_open());
    std::stringstream contents;
    contents << csv.rdbuf();
    const std::string text = contents.str();

    EXPECT_NE(text.find("# counts/s"), std::string::npos);
    EXPECT_NE(text.find("scan.mda,0,Fitted,ALL,Fe,,4,20,5,2.2360679774997898,2,8"), std::string::npos);
    EXPECT_NE(text.find("scan.mda,0,Fitted,selected,Fe,,2,10,5,3,2,8"), std::string::npos);
    EXPECT_NE(text.find("# ug/cm2"), std::string::npos);
    EXPECT_NE(text.find("scan.mda,0,Fitted,ALL,Fe,SR_Current,4,10,2.5"), std::string::npos);
    EXPECT_NE(text.find("scan.mda,0,Fitted,ALL,Fe,US_IC,4,5,1.25"), std::string::npos);
    EXPECT_NE(text.find("scan.mda,0,Fitted,ALL,Fe,DS_IC,4,2.5,0.625"), std::string::npos);
    EXPECT_EQ(text.find("Compton"), std::string::npos);
}

TEST_F(HDF5_IO_Test, GenerateElementStatistics_RespectsDetectorSelection)
{
    std::filesystem::create_directories(tmp_dir / "img.dat");
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/scan.mda.h50").string()));

    data_struct::Analysis_Job<double> job;
    job.output_dir = tmp_dir.string() + DIR_END_CHAR;
    job.dataset_files = { "scan.mda" };
    job.detector_num_arr = { 1 };
    EXPECT_FALSE(generate_element_statistics(job));
    EXPECT_FALSE(std::filesystem::exists(tmp_dir / "element_statistics.csv"));
}

TEST_F(HDF5_IO_Test, GenerateElementStatistics_WithoutFilesDiscoversAnalyzedDatasets)
{
    std::filesystem::create_directories(tmp_dir / "img.dat");
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/first.mda.h50").string()));
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/second.mda.h50").string()));

    data_struct::Analysis_Job<double> job;
    job.output_dir = tmp_dir.string() + DIR_END_CHAR;
    job.detector_num_arr = { 0 };
    ASSERT_TRUE(generate_element_statistics(job));

    std::ifstream csv(tmp_dir / "element_statistics.csv");
    std::stringstream contents;
    contents << csv.rdbuf();
    EXPECT_NE(contents.str().find("first.mda,0,Fitted,ALL,Fe"), std::string::npos);
    EXPECT_NE(contents.str().find("second.mda,0,Fitted,ALL,Fe"), std::string::npos);
}

// The averaged file - all detectors combined - is written with no detector
// number appended and is addressed as (size_t)-1, the same sentinel the rest of
// XRF-Maps uses. The csv reports it as -1.
TEST_F(HDF5_IO_Test, GenerateElementStatistics_AveragedDetectorHasNoSuffix)
{
    std::filesystem::create_directories(tmp_dir / "img.dat");
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/scan.mda.h5").string()));

    data_struct::Analysis_Job<double> job;
    job.output_dir = tmp_dir.string() + DIR_END_CHAR;
    // Given with the ".h5" still on it, which has to reduce to "scan.mda" the
    // same way a ".h50" does.
    job.dataset_files = { "scan.mda.h5" };
    job.detector_num_arr = { static_cast<size_t>(-1) };
    ASSERT_TRUE(generate_element_statistics(job));

    std::ifstream csv(tmp_dir / "element_statistics.csv");
    ASSERT_TRUE(csv.is_open());
    std::stringstream contents;
    contents << csv.rdbuf();
    EXPECT_NE(contents.str().find("scan.mda,-1,Fitted,ALL,Fe,,4,20,5,2.2360679774997898,2,8"),
              std::string::npos);
}

TEST_F(HDF5_IO_Test, GenerateElementStatistics_AveragedDetectorIsDiscoveredAndKeptApart)
{
    std::filesystem::create_directories(tmp_dir / "img.dat");
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/scan.mda.h5").string()));
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/scan.mda.h50").string()));

    // No --files, so the dataset names come from the directory scan. Only the
    // averaged file was asked for, so detector 0 must not turn up.
    data_struct::Analysis_Job<double> job;
    job.output_dir = tmp_dir.string() + DIR_END_CHAR;
    job.detector_num_arr = { static_cast<size_t>(-1) };
    ASSERT_TRUE(generate_element_statistics(job));

    std::ifstream csv(tmp_dir / "element_statistics.csv");
    ASSERT_TRUE(csv.is_open());
    std::stringstream contents;
    contents << csv.rdbuf();
    const std::string text = contents.str();
    EXPECT_NE(text.find("scan.mda,-1,Fitted,ALL,Fe"), std::string::npos);
    EXPECT_EQ(text.find("scan.mda,0,Fitted,ALL,Fe"), std::string::npos);
}

// The reverse: asking for detector 0 must not pick up the averaged file, whose
// name carries no number to match on.
TEST_F(HDF5_IO_Test, GenerateElementStatistics_NumberedDetectorIgnoresAveragedFile)
{
    std::filesystem::create_directories(tmp_dir / "img.dat");
    ASSERT_EQ(0, make_analyzed_statistics_h5((tmp_dir / "img.dat/scan.mda.h5").string()));

    data_struct::Analysis_Job<double> job;
    job.output_dir = tmp_dir.string() + DIR_END_CHAR;
    job.detector_num_arr = { 0 };
    EXPECT_FALSE(generate_element_statistics(job));
    EXPECT_FALSE(std::filesystem::exists(tmp_dir / "element_statistics.csv"));
}

// ============================================================
// --force-new-file : HDF5_IO::set_always_force_new_file()
//
// Normally start_save_seq() reopens an existing analyzed .h5 with H5F_ACC_RDWR so a
// re-run adds to it in place. With the process wide force-new-file policy set, the
// existing file is deleted and a fresh one created instead. The one exemption is
// open_file_only, which means "attach to a file that must already exist" and is used to
// add quantification to output the same run just wrote - deleting there would discard
// that work and then fail to reopen.
// ============================================================

namespace
{
// Writes a marker dataset so a later open can tell "same file" from "fresh file".
void write_marker_h5(const std::string& path)
{
    hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    ASSERT_GE(fid, 0);
    hsize_t dims[1] = { 1 };
    hid_t sid = H5Screate_simple(1, dims, nullptr);
    hid_t did = H5Dcreate(fid, "pre_existing_marker", H5T_NATIVE_INT, sid,
                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int v = 7;
    H5Dwrite(did, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v);
    H5Dclose(did);
    H5Sclose(sid);
    H5Fclose(fid);
}

bool marker_present(const std::string& path)
{
    hid_t fid = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid < 0)
    {
        return false;
    }
    const bool found = H5Lexists(fid, "pre_existing_marker", H5P_DEFAULT) > 0;
    H5Fclose(fid);
    return found;
}

// Restores the global policy whatever the test does, so one failure cannot leak the
// setting into every later test in this binary.
class Force_New_File_Guard
{
public:
    Force_New_File_Guard() : _prev(HDF5_IO::inst()->get_always_force_new_file()) {}
    ~Force_New_File_Guard() { HDF5_IO::inst()->set_always_force_new_file(_prev); }
private:
    bool _prev;
};
} // namespace

TEST_F(HDF5_IO_Test, ForceNewFile_DefaultsToOff)
{
    EXPECT_FALSE(io()->get_always_force_new_file());
}

TEST_F(HDF5_IO_Test, ForceNewFile_SetterRoundTrips)
{
    Force_New_File_Guard guard;
    io()->set_always_force_new_file(true);
    EXPECT_TRUE(io()->get_always_force_new_file());
    io()->set_always_force_new_file(false);
    EXPECT_FALSE(io()->get_always_force_new_file());
}

// Baseline: without the policy, an existing file is reopened and its contents survive.
TEST_F(HDF5_IO_Test, ForceNewFile_OffReopensExistingFileInPlace)
{
    Force_New_File_Guard guard;
    io()->set_always_force_new_file(false);

    const std::string path = tmp("reopen_me.h5");
    write_marker_h5(path);
    ASSERT_TRUE(marker_present(path));

    ASSERT_TRUE(io()->start_save_seq(path, false, false));
    io()->end_save_seq();

    EXPECT_TRUE(marker_present(path)) << "existing content should have been kept";
}

// The policy turns that same call into a delete-and-create.
TEST_F(HDF5_IO_Test, ForceNewFile_OnReplacesExistingFile)
{
    Force_New_File_Guard guard;

    const std::string path = tmp("replace_me.h5");
    write_marker_h5(path);
    ASSERT_TRUE(marker_present(path));

    io()->set_always_force_new_file(true);
    ASSERT_TRUE(io()->start_save_seq(path, false, false));
    io()->end_save_seq();

    EXPECT_TRUE(std::filesystem::exists(path)) << "a fresh file should have been created";
    EXPECT_FALSE(marker_present(path)) << "old content should be gone";
}

// An explicit per-call force_new_file=true must keep working with the policy on.
TEST_F(HDF5_IO_Test, ForceNewFile_OnAgreesWithAnExplicitPerCallForce)
{
    Force_New_File_Guard guard;

    const std::string path = tmp("explicit_force.h5");
    write_marker_h5(path);

    io()->set_always_force_new_file(true);
    ASSERT_TRUE(io()->start_save_seq(path, true, false));
    io()->end_save_seq();

    EXPECT_FALSE(marker_present(path));
}

// The exemption that keeps quantification working: open_file_only must still attach to
// the existing file and must NOT delete it.
TEST_F(HDF5_IO_Test, ForceNewFile_DoesNotApplyToOpenFileOnly)
{
    Force_New_File_Guard guard;

    const std::string path = tmp("open_only.h5");
    write_marker_h5(path);
    ASSERT_TRUE(marker_present(path));

    io()->set_always_force_new_file(true);
    ASSERT_TRUE(io()->start_save_seq(path, false, true))
        << "open_file_only must still open the pre-existing file";
    io()->end_save_seq();

    EXPECT_TRUE(marker_present(path))
        << "open_file_only must not delete output this run already wrote";
}

// open_file_only on a file that does not exist still fails rather than creating one,
// with the policy on.
TEST_F(HDF5_IO_Test, ForceNewFile_OpenFileOnlyStillFailsWhenMissing)
{
    Force_New_File_Guard guard;
    io()->set_always_force_new_file(true);

    const std::string path = tmp("never_created.h5");
    EXPECT_FALSE(io()->start_save_seq(path, false, true));
    EXPECT_FALSE(std::filesystem::exists(path));
}

// With the policy on, creating a file that does not exist yet is still fine (the
// std::filesystem::remove of a missing path must not be treated as an error).
TEST_F(HDF5_IO_Test, ForceNewFile_OnCreatesWhenNoFileExists)
{
    Force_New_File_Guard guard;
    io()->set_always_force_new_file(true);

    const std::string path = tmp("brand_new.h5");
    ASSERT_FALSE(std::filesystem::exists(path));
    ASSERT_TRUE(io()->start_save_seq(path, false, false));
    io()->end_save_seq();
    EXPECT_TRUE(std::filesystem::exists(path));
}
