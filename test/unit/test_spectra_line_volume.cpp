// Unit tests for data_struct::Spectra_Line and data_struct::Spectra_Volume
// (src/data_struct/spectra_line.h/.cpp, src/data_struct/spectra_volume.h/.cpp)
//
// data_struct::Spectra itself is covered by test_spectra.cpp; this file only
// exercises the line/volume containers built on top of it:
//   - resize_and_zero / resize_samples / alloc_row_size and their boundaries
//   - operator[] (mutable and const) on both containers
//   - size() / samples_size() / rows() / cols() / rank()
//   - recalc_elapsed_livetime() and set_nan_to_near_zero() fan-out
//   - integrate() and integrate_polar()
//   - generate_scaler_maps()
//   - correct_snake_scan()
//
// Everything is constructed in memory; nothing reads the test dataset.
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_spectra_line_volume
//   ./bin/test_spectra_line_volume

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "data_struct/spectra_line.h"
#include "data_struct/spectra_volume.h"
#include "data_struct/scan_info.h"

using namespace data_struct;

namespace
{

// Fill every channel of spectra (r, c) with a value derived from its position
// so a reordering or an off-by-one is immediately visible.
template<typename T>
void fill_volume(Spectra_Volume<T>& vol, T scale = (T)1.0)
{
    for (size_t r = 0; r < vol.rows(); r++)
    {
        for (size_t c = 0; c < vol.cols(); c++)
        {
            vol[r][c].setConstant((T)((r * 10 + c + 1)) * scale);
        }
    }
}

} // namespace

// ============================================================
// Spectra_Line : construction and sizing
// ============================================================

TEST(SpectraLineSizing, DefaultConstructedIsEmpty)
{
    Spectra_Line<float> line;
    EXPECT_EQ(line.size(), (size_t)0);
    EXPECT_EQ(line.samples_size(), (size_t)0);
}

TEST(SpectraLineSizing, ResizeAndZeroSetsBothDimensions)
{
    Spectra_Line<float> line;
    line.resize_and_zero(5, 16);

    EXPECT_EQ(line.size(), (size_t)5);
    EXPECT_EQ(line.samples_size(), (size_t)16);
    for (size_t c = 0; c < line.size(); c++)
    {
        ASSERT_EQ(line[c].size(), 16) << "col " << c;
        for (Eigen::Index s = 0; s < line[c].size(); s++)
        {
            EXPECT_FLOAT_EQ(line[c][s], 0.0f);
        }
    }
}

TEST(SpectraLineSizing, ResizeAndZeroWithZeroColumns)
{
    Spectra_Line<double> line;
    line.resize_and_zero(0, 32);

    EXPECT_EQ(line.size(), (size_t)0);
    EXPECT_EQ(line.samples_size(), (size_t)0);
}

TEST(SpectraLineSizing, ResizeAndZeroWithZeroSamples)
{
    Spectra_Line<double> line;
    line.resize_and_zero(4, 0);

    EXPECT_EQ(line.size(), (size_t)4);
    EXPECT_EQ(line.samples_size(), (size_t)0);
    for (size_t c = 0; c < line.size(); c++)
    {
        EXPECT_EQ(line[c].size(), 0);
    }
}

TEST(SpectraLineSizing, ResizeAndZeroIsIdempotent)
{
    Spectra_Line<float> line;
    line.resize_and_zero(3, 8);
    line[1][2] = 55.0f;

    line.resize_and_zero(3, 8);

    EXPECT_EQ(line.size(), (size_t)3);
    EXPECT_EQ(line.samples_size(), (size_t)8);
    EXPECT_FLOAT_EQ(line[1][2], 0.0f) << "resize_and_zero must re-zero existing data";
}

TEST(SpectraLineSizing, ResizeAndZeroShrinksTheRow)
{
    Spectra_Line<float> line;
    line.resize_and_zero(6, 8);
    line.resize_and_zero(2, 8);

    EXPECT_EQ(line.size(), (size_t)2);
    EXPECT_EQ(line.samples_size(), (size_t)8);
}

TEST(SpectraLineSizing, AllocRowSizeGrowsWithDefaultConstructedSpectra)
{
    Spectra_Line<float> line;
    line.resize_and_zero(2, 8);
    line.alloc_row_size(4);

    EXPECT_EQ(line.size(), (size_t)4);
    // The two original spectra keep their channels...
    EXPECT_EQ(line[0].size(), 8);
    EXPECT_EQ(line[1].size(), 8);
    // ...but the appended ones are default constructed, i.e. empty. The row is
    // ragged and samples_size() only reports the first spectrum's length.
    EXPECT_EQ(line[2].size(), 0);
    EXPECT_EQ(line[3].size(), 0);
    EXPECT_EQ(line.samples_size(), (size_t)8);
}

TEST(SpectraLineSizing, AllocRowSizeShrinksAndDropsSpectra)
{
    Spectra_Line<float> line;
    line.resize_and_zero(5, 8);
    line.alloc_row_size(2);

    EXPECT_EQ(line.size(), (size_t)2);
    EXPECT_EQ(line.samples_size(), (size_t)8);
}

TEST(SpectraLineSizing, AllocRowSizeToZeroEmptiesTheLine)
{
    Spectra_Line<float> line;
    line.resize_and_zero(5, 8);
    line.alloc_row_size(0);

    EXPECT_EQ(line.size(), (size_t)0);
    EXPECT_EQ(line.samples_size(), (size_t)0);
}

TEST(SpectraLineSizing, ResizeSamplesRepairsARaggedRow)
{
    Spectra_Line<float> line;
    line.resize_and_zero(2, 8);
    line.alloc_row_size(4);
    ASSERT_EQ(line[3].size(), 0);

    line.resize_samples(8);

    for (size_t c = 0; c < line.size(); c++)
    {
        EXPECT_EQ(line[c].size(), 8) << "col " << c;
    }
}

TEST(SpectraLineSizing, ResizeSamplesZeroesExistingData)
{
    Spectra_Line<double> line;
    line.resize_and_zero(3, 4);
    line[0][0] = 11.0;
    line[2][3] = 22.0;

    line.resize_samples(4);  // same length

    EXPECT_DOUBLE_EQ(line[0][0], 0.0);
    EXPECT_DOUBLE_EQ(line[2][3], 0.0);
}

TEST(SpectraLineSizing, ResizeSamplesChangesChannelCount)
{
    Spectra_Line<double> line;
    line.resize_and_zero(3, 4);
    line.resize_samples(10);

    EXPECT_EQ(line.samples_size(), (size_t)10);
    for (size_t c = 0; c < line.size(); c++)
    {
        ASSERT_EQ(line[c].size(), 10);
        for (Eigen::Index s = 0; s < 10; s++)
        {
            EXPECT_DOUBLE_EQ(line[c][s], 0.0);
        }
    }
}

TEST(SpectraLineSizing, ResizeSamplesOnEmptyLineIsANoOp)
{
    Spectra_Line<float> line;
    line.resize_samples(64);
    EXPECT_EQ(line.size(), (size_t)0);
    EXPECT_EQ(line.samples_size(), (size_t)0);
}

TEST(SpectraLineSizing, ResizeAndZeroDoesNotResetTimingMetadata)
{
    // _alloc_spectra_size() only touches the channel array, so per-spectrum
    // livetime/realtime/counts survive a re-zero.
    Spectra_Line<double> line;
    line.resize_and_zero(2, 4);
    line[0].elapsed_realtime(7.5);
    line[0].input_counts(100.0);

    line.resize_and_zero(2, 4);

    EXPECT_DOUBLE_EQ(line[0].elapsed_realtime(), 7.5);
    EXPECT_DOUBLE_EQ(line[0].input_counts(), 100.0);
}

// ============================================================
// Spectra_Line : indexing
// ============================================================

TEST(SpectraLineIndexing, WritesAreVisibleThroughTheIndexer)
{
    Spectra_Line<float> line;
    line.resize_and_zero(3, 4);

    line[1][2] = 42.0f;
    EXPECT_FLOAT_EQ(line[1][2], 42.0f);
    EXPECT_FLOAT_EQ(line[0][2], 0.0f);
    EXPECT_FLOAT_EQ(line[2][2], 0.0f);
}

TEST(SpectraLineIndexing, IndexerReturnsAReferenceNotACopy)
{
    Spectra_Line<float> line;
    line.resize_and_zero(2, 2);

    Spectra<float>& ref = line[0];
    ref[1] = 9.0f;
    EXPECT_FLOAT_EQ(line[0][1], 9.0f);
    EXPECT_EQ(&ref, &line[0]);
}

TEST(SpectraLineIndexing, ConstIndexerReadsTheSameStorage)
{
    Spectra_Line<double> line;
    line.resize_and_zero(2, 2);
    line[1][0] = 3.5;

    const Spectra_Line<double>& const_line = line;
    EXPECT_DOUBLE_EQ(const_line[1][0], 3.5);
    EXPECT_EQ(&const_line[1], (const Spectra<double>*)&line[1]);
}

TEST(SpectraLineIndexing, AssigningAWholeSpectraReplacesTheColumn)
{
    Spectra_Line<float> line;
    line.resize_and_zero(2, 3);

    Spectra<float> spec(3, 1.0f, 2.0f, 30.0f, 25.0f);
    spec << 1.0f, 2.0f, 3.0f;
    line[1] = spec;

    EXPECT_FLOAT_EQ(line[1][0], 1.0f);
    EXPECT_FLOAT_EQ(line[1][2], 3.0f);
    EXPECT_FLOAT_EQ(line[1].elapsed_realtime(), 2.0f);
    EXPECT_FLOAT_EQ(line[1].input_counts(), 30.0f);
}

// ============================================================
// Spectra_Line : fan-out helpers
// ============================================================

TEST(SpectraLineHelpers, RecalcElapsedLivetimeAppliesToEveryColumn)
{
    Spectra_Line<double> line;
    line.resize_and_zero(3, 2);
    for (size_t c = 0; c < 3; c++)
    {
        line[c].elapsed_livetime(0.0);
        line[c].elapsed_realtime(2.0);
        line[c].input_counts(1000.0);
        line[c].output_counts(500.0);
    }

    line.recalc_elapsed_livetime();

    for (size_t c = 0; c < 3; c++)
    {
        EXPECT_DOUBLE_EQ(line[c].elapsed_livetime(), 1.0) << "col " << c;
    }
}

TEST(SpectraLineHelpers, RecalcElapsedLivetimeOnEmptyLineIsSafe)
{
    Spectra_Line<double> line;
    line.recalc_elapsed_livetime();
    SUCCEED();
}

TEST(SpectraLineHelpers, SetNanToNearZeroAppliesToEveryColumn)
{
    Spectra_Line<float> line;
    line.resize_and_zero(3, 3);
    line[0][0] = std::numeric_limits<float>::quiet_NaN();
    line[1][1] = std::numeric_limits<float>::infinity();
    line[2][2] = -std::numeric_limits<float>::infinity();
    line[2][0] = 5.0f;

    line.set_nan_to_near_zero();

    EXPECT_FLOAT_EQ(line[0][0], (float)default_time_and_io_counts);
    EXPECT_FLOAT_EQ(line[1][1], (float)default_time_and_io_counts);
    EXPECT_FLOAT_EQ(line[2][2], (float)default_time_and_io_counts);
    EXPECT_FLOAT_EQ(line[2][0], 5.0f);
}

TEST(SpectraLineHelpers, SetNanToNearZeroOnEmptyLineIsSafe)
{
    Spectra_Line<float> line;
    line.set_nan_to_near_zero();
    SUCCEED();
}

// ============================================================
// Spectra_Volume : construction and sizing
// ============================================================

TEST(SpectraVolumeSizing, DefaultConstructedIsEmpty)
{
    Spectra_Volume<float> vol;
    EXPECT_EQ(vol.rows(), (size_t)0);
    EXPECT_EQ(vol.cols(), (size_t)0);
    EXPECT_EQ(vol.samples_size(), (size_t)0);
    EXPECT_EQ(vol.rank(), 3);
}

TEST(SpectraVolumeSizing, ResizeAndZeroSetsAllThreeDimensions)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(3, 4, 16);

    EXPECT_EQ(vol.rows(), (size_t)3);
    EXPECT_EQ(vol.cols(), (size_t)4);
    EXPECT_EQ(vol.samples_size(), (size_t)16);

    for (size_t r = 0; r < vol.rows(); r++)
    {
        ASSERT_EQ(vol[r].size(), (size_t)4);
        for (size_t c = 0; c < vol.cols(); c++)
        {
            ASSERT_EQ(vol[r][c].size(), 16);
            for (Eigen::Index s = 0; s < 16; s++)
            {
                EXPECT_FLOAT_EQ(vol[r][c][s], 0.0f);
            }
        }
    }
}

TEST(SpectraVolumeSizing, ZeroRowsLeavesColsAndSamplesAtZero)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(0, 5, 16);

    EXPECT_EQ(vol.rows(), (size_t)0);
    EXPECT_EQ(vol.cols(), (size_t)0);
    EXPECT_EQ(vol.samples_size(), (size_t)0);
}

TEST(SpectraVolumeSizing, ZeroColsLeavesSamplesAtZero)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(4, 0, 16);

    EXPECT_EQ(vol.rows(), (size_t)4);
    EXPECT_EQ(vol.cols(), (size_t)0);
    EXPECT_EQ(vol.samples_size(), (size_t)0);
}

TEST(SpectraVolumeSizing, ZeroSamplesKeepsRowsAndCols)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 3, 0);

    EXPECT_EQ(vol.rows(), (size_t)2);
    EXPECT_EQ(vol.cols(), (size_t)3);
    EXPECT_EQ(vol.samples_size(), (size_t)0);
}

TEST(SpectraVolumeSizing, AllZeroDimensionsIsSafe)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(0, 0, 0);

    EXPECT_EQ(vol.rows(), (size_t)0);
    EXPECT_EQ(vol.cols(), (size_t)0);
    EXPECT_EQ(vol.samples_size(), (size_t)0);
    EXPECT_EQ(vol.integrate().size(), 0);
}

TEST(SpectraVolumeSizing, ResizeAndZeroShrinksRowsAndCols)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(6, 7, 8);
    vol.resize_and_zero(2, 3, 8);

    EXPECT_EQ(vol.rows(), (size_t)2);
    EXPECT_EQ(vol.cols(), (size_t)3);
    EXPECT_EQ(vol.samples_size(), (size_t)8);
}

TEST(SpectraVolumeSizing, ResizeAndZeroGrowsAndZeroesEverything)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(1, 1, 4);
    vol[0][0].setConstant(9.0f);

    vol.resize_and_zero(3, 2, 4);

    EXPECT_EQ(vol.rows(), (size_t)3);
    EXPECT_EQ(vol.cols(), (size_t)2);
    for (size_t r = 0; r < vol.rows(); r++)
    {
        for (size_t c = 0; c < vol.cols(); c++)
        {
            ASSERT_EQ(vol[r][c].size(), 4);
            EXPECT_FLOAT_EQ(vol[r][c][0], 0.0f) << r << "," << c;
        }
    }
}

TEST(SpectraVolumeSizing, ResizeSamplesChangesEveryChannelCount)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 3, 4);
    vol[0][0][1] = 5.0;

    vol.resize_samples(9);

    EXPECT_EQ(vol.samples_size(), (size_t)9);
    for (size_t r = 0; r < vol.rows(); r++)
    {
        for (size_t c = 0; c < vol.cols(); c++)
        {
            ASSERT_EQ(vol[r][c].size(), 9) << r << "," << c;
            EXPECT_DOUBLE_EQ(vol[r][c][1], 0.0);
        }
    }
}

TEST(SpectraVolumeSizing, ResizeSamplesOnEmptyVolumeIsANoOp)
{
    Spectra_Volume<double> vol;
    vol.resize_samples(64);
    EXPECT_EQ(vol.rows(), (size_t)0);
    EXPECT_EQ(vol.samples_size(), (size_t)0);
}

// ============================================================
// Spectra_Volume : indexing
// ============================================================

TEST(SpectraVolumeIndexing, WritesAreVisibleThroughTheIndexer)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 3, 4);
    fill_volume<float>(vol);

    EXPECT_FLOAT_EQ(vol[0][0][0], 1.0f);
    EXPECT_FLOAT_EQ(vol[0][2][3], 3.0f);
    EXPECT_FLOAT_EQ(vol[1][0][0], 11.0f);
    EXPECT_FLOAT_EQ(vol[1][2][1], 13.0f);
}

TEST(SpectraVolumeIndexing, IndexerReturnsAReferenceToTheLine)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 2, 2);

    Spectra_Line<float>& line = vol[1];
    line[0][0] = 77.0f;
    EXPECT_FLOAT_EQ(vol[1][0][0], 77.0f);
    EXPECT_EQ(&line, &vol[1]);
}

TEST(SpectraVolumeIndexing, ConstIndexerReadsTheSameStorage)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    vol[0][1][1] = 4.25;

    const Spectra_Volume<double>& const_vol = vol;
    EXPECT_DOUBLE_EQ(const_vol[0][1][1], 4.25);
}

// ============================================================
// Spectra_Volume : fan-out helpers
// ============================================================

TEST(SpectraVolumeHelpers, RecalcElapsedLivetimeAppliesToEveryPixel)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 2; c++)
        {
            vol[r][c].elapsed_livetime(0.0);
            vol[r][c].elapsed_realtime(4.0);
            vol[r][c].input_counts(400.0);
            vol[r][c].output_counts(100.0);
        }
    }

    vol.recalc_elapsed_livetime();

    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 2; c++)
        {
            EXPECT_DOUBLE_EQ(vol[r][c].elapsed_livetime(), 1.0) << r << "," << c;
        }
    }
}

TEST(SpectraVolumeHelpers, RecalcElapsedLivetimeOnEmptyVolumeIsSafe)
{
    Spectra_Volume<double> vol;
    vol.recalc_elapsed_livetime();
    SUCCEED();
}

TEST(SpectraVolumeHelpers, SetNanToNearZeroAppliesToEveryPixel)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 2, 3);
    vol[0][0][0] = std::numeric_limits<float>::quiet_NaN();
    vol[1][1][2] = std::numeric_limits<float>::infinity();
    vol[1][0][1] = 6.0f;

    vol.set_nan_to_near_zero();

    EXPECT_FLOAT_EQ(vol[0][0][0], (float)default_time_and_io_counts);
    EXPECT_FLOAT_EQ(vol[1][1][2], (float)default_time_and_io_counts);
    EXPECT_FLOAT_EQ(vol[1][0][1], 6.0f);
}

TEST(SpectraVolumeHelpers, SetNanToNearZeroOnEmptyVolumeIsSafe)
{
    Spectra_Volume<float> vol;
    vol.set_nan_to_near_zero();
    SUCCEED();
}

// ============================================================
// Spectra_Volume : integrate
// ============================================================

TEST(SpectraVolumeIntegrate, SumsEveryChannelOfEveryPixel)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 3, 4);
    fill_volume<double>(vol);
    // values are 1,2,3 (row 0) and 11,12,13 (row 1), constant across channels
    const double expected = 1 + 2 + 3 + 11 + 12 + 13;

    Spectra<double> integrated = vol.integrate();

    ASSERT_EQ(integrated.size(), 4);
    for (Eigen::Index s = 0; s < 4; s++)
    {
        EXPECT_DOUBLE_EQ(integrated[s], expected) << "channel " << s;
    }
}

TEST(SpectraVolumeIntegrate, AccumulatesTimingAndCounts)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 2; c++)
        {
            vol[r][c].elapsed_livetime(0.5);
            vol[r][c].elapsed_realtime(1.0);
            vol[r][c].input_counts(200.0);
            vol[r][c].output_counts(100.0);
        }
    }

    Spectra<double> integrated = vol.integrate();

    EXPECT_DOUBLE_EQ(integrated.elapsed_realtime(), 4.0);
    EXPECT_DOUBLE_EQ(integrated.input_counts(), 800.0);
    EXPECT_DOUBLE_EQ(integrated.output_counts(), 400.0);
    // integrate() ends with recalc_elapsed_livetime(), so the summed livetime
    // (2.0) is replaced by realtime * out / in = 4.0 * 400 / 800 = 2.0.
    EXPECT_DOUBLE_EQ(integrated.elapsed_livetime(), 2.0);
}

TEST(SpectraVolumeIntegrate, ZeroCountsMakeLivetimeFallBackToRealtime)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 2; c++)
        {
            vol[r][c].elapsed_realtime(3.0);
            vol[r][c].input_counts(0.0);
            vol[r][c].output_counts(0.0);
        }
    }

    Spectra<double> integrated = vol.integrate();

    EXPECT_DOUBLE_EQ(integrated.elapsed_realtime(), 12.0);
    EXPECT_DOUBLE_EQ(integrated.elapsed_livetime(), 12.0);
}

TEST(SpectraVolumeIntegrate, SinglePixelVolumeReproducesThatPixel)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(1, 1, 3);
    vol[0][0] << 1.0f, 2.0f, 3.0f;

    Spectra<float> integrated = vol.integrate();

    ASSERT_EQ(integrated.size(), 3);
    EXPECT_FLOAT_EQ(integrated[0], 1.0f);
    EXPECT_FLOAT_EQ(integrated[1], 2.0f);
    EXPECT_FLOAT_EQ(integrated[2], 3.0f);
}

TEST(SpectraVolumeIntegrate, EmptyVolumeReturnsAnEmptySpectra)
{
    Spectra_Volume<float> vol;
    EXPECT_EQ(vol.integrate().size(), 0);
}

TEST(SpectraVolumeIntegrate, ZeroSampleVolumeReturnsAnEmptySpectra)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 2, 0);
    EXPECT_EQ(vol.integrate().size(), 0);
}

TEST(SpectraVolumeIntegrate, DoesNotModifyTheVolume)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    fill_volume<double>(vol);

    vol.integrate();

    EXPECT_DOUBLE_EQ(vol[0][0][0], 1.0);
    EXPECT_DOUBLE_EQ(vol[1][1][1], 12.0);
}

// ============================================================
// Spectra_Volume : integrate_polar
// ============================================================

TEST(SpectraVolumeIntegratePolar, EvenRowsGoLeftOddRowsGoRight)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(4, 2, 3);
    fill_volume<double>(vol);
    // row 0: 1,2   row 1: 11,12   row 2: 21,22   row 3: 31,32

    Spectra<double> lhs(3);
    Spectra<double> rhs(3);

    ASSERT_TRUE(vol.integrate_polar(lhs, rhs));

    ASSERT_EQ(lhs.size(), 3);
    ASSERT_EQ(rhs.size(), 3);
    for (Eigen::Index s = 0; s < 3; s++)
    {
        EXPECT_DOUBLE_EQ(lhs[s], 1 + 2 + 21 + 22) << "lhs channel " << s;
        EXPECT_DOUBLE_EQ(rhs[s], 11 + 12 + 31 + 32) << "rhs channel " << s;
    }
}

TEST(SpectraVolumeIntegratePolar, SplitsTimingAndCountsBetweenTheTwoHalves)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 2; c++)
        {
            vol[r][c].elapsed_realtime((double)(r + 1));
            vol[r][c].input_counts(100.0 * (double)(r + 1));
            vol[r][c].output_counts(50.0 * (double)(r + 1));
        }
    }

    Spectra<double> lhs(2);
    Spectra<double> rhs(2);
    ASSERT_TRUE(vol.integrate_polar(lhs, rhs));

    // row 0 -> lhs : 2 pixels of realtime 1, in 100, out 50
    EXPECT_DOUBLE_EQ(lhs.elapsed_realtime(), 2.0);
    EXPECT_DOUBLE_EQ(lhs.input_counts(), 200.0);
    EXPECT_DOUBLE_EQ(lhs.output_counts(), 100.0);
    EXPECT_DOUBLE_EQ(lhs.elapsed_livetime(), 1.0);  // 2 * 100 / 200

    // row 1 -> rhs : 2 pixels of realtime 2, in 200, out 100
    EXPECT_DOUBLE_EQ(rhs.elapsed_realtime(), 4.0);
    EXPECT_DOUBLE_EQ(rhs.input_counts(), 400.0);
    EXPECT_DOUBLE_EQ(rhs.output_counts(), 200.0);
    EXPECT_DOUBLE_EQ(rhs.elapsed_livetime(), 2.0);
}

TEST(SpectraVolumeIntegratePolar, SingleRowLeavesTheRightHalfEmpty)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(1, 2, 2);
    fill_volume<double>(vol);

    Spectra<double> lhs(2);
    Spectra<double> rhs(2);
    ASSERT_TRUE(vol.integrate_polar(lhs, rhs));

    for (Eigen::Index s = 0; s < 2; s++)
    {
        EXPECT_DOUBLE_EQ(lhs[s], 1 + 2);
        EXPECT_DOUBLE_EQ(rhs[s], 0.0);
    }
    EXPECT_DOUBLE_EQ(rhs.input_counts(), 0.0);
}

TEST(SpectraVolumeIntegratePolar, EmptyVolumeReturnsFalse)
{
    Spectra_Volume<float> vol;
    Spectra<float> lhs;
    Spectra<float> rhs;
    EXPECT_FALSE(vol.integrate_polar(lhs, rhs));
}

TEST(SpectraVolumeIntegratePolar, ZeroColumnVolumeReturnsFalse)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(3, 0, 8);
    Spectra<float> lhs;
    Spectra<float> rhs;
    EXPECT_FALSE(vol.integrate_polar(lhs, rhs));
}

TEST(SpectraVolumeIntegratePolar, ZeroRowVolumeLeavesOutputsUntouched)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(0, 4, 8);

    Spectra<float> lhs(2);
    lhs << 5.0f, 6.0f;
    Spectra<float> rhs(2);
    rhs << 7.0f, 8.0f;

    EXPECT_FALSE(vol.integrate_polar(lhs, rhs));
    EXPECT_FLOAT_EQ(lhs[0], 5.0f);
    EXPECT_FLOAT_EQ(rhs[1], 8.0f);
}

// REGRESSION (fixed in src/data_struct/spectra_volume.cpp): integrate_polar()
// used to call lhs.resize(n) / rhs.resize(n) and then accumulate with
// `lhs += ...`. Eigen's resize() reallocates *uninitialized* storage whenever
// the length changes, so a caller passing a Spectra whose size differed from
// the volume's sample count (e.g. a default-constructed one, which is what
// `Spectra<T> lhs;` gives you) started the sums from garbage - typically the
// huge values such as -3.2e+38 that showed up in downstream maps.
// Both calls are now setZero(n), so the outputs are always zeroed first.
TEST(SpectraVolumeIntegratePolar, DefaultConstructedOutputsAreZeroedFirst)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 1, 3);
    vol[0][0].setConstant(1.0);
    vol[1][0].setConstant(2.0);

    Spectra<double> lhs;  // size 0 -> resize() used to hand back uninitialized memory
    Spectra<double> rhs;
    ASSERT_TRUE(vol.integrate_polar(lhs, rhs));

    for (Eigen::Index s = 0; s < 3; s++)
    {
        EXPECT_DOUBLE_EQ(lhs[s], 1.0);
        EXPECT_DOUBLE_EQ(rhs[s], 2.0);
    }
}

// Same root cause, observable without touching uninitialized memory: before the
// fix, resize() left a same-sized buffer untouched, so a second call accumulated
// on top of the first instead of replacing it (1.0 became 2.0, 2.0 became 4.0).
TEST(SpectraVolumeIntegratePolar, RepeatedCallsDoNotAccumulate)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 1, 2);
    vol[0][0].setConstant(1.0);
    vol[1][0].setConstant(2.0);

    Spectra<double> lhs(2);
    Spectra<double> rhs(2);
    ASSERT_TRUE(vol.integrate_polar(lhs, rhs));
    ASSERT_TRUE(vol.integrate_polar(lhs, rhs));

    EXPECT_DOUBLE_EQ(lhs[0], 1.0);
    EXPECT_DOUBLE_EQ(rhs[0], 2.0);
}

// ============================================================
// Spectra_Volume : generate_scaler_maps
// ============================================================

TEST(SpectraVolumeScalerMaps, CreatesTheFiveExpectedMapsWithTheVolumeDimensions)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(3, 4, 2);

    Scan_Info<float> scan_info;
    vol.generate_scaler_maps(scan_info);

    for (const std::string& name : {STR_ELT, STR_ERT, STR_ICR, STR_OCR, STR_DEAD_TIME})
    {
        ASSERT_TRUE(scan_info.scaler_maps.contains(name)) << name << " missing";
        ASSERT_NE(scan_info.scaler_maps[name], nullptr);
        EXPECT_EQ(scan_info.scaler_maps[name]->values.rows(), 3) << name;
        EXPECT_EQ(scan_info.scaler_maps[name]->values.cols(), 4) << name;
        EXPECT_EQ(scan_info.scaler_maps[name]->name, name);
        EXPECT_FALSE(scan_info.scaler_maps[name]->time_normalized) << name;
    }
    EXPECT_EQ(scan_info.scaler_maps[STR_ELT]->unit, "seconds");
    EXPECT_EQ(scan_info.scaler_maps[STR_ERT]->unit, "seconds");
    EXPECT_EQ(scan_info.scaler_maps[STR_ICR]->unit, "cts/s");
    EXPECT_EQ(scan_info.scaler_maps[STR_OCR]->unit, "cts/s");
    EXPECT_EQ(scan_info.scaler_maps[STR_DEAD_TIME]->unit, "%");
}

TEST(SpectraVolumeScalerMaps, CopiesPerPixelTimingAndComputesDeadTime)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 2; c++)
        {
            const double k = (double)(r * 2 + c + 1);
            vol[r][c].elapsed_livetime(k);
            vol[r][c].elapsed_realtime(k * 2.0);
            vol[r][c].input_counts(1000.0);
            vol[r][c].output_counts(750.0);
        }
    }

    Scan_Info<double> scan_info;
    vol.generate_scaler_maps(scan_info);

    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 2; c++)
        {
            const double k = (double)(r * 2 + c + 1);
            EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_ELT]->values(r, c), k);
            EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_ERT]->values(r, c), k * 2.0);
            EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_ICR]->values(r, c), 1000.0);
            EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_OCR]->values(r, c), 750.0);
            // (1 - 750/1000) * 100
            EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_DEAD_TIME]->values(r, c), 25.0);
        }
    }
}

TEST(SpectraVolumeScalerMaps, ZeroInputCountsProduceNanDeadTime)
{
    // The default Spectra has input_counts == 0, so dead time is 0/0 -> NaN.
    // Documented here because downstream code has to cope with it.
    Spectra_Volume<double> vol;
    vol.resize_and_zero(1, 1, 2);

    Scan_Info<double> scan_info;
    vol.generate_scaler_maps(scan_info);

    EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_ICR]->values(0, 0), 0.0);
    EXPECT_TRUE(std::isnan(scan_info.scaler_maps[STR_DEAD_TIME]->values(0, 0)));
}

TEST(SpectraVolumeScalerMaps, EmptyVolumeStillCreatesEmptyMaps)
{
    Spectra_Volume<float> vol;

    Scan_Info<float> scan_info;
    vol.generate_scaler_maps(scan_info);

    ASSERT_TRUE(scan_info.scaler_maps.contains(STR_ELT));
    EXPECT_EQ(scan_info.scaler_maps[STR_ELT]->values.rows(), 0);
    EXPECT_EQ(scan_info.scaler_maps[STR_ELT]->values.cols(), 0);
}

TEST(SpectraVolumeScalerMaps, ZeroColumnVolumeWritesNothing)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(3, 0, 4);

    Scan_Info<float> scan_info;
    vol.generate_scaler_maps(scan_info);

    ASSERT_TRUE(scan_info.scaler_maps.contains(STR_ERT));
    EXPECT_EQ(scan_info.scaler_maps[STR_ERT]->values.rows(), 3);
    EXPECT_EQ(scan_info.scaler_maps[STR_ERT]->values.cols(), 0);
}

TEST(SpectraVolumeScalerMaps, DoesNotDisturbUnrelatedScalerMaps)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(1, 1, 2);

    Scan_Info<float> scan_info;
    scan_info.initialize_scaler_map_with_dims("US_IC", 1, 1, false, "cts");
    scan_info.scaler_maps["US_IC"]->values(0, 0) = 12.0f;

    vol.generate_scaler_maps(scan_info);

    ASSERT_TRUE(scan_info.scaler_maps.contains("US_IC"));
    EXPECT_FLOAT_EQ(scan_info.scaler_maps["US_IC"]->values(0, 0), 12.0f);
    EXPECT_EQ(scan_info.scaler_maps.size(), (size_t)6);
}

TEST(SpectraVolumeScalerMaps, DoesNotReplaceAnExistingMapOfTheSameSize)
{
    // initialize_scaler_map_with_dims() uses try_emplace, so an ELT map that is
    // already present is reused rather than recreated. With matching dims that
    // is harmless and the values are simply overwritten.
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 2, 2);
    vol[0][0].elapsed_livetime(5.0);

    Scan_Info<double> scan_info;
    scan_info.initialize_scaler_map_with_dims(STR_ELT, 2, 2, true, "custom-unit");
    auto preexisting = scan_info.scaler_maps[STR_ELT];

    vol.generate_scaler_maps(scan_info);

    EXPECT_EQ(scan_info.scaler_maps[STR_ELT], preexisting) << "map object must be reused";
    EXPECT_EQ(scan_info.scaler_maps[STR_ELT]->unit, "custom-unit");
    EXPECT_TRUE(scan_info.scaler_maps[STR_ELT]->time_normalized);
    EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_ELT]->values(0, 0), 5.0);
}

// REGRESSION (fixed in Spectra_Volume::generate_scaler_maps,
// src/data_struct/spectra_volume.cpp): Scan_Info::initialize_scaler_map_with_dims()
// is a try_emplace, so when one of ELT / ERT / ICR / OCR / Dead_Time already
// existed with *different* dimensions it was kept at its old size.
// generate_scaler_maps() then wrote values(i, j) for every pixel of the volume
// with no bounds check (NDEBUG is defined in RelWithDebInfo, so Eigen's
// assertions are compiled out), running off the end of the smaller array and
// scribbling over neighbouring heap - one plausible source of the -3.2e+38
// garbage that showed up in saved maps.
//
// initialize_scaler_map_with_dims() is deliberately still first-one-wins (other
// callers rely on that, see ScanInfo.InitializeScalerMapDoesNotOverwriteAnExistingOne).
// The fix is in generate_scaler_maps(), which owns and fully rewrites these five
// maps and so resizes any of them whose dimensions do not match the volume.
TEST(SpectraVolumeScalerMaps, ExistingUndersizedMapIsResizedToTheVolume)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(8, 8, 2);
    for (size_t r = 0; r < 8; r++)
    {
        for (size_t c = 0; c < 8; c++)
        {
            vol[r][c].elapsed_livetime((double)(r * 8 + c));
        }
    }

    Scan_Info<double> scan_info;
    // A 1x1 ELT map left over from an earlier step.
    scan_info.initialize_scaler_map_with_dims(STR_ELT, 1, 1, false, "seconds");
    auto preexisting = scan_info.scaler_maps[STR_ELT];

    vol.generate_scaler_maps(scan_info);

    // The map object is reused (first-one-wins) but grown to match the volume...
    EXPECT_EQ(scan_info.scaler_maps[STR_ELT], preexisting) << "map object must be reused";
    ASSERT_EQ(scan_info.scaler_maps[STR_ELT]->values.rows(), 8);
    ASSERT_EQ(scan_info.scaler_maps[STR_ELT]->values.cols(), 8);
    // ...and every pixel is written, not just the one that used to fit.
    for (Eigen::Index r = 0; r < 8; r++)
    {
        for (Eigen::Index c = 0; c < 8; c++)
        {
            EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_ELT]->values(r, c), (double)(r * 8 + c))
                << r << "," << c;
        }
    }
    // The four maps created fresh here are sized to the volume as usual.
    for (const std::string& name : {STR_ERT, STR_ICR, STR_OCR, STR_DEAD_TIME})
    {
        ASSERT_TRUE(scan_info.scaler_maps.contains(name)) << name;
        EXPECT_EQ(scan_info.scaler_maps[name]->values.rows(), 8) << name;
        EXPECT_EQ(scan_info.scaler_maps[name]->values.cols(), 8) << name;
    }
}

TEST(SpectraVolumeScalerMaps, ExistingOversizedMapIsShrunkToTheVolume)
{
    // The mirror image of the case above: a map left over from a *larger* scan
    // must not keep stale pixels past the end of this volume.
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 3, 2);
    for (size_t r = 0; r < 2; r++)
    {
        for (size_t c = 0; c < 3; c++)
        {
            vol[r][c].elapsed_realtime((double)(r * 3 + c + 1));
        }
    }

    Scan_Info<double> scan_info;
    scan_info.initialize_scaler_map_with_dims(STR_ERT, 9, 9, false, "seconds");
    scan_info.scaler_maps[STR_ERT]->values.setConstant(-1.0);

    vol.generate_scaler_maps(scan_info);

    ASSERT_EQ(scan_info.scaler_maps[STR_ERT]->values.rows(), 2);
    ASSERT_EQ(scan_info.scaler_maps[STR_ERT]->values.cols(), 3);
    for (Eigen::Index r = 0; r < 2; r++)
    {
        for (Eigen::Index c = 0; c < 3; c++)
        {
            EXPECT_DOUBLE_EQ(scan_info.scaler_maps[STR_ERT]->values(r, c), (double)(r * 3 + c + 1))
                << r << "," << c;
        }
    }
}

// ============================================================
// Spectra_Volume : correct_snake_scan
// ============================================================

namespace
{

// Build a volume whose pixel (r, c) is a one-channel spectrum holding a unique
// marker value, together with a Scan_Info whose x_axis matches `x_values`.
template<typename T>
void make_snake_fixture(Spectra_Volume<T>& vol,
                        Scan_Info<T>& scan_info,
                        size_t rows,
                        size_t cols,
                        const std::vector<std::vector<T>>& x_values)
{
    vol.resize_and_zero(rows, cols, 1);
    scan_info.meta_info.x_axis.setZero((Eigen::Index)rows, (Eigen::Index)cols);
    scan_info.meta_info.y_axis.setZero((Eigen::Index)rows, 1);

    for (size_t r = 0; r < rows; r++)
    {
        for (size_t c = 0; c < cols; c++)
        {
            vol[r][c][0] = (T)(r * 100 + c);
            vol[r][c].elapsed_realtime((T)(r * 100 + c));
            scan_info.meta_info.x_axis((Eigen::Index)r, (Eigen::Index)c) = x_values[r][c];
        }
    }
}

} // namespace

TEST(SpectraVolumeSnakeScan, ReversesARowWhoseXAxisRunsBackwards)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    // row 0 forward, row 1 reversed (a classic fly-scan snake)
    make_snake_fixture<float>(vol, scan_info, 2, 3, {{0.0f, 1.0f, 2.0f},
                                                     {2.0f, 1.0f, 0.0f}});

    vol.correct_snake_scan(scan_info);

    // row 0 untouched
    EXPECT_FLOAT_EQ(vol[0][0][0], 0.0f);
    EXPECT_FLOAT_EQ(vol[0][1][0], 1.0f);
    EXPECT_FLOAT_EQ(vol[0][2][0], 2.0f);
    // row 1 reversed: 100,101,102 -> 102,101,100
    EXPECT_FLOAT_EQ(vol[1][0][0], 102.0f);
    EXPECT_FLOAT_EQ(vol[1][1][0], 101.0f);
    EXPECT_FLOAT_EQ(vol[1][2][0], 100.0f);
    // and the x axis is put back in ascending order
    EXPECT_FLOAT_EQ(scan_info.meta_info.x_axis(1, 0), 0.0f);
    EXPECT_FLOAT_EQ(scan_info.meta_info.x_axis(1, 1), 1.0f);
    EXPECT_FLOAT_EQ(scan_info.meta_info.x_axis(1, 2), 2.0f);
}

TEST(SpectraVolumeSnakeScan, SwapsTheWholeSpectraIncludingTiming)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 2, 3, {{0.0f, 1.0f, 2.0f},
                                                     {2.0f, 1.0f, 0.0f}});

    vol.correct_snake_scan(scan_info);

    EXPECT_FLOAT_EQ(vol[1][0].elapsed_realtime(), 102.0f);
    EXPECT_FLOAT_EQ(vol[1][2].elapsed_realtime(), 100.0f);
}

TEST(SpectraVolumeSnakeScan, LeavesAMonotonicScanAlone)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 3, 3, {{0.0f, 1.0f, 2.0f},
                                                     {0.0f, 1.0f, 2.0f},
                                                     {0.0f, 1.0f, 2.0f}});

    vol.correct_snake_scan(scan_info);

    for (size_t r = 0; r < 3; r++)
    {
        for (size_t c = 0; c < 3; c++)
        {
            EXPECT_FLOAT_EQ(vol[r][c][0], (float)(r * 100 + c)) << r << "," << c;
            EXPECT_FLOAT_EQ(scan_info.meta_info.x_axis((Eigen::Index)r, (Eigen::Index)c), (float)c);
        }
    }
}

TEST(SpectraVolumeSnakeScan, HandlesAlternatingRows)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 4, 3, {{0.0f, 1.0f, 2.0f},
                                                     {2.0f, 1.0f, 0.0f},
                                                     {0.0f, 1.0f, 2.0f},
                                                     {2.0f, 1.0f, 0.0f}});

    vol.correct_snake_scan(scan_info);

    EXPECT_FLOAT_EQ(vol[0][0][0], 0.0f);
    EXPECT_FLOAT_EQ(vol[1][0][0], 102.0f);
    EXPECT_FLOAT_EQ(vol[2][0][0], 200.0f);
    EXPECT_FLOAT_EQ(vol[3][0][0], 302.0f);
    for (Eigen::Index r = 0; r < 4; r++)
    {
        EXPECT_FLOAT_EQ(scan_info.meta_info.x_axis(r, 0), 0.0f) << "row " << r;
        EXPECT_FLOAT_EQ(scan_info.meta_info.x_axis(r, 2), 2.0f) << "row " << r;
    }
}

TEST(SpectraVolumeSnakeScan, EvenColumnCountReversesEveryPair)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 2, 4, {{0.0f, 1.0f, 2.0f, 3.0f},
                                                     {3.0f, 2.0f, 1.0f, 0.0f}});

    vol.correct_snake_scan(scan_info);

    EXPECT_FLOAT_EQ(vol[1][0][0], 103.0f);
    EXPECT_FLOAT_EQ(vol[1][1][0], 102.0f);
    EXPECT_FLOAT_EQ(vol[1][2][0], 101.0f);
    EXPECT_FLOAT_EQ(vol[1][3][0], 100.0f);
}

TEST(SpectraVolumeSnakeScan, OddColumnCountKeepsTheMiddlePixelInPlace)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 2, 5, {{0.0f, 1.0f, 2.0f, 3.0f, 4.0f},
                                                     {4.0f, 3.0f, 2.0f, 1.0f, 0.0f}});

    vol.correct_snake_scan(scan_info);

    EXPECT_FLOAT_EQ(vol[1][0][0], 104.0f);
    EXPECT_FLOAT_EQ(vol[1][2][0], 102.0f);  // middle stays
    EXPECT_FLOAT_EQ(vol[1][4][0], 100.0f);
}

TEST(SpectraVolumeSnakeScan, SingleRowScanIsUnchanged)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 1, 3, {{0.0f, 1.0f, 2.0f}});

    vol.correct_snake_scan(scan_info);

    EXPECT_FLOAT_EQ(vol[0][0][0], 0.0f);
    EXPECT_FLOAT_EQ(vol[0][2][0], 2.0f);
}

TEST(SpectraVolumeSnakeScan, SingleColumnScanIsUnchanged)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 3, 1, {{0.0f}, {0.0f}, {0.0f}});

    vol.correct_snake_scan(scan_info);

    for (size_t r = 0; r < 3; r++)
    {
        EXPECT_FLOAT_EQ(vol[r][0][0], (float)(r * 100));
    }
}

TEST(SpectraVolumeSnakeScan, EmptyScanInfoIsSafe)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;  // zero-sized x_axis / y_axis
    vol.correct_snake_scan(scan_info);
    SUCCEED();
}

TEST(SpectraVolumeSnakeScan, IsIdempotentOnAnAlreadyCorrectedScan)
{
    Spectra_Volume<float> vol;
    Scan_Info<float> scan_info;
    make_snake_fixture<float>(vol, scan_info, 2, 3, {{0.0f, 1.0f, 2.0f},
                                                     {2.0f, 1.0f, 0.0f}});

    vol.correct_snake_scan(scan_info);
    vol.correct_snake_scan(scan_info);

    // A second pass sees a monotonic x_axis and must not undo the first.
    EXPECT_FLOAT_EQ(vol[1][0][0], 102.0f);
    EXPECT_FLOAT_EQ(vol[1][2][0], 100.0f);
}

// ============================================================
// Ragged volumes
// ============================================================

TEST(SpectraVolumeRagged, SamplesSizeOnlyReportsTheFirstSpectrum)
{
    // alloc_row_size()/resize() can leave a volume where spectra differ in
    // length. samples_size() still answers with _data_vol[0][0].size(), which is
    // exactly the assumption that makes HDF5_IO::save_spectra_volume read past
    // the end of the shorter spectra. Nothing here is out of bounds - the test
    // just pins down the misleading answer.
    Spectra_Volume<float> vol;
    vol.resize_and_zero(2, 2, 16);
    vol[1][1].resize(4);

    EXPECT_EQ(vol.samples_size(), (size_t)16);
    EXPECT_EQ(vol[1][1].size(), 4);
}

TEST(SpectraVolumeRagged, ColsOnlyReportsTheFirstRow)
{
    Spectra_Volume<float> vol;
    vol.resize_and_zero(3, 5, 2);
    vol[2].alloc_row_size(1);

    EXPECT_EQ(vol.rows(), (size_t)3);
    EXPECT_EQ(vol.cols(), (size_t)5);   // but row 2 only has 1 column
    EXPECT_EQ(vol[2].size(), (size_t)1);
}

// REGRESSION (fixed in src/data_struct/spectra_volume.cpp): integrate() and
// integrate_polar() used to bound their inner loop with `_data_vol[0].size()` -
// the first row's column count - and then index `_data_vol[i][j]` for every row.
// A volume whose rows have different lengths (reachable through the public
// `volume[r].alloc_row_size(n)`) therefore read past the end of the shorter
// std::vector. Both now bound the inner loop with `_data_vol[i].size()`.
TEST(SpectraVolumeRagged, IntegrateOnlySumsTheColumnsEachRowActuallyHas)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 4, 2);
    fill_volume<double>(vol);
    vol[1].alloc_row_size(1);  // row 1 now has 1 column, row 0 still has 4

    Spectra<double> integrated = vol.integrate();

    ASSERT_EQ(integrated.size(), 2);
    EXPECT_DOUBLE_EQ(integrated[0], 1 + 2 + 3 + 4 + 11);
    EXPECT_DOUBLE_EQ(integrated[1], 1 + 2 + 3 + 4 + 11);
}

TEST(SpectraVolumeRagged, IntegratePolarOnlySumsTheColumnsEachRowActuallyHas)
{
    Spectra_Volume<double> vol;
    vol.resize_and_zero(2, 4, 2);
    fill_volume<double>(vol);
    vol[1].alloc_row_size(1);  // row 1 -> rhs, and only has 1 column

    Spectra<double> lhs(2);
    Spectra<double> rhs(2);
    ASSERT_TRUE(vol.integrate_polar(lhs, rhs));

    EXPECT_DOUBLE_EQ(lhs[0], 1 + 2 + 3 + 4);
    EXPECT_DOUBLE_EQ(rhs[0], 11);
}
