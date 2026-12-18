#include <gtest/gtest.h>

#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <type_traits>
#include <vector>

#include "data_struct/analysis_job.h"
#include "data_struct/spectra.h"
#include "data_struct/stream_block.h"
#include "workflow/distributor.h"
#include "workflow/sink.h"
#include "workflow/source.h"
#include "workflow/xrf/detector_sum_spectra_source.h"
#include "workflow/xrf/integrated_spectra_source.h"
#include "workflow/xrf/spectra_file_source.h"
#include "workflow/xrf/spectra_net_source.h"
#include "workflow/xrf/spectra_net_streamer.h"
#include "workflow/xrf/spectra_stream_saver.h"

namespace
{

using Real = float;
using Spectra = data_struct::Spectra<Real>;
using StreamBlock = data_struct::Stream_Block<Real>;
using BlockPtr = data_struct::Stream_Block_Ptr<Real>;
using AnalysisJob = data_struct::Analysis_Job<Real>;

using workflow::Distributor;
using workflow::Sink;
using workflow::xrf::Detector_Sum_Spectra_Source;
using workflow::xrf::Integrated_Spectra_Source;
using workflow::xrf::Spectra_File_Source;
using workflow::xrf::Spectra_Net_Source;
using workflow::xrf::Spectra_Net_Streamer;
using workflow::xrf::Spectra_Stream_Saver;

// Sink::wait_and_stop() polls on a 400 ms timer; every wait here is bounded so
// a stuck pipeline fails the test instead of hanging the binary.
constexpr auto kWaitLimit = std::chrono::seconds(20);

// The real APS detectors deliver 2048 channel spectra, which is also the size
// Detector_Sum_Spectra_Source preallocates. Spectra::add() is a no-op unless
// the sizes match exactly, so the sum tests use this size deliberately.
constexpr size_t kSpectraSize = 2048;

/// Builds a spectrum whose first three channels carry recognisable values.
Spectra* make_spectra(Real base, size_t size = kSpectraSize)
{
    Spectra* spectra = new Spectra(size);
    spectra->setZero();
    (*spectra)[0] = base;
    (*spectra)[1] = base + 1;
    (*spectra)[2] = base + 2;
    return spectra;
}

/// Collects stream blocks handed to a sink. Blocks are kept alive so a test can
/// inspect them; they free their own spectra when the collector is destroyed.
class Block_Collector
{
public:
    void add(BlockPtr block)
    {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            _blocks.push_back(std::move(block));
        }
        _cv.notify_all();
    }

    size_t size()
    {
        std::lock_guard<std::mutex> lock(_mutex);
        return _blocks.size();
    }

    BlockPtr at(size_t index)
    {
        std::lock_guard<std::mutex> lock(_mutex);
        return _blocks.at(index);
    }

    void clear()
    {
        std::lock_guard<std::mutex> lock(_mutex);
        _blocks.clear();
    }

    bool wait_for_size(size_t target)
    {
        std::unique_lock<std::mutex> lock(_mutex);
        return _cv.wait_for(lock, kWaitLimit, [this, target] { return _blocks.size() >= target; });
    }

    std::function<void (BlockPtr)> callback()
    {
        return [this](BlockPtr block) { this->add(std::move(block)); };
    }

private:
    std::mutex _mutex;
    std::condition_variable _cv;
    std::vector<BlockPtr> _blocks;
};

/// Exposes the protected surface of Spectra_File_Source so the load guards and
/// the dataset-name bookkeeping can be driven without a real dataset on disk.
class Exposed_File_Source : public Spectra_File_Source<Real>
{
public:
    using Spectra_File_Source<Real>::Spectra_File_Source;
    using Spectra_File_Source<Real>::_load_spectra_volume_with_callback;
    using Spectra_File_Source<Real>::_cb_function;

    std::string* current_directory() const { return _current_dataset_directory; }
    std::string* current_name() const { return _current_dataset_name; }

    void set_current_names(std::string* dir, std::string* name)
    {
        _current_dataset_directory = dir;
        _current_dataset_name = name;
    }
};

/// Scratch directory under the system temp dir, removed in TearDown.
class Temp_Dir_Test : public ::testing::Test
{
protected:
    void SetUp() override
    {
        const ::testing::TestInfo* info = ::testing::UnitTest::GetInstance()->current_test_info();
        _dir = std::filesystem::temp_directory_path() /
               (std::string("xrf_workflow_") + info->test_suite_name() + "_" + info->name());
        std::filesystem::remove_all(_dir);
        std::filesystem::create_directories(_dir);
    }

    void TearDown() override
    {
        std::error_code ec;
        std::filesystem::remove_all(_dir, ec);
    }

    std::string dir_with_sep() const { return (_dir.string() + std::string(1, DIR_END_CHAR)); }

    std::filesystem::path _dir;
};

bool sockets_allowed()
{
    const char* value = std::getenv("XRF_TEST_ALLOW_SOCKETS");
    return value != nullptr && std::string(value) == "1";
}

// ============================================================================
// Spectra_File_Source
// ============================================================================

TEST(SpectraFileSource, DefaultConstructedSourceDropsSpectraWhenNotConnected)
{
    Spectra_File_Source<Real> source;
    // No output callback: the callback must take ownership of (and free) the
    // spectrum rather than leaking or forwarding it.
    EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f), nullptr));
}

TEST(SpectraFileSource, IgnoresANullSpectrum)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Spectra_File_Source<Real> source;
    source.connect(&sink);

    EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 1, 0, nullptr, nullptr));
    EXPECT_EQ(collector.size(), 0u);
}

TEST(SpectraFileSource, EmitsOneStreamBlockPerSpectrumWithTheScanGeometry)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Spectra_File_Source<Real> source;
    source.connect(&sink);

    Spectra* spectra = make_spectra(10.0f, 8);
    source.cb_load_spectra_data(2, 3, 4, 5, 1, spectra, nullptr);

    ASSERT_EQ(collector.size(), 1u);
    BlockPtr block = collector.at(0);
    EXPECT_EQ(block->row(), 2u);
    EXPECT_EQ(block->col(), 3u);
    EXPECT_EQ(block->height(), 4u);
    EXPECT_EQ(block->width(), 5u);
    EXPECT_EQ(block->detector_number(), 1);
    // The block adopts the loader's spectrum instead of copying it.
    EXPECT_EQ(block->spectra, spectra);
    ASSERT_NE(block->spectra, nullptr);
    EXPECT_FLOAT_EQ((*block->spectra)[0], 10.0f);
    EXPECT_FLOAT_EQ((*block->spectra)[2], 12.0f);
}

TEST(SpectraFileSource, EmitsOneBlockPerCallAcrossAWholeRow)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Spectra_File_Source<Real> source;
    source.connect(&sink);

    constexpr size_t kWidth = 6;
    for (size_t col = 0; col < kWidth; col++)
    {
        source.cb_load_spectra_data(0, col, 1, kWidth, 0, make_spectra(static_cast<Real>(col), 4), nullptr);
    }

    ASSERT_EQ(collector.size(), kWidth);
    for (size_t col = 0; col < kWidth; col++)
    {
        EXPECT_EQ(collector.at(col)->col(), col);
    }
    EXPECT_TRUE(collector.at(kWidth - 1)->is_end_of_row());
    EXPECT_FALSE(collector.at(0)->is_end_of_row());
}

TEST(SpectraFileSource, ForwardsTheCurrentDatasetNamePointersToEveryBlock)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Exposed_File_Source source;
    source.connect(&sink);

    std::string directory("/scans/");
    std::string name("scan_0001.mda");
    source.set_current_names(&directory, &name);

    source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 0, 1, 1, 1, make_spectra(1.0f, 4), nullptr);

    ASSERT_EQ(collector.size(), 2u);
    // Blocks share the source's strings, which is why del_str_ptr stays false.
    EXPECT_EQ(collector.at(0)->dataset_directory, &directory);
    EXPECT_EQ(collector.at(0)->dataset_name, &name);
    EXPECT_EQ(collector.at(1)->dataset_directory, &directory);
    EXPECT_FALSE(collector.at(0)->del_str_ptr);

    collector.clear();
    source.set_current_names(nullptr, nullptr);
}

TEST(SpectraFileSource, CopiesThetaAndOptimizePresetFromTheAnalysisJob)
{
    AnalysisJob job;
    job.theta = 33.5f;
    job.optimize_fit_params_preset = fitting::models::Fit_Params_Preset::BATCH_FIT_WITH_TAILS;

    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Spectra_File_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f, 4), nullptr);

    ASSERT_EQ(collector.size(), 1u);
    EXPECT_FLOAT_EQ(collector.at(0)->theta, 33.5f);
    EXPECT_EQ(collector.at(0)->optimize_fit_params_preset,
              fitting::models::Fit_Params_Preset::BATCH_FIT_WITH_TAILS);
    // No detectors are registered, so no fit routines can be attached.
    EXPECT_TRUE(collector.at(0)->fitting_blocks.empty());
}

TEST(SpectraFileSource, EmitsEvenWhenFitSetupIsRequestedWithoutAnAnalysisJob)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Spectra_File_Source<Real> source;
    source.set_init_fitting_routines(true);
    source.connect(&sink);

    EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f, 4), nullptr));
    EXPECT_EQ(collector.size(), 1u);
}

TEST(SpectraFileSource, RunWithoutAnAnalysisJobDoesNothing)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Spectra_File_Source<Real> source;
    source.connect(&sink);

    EXPECT_NO_THROW(source.run());
    EXPECT_EQ(collector.size(), 0u);
}

TEST(SpectraFileSource, RunWithoutAnOutputCallbackRefusesToTouchTheJob)
{
    AnalysisJob job;
    job.dataset_directory = "/definitely/not/a/real/path/";
    job.dataset_files.push_back("scan.mda");
    job.mem_limit = -1;

    Spectra_File_Source<Real> source(&job);
    EXPECT_NO_THROW(source.run());

    // run() queries system memory only after the callback check, so an
    // untouched mem_limit proves it bailed out before doing any work.
    EXPECT_EQ(job.mem_limit, -1);
}

TEST(SpectraFileSource, LoadRejectsAFilenameTooShortToHoldAnExtension)
{
    Exposed_File_Source source;
    EXPECT_FALSE(source._load_spectra_volume_with_callback("/tmp/", "abc", {0}, source._cb_function));
    EXPECT_FALSE(source._load_spectra_volume_with_callback("/tmp/", "", {0}, source._cb_function));
    EXPECT_EQ(source.current_directory(), nullptr);
    EXPECT_EQ(source.current_name(), nullptr);
}

TEST(SpectraFileSource, LoadRejectsAnEmptyCallback)
{
    Exposed_File_Source source;
    data_struct::IO_Callback_Func_Def<Real> empty;

    EXPECT_FALSE(source._load_spectra_volume_with_callback("/tmp/", "scan.mda", {0}, empty));
    EXPECT_EQ(source.current_directory(), nullptr);
}

TEST_F(Temp_Dir_Test, LoadReturnsFalseForAMissingMdaFileAndClearsTheDatasetPointers)
{
    Exposed_File_Source source;

    EXPECT_FALSE(source._load_spectra_volume_with_callback(dir_with_sep(), "missing.mda", {0},
                                                           source._cb_function));
    EXPECT_EQ(source.current_directory(), nullptr);
    EXPECT_EQ(source.current_name(), nullptr);
}

TEST_F(Temp_Dir_Test, LoadReturnsFalseWhenNoDetectorsAreRequested)
{
    Exposed_File_Source source;

    EXPECT_FALSE(source._load_spectra_volume_with_callback(dir_with_sep(), "missing.mda", {},
                                                           source._cb_function));
    EXPECT_EQ(source.current_directory(), nullptr);
}

TEST_F(Temp_Dir_Test, LoadNetcdfLineFailsCleanlyAndRestoresTheDatasetPointers)
{
    Exposed_File_Source source;

    EXPECT_FALSE(source.load_netcdf_line(dir_with_sep(), "missing_0.nc", {0}, 0, 1, 1));
    // The scoped helper must clear the names again even on the failure path.
    EXPECT_EQ(source.current_directory(), nullptr);
    EXPECT_EQ(source.current_name(), nullptr);

    EXPECT_FALSE(source.load_netcdf_line_custom_filename(dir_with_sep(), "missing_0.nc", {0}, 0, 1,
                                                         1, "/stream/", "stream.mda"));
    EXPECT_EQ(source.current_directory(), nullptr);
    EXPECT_EQ(source.current_name(), nullptr);
}

TEST_F(Temp_Dir_Test, LoadNetcdfLineWithNoDetectorsSucceedsWithoutReadingAnything)
{
    // An empty detector list means the loop body never runs, so the helper
    // reports success without opening a file.
    Exposed_File_Source source;
    EXPECT_TRUE(source.load_netcdf_line(dir_with_sep(), "missing_0.nc", {}, 0, 1, 1));
    EXPECT_EQ(source.current_directory(), nullptr);
}

// ============================================================================
// Integrated_Spectra_Source
// ============================================================================

TEST(IntegratedSpectraSource, AccumulatesWithoutEmittingWhileAScanIsInProgress)
{
    AnalysisJob job;
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    source.cb_load_spectra_data(0, 0, 2, 3, 0, make_spectra(1.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 1, 2, 3, 0, make_spectra(1.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 2, 2, 3, 0, make_spectra(1.0f, 4), nullptr);

    EXPECT_EQ(collector.size(), 0u);
}

TEST(IntegratedSpectraSource, EmitsTheRunningSumWhenTheDatasetCompletes)
{
    AnalysisJob job;
    job.theta = 7.25f;
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    constexpr size_t kHeight = 1;
    constexpr size_t kWidth = 3;
    // First call creates the accumulator, the next two add to it. All three use
    // the zero-based coordinates every real loader passes.
    source.cb_load_spectra_data(0, 0, kHeight, kWidth, 0, make_spectra(1.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 1, kHeight, kWidth, 0, make_spectra(1.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 2, kHeight, kWidth, 0, make_spectra(1.0f, 4), nullptr);
    ASSERT_EQ(collector.size(), 0u);

    // run() calls this once a dataset's spectra have all been handed over; it is
    // the only thing that flushes the accumulator.
    source.on_dataset_complete();

    ASSERT_EQ(collector.size(), 1u);
    BlockPtr block = collector.at(0);
    ASSERT_NE(block->spectra, nullptr);
    EXPECT_EQ(block->spectra->size(), 4);
    EXPECT_FLOAT_EQ((*block->spectra)[0], 3.0f);
    EXPECT_FLOAT_EQ((*block->spectra)[1], 6.0f);
    EXPECT_FLOAT_EQ((*block->spectra)[2], 9.0f);
    // Geometry comes from the first call that created the accumulator.
    EXPECT_EQ(block->row(), 0u);
    EXPECT_EQ(block->col(), 0u);
    EXPECT_EQ(block->detector_number(), 0);
    EXPECT_FLOAT_EQ(block->theta, 7.25f);
}

TEST(IntegratedSpectraSource, KeepsOneAccumulatorPerDetector)
{
    AnalysisJob job;
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    constexpr size_t kHeight = 1;
    constexpr size_t kWidth = 2;
    source.cb_load_spectra_data(0, 0, kHeight, kWidth, 0, make_spectra(1.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 0, kHeight, kWidth, 1, make_spectra(100.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 1, kHeight, kWidth, 0, make_spectra(1.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 1, kHeight, kWidth, 1, make_spectra(100.0f, 4), nullptr);
    ASSERT_EQ(collector.size(), 0u);

    source.on_dataset_complete();

    // One block per detector, in detector order (the accumulator is a std::map).
    ASSERT_EQ(collector.size(), 2u);
    EXPECT_EQ(collector.at(0)->detector_number(), 0);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[0], 2.0f);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[2], 6.0f);
    EXPECT_EQ(collector.at(1)->detector_number(), 1);
    EXPECT_FLOAT_EQ((*collector.at(1)->spectra)[0], 200.0f);
    EXPECT_FLOAT_EQ((*collector.at(1)->spectra)[2], 204.0f);
}

TEST(IntegratedSpectraSource, DropsTheAccumulatorAfterItIsEmitted)
{
    AnalysisJob job;
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    constexpr size_t kHeight = 1;
    constexpr size_t kWidth = 2;
    source.cb_load_spectra_data(0, 0, kHeight, kWidth, 0, make_spectra(5.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 1, kHeight, kWidth, 0, make_spectra(5.0f, 4), nullptr);
    source.on_dataset_complete();
    ASSERT_EQ(collector.size(), 1u);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[0], 10.0f);

    // on_dataset_complete() clears the accumulator, so a second call with no new
    // pixels in between has nothing left to emit.
    source.on_dataset_complete();
    EXPECT_EQ(collector.size(), 1u);

    // A second dataset must start from a fresh accumulator, not keep adding.
    source.cb_load_spectra_data(0, 0, kHeight, kWidth, 0, make_spectra(5.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 1, kHeight, kWidth, 0, make_spectra(5.0f, 4), nullptr);
    source.on_dataset_complete();
    ASSERT_EQ(collector.size(), 2u);
    EXPECT_FLOAT_EQ((*collector.at(1)->spectra)[0], 10.0f);
}

TEST(IntegratedSpectraSource, IgnoresANullSpectrum)
{
    AnalysisJob job;
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 1, 0, nullptr, nullptr));
    EXPECT_EQ(collector.size(), 0u);
}

TEST(IntegratedSpectraSource, StoresNothingWhileNoOutputCallbackIsConnected)
{
    AnalysisJob job;
    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);

    // Dropped on the floor (and freed) rather than accumulated.
    EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 2, 0, make_spectra(5.0f, 4), nullptr));
    // Nothing was stored, so completing the dataset has nothing to flush and
    // must not reach for a callback that does not exist.
    EXPECT_NO_THROW(source.on_dataset_complete());

    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());
    source.connect(&sink);

    source.cb_load_spectra_data(0, 0, 1, 2, 0, make_spectra(5.0f, 4), nullptr);
    source.cb_load_spectra_data(0, 1, 1, 2, 0, make_spectra(5.0f, 4), nullptr);
    source.on_dataset_complete();

    ASSERT_EQ(collector.size(), 1u);
    // 10, not 15: the first call before connect() was discarded.
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[0], 10.0f);
}

// This used to pin a real defect: the emit gate was `col == width && row ==
// height`, but every caller (NetCDF_IO, MDA_IO, HDF5_IO) passes zero-based
// row/col, so col topped out at width-1 and the integrated block was never
// emitted at all. The gate is gone and emission now happens in
// on_dataset_complete(); walking the pixels still emits nothing by itself,
// which is what this test checks.
TEST(IntegratedSpectraSource, EmitsNothingUntilTheDatasetIsMarkedComplete)
{
    AnalysisJob job;
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    constexpr size_t kHeight = 2;
    constexpr size_t kWidth = 3;
    for (size_t row = 0; row < kHeight; row++)
    {
        for (size_t col = 0; col < kWidth; col++)
        {
            source.cb_load_spectra_data(row, col, kHeight, kWidth, 0, make_spectra(1.0f, 4),
                                        nullptr);
        }
    }

    EXPECT_EQ(collector.size(), 0u) << "only on_dataset_complete() may emit";
}

// The feature the dead gate was meant to provide: a whole zero-based scan is
// integrated into one block, and --optimize-fit-override-params style runs that
// rely on Integrated_Spectra_Source do receive it. Spectra_File_Source::run()
// calls on_dataset_complete() after a dataset's spectra are loaded and just
// before it emits the end-of-dataset sentinel block.
TEST(IntegratedSpectraSource, EmitsTheIntegratedBlockAtTheEndOfAZeroBasedScan)
{
    AnalysisJob job;
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Integrated_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    constexpr size_t kHeight = 2;
    constexpr size_t kWidth = 3;
    for (size_t row = 0; row < kHeight; row++)
    {
        for (size_t col = 0; col < kWidth; col++)
        {
            source.cb_load_spectra_data(row, col, kHeight, kWidth, 0, make_spectra(1.0f, 4),
                                        nullptr);
        }
    }

    source.on_dataset_complete();

    ASSERT_EQ(collector.size(), 1u);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[0], 6.0f);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[1], 12.0f);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[2], 18.0f);
}

// The base class hook is a no-op: a plain Spectra_File_Source accumulates
// nothing, so completing a dataset emits nothing.
TEST(SpectraFileSource, OnDatasetCompleteIsANoOpOnTheBaseSource)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Spectra_File_Source<Real> source;
    source.connect(&sink);

    source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f, 4), nullptr);
    ASSERT_EQ(collector.size(), 1u);

    EXPECT_NO_THROW(source.on_dataset_complete());
    EXPECT_EQ(collector.size(), 1u);
}

// ============================================================================
// Detector_Sum_Spectra_Source
// ============================================================================

TEST(DetectorSumSpectraSource, DefaultConstructorSumsTheFirstFourDetectors)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source;
    source.connect(&sink);

    for (size_t detector = 0; detector < 3; detector++)
    {
        source.cb_load_spectra_data(1, 2, 4, 5, detector, make_spectra(1.0f), nullptr);
        EXPECT_EQ(collector.size(), 0u) << "emitted early on detector " << detector;
    }
    source.cb_load_spectra_data(1, 2, 4, 5, 3, make_spectra(1.0f), nullptr);

    ASSERT_EQ(collector.size(), 1u);
    BlockPtr block = collector.at(0);
    ASSERT_NE(block->spectra, nullptr);
    EXPECT_EQ(block->spectra->size(), static_cast<Eigen::Index>(kSpectraSize));
    EXPECT_FLOAT_EQ((*block->spectra)[0], 4.0f);
    EXPECT_FLOAT_EQ((*block->spectra)[1], 8.0f);
    EXPECT_FLOAT_EQ((*block->spectra)[2], 12.0f);
    EXPECT_EQ(block->row(), 1u);
    EXPECT_EQ(block->col(), 2u);
    EXPECT_EQ(block->height(), 4u);
    EXPECT_EQ(block->width(), 5u);
}

TEST(DetectorSumSpectraSource, EmittedBlockIsMarkedAsTheSummedDetector)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source;
    source.connect(&sink);
    for (size_t detector = 0; detector < 4; detector++)
    {
        source.cb_load_spectra_data(0, 0, 1, 1, detector, make_spectra(1.0f), nullptr);
    }

    ASSERT_EQ(collector.size(), 1u);
    EXPECT_EQ(collector.at(0)->detector_number(), -1) << "summed blocks use detector -1";
}

TEST(DetectorSumSpectraSource, StartsAFreshSumForEveryPixel)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source;
    source.connect(&sink);

    for (int pixel = 0; pixel < 3; pixel++)
    {
        for (size_t detector = 0; detector < 4; detector++)
        {
            source.cb_load_spectra_data(0, pixel, 1, 3, detector, make_spectra(1.0f), nullptr);
        }
    }

    ASSERT_EQ(collector.size(), 3u);
    for (size_t i = 0; i < 3; i++)
    {
        // 4.0 every time, not 4, 8, 12: the accumulator must be replaced on emit.
        EXPECT_FLOAT_EQ((*collector.at(i)->spectra)[0], 4.0f) << "pixel " << i;
        EXPECT_EQ(collector.at(i)->col(), i);
    }
}

TEST(DetectorSumSpectraSource, UsesTheDetectorListFromTheAnalysisJob)
{
    AnalysisJob job;
    job.detector_num_arr = {0, 1};
    job.theta = 2.5f;

    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f), nullptr);
    EXPECT_EQ(collector.size(), 0u);
    source.cb_load_spectra_data(0, 0, 1, 1, 1, make_spectra(1.0f), nullptr);

    ASSERT_EQ(collector.size(), 1u);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[0], 2.0f);
    EXPECT_FLOAT_EQ(collector.at(0)->theta, 2.5f);
}

TEST(DetectorSumSpectraSource, RefusesToSumWhenNoDetectorsAreConfigured)
{
    AnalysisJob job;
    job.detector_num_arr.clear();

    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source(&job);
    source.set_init_fitting_routines(false);
    source.connect(&sink);

    EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f), nullptr));
    EXPECT_EQ(collector.size(), 0u);
}

TEST(DetectorSumSpectraSource, IgnoresANullSpectrum)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source;
    source.connect(&sink);

    EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 1, 3, nullptr, nullptr));
    EXPECT_EQ(collector.size(), 0u);

    // A null spectrum on the last detector must not emit a half-built block.
    source.cb_load_spectra_data(0, 0, 1, 1, 0, make_spectra(1.0f), nullptr);
    source.cb_load_spectra_data(0, 0, 1, 1, 3, nullptr, nullptr);
    EXPECT_EQ(collector.size(), 0u);
}

TEST(DetectorSumSpectraSource, DoesNotEmitWithoutAnOutputCallback)
{
    Detector_Sum_Spectra_Source<Real> source;
    for (size_t detector = 0; detector < 4; detector++)
    {
        EXPECT_NO_THROW(source.cb_load_spectra_data(0, 0, 1, 1, detector, make_spectra(1.0f),
                                                    nullptr));
    }
    SUCCEED();
}

// The accumulator used to be preallocated at 2048 channels and only ever grown,
// never shrunk, while Spectra::add() silently does nothing unless the sizes
// match exactly. A detector delivering fewer than 2048 channels therefore used
// to produce a first summed block of 2048 zeros (later pixels recovered,
// because the accumulator was reallocated at the incoming size on emit).
// cb_load_spectra_data() now reallocates whenever the sizes differ at all, the
// same way the emit path does, so the very first pixel sums correctly.
TEST(DetectorSumSpectraSource, SumsSpectraSmallerThanThePreallocatedAccumulator)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source;
    source.connect(&sink);
    for (size_t detector = 0; detector < 4; detector++)
    {
        source.cb_load_spectra_data(0, 0, 1, 1, detector, make_spectra(1.0f, 512), nullptr);
    }

    ASSERT_EQ(collector.size(), 1u);
    EXPECT_EQ(collector.at(0)->spectra->size(), 512);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[0], 4.0f);
}

// Spectra longer than the preallocated 2048 channels also reallocate the
// accumulator, so the summed block comes out at the right length.
//
// The growth used to go through Eigen's resize(), which neither preserves nor
// zeroes the buffer when the size changes, so the first sum of an oversized
// spectrum was built on top of uninitialised memory and could not be asserted
// here. The accumulator is now rebuilt with `new Spectra(size, 0,0,0,0)`, whose
// constructor zeroes it, so the first pixel is deterministic too.
TEST(DetectorSumSpectraSource, GrowsTheAccumulatorForSpectraLongerThan2048Channels)
{
    Block_Collector collector;
    Sink<BlockPtr> sink;
    sink.set_function(collector.callback());

    Detector_Sum_Spectra_Source<Real> source;
    source.connect(&sink);
    for (size_t detector = 0; detector < 4; detector++)
    {
        source.cb_load_spectra_data(0, 0, 1, 1, detector, make_spectra(1.0f, 4096), nullptr);
    }

    ASSERT_EQ(collector.size(), 1u);
    EXPECT_EQ(collector.at(0)->spectra->size(), 4096);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[0], 4.0f);
    EXPECT_FLOAT_EQ((*collector.at(0)->spectra)[3000], 0.0f);

    // The second pixel reuses an accumulator that was allocated at the right
    // size and zeroed by the Spectra constructor, so its sum is well defined.
    for (size_t detector = 0; detector < 4; detector++)
    {
        source.cb_load_spectra_data(0, 1, 1, 2, detector, make_spectra(1.0f, 4096), nullptr);
    }
    ASSERT_EQ(collector.size(), 2u);
    EXPECT_EQ(collector.at(1)->spectra->size(), 4096);
    EXPECT_FLOAT_EQ((*collector.at(1)->spectra)[0], 4.0f);
    EXPECT_FLOAT_EQ((*collector.at(1)->spectra)[2], 12.0f);
    EXPECT_FLOAT_EQ((*collector.at(1)->spectra)[3000], 0.0f);
}

// ============================================================================
// Spectra_Stream_Saver
// ============================================================================

TEST(SpectraStreamSaver, IsASinkOfStreamBlocks)
{
    static_assert(std::is_base_of<Sink<BlockPtr>, Spectra_Stream_Saver<Real> >::value,
                  "Spectra_Stream_Saver must stay a Sink so Distributor can feed it");
    SUCCEED();
}

TEST(SpectraStreamSaver, ConsumesBlocksThroughItsDefaultCallbackWithoutThrowing)
{
    // Local HDF5 persistence was removed; the saver is a consume-only sink.
    // What matters is that it does not throw bad_function_call and kill the
    // sink worker thread.
    Spectra_Stream_Saver<Real> saver;

    BlockPtr block = std::make_shared<StreamBlock>(0, 0, 0, 1, 1, "dir", "name");
    block->spectra = make_spectra(1.0f, 8);

    EXPECT_NO_THROW(saver.save_stream(block));
    EXPECT_NO_THROW(saver.sink_function(block));
    EXPECT_NO_THROW(saver.sink_function(block));
}

TEST(SpectraStreamSaver, SetFunctionReplacesTheDefaultSaveCallback)
{
    Block_Collector collector;
    Spectra_Stream_Saver<Real> saver;
    saver.set_function(collector.callback());

    BlockPtr block = std::make_shared<StreamBlock>(0, 0, 0, 1, 1, "dir", "name");
    saver.sink_function(block);

    ASSERT_EQ(collector.size(), 1u);
    EXPECT_EQ(collector.at(0), block);
}

TEST(SpectraStreamSaver, DrainsADistributorThroughItsSinkWorker)
{
    constexpr int kBlocks = 12;
    Block_Collector collector;

    Distributor<BlockPtr, BlockPtr> distributor(2);
    distributor.set_function([](BlockPtr block) { return block; });

    Spectra_Stream_Saver<Real> saver;
    saver.connect(&distributor);
    saver.set_function(collector.callback());
    saver.start();

    for (int i = 0; i < kBlocks; i++)
    {
        BlockPtr block = std::make_shared<StreamBlock>(0, 0, i, 1, kBlocks);
        block->spectra = make_spectra(static_cast<Real>(i), 8);
        distributor.distribute(block);
    }
    saver.wait_and_stop();

    EXPECT_EQ(collector.size(), static_cast<size_t>(kBlocks));
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(SpectraStreamSaver, DefaultCallbackConsumesEveryBlockFromTheWorkerWithoutStalling)
{
    constexpr int kBlocks = 6;
    Distributor<BlockPtr, BlockPtr> distributor(1);
    distributor.set_function([](BlockPtr block) { return block; });

    Spectra_Stream_Saver<Real> saver;
    saver.connect(&distributor);
    saver.start();

    for (int i = 0; i < kBlocks; i++)
    {
        BlockPtr block = std::make_shared<StreamBlock>(0, 0, i, 1, kBlocks);
        block->spectra = make_spectra(static_cast<Real>(i), 8);
        distributor.distribute(block);
    }
    EXPECT_NO_THROW(saver.wait_and_stop());
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST_F(Temp_Dir_Test, SpectraStreamSaverWritesNoFilesForConsumedBlocks)
{
    const std::string directory = _dir.string();
    Spectra_Stream_Saver<Real> saver;

    for (int i = 0; i < 4; i++)
    {
        BlockPtr block = std::make_shared<StreamBlock>(0, 0, i, 1, 4, directory, "scan.mda");
        block->spectra = make_spectra(static_cast<Real>(i), 8);
        saver.sink_function(block);
    }

    EXPECT_TRUE(std::filesystem::is_empty(_dir))
        << "the stream saver is consume-only; it must not create files";
}

TEST(SpectraStreamSaver, DestructorStopsARunningWorker)
{
    Distributor<BlockPtr, BlockPtr> distributor(1);
    distributor.set_function([](BlockPtr block) { return block; });

    Block_Collector collector;
    {
        Spectra_Stream_Saver<Real> saver;
        saver.connect(&distributor);
        saver.set_function(collector.callback());
        saver.start();
        distributor.distribute(std::make_shared<StreamBlock>(0, 0, 0, 1, 1));
        ASSERT_TRUE(collector.wait_for_size(1));
        // No stop(): ~Spectra_Stream_Saver must join before its members die.
    }
    EXPECT_EQ(collector.size(), 1u);
}

// ============================================================================
// Spectra_Net_Streamer / Spectra_Net_Source
//
// These two own a ZeroMQ socket that is created in the constructor:
// Spectra_Net_Streamer binds tcp://*:<port> and Spectra_Net_Source connects to
// a remote endpoint. Neither can be exercised here - binding a fixed port
// collides between parallel CI jobs and sandboxes block it outright - so the
// tests below cover the parts reachable without a socket and skip the rest
// unless XRF_TEST_ALLOW_SOCKETS=1 is set.
// ============================================================================

TEST(SpectraNetStreamer, IsANonCopyableSinkOfStreamBlocks)
{
    static_assert(std::is_base_of<Sink<BlockPtr>, Spectra_Net_Streamer<Real> >::value,
                  "Spectra_Net_Streamer must stay a Sink so Distributor can feed it");
    static_assert(!std::is_copy_constructible<Spectra_Net_Streamer<Real> >::value,
                  "copying would duplicate the owned zmq context/socket");
    static_assert(!std::is_copy_assignable<Spectra_Net_Streamer<Real> >::value,
                  "copying would duplicate the owned zmq context/socket");
    SUCCEED();
}

TEST(SpectraNetSource, IsANonCopyableSourceOfStreamBlocks)
{
    static_assert(std::is_base_of<workflow::Source<BlockPtr>, Spectra_Net_Source<Real> >::value,
                  "Spectra_Net_Source must stay a Source so it can feed a Distributor");
    static_assert(!std::is_copy_constructible<Spectra_Net_Source<Real> >::value,
                  "copying would duplicate the owned zmq context/socket");
    static_assert(!std::is_copy_assignable<Spectra_Net_Source<Real> >::value,
                  "copying would duplicate the owned zmq context/socket");
    SUCCEED();
}

TEST(SpectraNetTopics, HardCodedMessageLengthsMatchTheTopicStrings)
{
    // Spectra_Net_Streamer::stream() builds each topic with
    // zmq::message_t(literal, length) using a hand-written length. If a topic
    // is renamed without updating the number the message is silently truncated
    // or reads past the literal, and no subscriber matches.
    EXPECT_EQ(std::string("XRF-Counts-and-Spectra").size(), 22u);
    EXPECT_EQ(std::string("XRF-Spectra").size(), 11u);
    EXPECT_EQ(std::string("XRF-Counts").size(), 10u);
}

// BUG: Spectra_Net_Source subscribes only to "XRF-Spectra"
// (src/workflow/xrf/spectra_net_source.cpp:69) and its run() loop drops any
// other topic (line 111). A producer started with --fit has both _send_counts
// and _send_spectra set, so Spectra_Net_Streamer::stream() publishes under
// "XRF-Counts-and-Spectra" (spectra_net_streamer.cpp:110) and the consumer
// never receives anything. Streaming only works when the producer sends
// spectra alone.
TEST(SpectraNetSource, DISABLED_ReceivesBlocksFromAProducerThatAlsoSendsCounts)
{
    FAIL() << "topic mismatch: the streamer publishes XRF-Counts-and-Spectra when both counts "
              "and spectra are enabled, but the source only subscribes to XRF-Spectra";
}

TEST(SpectraNetStreamer, ConstructsAndBindsAPublishSocket)
{
    if (!sockets_allowed())
    {
        GTEST_SKIP() << "binds a TCP port; set XRF_TEST_ALLOW_SOCKETS=1 to run";
    }
    EXPECT_NO_THROW({ Spectra_Net_Streamer<Real> streamer("45871"); });
}

TEST(SpectraNetSource, ConstructsAndConnectsASubscribeSocket)
{
    if (!sockets_allowed())
    {
        GTEST_SKIP() << "opens a TCP socket; set XRF_TEST_ALLOW_SOCKETS=1 to run";
    }
    AnalysisJob job;
    EXPECT_NO_THROW({ Spectra_Net_Source<Real> source(&job, "127.0.0.1", "45872"); });
}

TEST(SpectraNetStreamer, StreamsABlockToASubscriber)
{
    GTEST_SKIP() << "needs a live ZeroMQ endpoint on both ends; covered by the "
                    "Basic_Serializer round-trip tests instead";
}

} // namespace
