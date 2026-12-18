// Unit tests for data_struct::Stream_Block (src/data_struct/stream_block.h/.cpp)
//
// Covers:
//   - all three constructors and their defaults
//   - the read-only position accessors (row/col/height/width/detector_number)
//   - is_end_of_row() / is_end_block()
//   - dataset_hash()
//   - init_fitting_blocks(), both overloads, and the fitting_blocks map
//   - copy construction / copy assignment (deep for strings + spectra,
//     shallow for the borrowed elements_to_fit and model pointers)
//   - the spectra / dataset-string ownership rules enforced by ~Stream_Block
//
// Everything here is self-contained: no files, no network, no threads. The
// Base_Fit_Routine pointers stored in fitting_blocks are only ever compared,
// never invoked, so plain stack-allocated ROI_Fit_Routine objects suffice.
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_stream_block
//   ./bin/test_stream_block

#include <gtest/gtest.h>

#include <memory>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "data_struct/stream_block.h"
#include "data_struct/fit_element_map.h"
#include "fitting/routines/roi_fit_routine.h"

using namespace data_struct;

namespace
{

using Routine = fitting::routines::Base_Fit_Routine<float>;
using RoiRoutine = fitting::routines::ROI_Fit_Routine<float>;

// A Spectra subclass that records its own destruction. Spectra has a virtual
// destructor, so `delete (Spectra<float>*)` inside ~Stream_Block runs this.
struct TrackedSpectra : public Spectra<float>
{
    explicit TrackedSpectra(size_t n) : Spectra<float>(n) {}
    ~TrackedSpectra() override { destruction_count++; }
    static int destruction_count;
};

int TrackedSpectra::destruction_count = 0;

// Only the keys of the dict are read by _add_fitting_block, so null values are
// fine and keep the test free of the element-info database.
Fit_Element_Map_Dict<float> make_element_dict(const std::vector<std::string>& names)
{
    Fit_Element_Map_Dict<float> dict;
    for (const auto& n : names)
    {
        dict[n] = nullptr;
    }
    return dict;
}

} // namespace

// ============================================================
// Construction
// ============================================================

TEST(StreamBlockConstruction, DefaultConstructorZeroesEverything)
{
    Stream_Block<float> block;

    EXPECT_EQ(block.row(), (size_t)0);
    EXPECT_EQ(block.col(), (size_t)0);
    EXPECT_EQ(block.height(), (size_t)0);
    EXPECT_EQ(block.width(), (size_t)0);
    EXPECT_EQ(block.detector_number(), 0);
    EXPECT_FLOAT_EQ(block.theta, 0.0f);
    EXPECT_EQ(block.spectra, nullptr);
    EXPECT_EQ(block.dataset_name, nullptr);
    EXPECT_EQ(block.dataset_directory, nullptr);
    EXPECT_EQ(block.elements_to_fit, nullptr);
    EXPECT_EQ(block.model, nullptr);
    EXPECT_FALSE(block.del_str_ptr);
    EXPECT_TRUE(block.fitting_blocks.empty());
    EXPECT_EQ(block.optimize_fit_params_preset,
              fitting::models::Fit_Params_Preset::BATCH_FIT_NO_TAILS);
}

TEST(StreamBlockConstruction, PositionConstructorStoresGeometry)
{
    Stream_Block<double> block(3, 11, 7, 40, 50);

    EXPECT_EQ(block.detector_number(), 3);
    EXPECT_EQ(block.row(), (size_t)11);
    EXPECT_EQ(block.col(), (size_t)7);
    EXPECT_EQ(block.height(), (size_t)40);
    EXPECT_EQ(block.width(), (size_t)50);
    EXPECT_FLOAT_EQ(block.theta, 0.0f);
    EXPECT_FALSE(block.del_str_ptr);
    EXPECT_EQ(block.dataset_name, nullptr);
    EXPECT_EQ(block.dataset_directory, nullptr);
    EXPECT_EQ(block.spectra, nullptr);
}

TEST(StreamBlockConstruction, NamedConstructorAllocatesOwnedStrings)
{
    Stream_Block<float> block(1, 2, 3, 4, 5, "/data/scans/", "scan_0001.mda");

    ASSERT_NE(block.dataset_directory, nullptr);
    ASSERT_NE(block.dataset_name, nullptr);
    EXPECT_EQ(*block.dataset_directory, "/data/scans/");
    EXPECT_EQ(*block.dataset_name, "scan_0001.mda");
    EXPECT_TRUE(block.del_str_ptr);
    EXPECT_EQ(block.detector_number(), 1);
    EXPECT_EQ(block.row(), (size_t)2);
    EXPECT_EQ(block.col(), (size_t)3);
    EXPECT_EQ(block.height(), (size_t)4);
    EXPECT_EQ(block.width(), (size_t)5);
    EXPECT_EQ(block.spectra, nullptr);
}

TEST(StreamBlockConstruction, NamedConstructorAcceptsEmptyStrings)
{
    Stream_Block<float> block(0, 0, 0, 1, 1, "", "");

    ASSERT_NE(block.dataset_directory, nullptr);
    ASSERT_NE(block.dataset_name, nullptr);
    EXPECT_TRUE(block.dataset_directory->empty());
    EXPECT_TRUE(block.dataset_name->empty());
    EXPECT_TRUE(block.del_str_ptr);
}

TEST(StreamBlockConstruction, StreamBlockPtrIsASharedPtr)
{
    static_assert(std::is_same<Stream_Block_Ptr<float>,
                               std::shared_ptr<Stream_Block<float>>>::value,
                  "Stream_Block_Ptr must stay a shared_ptr - the Distributor relies on "
                  "copyable handles going through std::bind.");

    auto block = std::make_shared<Stream_Block<float>>(2, 0, 0, 1, 1);
    Stream_Block_Ptr<float> alias = block;
    EXPECT_EQ(block.use_count(), 2);
    EXPECT_EQ(alias.get(), block.get());
}

// ============================================================
// Position is fixed for the life of the block
// ============================================================

TEST(StreamBlockPosition, AccessorsReturnReferencesToTheStoredMembers)
{
    // row()/col()/... hand out const references to the protected members and
    // there are no setters, so a block is bound to its grid cell for life.
    // Block pools therefore have to be keyed by (row, col).
    Stream_Block<float> block(0, 9, 4, 20, 30);

    const size_t& r1 = block.row();
    const size_t& r2 = block.row();
    EXPECT_EQ(&r1, &r2);
    EXPECT_EQ(r1, (size_t)9);

    static_assert(std::is_same<decltype(std::declval<Stream_Block<float>&>().row()),
                               const size_t&>::value,
                  "row() must stay a const accessor");
    static_assert(std::is_same<decltype(std::declval<Stream_Block<float>&>().detector_number()),
                               const int&>::value,
                  "detector_number() must stay a const accessor");
}

TEST(StreamBlockPosition, ReusingABlockKeepsItsPositionWhileSpectraChange)
{
    // The supported reuse pattern: one pre-built block per (row, col), whose
    // spectra pointer is swapped out between sends.
    Stream_Block<float> block(0, 5, 6, 10, 10, "dir", "name");

    block.spectra = new Spectra<float>(3);
    (*block.spectra)[0] = 1.0f;

    delete block.spectra;
    block.spectra = new Spectra<float>(3);
    (*block.spectra)[0] = 2.0f;

    EXPECT_EQ(block.row(), (size_t)5);
    EXPECT_EQ(block.col(), (size_t)6);
    EXPECT_FLOAT_EQ((*block.spectra)[0], 2.0f);
}

// ============================================================
// is_end_of_row / is_end_block
// ============================================================

TEST(StreamBlockFlags, IsEndOfRowOnlyAtTheLastColumn)
{
    const size_t width = 8;
    for (size_t col = 0; col < width; col++)
    {
        Stream_Block<float> block(0, 0, col, 4, width);
        EXPECT_EQ(block.is_end_of_row(), col == width - 1) << "col " << col;
    }
}

TEST(StreamBlockFlags, IsEndOfRowForSingleColumnScan)
{
    Stream_Block<float> block(0, 0, 0, 4, 1);
    EXPECT_TRUE(block.is_end_of_row());
}

TEST(StreamBlockFlags, IsEndOfRowIsFalseForZeroWidth)
{
    // width - 1 wraps to SIZE_MAX, so col 0 is (correctly) not the end of row.
    Stream_Block<float> block(0, 0, 0, 0, 0);
    EXPECT_FALSE(block.is_end_of_row());
}

TEST(StreamBlockFlags, IsEndBlockRequiresEveryFieldToBeTheSentinel)
{
    Stream_Block<float> end_block((int)-1, (size_t)-1, (size_t)-1, (size_t)-1, (size_t)-1);
    EXPECT_TRUE(end_block.is_end_block());
}

TEST(StreamBlockFlags, DefaultAndNormalBlocksAreNotEndBlocks)
{
    Stream_Block<float> def;
    EXPECT_FALSE(def.is_end_block());

    Stream_Block<float> normal(0, 1, 2, 3, 4);
    EXPECT_FALSE(normal.is_end_block());
}

TEST(StreamBlockFlags, PartialSentinelIsNotAnEndBlock)
{
    // Only the detector set to -1.
    Stream_Block<float> a((int)-1, 0, 0, 1, 1);
    EXPECT_FALSE(a.is_end_block());

    // Everything but the detector.
    Stream_Block<float> b(0, (size_t)-1, (size_t)-1, (size_t)-1, (size_t)-1);
    EXPECT_FALSE(b.is_end_block());

    // Everything but the width.
    Stream_Block<float> c((int)-1, (size_t)-1, (size_t)-1, (size_t)-1, 7);
    EXPECT_FALSE(c.is_end_block());
}

// ============================================================
// dataset_hash
// ============================================================

TEST(StreamBlockHash, NullStringsGiveTheSentinelHash)
{
    Stream_Block<float> block(0, 0, 0, 1, 1);
    EXPECT_EQ(block.dataset_hash(), (size_t)-1);

    Stream_Block<float> def;
    EXPECT_EQ(def.dataset_hash(), (size_t)-1);
}

TEST(StreamBlockHash, OnlyOneStringSetStillGivesTheSentinelHash)
{
    std::string dir = "/data/";
    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.dataset_directory = &dir;   // dataset_name stays null
    EXPECT_EQ(block.dataset_hash(), (size_t)-1);
    block.dataset_directory = nullptr; // do not let ~Stream_Block see a stack ptr
}

TEST(StreamBlockHash, SameDatasetAndDetectorHashTheSame)
{
    Stream_Block<float> a(2, 0, 0, 1, 1, "/data/", "scan.mda");
    Stream_Block<float> b(2, 9, 9, 50, 50, "/data/", "scan.mda");
    EXPECT_EQ(a.dataset_hash(), b.dataset_hash());
}

TEST(StreamBlockHash, DifferentDetectorHashesDifferently)
{
    Stream_Block<float> a(0, 0, 0, 1, 1, "/data/", "scan.mda");
    Stream_Block<float> b(1, 0, 0, 1, 1, "/data/", "scan.mda");
    EXPECT_NE(a.dataset_hash(), b.dataset_hash());
    EXPECT_EQ(b.dataset_hash() - a.dataset_hash(), (size_t)1);
}

TEST(StreamBlockHash, DifferentDatasetNamesHashDifferently)
{
    Stream_Block<float> a(0, 0, 0, 1, 1, "/data/", "scan_a.mda");
    Stream_Block<float> b(0, 0, 0, 1, 1, "/data/", "scan_b.mda");
    EXPECT_NE(a.dataset_hash(), b.dataset_hash());
}

TEST(StreamBlockHash, DifferentDirectoriesHashDifferently)
{
    Stream_Block<float> a(0, 0, 0, 1, 1, "/data_a/", "scan.mda");
    Stream_Block<float> b(0, 0, 0, 1, 1, "/data_b/", "scan.mda");
    EXPECT_NE(a.dataset_hash(), b.dataset_hash());
}

TEST(StreamBlockHash, HashIsOverTheConcatenationOfDirectoryAndName)
{
    // Documented consequence of hashing (dir + name): a split that produces the
    // same concatenation collides.
    Stream_Block<float> a(0, 0, 0, 1, 1, "/data/sc", "an.mda");
    Stream_Block<float> b(0, 0, 0, 1, 1, "/data/", "scan.mda");
    EXPECT_EQ(a.dataset_hash(), b.dataset_hash());
}

TEST(StreamBlockHash, HashIsStableAcrossRepeatedCalls)
{
    Stream_Block<double> block(4, 1, 2, 3, 4, "/data/", "scan.mda");
    const size_t first = block.dataset_hash();
    EXPECT_EQ(block.dataset_hash(), first);
    EXPECT_EQ(block.dataset_hash(), first);
}

// ============================================================
// init_fitting_blocks - unique_ptr overload
// ============================================================

TEST(StreamBlockFittingBlocks, InitFromUniquePtrMapCreatesOneBlockPerRoutine)
{
    std::unordered_map<Fitting_Routines, std::unique_ptr<Routine>> routines;
    routines.emplace(Fitting_Routines::ROI, std::make_unique<RoiRoutine>());
    routines.emplace(Fitting_Routines::NNLS, std::make_unique<RoiRoutine>());

    Routine* roi_ptr = routines.at(Fitting_Routines::ROI).get();
    Routine* nnls_ptr = routines.at(Fitting_Routines::NNLS).get();

    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe", "Cu"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(&routines, &elements);

    EXPECT_EQ(block.elements_to_fit, &elements);
    ASSERT_EQ(block.fitting_blocks.size(), (size_t)2);
    ASSERT_TRUE(block.fitting_blocks.contains(Fitting_Routines::ROI));
    ASSERT_TRUE(block.fitting_blocks.contains(Fitting_Routines::NNLS));
    EXPECT_EQ(block.fitting_blocks.at(Fitting_Routines::ROI).fit_routine, roi_ptr);
    EXPECT_EQ(block.fitting_blocks.at(Fitting_Routines::NNLS).fit_routine, nnls_ptr);
}

TEST(StreamBlockFittingBlocks, FitCountsAreSeededWithElementsAndIterationCount)
{
    std::unordered_map<Fitting_Routines, std::unique_ptr<Routine>> routines;
    routines.emplace(Fitting_Routines::ROI, std::make_unique<RoiRoutine>());

    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe", "Cu", "Zn"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(&routines, &elements);

    const auto& counts = block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts;
    EXPECT_EQ(counts.size(), (size_t)4);  // 3 elements + Num_Iter
    for (const std::string& name : {std::string("Fe"), std::string("Cu"), std::string("Zn"), STR_NUM_ITR})
    {
        ASSERT_TRUE(counts.contains(name)) << name << " missing";
        EXPECT_FLOAT_EQ(counts.at(name), 0.0f) << name;
    }
}

TEST(StreamBlockFittingBlocks, NullElementDictStillSeedsIterationCount)
{
    std::unordered_map<Fitting_Routines, std::unique_ptr<Routine>> routines;
    routines.emplace(Fitting_Routines::ROI, std::make_unique<RoiRoutine>());

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(&routines, nullptr);

    EXPECT_EQ(block.elements_to_fit, nullptr);
    ASSERT_TRUE(block.fitting_blocks.contains(Fitting_Routines::ROI));
    const auto& counts = block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts;
    ASSERT_EQ(counts.size(), (size_t)1);
    EXPECT_TRUE(counts.contains(STR_NUM_ITR));
}

TEST(StreamBlockFittingBlocks, EmptyElementDictStillSeedsIterationCount)
{
    std::unordered_map<Fitting_Routines, std::unique_ptr<Routine>> routines;
    routines.emplace(Fitting_Routines::SVD, std::make_unique<RoiRoutine>());

    Fit_Element_Map_Dict<float> elements;  // empty but non-null

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(&routines, &elements);

    EXPECT_EQ(block.elements_to_fit, &elements);
    const auto& counts = block.fitting_blocks.at(Fitting_Routines::SVD).fit_counts;
    ASSERT_EQ(counts.size(), (size_t)1);
    EXPECT_TRUE(counts.contains(STR_NUM_ITR));
}

TEST(StreamBlockFittingBlocks, NullRoutineMapOnlyRecordsTheElementDict)
{
    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    const std::unordered_map<Fitting_Routines, std::unique_ptr<Routine>>* none = nullptr;
    block.init_fitting_blocks(none, &elements);

    EXPECT_EQ(block.elements_to_fit, &elements);
    EXPECT_TRUE(block.fitting_blocks.empty());
}

TEST(StreamBlockFittingBlocks, EmptyRoutineMapAddsNoBlocks)
{
    std::unordered_map<Fitting_Routines, std::unique_ptr<Routine>> routines;
    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(&routines, &elements);

    EXPECT_EQ(block.elements_to_fit, &elements);
    EXPECT_TRUE(block.fitting_blocks.empty());
}

// ============================================================
// init_fitting_blocks - borrowed raw-pointer overload
// ============================================================

TEST(StreamBlockFittingBlocks, InitFromBorrowedPointerMapStoresThoseExactPointers)
{
    RoiRoutine roi;
    RoiRoutine svd_stand_in;

    std::unordered_map<Fitting_Routines, Routine*> routines;
    routines[Fitting_Routines::ROI] = &roi;
    routines[Fitting_Routines::SVD] = &svd_stand_in;

    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(routines, &elements);

    ASSERT_EQ(block.fitting_blocks.size(), (size_t)2);
    EXPECT_EQ(block.fitting_blocks.at(Fitting_Routines::ROI).fit_routine, &roi);
    EXPECT_EQ(block.fitting_blocks.at(Fitting_Routines::SVD).fit_routine, &svd_stand_in);
    EXPECT_EQ(block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts.size(), (size_t)2);
}

TEST(StreamBlockFittingBlocks, BorrowedOverloadWithEmptyMapAddsNoBlocks)
{
    std::unordered_map<Fitting_Routines, Routine*> routines;
    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(routines, &elements);

    EXPECT_EQ(block.elements_to_fit, &elements);
    EXPECT_TRUE(block.fitting_blocks.empty());
}

TEST(StreamBlockFittingBlocks, ReInitResetsPreviouslyAccumulatedCounts)
{
    RoiRoutine roi;
    std::unordered_map<Fitting_Routines, Routine*> routines;
    routines[Fitting_Routines::ROI] = &roi;

    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(routines, &elements);
    block.fitting_blocks[Fitting_Routines::ROI].fit_counts["Fe"] = 123.0f;

    // _add_fitting_block assigns a fresh Stream_Fitting_Block, so re-init wipes
    // the counts rather than merging them.
    block.init_fitting_blocks(routines, &elements);
    EXPECT_FLOAT_EQ(block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts.at("Fe"), 0.0f);
}

TEST(StreamBlockFittingBlocks, ReInitWithADifferentElementSetReplacesTheKeys)
{
    RoiRoutine roi;
    std::unordered_map<Fitting_Routines, Routine*> routines;
    routines[Fitting_Routines::ROI] = &roi;

    Fit_Element_Map_Dict<float> first = make_element_dict({"Fe", "Cu"});
    Fit_Element_Map_Dict<float> second = make_element_dict({"Zn"});

    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.init_fitting_blocks(routines, &first);
    ASSERT_TRUE(block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts.contains("Fe"));

    block.init_fitting_blocks(routines, &second);
    const auto& counts = block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts;
    EXPECT_FALSE(counts.contains("Fe"));
    EXPECT_FALSE(counts.contains("Cu"));
    EXPECT_TRUE(counts.contains("Zn"));
    EXPECT_TRUE(counts.contains(STR_NUM_ITR));
    EXPECT_EQ(block.elements_to_fit, &second);
}

TEST(StreamBlockFittingBlocks, FittingBlocksCanBePopulatedDirectly)
{
    // The streaming sinks write counts straight into the map without ever
    // calling init_fitting_blocks.
    Stream_Block<float> block(0, 0, 0, 1, 1);
    block.fitting_blocks[Fitting_Routines::ROI].fit_counts["Fe"] = 42.0f;
    block.fitting_blocks[Fitting_Routines::ROI].fit_counts[STR_NUM_ITR] = 7.0f;

    ASSERT_EQ(block.fitting_blocks.size(), (size_t)1);
    EXPECT_FLOAT_EQ(block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts.at("Fe"), 42.0f);
    EXPECT_FLOAT_EQ(block.fitting_blocks.at(Fitting_Routines::ROI).fit_counts.at(STR_NUM_ITR), 7.0f);
}

// ============================================================
// Copy construction
// ============================================================

TEST(StreamBlockCopy, CopyDuplicatesGeometryAndScalars)
{
    Stream_Block<float> source(7, 1, 2, 3, 4, "/dir/", "name.mda");
    source.theta = 33.5f;
    source.optimize_fit_params_preset = fitting::models::Fit_Params_Preset::BATCH_FIT_WITH_TAILS;

    Stream_Block<float> copy(source);

    EXPECT_EQ(copy.detector_number(), 7);
    EXPECT_EQ(copy.row(), (size_t)1);
    EXPECT_EQ(copy.col(), (size_t)2);
    EXPECT_EQ(copy.height(), (size_t)3);
    EXPECT_EQ(copy.width(), (size_t)4);
    EXPECT_FLOAT_EQ(copy.theta, 33.5f);
    EXPECT_EQ(copy.optimize_fit_params_preset,
              fitting::models::Fit_Params_Preset::BATCH_FIT_WITH_TAILS);
}

TEST(StreamBlockCopy, CopyOfABlockWithoutStringsOrSpectraKeepsThemNull)
{
    Stream_Block<float> source(0, 0, 0, 1, 1);
    Stream_Block<float> copy(source);

    EXPECT_EQ(copy.dataset_directory, nullptr);
    EXPECT_EQ(copy.dataset_name, nullptr);
    EXPECT_EQ(copy.spectra, nullptr);
    // A copy always claims ownership; the destructor's null checks make this safe.
    EXPECT_TRUE(copy.del_str_ptr);
}

TEST(StreamBlockCopy, CopyOfABorrowingBlockTakesOwnershipOfItsOwnStrings)
{
    std::string dir = "/shared/dir/";
    std::string name = "shared.mda";

    Stream_Block<float> source(0, 0, 0, 1, 1);
    source.dataset_directory = &dir;
    source.dataset_name = &name;
    ASSERT_FALSE(source.del_str_ptr);

    {
        Stream_Block<float> copy(source);
        EXPECT_TRUE(copy.del_str_ptr);
        EXPECT_NE(copy.dataset_directory, &dir);
        EXPECT_NE(copy.dataset_name, &name);
        EXPECT_EQ(*copy.dataset_directory, dir);
        EXPECT_EQ(*copy.dataset_name, name);
    }

    // The copy going out of scope must not have freed the caller's strings.
    EXPECT_EQ(dir, "/shared/dir/");
    EXPECT_EQ(name, "shared.mda");

    source.dataset_directory = nullptr;
    source.dataset_name = nullptr;
}

TEST(StreamBlockCopy, CopySharesTheBorrowedElementDictAndModelPointers)
{
    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe"});

    Stream_Block<float> source(0, 0, 0, 1, 1, "/dir/", "name.mda");
    source.elements_to_fit = &elements;

    Stream_Block<float> copy(source);

    // These are explicitly non-owning, so they are copied shallowly.
    EXPECT_EQ(copy.elements_to_fit, &elements);
    EXPECT_EQ(copy.model, source.model);
}

TEST(StreamBlockCopy, CopyDeepCopiesTheFittingBlocksMap)
{
    RoiRoutine roi;
    std::unordered_map<Fitting_Routines, Routine*> routines;
    routines[Fitting_Routines::ROI] = &roi;
    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe"});

    Stream_Block<float> source(0, 0, 0, 1, 1, "/dir/", "name.mda");
    source.init_fitting_blocks(routines, &elements);
    source.fitting_blocks[Fitting_Routines::ROI].fit_counts["Fe"] = 5.0f;

    Stream_Block<float> copy(source);

    ASSERT_TRUE(copy.fitting_blocks.contains(Fitting_Routines::ROI));
    EXPECT_FLOAT_EQ(copy.fitting_blocks.at(Fitting_Routines::ROI).fit_counts.at("Fe"), 5.0f);
    // The routine pointer itself is borrowed, so it is shared.
    EXPECT_EQ(copy.fitting_blocks.at(Fitting_Routines::ROI).fit_routine, &roi);

    copy.fitting_blocks[Fitting_Routines::ROI].fit_counts["Fe"] = 99.0f;
    EXPECT_FLOAT_EQ(source.fitting_blocks.at(Fitting_Routines::ROI).fit_counts.at("Fe"), 5.0f);
}

TEST(StreamBlockCopy, CopyLeavesTheSourceFittingBlocksIntact)
{
    // The copy constructor moves a *local* copy of the map into place, so the
    // source map must be untouched afterwards.
    RoiRoutine roi;
    std::unordered_map<Fitting_Routines, Routine*> routines;
    routines[Fitting_Routines::ROI] = &roi;
    routines[Fitting_Routines::NNLS] = &roi;

    Stream_Block<float> source(0, 0, 0, 1, 1, "/dir/", "name.mda");
    source.init_fitting_blocks(routines, nullptr);

    Stream_Block<float> copy(source);

    EXPECT_EQ(source.fitting_blocks.size(), (size_t)2);
    EXPECT_EQ(copy.fitting_blocks.size(), (size_t)2);
}

TEST(StreamBlockCopy, CopiedSpectraIsIndependentOfTheSource)
{
    Stream_Block<double> source(0, 0, 0, 1, 1, "/dir/", "name.mda");
    source.spectra = new Spectra<double>(3, 1.0, 2.0, 100.0, 90.0);
    (*source.spectra) << 1.0, 2.0, 3.0;

    Stream_Block<double> copy(source);

    ASSERT_NE(copy.spectra, nullptr);
    ASSERT_NE(copy.spectra, source.spectra);
    ASSERT_EQ(copy.spectra->size(), 3);
    EXPECT_DOUBLE_EQ((*copy.spectra)[2], 3.0);
    EXPECT_DOUBLE_EQ(copy.spectra->elapsed_livetime(), 1.0);
    EXPECT_DOUBLE_EQ(copy.spectra->input_counts(), 100.0);

    (*source.spectra)[2] = -5.0;
    EXPECT_DOUBLE_EQ((*copy.spectra)[2], 3.0);
}

// ============================================================
// Copy assignment
// ============================================================

TEST(StreamBlockAssign, SelfAssignmentIsANoOp)
{
    Stream_Block<float> block(3, 1, 2, 3, 4, "/dir/", "name.mda");
    block.spectra = new Spectra<float>(2);
    (*block.spectra) << 7.0f, 8.0f;

    std::string* dir_before = block.dataset_directory;
    Spectra<float>* spectra_before = block.spectra;

    Stream_Block<float>& ref = block;
    block = ref;

    EXPECT_EQ(block.dataset_directory, dir_before);
    EXPECT_EQ(block.spectra, spectra_before);
    EXPECT_EQ(*block.dataset_name, "name.mda");
    EXPECT_FLOAT_EQ((*block.spectra)[1], 8.0f);
    EXPECT_EQ(block.detector_number(), 3);
}

TEST(StreamBlockAssign, AssignmentReplacesGeometryStringsAndSpectra)
{
    Stream_Block<float> source(5, 6, 7, 8, 9, "/src/", "src.mda");
    source.spectra = new Spectra<float>(2);
    (*source.spectra) << 1.0f, 2.0f;
    source.theta = 11.0f;

    Stream_Block<float> destination(0, 0, 0, 1, 1, "/old/", "old.mda");
    destination.spectra = new Spectra<float>(4);

    destination = source;

    EXPECT_EQ(destination.detector_number(), 5);
    EXPECT_EQ(destination.row(), (size_t)6);
    EXPECT_EQ(destination.col(), (size_t)7);
    EXPECT_EQ(destination.height(), (size_t)8);
    EXPECT_EQ(destination.width(), (size_t)9);
    EXPECT_FLOAT_EQ(destination.theta, 11.0f);
    EXPECT_NE(destination.dataset_name, source.dataset_name);
    EXPECT_EQ(*destination.dataset_name, "src.mda");
    EXPECT_EQ(*destination.dataset_directory, "/src/");
    ASSERT_NE(destination.spectra, source.spectra);
    ASSERT_EQ(destination.spectra->size(), 2);
    EXPECT_FLOAT_EQ((*destination.spectra)[1], 2.0f);
    EXPECT_TRUE(destination.del_str_ptr);
}

TEST(StreamBlockAssign, AssignmentFromABlockWithNullsClearsTheDestination)
{
    Stream_Block<float> source(1, 0, 0, 1, 1);  // no strings, no spectra

    Stream_Block<float> destination(0, 0, 0, 1, 1, "/old/", "old.mda");
    destination.spectra = new Spectra<float>(2);

    destination = source;

    EXPECT_EQ(destination.dataset_directory, nullptr);
    EXPECT_EQ(destination.dataset_name, nullptr);
    EXPECT_EQ(destination.spectra, nullptr);
    EXPECT_TRUE(destination.del_str_ptr);
}

TEST(StreamBlockAssign, AssignmentOntoABorrowingBlockDoesNotFreeTheBorrowedStrings)
{
    std::string dir = "/borrowed/";
    std::string name = "borrowed.mda";

    Stream_Block<float> source(2, 0, 0, 1, 1, "/src/", "src.mda");

    {
        Stream_Block<float> destination(0, 0, 0, 1, 1);
        destination.dataset_directory = &dir;
        destination.dataset_name = &name;
        ASSERT_FALSE(destination.del_str_ptr);

        destination = source;

        EXPECT_NE(destination.dataset_directory, &dir);
        EXPECT_EQ(*destination.dataset_name, "src.mda");
    }

    // The borrowed stack strings survived both the assignment and the scope exit.
    EXPECT_EQ(dir, "/borrowed/");
    EXPECT_EQ(name, "borrowed.mda");
}

TEST(StreamBlockAssign, AssignmentCopiesFittingBlocksIndependently)
{
    RoiRoutine roi;
    std::unordered_map<Fitting_Routines, Routine*> routines;
    routines[Fitting_Routines::NNLS] = &roi;

    Stream_Block<float> source(0, 0, 0, 1, 1, "/src/", "src.mda");
    source.init_fitting_blocks(routines, nullptr);
    source.fitting_blocks[Fitting_Routines::NNLS].fit_counts[STR_NUM_ITR] = 12.0f;

    Stream_Block<float> destination;
    destination = source;

    ASSERT_TRUE(destination.fitting_blocks.contains(Fitting_Routines::NNLS));
    EXPECT_FLOAT_EQ(destination.fitting_blocks.at(Fitting_Routines::NNLS).fit_counts.at(STR_NUM_ITR), 12.0f);

    destination.fitting_blocks[Fitting_Routines::NNLS].fit_counts[STR_NUM_ITR] = 1.0f;
    EXPECT_FLOAT_EQ(source.fitting_blocks.at(Fitting_Routines::NNLS).fit_counts.at(STR_NUM_ITR), 12.0f);
}

TEST(StreamBlockAssign, ChainedAssignmentWorks)
{
    Stream_Block<float> source(9, 1, 1, 2, 2, "/src/", "src.mda");
    Stream_Block<float> a;
    Stream_Block<float> b;

    a = b = source;

    EXPECT_EQ(a.detector_number(), 9);
    EXPECT_EQ(b.detector_number(), 9);
    EXPECT_EQ(*a.dataset_name, "src.mda");
    EXPECT_NE(a.dataset_name, b.dataset_name);
}

// ============================================================
// Ownership / destruction
// ============================================================

TEST(StreamBlockOwnership, DestructorDeletesTheSpectraItHolds)
{
    const int before = TrackedSpectra::destruction_count;
    {
        Stream_Block<float> block(0, 0, 0, 1, 1);
        block.spectra = new TrackedSpectra(4);
    }
    EXPECT_EQ(TrackedSpectra::destruction_count, before + 1);
}

TEST(StreamBlockOwnership, DestructorHandlesANullSpectra)
{
    const int before = TrackedSpectra::destruction_count;
    {
        Stream_Block<float> block(0, 0, 0, 1, 1);
    }
    EXPECT_EQ(TrackedSpectra::destruction_count, before);
}

TEST(StreamBlockOwnership, AssignmentDeletesTheReplacedSpectra)
{
    const int before = TrackedSpectra::destruction_count;
    {
        Stream_Block<float> source(0, 0, 0, 1, 1, "/src/", "src.mda");

        Stream_Block<float> destination(0, 0, 0, 1, 1, "/old/", "old.mda");
        destination.spectra = new TrackedSpectra(2);

        destination = source;
        EXPECT_EQ(TrackedSpectra::destruction_count, before + 1);
    }
    // No further TrackedSpectra destruction: the copy made by operator= is a
    // plain Spectra (the subclass is sliced away).
    EXPECT_EQ(TrackedSpectra::destruction_count, before + 1);
}

TEST(StreamBlockOwnership, CopyingSlicesASubclassedSpectraIntoAPlainSpectra)
{
    const int before = TrackedSpectra::destruction_count;
    {
        Stream_Block<float> source(0, 0, 0, 1, 1, "/src/", "src.mda");
        source.spectra = new TrackedSpectra(2);
        (*source.spectra) << 3.0f, 4.0f;

        Stream_Block<float> copy(source);
        // Values survive the slice even though the dynamic type does not.
        EXPECT_FLOAT_EQ((*copy.spectra)[1], 4.0f);
        EXPECT_EQ(TrackedSpectra::destruction_count, before);
    }
    // Only the source's TrackedSpectra is destroyed as such.
    EXPECT_EQ(TrackedSpectra::destruction_count, before + 1);
}

TEST(StreamBlockOwnership, BorrowedStringsAreNotFreedByTheDestructor)
{
    std::string dir = "/not/owned/";
    std::string name = "not_owned.mda";
    {
        Stream_Block<float> block(0, 0, 0, 1, 1);
        block.dataset_directory = &dir;
        block.dataset_name = &name;
        ASSERT_FALSE(block.del_str_ptr);
        EXPECT_NE(block.dataset_hash(), (size_t)-1);
    }
    EXPECT_EQ(dir, "/not/owned/");
    EXPECT_EQ(name, "not_owned.mda");
}

TEST(StreamBlockOwnership, SharedPtrBlocksDestroyExactlyOnce)
{
    const int before = TrackedSpectra::destruction_count;
    {
        Stream_Block_Ptr<float> block = std::make_shared<Stream_Block<float>>(0, 0, 0, 1, 1, "/d/", "n");
        block->spectra = new TrackedSpectra(2);
        Stream_Block_Ptr<float> alias = block;
        block.reset();
        EXPECT_EQ(TrackedSpectra::destruction_count, before);  // alias still holds it
    }
    EXPECT_EQ(TrackedSpectra::destruction_count, before + 1);
}

TEST(StreamBlockOwnership, ElementsToFitIsNeverOwned)
{
    // ~Stream_Block only nulls elements_to_fit; the dict must outlive the block
    // and must still be usable afterwards.
    Fit_Element_Map_Dict<float> elements = make_element_dict({"Fe", "Cu"});
    {
        Stream_Block<float> block(0, 0, 0, 1, 1);
        block.elements_to_fit = &elements;
    }
    EXPECT_EQ(elements.size(), (size_t)2);
    EXPECT_TRUE(elements.contains("Fe"));
}
