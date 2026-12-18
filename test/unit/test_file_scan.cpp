// Unit tests for io::file::File_Scan (src/io/file/file_scan.{h,cpp})
//
// File_Scan is a process-wide singleton whose accessors return members that are
// only refreshed by populate_netcdf_hdf5_files(). Every test therefore builds
// its own directory tree under temp_directory_path() and re-populates, so test
// order does not matter.

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <regex>
#include <string>
#include <vector>

#include "io/file/file_scan.h"

namespace fs = std::filesystem;

// ============================================================
// Helpers
// ============================================================

static bool contains_name(const std::vector<std::string>& v, const std::string& name)
{
    return std::find(v.begin(), v.end(), name) != v.end();
}

// ============================================================
// Fixture
// ============================================================

class File_Scan_Test : public ::testing::Test
{
protected:
    fs::path tmp_dir;

    void SetUp() override
    {
        tmp_dir = fs::temp_directory_path() / "xrf_file_scan_tests";
        std::error_code ec;
        fs::remove_all(tmp_dir, ec);
        fs::create_directories(tmp_dir);
    }

    void TearDown() override
    {
        // Leave the singleton pointed at an empty directory so a later test
        // cannot observe this test's results through the accessors.
        fs::path empty_dir = tmp_dir / "teardown_empty";
        std::error_code ec;
        fs::create_directories(empty_dir, ec);
        scan()->populate_netcdf_hdf5_files(empty_dir.string());
        fs::remove_all(tmp_dir, ec);
    }

    static io::file::File_Scan* scan()
    {
        return io::file::File_Scan::inst();
    }

    fs::path mkdir_p(const std::string& rel) const
    {
        fs::path p = tmp_dir / rel;
        fs::create_directories(p);
        return p;
    }

    // Create a file with `bytes` bytes of content.
    void touch(const fs::path& dir, const std::string& name, size_t bytes = 1) const
    {
        fs::create_directories(dir);
        std::ofstream out((dir / name).string(), std::ios::binary);
        out << std::string(bytes, 'x');
    }

    // Path string with a trailing separator, as the production code expects.
    static std::string with_sep(const fs::path& p)
    {
        std::string s = p.string();
        if (s.empty() || s.back() != static_cast<char>(DIR_END_CHAR))
        {
            s += static_cast<char>(DIR_END_CHAR);
        }
        return s;
    }
};

// ============================================================
// Singleton
// ============================================================

TEST_F(File_Scan_Test, Inst_ReturnsSameNonNullInstance)
{
    io::file::File_Scan* a = io::file::File_Scan::inst();
    io::file::File_Scan* b = io::file::File_Scan::inst();
    ASSERT_NE(a, nullptr);
    EXPECT_EQ(a, b);
}

// ============================================================
// compare_file_size
// ============================================================

TEST_F(File_Scan_Test, CompareFileSize_OrdersLargestFirst)
{
    io::file::file_name_size big("big.mda", 100);
    io::file::file_name_size small("small.mda", 10);

    EXPECT_TRUE(io::file::compare_file_size(big, small));
    EXPECT_FALSE(io::file::compare_file_size(small, big));
    // Strict ordering: equal sizes compare false both ways.
    EXPECT_FALSE(io::file::compare_file_size(big, big));
}

TEST_F(File_Scan_Test, FileNameSize_StoresBothFields)
{
    io::file::file_name_size f("a_0.nc", 42);
    EXPECT_EQ(f.filename, "a_0.nc");
    EXPECT_EQ(f.total_rank_size, 42);
}

// ============================================================
// find_all_dataset_files_by_ext
// ============================================================

TEST_F(File_Scan_Test, FindByExt_MatchesOnlyTheGivenSuffix)
{
    fs::path d = mkdir_p("by_ext");
    touch(d, "scan_0001_0.nc");
    touch(d, "scan_0002_0.nc");
    touch(d, "scan_0001_1.nc");   // different suffix
    touch(d, "scan_0001_0.h5");   // different extension
    touch(d, "notes.txt");

    auto found = scan()->find_all_dataset_files_by_ext(d.string(), "_0.nc");
    EXPECT_EQ(found.size(), 2u);
    EXPECT_TRUE(contains_name(found, "scan_0001_0.nc"));
    EXPECT_TRUE(contains_name(found, "scan_0002_0.nc"));
    EXPECT_FALSE(contains_name(found, "scan_0001_1.nc"));
    EXPECT_FALSE(contains_name(found, "scan_0001_0.h5"));
}

TEST_F(File_Scan_Test, FindByExt_SameStemDifferentSuffixes_AreSeparated)
{
    fs::path d = mkdir_p("same_stem");
    touch(d, "dataset_0.nc");
    touch(d, "dataset_1.nc");
    touch(d, "dataset_0.h5");
    touch(d, "dataset_0.hdf5");

    auto nc0   = scan()->find_all_dataset_files_by_ext(d.string(), "_0.nc");
    auto nc1   = scan()->find_all_dataset_files_by_ext(d.string(), "_1.nc");
    auto h5    = scan()->find_all_dataset_files_by_ext(d.string(), "_0.h5");
    auto hdf5  = scan()->find_all_dataset_files_by_ext(d.string(), "_0.hdf5");

    ASSERT_EQ(nc0.size(), 1u);
    EXPECT_EQ(nc0[0], "dataset_0.nc");
    ASSERT_EQ(nc1.size(), 1u);
    EXPECT_EQ(nc1[0], "dataset_1.nc");
    ASSERT_EQ(h5.size(), 1u);
    EXPECT_EQ(h5[0], "dataset_0.h5");
    ASSERT_EQ(hdf5.size(), 1u);
    EXPECT_EQ(hdf5[0], "dataset_0.hdf5");
}

TEST_F(File_Scan_Test, FindByExt_SuffixMustBeAtTheEnd)
{
    fs::path d = mkdir_p("midmatch");
    touch(d, "a_0.nc.bak");   // contains "_0.nc" but not at the end

    auto found = scan()->find_all_dataset_files_by_ext(d.string(), "_0.nc");
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindByExt_IgnoresDirectoriesEvenWhenTheNameMatches)
{
    fs::path d = mkdir_p("dir_vs_file");
    fs::create_directories(d / "looks_like_0.nc");
    touch(d, "real_0.nc");

    auto found = scan()->find_all_dataset_files_by_ext(d.string(), "_0.nc");
    ASSERT_EQ(found.size(), 1u);
    EXPECT_EQ(found[0], "real_0.nc");
}

TEST_F(File_Scan_Test, FindByExt_DoesNotRecurseIntoSubdirectories)
{
    fs::path d   = mkdir_p("outer");
    fs::path sub = mkdir_p("outer/inner");
    touch(d, "top_0.nc");
    touch(sub, "nested_0.nc");

    auto found = scan()->find_all_dataset_files_by_ext(d.string(), "_0.nc");
    ASSERT_EQ(found.size(), 1u);
    EXPECT_EQ(found[0], "top_0.nc");
}

TEST_F(File_Scan_Test, FindByExt_EmptyDirectory_ReturnsEmpty)
{
    fs::path d = mkdir_p("empty");
    auto found = scan()->find_all_dataset_files_by_ext(d.string(), "_0.nc");
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindByExt_MissingDirectory_ReturnsEmptyWithoutThrowing)
{
    std::string missing = (tmp_dir / "no_such_directory").string();
    std::vector<std::string> found;
    ASSERT_NO_THROW(found = scan()->find_all_dataset_files_by_ext(missing, "_0.nc"));
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindByExt_PathThatIsAFile_ReturnsEmpty)
{
    fs::path d = mkdir_p("file_as_dir");
    touch(d, "plain_0.nc");
    auto found = scan()->find_all_dataset_files_by_ext((d / "plain_0.nc").string(), "_0.nc");
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindByExt_NamesOfFourCharsOrFewerAreNeverReturned)
{
    // The implementation requires fname.size() > 4.
    fs::path d = mkdir_p("short_names");
    touch(d, "a.nc");   // 4 chars - skipped by the size guard
    touch(d, "ab.nc");  // 5 chars - eligible

    auto found = scan()->find_all_dataset_files_by_ext(d.string(), ".nc");
    ASSERT_EQ(found.size(), 1u);
    EXPECT_EQ(found[0], "ab.nc");
}

TEST_F(File_Scan_Test, FindByExt_EmptySearchString_MatchesEveryEligibleFile)
{
    fs::path d = mkdir_p("empty_search");
    touch(d, "alpha.txt");
    touch(d, "beta.bin");

    // rfind("") == size(), and size() - 0 == size(), so every name > 4 chars matches.
    auto found = scan()->find_all_dataset_files_by_ext(d.string(), "");
    EXPECT_EQ(found.size(), 2u);
}

// find_all_dataset_files_by_ext tests
//     fname.rfind(search_str) == fname.size() - search_str_size
// When search_str was longer than fname, the right-hand side underflowed to
// SIZE_MAX, which is also std::string::npos - the value rfind() returns when
// there is no match. The two compared equal and a non-matching file was
// reported as a hit. The loop now guards with fname.size() >= search_str_size
// (alongside the pre-existing fname.size() > 4 minimum-name-length rule).
TEST_F(File_Scan_Test, FindByExt_SearchStringLongerThanName_NoFalsePositive)
{
    fs::path d = mkdir_p("longer_search");
    touch(d, "abcde");   // 5 chars, so the > 4 guard does not hide the result

    // "abcde" does not end with "zabcde", so this must be empty.
    auto one_longer = scan()->find_all_dataset_files_by_ext(d.string(), "zabcde");
    EXPECT_TRUE(one_longer.empty()) << "size_t underflow made npos compare equal";

    // ...and the same holds when the search string is much longer.
    auto much_longer = scan()->find_all_dataset_files_by_ext(
        d.string(), "wwwwwwwwwwwwwwwwwwwwzabcde");
    EXPECT_TRUE(much_longer.empty());

    // A name that really does end with the search string is still found.
    touch(d, "zabcde");
    auto real_hit = scan()->find_all_dataset_files_by_ext(d.string(), "zabcde");
    ASSERT_EQ(real_hit.size(), 1u);
    EXPECT_EQ(real_hit[0], "zabcde");
}

// find_all_dataset_files_by_list had the same underflow in its per-suffix loop
// and got the equivalent guard (a continue when fname.size() < suffix size).
TEST_F(File_Scan_Test, FindByList_SearchStringLongerThanName_NoFalsePositive)
{
    fs::path d = mkdir_p("by_list_longer_search");
    touch(d, "abcde");
    touch(d, "run_0.nc");

    std::vector<std::string> search = { "zabcde", "_0.nc" };
    auto found = scan()->find_all_dataset_files_by_list(d.string(), search);
    ASSERT_EQ(found.size(), 1u) << "size_t underflow made npos compare equal";
    EXPECT_EQ(found[0], "run_0.nc");
}

// ============================================================
// find_all_dataset_files_by_list
// ============================================================

TEST_F(File_Scan_Test, FindByList_MatchesAnySuffixInTheList)
{
    fs::path d = mkdir_p("by_list");
    touch(d, "run_0.nc");
    touch(d, "run_0.hdf5");
    touch(d, "run_0.emd");
    touch(d, "run_notes.txt");

    std::vector<std::string> search = { "_0.nc", "_0.hdf5" };
    auto found = scan()->find_all_dataset_files_by_list(d.string(), search);
    EXPECT_EQ(found.size(), 2u);
    EXPECT_TRUE(contains_name(found, "run_0.nc"));
    EXPECT_TRUE(contains_name(found, "run_0.hdf5"));
    EXPECT_FALSE(contains_name(found, "run_0.emd"));
}

TEST_F(File_Scan_Test, FindByList_EmptySearchList_ReturnsEmpty)
{
    fs::path d = mkdir_p("by_list_empty_search");
    touch(d, "run_0.nc");

    std::vector<std::string> search;
    auto found = scan()->find_all_dataset_files_by_list(d.string(), search);
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindByList_DuplicateSuffixes_YieldDuplicateHits)
{
    fs::path d = mkdir_p("by_list_dupes");
    touch(d, "run_0.nc");

    std::vector<std::string> search = { "_0.nc", "_0.nc" };
    auto found = scan()->find_all_dataset_files_by_list(d.string(), search);
    EXPECT_EQ(found.size(), 2u) << "the loop pushes once per matching search string";
}

TEST_F(File_Scan_Test, FindByList_MissingDirectory_ReturnsEmpty)
{
    std::vector<std::string> search = { "_0.nc" };
    std::vector<std::string> found;
    ASSERT_NO_THROW(found = scan()->find_all_dataset_files_by_list(
        (tmp_dir / "absent").string(), search));
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindByList_DoesNotFilterOutDirectories)
{
    // Unlike find_all_dataset_files_by_ext this overload has no DT_REG check,
    // so a directory whose name matches is returned too.
    fs::path d = mkdir_p("by_list_dirs");
    fs::create_directories(d / "subdir_0.nc");
    touch(d, "file_0.nc");

    std::vector<std::string> search = { "_0.nc" };
    auto found = scan()->find_all_dataset_files_by_list(d.string(), search);
    EXPECT_EQ(found.size(), 2u);
    EXPECT_TRUE(contains_name(found, "subdir_0.nc"));
    EXPECT_TRUE(contains_name(found, "file_0.nc"));
}

// ============================================================
// find_all_dataset_files (prefix match)
// ============================================================

TEST_F(File_Scan_Test, FindAll_MatchesPrefixNotSuffix)
{
    fs::path d = mkdir_p("prefix");
    touch(d, "2xfm_0001.mda");
    touch(d, "2xfm_0002.mda");
    touch(d, "other_0001.mda");

    auto found = scan()->find_all_dataset_files(d.string(), "2xfm");
    EXPECT_EQ(found.size(), 2u);
    EXPECT_TRUE(contains_name(found, "2xfm_0001.mda"));
    EXPECT_TRUE(contains_name(found, "2xfm_0002.mda"));
    EXPECT_FALSE(contains_name(found, "other_0001.mda"));
}

TEST_F(File_Scan_Test, FindAll_ExactNameMatches)
{
    fs::path d = mkdir_p("prefix_exact");
    touch(d, "abc");
    touch(d, "abcd");

    auto found = scan()->find_all_dataset_files(d.string(), "abc");
    EXPECT_EQ(found.size(), 2u);
}

TEST_F(File_Scan_Test, FindAll_SearchStringLongerThanName_NoMatch)
{
    fs::path d = mkdir_p("prefix_long");
    touch(d, "ab");

    auto found = scan()->find_all_dataset_files(d.string(), "abcdef");
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindAll_EmptySearchString_MatchesEverything)
{
    fs::path d = mkdir_p("prefix_empty");
    touch(d, "one.mda");
    touch(d, "two.mda");

    auto found = scan()->find_all_dataset_files(d.string(), "");
    EXPECT_EQ(found.size(), 2u);
}

TEST_F(File_Scan_Test, FindAll_SkipsDirectories)
{
    fs::path d = mkdir_p("prefix_dirs");
    fs::create_directories(d / "pre_dir");
    touch(d, "pre_file.mda");

    auto found = scan()->find_all_dataset_files(d.string(), "pre");
    ASSERT_EQ(found.size(), 1u);
    EXPECT_EQ(found[0], "pre_file.mda");
}

TEST_F(File_Scan_Test, FindAll_MissingDirectory_ReturnsEmpty)
{
    std::vector<std::string> found;
    ASSERT_NO_THROW(found = scan()->find_all_dataset_files((tmp_dir / "nope").string(), "x"));
    EXPECT_TRUE(found.empty());
}

TEST_F(File_Scan_Test, FindAll_EmptyDirectory_ReturnsEmpty)
{
    fs::path d = mkdir_p("prefix_empty_dir");
    auto found = scan()->find_all_dataset_files(d.string(), "x");
    EXPECT_TRUE(found.empty());
}

// ============================================================
// find_all_dirs
// ============================================================

TEST_F(File_Scan_Test, FindAllDirs_NonRecursive_ListsImmediateChildren)
{
    fs::path d = mkdir_p("dirs");
    mkdir_p("dirs/alpha");
    mkdir_p("dirs/beta");
    mkdir_p("dirs/alpha/deep");
    touch(d, "a_file.txt");

    std::vector<std::regex> ignore;
    auto dirs = scan()->find_all_dirs(with_sep(d), ignore, false);
    EXPECT_EQ(dirs.size(), 2u);
    EXPECT_TRUE(contains_name(dirs, "alpha"));
    EXPECT_TRUE(contains_name(dirs, "beta"));
    EXPECT_FALSE(contains_name(dirs, "deep"));
    EXPECT_FALSE(contains_name(dirs, "a_file.txt"));
}

TEST_F(File_Scan_Test, FindAllDirs_SkipsDotAndDotDot)
{
    fs::path d = mkdir_p("dots");
    mkdir_p("dots/only");

    std::vector<std::regex> ignore;
    auto dirs = scan()->find_all_dirs(with_sep(d), ignore, false);
    ASSERT_EQ(dirs.size(), 1u);
    EXPECT_EQ(dirs[0], "only");
    EXPECT_FALSE(contains_name(dirs, "."));
    EXPECT_FALSE(contains_name(dirs, ".."));
}

TEST_F(File_Scan_Test, FindAllDirs_Recursive_IncludesNested)
{
    fs::path d = mkdir_p("rec");
    mkdir_p("rec/one");
    mkdir_p("rec/one/two");

    std::vector<std::regex> ignore;
    auto dirs = scan()->find_all_dirs(with_sep(d), ignore, true);
    EXPECT_TRUE(contains_name(dirs, "one"));
    EXPECT_TRUE(contains_name(dirs, "two"));
    EXPECT_EQ(dirs.size(), 2u);
}

TEST_F(File_Scan_Test, FindAllDirs_IgnoreListSkipsMatchesAndTheirChildren)
{
    fs::path d = mkdir_p("ign");
    mkdir_p("ign/keep");
    mkdir_p("ign/output");
    mkdir_p("ign/output/buried");

    std::vector<std::regex> ignore = { std::regex("output") };
    auto dirs = scan()->find_all_dirs(with_sep(d), ignore, true);
    EXPECT_TRUE(contains_name(dirs, "keep"));
    EXPECT_FALSE(contains_name(dirs, "output"));
    EXPECT_FALSE(contains_name(dirs, "buried"))
        << "children of an ignored directory must not be walked";
}

TEST_F(File_Scan_Test, FindAllDirs_IgnoreRegexMustMatchWholeName)
{
    fs::path d = mkdir_p("ign_whole");
    mkdir_p("ign_whole/output_backup");

    // regex_match requires a full match, so a partial pattern does not ignore.
    std::vector<std::regex> ignore = { std::regex("output") };
    auto dirs = scan()->find_all_dirs(with_sep(d), ignore, false);
    EXPECT_TRUE(contains_name(dirs, "output_backup"));

    std::vector<std::regex> ignore_all = { std::regex("output.*") };
    auto dirs2 = scan()->find_all_dirs(with_sep(d), ignore_all, false);
    EXPECT_FALSE(contains_name(dirs2, "output_backup"));
}

TEST_F(File_Scan_Test, FindAllDirs_EmptyDirectory_ReturnsEmpty)
{
    fs::path d = mkdir_p("dirs_empty");
    std::vector<std::regex> ignore;
    auto dirs = scan()->find_all_dirs(with_sep(d), ignore, true);
    EXPECT_TRUE(dirs.empty());
}

TEST_F(File_Scan_Test, FindAllDirs_MissingDirectory_ReturnsEmpty)
{
    std::vector<std::regex> ignore;
    std::vector<std::string> dirs;
    ASSERT_NO_THROW(dirs = scan()->find_all_dirs(with_sep(tmp_dir / "gone"), ignore, true));
    EXPECT_TRUE(dirs.empty());
}

TEST_F(File_Scan_Test, FindAllDirs_WithoutTrailingSeparator_RecursionFindsNothingDeeper)
{
    // The recursive call concatenates dataset_directory + d_name with no
    // separator, so callers must pass a path that already ends in one.
    fs::path d = mkdir_p("no_sep");
    mkdir_p("no_sep/child");
    mkdir_p("no_sep/child/grand");

    std::vector<std::regex> ignore;
    auto dirs = scan()->find_all_dirs(d.string(), ignore, true);
    EXPECT_TRUE(contains_name(dirs, "child"));
    EXPECT_FALSE(contains_name(dirs, "grand"));
}

// ============================================================
// sort_dataset_files_by_size
// ============================================================

TEST_F(File_Scan_Test, SortBySize_NonMdaFiles_LargestFirst)
{
    fs::path d = mkdir_p("sortsz");
    touch(d, "small.nc", 10);
    touch(d, "huge.nc", 5000);
    touch(d, "medium.nc", 500);

    std::vector<std::string> files = { "small.nc", "huge.nc", "medium.nc" };
    scan()->sort_dataset_files_by_size(d.string(), &files);

    ASSERT_EQ(files.size(), 3u);
    EXPECT_EQ(files[0], "huge.nc");
    EXPECT_EQ(files[1], "medium.nc");
    EXPECT_EQ(files[2], "small.nc");
}

TEST_F(File_Scan_Test, SortBySize_EmptyListIsUntouched)
{
    fs::path d = mkdir_p("sortsz_empty");
    std::vector<std::string> files;
    ASSERT_NO_THROW(scan()->sort_dataset_files_by_size(d.string(), &files));
    EXPECT_TRUE(files.empty());
}

TEST_F(File_Scan_Test, SortBySize_UnreadableMdaEntriesAreDropped)
{
    // .mda names are routed through mda_get_multiplied_dims, which returns -1
    // for a file that is not a valid MDA. Those entries never make the list,
    // but the list is only rewritten when at least one entry survived.
    fs::path d = mkdir_p("sortsz_mda");
    fs::path mda_sub = mkdir_p("sortsz_mda/mda");
    touch(mda_sub, "bogus.mda", 32);
    touch(d, "real.nc", 100);

    std::vector<std::string> files = { "bogus.mda", "real.nc" };
    ASSERT_NO_THROW(scan()->sort_dataset_files_by_size(d.string(), &files));
    ASSERT_EQ(files.size(), 1u);
    EXPECT_EQ(files[0], "real.nc");
}

TEST_F(File_Scan_Test, SortBySize_AllEntriesUnreadable_LeavesListUnchanged)
{
    fs::path d = mkdir_p("sortsz_none");
    fs::path mda_sub = mkdir_p("sortsz_none/mda");
    touch(mda_sub, "bogus.mda", 32);

    std::vector<std::string> files = { "bogus.mda" };
    ASSERT_NO_THROW(scan()->sort_dataset_files_by_size(d.string(), &files));
    EXPECT_EQ(files.size(), 1u) << "list is only cleared when something was measured";
    EXPECT_EQ(files[0], "bogus.mda");
}

TEST_F(File_Scan_Test, SortBySize_MissingNonMdaFile_IsDropped)
{
    fs::path d = mkdir_p("sortsz_missing");
    touch(d, "present.nc", 50);

    std::vector<std::string> files = { "present.nc", "absent.nc" };
    scan()->sort_dataset_files_by_size(d.string(), &files);
    ASSERT_EQ(files.size(), 1u);
    EXPECT_EQ(files[0], "present.nc");
}

// sort_dataset_files_by_size used to do
//     itr.compare(itr.length() - ending.length(), ending.length(), ".mda")
// without first checking that itr is at least 4 characters long. For a shorter
// name, itr.length() - 4 wrapped around and std::string::compare threw
// std::out_of_range out of the function. The length is now checked first, so a
// name shorter than the ending is simply treated as a non-.mda file.
TEST_F(File_Scan_Test, SortBySize_NameShorterThanDotMda_IsHandledAsNonMda)
{
    fs::path d = mkdir_p("sortsz_short_name");
    touch(d, "ab", 2);

    std::vector<std::string> files = { "ab" };
    ASSERT_NO_THROW(scan()->sort_dataset_files_by_size(d.string(), &files));

    // "ab" is not a .mda, so it is measured by file size and survives.
    ASSERT_EQ(files.size(), 1u);
    EXPECT_EQ(files[0], "ab");
}

TEST_F(File_Scan_Test, SortBySize_ShortNamesSortAlongsideNormalOnes)
{
    fs::path d = mkdir_p("sortsz_short_mixed");
    touch(d, "ab", 7);
    touch(d, "c", 900);
    touch(d, "medium.nc", 100);

    std::vector<std::string> files = { "ab", "medium.nc", "c" };
    ASSERT_NO_THROW(scan()->sort_dataset_files_by_size(d.string(), &files));

    ASSERT_EQ(files.size(), 3u);
    EXPECT_EQ(files[0], "c");
    EXPECT_EQ(files[1], "medium.nc");
    EXPECT_EQ(files[2], "ab");
}

// ============================================================
// populate_netcdf_hdf5_files and the accessors
// ============================================================

TEST_F(File_Scan_Test, Populate_FillsEachCategoryFromItsOwnSubdirectory)
{
    fs::path root = mkdir_p("dataset");
    fs::path fly  = mkdir_p("dataset/flyXRF");
    fs::path xrf  = mkdir_p("dataset/XRF");
    fs::path flyh5 = mkdir_p("dataset/flyXRF.h5");
    fs::path tetra = mkdir_p("dataset/tetramm");

    touch(fly,  "scan1_0.nc");        // netcdf
    touch(xrf,  "scan2_0.nc");        // netcdf (second source)
    touch(fly,  "scan1_001.nc");      // bnp netcdf
    touch(flyh5, "scan1_0.h5");       // hdf
    touch(fly,  "scan1_0.hdf5");      // xspress
    touch(fly,  "scan1_1.hdf5");      // xspress
    touch(tetra, "scan1_0.nc");       // tetramm
    touch(root, "image1.emd");        // emd lives at the root

    scan()->populate_netcdf_hdf5_files(root.string());

    EXPECT_EQ(scan()->netcdf_files().size(), 2u);
    EXPECT_TRUE(contains_name(scan()->netcdf_files(), "scan1_0.nc"));
    EXPECT_TRUE(contains_name(scan()->netcdf_files(), "scan2_0.nc"));

    ASSERT_EQ(scan()->bnp_netcdf_files().size(), 1u);
    EXPECT_EQ(scan()->bnp_netcdf_files()[0], "scan1_001.nc");

    ASSERT_EQ(scan()->hdf_files().size(), 1u);
    EXPECT_EQ(scan()->hdf_files()[0], "scan1_0.h5");

    EXPECT_EQ(scan()->hdf_xspress_files().size(), 2u);
    EXPECT_TRUE(contains_name(scan()->hdf_xspress_files(), "scan1_0.hdf5"));
    EXPECT_TRUE(contains_name(scan()->hdf_xspress_files(), "scan1_1.hdf5"));

    ASSERT_EQ(scan()->hdf_emd_files().size(), 1u);
    EXPECT_EQ(scan()->hdf_emd_files()[0], "image1.emd");

    ASSERT_EQ(scan()->netcdf_tetramm_files().size(), 1u);
    EXPECT_EQ(scan()->netcdf_tetramm_files()[0], "scan1_0.nc");

    // 2 netcdf + 1 bnp + 1 hdf + 2 xspress + 1 emd + 1 tetramm
    EXPECT_EQ(scan()->get_total_count(), 8u);
}

TEST_F(File_Scan_Test, Populate_AcceptsPathWithTrailingSeparator)
{
    fs::path root = mkdir_p("trailing");
    fs::path fly  = mkdir_p("trailing/flyXRF");
    touch(fly, "scan_0.nc");

    scan()->populate_netcdf_hdf5_files(with_sep(root));
    ASSERT_EQ(scan()->netcdf_files().size(), 1u);
    EXPECT_EQ(scan()->netcdf_files()[0], "scan_0.nc");
}

TEST_F(File_Scan_Test, Populate_AcceptsForwardSlashesAndNormalizes)
{
    fs::path root = mkdir_p("slashes");
    fs::path fly  = mkdir_p("slashes/flyXRF");
    touch(fly, "scan_0.nc");

    std::string forward = root.string();
    std::replace(forward.begin(), forward.end(), '\\', '/');

    scan()->populate_netcdf_hdf5_files(forward);
    ASSERT_EQ(scan()->netcdf_files().size(), 1u);
}

TEST_F(File_Scan_Test, Populate_EmptyDataset_ClearsEverything)
{
    // First fill the singleton...
    fs::path root = mkdir_p("filled");
    fs::path fly  = mkdir_p("filled/flyXRF");
    touch(fly, "scan_0.nc");
    scan()->populate_netcdf_hdf5_files(root.string());
    ASSERT_GT(scan()->get_total_count(), 0u);

    // ...then point it at an empty tree and confirm the old state is gone.
    fs::path empty_root = mkdir_p("filled_empty");
    scan()->populate_netcdf_hdf5_files(empty_root.string());
    EXPECT_TRUE(scan()->netcdf_files().empty());
    EXPECT_TRUE(scan()->bnp_netcdf_files().empty());
    EXPECT_TRUE(scan()->hdf_files().empty());
    EXPECT_TRUE(scan()->hdf_xspress_files().empty());
    EXPECT_TRUE(scan()->hdf_emd_files().empty());
    EXPECT_EQ(scan()->get_total_count(), 0u);
}

TEST_F(File_Scan_Test, Populate_MissingDirectory_LeavesCountersAtZero)
{
    ASSERT_NO_THROW(scan()->populate_netcdf_hdf5_files((tmp_dir / "never_made").string()));
    EXPECT_EQ(scan()->get_total_count(), 0u);
}

TEST_F(File_Scan_Test, Populate_IsIdempotentAndDoesNotAccumulate)
{
    fs::path root = mkdir_p("idem");
    fs::path fly  = mkdir_p("idem/flyXRF");
    touch(fly, "scan_0.nc");
    touch(fly, "scan_0.hdf5");

    scan()->populate_netcdf_hdf5_files(root.string());
    size_t first = scan()->get_total_count();
    scan()->populate_netcdf_hdf5_files(root.string());
    EXPECT_EQ(scan()->get_total_count(), first)
        << "repeated populate must not append to the xspress list";
}

TEST_F(File_Scan_Test, EdfFiles_AlwaysEmpty_PopulationIsCommentedOut)
{
    fs::path root = mkdir_p("edf_root");
    fs::path edf  = mkdir_p("edf_root/edf");
    touch(edf, "frame_0000.edf");

    scan()->populate_netcdf_hdf5_files(root.string());
    EXPECT_TRUE(scan()->edf_files().empty());
}

TEST_F(File_Scan_Test, Populate_NetcdfTetrammIsNotClearedByPopulate)
{
    // populate_netcdf_hdf5_files() clears five vectors but reassigns
    // _netcdf_tetramm_files, so the value always reflects the last call.
    fs::path root1 = mkdir_p("t1");
    mkdir_p("t1/tetramm");
    touch(tmp_dir / "t1/tetramm", "a_0.nc");
    scan()->populate_netcdf_hdf5_files(root1.string());
    ASSERT_EQ(scan()->netcdf_tetramm_files().size(), 1u);

    fs::path root2 = mkdir_p("t2");
    scan()->populate_netcdf_hdf5_files(root2.string());
    EXPECT_TRUE(scan()->netcdf_tetramm_files().empty());
}

// populate_netcdf_hdf5_files (file_scan.cpp:119) reads
// dataset_dir[dataset_dir.length() - 1] before checking for an empty string, so
// an empty argument indexes at SIZE_MAX. That is undefined behaviour; in
// practice libc++ tolerates it and the call completes with nothing found.
TEST_F(File_Scan_Test, Populate_EmptyPathString_FindsNothing)
{
    ASSERT_NO_THROW(scan()->populate_netcdf_hdf5_files(std::string()));
    EXPECT_EQ(scan()->get_total_count(), 0u);
}

// ============================================================
// Accessors return stable references
// ============================================================

TEST_F(File_Scan_Test, AccessorsReturnReferencesToTheSingletonsStorage)
{
    const std::vector<std::string>& a = scan()->netcdf_files();
    const std::vector<std::string>& b = scan()->netcdf_files();
    EXPECT_EQ(&a, &b);
}

TEST_F(File_Scan_Test, GetTotalCount_SumsAllCategories)
{
    fs::path root = mkdir_p("count");
    fs::path fly  = mkdir_p("count/flyXRF");
    touch(fly, "a_0.nc");
    touch(fly, "b_0.nc");
    touch(fly, "c_001.nc");

    scan()->populate_netcdf_hdf5_files(root.string());
    EXPECT_EQ(scan()->get_total_count(),
              scan()->edf_files().size() +
              scan()->netcdf_files().size() +
              scan()->bnp_netcdf_files().size() +
              scan()->hdf_files().size() +
              scan()->hdf_xspress_files().size() +
              scan()->hdf_emd_files().size() +
              scan()->netcdf_tetramm_files().size());
}
