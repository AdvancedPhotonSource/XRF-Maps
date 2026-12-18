// Unit tests for namespace dataset_file_selection
// (src/core/dataset_file_selection.h / .cpp)
//
// The module turns the --files-prefix / --files-range command line pair into an
// explicit list of dataset filenames:
//
//   generate_filenames("Scan_%4d.h5", "1:3")
//       -> {"Scan_0001.h5", "Scan_0002.h5", "Scan_0003.h5"}
//
// Everything it rejects is rejected with std::invalid_argument, so the tests
// below cover the accepted placeholder grammar (%d, %Nd, %0Nd), the range
// grammar (START:END), the generation limits, and the option level validation
// performed by generated_filenames_from_options().
//
// No files are touched: the module is pure string work, despite the name.
//
// Build with BUILD_TESTS=ON:
//   cmake -DBUILD_TESTS=ON ..
//   cmake --build . --target test_dataset_file_selection
//   ctest  (or ./bin/test_dataset_file_selection)

#include <gtest/gtest.h>

#include <initializer_list>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/command_line_parser.h"
#include "core/dataset_file_selection.h"

using dataset_file_selection::generate_filenames;
using dataset_file_selection::generated_filenames_from_options;

// ============================================================
// Helpers
// ============================================================

// Command_Line_Parser needs real, writable argc/argv storage.
class Fake_Argv
{
public:
    Fake_Argv(std::initializer_list<std::string> args)
        : _storage(args)
    {
        _pointers.reserve(_storage.size() + 1);
        for (std::string& s : _storage)
        {
            _pointers.push_back(s.data());
        }
        _pointers.push_back(nullptr);
        _argc = static_cast<int>(_storage.size());
    }

    int& argc() { return _argc; }
    char** argv() { return _pointers.data(); }

private:
    std::vector<std::string> _storage;
    std::vector<char*> _pointers;
    int _argc = 0;
};

// Run fn and report what std::invalid_argument it produced, so tests can check
// that the *right* validation fired, not merely that something threw.
template <typename Fn>
static std::string invalid_argument_message(Fn&& fn)
{
    try
    {
        fn();
    }
    catch (const std::invalid_argument& e)
    {
        return e.what();
    }
    catch (const std::exception& e)
    {
        return std::string("<wrong exception type: ") + e.what() + ">";
    }
    catch (...)
    {
        return "<non std::exception thrown>";
    }
    return "<no exception thrown>";
}

static ::testing::AssertionResult contains(const std::string& haystack,
                                           const std::string& needle)
{
    if (haystack.find(needle) != std::string::npos)
    {
        return ::testing::AssertionSuccess();
    }
    return ::testing::AssertionFailure()
           << "expected to find \"" << needle << "\" in \"" << haystack << "\"";
}

// ============================================================
// generate_filenames - happy paths
// ============================================================

TEST(GenerateFilenames, PlainPercentDHasNoPadding)
{
    const std::vector<std::string> expected{"scan1.h5", "scan2.h5", "scan3.h5"};
    EXPECT_EQ(generate_filenames("scan%d.h5", "1:3"), expected);
}

TEST(GenerateFilenames, WidthWithoutZeroFlagStillZeroPads)
{
    // Documented deviation from printf: %4d pads with zeros, not spaces.
    const std::vector<std::string> expected{"Scan_0001.h5", "Scan_0002.h5"};
    EXPECT_EQ(generate_filenames("Scan_%4d.h5", "1:2"), expected);
}

TEST(GenerateFilenames, ZeroFlagWidthZeroPads)
{
    const std::vector<std::string> expected{"Scan_0009.h5", "Scan_0010.h5"};
    EXPECT_EQ(generate_filenames("Scan_%04d.h5", "9:10"), expected);
}

TEST(GenerateFilenames, BothWidthSpellingsAgree)
{
    EXPECT_EQ(generate_filenames("img_%3d.nc", "7:9"),
              generate_filenames("img_%03d.nc", "7:9"));
}

TEST(GenerateFilenames, SingleValueRangeYieldsOneName)
{
    const std::vector<std::string> expected{"2xfm_0005.mda"};
    EXPECT_EQ(generate_filenames("2xfm_%04d.mda", "5:5"), expected);
}

TEST(GenerateFilenames, RangeMayStartAtZero)
{
    const std::vector<std::string> expected{"f0", "f1", "f2"};
    EXPECT_EQ(generate_filenames("f%d", "0:2"), expected);
}

TEST(GenerateFilenames, NumbersWiderThanTheFieldAreNotTruncated)
{
    const std::vector<std::string> expected{"s99.h5", "s100.h5", "s101.h5"};
    EXPECT_EQ(generate_filenames("s%2d.h5", "99:101"), expected);
}

TEST(GenerateFilenames, PrefixAndSuffixArePreservedExactly)
{
    // Path separators, dots and underscores on either side of the placeholder
    // must survive untouched.
    const std::vector<std::string> expected{"/data/2idd/img.dat/axo_std_0012.h5",
                                            "/data/2idd/img.dat/axo_std_0013.h5"};
    EXPECT_EQ(generate_filenames("/data/2idd/img.dat/axo_std_%04d.h5", "12:13"), expected);
}

TEST(GenerateFilenames, TemplateMayBeOnlyThePlaceholder)
{
    const std::vector<std::string> expected{"4", "5"};
    EXPECT_EQ(generate_filenames("%d", "4:5"), expected);
}

TEST(GenerateFilenames, TemplateMayHaveNoSuffix)
{
    const std::vector<std::string> expected{"scan_01", "scan_02"};
    EXPECT_EQ(generate_filenames("scan_%02d", "1:2"), expected);
}

TEST(GenerateFilenames, TemplateMayHaveNoPrefix)
{
    const std::vector<std::string> expected{"001.h5", "002.h5"};
    EXPECT_EQ(generate_filenames("%03d.h5", "1:2"), expected);
}

TEST(GenerateFilenames, LetterDRightAfterThePlaceholderBecomesSuffix)
{
    const std::vector<std::string> expected{"a1d.h5", "a2d.h5"};
    EXPECT_EQ(generate_filenames("a%dd.h5", "1:2"), expected);
}

TEST(GenerateFilenames, SingleLeadingDashTemplateIsAllowed)
{
    // Only a leading "--" is treated as a forgotten value.
    const std::vector<std::string> expected{"-scan1.h5"};
    EXPECT_EQ(generate_filenames("-scan%d.h5", "1:1"), expected);
}

TEST(GenerateFilenames, DashesElsewhereInTheTemplateAreFine)
{
    const std::vector<std::string> expected{"pre--post_1.h5"};
    EXPECT_EQ(generate_filenames("pre--post_%d.h5", "1:1"), expected);
}

TEST(GenerateFilenames, EndpointsMayBeWhitespacePadded)
{
    const std::vector<std::string> expected{"f1", "f2", "f3"};
    EXPECT_EQ(generate_filenames("f%d", " 1 : 3 "), expected);
    EXPECT_EQ(generate_filenames("f%d", "\t1:\r\n3"), expected);
}

TEST(GenerateFilenames, EndpointsMayCarryLeadingZeros)
{
    // The padding comes from the template, not from how the range was typed.
    const std::vector<std::string> expected{"f7", "f8", "f9"};
    EXPECT_EQ(generate_filenames("f%d", "007:009"), expected);
}

TEST(GenerateFilenames, ResultsAreAscendingAndContiguous)
{
    const std::vector<std::string> names = generate_filenames("%d", "10:20");
    ASSERT_EQ(names.size(), 11u);
    for (size_t i = 0; i < names.size(); ++i)
    {
        EXPECT_EQ(names[i], std::to_string(10 + static_cast<int>(i)));
    }
}

TEST(GenerateFilenames, MaximumFieldWidthIsAccepted)
{
    const std::vector<std::string> names = generate_filenames("%1024d", "7:7");
    ASSERT_EQ(names.size(), 1u);
    EXPECT_EQ(names[0].size(), 1024u);
    EXPECT_EQ(names[0].find_first_not_of('0'), 1023u);
    EXPECT_EQ(names[0].back(), '7');
}

TEST(GenerateFilenames, LargeButLegalRangeIsGenerated)
{
    // 1,000,000 files is exactly the cap.
    const std::vector<std::string> names = generate_filenames("f%d.h5", "0:999999");
    ASSERT_EQ(names.size(), 1000000u);
    EXPECT_EQ(names.front(), "f0.h5");
    EXPECT_EQ(names.back(), "f999999.h5");
}

TEST(GenerateFilenames, HighValuedRangeWorks)
{
    const std::vector<std::string> expected{"f2147483646", "f2147483647"};
    EXPECT_EQ(generate_filenames("f%d", "2147483646:2147483647"), expected);
}

// ============================================================
// generate_filenames - template errors
// ============================================================

TEST(GenerateFilenamesErrors, EmptyTemplateIsRejected)
{
    EXPECT_THROW(generate_filenames("", "1:2"), std::invalid_argument);
    EXPECT_TRUE(contains(invalid_argument_message([] { generate_filenames("", "1:2"); }),
                         "requires a filename template"));
}

TEST(GenerateFilenamesErrors, TemplateLookingLikeAFlagIsRejected)
{
    // This is what the parser hands back when --files-prefix has no value.
    for (const char* bad : {"--files-range", "--", "--1:2"})
    {
        EXPECT_THROW(generate_filenames(bad, "1:2"), std::invalid_argument) << bad;
    }
}

TEST(GenerateFilenamesErrors, TemplateFlagCheckRunsBeforeRangeParsing)
{
    EXPECT_TRUE(contains(invalid_argument_message([] { generate_filenames("--x", "garbage"); }),
                         "requires a filename template"));
}

TEST(GenerateFilenamesErrors, MissingPlaceholderIsRejected)
{
    const std::string msg =
        invalid_argument_message([] { generate_filenames("scan.h5", "1:2"); });
    EXPECT_TRUE(contains(msg, "integer placeholder"));
}

TEST(GenerateFilenamesErrors, TwoPlaceholdersAreRejected)
{
    const std::string msg =
        invalid_argument_message([] { generate_filenames("%d_%d.h5", "1:2"); });
    EXPECT_TRUE(contains(msg, "exactly one integer placeholder"));
}

TEST(GenerateFilenamesErrors, StrayPercentAnywhereIsRejected)
{
    // Even a literal escaped percent counts as a second placeholder.
    EXPECT_THROW(generate_filenames("%%d", "1:2"), std::invalid_argument);
    EXPECT_THROW(generate_filenames("100%_%d.h5", "1:2"), std::invalid_argument);
    EXPECT_THROW(generate_filenames("%d_100%", "1:2"), std::invalid_argument);
}

TEST(GenerateFilenamesErrors, PercentAtEndOfTemplateIsRejected)
{
    const std::string msg =
        invalid_argument_message([] { generate_filenames("scan%", "1:2"); });
    EXPECT_TRUE(contains(msg, "placeholder must be"));
}

TEST(GenerateFilenamesErrors, NonIntegerConversionsAreRejected)
{
    for (const char* bad : {"scan%s.h5", "scan%f.h5", "scan%i.h5", "scan%u.h5",
                            "scan%D.h5", "scan%ld.h5", "scan% d.h5"})
    {
        EXPECT_THROW(generate_filenames(bad, "1:2"), std::invalid_argument) << bad;
    }
}

TEST(GenerateFilenamesErrors, WidthWithoutTheDIsRejected)
{
    EXPECT_THROW(generate_filenames("scan%4.h5", "1:2"), std::invalid_argument);
    EXPECT_THROW(generate_filenames("scan%04", "1:2"), std::invalid_argument);
}

TEST(GenerateFilenamesErrors, ZeroWidthIsRejected)
{
    for (const char* bad : {"scan%0d.h5", "scan%00d.h5", "scan%000d.h5"})
    {
        const std::string msg =
            invalid_argument_message([bad] { generate_filenames(bad, "1:2"); });
        EXPECT_TRUE(contains(msg, "invalid field width")) << bad;
    }
}

TEST(GenerateFilenamesErrors, WidthAboveTheCapIsRejected)
{
    const std::string msg =
        invalid_argument_message([] { generate_filenames("%1025d", "1:1"); });
    EXPECT_TRUE(contains(msg, "invalid field width"));
    EXPECT_THROW(generate_filenames("%99999999999999999999d", "1:1"), std::invalid_argument);
}

TEST(GenerateFilenamesErrors, PrintfFlagsOtherThanZeroAreRejected)
{
    for (const char* bad : {"%-4d", "%+4d", "%#4d", "%4.2d", "%*d"})
    {
        EXPECT_THROW(generate_filenames(bad, "1:1"), std::invalid_argument) << bad;
    }
}

// ============================================================
// generate_filenames - range errors
// ============================================================

TEST(GenerateFilenamesErrors, RangeWithoutColonIsRejected)
{
    const std::string msg =
        invalid_argument_message([] { generate_filenames("f%d", "12"); });
    EXPECT_TRUE(contains(msg, "START:END"));
}

TEST(GenerateFilenamesErrors, EmptyRangeIsRejected)
{
    EXPECT_THROW(generate_filenames("f%d", ""), std::invalid_argument);
}

TEST(GenerateFilenamesErrors, RangeWithMoreThanOneColonIsRejected)
{
    const std::string msg =
        invalid_argument_message([] { generate_filenames("f%d", "1:2:3"); });
    EXPECT_TRUE(contains(msg, "START:END"));
    EXPECT_THROW(generate_filenames("f%d", "1::2"), std::invalid_argument);
}

TEST(GenerateFilenamesErrors, EmptyEndpointsAreRejected)
{
    for (const char* bad : {"1:", ":5", ":", "  :  "})
    {
        const std::string msg =
            invalid_argument_message([bad] { generate_filenames("f%d", bad); });
        EXPECT_TRUE(contains(msg, "must be integers")) << bad;
    }
}

TEST(GenerateFilenamesErrors, NonNumericEndpointsAreRejected)
{
    for (const char* bad : {"a:b", "1:b", "a:2", "1.5:3", "1 2:3", "0x10:0x20", "1e3:2e3"})
    {
        const std::string msg =
            invalid_argument_message([bad] { generate_filenames("f%d", bad); });
        EXPECT_TRUE(contains(msg, "invalid integer endpoint")) << bad;
    }
}

TEST(GenerateFilenamesErrors, ExplicitPlusSignIsRejected)
{
    EXPECT_THROW(generate_filenames("f%d", "+1:3"), std::invalid_argument);
    EXPECT_THROW(generate_filenames("f%d", "1:+3"), std::invalid_argument);
}

TEST(GenerateFilenamesErrors, NegativeEndpointsAreRejected)
{
    for (const char* bad : {"-1:3", "1:-3", "-5:-1"})
    {
        const std::string msg =
            invalid_argument_message([bad] { generate_filenames("f%d", bad); });
        EXPECT_TRUE(contains(msg, "must not be negative")) << bad;
    }
}

TEST(GenerateFilenamesErrors, OutOfRangeEndpointsAreRejected)
{
    for (const char* bad : {"1:99999999999999999999", "2147483648:2147483649"})
    {
        const std::string msg =
            invalid_argument_message([bad] { generate_filenames("f%d", bad); });
        EXPECT_TRUE(contains(msg, "invalid integer endpoint")) << bad;
    }
}

TEST(GenerateFilenamesErrors, DescendingRangeIsRejected)
{
    const std::string msg =
        invalid_argument_message([] { generate_filenames("f%d", "9:2"); });
    EXPECT_TRUE(contains(msg, "must not exceed its end"));
}

TEST(GenerateFilenamesErrors, TooManyGeneratedFilesIsRejected)
{
    // One past the 1,000,000 cap.
    const std::string msg =
        invalid_argument_message([] { generate_filenames("f%d", "0:1000000"); });
    EXPECT_TRUE(contains(msg, "at most 1000000 files"));
    EXPECT_THROW(generate_filenames("f%d", "0:2147483647"), std::invalid_argument);
}

TEST(GenerateFilenamesErrors, RangeIsValidatedBeforeTheTemplatePlaceholder)
{
    // The count guard has to run first so a huge range cannot be materialised
    // just to discover the template was bad.
    EXPECT_TRUE(contains(invalid_argument_message([] {
                             generate_filenames("no_placeholder", "9:2");
                         }),
                         "must not exceed its end"));
    EXPECT_TRUE(contains(invalid_argument_message([] {
                             generate_filenames("no_placeholder", "0:1000000");
                         }),
                         "at most"));
}

// ============================================================
// generated_filenames_from_options
// ============================================================

TEST(GeneratedFilenamesFromOptions, ReturnsNulloptWhenNeitherOptionIsPresent)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    Command_Line_Parser clp(args.argc(), args.argv());

    EXPECT_EQ(generated_filenames_from_options(clp), std::nullopt);
}

TEST(GeneratedFilenamesFromOptions, ReturnsNulloptForAPlainFilesOption)
{
    // --files alone must stay the legacy path, untouched by this module.
    Fake_Argv args({"xrf_maps", "--files", "a.h5,b.h5"});
    Command_Line_Parser clp(args.argc(), args.argv());

    EXPECT_FALSE(generated_filenames_from_options(clp).has_value());
}

TEST(GeneratedFilenamesFromOptions, ReturnsNulloptForAnEmptyCommandLine)
{
    Fake_Argv args({"xrf_maps"});
    Command_Line_Parser clp(args.argc(), args.argv());

    EXPECT_FALSE(generated_filenames_from_options(clp).has_value());
}

TEST(GeneratedFilenamesFromOptions, GeneratesWhenBothOptionsArePresent)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data",
                    "--files-prefix", "2xfm_%04d.mda",
                    "--files-range", "6:8"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::optional<std::vector<std::string>> result =
        generated_filenames_from_options(clp);

    ASSERT_TRUE(result.has_value());
    const std::vector<std::string> expected{"2xfm_0006.mda", "2xfm_0007.mda", "2xfm_0008.mda"};
    EXPECT_EQ(*result, expected);
}

TEST(GeneratedFilenamesFromOptions, OptionOrderDoesNotMatter)
{
    Fake_Argv a({"xrf_maps", "--files-prefix", "s%d.h5", "--files-range", "1:2"});
    Fake_Argv b({"xrf_maps", "--files-range", "1:2", "--files-prefix", "s%d.h5"});

    Command_Line_Parser clp_a(a.argc(), a.argv());
    Command_Line_Parser clp_b(b.argc(), b.argv());

    EXPECT_EQ(generated_filenames_from_options(clp_a), generated_filenames_from_options(clp_b));
}

TEST(GeneratedFilenamesFromOptions, RepeatedOptionsUseTheFirstOccurrence)
{
    Fake_Argv args({"xrf_maps",
                    "--files-prefix", "first%d.h5",
                    "--files-prefix", "second%d.h5",
                    "--files-range", "1:1",
                    "--files-range", "5:5"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::optional<std::vector<std::string>> result =
        generated_filenames_from_options(clp);

    ASSERT_TRUE(result.has_value());
    const std::vector<std::string> expected{"first1.h5"};
    EXPECT_EQ(*result, expected);
}

TEST(GeneratedFilenamesFromOptions, PrefixWithoutRangeIsRejected)
{
    Fake_Argv args({"xrf_maps", "--files-prefix", "s%d.h5"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "must be specified together"));
}

TEST(GeneratedFilenamesFromOptions, RangeWithoutPrefixIsRejected)
{
    Fake_Argv args({"xrf_maps", "--files-range", "1:3"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "must be specified together"));
}

TEST(GeneratedFilenamesFromOptions, FilesCombinedWithPrefixIsRejected)
{
    Fake_Argv args({"xrf_maps", "--files", "a.h5", "--files-prefix", "s%d.h5"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "cannot be combined"));
}

TEST(GeneratedFilenamesFromOptions, FilesCombinedWithRangeIsRejected)
{
    Fake_Argv args({"xrf_maps", "--files-range", "1:3", "--files", "a.h5"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "cannot be combined"));
}

TEST(GeneratedFilenamesFromOptions, FilesCombinedWithBothIsRejectedAsACombination)
{
    // The --files conflict is reported ahead of any other complaint.
    Fake_Argv args({"xrf_maps", "--files", "a.h5",
                    "--files-prefix", "s%d.h5", "--files-range", "1:2"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "cannot be combined"));
}

TEST(GeneratedFilenamesFromOptions, FilesPrefixAloneDoesNotTripTheFilesConflict)
{
    // Regression guard: "--files" must be matched as a whole token, not as a
    // prefix of "--files-prefix" / "--files-range".
    Fake_Argv args({"xrf_maps", "--files-prefix", "s%d.h5", "--files-range", "1:1"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::optional<std::vector<std::string>> result =
        generated_filenames_from_options(clp);

    ASSERT_TRUE(result.has_value());
    EXPECT_EQ(result->size(), 1u);
    EXPECT_EQ((*result)[0], "s1.h5");
}

TEST(GeneratedFilenamesFromOptions, MissingRangeValueIsRejected)
{
    // --files-range is the last token, so get_option() yields "".
    Fake_Argv args({"xrf_maps", "--files-prefix", "s%d.h5", "--files-range"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "requires START:END"));
}

TEST(GeneratedFilenamesFromOptions, RangeValueThatIsAnotherFlagIsRejected)
{
    Fake_Argv args({"xrf_maps", "--files-range", "--files-prefix", "s%d.h5"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "requires START:END"));
}

TEST(GeneratedFilenamesFromOptions, MissingPrefixValueIsRejected)
{
    // --files-prefix is last, so its value comes back empty.
    Fake_Argv args({"xrf_maps", "--files-range", "1:2", "--files-prefix"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "requires a filename template"));
}

TEST(GeneratedFilenamesFromOptions, PrefixValueThatIsAnotherFlagIsRejected)
{
    Fake_Argv args({"xrf_maps", "--files-prefix", "--files-range", "1:2"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "requires a filename template"));
}

TEST(GeneratedFilenamesFromOptions, TemplateErrorsArePropagated)
{
    Fake_Argv args({"xrf_maps", "--files-prefix", "no_placeholder.h5", "--files-range", "1:2"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "integer placeholder"));
}

TEST(GeneratedFilenamesFromOptions, RangeErrorsArePropagated)
{
    Fake_Argv args({"xrf_maps", "--files-prefix", "s%d.h5", "--files-range", "9:2"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::string msg =
        invalid_argument_message([&clp] { generated_filenames_from_options(clp); });
    EXPECT_TRUE(contains(msg, "must not exceed its end"));
}

TEST(GeneratedFilenamesFromOptions, UnrelatedOptionsAreIgnored)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data", "--nthreads", "4", "--quick-and-dirty",
                    "--files-prefix", "s%d.h5", "--files-range", "3:4"});
    Command_Line_Parser clp(args.argc(), args.argv());

    const std::optional<std::vector<std::string>> result =
        generated_filenames_from_options(clp);

    ASSERT_TRUE(result.has_value());
    const std::vector<std::string> expected{"s3.h5", "s4.h5"};
    EXPECT_EQ(*result, expected);
}
