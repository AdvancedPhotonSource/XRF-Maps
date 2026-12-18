// Unit tests for Command_Line_Parser (src/core/command_line_parser.h)
//
// The parser is a tiny header-only helper:
//   - the constructor copies argv[1 .. argc-1] into a token vector (argv[0],
//     the program name, is deliberately skipped),
//   - option_exists() is an exact, case sensitive match against a whole token,
//   - get_option() returns the token *following* the first match, or "" when
//     the option is absent or is the very last token.
//
// These tests pin down that contract, including the quirky corners (a missing
// value silently yields the next flag, a repeated flag resolves to its first
// occurrence, "--" has no special meaning, ...) so that a future refactor has
// to make a conscious decision to change them.
//
// Build with BUILD_TESTS=ON:
//   cmake -DBUILD_TESTS=ON ..
//   cmake --build . --target test_command_line_parser
//   ctest  (or ./bin/test_command_line_parser)

#include <gtest/gtest.h>

#include <string>
#include <vector>

#include "core/command_line_parser.h"

// ============================================================
// Helper: build a mutable argc/argv pair from a list of strings
// ============================================================

// Command_Line_Parser takes "int& argc, char** argv", so the test needs real
// writable storage that outlives the constructor call.
class Fake_Argv
{
public:
    Fake_Argv(std::initializer_list<std::string> args)
        : _storage(args)
    {
        _build();
    }

    explicit Fake_Argv(const std::vector<std::string>& args)
        : _storage(args)
    {
        _build();
    }

    int& argc() { return _argc; }
    char** argv() { return _pointers.data(); }

    // Pretend the caller passed a smaller argc than the array actually holds.
    void override_argc(int value) { _argc = value; }

private:
    void _build()
    {
        _pointers.clear();
        _pointers.reserve(_storage.size() + 1);
        for (std::string& s : _storage)
        {
            _pointers.push_back(s.data());
        }
        _pointers.push_back(nullptr);
        _argc = static_cast<int>(_storage.size());
    }

    std::vector<std::string> _storage;
    std::vector<char*> _pointers;
    int _argc = 0;
};

static Command_Line_Parser make_parser(Fake_Argv& args)
{
    return Command_Line_Parser(args.argc(), args.argv());
}

// ============================================================
// Construction / argv[0] handling
// ============================================================

TEST(CommandLineParserConstruction, NoArgumentsMeansNoOptions)
{
    Fake_Argv args({"xrf_maps"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_FALSE(clp.option_exists("--dir"));
    EXPECT_FALSE(clp.option_exists(""));
    EXPECT_EQ(clp.get_option("--dir"), "");
}

TEST(CommandLineParserConstruction, ProgramNameIsNotTreatedAsAnOption)
{
    // argv[0] is skipped even when it happens to look exactly like a flag.
    Fake_Argv args({"--verbose", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_FALSE(clp.option_exists("--verbose"));
    EXPECT_TRUE(clp.option_exists("--dir"));
    EXPECT_EQ(clp.get_option("--dir"), "/data");
}

TEST(CommandLineParserConstruction, ArgcBoundsTheTokensThatAreRead)
{
    // The array holds four entries but the caller claims only three.
    Fake_Argv args({"xrf_maps", "--dir", "/data", "--nthreads"});
    args.override_argc(3);
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("--dir"));
    EXPECT_EQ(clp.get_option("--dir"), "/data");
    EXPECT_FALSE(clp.option_exists("--nthreads"));
}

TEST(CommandLineParserConstruction, ZeroArgcIsTolerated)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    args.override_argc(0);
    Command_Line_Parser clp = make_parser(args);

    EXPECT_FALSE(clp.option_exists("--dir"));
    EXPECT_EQ(clp.get_option("--dir"), "");
}

TEST(CommandLineParserConstruction, CopyKeepsAllTokens)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    Command_Line_Parser original = make_parser(args);
    Command_Line_Parser copy = original;

    EXPECT_TRUE(copy.option_exists("--dir"));
    EXPECT_EQ(copy.get_option("--dir"), "/data");
    // The original is untouched.
    EXPECT_EQ(original.get_option("--dir"), "/data");
}

TEST(CommandLineParserConstruction, AccessorsAreUsableThroughAConstReference)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);
    const Command_Line_Parser& const_clp = clp;

    EXPECT_TRUE(const_clp.option_exists("--dir"));
    EXPECT_EQ(const_clp.get_option("--dir"), "/data");
}

// ============================================================
// option_exists()
// ============================================================

TEST(CommandLineParserOptionExists, FindsPresentAndRejectsAbsent)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data", "--quantify-with", "maps_standardinfo.txt"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("--dir"));
    EXPECT_TRUE(clp.option_exists("--quantify-with"));
    EXPECT_FALSE(clp.option_exists("--optimize-fit-override-params"));
}

TEST(CommandLineParserOptionExists, ValuesAreAlsoVisibleAsTokens)
{
    // The parser has no notion of flag vs. value; every token is searchable.
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("/data"));
}

TEST(CommandLineParserOptionExists, MatchIsCaseSensitive)
{
    Fake_Argv args({"xrf_maps", "--Dir"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("--Dir"));
    EXPECT_FALSE(clp.option_exists("--dir"));
    EXPECT_FALSE(clp.option_exists("--DIR"));
}

TEST(CommandLineParserOptionExists, MatchIsWholeTokenNotPrefix)
{
    // Regression guard for callers such as dataset_file_selection, which asks
    // for "--files" while "--files-prefix" may also be on the command line.
    Fake_Argv args({"xrf_maps", "--files-prefix", "scan%d.h5"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("--files-prefix"));
    EXPECT_FALSE(clp.option_exists("--files"));
    EXPECT_FALSE(clp.option_exists("--files-prefix-extra"));
    EXPECT_FALSE(clp.option_exists("files-prefix"));
}

TEST(CommandLineParserOptionExists, DoubleDashIsAnOrdinaryToken)
{
    // There is no "end of options" handling: "--" is just another token and
    // everything after it is still searchable.
    Fake_Argv args({"xrf_maps", "--", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("--"));
    EXPECT_TRUE(clp.option_exists("--dir"));
    EXPECT_EQ(clp.get_option("--"), "--dir");
    EXPECT_EQ(clp.get_option("--dir"), "/data");
}

TEST(CommandLineParserOptionExists, EmptyTokenCanBeMatched)
{
    Fake_Argv args({"xrf_maps", "", "--dir"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists(""));
    EXPECT_EQ(clp.get_option(""), "--dir");
}

TEST(CommandLineParserOptionExists, EmptyOptionIsAbsentWhenNoEmptyToken)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_FALSE(clp.option_exists(""));
    EXPECT_EQ(clp.get_option(""), "");
}

// ============================================================
// get_option()
// ============================================================

TEST(CommandLineParserGetOption, ReturnsFollowingToken)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data/2idd", "--nthreads", "8"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_EQ(clp.get_option("--dir"), "/data/2idd");
    EXPECT_EQ(clp.get_option("--nthreads"), "8");
}

TEST(CommandLineParserGetOption, ReturnsEmptyWhenOptionIsAbsent)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_EQ(clp.get_option("--missing"), "");
}

TEST(CommandLineParserGetOption, ReturnsEmptyWhenOptionIsTheLastToken)
{
    Fake_Argv args({"xrf_maps", "--dir"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("--dir"));
    EXPECT_EQ(clp.get_option("--dir"), "");
}

TEST(CommandLineParserGetOption, MissingValueYieldsTheNextFlag)
{
    // Documented quirk: there is no validation, so a forgotten value simply
    // hands back whatever token came next -- callers have to screen for "--".
    Fake_Argv args({"xrf_maps", "--dir", "--nthreads", "8"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_EQ(clp.get_option("--dir"), "--nthreads");
    EXPECT_EQ(clp.get_option("--nthreads"), "8");
}

TEST(CommandLineParserGetOption, RepeatedFlagResolvesToTheFirstOccurrence)
{
    Fake_Argv args({"xrf_maps", "--dir", "/first", "--dir", "/second"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_EQ(clp.get_option("--dir"), "/first");
}

TEST(CommandLineParserGetOption, RepeatedFlagWithTrailingDuplicateStillUsesTheFirstValue)
{
    Fake_Argv args({"xrf_maps", "--dir", "/first", "--dir"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_EQ(clp.get_option("--dir"), "/first");
}

TEST(CommandLineParserGetOption, AdjacentDuplicateFlagYieldsTheDuplicate)
{
    Fake_Argv args({"xrf_maps", "--dir", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_EQ(clp.get_option("--dir"), "--dir");
}

TEST(CommandLineParserGetOption, EmptyValueIsIndistinguishableFromAMissingOption)
{
    // Both an explicit empty value and an absent flag return "". Callers that
    // care must pair get_option() with option_exists().
    Fake_Argv args({"xrf_maps", "--dir", ""});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("--dir"));
    EXPECT_EQ(clp.get_option("--dir"), "");
    EXPECT_EQ(clp.get_option("--not-there"), "");
}

TEST(CommandLineParserGetOption, ValuesArePreservedVerbatim)
{
    Fake_Argv args({"xrf_maps",
                    "--dir", "/path with spaces/scan 001",
                    "--detector-range", "0:3",
                    "--offset", "-5",
                    "--tab", "a\tb"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_EQ(clp.get_option("--dir"), "/path with spaces/scan 001");
    EXPECT_EQ(clp.get_option("--detector-range"), "0:3");
    EXPECT_EQ(clp.get_option("--offset"), "-5");
    EXPECT_EQ(clp.get_option("--tab"), "a\tb");
}

TEST(CommandLineParserGetOption, NonFlagStyleTokensWorkToo)
{
    Fake_Argv args({"xrf_maps", "run", "fast"});
    Command_Line_Parser clp = make_parser(args);

    EXPECT_TRUE(clp.option_exists("run"));
    EXPECT_EQ(clp.get_option("run"), "fast");
}

TEST(CommandLineParserGetOption, OptionOrderDoesNotMatter)
{
    Fake_Argv forward({"xrf_maps", "--dir", "/data", "--nthreads", "4"});
    Fake_Argv reversed({"xrf_maps", "--nthreads", "4", "--dir", "/data"});

    Command_Line_Parser a = make_parser(forward);
    Command_Line_Parser b = make_parser(reversed);

    EXPECT_EQ(a.get_option("--dir"), b.get_option("--dir"));
    EXPECT_EQ(a.get_option("--nthreads"), b.get_option("--nthreads"));
}

TEST(CommandLineParserGetOption, ManyOptionsAreAllRetrievable)
{
    std::vector<std::string> raw{"xrf_maps"};
    const int count = 64;
    for (int i = 0; i < count; ++i)
    {
        raw.push_back("--opt" + std::to_string(i));
        raw.push_back("val" + std::to_string(i));
    }

    Fake_Argv args(raw);
    Command_Line_Parser clp = make_parser(args);

    for (int i = 0; i < count; ++i)
    {
        const std::string option = "--opt" + std::to_string(i);
        EXPECT_TRUE(clp.option_exists(option)) << option;
        EXPECT_EQ(clp.get_option(option), "val" + std::to_string(i)) << option;
    }
    EXPECT_FALSE(clp.option_exists("--opt" + std::to_string(count)));
}

TEST(CommandLineParserGetOption, QueriesAreRepeatableAndDoNotMutateState)
{
    Fake_Argv args({"xrf_maps", "--dir", "/data"});
    Command_Line_Parser clp = make_parser(args);

    for (int i = 0; i < 5; ++i)
    {
        EXPECT_TRUE(clp.option_exists("--dir"));
        EXPECT_EQ(clp.get_option("--dir"), "/data");
    }
}
