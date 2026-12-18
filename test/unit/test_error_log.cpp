// Unit tests for the logE error tracking in src/core/defines.h and
// src/core/error_log.cpp, which drives the process exit code.
//
// Covers:
//   - only logE is counted (logI / logW / logit are not)
//   - the recorded line is the same text that was printed
//   - report_error_summary(): return value, clamping, and the printed summary
//   - the stored-line cap vs the uncapped counter
//   - concurrent logging from many threads
//
// The accessors live in libxrf_fit so there is one counter for the whole program.

#include <gtest/gtest.h>

#include <atomic>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "core/defines.h"

namespace
{

// Swaps std::cout's buffer for a stringstream so a test can both silence the log
// output and assert on it. Restores the original buffer however the test exits.
class Captured_Cout
{
public:
    Captured_Cout() : _prev(std::cout.rdbuf(_buffer.rdbuf())) {}
    ~Captured_Cout() { std::cout.rdbuf(_prev); }

    std::string str() const { return _buffer.str(); }

private:
    std::stringstream _buffer;
    std::streambuf* _prev;
};

class Error_Log_Test : public ::testing::Test
{
protected:
    void SetUp() override { logging::clear_errors(); }
    void TearDown() override { logging::clear_errors(); }
};

// ============================================================
// What counts as an error
// ============================================================

TEST_F(Error_Log_Test, StartsEmpty)
{
    EXPECT_EQ(logging::error_count(), 0u);
    EXPECT_TRUE(logging::error_lines().empty());
}

TEST_F(Error_Log_Test, LogEIsCounted)
{
    {
        Captured_Cout cap;
        logE << "something went wrong\n";
    }
    EXPECT_EQ(logging::error_count(), 1u);
    ASSERT_EQ(logging::error_lines().size(), 1u);
    EXPECT_NE(logging::error_lines()[0].find("something went wrong"), std::string::npos);
}

TEST_F(Error_Log_Test, OtherLevelsAreNotCounted)
{
    {
        Captured_Cout cap;
        logI << "just information\n";
        logW << "only a warning\n";
        logit << "bare line\n";
    }
    EXPECT_EQ(logging::error_count(), 0u);
    EXPECT_TRUE(logging::error_lines().empty());
}

TEST_F(Error_Log_Test, EachErrorIsCountedSeparately)
{
    {
        Captured_Cout cap;
        logE << "first\n";
        logI << "not an error\n";
        logE << "second\n";
        logE << "third\n";
    }
    EXPECT_EQ(logging::error_count(), 3u);
    ASSERT_EQ(logging::error_lines().size(), 3u);
    EXPECT_NE(logging::error_lines()[0].find("first"), std::string::npos);
    EXPECT_NE(logging::error_lines()[1].find("second"), std::string::npos);
    EXPECT_NE(logging::error_lines()[2].find("third"), std::string::npos);
}

// A whole statement is one error, however many << it is built from.
TEST_F(Error_Log_Test, OneStatementIsOneErrorRegardlessOfInsertions)
{
    {
        Captured_Cout cap;
        logE << "value " << 42 << " of " << 100 << " at " << 1.5 << "\n";
    }
    EXPECT_EQ(logging::error_count(), 1u);
    ASSERT_EQ(logging::error_lines().size(), 1u);
    EXPECT_NE(logging::error_lines()[0].find("value 42 of 100 at 1.5"), std::string::npos);
}

// The stored line must be exactly what was printed, so the summary is a faithful replay.
TEST_F(Error_Log_Test, RecordedLineMatchesWhatWasPrinted)
{
    std::string printed;
    {
        Captured_Cout cap;
        logE << "exact text check\n";
        printed = cap.str();
    }
    ASSERT_EQ(logging::error_lines().size(), 1u);
    EXPECT_EQ(printed, logging::error_lines()[0]);
}

TEST_F(Error_Log_Test, ClearErrorsResetsCountAndLines)
{
    {
        Captured_Cout cap;
        logE << "will be cleared\n";
    }
    ASSERT_EQ(logging::error_count(), 1u);

    logging::clear_errors();
    EXPECT_EQ(logging::error_count(), 0u);
    EXPECT_TRUE(logging::error_lines().empty());
}

// ============================================================
// report_error_summary()
// ============================================================

TEST_F(Error_Log_Test, SummaryReturnsZeroAndPrintsNothingWhenClean)
{
    Captured_Cout cap;
    const int rc = logging::report_error_summary();
    EXPECT_EQ(rc, 0);
    EXPECT_EQ(cap.str(), "") << "a clean run must not print an error summary";
}

TEST_F(Error_Log_Test, SummaryReturnsTheErrorCount)
{
    {
        Captured_Cout cap;
        logE << "one\n";
        logE << "two\n";
    }
    Captured_Cout cap;
    EXPECT_EQ(logging::report_error_summary(), 2);
}

TEST_F(Error_Log_Test, SummaryReprintsEveryErrorMessage)
{
    {
        Captured_Cout cap;
        logE << "alpha failure\n";
        logE << "beta failure\n";
    }

    Captured_Cout cap;
    logging::report_error_summary();
    const std::string out = cap.str();

    EXPECT_NE(out.find("Error Summary"), std::string::npos);
    EXPECT_NE(out.find("2 errors"), std::string::npos);
    EXPECT_NE(out.find("alpha failure"), std::string::npos);
    EXPECT_NE(out.find("beta failure"), std::string::npos);
    EXPECT_NE(out.find("End Error Summary"), std::string::npos);
}

TEST_F(Error_Log_Test, SummaryUsesSingularForOneError)
{
    {
        Captured_Cout cap;
        logE << "lonely\n";
    }
    Captured_Cout cap;
    logging::report_error_summary();
    EXPECT_NE(cap.str().find("1 error "), std::string::npos);
}

// Reporting must not consume the errors; calling it twice gives the same answer.
TEST_F(Error_Log_Test, SummaryIsRepeatable)
{
    {
        Captured_Cout cap;
        logE << "persistent\n";
    }
    Captured_Cout cap;
    EXPECT_EQ(logging::report_error_summary(), 1);
    EXPECT_EQ(logging::report_error_summary(), 1);
    EXPECT_EQ(logging::error_count(), 1u);
}

// ============================================================
// Limits
// ============================================================

// A POSIX exit status is truncated to & 0xFF, so an uncapped count of 256 would reach
// the shell as 0 and look like success. The return value is clamped to 125, which also
// keeps it clear of 126/127 (shell errors) and 128+N (killed by signal N).
TEST_F(Error_Log_Test, ExitCodeIsClampedTo125)
{
    const size_t kErrors = 300;
    {
        Captured_Cout cap;
        for (size_t i = 0; i < kErrors; i++)
        {
            logE << "error " << i << "\n";
        }
    }
    ASSERT_EQ(logging::error_count(), kErrors);

    Captured_Cout cap;
    const int rc = logging::report_error_summary();
    EXPECT_EQ(rc, 125);
    EXPECT_NE(rc & 0xFF, 0) << "a clamped code must not look like success to a shell";
    EXPECT_LT(rc, 126) << "an error count must not land in the shell/signal range";
    EXPECT_NE(cap.str().find("capped"), std::string::npos)
        << "the summary should say the code was capped";
}

// An exact count of 125 is representable and must not be altered.
TEST_F(Error_Log_Test, ExitCodeOf125IsExact)
{
    {
        Captured_Cout cap;
        for (size_t i = 0; i < 125; i++)
        {
            logE << "e" << i << "\n";
        }
    }
    Captured_Cout cap;
    EXPECT_EQ(logging::report_error_summary(), 125);
}

// Storage is capped so a run that logs per pixel cannot exhaust memory, but the count
// keeps going and the summary says how many were dropped.
TEST_F(Error_Log_Test, StoredLinesAreCappedButCountingIsNot)
{
    const size_t cap_size = logging::max_stored_errors();
    const size_t kErrors = cap_size + 50;
    {
        Captured_Cout cap;
        for (size_t i = 0; i < kErrors; i++)
        {
            logE << "bulk " << i << "\n";
        }
    }

    EXPECT_EQ(logging::error_count(), kErrors) << "counting must not be capped";
    EXPECT_EQ(logging::error_lines().size(), cap_size) << "storage must be capped";

    Captured_Cout cap;
    logging::report_error_summary();
    EXPECT_NE(cap.str().find("more error(s) not shown"), std::string::npos);
}

// The lines that are kept are the first ones, not the last.
TEST_F(Error_Log_Test, TheKeptLinesAreTheEarliestOnes)
{
    const size_t kErrors = logging::max_stored_errors() + 10;
    {
        Captured_Cout cap;
        for (size_t i = 0; i < kErrors; i++)
        {
            logE << "idx:" << i << "\n";
        }
    }
    const std::vector<std::string> lines = logging::error_lines();
    ASSERT_FALSE(lines.empty());
    EXPECT_NE(lines.front().find("idx:0\n"), std::string::npos);
    EXPECT_EQ(lines.back().find("idx:" + std::to_string(kErrors - 1) + "\n"), std::string::npos);
}

// ============================================================
// Concurrency - every thread pool worker logs
// ============================================================

TEST_F(Error_Log_Test, CountsEveryErrorFromManyThreads)
{
    const int kThreads = 8;
    const int kPerThread = 50;

    {
        Captured_Cout cap;
        std::vector<std::thread> workers;
        workers.reserve(kThreads);
        for (int t = 0; t < kThreads; t++)
        {
            workers.emplace_back([t, kPerThread]()
            {
                for (int i = 0; i < kPerThread; i++)
                {
                    logE << "thread " << t << " error " << i << "\n";
                }
            });
        }
        for (std::thread& w : workers)
        {
            w.join();
        }
    }

    EXPECT_EQ(logging::error_count(), (size_t)(kThreads * kPerThread));
}

// Lines from different threads must not be spliced together: each stored entry is one
// complete log line and so ends with exactly one newline.
TEST_F(Error_Log_Test, ConcurrentLinesAreNotInterleaved)
{
    const int kThreads = 8;
    {
        Captured_Cout cap;
        std::vector<std::thread> workers;
        workers.reserve(kThreads);
        for (int t = 0; t < kThreads; t++)
        {
            workers.emplace_back([t]()
            {
                for (int i = 0; i < 25; i++)
                {
                    logE << "payload-" << t << "-" << i << "\n";
                }
            });
        }
        for (std::thread& w : workers)
        {
            w.join();
        }
    }

    for (const std::string& line : logging::error_lines())
    {
        ASSERT_FALSE(line.empty());
        EXPECT_EQ(line.back(), '\n');
        EXPECT_EQ(line.find('\n'), line.size() - 1)
            << "a stored entry should be exactly one line: " << line;
        EXPECT_NE(line.find("payload-"), std::string::npos);
    }
}

} // namespace
