// Unit tests for get_total_mem() / get_available_mem() (src/core/mem_info.*)
//
// These functions wrap three different platform APIs (GlobalMemoryStatusEx on
// Windows, sysctl HW_MEMSIZE on macOS, sysinfo() elsewhere), so the amount of
// memory they report depends entirely on the host.  Nothing here may assert a
// particular number: the tests check invariants that must hold on any machine
// (positive, sane order of magnitude, stable across calls, byte units rather
// than KB/pages) plus the platform specific formula where it is knowable at
// compile time.
//
// Build with BUILD_TESTS=ON:
//   cmake -DBUILD_TESTS=ON ..
//   cmake --build . --target test_mem_info
//   ctest  (or ./bin/test_mem_info)

#include <gtest/gtest.h>

#include <type_traits>
#include <vector>

#include "core/mem_info.h"

namespace
{

constexpr long long ONE_KB = 1024LL;
constexpr long long ONE_MB = 1024LL * 1024LL;
constexpr long long ONE_GB = 1024LL * 1024LL * 1024LL;
// 1 PB: no physical machine this code runs on has this much RAM, so a value at
// or above it means the units are wrong (e.g. a KB count mistaken for bytes
// would still be below, but a page count scaled twice would not be).
constexpr long long ONE_PB = 1024LL * ONE_GB * 1024LL;

} // namespace

// ============================================================
// Signatures
// ============================================================

TEST(MemInfoApi, FunctionsReturnLongLong)
{
    static_assert(std::is_same<decltype(get_total_mem()), long long>::value,
                  "get_total_mem must return long long to hold byte counts >4GB");
    static_assert(std::is_same<decltype(get_available_mem()), long long>::value,
                  "get_available_mem must return long long to hold byte counts >4GB");
    SUCCEED();
}

TEST(MemInfoApi, CallsDoNotThrow)
{
    EXPECT_NO_THROW({ (void)get_total_mem(); });
    EXPECT_NO_THROW({ (void)get_available_mem(); });
}

// ============================================================
// get_total_mem()
// ============================================================

TEST(MemInfoTotal, IsPositive)
{
    EXPECT_GT(get_total_mem(), 0LL);
}

TEST(MemInfoTotal, IsInAPlausibleRangeForRealHardware)
{
    const long long total = get_total_mem();

    // Anything able to build and run this test has far more than 64 MB, and a
    // value below that is the classic symptom of a truncated/overflowed count.
    EXPECT_GE(total, 64LL * ONE_MB);
    EXPECT_LT(total, ONE_PB);
}

TEST(MemInfoTotal, IsReportedInBytesNotKilobytesOrPages)
{
    const long long total = get_total_mem();

    // Physical memory is always a whole number of KB once expressed in bytes.
    // A page count or KB count returned unscaled would almost never be.
    EXPECT_EQ(total % ONE_KB, 0LL)
        << "total=" << total << " is not KB aligned, units look wrong";
}

TEST(MemInfoTotal, IsStableAcrossRepeatedCalls)
{
    // Installed physical memory cannot change while the test runs, so this is
    // a safe determinism check on every platform.
    const long long first = get_total_mem();
    for (int i = 0; i < 25; ++i)
    {
        EXPECT_EQ(get_total_mem(), first) << "iteration " << i;
    }
}

TEST(MemInfoTotal, DoesNotLeakOrDegradeOverManyCalls)
{
    const long long expected = get_total_mem();
    for (int i = 0; i < 1000; ++i)
    {
        ASSERT_EQ(get_total_mem(), expected) << "iteration " << i;
    }
}

// ============================================================
// get_available_mem()
// ============================================================

TEST(MemInfoAvailable, IsPositive)
{
    EXPECT_GT(get_available_mem(), 0LL);
}

TEST(MemInfoAvailable, IsInAPlausibleRange)
{
    const long long available = get_available_mem();

    EXPECT_GE(available, ONE_MB);
    EXPECT_LT(available, ONE_PB);
}

TEST(MemInfoAvailable, IsReportedInBytes)
{
    const long long available = get_available_mem();
    EXPECT_EQ(available % ONE_KB, 0LL)
        << "available=" << available << " is not KB aligned, units look wrong";
}

// ============================================================
// Relationship between the two
// ============================================================

TEST(MemInfoRelationship, BothAreUsableAsABudgetForAllocationSizing)
{
    // Callers divide these byte counts by a per-job footprint, so the only
    // universal requirement is that the division is meaningful.
    const long long total = get_total_mem();
    const long long available = get_available_mem();

    ASSERT_GT(total, 0LL);
    ASSERT_GT(available, 0LL);
    EXPECT_GT(total / ONE_MB, 0LL);
    EXPECT_GT(available / ONE_MB, 0LL);
}

#if defined _WIN32 || defined __CYGWIN__

TEST(MemInfoRelationship, AvailablePhysicalNeverExceedsTotalPhysical)
{
    // GlobalMemoryStatusEx: ullAvailPhys <= ullTotalPhys by definition.
    // (Read available first so a concurrent allocation cannot make the
    // comparison spuriously fail.)
    const long long available = get_available_mem();
    const long long total = get_total_mem();
    EXPECT_LE(available, total);
}

#elif defined __APPLE__

TEST(MemInfoAppleFormula, IsExactlyOneQuarterOfPhysicalMemoryAboveOneGig)
{
    // mem_info.cpp returns physical_memory / 4 unless the machine has less
    // than 1 GB, in which case it clamps up to exactly 1 GB.
    const long long total = get_total_mem();
    const long long available = get_available_mem();

    if (total < ONE_GB)
    {
        EXPECT_EQ(available, ONE_GB);
    }
    else
    {
        EXPECT_EQ(available, total / 4);
        EXPECT_LE(available, total);
    }
}

TEST(MemInfoAppleFormula, AvailableIsDerivedFromTotalSoItIsDeterministic)
{
    const long long first = get_available_mem();
    for (int i = 0; i < 25; ++i)
    {
        EXPECT_EQ(get_available_mem(), first) << "iteration " << i;
    }
}

#else

TEST(MemInfoLinuxFormula, AvailableIncludesSwapSoItIsAtLeastPhysical)
{
    // The non-Apple, non-Windows branch returns (totalram + totalswap) *
    // mem_unit, which is >= total physical memory.
    const long long total = get_total_mem();
    const long long available = get_available_mem();
    EXPECT_GE(available, total);
}

TEST(MemInfoLinuxFormula, AvailableIsStableAcrossCalls)
{
    // totalram and totalswap are configuration, not instantaneous usage.
    const long long first = get_available_mem();
    for (int i = 0; i < 25; ++i)
    {
        EXPECT_EQ(get_available_mem(), first) << "iteration " << i;
    }
}

#endif

// ============================================================
// Behaviour under the way callers actually use these values
// ============================================================

TEST(MemInfoUsage, TotalSurvivesALargeTransientAllocation)
{
    // Installed memory must not change just because the process grew.
    const long long before = get_total_mem();
    {
        std::vector<char> scratch(4 * 1024 * 1024, '\0');
        EXPECT_EQ(scratch.size(), static_cast<size_t>(4 * 1024 * 1024));
        EXPECT_EQ(get_total_mem(), before);
    }
    EXPECT_EQ(get_total_mem(), before);
}

TEST(MemInfoUsage, ValuesFitComfortablyInSizeTForBufferMath)
{
    const long long total = get_total_mem();
    const long long available = get_available_mem();

    ASSERT_GT(total, 0LL);
    ASSERT_GT(available, 0LL);
    // A negative value here would wrap to an enormous size_t and blow up any
    // "how many spectra fit in memory" calculation.
    EXPECT_EQ(static_cast<long long>(static_cast<size_t>(total)), total);
    EXPECT_EQ(static_cast<long long>(static_cast<size_t>(available)), available);
}
