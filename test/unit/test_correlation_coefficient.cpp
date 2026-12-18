// Unit tests for find_coefficient() in src/stats/correlation_coefficient.h
//
// find_coefficient() computes the Pearson product-moment correlation
// coefficient of two equal-length Eigen arrays using the "computational"
// (sum of products) formula:
//
//   r = (n*Sxy - Sx*Sy) / sqrt( (n*Sxx - Sx^2) * (n*Syy - Sy^2) )
//
// Its only input validation is a size check (mismatched lengths return NaN), so
// the tests below pin down both the well-defined results and what actually
// happens on the degenerate inputs (empty array, constant array, single sample)
// where the denominator is zero.
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_correlation_coefficient
//   ./bin/test_correlation_coefficient

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <vector>

#include "stats/correlation_coefficient.h"

namespace
{

// The parameter type of find_coefficient(). Eigen::Array<T, Dynamic, RowMajor>
// passes RowMajor (== 1) as the *column* count, so this is a 1-D column array,
// the same type as data_struct::ArrayTr<T>.
template<typename T>
using CorrArray = Eigen::Array<T, Eigen::Dynamic, Eigen::RowMajor>;

template<typename T>
CorrArray<T> make(const std::vector<double>& values)
{
    CorrArray<T> arr((Eigen::Index)values.size());
    for (size_t i = 0; i < values.size(); i++)
    {
        arr[(Eigen::Index)i] = (T)values[i];
    }
    return arr;
}

// Independent reference implementation (two-pass, mean-centred) used to
// cross-check the single-pass formula under test.
template<typename T>
double reference_pearson(const std::vector<double>& x, const std::vector<double>& y)
{
    const double n = (double)x.size();
    double mx = 0.0;
    double my = 0.0;
    for (size_t i = 0; i < x.size(); i++) { mx += x[i]; my += y[i]; }
    mx /= n;
    my /= n;

    double sxy = 0.0;
    double sxx = 0.0;
    double syy = 0.0;
    for (size_t i = 0; i < x.size(); i++)
    {
        const double dx = x[i] - mx;
        const double dy = y[i] - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    return sxy / std::sqrt(sxx * syy);
}

} // namespace

// ============================================================
// Perfect correlation
// ============================================================

TEST(CorrelationCoefficient, PerfectPositiveIdenticalArraysDouble)
{
    auto x = make<double>({1.0, 2.0, 3.0, 4.0, 5.0});
    EXPECT_NEAR(find_coefficient<double>(x, x), 1.0, 1e-12);
}

TEST(CorrelationCoefficient, PerfectPositiveLinearTransformDouble)
{
    // y = 3x + 7 : an exact positive affine relationship -> r == +1
    auto x = make<double>({1.0, 2.0, 3.0, 4.0, 5.0});
    auto y = make<double>({10.0, 13.0, 16.0, 19.0, 22.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), 1.0, 1e-12);
}

TEST(CorrelationCoefficient, PerfectPositiveFloat)
{
    auto x = make<float>({1.0, 2.0, 3.0, 4.0});
    auto y = make<float>({2.0, 4.0, 6.0, 8.0});
    EXPECT_NEAR(find_coefficient<float>(x, y), 1.0f, 1e-5f);
}

TEST(CorrelationCoefficient, PerfectNegativeDouble)
{
    // y = -2x + 12 : exact negative affine relationship -> r == -1
    auto x = make<double>({1.0, 2.0, 3.0, 4.0, 5.0});
    auto y = make<double>({10.0, 8.0, 6.0, 4.0, 2.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), -1.0, 1e-12);
}

TEST(CorrelationCoefficient, PerfectNegativeFloat)
{
    auto x = make<float>({0.0, 1.0, 2.0, 3.0});
    auto y = make<float>({3.0, 2.0, 1.0, 0.0});
    EXPECT_NEAR(find_coefficient<float>(x, y), -1.0f, 1e-5f);
}

TEST(CorrelationCoefficient, ResultStaysWithinMinusOneToOne)
{
    auto x = make<double>({1.0, 2.0, 3.0, 4.0, 5.0, 6.0});
    auto y = make<double>({2.0, 1.0, 4.0, 3.0, 6.0, 5.0});
    const double r = find_coefficient<double>(x, y);
    EXPECT_LE(r, 1.0 + 1e-12);
    EXPECT_GE(r, -1.0 - 1e-12);
}

// ============================================================
// Zero / partial correlation
// ============================================================

TEST(CorrelationCoefficient, ZeroCorrelationSymmetricData)
{
    // Sx = 0, Sxy = 0 -> numerator = n*0 - 0*Sy = 0 -> r == 0
    auto x = make<double>({-1.0, 0.0, 1.0});
    auto y = make<double>({1.0, 0.0, 1.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), 0.0, 1e-12);
}

TEST(CorrelationCoefficient, ZeroCorrelationOrthogonalPattern)
{
    // Sy = 0 and Sxy = 1 - 2 - 3 + 4 = 0, so the numerator vanishes.
    auto x = make<double>({1.0, 2.0, 3.0, 4.0});
    auto y = make<double>({1.0, -1.0, -1.0, 1.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), 0.0, 1e-12);
}

TEST(CorrelationCoefficient, PartialCorrelationMatchesReferenceImplementation)
{
    const std::vector<double> xv = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
    const std::vector<double> yv = {2.0, 1.0, 4.0, 3.0, 7.0, 5.0, 9.0};
    auto x = make<double>(xv);
    auto y = make<double>(yv);

    EXPECT_NEAR(find_coefficient<double>(x, y), reference_pearson<double>(xv, yv), 1e-10);
}

TEST(CorrelationCoefficient, KnownValueThreePoints)
{
    // x = {1,2,3}, y = {1,3,2}
    // n=3 Sx=6 Sy=6 Sxy=1+6+6=13 Sxx=14 Syy=14
    // r = (39-36)/sqrt((42-36)*(42-36)) = 3/6 = 0.5
    auto x = make<double>({1.0, 2.0, 3.0});
    auto y = make<double>({1.0, 3.0, 2.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), 0.5, 1e-12);
}

// ============================================================
// Invariance properties
// ============================================================

TEST(CorrelationCoefficient, SymmetricInItsArguments)
{
    auto x = make<double>({3.0, 1.0, 4.0, 1.0, 5.0, 9.0});
    auto y = make<double>({2.0, 7.0, 1.0, 8.0, 2.0, 8.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), find_coefficient<double>(y, x), 1e-12);
}

TEST(CorrelationCoefficient, InvariantUnderPositiveScaling)
{
    auto x  = make<double>({1.0, 4.0, 9.0, 16.0});
    auto y  = make<double>({2.0, 3.0, 7.0, 11.0});
    auto y5 = make<double>({10.0, 15.0, 35.0, 55.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), find_coefficient<double>(x, y5), 1e-10);
}

TEST(CorrelationCoefficient, InvariantUnderTranslation)
{
    auto x   = make<double>({1.0, 4.0, 9.0, 16.0});
    auto y   = make<double>({2.0, 3.0, 7.0, 11.0});
    auto y100 = make<double>({102.0, 103.0, 107.0, 111.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), find_coefficient<double>(x, y100), 1e-10);
}

TEST(CorrelationCoefficient, NegativeScalingFlipsSign)
{
    auto x  = make<double>({1.0, 4.0, 9.0, 16.0});
    auto y  = make<double>({2.0, 3.0, 7.0, 11.0});
    auto yn = make<double>({-2.0, -3.0, -7.0, -11.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), -find_coefficient<double>(x, yn), 1e-10);
}

// ============================================================
// Degenerate inputs - the function has no guards, so these document
// the (NaN producing) division-by-zero behaviour rather than assert on
// a "nice" fallback value.
// ============================================================

TEST(CorrelationCoefficient, ConstantXGivesNaN)
{
    // n*Sxx - Sx^2 == 0 for a constant array -> 0/0 -> NaN
    auto x = make<double>({5.0, 5.0, 5.0, 5.0});
    auto y = make<double>({1.0, 2.0, 3.0, 4.0});
    EXPECT_TRUE(std::isnan(find_coefficient<double>(x, y)));
}

TEST(CorrelationCoefficient, ConstantYGivesNaN)
{
    auto x = make<double>({1.0, 2.0, 3.0, 4.0});
    auto y = make<double>({-7.0, -7.0, -7.0, -7.0});
    EXPECT_TRUE(std::isnan(find_coefficient<double>(x, y)));
}

TEST(CorrelationCoefficient, BothConstantGivesNaN)
{
    auto x = make<double>({2.0, 2.0, 2.0});
    auto y = make<double>({9.0, 9.0, 9.0});
    EXPECT_TRUE(std::isnan(find_coefficient<double>(x, y)));
}

TEST(CorrelationCoefficient, AllZerosGivesNaN)
{
    auto x = make<float>({0.0, 0.0, 0.0});
    auto y = make<float>({0.0, 0.0, 0.0});
    EXPECT_TRUE(std::isnan(find_coefficient<float>(x, y)));
}

TEST(CorrelationCoefficient, ConstantInputFloatAlsoNaN)
{
    auto x = make<float>({3.0, 3.0, 3.0, 3.0});
    auto y = make<float>({1.0, 2.0, 3.0, 4.0});
    EXPECT_TRUE(std::isnan(find_coefficient<float>(x, y)));
}

TEST(CorrelationCoefficient, EmptyInputGivesNaN)
{
    // n == 0 and every sum == 0 -> 0 / sqrt(0) -> NaN. Importantly it does not
    // crash, so callers can at least test the result for NaN.
    CorrArray<double> x(0);
    CorrArray<double> y(0);
    const double r = find_coefficient<double>(x, y);
    EXPECT_TRUE(std::isnan(r));
}

TEST(CorrelationCoefficient, EmptyInputFloatGivesNaN)
{
    CorrArray<float> x(0);
    CorrArray<float> y(0);
    EXPECT_TRUE(std::isnan(find_coefficient<float>(x, y)));
}

TEST(CorrelationCoefficient, SingleSampleGivesNaN)
{
    // With n == 1 the variance terms are exactly zero -> NaN.
    auto x = make<double>({4.0});
    auto y = make<double>({9.0});
    EXPECT_TRUE(std::isnan(find_coefficient<double>(x, y)));
}

TEST(CorrelationCoefficient, TwoDistinctSamplesAreAlwaysPerfectlyCorrelated)
{
    // Any two points are collinear, so |r| == 1 whatever the values.
    auto x = make<double>({1.0, 2.0});
    auto y = make<double>({17.0, 4.0});
    EXPECT_NEAR(find_coefficient<double>(x, y), -1.0, 1e-12);
}

TEST(CorrelationCoefficient, NanInInputPropagates)
{
    auto x = make<double>({1.0, 2.0, 3.0});
    auto y = make<double>({1.0, std::numeric_limits<double>::quiet_NaN(), 3.0});
    EXPECT_TRUE(std::isnan(find_coefficient<double>(x, y)));
}

TEST(CorrelationCoefficient, InfiniteInputDoesNotProduceFiniteResult)
{
    auto x = make<double>({1.0, 2.0, 3.0});
    auto y = make<double>({1.0, std::numeric_limits<double>::infinity(), 3.0});
    EXPECT_FALSE(std::isfinite(find_coefficient<double>(x, y)));
}

// ============================================================
// Mismatched lengths
// ============================================================

// REGRESSION (fixed in src/stats/correlation_coefficient.h): find_coefficient()
// used to multiply x_arr * y_arr element-wise with no size check. Eigen only
// catches that with an assertion, and this project builds RelWithDebInfo
// (NDEBUG defined, eigen_assert compiled out), so mismatched lengths were
// silent undefined behaviour rather than a detectable error. The function now
// returns quiet_NaN() when the sizes differ, checked before any Eigen op.
TEST(CorrelationCoefficient, MismatchedLengthsGiveNaN)
{
    auto x = make<double>({1.0, 2.0, 3.0});
    auto y = make<double>({1.0, 2.0});
    EXPECT_TRUE(std::isnan(find_coefficient<double>(x, y)));
    // ...and the other way round, so neither argument is privileged.
    EXPECT_TRUE(std::isnan(find_coefficient<double>(y, x)));
}

TEST(CorrelationCoefficient, MismatchedLengthsGiveNaNFloat)
{
    auto x = make<float>({1.0, 2.0, 3.0, 4.0});
    auto y = make<float>({1.0, 2.0});
    EXPECT_TRUE(std::isnan(find_coefficient<float>(x, y)));
    EXPECT_TRUE(std::isnan(find_coefficient<float>(y, x)));
}

TEST(CorrelationCoefficient, EmptyAgainstNonEmptyGivesNaN)
{
    // The guard fires before the n == 0 path, and both agree on NaN anyway.
    CorrArray<double> empty(0);
    auto y = make<double>({1.0, 2.0, 3.0});
    EXPECT_TRUE(std::isnan(find_coefficient<double>(empty, y)));
    EXPECT_TRUE(std::isnan(find_coefficient<double>(y, empty)));
}
