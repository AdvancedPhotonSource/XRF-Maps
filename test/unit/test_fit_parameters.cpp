// Unit tests for data_struct::Fit_Param<T>, data_struct::Fit_Parameters<T>,
// data_struct::Range and the free functions in fit_parameters.h / fit_parameters.cpp
//
// Covers:
//   - Range (default / copy / explicit ctors, count())
//   - Fit_Param constructors, copy semantics, bound_type_str()
//   - Fit_Parameters container basics (operator[], add_parameter, contains,
//     at(), value(), value_or(), size(), size_non_fixed(), begin()/end())
//   - add_parameter / append_and_update / update_and_add_values(_gt_zero)
//   - to_array / from_array / from_array_d / to_array_with_bounds / names_to_array
//   - bound-type semantics (FIXED vs FIT vs LIMITED_*) across every helper
//   - sum_values, divide_fit_values_by
//   - set_all, set_all_value, set_all_except
//   - update_values, update_follow_constraints, update_value_to_constraints
//   - remove(key) / remove(Fit_Parameters*)
//   - print() / print_non_fixed() smoke tests
//   - get_energy_range() (both overloads) and generate_energy_array() (both overloads)
//   - Fitting_Routine_To_Str lookup table
//
// Build with BUILD_TESTS=ON:
//   cmake --build . --target test_fit_parameters
//   ./bin/test_fit_parameters

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "data_struct/fit_parameters.h"

using namespace data_struct;

namespace
{

template<typename T>
Fit_Parameters<T> make_three_param_set()
{
    Fit_Parameters<T> fp;
    fp.add_parameter(Fit_Param<T>("A", (T)0.0, (T)10.0, (T)1.0, (T)0.1, E_Bound_Type::FIT));
    fp.add_parameter(Fit_Param<T>("B", (T)0.0, (T)10.0, (T)2.0, (T)0.2, E_Bound_Type::FIXED));
    fp.add_parameter(Fit_Param<T>("C", (T)0.0, (T)10.0, (T)3.0, (T)0.3, E_Bound_Type::LIMITED_LO_HI));
    return fp;
}

} // anonymous namespace

// ============================================================
// Range
// ============================================================

TEST(RangeStruct, DefaultIsZeroed)
{
    Range r;
    EXPECT_EQ(r.min, (size_t)0);
    EXPECT_EQ(r.max, (size_t)0);
    EXPECT_EQ(r.count(), (size_t)1);  // (max - min) + 1
}

TEST(RangeStruct, ExplicitConstructorAndCount)
{
    Range r(10, 20);
    EXPECT_EQ(r.min, (size_t)10);
    EXPECT_EQ(r.max, (size_t)20);
    EXPECT_EQ(r.count(), (size_t)11);
}

TEST(RangeStruct, CopyConstructor)
{
    Range a(3, 9);
    Range b(a);
    EXPECT_EQ(b.min, (size_t)3);
    EXPECT_EQ(b.max, (size_t)9);
    EXPECT_EQ(b.count(), a.count());
}

TEST(RangeStruct, SingleChannelRange)
{
    Range r(7, 7);
    EXPECT_EQ(r.count(), (size_t)1);
}

// ============================================================
// Fit_Param construction
// ============================================================

TEST(FitParamCtor, DefaultIsNotInitialised)
{
    Fit_Param<float> p;
    EXPECT_EQ(p.name, "N/A");
    EXPECT_TRUE(std::isnan(p.min_val));
    EXPECT_TRUE(std::isnan(p.max_val));
    EXPECT_TRUE(std::isnan(p.value));
    EXPECT_TRUE(std::isnan(p.step_size));
    EXPECT_EQ(p.bound_type, E_Bound_Type::NOT_INIT);
    EXPECT_EQ(p.opt_array_index, (size_t)-1);
}

TEST(FitParamCtor, NameOnly)
{
    Fit_Param<double> p("ENERGY_OFFSET");
    EXPECT_EQ(p.name, "ENERGY_OFFSET");
    EXPECT_TRUE(std::isnan(p.value));
    EXPECT_EQ(p.bound_type, E_Bound_Type::NOT_INIT);
    EXPECT_EQ(p.opt_array_index, (size_t)-1);
}

TEST(FitParamCtor, NameAndValueDefaultsToFixed)
{
    Fit_Param<float> p("GAIN", 2.5f);
    EXPECT_EQ(p.name, "GAIN");
    EXPECT_FLOAT_EQ(p.value, 2.5f);
    EXPECT_EQ(p.bound_type, E_Bound_Type::FIXED);
    // NOTE: numeric_limits<T>::min() is the smallest *positive* normal for floats,
    // not the most negative value.
    EXPECT_FLOAT_EQ(p.min_val, std::numeric_limits<float>::min());
    EXPECT_FLOAT_EQ(p.max_val, std::numeric_limits<float>::max());
    EXPECT_FLOAT_EQ(p.step_size, 0.000001f);
}

TEST(FitParamCtor, NameValueAndBoundType)
{
    Fit_Param<double> p("GAIN", 2.5, E_Bound_Type::LIMITED_LO);
    EXPECT_EQ(p.name, "GAIN");
    EXPECT_DOUBLE_EQ(p.value, 2.5);
    EXPECT_EQ(p.bound_type, E_Bound_Type::LIMITED_LO);
    EXPECT_DOUBLE_EQ(p.min_val, std::numeric_limits<double>::min());
    EXPECT_DOUBLE_EQ(p.max_val, std::numeric_limits<double>::max());
}

TEST(FitParamCtor, FullConstructor)
{
    Fit_Param<float> p("W", -1.0f, 5.0f, 2.0f, 0.25f, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(p.name, "W");
    EXPECT_FLOAT_EQ(p.min_val, -1.0f);
    EXPECT_FLOAT_EQ(p.max_val, 5.0f);
    EXPECT_FLOAT_EQ(p.value, 2.0f);
    EXPECT_FLOAT_EQ(p.step_size, 0.25f);
    EXPECT_EQ(p.bound_type, E_Bound_Type::LIMITED_LO_HI);
    EXPECT_EQ(p.opt_array_index, (size_t)-1);
}

TEST(FitParamCtor, CopyConstructorCopiesEveryField)
{
    Fit_Param<double> a("W", -1.0, 5.0, 2.0, 0.25, E_Bound_Type::FIT);
    a.opt_array_index = 7;

    Fit_Param<double> b(a);

    EXPECT_EQ(b.name, a.name);
    EXPECT_DOUBLE_EQ(b.min_val, a.min_val);
    EXPECT_DOUBLE_EQ(b.max_val, a.max_val);
    EXPECT_DOUBLE_EQ(b.value, a.value);
    EXPECT_DOUBLE_EQ(b.step_size, a.step_size);
    EXPECT_EQ(b.bound_type, a.bound_type);
    EXPECT_EQ(b.opt_array_index, (size_t)7);
}

TEST(FitParamCtor, CopyIsIndependent)
{
    Fit_Param<float> a("W", 1.0f);
    Fit_Param<float> b(a);
    b.value = 99.0f;
    EXPECT_FLOAT_EQ(a.value, 1.0f);
}

// ============================================================
// Fit_Param::bound_type_str
// ============================================================

TEST(BoundTypeStr, EveryEnumerator)
{
    Fit_Param<float> p;

    p.bound_type = E_Bound_Type::NOT_INIT;
    EXPECT_EQ(p.bound_type_str(), "Not Initialized");
    p.bound_type = E_Bound_Type::FIXED;
    EXPECT_EQ(p.bound_type_str(), "Fixed");
    p.bound_type = E_Bound_Type::LIMITED_LO_HI;
    EXPECT_EQ(p.bound_type_str(), "LIMITED LO HI");
    p.bound_type = E_Bound_Type::LIMITED_LO;
    EXPECT_EQ(p.bound_type_str(), "LIMITED LO");
    p.bound_type = E_Bound_Type::LIMITED_HI;
    EXPECT_EQ(p.bound_type_str(), "LIMITED HI");
    p.bound_type = E_Bound_Type::FIT;
    EXPECT_EQ(p.bound_type_str(), "FIT");
}

TEST(BoundTypeStr, UnknownValueFallsBackToNA)
{
    Fit_Param<double> p;
    p.bound_type = static_cast<E_Bound_Type>(99);
    EXPECT_EQ(p.bound_type_str(), "N/A");
}

// ============================================================
// Fit_Parameters: container basics
// ============================================================

TEST(FitParametersBasics, DefaultIsEmpty)
{
    Fit_Parameters<float> fp;
    EXPECT_EQ(fp.size(), (size_t)0);
    EXPECT_EQ(fp.size_non_fixed(), (size_t)0);
    EXPECT_FALSE(fp.contains("anything"));
    EXPECT_TRUE(fp.begin() == fp.end());
}

TEST(FitParametersBasics, AddParameterAndLookup)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 1.25));

    EXPECT_EQ(fp.size(), (size_t)1);
    EXPECT_TRUE(fp.contains("A"));
    EXPECT_DOUBLE_EQ(fp.value("A"), 1.25);
    EXPECT_EQ(fp.at("A").name, "A");
    EXPECT_EQ(fp.at("A").bound_type, E_Bound_Type::FIXED);
}

TEST(FitParametersBasics, AddParameterOverwritesSameName)
{
    Fit_Parameters<float> fp;
    fp.add_parameter(Fit_Param<float>("A", 1.0f));
    fp.add_parameter(Fit_Param<float>("A", 2.0f));

    EXPECT_EQ(fp.size(), (size_t)1);
    EXPECT_FLOAT_EQ(fp.value("A"), 2.0f);
}

TEST(FitParametersBasics, OperatorBracketDefaultCreatesMissingKey)
{
    Fit_Parameters<float> fp;
    Fit_Param<float>& p = fp["NEW"];

    EXPECT_EQ(fp.size(), (size_t)1);
    EXPECT_TRUE(fp.contains("NEW"));
    EXPECT_TRUE(std::isnan(p.value));
    // default constructed, so the name field is the placeholder not the key
    EXPECT_EQ(p.name, "N/A");

    p.value = 5.0f;
    EXPECT_FLOAT_EQ(fp.value("NEW"), 5.0f);
}

TEST(FitParametersBasics, AtOnMissingKeyThrows)
{
    Fit_Parameters<double> fp;
    EXPECT_THROW((void)fp.at("MISSING"), std::out_of_range);
}

TEST(FitParametersBasics, ValueOnMissingKeyThrows)
{
    Fit_Parameters<double> fp;
    EXPECT_THROW((void)fp.value("MISSING"), std::out_of_range);
}

TEST(FitParametersBasics, ValueOrReturnsDefaultWhenMissing)
{
    Fit_Parameters<float> fp;
    fp.add_parameter(Fit_Param<float>("A", 3.0f));

    EXPECT_FLOAT_EQ(fp.value_or("A", -1.0f), 3.0f);
    EXPECT_FLOAT_EQ(fp.value_or("MISSING", -1.0f), -1.0f);
}

TEST(FitParametersBasics, SizeNonFixedCountsOnlyFittableTypes)
{
    Fit_Parameters<float> fp;
    fp.add_parameter(Fit_Param<float>("not_init"));                                  // NOT_INIT
    fp.add_parameter(Fit_Param<float>("fixed",  1.0f, E_Bound_Type::FIXED));
    fp.add_parameter(Fit_Param<float>("fit",    1.0f, E_Bound_Type::FIT));
    fp.add_parameter(Fit_Param<float>("lo",     1.0f, E_Bound_Type::LIMITED_LO));
    fp.add_parameter(Fit_Param<float>("hi",     1.0f, E_Bound_Type::LIMITED_HI));
    fp.add_parameter(Fit_Param<float>("lohi",   1.0f, E_Bound_Type::LIMITED_LO_HI));

    EXPECT_EQ(fp.size(), (size_t)6);
    EXPECT_EQ(fp.size_non_fixed(), (size_t)4);  // NOT_INIT and FIXED excluded
}

TEST(FitParametersBasics, IterationVisitsEveryEntry)
{
    Fit_Parameters<double> fp = make_three_param_set<double>();

    size_t count = 0;
    double sum = 0.0;
    for (const auto& itr : fp)
    {
        count++;
        sum += itr.second.value;
    }
    EXPECT_EQ(count, (size_t)3);
    EXPECT_DOUBLE_EQ(sum, 6.0);
}

TEST(FitParametersBasics, CopyConstructorIsDeep)
{
    Fit_Parameters<float> a = make_three_param_set<float>();
    Fit_Parameters<float> b(a);

    EXPECT_EQ(b.size(), (size_t)3);
    EXPECT_FLOAT_EQ(b.value("A"), 1.0f);

    b["A"].value = 42.0f;
    EXPECT_FLOAT_EQ(a.value("A"), 1.0f);
    EXPECT_FLOAT_EQ(b.value("A"), 42.0f);
}

// ============================================================
// append_and_update
// ============================================================

TEST(AppendAndUpdate, AddsNewAndOverwritesExisting)
{
    Fit_Parameters<float> base;
    base.add_parameter(Fit_Param<float>("A", 1.0f, E_Bound_Type::FIT));
    base.add_parameter(Fit_Param<float>("B", 2.0f, E_Bound_Type::FIT));

    Fit_Parameters<float> other;
    other.add_parameter(Fit_Param<float>("B", 20.0f, E_Bound_Type::FIXED));
    other.add_parameter(Fit_Param<float>("C", 30.0f, E_Bound_Type::FIXED));

    base.append_and_update(other);

    EXPECT_EQ(base.size(), (size_t)3);
    EXPECT_FLOAT_EQ(base.value("A"), 1.0f);
    EXPECT_FLOAT_EQ(base.value("B"), 20.0f);
    EXPECT_EQ(base.at("B").bound_type, E_Bound_Type::FIXED);
    EXPECT_FLOAT_EQ(base.value("C"), 30.0f);
}

TEST(AppendAndUpdate, EmptySourceIsNoOp)
{
    Fit_Parameters<double> base = make_three_param_set<double>();
    Fit_Parameters<double> empty;

    base.append_and_update(empty);
    EXPECT_EQ(base.size(), (size_t)3);
}

// ============================================================
// to_array / from_array round trips
// ============================================================

TEST(ToFromArray, FixedParametersAreExcluded)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();

    std::vector<float> arr = fp.to_array();

    EXPECT_EQ(arr.size(), (size_t)2);  // A (FIT) and C (LIMITED_LO_HI); B is FIXED
    EXPECT_EQ(fp.at("B").opt_array_index, (size_t)-1);
    EXPECT_LT(fp.at("A").opt_array_index, (size_t)2);
    EXPECT_LT(fp.at("C").opt_array_index, (size_t)2);
    EXPECT_NE(fp.at("A").opt_array_index, fp.at("C").opt_array_index);

    // values present regardless of (unordered) iteration order
    EXPECT_FLOAT_EQ(arr[fp.at("A").opt_array_index], 1.0f);
    EXPECT_FLOAT_EQ(arr[fp.at("C").opt_array_index], 3.0f);
}

TEST(ToFromArray, AllFixedGivesEmptyArray)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 1.0));
    fp.add_parameter(Fit_Param<double>("B", 2.0));

    std::vector<double> arr = fp.to_array();
    EXPECT_TRUE(arr.empty());
}

TEST(ToFromArray, RoundTripRestoresModifiedValues)
{
    Fit_Parameters<double> fp = make_three_param_set<double>();

    std::vector<double> arr = fp.to_array();
    ASSERT_EQ(arr.size(), (size_t)2);
    for (auto& v : arr)
    {
        v *= 10.0;
    }
    fp.from_array(arr);

    EXPECT_DOUBLE_EQ(fp.value("A"), 10.0);
    EXPECT_DOUBLE_EQ(fp.value("C"), 30.0);
    EXPECT_DOUBLE_EQ(fp.value("B"), 2.0);  // FIXED, never in the array
}

TEST(ToFromArray, FromArrayPointerOverload)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    std::vector<float> arr = fp.to_array();
    ASSERT_EQ(arr.size(), (size_t)2);

    float raw[2] = { 7.0f, 8.0f };
    fp.from_array(raw, 2);

    EXPECT_FLOAT_EQ(fp.value("A"), raw[fp.at("A").opt_array_index]);
    EXPECT_FLOAT_EQ(fp.value("C"), raw[fp.at("C").opt_array_index]);
    EXPECT_FLOAT_EQ(fp.value("B"), 2.0f);
}

TEST(ToFromArray, FromArrayIgnoresOutOfRangeIndices)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    std::vector<float> arr = fp.to_array();
    ASSERT_EQ(arr.size(), (size_t)2);

    // Only hand back one element; the parameter mapped to index 1 keeps its value.
    float raw[1] = { 100.0f };
    fp.from_array(raw, 1);

    const std::string idx0_name = (fp.at("A").opt_array_index == 0) ? "A" : "C";
    const std::string idx1_name = (fp.at("A").opt_array_index == 0) ? "C" : "A";
    EXPECT_FLOAT_EQ(fp.value(idx0_name), 100.0f);
    EXPECT_FLOAT_EQ(fp.value(idx1_name), (idx1_name == "A") ? 1.0f : 3.0f);
}

TEST(ToFromArray, FromArrayIgnoresUnmappedParameters)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));
    // never ran to_array(), so opt_array_index is still (size_t)-1
    double raw[3] = { 9.0, 9.0, 9.0 };
    fp.from_array(raw, 3);
    EXPECT_DOUBLE_EQ(fp.value("A"), 1.0);
}

TEST(ToFromArray, FromArrayDConvertsFromDouble)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    std::vector<float> arr = fp.to_array();
    ASSERT_EQ(arr.size(), (size_t)2);

    std::vector<double> darr = { 1.5, 2.5 };
    fp.from_array_d(darr);

    EXPECT_FLOAT_EQ(fp.value("A"), (float)darr[fp.at("A").opt_array_index]);
    EXPECT_FLOAT_EQ(fp.value("C"), (float)darr[fp.at("C").opt_array_index]);
    EXPECT_FLOAT_EQ(fp.value("B"), 2.0f);
}

TEST(ToFromArray, FromArrayDIgnoresShortArray)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));
    std::vector<double> arr = fp.to_array();
    ASSERT_EQ(arr.size(), (size_t)1);

    std::vector<double> empty;
    fp.from_array_d(empty);
    EXPECT_DOUBLE_EQ(fp.value("A"), 1.0);
}

// ============================================================
// to_array_with_bounds
// ============================================================

TEST(ToArrayWithBounds, SkipsFixedAndKeepsVectorsAligned)
{
    Fit_Parameters<double> fp = make_three_param_set<double>();

    std::vector<double> fitp, lb, ub, step;
    fp.to_array_with_bounds(fitp, lb, ub, step);

    ASSERT_EQ(fitp.size(), (size_t)2);
    EXPECT_EQ(lb.size(), fitp.size());
    EXPECT_EQ(ub.size(), fitp.size());
    EXPECT_EQ(step.size(), fitp.size());

    const size_t ia = fp.at("A").opt_array_index;
    const size_t ic = fp.at("C").opt_array_index;
    ASSERT_LT(ia, fitp.size());
    ASSERT_LT(ic, fitp.size());
    EXPECT_NE(ia, ic);

    EXPECT_DOUBLE_EQ(fitp[ia], 1.0);
    EXPECT_DOUBLE_EQ(lb[ia], 0.0);
    EXPECT_DOUBLE_EQ(ub[ia], 10.0);
    EXPECT_DOUBLE_EQ(step[ia], 0.1);

    EXPECT_DOUBLE_EQ(fitp[ic], 3.0);
    EXPECT_DOUBLE_EQ(step[ic], 0.3);
}

TEST(ToArrayWithBounds, AppendsToNonEmptyVectors)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));

    std::vector<double> fitp = { -1.0 }, lb = { -1.0 }, ub = { -1.0 }, step = { -1.0 };
    fp.to_array_with_bounds(fitp, lb, ub, step);

    ASSERT_EQ(fitp.size(), (size_t)2);
    EXPECT_DOUBLE_EQ(fitp[0], -1.0);
    EXPECT_DOUBLE_EQ(fitp[1], 1.0);
    EXPECT_EQ(fp.at("A").opt_array_index, (size_t)1);
}

TEST(ToArrayWithBounds, RoundTripThroughFromArrayD)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();

    std::vector<double> fitp, lb, ub, step;
    fp.to_array_with_bounds(fitp, lb, ub, step);
    ASSERT_EQ(fitp.size(), (size_t)2);

    fitp[0] += 1.0;
    fitp[1] += 1.0;
    fp.from_array_d(fitp);

    EXPECT_FLOAT_EQ(fp.value("A"), 2.0f);
    EXPECT_FLOAT_EQ(fp.value("C"), 4.0f);
    EXPECT_FLOAT_EQ(fp.value("B"), 2.0f);
}

// ============================================================
// names_to_array
// ============================================================

TEST(NamesToArray, ReturnsEveryKeyIncludingFixed)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();

    std::vector<std::string> names = fp.names_to_array();

    ASSERT_EQ(names.size(), (size_t)3);
    EXPECT_NE(std::find(names.begin(), names.end(), "A"), names.end());
    EXPECT_NE(std::find(names.begin(), names.end(), "B"), names.end());
    EXPECT_NE(std::find(names.begin(), names.end(), "C"), names.end());

    // every parameter gets an index matching its slot in the returned vector
    for (size_t i = 0; i < names.size(); ++i)
    {
        EXPECT_EQ(fp.at(names[i]).opt_array_index, i);
    }
}

TEST(NamesToArray, EmptyContainerGivesEmptyVector)
{
    Fit_Parameters<double> fp;
    EXPECT_TRUE(fp.names_to_array().empty());
}

// ============================================================
// sum_values / divide_fit_values_by
// ============================================================

TEST(SumValues, OnlyNonFixedAndOnlyCommonKeys)
{
    Fit_Parameters<double> a = make_three_param_set<double>();

    Fit_Parameters<double> b;
    b.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 5.0, 0.1, E_Bound_Type::FIT));
    b.add_parameter(Fit_Param<double>("B", 0.0, 10.0, 5.0, 0.1, E_Bound_Type::FIT));
    b.add_parameter(Fit_Param<double>("D", 0.0, 10.0, 5.0, 0.1, E_Bound_Type::FIT));

    a.sum_values(b);

    EXPECT_DOUBLE_EQ(a.value("A"), 6.0);  // 1 + 5, FIT
    EXPECT_DOUBLE_EQ(a.value("B"), 2.0);  // FIXED in a, untouched
    EXPECT_DOUBLE_EQ(a.value("C"), 3.0);  // not in b
    EXPECT_FALSE(a.contains("D"));        // sum never adds keys
}

TEST(DivideFitValuesBy, OnlyNonFixed)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    fp.divide_fit_values_by(2.0f);

    EXPECT_FLOAT_EQ(fp.value("A"), 0.5f);
    EXPECT_FLOAT_EQ(fp.value("B"), 2.0f);  // FIXED
    EXPECT_FLOAT_EQ(fp.value("C"), 1.5f);
}

TEST(DivideFitValuesBy, DivideByZeroYieldsInfinity)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));
    fp.divide_fit_values_by(0.0);
    EXPECT_TRUE(std::isinf(fp.value("A")));
}

// ============================================================
// set_all / set_all_value / set_all_except
// ============================================================

TEST(SetAll, ChangesEveryBoundType)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    fp.set_all(E_Bound_Type::FIXED);

    EXPECT_EQ(fp.at("A").bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at("B").bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at("C").bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.size_non_fixed(), (size_t)0);
}

TEST(SetAllValue, OnlyMatchingBoundType)
{
    Fit_Parameters<double> fp = make_three_param_set<double>();
    fp.set_all_value(99.0, E_Bound_Type::FIT);

    EXPECT_DOUBLE_EQ(fp.value("A"), 99.0);  // FIT
    EXPECT_DOUBLE_EQ(fp.value("B"), 2.0);   // FIXED
    EXPECT_DOUBLE_EQ(fp.value("C"), 3.0);   // LIMITED_LO_HI
}

TEST(SetAllValue, NoMatchingTypeIsNoOp)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    fp.set_all_value(99.0f, E_Bound_Type::LIMITED_HI);

    EXPECT_FLOAT_EQ(fp.value("A"), 1.0f);
    EXPECT_FLOAT_EQ(fp.value("B"), 2.0f);
    EXPECT_FLOAT_EQ(fp.value("C"), 3.0f);
}

TEST(SetAllExcept, ExceptionsKeepTheirBoundType)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    std::vector<std::string> keep = { "A" };
    fp.set_all_except(E_Bound_Type::FIXED, keep);

    EXPECT_EQ(fp.at("A").bound_type, E_Bound_Type::FIT);
    EXPECT_EQ(fp.at("B").bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.at("C").bound_type, E_Bound_Type::FIXED);
    EXPECT_EQ(fp.size_non_fixed(), (size_t)1);
}

TEST(SetAllExcept, EmptyExceptionListActsLikeSetAll)
{
    Fit_Parameters<double> fp = make_three_param_set<double>();
    std::vector<std::string> none;
    fp.set_all_except(E_Bound_Type::FIT, none);

    EXPECT_EQ(fp.at("A").bound_type, E_Bound_Type::FIT);
    EXPECT_EQ(fp.at("B").bound_type, E_Bound_Type::FIT);
    EXPECT_EQ(fp.at("C").bound_type, E_Bound_Type::FIT);
}

TEST(SetAllExcept, UnknownNameInExceptionListIsIgnored)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    std::vector<std::string> keep = { "NOPE" };
    fp.set_all_except(E_Bound_Type::LIMITED_LO, keep);

    EXPECT_EQ(fp.at("A").bound_type, E_Bound_Type::LIMITED_LO);
    EXPECT_EQ(fp.at("B").bound_type, E_Bound_Type::LIMITED_LO);
    EXPECT_EQ(fp.at("C").bound_type, E_Bound_Type::LIMITED_LO);
}

// ============================================================
// update_values
// ============================================================

TEST(UpdateValues, CopiesFiniteValueMinMaxAndBoundType)
{
    Fit_Parameters<double> base;
    base.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIXED));

    Fit_Parameters<double> over;
    over.add_parameter(Fit_Param<double>("A", -5.0, 50.0, 7.0, 0.9, E_Bound_Type::FIT));

    base.update_values(&over);

    EXPECT_DOUBLE_EQ(base.value("A"), 7.0);
    EXPECT_DOUBLE_EQ(base.at("A").min_val, -5.0);
    EXPECT_DOUBLE_EQ(base.at("A").max_val, 50.0);
    EXPECT_EQ(base.at("A").bound_type, E_Bound_Type::FIT);
    // step_size is deliberately not copied
    EXPECT_DOUBLE_EQ(base.at("A").step_size, 0.1);
}

TEST(UpdateValues, NonFiniteValueKeepsOriginal)
{
    Fit_Parameters<float> base;
    base.add_parameter(Fit_Param<float>("A", 0.0f, 10.0f, 1.0f, 0.1f, E_Bound_Type::FIT));

    Fit_Parameters<float> over;
    over.add_parameter(Fit_Param<float>("A", 0.0f, 10.0f,
                                        std::numeric_limits<float>::quiet_NaN(),
                                        0.1f, E_Bound_Type::FIT));

    base.update_values(&over);
    EXPECT_FLOAT_EQ(base.value("A"), 1.0f);
}

TEST(UpdateValues, InfiniteValueKeepsOriginal)
{
    Fit_Parameters<double> base;
    base.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));

    Fit_Parameters<double> over;
    over.add_parameter(Fit_Param<double>("A", 0.0, 10.0,
                                         std::numeric_limits<double>::infinity(),
                                         0.1, E_Bound_Type::FIT));

    base.update_values(&over);
    EXPECT_DOUBLE_EQ(base.value("A"), 1.0);
}

TEST(UpdateValues, NanBoundsAreNotCopied)
{
    Fit_Parameters<double> base;
    base.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));

    Fit_Parameters<double> over;
    Fit_Param<double> p("A");            // all NaN, NOT_INIT
    p.value = 4.0;
    over.add_parameter(p);

    base.update_values(&over);

    EXPECT_DOUBLE_EQ(base.value("A"), 4.0);
    EXPECT_DOUBLE_EQ(base.at("A").min_val, 0.0);   // NaN min not copied
    EXPECT_DOUBLE_EQ(base.at("A").max_val, 10.0);  // NaN max not copied
    EXPECT_EQ(base.at("A").bound_type, E_Bound_Type::FIT);  // NOT_INIT not copied
}

TEST(UpdateValues, DoesNotAddNewKeysAndLeavesOthersAlone)
{
    Fit_Parameters<float> base = make_three_param_set<float>();

    Fit_Parameters<float> over;
    over.add_parameter(Fit_Param<float>("A", 0.0f, 10.0f, 9.0f, 0.1f, E_Bound_Type::FIT));
    over.add_parameter(Fit_Param<float>("Z", 0.0f, 10.0f, 9.0f, 0.1f, E_Bound_Type::FIT));

    base.update_values(&over);

    EXPECT_EQ(base.size(), (size_t)3);
    EXPECT_FALSE(base.contains("Z"));
    EXPECT_FLOAT_EQ(base.value("A"), 9.0f);
    EXPECT_FLOAT_EQ(base.value("B"), 2.0f);
    EXPECT_FLOAT_EQ(base.value("C"), 3.0f);
}

// ============================================================
// update_and_add_values / update_and_add_values_gt_zero
// ============================================================

TEST(UpdateAndAddValues, AddsEverythingFromOverride)
{
    Fit_Parameters<double> base;
    base.add_parameter(Fit_Param<double>("A", 1.0));

    Fit_Parameters<double> over;
    over.add_parameter(Fit_Param<double>("A", 9.0));
    over.add_parameter(Fit_Param<double>("B", -4.0));

    base.update_and_add_values(&over);

    EXPECT_EQ(base.size(), (size_t)2);
    EXPECT_DOUBLE_EQ(base.value("A"), 9.0);
    EXPECT_DOUBLE_EQ(base.value("B"), -4.0);
}

TEST(UpdateAndAddValuesGtZero, OnlyPositiveValuesAreTaken)
{
    Fit_Parameters<float> base;
    base.add_parameter(Fit_Param<float>("A", 1.0f));

    Fit_Parameters<float> over;
    over.add_parameter(Fit_Param<float>("A", 9.0f));
    over.add_parameter(Fit_Param<float>("B", -4.0f));
    over.add_parameter(Fit_Param<float>("C", 0.0f));
    over.add_parameter(Fit_Param<float>("D", 0.5f));

    base.update_and_add_values_gt_zero(&over);

    EXPECT_FLOAT_EQ(base.value("A"), 9.0f);
    EXPECT_FALSE(base.contains("B"));
    EXPECT_FALSE(base.contains("C"));  // 0 is not > 0
    EXPECT_FLOAT_EQ(base.value("D"), 0.5f);
}

// ============================================================
// update_follow_constraints
// ============================================================

TEST(UpdateFollowConstraints, InsideBoundsIsApplied)
{
    Fit_Parameters<double> base;
    base.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));

    Fit_Parameters<double> over;
    over.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 5.0, 0.1, E_Bound_Type::FIT));

    base.update_follow_constraints(&over);
    EXPECT_DOUBLE_EQ(base.value("A"), 5.0);
}

TEST(UpdateFollowConstraints, AboveMaxIsRejected)
{
    Fit_Parameters<double> base;
    base.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));

    Fit_Parameters<double> over;
    over.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 11.0, 0.1, E_Bound_Type::FIT));

    base.update_follow_constraints(&over);
    EXPECT_DOUBLE_EQ(base.value("A"), 1.0);
}

TEST(UpdateFollowConstraints, BelowMinIsRejected)
{
    Fit_Parameters<float> base;
    base.add_parameter(Fit_Param<float>("A", 0.0f, 10.0f, 1.0f, 0.1f, E_Bound_Type::FIT));

    Fit_Parameters<float> over;
    over.add_parameter(Fit_Param<float>("A", 0.0f, 10.0f, -1.0f, 0.1f, E_Bound_Type::FIT));

    base.update_follow_constraints(&over);
    EXPECT_FLOAT_EQ(base.value("A"), 1.0f);
}

TEST(UpdateFollowConstraints, EqualValueIsSkippedSoBoundsAreNotCopied)
{
    Fit_Parameters<double> base;
    base.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 1.0, 0.1, E_Bound_Type::FIT));

    Fit_Parameters<double> over;
    over.add_parameter(Fit_Param<double>("A", -99.0, 99.0, 1.0, 0.9, E_Bound_Type::FIXED));

    base.update_follow_constraints(&over);

    EXPECT_DOUBLE_EQ(base.at("A").min_val, 0.0);
    EXPECT_DOUBLE_EQ(base.at("A").max_val, 10.0);
    EXPECT_EQ(base.at("A").bound_type, E_Bound_Type::FIT);
}

TEST(UpdateFollowConstraints, MissingKeyInTargetThrows)
{
    Fit_Parameters<double> base;
    Fit_Parameters<double> over;
    over.add_parameter(Fit_Param<double>("A", 1.0));

    EXPECT_THROW(base.update_follow_constraints(&over), std::out_of_range);
}

// ============================================================
// update_value_to_constraints (clamping)
// ============================================================

TEST(UpdateValueToConstraints, ClampsAboveMax)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 50.0, 0.1, E_Bound_Type::FIT));
    fp.update_value_to_constraints();
    EXPECT_DOUBLE_EQ(fp.value("A"), 10.0);
}

TEST(UpdateValueToConstraints, ClampsBelowMin)
{
    Fit_Parameters<float> fp;
    fp.add_parameter(Fit_Param<float>("A", 2.0f, 10.0f, -50.0f, 0.1f, E_Bound_Type::LIMITED_LO_HI));
    fp.update_value_to_constraints();
    EXPECT_FLOAT_EQ(fp.value("A"), 2.0f);
}

TEST(UpdateValueToConstraints, InRangeIsUnchanged)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 5.0, 0.1, E_Bound_Type::FIT));
    fp.update_value_to_constraints();
    EXPECT_DOUBLE_EQ(fp.value("A"), 5.0);
}

TEST(UpdateValueToConstraints, FixedParametersAreNotClamped)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 0.0, 10.0, 50.0, 0.1, E_Bound_Type::FIXED));
    fp.update_value_to_constraints();
    EXPECT_DOUBLE_EQ(fp.value("A"), 50.0);
}

TEST(UpdateValueToConstraints, ExactlyOnBoundIsUnchanged)
{
    Fit_Parameters<float> fp;
    fp.add_parameter(Fit_Param<float>("lo", 0.0f, 10.0f, 0.0f, 0.1f, E_Bound_Type::FIT));
    fp.add_parameter(Fit_Param<float>("hi", 0.0f, 10.0f, 10.0f, 0.1f, E_Bound_Type::FIT));
    fp.update_value_to_constraints();
    EXPECT_FLOAT_EQ(fp.value("lo"), 0.0f);
    EXPECT_FLOAT_EQ(fp.value("hi"), 10.0f);
}

// ============================================================
// remove
// ============================================================

TEST(Remove, ByKey)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    fp.remove("B");
    EXPECT_EQ(fp.size(), (size_t)2);
    EXPECT_FALSE(fp.contains("B"));
}

TEST(Remove, MissingKeyIsNoOp)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    fp.remove("NOPE");
    EXPECT_EQ(fp.size(), (size_t)3);
}

TEST(Remove, ByParameterSet)
{
    Fit_Parameters<double> fp = make_three_param_set<double>();

    Fit_Parameters<double> to_remove;
    to_remove.add_parameter(Fit_Param<double>("A", 0.0));
    to_remove.add_parameter(Fit_Param<double>("ZZ", 0.0));  // not present, ignored

    fp.remove(&to_remove);

    EXPECT_EQ(fp.size(), (size_t)2);
    EXPECT_FALSE(fp.contains("A"));
    EXPECT_TRUE(fp.contains("B"));
    EXPECT_TRUE(fp.contains("C"));
}

TEST(Remove, EverythingLeavesEmptyContainer)
{
    Fit_Parameters<float> fp = make_three_param_set<float>();
    Fit_Parameters<float> all = make_three_param_set<float>();
    fp.remove(&all);
    EXPECT_EQ(fp.size(), (size_t)0);
}

// ============================================================
// print smoke tests
// ============================================================

TEST(PrintSmoke, PrintAndPrintNonFixedDoNotThrowForShortFields)
{
    // print() lays the table out with unsigned subtraction, so names must stay
    // under 24 characters and every number must render in under 10 characters.
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("COHERENT_SCT_AMPLITUDE", 0.0, 9.0, 1.5, 0.1, E_Bound_Type::FIT));
    fp.add_parameter(Fit_Param<double>("ENERGY_OFFSET", 0.0, 9.0, 2.5, 0.1, E_Bound_Type::FIXED));
    // a value outside its bounds exercises the red-highlight branch
    fp.add_parameter(Fit_Param<double>("OUT_OF_BOUNDS", 0.0, 1.0, 5.0, 0.1, E_Bound_Type::FIT));

    EXPECT_NO_THROW(fp.print());
    EXPECT_NO_THROW(fp.print_non_fixed());
}

TEST(PrintSmoke, PrintOnEmptyContainer)
{
    Fit_Parameters<float> fp;
    EXPECT_NO_THROW(fp.print());
    EXPECT_NO_THROW(fp.print_non_fixed());
}

// REGRESSION TEST for a fixed bug (fit_parameters.cpp, Fit_Parameters::print()).
// print() used to compute the column padding as `size_t spaces = 10 - value.length()`.
// Any parameter built with the two-argument Fit_Param(name, value) constructor gets
// max_val = numeric_limits<T>::max(), whose std::to_string() form is 46 characters, so
// the subtraction wrapped around and std::string::append(huge, ' ') threw
// std::length_error. The same wrap happened for any name longer than 24 chars.
// print() now pads through a pad_to(s, width) helper that only appends when
// s.length() < width, so over-wide fields are simply left unpadded.
// print_non_fixed() shares the same call site in the pretty-printing path, so it is
// exercised here too.
TEST(PrintSmoke, PrintSurvivesWideValuesAndLongNames)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 1.0));  // max_val == DBL_MAX, FIXED
    fp.add_parameter(Fit_Param<double>("A_NAME_LONGER_THAN_TWENTY_FOUR_CHARACTERS",
                                       0.0, 9.0, 1.0, 0.1, E_Bound_Type::FIT));
    // a non-fixed parameter that also carries the 46-character DBL_MAX bound, so
    // print_non_fixed() sees a wide field as well
    fp.add_parameter(Fit_Param<double>("WIDE_AND_NON_FIXED", 1.0, E_Bound_Type::FIT));

    EXPECT_NO_THROW(fp.print());
    EXPECT_NO_THROW(fp.print_non_fixed());
}

// REGRESSION TEST for a fixed bug (fit_parameters.cpp,
// Fit_Parameters::from_array(std::vector<T>&)). It used to take `&arr[0]`
// unconditionally, which is undefined behaviour for an empty vector (libc++ asserts
// in a hardened build). An empty array is reachable whenever every parameter is
// FIXED, since to_array() then returns nothing. It now calls arr.data().
TEST(ToFromArray, FromArrayHandlesEmptyVector)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>("A", 1.0));  // FIXED, so to_array() is empty
    std::vector<double> arr = fp.to_array();
    ASSERT_TRUE(arr.empty());
    EXPECT_NO_THROW(fp.from_array(arr));
    // the FIXED parameter is untouched by the no-op round trip
    EXPECT_DOUBLE_EQ(fp.value("A"), 1.0);
}

// ============================================================
// get_energy_range
// ============================================================

TEST(GetEnergyRange, NormalCase)
{
    // (1.0 - 0.0) / 0.01 = 100, (11.0 - 0.0) / 0.01 = 1100
    Range r = get_energy_range<double>(1.0, 11.0, 2048, 0.0, 0.01);
    EXPECT_EQ(r.min, (size_t)100);
    EXPECT_EQ(r.max, (size_t)1100);
    EXPECT_EQ(r.count(), (size_t)1001);
}

TEST(GetEnergyRange, MaxClampedToSpectraSize)
{
    Range r = get_energy_range<float>(1.0f, 11.0f, 512, 0.0f, 0.01f);
    EXPECT_EQ(r.min, (size_t)100);
    EXPECT_EQ(r.max, (size_t)511);
}

TEST(GetEnergyRange, MaxBelowMinIsClampedToLastChannel)
{
    // reversed energies: computed max (100) <= computed min (500)
    Range r = get_energy_range<double>(5.0, 1.0, 2048, 0.0, 0.01);
    EXPECT_EQ(r.min, (size_t)500);
    EXPECT_EQ(r.max, (size_t)2047);
}

TEST(GetEnergyRange, MinBeyondSpectraIsResetToZero)
{
    // min (500) ends up greater than the clamped max (99)
    Range r = get_energy_range<double>(5.0, 1.0, 100, 0.0, 0.01);
    EXPECT_EQ(r.min, (size_t)0);
    EXPECT_EQ(r.max, (size_t)99);
}

TEST(GetEnergyRange, EnergyOffsetIsSubtracted)
{
    // (2.0 - 1.0) / 0.01 = 100, (6.0 - 1.0) / 0.01 = 500
    Range r = get_energy_range<double>(2.0, 6.0, 2048, 1.0, 0.01);
    EXPECT_EQ(r.min, (size_t)100);
    EXPECT_EQ(r.max, (size_t)500);
}

TEST(GetEnergyRange, RoundsToNearestChannel)
{
    // 1.004 / 0.01 = 100.4 -> 100 ; 1.006 / 0.01 = 100.6 -> 101
    Range lo = get_energy_range<double>(1.004, 1.004, 2048, 0.0, 0.01);
    EXPECT_EQ(lo.min, (size_t)100);
    Range hi = get_energy_range<double>(1.006, 1.006, 2048, 0.0, 0.01);
    EXPECT_EQ(hi.min, (size_t)101);
}

TEST(GetEnergyRange, FitParametersOverload)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>(STR_MIN_ENERGY_TO_FIT, 1.0));
    fp.add_parameter(Fit_Param<double>(STR_MAX_ENERGY_TO_FIT, 11.0));
    fp.add_parameter(Fit_Param<double>(STR_ENERGY_OFFSET, 0.0));
    fp.add_parameter(Fit_Param<double>(STR_ENERGY_SLOPE, 0.01));

    Range r = get_energy_range<double>(2048, &fp);
    EXPECT_EQ(r.min, (size_t)100);
    EXPECT_EQ(r.max, (size_t)1100);
}

TEST(GetEnergyRange, FitParametersOverloadThrowsOnMissingKey)
{
    Fit_Parameters<float> fp;  // empty
    EXPECT_THROW((void)get_energy_range<float>(2048, &fp), std::out_of_range);
}

// ============================================================
// generate_energy_array
// ============================================================

TEST(GenerateEnergyArray, LinearPlusQuadratic)
{
    Range r(0, 4);
    ArrayTr<double> ev = generate_energy_array<double>(r, 1.0, 0.5, 0.1);

    ASSERT_EQ(ev.size(), (Eigen::Index)5);
    EXPECT_NEAR(ev[0], 1.0, 1e-12);
    EXPECT_NEAR(ev[1], 1.6, 1e-12);
    EXPECT_NEAR(ev[2], 2.4, 1e-12);
    EXPECT_NEAR(ev[3], 3.4, 1e-12);
    EXPECT_NEAR(ev[4], 4.6, 1e-12);
}

TEST(GenerateEnergyArray, NonZeroRangeStart)
{
    Range r(10, 12);
    ArrayTr<float> ev = generate_energy_array<float>(r, 0.0f, 1.0f, 0.0f);

    ASSERT_EQ(ev.size(), (Eigen::Index)3);
    EXPECT_FLOAT_EQ(ev[0], 10.0f);
    EXPECT_FLOAT_EQ(ev[1], 11.0f);
    EXPECT_FLOAT_EQ(ev[2], 12.0f);
}

TEST(GenerateEnergyArray, SingleChannel)
{
    Range r(3, 3);
    ArrayTr<double> ev = generate_energy_array<double>(r, 2.0, 1.0, 0.0);
    ASSERT_EQ(ev.size(), (Eigen::Index)1);
    EXPECT_DOUBLE_EQ(ev[0], 5.0);
}

TEST(GenerateEnergyArray, FitParametersOverloadMatchesExplicit)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>(STR_ENERGY_OFFSET, 1.0));
    fp.add_parameter(Fit_Param<double>(STR_ENERGY_SLOPE, 0.5));
    fp.add_parameter(Fit_Param<double>(STR_ENERGY_QUADRATIC, 0.1));

    Range r(0, 4);
    ArrayTr<double> a = generate_energy_array<double>(r, &fp);
    ArrayTr<double> b = generate_energy_array<double>(r, 1.0, 0.5, 0.1);

    ASSERT_EQ(a.size(), b.size());
    for (Eigen::Index i = 0; i < a.size(); ++i)
    {
        EXPECT_NEAR(a[i], b[i], 1e-12);
    }
}

TEST(GenerateEnergyArray, NullFitParametersGivesZeros)
{
    Range r(0, 3);
    const Fit_Parameters<float>* null_params = nullptr;
    ArrayTr<float> ev = generate_energy_array<float>(r, null_params);

    ASSERT_EQ(ev.size(), (Eigen::Index)4);
    for (Eigen::Index i = 0; i < ev.size(); ++i)
    {
        EXPECT_FLOAT_EQ(ev[i], 0.0f);
    }
}

TEST(GenerateEnergyArray, MissingCalibrationKeysDefaultToZero)
{
    Fit_Parameters<double> fp;
    fp.add_parameter(Fit_Param<double>(STR_ENERGY_SLOPE, 2.0));
    // ENERGY_OFFSET and ENERGY_QUADRATIC missing -> treated as 0

    Range r(0, 2);
    ArrayTr<double> ev = generate_energy_array<double>(r, &fp);

    ASSERT_EQ(ev.size(), (Eigen::Index)3);
    EXPECT_DOUBLE_EQ(ev[0], 0.0);
    EXPECT_DOUBLE_EQ(ev[1], 2.0);
    EXPECT_DOUBLE_EQ(ev[2], 4.0);
}

// ============================================================
// Fitting_Routine_To_Str
// ============================================================

TEST(FittingRoutines, StringTableIsComplete)
{
    EXPECT_EQ(Fitting_Routine_To_Str.size(), (size_t)6);
    EXPECT_EQ(Fitting_Routine_To_Str.at(Fitting_Routines::ROI), STR_FIT_ROI);
    EXPECT_EQ(Fitting_Routine_To_Str.at(Fitting_Routines::GAUSS_TAILS), STR_FIT_GAUSS_TAILS);
    EXPECT_EQ(Fitting_Routine_To_Str.at(Fitting_Routines::GAUSS_MATRIX), STR_FIT_GAUSS_MATRIX);
    EXPECT_EQ(Fitting_Routine_To_Str.at(Fitting_Routines::SVD), STR_FIT_SVD);
    EXPECT_EQ(Fitting_Routine_To_Str.at(Fitting_Routines::NNLS), STR_FIT_NNLS);
    EXPECT_EQ(Fitting_Routine_To_Str.at(Fitting_Routines::GPU_NNLS), STR_FIT_GPU_NNLS);
}

TEST(FittingRoutines, EnumeratorsAreDistinctBitFlags)
{
    EXPECT_EQ((int)Fitting_Routines::ROI, 1);
    EXPECT_EQ((int)Fitting_Routines::GAUSS_TAILS, 2);
    EXPECT_EQ((int)Fitting_Routines::GAUSS_MATRIX, 4);
    EXPECT_EQ((int)Fitting_Routines::SVD, 8);
    EXPECT_EQ((int)Fitting_Routines::NNLS, 16);
    EXPECT_EQ((int)Fitting_Routines::GPU_NNLS, 32);
}

// ============================================================
// float / double parity
// ============================================================

TEST(TemplateParity, FloatAndDoubleBehaveTheSame)
{
    Fit_Parameters<float> f = make_three_param_set<float>();
    Fit_Parameters<double> d = make_three_param_set<double>();

    EXPECT_EQ(f.size(), d.size());
    EXPECT_EQ(f.size_non_fixed(), d.size_non_fixed());
    EXPECT_EQ(f.to_array().size(), d.to_array().size());

    f.divide_fit_values_by(4.0f);
    d.divide_fit_values_by(4.0);
    EXPECT_NEAR((double)f.value("A"), d.value("A"), 1e-6);
    EXPECT_NEAR((double)f.value("C"), d.value("C"), 1e-6);
}
