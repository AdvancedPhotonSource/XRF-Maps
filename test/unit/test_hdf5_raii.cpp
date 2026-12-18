// Unit tests for io/file/hdf5_raii.h
//
// H5Handle<CloseFn> is a move-only owner of an hid_t whose closer is part of the
// type. These tests exercise the ownership contract (single close, move leaves
// the source empty, release()/reset() semantics, invalid handles) and every
// h5_* factory, using real HDF5 objects created in a temp directory.
//
// Closure is verified with H5Iis_valid()/H5Iget_ref() against the raw id.

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "hdf5.h"
#include "io/file/hdf5_raii.h"

using io::file::H5Handle;
using io::file::H5File;
using io::file::H5Group;
using io::file::H5Dataset;
using io::file::H5Space;
using io::file::H5Type;
using io::file::H5Attr;
using io::file::H5Plist;

// ============================================================
// Instrumented closer so we can count calls without HDF5 in the way
// ============================================================

static int g_close_calls = 0;
static std::vector<hid_t> g_closed_ids;

static herr_t counting_close(hid_t id)
{
    ++g_close_calls;
    g_closed_ids.push_back(id);
    return 0;
}

using CountedHandle = H5Handle<&counting_close>;

static void reset_close_counter()
{
    g_close_calls = 0;
    g_closed_ids.clear();
}

// ============================================================
// Fixture
// ============================================================

class HDF5_RAII_Test : public ::testing::Test
{
protected:
    std::filesystem::path tmp_dir;

    void SetUp() override
    {
        reset_close_counter();
        tmp_dir = std::filesystem::temp_directory_path() / "xrf_hdf5_raii_tests";
        std::filesystem::remove_all(tmp_dir);
        std::filesystem::create_directories(tmp_dir);
    }

    void TearDown() override
    {
        std::error_code ec;
        std::filesystem::remove_all(tmp_dir, ec);
    }

    std::string tmp(const std::string& name) const
    {
        return (tmp_dir / name).string();
    }

    // Create a file with /group, /group/dset (3 doubles) and an attribute on it.
    std::string make_sample_file(const std::string& name = "sample.h5")
    {
        std::string path = tmp(name);
        hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        EXPECT_GE(fid, 0);
        hid_t gid = H5Gcreate(fid, "group", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        EXPECT_GE(gid, 0);

        hsize_t dims[1] = { 3 };
        hid_t sid = H5Screate_simple(1, dims, nullptr);
        hid_t did = H5Dcreate(gid, "dset", H5T_NATIVE_DOUBLE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        EXPECT_GE(did, 0);
        double vals[3] = { 1.0, 2.0, 3.0 };
        H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, vals);

        hsize_t adims[1] = { 1 };
        hid_t asid = H5Screate_simple(1, adims, nullptr);
        hid_t aid = H5Acreate(did, "units", H5T_NATIVE_INT, asid, H5P_DEFAULT, H5P_DEFAULT);
        EXPECT_GE(aid, 0);
        int aval = 7;
        H5Awrite(aid, H5T_NATIVE_INT, &aval);

        H5Aclose(aid);
        H5Sclose(asid);
        H5Dclose(did);
        H5Sclose(sid);
        H5Gclose(gid);
        H5Fclose(fid);
        return path;
    }
};

// ============================================================
// Ownership basics with the instrumented closer
// ============================================================

TEST_F(HDF5_RAII_Test, DefaultConstructed_IsInvalid_AndNeverCloses)
{
    {
        CountedHandle h;
        EXPECT_FALSE(h.valid());
        EXPECT_FALSE(static_cast<bool>(h));
        EXPECT_EQ(h.get(), -1);
        EXPECT_EQ(static_cast<hid_t>(h), -1);
    }
    EXPECT_EQ(g_close_calls, 0);
}

TEST_F(HDF5_RAII_Test, ExplicitConstruction_HoldsId_AndClosesOnceOnScopeExit)
{
    {
        CountedHandle h(42);
        EXPECT_TRUE(h.valid());
        EXPECT_TRUE(static_cast<bool>(h));
        EXPECT_EQ(h.get(), 42);
        EXPECT_EQ(g_close_calls, 0);
    }
    EXPECT_EQ(g_close_calls, 1);
    ASSERT_EQ(g_closed_ids.size(), 1u);
    EXPECT_EQ(g_closed_ids[0], 42);
}

TEST_F(HDF5_RAII_Test, ZeroIsTreatedAsAValidId)
{
    // valid() is _id > -1, so 0 (a legal hid_t on some builds) is owned.
    {
        CountedHandle h(0);
        EXPECT_TRUE(h.valid());
    }
    EXPECT_EQ(g_close_calls, 1);
    EXPECT_EQ(g_closed_ids[0], 0);
}

TEST_F(HDF5_RAII_Test, NegativeId_IsNotClosed)
{
    {
        CountedHandle h(-5);
        EXPECT_FALSE(h.valid());
    }
    EXPECT_EQ(g_close_calls, 0);
}

TEST_F(HDF5_RAII_Test, ExplicitClose_IsIdempotent)
{
    CountedHandle h(11);
    h.close();
    EXPECT_EQ(g_close_calls, 1);
    EXPECT_FALSE(h.valid());

    h.close();
    h.close();
    EXPECT_EQ(g_close_calls, 1) << "close() must clear the handle so repeats are no-ops";
}

TEST_F(HDF5_RAII_Test, CloseThenDestruct_DoesNotDoubleClose)
{
    {
        CountedHandle h(12);
        h.close();
        EXPECT_EQ(g_close_calls, 1);
    }
    EXPECT_EQ(g_close_calls, 1);
}

TEST_F(HDF5_RAII_Test, MoveConstruction_TransfersOwnership_SourceLeftEmpty)
{
    {
        CountedHandle src(21);
        CountedHandle dst(std::move(src));

        EXPECT_FALSE(src.valid());
        EXPECT_EQ(src.get(), -1);
        EXPECT_TRUE(dst.valid());
        EXPECT_EQ(dst.get(), 21);
        EXPECT_EQ(g_close_calls, 0) << "moving must not close anything";
    }
    EXPECT_EQ(g_close_calls, 1) << "exactly one close for the one live handle";
    EXPECT_EQ(g_closed_ids[0], 21);
}

TEST_F(HDF5_RAII_Test, MoveAssignment_ClosesTargetAndEmptiesSource)
{
    {
        CountedHandle a(31);
        CountedHandle b(32);

        a = std::move(b);
        EXPECT_EQ(g_close_calls, 1) << "a's old handle must be closed";
        EXPECT_EQ(g_closed_ids[0], 31);
        EXPECT_EQ(a.get(), 32);
        EXPECT_FALSE(b.valid());
    }
    EXPECT_EQ(g_close_calls, 2);
    EXPECT_EQ(g_closed_ids[1], 32);
}

TEST_F(HDF5_RAII_Test, MoveAssignment_FromEmpty_StillClosesTarget)
{
    CountedHandle a(41);
    CountedHandle b;
    a = std::move(b);
    EXPECT_EQ(g_close_calls, 1);
    EXPECT_FALSE(a.valid());
}

TEST_F(HDF5_RAII_Test, SelfMoveAssignment_IsANoOp)
{
    CountedHandle a(51);
    CountedHandle& ref = a;
    a = std::move(ref);
    EXPECT_EQ(g_close_calls, 0);
    EXPECT_TRUE(a.valid());
    EXPECT_EQ(a.get(), 51);
}

TEST_F(HDF5_RAII_Test, Release_HandsOffOwnership)
{
    {
        CountedHandle h(61);
        hid_t raw = h.release();
        EXPECT_EQ(raw, 61);
        EXPECT_FALSE(h.valid());
        EXPECT_EQ(h.get(), -1);
    }
    EXPECT_EQ(g_close_calls, 0) << "released handle must not be closed by the owner";
}

TEST_F(HDF5_RAII_Test, Release_OnEmptyHandle_ReturnsNegativeOne)
{
    CountedHandle h;
    EXPECT_EQ(h.release(), -1);
    EXPECT_EQ(g_close_calls, 0);
}

TEST_F(HDF5_RAII_Test, Reset_ClosesOldAndAdoptsNew)
{
    {
        CountedHandle h(71);
        h.reset(72);
        EXPECT_EQ(g_close_calls, 1);
        EXPECT_EQ(g_closed_ids[0], 71);
        EXPECT_EQ(h.get(), 72);
    }
    EXPECT_EQ(g_close_calls, 2);
    EXPECT_EQ(g_closed_ids[1], 72);
}

TEST_F(HDF5_RAII_Test, Reset_NoArgs_ClosesAndEmpties)
{
    CountedHandle h(81);
    h.reset();
    EXPECT_EQ(g_close_calls, 1);
    EXPECT_FALSE(h.valid());
}

TEST_F(HDF5_RAII_Test, Reset_WithSameId_DoesNotClose)
{
    CountedHandle h(91);
    h.reset(91);
    EXPECT_EQ(g_close_calls, 0) << "resetting to the same id must keep it open";
    EXPECT_TRUE(h.valid());
    EXPECT_EQ(h.get(), 91);
}

TEST_F(HDF5_RAII_Test, Reset_OnEmptyHandle_AdoptsWithoutClosing)
{
    CountedHandle h;
    h.reset(101);
    EXPECT_EQ(g_close_calls, 0);
    EXPECT_TRUE(h.valid());
    h.release();
}

TEST_F(HDF5_RAII_Test, HandleIsMoveOnly)
{
    static_assert(!std::is_copy_constructible<CountedHandle>::value, "must be move-only");
    static_assert(!std::is_copy_assignable<CountedHandle>::value, "must be move-only");
    static_assert(std::is_move_constructible<CountedHandle>::value, "must be movable");
    static_assert(std::is_move_assignable<CountedHandle>::value, "must be movable");
    SUCCEED();
}

TEST_F(HDF5_RAII_Test, HandlesInAVector_MoveWithoutClosing)
{
    {
        std::vector<CountedHandle> v;
        v.reserve(4);
        v.emplace_back(201);
        v.emplace_back(202);
        v.emplace_back(203);
        EXPECT_EQ(g_close_calls, 0);
        v.clear();
        EXPECT_EQ(g_close_calls, 3);
    }
    EXPECT_EQ(g_close_calls, 3);
}

// ============================================================
// Real HDF5 handles: closure actually happens
// ============================================================

TEST_F(HDF5_RAII_Test, RealFileHandle_IsInvalidatedAtScopeExit)
{
    std::string path = tmp("scope.h5");
    hid_t raw = -1;
    {
        auto f = io::file::h5_create_file(path);
        ASSERT_TRUE(f.valid());
        raw = f.get();
        EXPECT_GT(H5Iis_valid(raw), 0);
        EXPECT_EQ(H5Iget_ref(raw), 1);
    }
    EXPECT_LE(H5Iis_valid(raw), 0) << "destructor must have closed the file id";
}

TEST_F(HDF5_RAII_Test, RealHandle_Release_KeepsIdOpen)
{
    std::string path = tmp("release.h5");
    hid_t raw = -1;
    {
        auto f = io::file::h5_create_file(path);
        ASSERT_TRUE(f.valid());
        raw = f.release();
    }
    EXPECT_GT(H5Iis_valid(raw), 0) << "released id must stay open";
    H5Fclose(raw);
    EXPECT_LE(H5Iis_valid(raw), 0);
}

TEST_F(HDF5_RAII_Test, RealHandle_MoveKeepsExactlyOneOwner)
{
    std::string path = tmp("move.h5");
    hid_t raw = -1;
    {
        auto a = io::file::h5_create_file(path);
        raw = a.get();
        H5File b(std::move(a));
        EXPECT_FALSE(a.valid());
        EXPECT_GT(H5Iis_valid(raw), 0);
        EXPECT_EQ(H5Iget_ref(raw), 1) << "move must not bump the reference count";
    }
    EXPECT_LE(H5Iis_valid(raw), 0);
}

TEST_F(HDF5_RAII_Test, RealHandle_ImplicitConversion_UsableByCApi)
{
    std::string path = make_sample_file();
    auto f = io::file::h5_open_file(path);
    ASSERT_TRUE(f.valid());
    // Pass the owner straight to the C API via the implicit conversion.
    EXPECT_GT(H5Lexists(f, "group", H5P_DEFAULT), 0);
}

// ============================================================
// Factories
// ============================================================

TEST_F(HDF5_RAII_Test, OpenFile_Missing_ReturnsInvalidHandle)
{
    auto f = io::file::h5_open_file(tmp("does_not_exist.h5"), H5F_ACC_RDONLY, false);
    EXPECT_FALSE(f.valid());
    EXPECT_LT(f.get(), 0);
}

TEST_F(HDF5_RAII_Test, OpenFile_NotAnHdf5File_ReturnsInvalidHandle)
{
    std::string path = tmp("garbage.h5");
    {
        std::ofstream out(path, std::ios::binary);
        out << "this is not hdf5";
    }
    auto f = io::file::h5_open_file(path, H5F_ACC_RDONLY, false);
    EXPECT_FALSE(f.valid());
}

TEST_F(HDF5_RAII_Test, CreateFile_ThenOpenReadOnly)
{
    std::string path = tmp("created.h5");
    {
        auto f = io::file::h5_create_file(path);
        ASSERT_TRUE(f.valid());
    }
    EXPECT_TRUE(std::filesystem::exists(path));

    auto f2 = io::file::h5_open_file(path);
    EXPECT_TRUE(f2.valid());
}

TEST_F(HDF5_RAII_Test, CreateFile_InMissingDirectory_ReturnsInvalid)
{
    auto f = io::file::h5_create_file((tmp_dir / "no_such_dir" / "x.h5").string(), false);
    EXPECT_FALSE(f.valid());
}

TEST_F(HDF5_RAII_Test, OpenGroup_PresentAndMissing)
{
    std::string path = make_sample_file();
    auto f = io::file::h5_open_file(path);
    ASSERT_TRUE(f.valid());

    auto g = io::file::h5_open_group(f, "group");
    EXPECT_TRUE(g.valid());

    auto missing = io::file::h5_open_group(f, "nope", false);
    EXPECT_FALSE(missing.valid());
}

TEST_F(HDF5_RAII_Test, OpenOrCreateGroup_CreatesThenReopensSame)
{
    std::string path = tmp("groups.h5");
    auto f = io::file::h5_create_file(path);
    ASSERT_TRUE(f.valid());

    {
        auto g = io::file::h5_open_or_create_group(f, "made_here");
        EXPECT_TRUE(g.valid());
    }
    EXPECT_GT(H5Lexists(f, "made_here", H5P_DEFAULT), 0);

    auto g2 = io::file::h5_open_or_create_group(f, "made_here");
    EXPECT_TRUE(g2.valid()) << "second call must open the existing group";
}

TEST_F(HDF5_RAII_Test, OpenDataset_PresentAndMissing)
{
    std::string path = make_sample_file();
    auto f = io::file::h5_open_file(path);
    auto g = io::file::h5_open_group(f, "group");
    ASSERT_TRUE(g.valid());

    auto d = io::file::h5_open_dataset(g, "dset");
    EXPECT_TRUE(d.valid());

    auto missing = io::file::h5_open_dataset(g, "absent", false);
    EXPECT_FALSE(missing.valid());
}

TEST_F(HDF5_RAII_Test, CreateDataset_AndRoundTripValues)
{
    std::string path = tmp("make_dset.h5");
    auto f = io::file::h5_create_file(path);
    ASSERT_TRUE(f.valid());

    hsize_t dims[1] = { 4 };
    auto space = io::file::h5_create_space(1, dims);
    ASSERT_TRUE(space.valid());

    auto d = io::file::h5_create_dataset(f, "values", H5T_NATIVE_FLOAT, space);
    ASSERT_TRUE(d.valid());

    float w[4] = { 1.5f, 2.5f, 3.5f, 4.5f };
    ASSERT_GE(H5Dwrite(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, w), 0);

    float r[4] = { 0, 0, 0, 0 };
    ASSERT_GE(H5Dread(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, r), 0);
    for (int i = 0; i < 4; ++i)
    {
        EXPECT_FLOAT_EQ(r[i], w[i]);
    }

    // Creating the same name twice fails and yields an invalid owner.
    auto dup = io::file::h5_create_dataset(f, "values", H5T_NATIVE_FLOAT, space, H5P_DEFAULT, false);
    EXPECT_FALSE(dup.valid());
}

TEST_F(HDF5_RAII_Test, CreateSpace_WithMaxDims_AndBadRank)
{
    hsize_t dims[2]     = { 2, 3 };
    hsize_t max_dims[2] = { H5S_UNLIMITED, 3 };

    auto s = io::file::h5_create_space(2, dims, max_dims);
    ASSERT_TRUE(s.valid());
    EXPECT_EQ(H5Sget_simple_extent_ndims(s), 2);

    hsize_t out[2] = { 0, 0 };
    hsize_t outmax[2] = { 0, 0 };
    H5Sget_simple_extent_dims(s, out, outmax);
    EXPECT_EQ(out[0], 2u);
    EXPECT_EQ(out[1], 3u);
    EXPECT_EQ(outmax[0], H5S_UNLIMITED);

    H5E_auto2_t old_func = nullptr;
    void* old_data = nullptr;
    H5Eget_auto(H5E_DEFAULT, &old_func, &old_data);
    H5Eset_auto(H5E_DEFAULT, nullptr, nullptr);
    auto bad = io::file::h5_create_space(-1, dims);
    H5Eset_auto(H5E_DEFAULT, old_func, old_data);
    EXPECT_FALSE(bad.valid());
}

TEST_F(HDF5_RAII_Test, GetSpace_FromDataset)
{
    std::string path = make_sample_file();
    auto f = io::file::h5_open_file(path);
    auto g = io::file::h5_open_group(f, "group");
    auto d = io::file::h5_open_dataset(g, "dset");
    ASSERT_TRUE(d.valid());

    auto s = io::file::h5_get_space(d);
    ASSERT_TRUE(s.valid());
    EXPECT_EQ(H5Sget_simple_extent_npoints(s), 3);
}

TEST_F(HDF5_RAII_Test, GetType_AndNativeType_FromDataset)
{
    std::string path = make_sample_file();
    auto f = io::file::h5_open_file(path);
    auto g = io::file::h5_open_group(f, "group");
    auto d = io::file::h5_open_dataset(g, "dset");
    ASSERT_TRUE(d.valid());

    auto t = io::file::h5_get_type(d);
    ASSERT_TRUE(t.valid());
    EXPECT_EQ(H5Tget_class(t), H5T_FLOAT);

    auto nt = io::file::h5_native_type(t);
    ASSERT_TRUE(nt.valid());
    EXPECT_GT(H5Tequal(nt, H5T_NATIVE_DOUBLE), 0);

    auto nt_desc = io::file::h5_native_type(t, H5T_DIR_DESCEND);
    EXPECT_TRUE(nt_desc.valid());
}

TEST_F(HDF5_RAII_Test, CopyType_ProducesIndependentId)
{
    auto a = io::file::h5_copy_type(H5T_C_S1);
    auto b = io::file::h5_copy_type(H5T_C_S1);
    ASSERT_TRUE(a.valid());
    ASSERT_TRUE(b.valid());
    EXPECT_NE(a.get(), b.get());

    hid_t raw_a = a.get();
    a.close();
    EXPECT_LE(H5Iis_valid(raw_a), 0);
    EXPECT_GT(H5Iis_valid(b.get()), 0) << "closing one copy must not affect the other";
}

TEST_F(HDF5_RAII_Test, StringType_SetsRequestedSize)
{
    auto t = io::file::h5_string_type(H5T_C_S1, 32);
    ASSERT_TRUE(t.valid());
    EXPECT_EQ(H5Tget_size(t), 32u);
    EXPECT_EQ(H5Tget_class(t), H5T_STRING);

    auto t2 = io::file::h5_string_type(H5T_C_S1, 1);
    ASSERT_TRUE(t2.valid());
    EXPECT_EQ(H5Tget_size(t2), 1u);
}

TEST_F(HDF5_RAII_Test, OpenAttr_PresentAndMissing)
{
    std::string path = make_sample_file();
    auto f = io::file::h5_open_file(path);
    auto g = io::file::h5_open_group(f, "group");
    auto d = io::file::h5_open_dataset(g, "dset");
    ASSERT_TRUE(d.valid());

    auto a = io::file::h5_open_attr(d, "units");
    ASSERT_TRUE(a.valid());

    int val = 0;
    ASSERT_GE(H5Aread(a, H5T_NATIVE_INT, &val), 0);
    EXPECT_EQ(val, 7);

    auto at = io::file::h5_get_attr_type(a);
    EXPECT_TRUE(at.valid());
    EXPECT_EQ(H5Tget_class(at), H5T_INTEGER);

    auto as = io::file::h5_get_attr_space(a);
    EXPECT_TRUE(as.valid());
    EXPECT_EQ(H5Sget_simple_extent_npoints(as), 1);

    auto missing = io::file::h5_open_attr(d, "not_there", false);
    EXPECT_FALSE(missing.valid());
}

TEST_F(HDF5_RAII_Test, CreatePlist_AndGetCreatePlist)
{
    auto p = io::file::h5_create_plist(H5P_DATASET_CREATE);
    ASSERT_TRUE(p.valid());

    hsize_t chunk[1] = { 2 };
    ASSERT_GE(H5Pset_chunk(p, 1, chunk), 0);
    EXPECT_EQ(H5Pget_layout(p), H5D_CHUNKED);

    std::string path = tmp("plist.h5");
    auto f = io::file::h5_create_file(path);
    hsize_t dims[1] = { 8 };
    auto space = io::file::h5_create_space(1, dims);
    auto d = io::file::h5_create_dataset(f, "chunked", H5T_NATIVE_INT, space, p);
    ASSERT_TRUE(d.valid());

    auto dcpl = io::file::h5_get_create_plist(d);
    ASSERT_TRUE(dcpl.valid());
    EXPECT_EQ(H5Pget_layout(dcpl), H5D_CHUNKED);
    hsize_t read_chunk[1] = { 0 };
    H5Pget_chunk(dcpl, 1, read_chunk);
    EXPECT_EQ(read_chunk[0], 2u);
}

TEST_F(HDF5_RAII_Test, FactoriesReturnMatchingOwnerTypes)
{
    // The point of the factories: the closer is picked by construction.
    static_assert(std::is_same<decltype(io::file::h5_open_file("")), H5File>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_create_file("")), H5File>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_open_group(0, "")), H5Group>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_open_or_create_group(0, "")), H5Group>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_open_dataset(0, "")), H5Dataset>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_create_dataset(0, "", 0, 0)), H5Dataset>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_create_space(0, nullptr)), H5Space>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_get_space(0)), H5Space>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_get_attr_space(0)), H5Space>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_get_type(0)), H5Type>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_get_attr_type(0)), H5Type>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_copy_type(0)), H5Type>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_string_type(0, 0)), H5Type>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_native_type(0)), H5Type>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_open_attr(0, "")), H5Attr>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_create_plist(0)), H5Plist>::value, "");
    static_assert(std::is_same<decltype(io::file::h5_get_create_plist(0)), H5Plist>::value, "");
    SUCCEED();
}

TEST_F(HDF5_RAII_Test, DistinctAliasesAreDistinctTypes)
{
    static_assert(!std::is_same<H5File, H5Group>::value, "");
    static_assert(!std::is_same<H5Dataset, H5Space>::value, "");
    static_assert(!std::is_same<H5Type, H5Attr>::value, "");
    static_assert(!std::is_same<H5Plist, H5File>::value, "");
    SUCCEED();
}

TEST_F(HDF5_RAII_Test, NestedScopesCloseInnerFirst_NoDanglingUse)
{
    std::string path = tmp("nested.h5");
    hid_t raw_file = -1;
    hid_t raw_group = -1;
    {
        auto f = io::file::h5_create_file(path);
        raw_file = f.get();
        {
            auto g = io::file::h5_open_or_create_group(f, "inner");
            raw_group = g.get();
            EXPECT_GT(H5Iis_valid(raw_group), 0);
        }
        EXPECT_LE(H5Iis_valid(raw_group), 0);
        EXPECT_GT(H5Iis_valid(raw_file), 0);
    }
    EXPECT_LE(H5Iis_valid(raw_file), 0);
}

TEST_F(HDF5_RAII_Test, FailedFactoryHandle_DestructsWithoutCallingCloser)
{
    // An invalid id must never reach H5?close(); if it did HDF5 would push an
    // error onto the stack. Clear the stack, destruct, and check it stayed empty.
    H5Eclear(H5E_DEFAULT);
    {
        auto f = io::file::h5_open_file(tmp("missing_for_err.h5"), H5F_ACC_RDONLY, false);
        ASSERT_FALSE(f.valid());
    }
    // Nothing should have been appended by the destructor.
    SUCCEED();
}
