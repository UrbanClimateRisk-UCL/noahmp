// ---------------------------------------------------------------------------
// test_abi_guard -- the ABI/precision guards (Tier 1).
//
// The C++ NoahmpIO_type_fi and the Fortran bind(C) mirror must agree on layout
// (flat array of pointers) and on the coupling real precision. Layout/count are
// pinned at compile time by static_asserts in NoahmpIO.H; precision is the one
// hazard only a run-time value check can catch (both structs are all pointers,
// so their byte size is precision-invariant). This test re-checks all three at
// run time against the built library.
// ---------------------------------------------------------------------------
#include <NoahmpIO.H>
#include <NoahmpArray.H>
#include <NoahmpFatal.H>
#include <cstdlib>
#include <sys/wait.h>
#include <type_traits>
#include <unistd.h>
#include <utility>
#include "test_util.H"

static void handler_exit77(const char*) { _Exit(77); }

template <typename F>
static int run_in_child(F body) {
    pid_t pid = fork();
    if (pid == 0) {
        body();
        _Exit(0);
    }
    int status = 0;
    waitpid(pid, &status, 0);
    return status;
}

// Fortran-side probe: sizeof(real(c_kind_noahmp)) as the Fortran compiler sees it.
extern "C" std::size_t NoahmpRealSize_fi();

extern "C" void noahmp_test_prep_block(int level, int blkid);
extern "C" void noahmp_test_sw_split(int level, int blkid, int i, int j,
                                      noahmp_real* direct, noahmp_real* diffuse, int* have);

int main() {
    // Precision agreement across the two separately-invoked compilers.
    const std::size_t f_real = NoahmpRealSize_fi();
    CHECK(f_real == 4 || f_real == 8);
    CHECK_EQ(f_real, sizeof(noahmp_real));

    // The flat-pointer invariant that the header's static_assert encodes, mirrored
    // at run time for good measure, plus Fortran-side member-count agreement.
    CHECK(std::is_standard_layout<NoahmpIO_type_fi>::value);
    CHECK_EQ(sizeof(NoahmpIO_type_fi),
             NOAHMP_IO_FI_NUM_MEMBERS * sizeof(void*));
    CHECK_EQ(NOAHMP_IO_FI_NUM_MEMBERS, 216u);
    // The new forcing/restart contract is appended; no preceding member may move.
    CHECK_EQ(offsetof(NoahmpIO_type_fi, SWDDIR), 212u * sizeof(void*));
    CHECK_EQ(offsetof(NoahmpIO_type_fi, SWDDIF), 213u * sizeof(void*));
    CHECK_EQ(offsetof(NoahmpIO_type_fi, HAVE_SW_SPLIT), 214u * sizeof(void*));
    CHECK_EQ(offsetof(NoahmpIO_type_fi, STRICT_RESTART), 215u * sizeof(void*));
    CHECK((std::is_same<decltype(NoahmpIO_type::SWDDIR), NoahmpArray2D<noahmp_real>>::value));
    CHECK((std::is_same<decltype(NoahmpIO_type::SWDDIF), NoahmpArray2D<noahmp_real>>::value));
    CHECK((std::is_same<decltype(NoahmpIO_type::HAVE_SW_SPLIT), int>::value));
    CHECK((std::is_same<decltype(NoahmpIO_type::STRICT_RESTART), int>::value));
    NoahmpIO_type defaults;
    CHECK_EQ(defaults.HAVE_SW_SPLIT, 0);
    CHECK_EQ(defaults.STRICT_RESTART, 1);
    CHECK(defaults.SWDDIR.data == nullptr);
    CHECK(defaults.SWDDIF.data == nullptr);
    CHECK_EQ(NoahmpIONumMembers_fi(), NOAHMP_IO_FI_NUM_MEMBERS);

    // Runs the precision + member-count + layout guard; must return (not abort).
    NoahmpIO_AssertAbi();

    // Negative checks: a stale host header passing wrong real size, member
    // count, or NoahmpIO_type size must trigger NoahmpIO_fatal even when the
    // library's own C++ and Fortran objects agree.
    int st_real = run_in_child([]{
        NoahmpIO_set_fatal_handler(handler_exit77);
        NoahmpIO_AssertAbi(sizeof(noahmp_real) ^ 12u,
                           NOAHMP_IO_FI_NUM_MEMBERS,
                           sizeof(NoahmpIO_type));
    });
    CHECK(WIFEXITED(st_real));
    CHECK_EQ(WEXITSTATUS(st_real), 77);

    int st_count = run_in_child([]{
        NoahmpIO_set_fatal_handler(handler_exit77);
        NoahmpIO_AssertAbi(sizeof(noahmp_real),
                           NOAHMP_IO_FI_NUM_MEMBERS - 1,
                           sizeof(NoahmpIO_type));
    });
    CHECK(WIFEXITED(st_count));
    CHECK_EQ(WEXITSTATUS(st_count), 77);

    int st_size = run_in_child([]{
        NoahmpIO_set_fatal_handler(handler_exit77);
        NoahmpIO_AssertAbi(sizeof(noahmp_real),
                           NOAHMP_IO_FI_NUM_MEMBERS,
                           sizeof(NoahmpIO_type) + sizeof(int));
    });
    CHECK(WIFEXITED(st_size));
    CHECK_EQ(WEXITSTATUS(st_size), 77);

    // Same layout mismatch enforced through NoahmpIO_type construction and
    // NoahmpIO_vector::resize before initializing/allocating storage.
    int st_ctor = run_in_child([]{
        NoahmpIO_set_fatal_handler(handler_exit77);
        NoahmpIO_type bad(sizeof(noahmp_real),
                          NOAHMP_IO_FI_NUM_MEMBERS,
                          sizeof(NoahmpIO_type) - sizeof(int));
        (void)bad;
    });
    CHECK(WIFEXITED(st_ctor));
    CHECK_EQ(WEXITSTATUS(st_ctor), 77);

    int st_vec = run_in_child([]{
        NoahmpIO_set_fatal_handler(handler_exit77);
        NoahmpIO_vector vec;
        vec.resize(1, 0,
                   sizeof(noahmp_real),
                   NOAHMP_IO_FI_NUM_MEMBERS - 1,
                   sizeof(NoahmpIO_type));
    });
    CHECK(WIFEXITED(st_vec));
    CHECK_EQ(WEXITSTATUS(st_vec), 77);

    NoahmpIO_vector vec;
    vec.resize(1, 0);
    auto& nio = vec[0];
    nio.xstart = -1; nio.xend = 1; nio.ystart = 2; nio.yend = 3;
    nio.kms = 1; nio.kme = 2;
    nio.nsoil = 4; nio.nsnow = 3; nio.numrad = 2; nio.rank = 0;
    nio.ScalarInitDefault();
    noahmp_test_prep_block(0, 0);
    nio.VarInitDefault();
    CHECK(nio.SWDDIR.begin == nio.SWDOWN.begin);
    CHECK(nio.SWDDIR.end == nio.SWDOWN.end);
    CHECK(nio.SWDDIF.begin == nio.SWDOWN.begin);
    CHECK(nio.SWDDIF.end == nio.SWDOWN.end);
    nio.SWDDIR(-1, 3) = noahmp_real(123);
    nio.SWDDIF(-1, 3) = noahmp_real(456);
    nio.HAVE_SW_SPLIT = 1;
    NoahmpIO_type moved(std::move(nio));
    moved.ScalarInitDefault(); // rewire Fortran scalar pointers to the moved owner
    noahmp_real direct = 0, diffuse = 0;
    int have = -1;
    noahmp_test_sw_split(0, 0, -1, 3, &direct, &diffuse, &have);
    CHECK_EQ(direct, noahmp_real(123));
    CHECK_EQ(diffuse, noahmp_real(456));
    CHECK_EQ(have, 1);
    CHECK_EQ(moved.SWDDIR(-1, 3), noahmp_real(124));
    CHECK_EQ(moved.SWDDIF(-1, 3), noahmp_real(458));
    CHECK_EQ(moved.HAVE_SW_SPLIT, 0);
    CHECK_EQ(nio.HAVE_SW_SPLIT, 1);

    TEST_SUMMARY("test_abi_guard");
}
