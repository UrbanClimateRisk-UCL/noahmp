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
    CHECK(NOAHMP_IO_FI_NUM_MEMBERS > 0);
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

    TEST_SUMMARY("test_abi_guard");
}
