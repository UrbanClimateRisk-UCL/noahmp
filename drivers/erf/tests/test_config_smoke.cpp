// ---------------------------------------------------------------------------
// test_config_smoke -- config parsers through the C++ API (Tier 2).
//
// Drives the real Fortran configuration readers via the public C++ interface,
// using only lightweight, already-shipped inputs (no NetCDF):
//   * ReadNamelist() parses the staged namelist.erf; we assert the coupling
//     scalars it populates (nsoil/nsnow/ZLVL) show up on the C++ side -- which
//     also re-confirms scalar sharing through a real code path.
//   * ReadTable() parses the shipped NoahmpTable.TBL; a Fortran probe returns
//     two well-known general-parameter table scalars and we assert they were
//     filled with their expected physical values (not the -9999 dummy).
//
// CMake stages namelist.erf and NoahmpTable.TBL into the working directory.
// ---------------------------------------------------------------------------
#include <NoahmpIO.H>
#include <cerrno>
#include <climits>
#include <fstream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include "test_util.H"

extern "C" noahmp_real noahmp_test_read_table(int level, int blkid, int which);

int main() {
    NoahmpIO_vector vec;
    vec.resize(1, 0);
    NoahmpIO_type& nio = vec[0];
    nio.rank = 0;
    nio.ScalarInitDefault();

    // ---- namelist (NOAHLSM_OFFLINE) -------------------------------------
    nio.ReadNamelist();
    CHECK_EQ(nio.nsoil, 4);          // NSOIL = 4 in the fixture
    CHECK_EQ(nio.nsnow, 4);          // NSNOW = 4
    CHECK_CLOSE(nio.ZLVL, 10.0, 1e-3);
    CHECK_EQ(nio.SF_URBAN_PHYSICS, 0); // SF_URBAN_PHYSICS = 0 in the fixture

    // Verify non-default SF_URBAN_PHYSICS = 1 propagates from Fortran namelist
    // into the C++ member (not merely matching the C++ default 0).
    {
        std::ifstream src("namelist.erf");
        CHECK(src.good());
        std::ostringstream buf;
        buf << src.rdbuf();
        std::string nml = buf.str();
        const std::string needle = "SF_URBAN_PHYSICS = 0";
        const std::size_t pos = nml.find(needle);
        CHECK(pos != std::string::npos);
        if (pos != std::string::npos) {
            nml.replace(pos, needle.size(), "SF_URBAN_PHYSICS = 1");
            char orig_cwd[PATH_MAX];
            CHECK(getcwd(orig_cwd, sizeof(orig_cwd)) != nullptr);
            const int mk_rc = mkdir("urban_nml_test", 0755);
            CHECK(mk_rc == 0 || errno == EEXIST);
            {
                std::ofstream dst("urban_nml_test/namelist.erf");
                CHECK(dst.good());
                dst << nml;
            }
            CHECK_EQ(chdir("urban_nml_test"), 0);
            nio.ReadNamelist();
            CHECK_EQ(nio.SF_URBAN_PHYSICS, 1);
            CHECK_EQ(chdir(orig_cwd), 0);
            // Restore baseline namelist state before reading the table.
            nio.ReadNamelist();
            CHECK_EQ(nio.SF_URBAN_PHYSICS, 0);
        }
    }

    // ---- table (NoahmpTable.TBL general parameters) --------------------
    nio.ReadTable();
    const noahmp_real zbot  = noahmp_test_read_table(0, 0, 0);  // ZBOT_TABLE
    const noahmp_real csoil = noahmp_test_read_table(0, 0, 1);  // CSOIL_TABLE
    CHECK_CLOSE(zbot,  -8.0,   1e-3);      // ZBOT_DATA  = -8.0
    CHECK_CLOSE(csoil, 2.0e6,  1.0);       // CSOIL_DATA = 2.00E+6
    CHECK(zbot  != noahmp_real(-9999.0));  // not the undefined_real dummy
    CHECK(csoil != noahmp_real(-9999.0));

    TEST_SUMMARY("test_config_smoke");
}
