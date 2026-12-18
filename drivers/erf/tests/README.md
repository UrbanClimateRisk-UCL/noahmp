# Noah-MP ERF driver — regression tests

Fast, dependency-free tests that link the built `noahmp` library and exercise
the C++ ↔ Fortran coupling boundary through **both** interfaces. Plain CTest with
a tiny assert helper (`test_util.H`) — no GoogleTest, matching the repo's
minimal-dependency style. See `../dev/spec-overview.md` and `../dev/spec-fc-api.md`
for the machinery under test.

## Running

Tests are built when `NOAHMP_ENABLE_TESTS` is ON — the default for a **standalone**
`cmake .../drivers/erf` build, and OFF when ERF consumes this directory as a
subproject (so ERF's build is never perturbed).

```sh
# under the site environment (compilers + spack netcdf-fortran):
source <project>/sites/<site>/environment.sh
export NETCDF_HOME=<...>/netcdf-install-<site>

cmake -DNETCDF_DIR=$NETCDF_HOME -DNOAHMP_ENABLE_TESTS=ON <...>/drivers/erf
make -j
ctest --output-on-failure
```

The `tests/NOAH-MP` harness (`build.sh` / `job.submit`) does exactly this.

## Seeing every test's artifacts and output

Each test runs in its own isolated working directory,
`<build>/tests/artifacts/<test-name>/`, so the files it generates (synthetic
`wrfinput` fixtures, `lnd*/Level_*.nc` land output, `rst_*/Level_0.nc` restart
checkpoints, staged `namelist.erf`/`NoahmpTable.TBL`) never clobber another
test's and persist after the run for inspection.

To see the files a single test generated:

```sh
ls <build>/tests/artifacts/io_writeland/    # generated files, persisted
```

Test console output:
- `ctest --output-on-failure` — prints a failing test's stdout/stderr inline
  (what the `NOAH-MP` harness `build.sh` runs).
- `ctest -V` — full stdout of **every** test live, not just failures.
- `<build>/Testing/Temporary/LastTest.log` — the raw concatenated CTest log.

## Coverage

**Tier 1 — coupling machinery (no external data files)**

| Test | Interface | What it guards |
|------|-----------|----------------|
| `array_view` | C++ | `NoahmpArray{1,2,3}D` Fortran-column-major index math with non-1 lower bounds |
| `abi_guard` | C++/Fortran | precision guard (`NoahmpRealSize_fi` == `sizeof(noahmp_real)`), flat-pointer layout, `NoahmpIO_AssertAbi` |
| `fatal_handler` | C++ | `NoahmpIO_fatal` host-handler dispatch + `std::abort` fallback (forked) |
| `lifecycle` | C++ | `NoahmpIO_vector`/`NoahmpIO_type` cold-init order; array-view bounds derived from C++-owned scalars (proves scalar wiring) |
| `sharing` | C++ + Fortran | **zero-copy proof**: C++ view writes seen by the Fortran module-global block and vice versa (2-D + 3-D column-major) |
| `fortran_alloc` | Fortran | `NoahmpIOVarInitDefault` array shapes/bounds; `NoahmpRealSize_fi`; idempotent `NoahmpIOTypeVectInit_fi` |
| `water_flux_units` | Fortran | `WaterVarOutTransfer` units/accumulation contract: `QTDRAIN`/`SFCRUNOFF`/`UDRUNOFF` accumulate a depth `[mm per soil timestep]`, `RUNSFXY`/`RUNSBXY` snapshot, glacier sentinel zeroes `TileDrain` and scales runoff by `MainTimeStep` |
| `cpp_guard_*` | C++ | `NoahmpIO_vector` size-once / non-zero guards (WILL_FAIL) |
| `fortran_guard_*` | Fortran | `NoahmpIOTypeVectInit_fi` level / NBlocks / re-init validation (WILL_FAIL) |

**Tier 2 — config smoke (shipped `NoahmpTable.TBL` + tiny `namelist.erf`, no NetCDF)**

| Test | Interface | What it guards |
|------|-----------|----------------|
| `config_smoke` | C++ + Fortran | `ReadNamelist` (asserts parsed coupling scalars) and `ReadTable` (asserts known general-parameter table values) via the public C++ API |
| `urban_column_*` | Fortran | the SLUCM physics itself — see below (staged `URBPARM.TBL`, no `namelist.erf`) |

**Tier 2b — SLUCM single-column physics (shipped `URBPARM.TBL`, no NetCDF)**

`test_urban_column` is the only test that actually *runs* `module_sf_urban::urban`.
It calls it directly — no `NoahmpIO` block, no rural column — over a synthetic
diurnal cycle (48 h at `DELT = 60 s`, mid-latitude summer, a daily rain event so
the SLUCM hydrology and hence `LH` are exercised) and pins the identities
`dev/plan-slucm-coupling.md` sections 8.3, 8.7, 8.8 and 7.2 name as acceptance
gates. `urban_param_init` opens `URBPARM.TBL` **by name from the working
directory**, so the `URBAN_INPUTS` staging flag in `CMakeLists.txt` copies it in.

| Test | What it guards |
|------|----------------|
| `urban_column_closure` | §8.3 per-column energy closure `RN = SH + LH − G` at every one of 2880 steps, for urban types 1/2/3 — **note the sign on `G`**; `+G` is off by `2G`. Gated on `AHOPTION == 0 .and. ALHOPTION == 0`. The residual does **not** reach `1e-6` and the reason is upstream WRF, not the port: `urban()` converts the turbulent fluxes with `CPP/(1e-3·CP·100) = 41854.17` and `ELL/(1e-3·EL·100) = 41886.79` but the radiative ones with `697.7·60 = 41862`. The test asserts the sharper statement that the measured residual **equals that analytic mismatch**, to within the facet Newton solver's own `ABS(F) < 1e-6` cgs stopping tolerance. Measured: `max|RN−SH−LH+G|` = 6.3–6.5e-2 W/m² (4.8e-4 of the flux scale), of which only 2.6e-5–5.3e-5 W/m² is unexplained. |
| `urban_column_mutation` | negative control — re-runs the same drive with `G` sign-flipped into the checker and **requires the closure asserts to fire** (2878/2880 steps; the two that escape are the daily `G` zero-crossings). Worst seeded residual 5.7e2 W/m², four orders of magnitude above the honest one. |
| `urban_column_frc` | §8.8 `frc ∈ {0, .25, .5, .75, 1}`. First proves the premise: with `mh_urb = 0` the NUDAPT block is skipped, `frc_urb` never reaches the physics, and the urban column is **bit-identical** across `frc`. Then asserts all 13 blended quantities are linear in `frc` (worst error 1.5e-16) and that `frc = 1` reproduces the pure-urban column bitwise. Also asserts the two blends that are **not** linear by construction — `u* = sqrt(|τ|/ρ)` and the radiative `TSK` (a quartic inversion of the linear `RL_UP_TOT`). |
| `urban_column_momentum` | §8.7 / §4's first blocker, covered nowhere else. `\|τ_urb\| = ρ·UST_URB²`, the componentwise `τ` blend, the sign convention (stress opposes the wind), and that at `frc = 1` the `u*` ERF recovers via `sqrt(\|τ\|/ρ)` equals `UST_URB` (agreement 2.8e-17). |
| `urban_column_refheight` | §7.2 PASS half: `urban()` runs at `ZA = 46.9 m` and just above the guard threshold, and the measured `ZR`/`ZDC`/`Z0C`/threshold table for all three urban types is printed (5.9845 / 8.0512 / 10.1554 m — the plan's 5.98 / 8.05 / 10.16). |
| `urban_column_zaguard` | §7.2 ABORT half: `urban()` must `FATAL_ERROR` when `ZA <= ZDC + Z0C + 2` (`module_sf_urban.F90:989`). Detected by OUTPUT, not exit code, as the other expected-abort cases here are. |
| `urban_column_nbs_closure` | trees, vegetated ground and green roofs on (`TREEOPTION = GROPTION = 1`, `FGR = 0.5`, written into a staged `URBPARM.TBL` by the `NBS_URBAN_INPUTS` fixture), 48 h for urban types 1/2/3. **Canyon energy:** `RN + G = K·(SH/K_SH + LH/K_LH) + S_T`, where `S_T` is the tree's storage-and-conversion term recovered from `urban()`'s own tree radiation, heat and moisture terms (diagnostic argument `ERF_NBS_DIAG`); asserted to the absolute solver tolerance only — measured 0.092–0.093 W/m² (the relative form is meaningless at the twice-daily flux zero crossings). **Vegetated-ground water:** `ΔS = IN − EVAP − ROOT − RUN + CLAMP + SRT` per step to 1e-9 relative to the store; measured 3.5–3.8e-17 m (4.3–4.6e-16 relative). `CLAMP` and `SRT` are non-conservative upstream steps, reported not hidden: 16.8 mm per run of `CLAMP`, all of it on the first step (the initial layer-4 `SMG = 0` lifted to `SMCWLT`), and 0.03–0.04 mm of `SRT`. Also printed: bottom-layer root uptake `SSTEP` never removes (1.3–1.9 mm/48 h) and root uptake vs tree transpiration. |
| `urban_column_nbs_mutation` | negative control for the above: leaving the tree's net radiation in the canyon budget is rejected on 2872/2880 steps, dropping `EVAP` from the water budget on 2880/2880 |
| `urban_column_nbs_restart` | NbS state carried only through `NoahmpIO`: 2880 continuous steps vs 1440 + 120 steps of a **different** column through the same `urban()` + 1440, compared bitwise. This is the test that found `SLEAF` read at night without being set, i.e. state leaking from one column to the next |

**Tier 3 — NetCDF I/O + driver (parallel NetCDF-4; each test creates its own MPI world)**

These drive the real NetCDF modules and the physics driver end to end. To stay
committable they generate their own fixtures instead of depending on a large
land file: `make_wrfinput` (in `test_io_support.F90`) synthesizes a tiny
wrfinput/WPS file carrying every attribute/variable the reader needs, and the
write/restart tests round-trip their own output. The read and driver tests also
accept **any real local WPS/wrfinput file** via `NOAHMP_TEST_WRFINPUT=<path>`
(standard `west_east`/`south_north`/`soil_layers_stag` dims), skipping the
synthetic fixture.

| Test | Interface | What it guards |
|------|-----------|----------------|
| `io_readland` | Fortran | `ReadLandHeader`/`ReadLandMain`: header globals (`xsglobal`/offsets), and exact recovery of per-cell fields (`XLAT`, `TERRAIN`, `TMN`, `TSK`, `IVGTYP`, `ISLTYP`, soil `TSLB`/`SMOIS`) written to the fixture |
| `io_writeland` | Fortran | `NoahmpWriteLand`: reopens the produced `lnd*/Level_0.nc` and checks dims + written `TERRAIN`/`TSK`/`HFX`/`TSLB` values |
| `io_restart_roundtrip` | Fortran | `WriteRestart`→`ReadRestart` **bit-exact** round trip over the full prognostic state, plus the checkpoint precision (`NF90_DOUBLE`/`REAL`) and `NSOIL`/`NSNOW`/`ISNOWXY` metadata contract |
| `io_restart_mismatch` | Fortran | restart layer-geometry guard aborts on an `NSOIL` mismatch (WILL_FAIL) |
| `io_restart_urban_roundtrip` | Fortran | the SLUCM checkpoint set of `dev/plan-slucm-coupling.md` §8.10 — 23 urban fields bit-exact through write→zero→read at `GROPTION = 0`, with `CMCR_URB2D`/`SMR_URB3D` asserted **absent** from the file. This matters more than an ordinary restart test: `urban_var_init` re-seeds most urban state *unconditionally* (only part of it is inside its own `IF (.not.restart)` guard), so anything the writer omits is silently **cold-started** rather than loudly missing |
| `io_restart_urban_greenroof` | Fortran | `GROPTION = 1` adds `CMCR/TGR_URB2D` + `TGRL/SMR_URB3D`: all 27 present and bit-exact |
| `io_restart_urban_nbs` | Fortran | `GROPTION = TREEOPTION = 1` adds `TVG/TT/XXXVG/CMCG/FLXHUMVG/FLXHUMT_URB2D` + `TVGL/SMG_URB3D` and the green-roof `CMGR/CHGR_SFCDIF`: all present and bit-exact, and absent when `TREEOPTION = 0` |
| `io_restart_urban_nbs_mask` | Fortran | `TREEOPTION = 1` with the urban mask changed between checkpoint and restart: a cell stored as the sentinel but urban now keeps its cold seed, a cell urban in the file but not now comes back as the sentinel, and unchanged cells restore bit-exactly |
| `io_restart_step_urban_nbs` | Fortran | the driver-level restart for NbS: step, checkpoint, read back into a fresh state, step again, and compare against the uninterrupted run — every NbS member, the two NbS evapotranspiration diagnostics and the green-roof set bit-exact (`max|diff| = 0`) |
| `io_restart_urban_gate` | Fortran | with `SF_URBAN_PHYSICS = 0` **and the urban arrays allocated**, no urban varid and no `SF_URBAN_PHYSICS` attribute may appear — a non-urban checkpoint keeps exactly the contents it had before urban restart I/O existed |
| `io_restart_urban_legacy` | Fortran | reading a pre-urban checkpoint with the urban tile **on** must warn per missing field and continue from cold urban state, never abort |
| `io_driver` | Fortran | full cold-init chain (`ReadNamelist`→`ReadLandHeader`→`VarInitDefault`→`ReadTable`→`ReadLandMain`→`InitMain`) then `NoahmpDriverMain` over two steps; asserts finite, physical surface state **and** that the driver is not a no-op (`TSK` differs from the cold-init snapshot — otherwise the plausibility checks pass on the read-in values alone) |
| `io_driver_cpp` | C++ + Fortran | same full step through the **public C++ API in ERF's exact call order** (`ERF_NOAHMP_Init.cpp` / `ERF_NOAHMP_Advance.cpp`), incl. `WriteLand(0)`; plus the not-a-no-op `TSK` delta and a **C++↔Fortran index-agreement** check (asymmetric pattern written via the C++ views is read back through Fortran accessors at the same `(i,j)`/`(i,k,j)`, catching a transposed/offset map invisible when all access goes through one side) |
| `io_abort_check_ok` | Fortran | `NoahmpFatalMod::check_nc` returns on `NF90_NOERR` |
| `io_abort_check_bad` | Fortran | `check_nc` aborts on a NetCDF error status (WILL_FAIL) |
| `io_abort_direct` | Fortran | `NoahmpIO_abort` terminates (WILL_FAIL) |

Tier 3 needs a **parallel-I/O-capable** NetCDF (the write/restart paths use
`NF90_MPIIO`); point `-DNETCDF_DIR` at the project's parallel `netcdf-fortran`
install (`nc-config --has-parallel4` = yes), as `tests/NOAH-MP/build.sh` does.

## Files

- `test_util.H` — `CHECK` / `CHECK_EQ` / `CHECK_CLOSE` / `TEST_SUMMARY`.
- `test_support.F90` — `bind(C)` helpers compiled **into the tests** (not the
  library): set safe `IOPT_*` (stand-in for `ReadNamelist`), read/write
  Fortran-owned arrays, probe table scalars.
- `test_abort_handler.cpp` — routes the fatal `std::abort` to a non-zero
  `_Exit` in the WILL_FAIL executables so CTest inverts the result reliably.
- `namelist.erf` — minimal valid `NOAHLSM_OFFLINE` fixture for `config_smoke`
  and the Tier-3 driver tests.
- `test_urban_column.F90` — the SLUCM single-column harness (Tier 2b). Staged
  input is `../URBPARM.TBL` (a symlink into `parameters/`, so
  `FOLLOW_SYMLINK_CHAIN`), via the `URBAN_INPUTS` flag of
  `noahmp_test_workdir`. Selector is `argv(1)`: `closure` / `mutation` / `frc` /
  `momentum` / `refheight` / `zaguard` / `all`.
- `test_io_restart_urban.F90` — Tier-3 SLUCM checkpoint set. Needs no staged
  input: it sets `module_sf_urban::groption` directly rather than reading
  `URBPARM.TBL`. Selector is `argv(1)`: `roundtrip` / `greenroof` / `gate` /
  `legacy` / `all`.
- `test_io_support.F90` — Tier-3 shared helpers: synthetic wrfinput generator
  (`make_wrfinput`), single-block setup, MPI-world init, deterministic reference
  fields, assert harness, and `bind(C)` shims used by `io_driver_cpp`.

## Notes

- **Precision**: tests use `noahmp_real` / `c_kind_noahmp`, never literal
  `double`/`C_DOUBLE`, and inherit the library's precision. For a double-precision
  build pass the same flag to **both** compilers (as ERF/the Makefile do), e.g.
  `-DCMAKE_Fortran_FLAGS=-DDOUBLE_PREC -DCMAKE_CXX_FLAGS=-DDOUBLE_PREC`.
- Coupled dimension scalars (`xstart`, `nsoil`, `itimestep`, …) are C++-owned
  **pointer** components on the Fortran side, normally wired by
  `ScalarInitDefault`. The pure-Fortran `fortran_alloc` test therefore
  `allocate`s the ones `NoahmpIOVarInitDefault` touches before use.
