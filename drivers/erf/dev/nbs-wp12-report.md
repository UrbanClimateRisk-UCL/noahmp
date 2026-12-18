# Urban NbS in the ERF SLUCM tile: reference diff and state persistence

> Status: implemented on branch `nbs/state-persistence` (this repository and
> `UrbanClimateRisk-UCL/ERF`) · Scope: work packages 1 (reference diff) and 2
> (state persistence, outputs, tests) of the ERF–SLUCM–NbS plan · Companions:
> [`spec-add-coupled-variable.md`](spec-add-coupled-variable.md), ERF's
> `Source/LandSurfaceModel/Noah-MP/dev/plan-slucm-coupling.md` §7.6–7.7 and §7.10.

## Summary

The in-canyon trees and vegetated ground (`TREEOPTION = 1`) and green roofs
(`GROPTION = 1`) of the WRF-urban-NbS module now run inside ERF's SLUCM tile.
Their eight prognostic arrays are `NoahmpIOVarType` members carried between
steps, through checkpoint/restart and across the C++/Fortran ABI, and four 2-D
plot variables report them. Enabling the tree path exposed three
uninitialised reads in the vendored physics, now patched; one of them made
results depend on the order in which columns were processed. Canyon energy
closes to the solver tolerance and vegetated-ground water closes to round-off
once three upstream non-conservative steps are counted. With NbS off,
everything is bit-identical to `development`.

## WP1 — reference diff

The reference named in the plan, `chenghaow/WRF@d32be1f`
`phys/module_sf_urban.F` (5586 lines), is byte-identical to the WRF-urban-NbS
module as merged by [wrf-model/WRF#2272](https://github.com/wrf-model/WRF/pull/2272).
The vendored `module_sf_urban.F90` is WRF `develop` (5620 lines, md5
`ad16e13c8f24b30c9fa815fe10702db1` before ERF edits), which is #2272 plus
[#2312](https://github.com/wrf-model/WRF/pull/2312) (the authors' own critical
fix for v4.8: urban-type `FVG`, tree view factors outside the shortwave branch,
optional prognostic tree temperature `TTscheme`, thickness-weighted `W2`, no
`KVG` scaling, `TGE`/`SROOTP` updates, `QC` Jacobian, table-driven `ALBT`/`ALBVG`)
plus [#2329](https://github.com/wrf-model/WRF/pull/2329) (`XXXVG` initialisation
guard). Ignoring the `! ERF:` edits, vendored minus reference is +266/−232
lines, all of it #2312 and #2329.

**Nothing to port.** The vendored file is newer than the reference; porting
`d32be1f` would revert #2312.

**Sizing.** `TVGL_URB3D` and `SMG_URB3D` are dimensioned `1:nsoil`
(`num_road_layers = NSOIL`), while `urban()` hard-codes `NVG = 4`. This is
consistent only because the driver already aborts unless `NSOIL = 4`; that
guard stays.

**`SMG` initialisation.** `urban_var_init` seeds `SMG` like `SMR`:
0.2/0.2/0.2/0.0. Layer 4 at 0.0 is below `SMCWLT = 0.084`, so the first step's
clamp creates 16.8 mm of water (all of the clamp water in a 48 h run). Kept as
upstream; question 3 below.

## WP2 — what changed

**State.** Appended to the `@NoahmpMacro` block of `NoahmpIO.H-mc`, after
`DZ8W`, in WRF Registry lower-case names: `tvg_urb2d`, `tt_urb2d`,
`xxxvg_urb2d`, `cmcg_urb2d`, `flxhumvg_urb2d`, `flxhumt_urb2d`,
`tvgl_urb3d(:,1:nsoil,:)`, `smg_urb3d(:,1:nsoil,:)`, and the diagnostics
`et_tree_urb2d`, `et_vg_urb2d` [kg m⁻² s⁻¹ per unit urban-tile area]. Member
count, ABI guard and the generated glue follow from codegen
(`noahmp_codegen_check`: OK). Allocation and default values are in
`NoahmpIOVarInitMod.F90-mc`; `urban_var_init` seeds them on cold start only.

**Driver.** Guard 3 in `NoahmpUrbanDriverMainMod.F90` now accepts
`TREEOPTION, GROPTION ∈ {0, 1}`, requires `TS_SCHEME = 1` for trees and
`TTscheme ∈ {0, 1}`; `slucm_distributed_drag` still aborts. With
`TREEOPTION = 1` the state is read from and written back to `NoahmpIO` each
step; with `TREEOPTION = 0` the previous scratch placeholders are used
unchanged and the members hold the undefined sentinel, as they do on non-urban
cells.

**Restart.** `TVG/TT/XXXVG/CMCG/FLXHUMVG/FLXHUMT_URB2D` and
`TVGL/SMG_URB3D` are written and read when `TREEOPTION = 1`; the green-roof
set gained the missing `CMGR/CHGR_SFCDIF`. A checkpoint without them warns per
field and cold-starts that field, as for the other urban state. In ERF, a
checkpoint written before this change cannot be restarted from: the four new
land fields make ERF look for `LsmData` files the old checkpoint lacks, and it
aborts (`LsmData43_H`), as with earlier additions of land fields
to ERF.

**Output.** Land file: `TT_URB2D`, `TVG_URB2D`, `ET_TREE_URB2D`, `ET_VG_URB2D`
when `TREEOPTION = 1`. ERF 2-D plot variables:
`noahmp_urban_tree_temperature`, `noahmp_urban_vegetated_ground_temperature`,
`noahmp_urban_tree_evapotranspiration`,
`noahmp_urban_vegetated_ground_evapotranspiration` (-999 off the urban tile).

**Physics patches** (each marked `! ERF:` in `module_sf_urban.F90`):

1. `SLEAF` (absorbed shortwave per leaf area) is set only when `SSG > 0`, but
   `STOMATAL` reads it on every tree call. At night it carried the previous
   call's value, i.e. another column's, so results depended on column order,
   domain decomposition and restart. Now zeroed with `ST` at night. Found by
   the restart test failing with 37 mismatches when another column was
   interleaved, located with a signalling-NaN build.
2. `ETR`/`ETG` (per-layer transpiration) are read by `SMFLX` unset when dew
   skips `TRANSP`. Now zeroed alongside `EDIR`/`ECR`/`ETTR`, which upstream
   already zeroes there.
3. `SSTEP` never assigns the bottom layer of its `INTENT(OUT)` soil moisture.
   Now copies the previous value, which is what the solver leaves unchanged.

All three are dormant with NbS off: NbS-off outputs are bit-identical before
and after.

**Diagnostics only.** `urban()` takes an optional `ERF_NBS_DIAG(14)` argument
returning the tree terms of the canyon fluxes and the vegetated-ground water
terms. It does not feed back into the physics; the driver uses two of them for
the evapotranspiration outputs. Two of the water terms are accumulated in
private module variables reset on every `SSTEP`/`SRT` call, so they are safe in
the current serial column loop but not thread-safe; nothing in the driver
threads that loop today.

## Tests

Noah-MP standalone CTest: **43/43** (37 before; six new). ERF unit tests:
**424/424**. All on CPU (GCC 11, OpenMPI 4.1.6, double precision) unless noted.

| Test | Result |
|------|--------|
| `urban_column_nbs_closure` (48 h, urban types 1/2/3, `FGR = 0.5`) | canyon energy residual 0.092–0.093 W m⁻² (absolute solver tolerance 0.25); vegetated-ground water residual 3.5–3.8e-17 m per step (4.3–4.6e-16 of the store) |
| `urban_column_nbs_mutation` | tree net radiation left in the canyon budget rejected on 2872/2880 steps; dropped evaporation rejected on 2880/2880 |
| `urban_column_nbs_restart` | 2880 continuous steps vs 1440 + 120 steps of another column + 1440: bit-identical |
| `io_restart_urban_nbs` | all NbS and green-roof checkpoint fields present and bit-exact; absent when `TREEOPTION = 0` |
| `io_restart_urban_nbs_mask` | urban mask changed between checkpoint and restart: a cell urban only now keeps its cold seed, a cell no longer urban returns to the sentinel, unchanged cells restore bit-exactly (fails on both counts against the reader without the fix) |
| `io_restart_step_urban_nbs` | driver-level restart: every NbS member, both ET diagnostics and the green-roof set `max|diff| = 0` |
| SLUCM_Smoke, NbS off, 1 and 2 ranks | PASS; urban, urban_ah and rural runs bit-identical to `development` (553/553/483 variable-samples each) |
| SLUCM_Smoke `--nbs`, 1 vs 2 ranks | PASS; 609/609 variable-samples bit-identical |
| SLUCM_Smoke `--nbs`, A100 GPU (CUDA 12.8, sm_80) | PASS; agrees with CPU to 1.05e-7 relative (516/609 bit-identical) |
| `compute-sanitizer --tool memcheck`, NbS on, 300 steps, GPU | 0 errors |
| ERF checkpoint at step 900 → restart → 1800, CPU, NbS on and off | bit-identical to the continuous run: NbS on 60/60 land and 27/27 2-D variables, NbS off 56/56 and 23/23 |
| NbS-off run with the four NbS 2-D variables requested | -999 on every cell |

GPU time: 12.0 GPU-minutes on one A100 (smoke, four runs: 2.0 min;
memcheck: 10.0 min).

Smoke values at step 1800 (urban cells): tree temperature 303.4–304.8 K,
vegetated ground 304.5–304.8 K, tree ET 2.66–2.70e-5 and vegetated-ground ET
0.94–1.09e-6 kg m⁻² s⁻¹; urban latent heat moves by up to 123.6 W m⁻² and
surface temperature by 0.91 K against the NbS-off run.

The water budget closes only with three upstream terms counted. 48 h sums
for urban type 1: storage change 12.8 mm, rain 20.0, evaporation 4.1, root
uptake 15.2, runoff 4.7, clamp 16.8 (first step only), unbalanced `SRT`
drainage 0.04. Per type, the bottom-layer uptake that `SSTEP` never removes is
1.3–1.9 mm, and root uptake vs tree transpiration is 15.2 vs 15.3 mm (type 1).

## Design choices taken (conservative; open to change)

- All eight state arrays and two ET diagnostics appended to the end of the ABI
  block (no reordering), WRF Registry names.
- ET reported per unit urban-tile area; multiply by `FRC_URB2D` for grid-cell
  values.
- NbS off keeps the previous scratch placeholders so NbS-off stays
  bit-identical; NbS members hold the undefined sentinel there and on non-urban
  cells.
- Restart and land output gated on `TREEOPTION`/`GROPTION`; a missing restart
  field warns, it does not abort.
- New guards: `TREEOPTION = 1` requires `TS_SCHEME = 1` (the `TS_SCHEME = 0`
  tree path is incomplete upstream), `TTscheme ∈ {0, 1}`, and `RTREE`,
  `LAI_TREE`, `LAI_VEG > 0` for every urban category (`urban()` divides by
  them before its own zero checks).
- On restart the eight NbS arrays are reconciled cell by cell with this run's
  urban mask, so a cell that became urban since the checkpoint keeps its cold
  seed instead of the stored sentinel; with an unchanged mask this is a no-op.
- Shipped `URBPARM.TBL` unchanged (`TREEOPTION = GROPTION = 0`); the NbS smoke
  case is opt-in (`--nbs`).
- Water closure checked for the vegetated-ground column only; upstream
  non-conservative steps measured, not changed.
- ERF's land checkpoint gains four `LsmData` fields, so ERF checkpoints
  written before this change no longer restart (see Restart above). Making the
  reader tolerate missing `LsmData` files would be a separate ERF change.

## Open questions for the WRF-urban-NbS authors

1. Is WRF `develop` (#2272 + #2312 + #2329) the agreed reference, rather than
   `d32be1f`?
2. The NbS state is not in WRF's restart (Registry I/O `-`), so WRF restarts
   cold-start trees and vegetated ground. Intended?
3. `SMG` layer 4 starts at 0.0, below wilting point, and the clamp then adds
   16.8 mm on the first step. Should it start like layers 1–3?
4. `SSTEP` solves layers 1..3 only: the bottom layer's root uptake and
   transpiration (1.3–1.9 mm over 48 h here) are computed but never removed,
   and intermediate-layer drainage in `SRT` is added below without being taken
   out (0.03–0.04 mm). Known?
5. With `TTscheme = 1` the tree's heat flux is `ALPHAT·(TTP − TCP)` with no
   leaf energy balance, so its net radiation has no sink. Intended?
6. The `TS_SCHEME = 0` tree path looks incomplete; is it meant to be used?
7. The three uninitialised reads patched here (`SLEAF` at night, `ETR`/`ETG`
   under dew, `SSTEP` bottom layer) presumably also affect WRF; worth an
   upstream fix?
