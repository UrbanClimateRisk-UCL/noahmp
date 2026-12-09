! ===========================================================================
! test_urban_column -- single-column harness that actually RUNS the vendored
! SLUCM physics (module_sf_urban.F90 :: urban) and asserts its budgets.
!
! Everything else in this suite tests compilation, registries, I/O and pure
! helpers; before this file, urban() had never been called. This test drives it
! directly -- no NoahmpIO block, no NetCDF, no Noah-MP rural column -- with a
! synthetic but physically sensible 48 h diurnal forcing at DELT = 60 s, and
! pins the identities that dev/plan-slucm-coupling.md section 8 items 3, 7 and 8
! and section 7.2 name as the acceptance gates.
!
! Selector argv(1) (default "all"):
!
!   closure    -- section 8.3. PER-COLUMN ENERGY CLOSURE at every one of the
!                 2880 steps, for urban types 1, 2 and 3. urban() defines
!                 G = -FLXG*697.7*60 (module_sf_urban.F90:2444) and
!                 RN = (SNET+LNET)*697.7*60 (:2445), so the closing identity is
!                 RN = SH + LH - G -- note the sign on G; RN = SH + LH + G is
!                 off by 2G, O(100 W/m2) mid-afternoon, and would fail on a
!                 CORRECT port.
!
!                 The identity does NOT close to 1e-6 relative, and the reason
!                 is upstream WRF, not this port. urban() converts the turbulent
!                 fluxes to W/m2 with a different constant than it uses for the
!                 radiative ones:
!
!                   SH = FLXTH*RHOO*CPP,  FLXTH  = SUM(H)  /RHO/CP /100
!                        => SH  = SUM(H)   * CPP/(1e-3*CP*100) = SUM(H)  *41854.1667
!                   LH = FLXHUM*RHOO*ELL, FLXHUM = SUM(ELE)/RHO/EL /100
!                        => LH  = SUM(ELE) * ELL/(1e-3*EL*100) = SUM(ELE)*41886.7924
!                   RN, G                                     = (...)  *697.7*60
!                                                             = (...)  *41862.0
!
!                 with CP = 0.24 cal/g/K, EL = 583 cal/g, CPP = 1004.5 J/kg/K,
!                 ELL = 2.442e6 J/kg, RHO = RHOO*1e-3 (all declared at
!                 module_sf_urban.F90:386-398 and :1016; the flux conversions are
!                 at :1383-1384, :2355-2357, :2438-2445). The exact residual is
!                 therefore, algebraically,
!
!                   RN - SH - LH + G = SH*(K_RN/K_SH - 1) + LH*(K_RN/K_LH - 1)
!                                    = SH*1.8715e-4 - LH*5.9189e-4
!
!                 None of these constants is an ERF-local edit -- `grep "! ERF:"`
!                 on the vendored file shows the conversion block untouched -- so
!                 this is upstream WRF behaviour that a faithful port inherits.
!
!                 The test therefore asserts the SHARPEST available statement
!                 rather than the literal 1e-6 gate: that the measured residual
!                 equals the prediction above, i.e. that the ONLY departures from
!                 exact closure are (i) that known constant mismatch and (ii) the
!                 facet Newton solver's own stopping tolerance, ABS(F) < 1e-6 in
!                 cgs flux units (:1359 roof, :1723-1725 wall/road/canyon), which
!                 is 4.19e-2 W/m2 per facet. Equivalently, the unit-harmonised
!                 identity RN + G = K_RN*(SH/K_SH + LH/K_LH) is asserted to close
!                 within that solver tolerance. The raw residual is additionally
!                 bounded by RAW_TOL and printed, so a real budget break of
!                 O(1 W/m2) still fails even if someone "fixes" a constant.
!
!                 Measured here (48 h, 60 s, urban types 1/2/3):
!                   max |RN-SH-LH+G|                  6.3e-2 .. 6.5e-2 W/m2
!                                                     = 4.8e-4 of the flux scale
!                   max |residual - prediction|       2.6e-5 .. 5.3e-5 W/m2
!                                                     = 2.2e-6 .. 3.7e-6 of it
!                 i.e. 99.96 % of the residual is the two constants, and the rest
!                 is the solver tolerance. The count of steps that exceed the
!                 literal 1e-6*max(1,|RN|) gate is printed too (2862-2864 of
!                 2880): note that max(1,|RN|) is a weak normalisation because RN
!                 crosses zero twice a day while SH/LH/G do not, so the worst
!                 "relative" figure it reports, 2.3e-2, is a 0.06 W/m2 residual
!                 divided by |RN| ~ 3.
!
!                 Gated on AHOPTION == 0 .and. ALHOPTION == 0 (asserted from the
!                 table): anthropogenic heat enters FLXTH/FLXHUM but not RN, so
!                 with AHOPTION = 1 the identity becomes RN = SH+LH-G-AH-ALH.
!
!   mutation   -- the point of the exercise: a test that cannot fail is
!                 worthless. Re-runs the closure drive with G deliberately
!                 sign-flipped on the way into the checker and REQUIRES the
!                 closure assert to fire. Reports the residual the seeded error
!                 produced.
!
!   frc        -- section 8.8. frc in {0, 0.25, 0.5, 0.75, 1}. First proves the
!                 premise the blend rests on: with NUDAPT morphology absent
!                 (mh_urb = 0) frc_urb is dead inside urban() -- its only use is
!                 the street-width line at module_sf_urban.F90:848, inside the
!                 `if (mh_urb > 0)` NUDAPT block -- so the urban column is
!                 BIT-IDENTICAL across frc. Then blends against a fixed
!                 synthetic rural tile with NoahmpUrbanDriverMainMod's exact
!                 formulas and asserts every blended quantity is linear in frc
!                 and that frc = 1 reproduces the pure-urban column.
!                 Two blended outputs are NOT linear, by construction, and that
!                 is asserted too: u* recovered as sqrt(|tau|/rho), and the
!                 radiative TSK (a quartic inversion of the linear RL_UP_TOT).
!
!   momentum   -- section 8.7 / section 4's first blocker, covered nowhere else.
!                 tau_blend = frc*rho*UST_URB^2 + (1-frc)*tau_rural componentwise,
!                 |tau_urb| = rho*UST_URB^2, and at frc = 1 the u* ERF recovers
!                 via sqrt(|tau|/rho) equals UST_URB. (ERF_NOAHMP_ResultPolicy.H
!                 :94-96 divides the dynamic stress by density;
!                 ERF_SurfaceLayer.cpp:1079-1081 then takes u* = sqrt(|tau13,tau23|)
!                 on those kinematic components. The plan cites :1063 for that
!                 line; at this commit it is :1079-1081.)
!
!   refheight  -- section 7.2, PASS half: urban() runs at ZA = 46.9 m for urban
!                 type 3 and just above the measured guard threshold
!                 ZDC_TBL(3) + Z0C_TBL(3) + 2, which is printed.
!
!   zaguard    -- section 7.2, ABORT half. Own CTest case: urban() must
!                 FATAL_ERROR when ZA <= ZDC + Z0C + 2 for urban type 3
!                 (module_sf_urban.F90:989-991). Detected by OUTPUT, as the
!                 other expected-abort cases in this directory are, because
!                 wrf_error_fatal uses `error stop`.
!
! Staged inputs: URBPARM.TBL only (opened by name from CWD by urban_param_init).
! Pure Fortran, no NetCDF -- Tier-1 style. Exit code 0 = pass.
! ===========================================================================
program test_urban_column

  use Machine,         only : kind_noahmp
  use NoahmpUrbanShimMod,       only : KARMAN, CP, piconst
  use NoahmpUrbanDriverMainMod, only : compute_sfclayrev_chs_chs2, sfclayrev_psih
  use module_sf_urban, only : urban, urban_param_init,                       &
                              ICATE, ZR_TBL, ZDC_TBL, Z0C_TBL, Z0HC_TBL,     &
                              R_TBL, RW_TBL, SVF_TBL,                        &
                              EPSR_TBL, EPSB_TBL, EPSG_TBL,                  &
                              ahoption, alhoption, groption, TREEOPTION,     &
                              AH_TBL, ahdiuprf,                              &
                              IMP_SCHEME, distributed_aerodynamics_option,   &
                              URBAN_Z0HC_SCALE

  implicit none

  integer, parameter :: NL = 4          ! roof/wall/road layers; SLUCM hard-codes 4

  ! ---- unit-conversion constants declared inside urban() -------------------
  ! module_sf_urban.F90:386-398 (CP/EL/CPP/ELL), :1016 (RHO = RHOO*1e-3),
  ! :1383-1384 / :2355-2357 (FLXTH*/FLXHUM* = flux/RHO/CP/100), :2438-2445.
  real(kind=kind_noahmp), parameter :: URB_CP  = 0.24_kind_noahmp      ! [cal/g/K]
  real(kind=kind_noahmp), parameter :: URB_EL  = 583.0_kind_noahmp     ! [cal/g]
  real(kind=kind_noahmp), parameter :: URB_CPP = 1004.5_kind_noahmp    ! [J/kg/K]
  real(kind=kind_noahmp), parameter :: URB_ELL = 2.442e6_kind_noahmp   ! [J/kg]
  real(kind=kind_noahmp), parameter :: K_RN = 697.7_kind_noahmp * 60.0_kind_noahmp
  real(kind=kind_noahmp), parameter :: K_SH = URB_CPP / (1.0e-3_kind_noahmp*URB_CP*100.0_kind_noahmp)
  real(kind=kind_noahmp), parameter :: K_LH = URB_ELL / (1.0e-3_kind_noahmp*URB_EL*100.0_kind_noahmp)

  ! Tight tolerance for the identities that must hold to roundoff.
  real(kind=kind_noahmp), parameter :: EXACT_TOL = 1.0e-6_kind_noahmp
  ! Envelope on the RAW residual, relative to the flux scale
  ! max(1,|RN|,|SH|,|LH|,|G|). Loose enough for the analytic constant mismatch
  ! above (~6e-4 of the turbulent fluxes) and tight enough that a real budget
  ! break of O(1 W/m2) still fails.
  real(kind=kind_noahmp), parameter :: RAW_TOL   = 3.0e-3_kind_noahmp
  ! Envelope on what is left after the analytic constant mismatch is removed.
  ! urban() solves each facet's surface energy balance by Newton iteration and
  ! stops at ABS(F) < 1e-6 in its cgs flux units (module_sf_urban.F90:1359 for
  ! the roof, :1723-1725 for the wall/road/canyon 3x3), which is
  ! 1e-6 * 697.7*60 = 4.19e-2 W/m2 per facet before area weighting. Three
  ! facets, so allow a few multiples of that; this is a solver-tolerance
  ! envelope, NOT a tuned number.
  real(kind=kind_noahmp), parameter :: SOLVER_TOL = 0.25_kind_noahmp   ! [W/m2]
  ! Same envelope, non-dimensionalised by the flux scale. The measured value in
  ! this configuration is 3.7e-6, so this leaves ~27x headroom while still
  ! catching a budget break of a few tenths of a percent of SH.
  real(kind=kind_noahmp), parameter :: SOLVER_REL_TOL = 1.0e-4_kind_noahmp

  ! ---- forcing / state / output containers --------------------------------
  type :: urb_forcing
     logical :: lsolar = .false.
     real(kind=kind_noahmp) :: TA, QA, UA, U1, V1
     real(kind=kind_noahmp) :: SSG, SSGD, SSGQ, LLG, RAIN, RHOO
     real(kind=kind_noahmp) :: ZA, DECLIN, COSZ, OMG, XLAT, DELT
     real(kind=kind_noahmp) :: CHS, CHS2
  end type urb_forcing

  type :: urb_state
     real(kind=kind_noahmp) :: TR, TB, TG, TC, QC, UC
     real(kind=kind_noahmp) :: XXXR, XXXB, XXXG, XXXC
     real(kind=kind_noahmp) :: TRL(NL), TBL(NL), TGL(NL)
     real(kind=kind_noahmp) :: CMR, CHR, CMC, CHC
     real(kind=kind_noahmp) :: CMCR, TGR, TGRL(NL), SMR(NL), CMGR, CHGR
     real(kind=kind_noahmp) :: DRELR, DRELB, DRELG
     real(kind=kind_noahmp) :: FLXHUMR, FLXHUMB, FLXHUMG
     real(kind=kind_noahmp) :: TVG, TT, XXXVG, TVGL(NL), SMG(NL), CMCG
     real(kind=kind_noahmp) :: FLXHUMVG, FLXHUMT
     real(kind=kind_noahmp) :: ZNT
     real(kind=kind_noahmp) :: MH, STDH, LF(4), LP, HGT, FRC, LB, ZO_CHECK
  end type urb_state

  type :: urb_out
     real(kind=kind_noahmp) :: TS, QS, SH, LH, LHK, AH_URB2D
     real(kind=kind_noahmp) :: SW, ALB, LW, G, RN
     real(kind=kind_noahmp) :: PSIM, PSIH, GZ1OZ0
     real(kind=kind_noahmp) :: U10, V10, TH2, Q2, UST
  end type urb_out

  ! Fixed synthetic rural tile, standing in for the Noah-MP column the driver
  ! blends against. Physically plausible mid-afternoon suburban values.
  real(kind=kind_noahmp), parameter :: RUR_HFX    = 120.0_kind_noahmp     ! [W/m2]
  real(kind=kind_noahmp), parameter :: RUR_QFX    = 8.0e-5_kind_noahmp    ! [kg/m2/s]
  real(kind=kind_noahmp), parameter :: RUR_LH     = 200.0_kind_noahmp     ! [W/m2]
  real(kind=kind_noahmp), parameter :: RUR_GRDFLX = 40.0_kind_noahmp      ! [W/m2] +down
  real(kind=kind_noahmp), parameter :: RUR_ALB    = 0.18_kind_noahmp
  real(kind=kind_noahmp), parameter :: RUR_ALBDIR = 0.17_kind_noahmp
  real(kind=kind_noahmp), parameter :: RUR_ALBDIF = 0.21_kind_noahmp
  real(kind=kind_noahmp), parameter :: RUR_EMISS  = 0.96_kind_noahmp
  real(kind=kind_noahmp), parameter :: RUR_TSK    = 300.0_kind_noahmp     ! [K]
  real(kind=kind_noahmp), parameter :: RUR_QSFC   = 0.012_kind_noahmp
  real(kind=kind_noahmp), parameter :: RUR_UST    = 0.35_kind_noahmp      ! [m/s]
  real(kind=kind_noahmp), parameter :: RUR_TAU_EW = -0.12_kind_noahmp     ! [N/m2]
  real(kind=kind_noahmp), parameter :: RUR_TAU_NS = -0.07_kind_noahmp     ! [N/m2]
  real(kind=kind_noahmp), parameter :: SIGMA_SB   = 5.67e-08_kind_noahmp

  integer :: nfail
  character(len=32) :: which
  real(kind=kind_noahmp) :: DZR(NL), DZB(NL), DZG(NL)

  nfail = 0

  call get_command_argument(1, which)
  if (len_trim(which) == 0) which = "all"

  ! ---- URBPARM.TBL, once. Fills the module-level *_TBL arrays. -------------
  DZR = 0.0_kind_noahmp ; DZB = 0.0_kind_noahmp ; DZG = 0.0_kind_noahmp
  call urban_param_init(DZR, DZB, DZG, NL, 1, 0, .false.)

  ! Option set this harness is valid for (dev/plan-slucm-coupling.md risk 7.7).
  call expect_int(ahoption,   0, "URBPARM.TBL AHOPTION == 0")
  call expect_int(alhoption,  0, "URBPARM.TBL ALHOPTION == 0")
  call expect_int(groption,   0, "URBPARM.TBL GROPTION == 0")
  call expect_int(TREEOPTION, 0, "URBPARM.TBL TREEOPTION == 0")
  call expect_int(IMP_SCHEME, 1, "URBPARM.TBL IMP_SCHEME == 1")
  call expect_int(ICATE,      3, "URBPARM.TBL has 3 urban categories")
  if (distributed_aerodynamics_option) then
     write(0,'(A)') "  FAIL: distributed aerodynamics must be off"
     nfail = nfail + 1
  end if

  select case (trim(which))
  case ("closure")
     call run_closure(1) ; call run_closure(2) ; call run_closure(3)
  case ("mutation")
     call run_mutation()
  case ("frc")
     call run_frc_sweep()
  case ("momentum")
     call run_momentum()
  case ("refheight")
     call run_refheight_pass()
  case ("sw_split")
     call run_sw_split()
  case ("ah_isolation")
     call run_ah_isolation()
  case ("sfclayrev")
     call run_sfclayrev_check()
  case ("zaguard")
     call run_zaguard_abort()
  case ("z0hcguard")
     call run_z0hcguard_abort()
  case ("all")
     call run_closure(1) ; call run_closure(2) ; call run_closure(3)
     call run_mutation()
     call run_frc_sweep()
     call run_momentum()
     call run_refheight_pass()
     call run_ah_isolation()
     call run_sfclayrev_check()
     call run_sw_split()
  case default
     write(0,'(A,A)') "  FAIL: unknown selector ", trim(which)
     nfail = nfail + 1
  end select

  if (nfail == 0) then
     write(*,'(A,A,A)') "PASS: test_urban_column (", trim(which), ")"
     call exit(0)
  else
     write(*,'(A,A,A,I0,A)') "FAILED: test_urban_column (", trim(which), ") ", &
                             nfail, " check(s)"
     call exit(1)
  end if

contains

!===========================================================================
! Section 8.3 -- per-column energy closure over a 48 h diurnal cycle.
!===========================================================================
  subroutine run_closure(utype)
    integer, intent(in) :: utype

    type(urb_state)   :: st
    type(urb_forcing) :: f
    type(urb_out)     :: o
    integer :: n, nstep, nworst
    real(kind=kind_noahmp) :: t, resid_raw, resid_pred, resid_exact, denom, scale
    real(kind=kind_noahmp) :: max_raw, max_raw_rel, max_pred_err, max_exact
    real(kind=kind_noahmp) :: max_pred_abs, max_raw_scaled, max_exact_rel
    real(kind=kind_noahmp) :: strict_worst
    real(kind=kind_noahmp) :: sh_min, sh_max, rn_min, rn_max, ts_min, ts_max
    real(kind=kind_noahmp) :: lh_min, lh_max, g_min, g_max
    real(kind=kind_noahmp) :: tr0, tb0, tg0, dtr, dtb, dtg
    integer :: strict_violations

    call cold_start(st, utype)
    tr0 = st%TR ; tb0 = st%TB ; tg0 = st%TG
    dtr = 0.0_kind_noahmp ; dtb = 0.0_kind_noahmp ; dtg = 0.0_kind_noahmp

    nstep        = 2880                        ! 48 h at 60 s
    max_raw        = 0.0_kind_noahmp
    max_raw_rel    = 0.0_kind_noahmp
    max_raw_scaled = 0.0_kind_noahmp
    max_pred_err   = 0.0_kind_noahmp
    max_pred_abs   = 0.0_kind_noahmp
    max_exact      = 0.0_kind_noahmp
    max_exact_rel  = 0.0_kind_noahmp
    strict_worst   = 0.0_kind_noahmp
    strict_violations = 0
    nworst         = 0
    sh_min =  1.0e30_kind_noahmp ; sh_max = -1.0e30_kind_noahmp
    rn_min =  1.0e30_kind_noahmp ; rn_max = -1.0e30_kind_noahmp
    ts_min =  1.0e30_kind_noahmp ; ts_max = -1.0e30_kind_noahmp
    lh_min =  1.0e30_kind_noahmp ; lh_max = -1.0e30_kind_noahmp
    g_min  =  1.0e30_kind_noahmp ; g_max  = -1.0e30_kind_noahmp

    do n = 1, nstep
       t = real(n, kind_noahmp) * 60.0_kind_noahmp
       call make_forcing(t, 46.875_kind_noahmp, f)
       call step_urban(st, f, o, utype)

       if (.not. all_finite(o)) then
          write(0,'(A,I0,A,I0)') "  FAIL: non-finite urban() output, utype=", &
                                 utype, " step=", n
          nfail = nfail + 1
          return
       end if

       ! Two normalisations. `denom` is the one dev/plan-slucm-coupling.md
       ! section 8.3 writes, max(1,|RN|); it is a weak scale because RN crosses
       ! zero twice a day while SH/LH/G do not, so a 0.06 W/m2 residual reads as
       ! 2e-2 "relative" there. `scale` is the physically meaningful one.
       denom = max(1.0_kind_noahmp, abs(o%RN))
       scale = max(1.0_kind_noahmp, abs(o%RN), abs(o%SH), abs(o%LH), abs(o%G))

       ! (a) the identity exactly as section 8.3 states it.
       resid_raw = o%RN - o%SH - o%LH + o%G
       max_raw        = max(max_raw,        abs(resid_raw))
       max_raw_rel    = max(max_raw_rel,    abs(resid_raw)/denom)
       max_raw_scaled = max(max_raw_scaled, abs(resid_raw)/scale)
       if (abs(resid_raw) > EXACT_TOL*denom) then
          strict_violations = strict_violations + 1
          strict_worst = max(strict_worst, abs(resid_raw)/denom)
       end if

       ! (b) the same residual, predicted from urban()'s own unit constants.
       !     What is left after subtracting it is the facet-solver residual.
       resid_pred = o%SH*(K_RN/K_SH - 1.0_kind_noahmp) + &
                    o%LH*(K_RN/K_LH - 1.0_kind_noahmp)
       if (abs(resid_raw - resid_pred) > max_pred_abs) nworst = n
       max_pred_abs = max(max_pred_abs, abs(resid_raw - resid_pred))
       max_pred_err = max(max_pred_err, abs(resid_raw - resid_pred)/scale)

       ! (c) the unit-harmonised identity: RN + G = K_RN*(SH/K_SH + LH/K_LH).
       resid_exact  = (o%RN + o%G) - K_RN*(o%SH/K_SH + o%LH/K_LH)
       max_exact    = max(max_exact,    abs(resid_exact))
       max_exact_rel = max(max_exact_rel, abs(resid_exact)/scale)

       sh_min = min(sh_min, o%SH) ; sh_max = max(sh_max, o%SH)
       rn_min = min(rn_min, o%RN) ; rn_max = max(rn_max, o%RN)
       ts_min = min(ts_min, o%TS) ; ts_max = max(ts_max, o%TS)
       lh_min = min(lh_min, o%LH) ; lh_max = max(lh_max, o%LH)
       g_min  = min(g_min,  o%G)  ; g_max  = max(g_max,  o%G)
       dtr = max(dtr, abs(st%TR - tr0))
       dtb = max(dtb, abs(st%TB - tb0))
       dtg = max(dtg, abs(st%TG - tg0))
    end do

    write(*,'(A,I0,A)')        "  --- closure, urban type ", utype, " (48 h @ 60 s) ---"
    write(*,'(A,ES12.4,A)')        "    max |RN-SH-LH+G|                  = ", max_raw, " W/m2"
    write(*,'(A,ES12.4,A,ES12.4)') "      / max(1,|RN|)                   = ", max_raw_rel, &
                                   "   / flux scale = ", max_raw_scaled
    write(*,'(A,I0,A,ES12.4)')     "    steps over the 1e-6*max(1,|RN|) gate = ", &
                                   strict_violations, " ; worst = ", strict_worst
    write(*,'(A,ES12.4,A,ES12.4,A,I0)')                                        &
         "    max |raw - analytic prediction|    = ", max_pred_abs,            &
         " W/m2 ; /scale = ", max_pred_err, " at step ", nworst
    write(*,'(A,ES12.4,A,ES12.4)')                                              &
         "    max |harmonised residual|          = ", max_exact,                &
         " W/m2 ; /scale = ", max_exact_rel
    write(*,'(A,F9.2,A,F9.2,A,F9.2,A,F9.2)')                                   &
         "    SH range ", sh_min, " ..", sh_max, " W/m2 ; RN range ", rn_min, " ..", rn_max
    write(*,'(A,F9.2,A,F9.2,A,F9.2,A,F9.2)')                                   &
         "    LH range ", lh_min, " ..", lh_max, " W/m2 ; G  range ", g_min, " ..", g_max
    write(*,'(A,F8.3,A,F8.3,A)')   "    TS range ", ts_min, " ..", ts_max, " K"

    ! ---- assertions -------------------------------------------------------
    ! The whole raw residual is accounted for by (i) the analytic unit-constant
    ! mismatch and (ii) the facet Newton solver's own convergence tolerance,
    ! ABS(F) < 1e-6 in cgs flux units (module_sf_urban.F90:1359, :1723-1725),
    ! i.e. 1e-6 * K_RN = 4.19e-2 W/m2 per facet before area weighting.
    call expect_le(max_pred_abs, SOLVER_TOL,                                   &
                   "closure residual = analytic constant mismatch + solver tolerance", utype)
    call expect_le(max_pred_err, SOLVER_REL_TOL,                               &
                   "closure residual matches the prediction relative to flux scale", utype)
    call expect_le(max_exact, SOLVER_TOL,                                      &
                   "unit-harmonised energy budget closes to the solver tolerance", utype)
    call expect_le(max_exact_rel, SOLVER_REL_TOL,                              &
                   "unit-harmonised budget closes relative to flux scale", utype)
    ! Coarse envelope so a genuine budget break still fails even if the
    ! constants above are edited.
    call expect_le(max_raw_scaled, RAW_TOL, "raw closure residual within envelope", utype)

    ! ---- not-a-no-op: the physics must actually have run -------------------
    call expect_gt(sh_max - sh_min, 50.0_kind_noahmp,  "SH has a diurnal range", utype)
    call expect_gt(rn_max, 100.0_kind_noahmp,          "RN is strongly positive at midday", utype)
    call expect_lt(rn_min, 0.0_kind_noahmp,            "RN goes negative at night", utype)
    call expect_gt(ts_max - ts_min, 2.0_kind_noahmp,   "TS has a diurnal range", utype)
    call expect_gt(dtr, 1.0_kind_noahmp,               "roof temperature evolves", utype)
    call expect_gt(dtb, 1.0_kind_noahmp,               "wall temperature evolves", utype)
    call expect_gt(dtg, 1.0_kind_noahmp,               "road temperature evolves", utype)
    ! The K_LH half of the constant mismatch is only exercised if the SLUCM
    ! hydrology actually evaporates: BETR/BETB/BETG are 0 in URBPARM.TBL, so LH
    ! comes solely from the DRELR/DRELB/DRELG retention depths the rain event in
    ! make_forcing fills.
    call expect_gt(lh_max, 5.0_kind_noahmp,            "LH is exercised by the rain event", utype)
    call expect_gt(g_max - g_min, 50.0_kind_noahmp,    "G has a diurnal range", utype)
  end subroutine run_closure

!===========================================================================
! Negative control: seed a sign error in G and require the closure assert
! to FIRE. Without this, a closure test that can never fail proves nothing.
!===========================================================================
  subroutine run_mutation()
    type(urb_state)   :: st
    type(urb_forcing) :: f
    type(urb_out)     :: o
    integer :: n, nstep, caught
    integer, parameter :: UTYPE = 2
    integer :: caught_env
    real(kind=kind_noahmp) :: t, resid_seeded, resid_pred, scale
    real(kind=kind_noahmp) :: worst_rel, worst_abs, worst_pred

    call cold_start(st, UTYPE)
    nstep      = 2880
    caught     = 0
    caught_env = 0
    worst_rel  = 0.0_kind_noahmp
    worst_abs  = 0.0_kind_noahmp
    worst_pred = 0.0_kind_noahmp

    do n = 1, nstep
       t = real(n, kind_noahmp) * 60.0_kind_noahmp
       call make_forcing(t, 46.875_kind_noahmp, f)
       call step_urban(st, f, o, UTYPE)

       ! SEEDED DEFECT: G enters the identity with the wrong sign, which is
       ! exactly the mistake dev/plan-slucm-coupling.md section 8.3 records an
       ! earlier draft of the plan making. The residual then carries 2G.
       scale        = max(1.0_kind_noahmp, abs(o%RN), abs(o%SH), abs(o%LH), abs(o%G))
       resid_seeded = o%RN - o%SH - o%LH - o%G
       resid_pred   = o%SH*(K_RN/K_SH - 1.0_kind_noahmp) + &
                      o%LH*(K_RN/K_LH - 1.0_kind_noahmp)

       ! run_closure's PRIMARY assert, applied to the seeded value. It must fail.
       if (abs(resid_seeded - resid_pred) > SOLVER_TOL) caught = caught + 1
       ! run_closure's coarse envelope, likewise.
       if (abs(resid_seeded)/scale > RAW_TOL) caught_env = caught_env + 1

       worst_rel  = max(worst_rel,  abs(resid_seeded)/scale)
       worst_abs  = max(worst_abs,  abs(resid_seeded))
       worst_pred = max(worst_pred, abs(resid_seeded - resid_pred))
    end do

    write(*,'(A)')             "  --- mutation (G sign flipped), urban type 2 ---"
    write(*,'(A,I0,A,I0)')     "    steps rejected by the primary closure assert  = ", &
                               caught, " of ", nstep
    write(*,'(A,I0,A,I0)')     "    steps rejected by the raw-residual envelope   = ", &
                               caught_env, " of ", nstep
    write(*,'(A,ES12.4,A,ES12.4)') "    worst seeded residual   = ", worst_abs, &
                                   " W/m2 ; / flux scale = ", worst_rel
    write(*,'(A,ES12.4,A)')        "    worst |seeded - prediction| = ", worst_pred, " W/m2"

    ! The asserts must reject the overwhelming majority of steps. They cannot
    ! reject all of them: G crosses zero twice a day, and near those crossings
    ! the seeded error (2G) is genuinely below the tolerance.
    call expect_gt(real(caught, kind_noahmp), 0.9_kind_noahmp*real(nstep, kind_noahmp),  &
                   "primary closure assert rejects >90% of the seeded steps", 0)
    call expect_gt(real(caught_env, kind_noahmp), 0.9_kind_noahmp*real(nstep, kind_noahmp), &
                   "raw-residual envelope rejects >90% of the seeded steps", 0)
    call expect_gt(worst_abs, 10.0_kind_noahmp,                                          &
                   "seeded G sign error produces an O(10 W/m2) residual", 0)
  end subroutine run_mutation

!===========================================================================
! Section 8.8 -- frc sweep. Blend formulas mirror NoahmpUrbanDriverMainMod.F90
! (lines 583-660 there); the assertions pin the algebra those lines must obey.
!===========================================================================
  subroutine run_frc_sweep()
    integer, parameter :: NF = 5
    integer, parameter :: UTYPE = 2
    real(kind=kind_noahmp), parameter :: FRCS(NF) = &
         [0.0_kind_noahmp, 0.25_kind_noahmp, 0.5_kind_noahmp, 0.75_kind_noahmp, 1.0_kind_noahmp]

    type(urb_state)   :: st, spun
    type(urb_forcing) :: f
    type(urb_out)     :: o, oref
    integer :: n, k
    real(kind=kind_noahmp) :: t, frc, rho, ustar_rec, tsk_lin
    real(kind=kind_noahmp) :: tau_ew_u, tau_ns_u
    real(kind=kind_noahmp) :: emiss_u, rl_up_u, rl_up_r
    ! blended quantities per frc
    real(kind=kind_noahmp), dimension(NF) :: b_hfx, b_qfx, b_lh, b_grdflx,     &
         b_qsfc, b_ust, b_tau_ew, b_tau_ns, b_alb, b_albdir, b_albdif,         &
         b_emiss, b_rlup, b_tsk, b_ustar
    real(kind=kind_noahmp) :: maxlin

    ! ---- spin the column to local solar noon of day 2 ----------------------
    call cold_start(st, UTYPE)
    do n = 1, 2160                                   ! 36 h -> t = 12:00 day 2
       t = real(n, kind_noahmp) * 60.0_kind_noahmp
       call make_forcing(t, 46.875_kind_noahmp, f)
       call step_urban(st, f, o, UTYPE)
    end do
    spun = st
    t    = 2161.0_kind_noahmp * 60.0_kind_noahmp
    call make_forcing(t, 46.875_kind_noahmp, f)
    call expect_gt(f%SSG, 100.0_kind_noahmp, "frc sweep evaluated in daylight", 0)
    rho = f%RHOO

    do k = 1, NF
       frc     = FRCS(k)
       st      = spun
       st%FRC  = frc
       call step_urban(st, f, o, UTYPE)

       if (k == 1) then
          oref = o
       else
          ! PREMISE: with mh_urb = 0 the NUDAPT block at module_sf_urban.F90:805
          ! is skipped, so frc_urb never reaches the physics and the urban
          ! column is bit-identical across frc. If this ever fails, every
          ! linearity assertion below is meaningless.
          call expect_bitwise(o%SH,  oref%SH,  "SH  independent of frc", 0)
          call expect_bitwise(o%LH,  oref%LH,  "LH  independent of frc", 0)
          call expect_bitwise(o%G,   oref%G,   "G   independent of frc", 0)
          call expect_bitwise(o%RN,  oref%RN,  "RN  independent of frc", 0)
          call expect_bitwise(o%UST, oref%UST, "UST independent of frc", 0)
          call expect_bitwise(o%ALB, oref%ALB, "ALB independent of frc", 0)
          call expect_bitwise(o%LW,  oref%LW,  "LW  independent of frc", 0)
          call expect_bitwise(o%TS,  oref%TS,  "TS  independent of frc", 0)
          call expect_bitwise(o%QS,  oref%QS,  "QS  independent of frc", 0)
       end if

       ! --- the nine WRF blends -------------------------------------------
       b_hfx   (k) = frc*o%SH    + (1.0_kind_noahmp - frc)*RUR_HFX
       b_qfx   (k) = frc*o%LHK   + (1.0_kind_noahmp - frc)*RUR_QFX
       b_lh    (k) = frc*o%LH    + (1.0_kind_noahmp - frc)*RUR_LH
       b_grdflx(k) = frc*(-o%G)  + (1.0_kind_noahmp - frc)*RUR_GRDFLX
       b_qsfc  (k) = frc*o%QS    + (1.0_kind_noahmp - frc)*RUR_QSFC
       b_ust   (k) = frc*o%UST   + (1.0_kind_noahmp - frc)*RUR_UST

       ! --- ERF addition 1: momentum --------------------------------------
       tau_ew_u    = -rho*o%UST*o%UST*(f%U1/f%UA)
       tau_ns_u    = -rho*o%UST*o%UST*(f%V1/f%UA)
       b_tau_ew(k) = frc*tau_ew_u + (1.0_kind_noahmp - frc)*RUR_TAU_EW
       b_tau_ns(k) = frc*tau_ns_u + (1.0_kind_noahmp - frc)*RUR_TAU_NS
       ! What ERF actually feeds MOST: u* = sqrt(|tau|/rho). NOT linear in frc.
       b_ustar (k) = sqrt(sqrt(b_tau_ew(k)**2 + b_tau_ns(k)**2)/rho)

       ! --- ERF addition 2: albedo (daylight branch) ----------------------
       b_alb   (k) = frc*o%ALB + (1.0_kind_noahmp - frc)*RUR_ALB
       b_albdir(k) = frc*o%ALB + (1.0_kind_noahmp - frc)*RUR_ALBDIR
       b_albdif(k) = frc*o%ALB + (1.0_kind_noahmp - frc)*RUR_ALBDIF

       ! --- ERF addition 3: emissivity and a radiative TSK ----------------
       emiss_u = R_TBL(UTYPE)*EPSR_TBL(UTYPE) +                                &
                 RW_TBL(UTYPE)*( SVF_TBL(UTYPE)*EPSG_TBL(UTYPE) +              &
                                 (1.0_kind_noahmp - SVF_TBL(UTYPE))*EPSB_TBL(UTYPE) )
       emiss_u = min(max(emiss_u, 0.01_kind_noahmp), 1.0_kind_noahmp)
       rl_up_u = -o%LW
       rl_up_r = -RUR_EMISS*SIGMA_SB*(RUR_TSK**4) - (1.0_kind_noahmp - RUR_EMISS)*f%LLG
       b_rlup (k) = frc*rl_up_u + (1.0_kind_noahmp - frc)*rl_up_r
       b_emiss(k) = frc*emiss_u + (1.0_kind_noahmp - frc)*RUR_EMISS
       b_tsk  (k) = ( max(0.0_kind_noahmp,                                     &
                          (-b_rlup(k) - (1.0_kind_noahmp - b_emiss(k))*f%LLG)  &
                          / b_emiss(k) / SIGMA_SB) )**0.25_kind_noahmp
    end do

    write(*,'(A)') "  --- frc sweep {0, 0.25, 0.5, 0.75, 1}, urban type 2, local noon ---"

    maxlin = 0.0_kind_noahmp
    call check_linear(b_hfx,    FRCS, "HFX",         maxlin)
    call check_linear(b_qfx,    FRCS, "QFX",         maxlin)
    call check_linear(b_lh,     FRCS, "LH",          maxlin)
    call check_linear(b_grdflx, FRCS, "GRDFLX",      maxlin)
    call check_linear(b_qsfc,   FRCS, "QSFC",        maxlin)
    call check_linear(b_ust,    FRCS, "UST (WRF diagnostic)", maxlin)
    call check_linear(b_tau_ew, FRCS, "TAU_EW",      maxlin)
    call check_linear(b_tau_ns, FRCS, "TAU_NS",      maxlin)
    call check_linear(b_alb,    FRCS, "ALBEDO",      maxlin)
    call check_linear(b_albdir, FRCS, "ALBSFCDIRXY", maxlin)
    call check_linear(b_albdif, FRCS, "ALBSFCDIFXY", maxlin)
    call check_linear(b_emiss,  FRCS, "EMISS",       maxlin)
    call check_linear(b_rlup,   FRCS, "RL_UP_TOT",   maxlin)
    write(*,'(A,ES12.4)') "    worst relative linearity error over all blends = ", maxlin

    ! ---- frc = 1 reproduces the pure-urban column -------------------------
    call expect_bitwise(b_hfx   (NF), oref%SH,   "frc=1: HFX    == SH_URB",           0)
    call expect_bitwise(b_qfx   (NF), oref%LHK,  "frc=1: QFX    == LH_KINEMATIC_URB", 0)
    call expect_bitwise(b_lh    (NF), oref%LH,   "frc=1: LH     == LH_URB",           0)
    call expect_bitwise(b_grdflx(NF), -oref%G,   "frc=1: GRDFLX == -G_URB",           0)
    call expect_bitwise(b_qsfc  (NF), oref%QS,   "frc=1: QSFC   == QS_URB",           0)
    call expect_bitwise(b_ust   (NF), oref%UST,  "frc=1: UST    == UST_URB",          0)
    call expect_bitwise(b_alb   (NF), oref%ALB,  "frc=1: ALBEDO == ALB_URB",          0)
    call expect_close  (b_rlup  (NF), -oref%LW, EXACT_TOL, "frc=1: RL_UP == -LW_URB", 0)
    ! ---- frc = 0 reproduces the rural tile --------------------------------
    call expect_bitwise(b_hfx   (1), RUR_HFX,    "frc=0: HFX    == rural",            0)
    call expect_bitwise(b_tau_ew(1), RUR_TAU_EW, "frc=0: TAU_EW == rural",            0)
    call expect_bitwise(b_emiss (1), RUR_EMISS,  "frc=0: EMISS  == rural",            0)

    ! ---- the two blended outputs that are NOT linear, by construction -----
    ! u* = sqrt(|tau|), ERF_SurfaceLayer.cpp:1079-1081. Assert it is real,
    ! so that "assert linearity of tau, not of u*" is documented, not assumed.
    call expect_gt(abs(b_ustar(3) - 0.5_kind_noahmp*(b_ustar(1) + b_ustar(NF))) /     &
                   max(1.0e-30_kind_noahmp, abs(b_ustar(3))), 1.0e-3_kind_noahmp,     &
                   "u* = sqrt(|tau|/rho) is NOT linear in frc", 0)
    ! TSK is a quartic inversion of the (linear) RL_UP_TOT.
    tsk_lin = 0.5_kind_noahmp*(b_tsk(1) + b_tsk(NF))
    call expect_gt(abs(b_tsk(3) - tsk_lin)/max(1.0e-30_kind_noahmp, abs(b_tsk(3))),   &
                   1.0e-6_kind_noahmp, "radiative TSK is NOT linear in frc", 0)
    ! but its underlying flux is, and at frc = 1 it inverts back to the urban value
    ustar_rec = sqrt(sqrt(b_tau_ew(NF)**2 + b_tau_ns(NF)**2)/rho)
    call expect_close(ustar_rec, oref%UST, 1.0e-10_kind_noahmp,                       &
                      "frc=1: sqrt(|tau|/rho) == UST_URB", 0)
    write(*,'(A,F10.6,A,F10.6)') "    u* nonlinearity: blend(0.5) = ", b_ustar(3), &
                                 " vs linear = ", 0.5_kind_noahmp*(b_ustar(1)+b_ustar(NF))
    write(*,'(A,F10.5,A,F10.5)') "    TSK  nonlinearity: blend(0.5) = ", b_tsk(3),  &
                                 " vs linear = ", tsk_lin
  end subroutine run_frc_sweep

!===========================================================================
! Section 8.7 -- momentum. Nothing else in the suite covers this.
!===========================================================================
  subroutine run_momentum()
    integer, parameter :: UTYPE = 2
    type(urb_state)   :: st
    type(urb_forcing) :: f
    type(urb_out)     :: o
    integer :: n
    real(kind=kind_noahmp) :: t, rho, frc
    real(kind=kind_noahmp) :: tau_ew_u, tau_ns_u, tau_mag_u
    real(kind=kind_noahmp) :: b_ew, b_ns, b_mag, ustar_rec

    call cold_start(st, UTYPE)
    do n = 1, 1440                                    ! 24 h spin-up
       t = real(n, kind_noahmp) * 60.0_kind_noahmp
       call make_forcing(t, 46.875_kind_noahmp, f)
       call step_urban(st, f, o, UTYPE)
    end do
    rho = f%RHOO

    ! urban(): UST = SQRT(FLXUV), FLXUV = (R*CDR + RW*CDC)*UA^2 -- a KINEMATIC
    ! stress. The dynamic stress ERF's TAU_EW/TAU_NS carry is rho*UST^2,
    ! projected on the wind direction; the projection preserves the magnitude
    ! because (U1/UA)^2 + (V1/UA)^2 = 1.
    tau_ew_u  = -rho*o%UST*o%UST*(f%U1/f%UA)
    tau_ns_u  = -rho*o%UST*o%UST*(f%V1/f%UA)
    tau_mag_u = sqrt(tau_ew_u**2 + tau_ns_u**2)

    write(*,'(A)')                 "  --- momentum, urban type 2 ---"
    write(*,'(A,F10.6,A)')         "    UST_URB       = ", o%UST, " m/s"
    write(*,'(A,F10.6,A)')         "    rho           = ", rho,   " kg/m3"
    write(*,'(A,ES14.6,A)')        "    |tau_urb|     = ", tau_mag_u, " N/m2"

    call expect_gt(o%UST, 0.05_kind_noahmp, "UST_URB is a plausible urban u*", 0)
    call expect_lt(o%UST, 2.0_kind_noahmp,  "UST_URB is bounded",              0)
    call expect_close(tau_mag_u, rho*o%UST*o%UST, 1.0e-12_kind_noahmp*rho*o%UST*o%UST, &
                      "|tau_urb| == rho*UST_URB^2", 0)
    ! stress opposes the wind (Noah-MP sign convention,
    ! src/SurfaceEnergyFluxBareGroundMod.F90)
    call expect_lt(tau_ew_u*f%U1, 0.0_kind_noahmp, "TAU_EW opposes u", 0)
    call expect_lt(tau_ns_u*f%V1, 0.0_kind_noahmp, "TAU_NS opposes v", 0)

    ! componentwise blend identity at several frc
    do n = 0, 4
       frc  = 0.25_kind_noahmp*real(n, kind_noahmp)
       b_ew = frc*tau_ew_u + (1.0_kind_noahmp - frc)*RUR_TAU_EW
       b_ns = frc*tau_ns_u + (1.0_kind_noahmp - frc)*RUR_TAU_NS
       call expect_close(b_ew, frc*(-rho*o%UST**2*(f%U1/f%UA)) +                       &
                               (1.0_kind_noahmp - frc)*RUR_TAU_EW,                     &
                         1.0e-12_kind_noahmp, "tau_ew blend identity", 0)
       call expect_close(b_ns, frc*(-rho*o%UST**2*(f%V1/f%UA)) +                       &
                               (1.0_kind_noahmp - frc)*RUR_TAU_NS,                     &
                         1.0e-12_kind_noahmp, "tau_ns blend identity", 0)
    end do

    ! frc = 1: what ERF's SurfaceLayer recovers must be UST_URB exactly.
    ! ERF_NOAHMP_ResultPolicy.H:94-96 divides TAU_EW/TAU_NS by density before they
    ! become tau13/tau23; ERF_SurfaceLayer.cpp:1079-1081 then takes
    ! u* = sqrt( sqrt(tau13^2 + tau23^2) ) on those KINEMATIC components.
    b_mag     = sqrt(tau_ew_u**2 + tau_ns_u**2)
    ustar_rec = sqrt(b_mag/rho)
    write(*,'(A,F14.10)')   "    u* recovered at frc=1 = ", ustar_rec
    write(*,'(A,ES12.4)')   "    |u*_recovered - UST_URB| = ", abs(ustar_rec - o%UST)
    call expect_close(ustar_rec, o%UST, 1.0e-12_kind_noahmp*max(1.0_kind_noahmp, o%UST), &
                      "frc=1: u* = sqrt(|tau|/rho) recovers UST_URB", 0)
  end subroutine run_momentum

!===========================================================================
! Section 7.2 -- reference-height guard, PASS half.
!===========================================================================
  subroutine run_refheight_pass()
    integer, parameter :: UTYPE = 3
    type(urb_state)   :: st
    type(urb_forcing) :: f
    type(urb_out)     :: o
    real(kind=kind_noahmp) :: thresh, t
    integer :: n, lc

    thresh = ZDC_TBL(UTYPE) + Z0C_TBL(UTYPE) + 2.0_kind_noahmp

    ! dev/plan-slucm-coupling.md section 7.2 tabulates ZR / ZDC / Z0C and the
    ! abort and canyon-wind-fallback thresholds for all three urban types from
    ! the shipped URBPARM.TBL. Print the measured values for the whole table.
    write(*,'(A)') "  --- reference-height guard (plan section 7.2, measured) ---"
    write(*,'(A)') "    type      ZR       ZDC       Z0C   abort if ZA<=   fallback if ZA<="
    do lc = 1, ICATE
       write(*,'(A,I2,4X,F7.3,3X,F7.4,3X,F7.4,7X,F7.4,10X,F7.3)')             &
            "    ", lc, ZR_TBL(lc), ZDC_TBL(lc), Z0C_TBL(lc),                 &
            ZDC_TBL(lc) + Z0C_TBL(lc) + 2.0_kind_noahmp,                      &
            ZR_TBL(lc) + 2.0_kind_noahmp
    end do

    ! plan section 7.2 quotes 7.62 / 0.531 / 10.16 m for type 3
    call expect_close(ZDC_TBL(UTYPE), 7.62_kind_noahmp,   0.02_kind_noahmp,  &
                      "ZDC_TBL(3) matches the plan's 7.62 m",  0)
    call expect_close(Z0C_TBL(UTYPE), 0.531_kind_noahmp,  0.02_kind_noahmp,  &
                      "Z0C_TBL(3) matches the plan's 0.531 m", 0)
    call expect_close(thresh,         10.16_kind_noahmp,  0.03_kind_noahmp,  &
                      "guard threshold matches the plan's 10.16 m", 0)

    ! passes just above the threshold
    call cold_start(st, UTYPE)
    do n = 1, 60
       t = real(n, kind_noahmp) * 60.0_kind_noahmp
       call make_forcing(t, thresh + 0.01_kind_noahmp, f)
       call step_urban(st, f, o, UTYPE)
    end do
    call expect_true(all_finite(o), "urban() runs at ZA = threshold + 0.01 m", 0)

    ! and at the reference height the task names
    call cold_start(st, UTYPE)
    do n = 1, 1440
       t = real(n, kind_noahmp) * 60.0_kind_noahmp
       call make_forcing(t, 46.9_kind_noahmp, f)
       call step_urban(st, f, o, UTYPE)
    end do
    call expect_true(all_finite(o), "urban() runs 24 h at ZA = 46.9 m", 0)
    write(*,'(A,F9.3,A,F9.3,A,F9.3)') "    at ZA = 46.9 m after 24 h: SH = ", o%SH, &
                                      " LH = ", o%LH, " G = ", o%G
  end subroutine run_refheight_pass

!===========================================================================
! Section 7.2 -- reference-height guard, ABORT half. Must not return.
!===========================================================================
  subroutine run_zaguard_abort()
    integer, parameter :: UTYPE = 3
    type(urb_state)   :: st
    type(urb_forcing) :: f
    type(urb_out)     :: o
    real(kind=kind_noahmp) :: thresh

    thresh = ZDC_TBL(UTYPE) + Z0C_TBL(UTYPE) + 2.0_kind_noahmp
    write(*,'(A,F10.5,A)') "  reached ZA guard call with ZA = ", thresh, " m (== threshold)"
    flush(6)

    call cold_start(st, UTYPE)
    call make_forcing(60.0_kind_noahmp, thresh, f)     ! ZA exactly at the guard: `>=` fires
    call step_urban(st, f, o, UTYPE)

    write(*,'(A)') "  expected ZA-guard abort did NOT occur"
    flush(6)
    nfail = nfail + 1
  end subroutine run_zaguard_abort

!===========================================================================
! Single-call AHOPTION=1 / ALHOPTION=0 isolation with identical prescribed
! forcing on a wet urban canyon (non-zero rain/retention depth).
!===========================================================================
  subroutine run_ah_isolation()
    integer, parameter :: UTYPE = 2
    type(urb_state)   :: st0, st1
    type(urb_forcing) :: f
    type(urb_out)     :: o0, o1
    real(kind=kind_noahmp) :: dsh, dlh, dlhk, ah_expected
    integer :: saved_ah, saved_alh

    write(*,'(/,A)') "=== AHOPTION=1 / ALHOPTION=0 single-call isolation (wet canyon) ==="
    saved_ah  = ahoption
    saved_alh = alhoption

    ! Wet canyon forcing at 05:00 local (inside rain window) so LH_URB > 0.
    call cold_start(st0, UTYPE)
    call make_forcing(18000.0_kind_noahmp, 30.0_kind_noahmp, f)
    call step_urban(st0, f, o0, UTYPE) ! prime retention depth with rain
    st1 = st0

    ahoption  = 0 ; alhoption = 0
    call step_urban(st0, f, o0, UTYPE)

    ahoption  = 1 ; alhoption = 0
    call step_urban(st1, f, o1, UTYPE)

    ahoption  = saved_ah
    alhoption = saved_alh

    ! 05:00 local selects bin 5 in urban() (rounded local solar hour).
    ah_expected = AH_TBL(UTYPE) * ahdiuprf(5)
    call expect_bitwise(o0%AH_URB2D, 0.0_kind_noahmp, "AH disabled diagnostic is zero", UTYPE)
    call expect_bitwise(o1%AH_URB2D, ah_expected, "applied AH includes exact diurnal profile", UTYPE)
    call expect_close(o1%SH-o0%SH, o1%AH_URB2D, &
                      32.0_kind_noahmp*epsilon(1.0_kind_noahmp)*max(1.0_kind_noahmp, abs(o1%SH)), &
                      "AH_URB2D equals sensible heat increment", UTYPE)
    dsh  = o1%SH  - o0%SH
    dlh  = o1%LH  - o0%LH
    dlhk = o1%LHK - o0%LHK
    write(*,'(A,F10.4,A,ES12.4,A,F10.4)') "    dSH = ", dsh, "  dLH = ", dlh, "  base LH = ", o0%LH
    call expect_gt(o0%LH, 1.0_kind_noahmp, "base wet canyon has positive LH_URB", UTYPE)
    call expect_gt(dsh,   1.0_kind_noahmp, "AHOPTION=1 adds positive sensible AH", UTYPE)
    call expect_close(dlh,  0.0_kind_noahmp, 1.0e-12_kind_noahmp, "ALHOPTION=0 keeps LH_URB exact", UTYPE)
    call expect_close(dlhk, 0.0_kind_noahmp, 1.0e-16_kind_noahmp, "ALHOPTION=0 keeps LH_KINEMATIC exact", UTYPE)
  end subroutine run_ah_isolation

!===========================================================================
! Identical total SW with clear/cloudy partitions must retain the supplied
! components and produce different canyon absorption. The fallback and valid
! nighttime zeros are separate cases (LSOLAR is an availability flag).
!===========================================================================
  subroutine run_sw_split()
    type(urb_state) :: clear_st, cloudy_st, legacy_st, explicit_st
    type(urb_forcing) :: clear_f, cloudy_f, legacy_f, explicit_f
    type(urb_out) :: clear_o, cloudy_o, legacy_o, explicit_o
    real(kind=kind_noahmp) :: direct, diffuse
    integer :: utype

    do utype = 1, 3
       call cold_start(clear_st, utype)
       cloudy_st = clear_st
       legacy_st = clear_st
       explicit_st = clear_st
       call make_forcing(36000.0_kind_noahmp, 30.0_kind_noahmp, clear_f)
       clear_f%lsolar = .true.
       clear_f%SSGD = 0.9_kind_noahmp * clear_f%SSG
       clear_f%SSGQ = clear_f%SSG - clear_f%SSGD
       cloudy_f = clear_f
       cloudy_f%SSGD = 0.1_kind_noahmp * cloudy_f%SSG
       cloudy_f%SSGQ = cloudy_f%SSG - cloudy_f%SSGD
       direct = clear_f%SSGD
       diffuse = clear_f%SSGQ
       call step_urban(clear_st, clear_f, clear_o, utype)
       call expect_bitwise(clear_f%SSGD, direct, "clear SWDIR preserved", utype)
       call expect_bitwise(clear_f%SSGQ, diffuse, "clear SWDIF preserved", utype)
       direct = cloudy_f%SSGD
       diffuse = cloudy_f%SSGQ
       call step_urban(cloudy_st, cloudy_f, cloudy_o, utype)
       call expect_bitwise(cloudy_f%SSGD, direct, "cloudy SWDIR preserved", utype)
       call expect_bitwise(cloudy_f%SSGQ, diffuse, "cloudy SWDIF preserved", utype)
       call expect_close(clear_f%SSGD+clear_f%SSGQ, clear_f%SSG, &
                         epsilon(1.0_kind_noahmp)*clear_f%SSG, "clear SW conservation", utype)
       call expect_close(cloudy_f%SSGD+cloudy_f%SSGQ, cloudy_f%SSG, &
                         epsilon(1.0_kind_noahmp)*cloudy_f%SSG, "cloudy SW conservation", utype)
       call expect_true(all_finite(clear_o) .and. all_finite(cloudy_o), "finite split outputs", utype)
       call expect_gt(abs(clear_o%SW-cloudy_o%SW), 1.0e-3_kind_noahmp, &
                      "direct fraction changes canyon SW absorption", utype)

       ! Legacy urban() uses SRATIO=0.75, regardless of the driver's 80/20 guess.
       call make_forcing(36000.0_kind_noahmp, 30.0_kind_noahmp, legacy_f)
       legacy_f%SSGD = -1.0_kind_noahmp
       legacy_f%SSGQ = -1.0_kind_noahmp
       explicit_f = legacy_f
       explicit_f%lsolar = .true.
       explicit_f%SSGD = 0.75_kind_noahmp * explicit_f%SSG
       explicit_f%SSGQ = explicit_f%SSG - explicit_f%SSGD
       call step_urban(legacy_st, legacy_f, legacy_o, utype)
       call step_urban(explicit_st, explicit_f, explicit_o, utype)
       call expect_bitwise(legacy_f%SSGD, explicit_f%SSGD, "legacy direct fallback", utype)
       call expect_bitwise(legacy_f%SSGQ, explicit_f%SSGQ, "legacy diffuse fallback", utype)
       call expect_bitwise(legacy_o%SW, explicit_o%SW, "legacy SW unchanged", utype)
       call expect_bitwise(legacy_o%SH, explicit_o%SH, "legacy SH unchanged", utype)
       call expect_bitwise(legacy_st%TG, explicit_st%TG, "legacy road state unchanged", utype)

       call cold_start(clear_st, utype)
       call make_forcing(0.0_kind_noahmp, 30.0_kind_noahmp, clear_f)
       clear_f%lsolar = .true.
       clear_f%SSG = 0.0_kind_noahmp
       clear_f%SSGD = 0.0_kind_noahmp
       clear_f%SSGQ = 0.0_kind_noahmp
       call step_urban(clear_st, clear_f, clear_o, utype)
       call expect_bitwise(clear_f%SSGD+clear_f%SSGQ, 0.0_kind_noahmp, "nighttime SW split", utype)
       call expect_bitwise(clear_o%SW, 0.0_kind_noahmp, "nighttime absorbed SW", utype)
    enddo
  end subroutine run_sw_split

!===========================================================================
! WRF v4.5.1/v4.5.2 SFCLAYREV (IZ0TLND=0) CHS/CHS2 and psih verification
! across stable, neutral, and unstable regimes.
!===========================================================================
  subroutine run_sfclayrev_check()
    real(kind=kind_noahmp), parameter :: ZA = 30.0_kind_noahmp, TA = 300.0_kind_noahmp
    real(kind=kind_noahmp), parameter :: RHOO = 1.15_kind_noahmp, UST = 0.5_kind_noahmp
    real(kind=kind_noahmp), parameter :: ZL = 0.01_kind_noahmp, XKA = 2.4e-5_kind_noahmp
    real(kind=kind_noahmp), parameter :: G = 9.81_kind_noahmp, SQRT3 = 1.7320508075688772_kind_noahmp
    real(kind=kind_noahmp) :: chs_s, chs2_s, chs_n, chs2_n, chs_u, chs2_u
    real(kind=kind_noahmp) :: z_s, z_u, psi_s_ref, psi_u_ref, y, yc, pk, pc
    real(kind=kind_noahmp) :: zol, zol2, zol_zl, pq, pq2, chs_ref, chs2_ref

    write(*,'(/,A)') "=== SFCLAYREV (IZ0TLND=0) stable / neutral / unstable reference check ==="
    ! Direct psih checks against WRF module_sf_sfclayrev.F analytic functions.
    z_s = 0.5_kind_noahmp
    psi_s_ref = -5.3_kind_noahmp * log(z_s + (1.0_kind_noahmp + z_s**1.1_kind_noahmp)**(1.0_kind_noahmp/1.1_kind_noahmp))
    call expect_close(sfclayrev_psih(z_s), psi_s_ref, 1.0e-12_kind_noahmp, "psih_stable_full(0.5)", 1)
    call expect_close(sfclayrev_psih(0.0_kind_noahmp), 0.0_kind_noahmp, 1.0e-15_kind_noahmp, "psih(0.0)", 2)

    z_u = -1.5_kind_noahmp
    y  = sqrt(1.0_kind_noahmp - 16.0_kind_noahmp * z_u)
    pk = 2.0_kind_noahmp * log(0.5_kind_noahmp * (1.0_kind_noahmp + y))
    yc = (1.0_kind_noahmp - 34.0_kind_noahmp * z_u)**0.33_kind_noahmp
    pc = 1.5_kind_noahmp * log((yc*yc + yc + 1.0_kind_noahmp)/3.0_kind_noahmp) &
       - SQRT3 * atan((2.0_kind_noahmp*yc + 1.0_kind_noahmp)/SQRT3) + piconst/SQRT3
    psi_u_ref = (pk + z_u*z_u*pc) / (1.0_kind_noahmp + z_u*z_u)
    call expect_close(sfclayrev_psih(z_u), psi_u_ref, 1.0e-12_kind_noahmp, "psih_unstable_full(-1.5)", 3)

    ! Stable, neutral, unstable exchange coefficients (including lower ZL subtraction).
    call compute_sfclayrev_chs_chs2(ZA, TA, RHOO, UST, -50.0_kind_noahmp, chs_s, chs2_s)
    call compute_sfclayrev_chs_chs2(ZA, TA, RHOO, UST,   0.0_kind_noahmp, chs_n, chs2_n)
    call compute_sfclayrev_chs_chs2(ZA, TA, RHOO, UST, 200.0_kind_noahmp, chs_u, chs2_u)

    zol    = -KARMAN * G * ZA * (-50.0_kind_noahmp / (RHOO * CP)) / (TA * UST**3)
    zol2   = zol * (2.0_kind_noahmp / ZA)
    zol_zl = zol * (ZL / ZA)
    pq     = sfclayrev_psih(zol)  - sfclayrev_psih(zol_zl)
    pq2    = sfclayrev_psih(zol2) - sfclayrev_psih(zol_zl)
    chs_ref  = KARMAN * UST / (log(KARMAN * UST * ZA / XKA + ZA / ZL) - pq)
    chs2_ref = KARMAN * UST / (log(KARMAN * UST * 2.0_kind_noahmp / XKA + 2.0_kind_noahmp / ZL) - pq2)

    call expect_close(chs_s,  chs_ref,  1.0e-12_kind_noahmp, "stable CHS matches SFCLAYREV", 4)
    call expect_close(chs2_s, chs2_ref, 1.0e-12_kind_noahmp, "stable CHS2 matches SFCLAYREV", 5)
    call expect_lt(chs_s,  chs_n,  "stable CHS < neutral CHS", 6)
    call expect_lt(chs_n,  chs_u,  "neutral CHS < unstable CHS", 7)
    call expect_lt(chs2_s, chs2_n, "stable CHS2 < neutral CHS2", 8)
    call expect_lt(chs2_n, chs2_u, "neutral CHS2 < unstable CHS2", 9)
    write(*,'(A,3F10.5)') "    CHS  (stable/neutral/unstable): ", chs_s, chs_n, chs_u
    write(*,'(A,3F10.5)') "    CHS2 (stable/neutral/unstable): ", chs2_s, chs2_n, chs2_u
  end subroutine run_sfclayrev_check

!===========================================================================
! Scaled thermal-roughness guard, ABORT half. Must not return.
!===========================================================================
  subroutine run_z0hcguard_abort()
    integer, parameter :: UTYPE = 2
    type(urb_state)   :: st
    type(urb_forcing) :: f
    type(urb_out)     :: o

    URBAN_Z0HC_SCALE = 2.5_kind_noahmp / max(Z0HC_TBL(UTYPE), 1.0e-6_kind_noahmp)
    write(*,'(A,F10.4)') "  reached Z0HC guard call with URBAN_Z0HC_SCALE = ", URBAN_Z0HC_SCALE
    flush(6)

    call cold_start(st, UTYPE)
    call make_forcing(60.0_kind_noahmp, 30.0_kind_noahmp, f)
    call step_urban(st, f, o, UTYPE)

    write(*,'(A)') "  expected Z0HC-guard abort did NOT occur"
    flush(6)
    nfail = nfail + 1
  end subroutine run_z0hcguard_abort

!===========================================================================
! Forcing: a 48 h diurnal cycle, local solar time, mid-latitude summer.
!===========================================================================
  subroutine make_forcing(t, za, f)
    real(kind=kind_noahmp), intent(in)  :: t     ! [s] since local solar midnight
    real(kind=kind_noahmp), intent(in)  :: za    ! [m] reference height
    type(urb_forcing),      intent(out) :: f

    real(kind=kind_noahmp), parameter :: PI  = 3.14159265358979_kind_noahmp
    real(kind=kind_noahmp), parameter :: DAY = 86400.0_kind_noahmp
    real(kind=kind_noahmp), parameter :: WDIR = 30.0_kind_noahmp   ! [deg] from +x
    real(kind=kind_noahmp) :: frac, fai, tod

    frac = t/DAY
    tod  = t - DAY*real(int(frac), kind_noahmp)      ! time of day [s]

    f%XLAT   = 35.0_kind_noahmp                      ! [deg] -- urban() wants degrees
    f%DECLIN = 0.4093_kind_noahmp                    ! [rad] summer solstice
    f%DELT   = 60.0_kind_noahmp                      ! [s]
    f%ZA     = za                                    ! [m]

    ! hour angle: -pi at local solar midnight, 0 at local solar noon.
    ! urban()'s tloc = mod(int(OMG/PI*180/15 + 12 + 0.5), 24) is then local
    ! solar time rounded to the nearest hour (module_sf_urban.F90:784).
    f%OMG  = 2.0_kind_noahmp*PI*(tod/DAY) - PI
    fai    = f%XLAT*PI/180.0_kind_noahmp
    f%COSZ = sin(fai)*sin(f%DECLIN) + cos(fai)*cos(f%DECLIN)*cos(f%OMG)

    f%SSG  = max(0.0_kind_noahmp, 1000.0_kind_noahmp*f%COSZ)   ! [W/m2]
    f%SSGD = 0.75_kind_noahmp*f%SSG                            ! fallback when LSOLAR is false
    f%SSGQ = f%SSG - f%SSGD

    ! air temperature: 293 K mean, +/-6 K, warmest at 15:00 local
    f%TA = 293.0_kind_noahmp + 6.0_kind_noahmp*sin(2.0_kind_noahmp*PI*(tod - 32400.0_kind_noahmp)/DAY)
    f%QA = 0.009_kind_noahmp                                   ! [kg/kg]

    ! clear-sky downward longwave, effective emissivity 0.80
    f%LLG = 0.80_kind_noahmp*SIGMA_SB*f%TA**4                  ! [W/m2]

    ! wind: 2..4 m/s, fixed direction so sqrt(U1^2+V1^2) == UA exactly
    f%UA = 3.0_kind_noahmp + 1.0_kind_noahmp*sin(2.0_kind_noahmp*PI*(tod - 32400.0_kind_noahmp)/DAY)
    f%UA = max(f%UA, 1.0_kind_noahmp)
    f%U1 = f%UA*cos(WDIR*PI/180.0_kind_noahmp)
    f%V1 = f%UA*sin(WDIR*PI/180.0_kind_noahmp)

    f%RHOO = 1.0e5_kind_noahmp /                                                       &
             (287.04_kind_noahmp*f%TA*(1.0_kind_noahmp + 0.61_kind_noahmp*f%QA))       ! [kg/m3]

    ! a rain event 04:00-06:00 local each day, so the SLUCM hydrology (and hence
    ! LH) is genuinely exercised: BETR/BETB/BETG are 0 in URBPARM.TBL
    ! (module_sf_urban.F90:3516) and with IMP_SCHEME = 1 evaporation comes only
    ! from the DRELR/DRELB/DRELG retention depths that rain fills.
    if (tod >= 14400.0_kind_noahmp .and. tod < 21600.0_kind_noahmp) then
       f%RAIN = 5.0_kind_noahmp                                ! [mm/h]
    else
       f%RAIN = 0.0_kind_noahmp
    end if

    ! exchange coefficients [m/s]. Only used by urban() for the diagnostic
    ! TS = TA + FLXTH/CHS and QS = QA + FLXHUM/CHS; WRF floors them at 1e-2.
    f%CHS  = max(1.0e-2_kind_noahmp, 0.010_kind_noahmp*f%UA)
    f%CHS2 = max(1.0e-2_kind_noahmp, 0.012_kind_noahmp*f%UA)
  end subroutine make_forcing

!===========================================================================
! Cold start, mirroring urban_var_init's SLUCM branch
! (module_sf_urban.F90:3876-3960) with TSK = 293 K and a 293/292/291/290 K
! soil profile, plus the NoahmpIOVarInitMod defaults for the SFCDIF state.
!===========================================================================
  subroutine cold_start(st, utype)
    type(urb_state), intent(out) :: st
    integer,         intent(in)  :: utype

    real(kind=kind_noahmp), parameter :: TSFC0 = 293.0_kind_noahmp
    real(kind=kind_noahmp) :: TL0(NL)
    integer :: k

    TL0 = [293.0_kind_noahmp, 292.0_kind_noahmp, 291.0_kind_noahmp, 290.0_kind_noahmp]

    st%TR = TSFC0 ; st%TB = TSFC0 ; st%TG = TSFC0 ; st%TC = TSFC0
    st%QC = 0.01_kind_noahmp
    st%UC = 0.0_kind_noahmp

    st%XXXR = 0.0_kind_noahmp ; st%XXXB = 0.0_kind_noahmp
    st%XXXG = 0.0_kind_noahmp ; st%XXXC = 0.0_kind_noahmp

    st%TRL(1) = TL0(1)
    st%TRL(2) = 0.5_kind_noahmp*(TL0(1) + TL0(2))
    st%TRL(3) = TL0(2)
    st%TRL(4) = TL0(2) + (TL0(3) - TL0(2))*0.29_kind_noahmp
    st%TBL    = st%TRL
    do k = 1, NL
       st%TGL(k) = TL0(k)
    end do

    ! NoahmpIOVarInitMod.F90-mc:789-792
    st%CMR = 1.0e-4_kind_noahmp ; st%CHR = 1.0e-4_kind_noahmp
    st%CMC = 1.0e-4_kind_noahmp ; st%CHC = 1.0e-4_kind_noahmp
    st%CMGR = 1.0e-4_kind_noahmp ; st%CHGR = 1.0e-4_kind_noahmp

    ! green-roof set: GROPTION = 0, carried only because urban() has no
    ! OPTIONAL dummies. Same cold-start values urban_var_init writes.
    st%CMCR = 0.0_kind_noahmp
    st%TGR  = TSFC0
    st%TGRL = st%TRL
    st%SMR  = [0.2_kind_noahmp, 0.2_kind_noahmp, 0.2_kind_noahmp, 0.0_kind_noahmp]

    st%DRELR = 0.0_kind_noahmp ; st%DRELB = 0.0_kind_noahmp ; st%DRELG = 0.0_kind_noahmp
    st%FLXHUMR = 0.0_kind_noahmp ; st%FLXHUMB = 0.0_kind_noahmp
    st%FLXHUMG = 0.0_kind_noahmp

    ! in-canyon vegetation/tree set: TREEOPTION = 0, defined but unused.
    st%TVG = TSFC0 ; st%TT = TSFC0 ; st%XXXVG = 0.0_kind_noahmp
    st%TVGL = st%TRL
    st%SMG  = st%SMR
    st%CMCG = 0.0_kind_noahmp
    st%FLXHUMVG = 0.0_kind_noahmp ; st%FLXHUMT = 0.0_kind_noahmp

    st%ZNT = Z0C_TBL(utype)

    ! No NUDAPT morphology: urban() then takes ZR/Z0C/ZDC/SVF/R/RW/HGT from the
    ! table (module_sf_urban.F90:2917-2925) and never reads frc_urb.
    st%MH   = 0.0_kind_noahmp ; st%STDH = 0.0_kind_noahmp
    st%LF   = 0.0_kind_noahmp ; st%LP   = 0.0_kind_noahmp
    st%HGT  = 0.0_kind_noahmp ; st%LB   = 0.0_kind_noahmp
    st%FRC  = 0.9_kind_noahmp
    st%ZO_CHECK = 0.0_kind_noahmp
  end subroutine cold_start

!===========================================================================
! One urban() call. Advances st in place and returns the outputs in o.
!===========================================================================
  subroutine step_urban(st, f, o, utype)
    type(urb_state),   intent(inout) :: st
    type(urb_forcing), intent(inout) :: f      ! SSGD/SSGQ/CHS/CHS2 are INTENT(INOUT)
    type(urb_out),     intent(out)   :: o
    integer,           intent(in)    :: utype

    integer, parameter :: JMONTH = 7
    real(kind=kind_noahmp), parameter :: LF_URB_S = 0.0_kind_noahmp
    real(kind=kind_noahmp), parameter :: Z0_URB   = 0.0_kind_noahmp
    real(kind=kind_noahmp), parameter :: VEGFRAC  = 0.0_kind_noahmp

    call urban(f%lsolar,                                                        & ! LSOLAR
               NL, NL, NL,                                                     & ! num_{roof,wall,road}_layers
               DZR, DZB, DZG,                                                  &
               utype, f%TA, f%QA, f%UA, f%U1, f%V1, f%SSG, f%SSGD, f%SSGQ,     &
               f%LLG, f%RAIN, f%RHOO,                                          &
               f%ZA, f%DECLIN, f%COSZ, f%OMG, f%XLAT, f%DELT, st%ZNT,          &
               f%CHS, f%CHS2,                                                  &
               st%TR, st%TB, st%TG, st%TC, st%QC, st%UC,                       &
               st%TRL, st%TBL, st%TGL,                                         &
               st%XXXR, st%XXXB, st%XXXG, st%XXXC,                             &
               o%TS, o%QS, o%SH, o%LH, o%LHK,                                  &
               o%SW, o%ALB, o%LW, o%G, o%RN, o%PSIM, o%PSIH,                   &
               o%GZ1OZ0,                                                       &
               st%CMR, st%CHR, st%CMC, st%CHC,                                 &
               o%U10, o%V10, o%TH2, o%Q2, o%UST,                               &
               st%MH, st%STDH, st%LF,                                          &
               st%LP, st%HGT, st%FRC, st%LB, st%ZO_CHECK,                      &
               st%CMCR, st%TGR, st%TGRL, st%SMR, st%CMGR, st%CHGR, JMONTH,     &
               st%DRELR, st%DRELB, st%DRELG,                                   &
               st%FLXHUMR, st%FLXHUMB, st%FLXHUMG,                             &
               st%TVG, st%TT, st%XXXVG, st%TVGL, st%SMG, st%CMCG,              &
               st%FLXHUMVG, st%FLXHUMT,                                        &
               LF_URB_S, Z0_URB, VEGFRAC, AH_APPLIED=o%AH_URB2D)
  end subroutine step_urban

!===========================================================================
! Assert helpers
!===========================================================================
  logical function all_finite(o)
    type(urb_out), intent(in) :: o
    all_finite = fin(o%TS)  .and. fin(o%QS)  .and. fin(o%SH) .and. fin(o%LH) .and. &
                 fin(o%LHK) .and. fin(o%SW)  .and. fin(o%ALB).and. fin(o%LW) .and. &
                 fin(o%G)   .and. fin(o%RN)  .and. fin(o%UST).and. fin(o%TH2).and. &
                 fin(o%Q2)  .and. fin(o%U10) .and. fin(o%V10)
  end function all_finite

  logical function fin(x)
    real(kind=kind_noahmp), intent(in) :: x
    fin = (x == x) .and. (abs(x) < 1.0e30_kind_noahmp)
  end function fin

  ! B(frc) must lie on the straight line through B(0) and B(1).
  subroutine check_linear(b, frcs, name, worst)
    real(kind=kind_noahmp), intent(in)    :: b(:), frcs(:)
    character(*),           intent(in)    :: name
    real(kind=kind_noahmp), intent(inout) :: worst
    integer :: k, nk
    real(kind=kind_noahmp) :: lin, err, scale, mx

    nk = size(b)
    mx = 0.0_kind_noahmp
    scale = max(abs(b(1)), abs(b(nk)))
    if (scale <= 0.0_kind_noahmp) scale = 1.0_kind_noahmp
    do k = 1, nk
       lin = b(1) + frcs(k)*(b(nk) - b(1))
       err = abs(b(k) - lin)/scale
       mx  = max(mx, err)
    end do
    worst = max(worst, mx)
    if (mx > 1.0e-12_kind_noahmp) then
       write(0,'(A,A,A,ES12.4)') "  FAIL: ", trim(name), " is not linear in frc, err=", mx
       nfail = nfail + 1
    else
       write(*,'(A,A,A,ES12.4)') "    linear in frc: ", trim(name), "  err=", mx
    end if
  end subroutine check_linear

  subroutine expect_true(cond, name, tag)
    logical,      intent(in) :: cond
    character(*), intent(in) :: name
    integer,      intent(in) :: tag
    if (.not. cond) then
       write(0,'(A,A,A,I0,A)') "  FAIL: ", trim(name), " [tag ", tag, "]"
       nfail = nfail + 1
    end if
  end subroutine expect_true

  subroutine expect_int(got, want, name)
    integer,      intent(in) :: got, want
    character(*), intent(in) :: name
    if (got /= want) then
       write(0,'(A,A,A,I0,A,I0)') "  FAIL: ", trim(name), " got=", got, " want=", want
       nfail = nfail + 1
    end if
  end subroutine expect_int

  subroutine expect_close(got, want, tol, name, tag)
    real(kind=kind_noahmp), intent(in) :: got, want, tol
    character(*),           intent(in) :: name
    integer,                intent(in) :: tag
    if (.not. (abs(got - want) <= tol)) then
       write(0,'(A,A,A,I0,A,ES16.8,A,ES16.8,A,ES12.4)') "  FAIL: ", trim(name),  &
            " [tag ", tag, "] got=", got, " want=", want, " tol=", tol
       nfail = nfail + 1
    end if
  end subroutine expect_close

  subroutine expect_bitwise(got, want, name, tag)
    real(kind=kind_noahmp), intent(in) :: got, want
    character(*),           intent(in) :: name
    integer,                intent(in) :: tag
    if (got /= want) then
       write(0,'(A,A,A,I0,A,ES22.14,A,ES22.14)') "  FAIL: ", trim(name),         &
            " [tag ", tag, "] got=", got, " want=", want
       nfail = nfail + 1
    end if
  end subroutine expect_bitwise

  subroutine expect_le(got, lim, name, tag)
    real(kind=kind_noahmp), intent(in) :: got, lim
    character(*),           intent(in) :: name
    integer,                intent(in) :: tag
    if (.not. (got <= lim)) then
       write(0,'(A,A,A,I0,A,ES14.6,A,ES14.6)') "  FAIL: ", trim(name),           &
            " [tag ", tag, "] got=", got, " limit=", lim
       nfail = nfail + 1
    end if
  end subroutine expect_le

  subroutine expect_lt(got, lim, name, tag)
    real(kind=kind_noahmp), intent(in) :: got, lim
    character(*),           intent(in) :: name
    integer,                intent(in) :: tag
    if (.not. (got < lim)) then
       write(0,'(A,A,A,I0,A,ES14.6,A,ES14.6)') "  FAIL: ", trim(name),           &
            " [tag ", tag, "] got=", got, " limit=", lim
       nfail = nfail + 1
    end if
  end subroutine expect_lt

  subroutine expect_gt(got, lim, name, tag)
    real(kind=kind_noahmp), intent(in) :: got, lim
    character(*),           intent(in) :: name
    integer,                intent(in) :: tag
    if (.not. (got > lim)) then
       write(0,'(A,A,A,I0,A,ES14.6,A,ES14.6)') "  FAIL: ", trim(name),           &
            " [tag ", tag, "] got=", got, " limit=", lim
       nfail = nfail + 1
    end if
  end subroutine expect_gt

end program test_urban_column
