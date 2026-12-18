module NoahmpUrbanDriverMainMod

!--------------------------------------------------------------------------
!  Single-Layer Urban Canopy Model (SLUCM, sf_urban_physics == 1) run as an
!  urban *tile* alongside the Noah-MP rural tile, blended by FRC_URB2D.
!
!  Derived from drivers/wrf/NoahmpUrbanDriverMainMod.F90 (P. Valayamkunnath,
!  C. He & refactor team, April 2022), reduced to the SLUCM branch:
!    * the SF_URBAN_PHYSICS == 2 (BEP) and == 3 (BEP+BEM) branches and their
!      `use module_sf_bep` / `use module_sf_bep_bem` lines are dropped;
!    * the hard-coded IF (I.EQ.73.AND.J.EQ.125) debug point is deleted;
!    * `cal_mon_day` comes from utility/CalMonDayMod.F90 rather than
!      module_ra_gfdleta / NoahmpDriverMainMod (which would be a module cycle,
!      see dev/plan-slucm-coupling.md risk 7.3);
!    * KARMAN/CP/XLV come from NoahmpUrbanShimMod rather than
!      module_model_constants.
!
!  ERF additions beyond the WRF SLUCM branch (dev/plan-slucm-coupling.md
!  section 4 -- WRF does not need these because it reconstructs surface stress
!  from UST and runs its own radiation coupling; ERF does not):
!    1. TAU_EW / TAU_NS  -- ERF's SurfaceLayer reads tau13/tau23 from the LSM
!       directly and back-derives u* = sqrt(|tau|); UST is not a coupled field,
!       so without this blend the atmosphere sees rural stress under an
!       urban-weighted heat flux.
!    2. The four banded albedos ALBSFCDIR/DIFXY(vis,nir) -- RRTMGP consumes
!       these, not the scalar diagnostic ALBEDO.
!    3. EMISS plus a genuinely *radiative* TSK, via the radiation algebra
!       ported from the BEP/BEM epilogue. SLUCM's TS_URB is a flux temperature
!       (TA + FLXTH/CHS), not a radiative one; TS_URB2D keeps it as the
!       WRF-comparable diagnostic.
!    4. QFX -- blended exactly as WRF does; ERF takes q_flux = QFX/rho, which
!       removes the SLUCM (ELL = 2.442e6) vs ERF (L_v = 2.5e6) mismatch.
!
!  Interface note: unlike the WRF version (~180 explicit dummy arguments fed
!  from the registry-generated grid struct) this driver takes NoahmpIO alone,
!  matching the calling convention of every other module in drivers/erf/.
!
!  Urban nature-based solutions (TREEOPTION == 1: in-canyon trees and vegetated
!  ground; GROPTION == 1: green roofs). The eight in-canyon state arrays (tvg,
!  tt, xxxvg, cmcg, flxhumvg, flxhumt, and per road layer tvgl, smg) are
!  NoahmpIO members (the coupled contract in NoahmpIO.H-mc), seeded by
!  urban_var_init, carried across steps here and across restarts by
!  NoahmpWrite/ReadRestartMod. The green-roof state was already in NoahmpIO.
!  With TREEOPTION == 0 the tree set stays at the undefined sentinel and urban()
!  is handed the same placeholder values as before, so results are unchanged.
!
!  Scoped-out option (dev/plan-slucm-coupling.md risk 7.7): distributed
!  aerodynamics (slucm_distributed_drag) needs lf_urb2d_s / z0_urb2d, which have
!  no home in NoahmpIOVarType; NoahmpUrbanInit aborts if it is on.
!--------------------------------------------------------------------------

  use ieee_arithmetic,    only : ieee_is_finite
  use Machine
  use NoahmpIOVarType
  use NoahmpFatalMod,     only : NoahmpIO_abort
  use CalMonDayMod,       only : cal_mon_day
  use NoahmpUrbanShimMod, only : KARMAN, CP, piconst
  use module_sf_urban,    only : urban, urban_param_init, urban_var_init,   &
                                 KIND_URBAN_REAL, ICATE,                    &
                                 TREEOPTION, groption, TTscheme,            &
                                 TS_SCHEME_DATA, ERF_NBS_NDIAG,             &
                                 RTREE_TBL, LAI_TREE_TBL, LAI_VEG_TBL,      &
                                 ERF_NBS_QT, ERF_NBS_QVG,                   &
                                 distributed_aerodynamics_option,           &
                                 R_TBL, RW_TBL, SVF_TBL,                    &
                                 EPSR_TBL, EPSB_TBL, EPSG_TBL,              &
                                 Z0C_TBL, ZDC_TBL,                          &
                                 URBAN_Z0C_SCALE, URBAN_Z0HC_SCALE

  implicit none

  private
  public :: NoahmpUrbanInit, NoahmpUrbanDriverMain, &
            compute_sfclayrev_chs_chs2, sfclayrev_psih

  ! Compile-time assertion that module_sf_urban.F90 really was built with the
  ! default-real promotion flags the build systems apply to it (see the header
  ! of that file). If it was not, every argument below would be passed at the
  ! wrong kind; the division below is then 1/0 and the build fails loudly.
  integer, parameter :: ERF_URBAN_KIND_ASSERT = 1 / merge(1, 0, KIND_URBAN_REAL == kind_noahmp)

  ! Stefan-Boltzmann constant [W m-2 K-4]; matches the BEP/BEM epilogue in the
  ! WRF driver, which uses 5.67e-08 rather than module_model_constants' STBOLT.
  real(kind=kind_noahmp), parameter :: SIGMA_SB = 5.67e-08_kind_noahmp

  ! Floor on the exchange coefficients handed to urban(); WRF applies the same
  ! 1.0e-2 floor before the call (TS = TA + FLXTH/CHS divides by it).
  real(kind=kind_noahmp), parameter :: CHS_FLOOR = 1.0e-2_kind_noahmp
  real(kind=kind_noahmp), parameter :: GRAV_URB  = 9.81_kind_noahmp

  ! urban_param_init OPENs URBPARM.TBL and fills module-level SAVEd *_TBL arrays
  ! in module_sf_urban, so it must run exactly once per process -- but InitMain()
  ! runs once per box (ERF_NOAHMP_Init.cpp). Latch it, and cache the layer
  ! thicknesses it returns so every later box still gets its DZR/DZB/DZG filled.
  ! urban_var_init is deliberately NOT latched: it is a per-tile initialiser.
  logical,                             save :: urban_param_init_done = .false.
  real(kind=kind_noahmp), allocatable, save :: DZR_CACHE(:), DZB_CACHE(:), DZG_CACHE(:)

contains

!==============================================================================
! Initialisation: URBPARM.TBL (once per process) + per-tile urban state.
!==============================================================================

  subroutine NoahmpUrbanInit(NoahmpIO)

    implicit none

    type(NoahmpIO_type), intent(inout) :: NoahmpIO

    integer :: NSOIL, ITS, ITE, JTS, JTE, KMS, KME
    integer :: I, J

    ! urban_var_init has no OPTIONAL dummies, so every BEP/BEM and every
    ! scoped-out argument still has to be supplied. Those arrays are allocated
    ! in NoahmpIOVarType only under SF_URBAN_PHYSICS 2/3, and NoahmpIO's
    ! urban_map_* members are never assigned at this commit, so we hand
    ! urban_var_init unit extents plus matching scratch: nothing inside it
    ! touches them when sf_urban_physics == 1.
    ! Each scratch argument gets its *own* slice -- passing one array to two
    ! INTENT(INOUT) dummies would be an argument-association violation even
    ! where the writes are unreachable. The trailing dimension is the slot, so
    ! every slice below is contiguous.
    integer, parameter :: NMAP     = 1    ! stand-in for every urban_map_* extent
    integer, parameter :: NSCR_MAP = 27   ! BEP-shaped slots  (i, 1:NMAP,  j)
    integer, parameter :: NSCR_2D  = 4    ! plain 2-D slots   (i,          j)
    integer, parameter :: NSCR_K   = 14   ! BEP column slots  (i, kms:kme, j)

    real(kind=kind_noahmp), allocatable :: SMAP(:,:,:,:)
    real(kind=kind_noahmp), allocatable :: S2D (:,:,:)
    real(kind=kind_noahmp), allocatable :: SK  (:,:,:,:)

    if ( NoahmpIO%SF_URBAN_PHYSICS /= 1 ) return

    NSOIL = NoahmpIO%NSOIL
    ITS   = NoahmpIO%its ; ITE = NoahmpIO%ite
    JTS   = NoahmpIO%jts ; JTE = NoahmpIO%jte
    KMS   = NoahmpIO%kms ; KME = NoahmpIO%kme

    ! ------------------------------------------------------------------
    ! Guard 1: SLUCM hard-codes four roof/wall/road layers.
    ! urban_param_init forces num_roof/wall/road_layers = num_soil_layers and
    ! urban_var_init writes TRL_URB3D(I,1..4,J) / TGRL_URB3D / TVGL_URB3D /
    ! SMR_URB3D literally, so anything but NSOIL == 4 is out of bounds.
    ! ------------------------------------------------------------------
    if ( NSOIL /= 4 ) then
       write(*,*) 'FATAL: SF_URBAN_PHYSICS = 1 (SLUCM) requires NSOIL = 4, got NSOIL = ', NSOIL
       write(*,*) '       urban_var_init hard-codes four roof/wall/road layers.'
       call NoahmpIO_abort()
    endif

    ! ------------------------------------------------------------------
    ! Guard 2: only URBPARM.TBL is shipped, not the 11-category LCZ table.
    ! ------------------------------------------------------------------
    if ( NoahmpIO%USE_WUDAPT_LCZ /= 0 ) then
       write(*,*) 'FATAL: use_wudapt_lcz /= 0 requires URBPARM_LCZ.TBL, which ERF does not ship.'
       call NoahmpIO_abort()
    endif

    if ( NoahmpIO%urban_z0c_scale <= 0.0_kind_noahmp .or. &
         NoahmpIO%urban_z0hc_scale <= 0.0_kind_noahmp ) then
       write(*,*) 'FATAL: urban_z0c_scale and urban_z0hc_scale must be > 0.'
       call NoahmpIO_abort()
    endif
    URBAN_Z0C_SCALE  = NoahmpIO%urban_z0c_scale
    URBAN_Z0HC_SCALE = NoahmpIO%urban_z0hc_scale

    ! ------------------------------------------------------------------
    ! Once per process: read URBPARM.TBL, then cache DZR/DZB/DZG.
    ! ------------------------------------------------------------------
    if ( .not. urban_param_init_done ) then
       allocate(DZR_CACHE(NSOIL), DZB_CACHE(NSOIL), DZG_CACHE(NSOIL))
       DZR_CACHE = 0.0 ; DZB_CACHE = 0.0 ; DZG_CACHE = 0.0
       call urban_param_init(DZR_CACHE, DZB_CACHE, DZG_CACHE, NSOIL,       &
                             NoahmpIO%SF_URBAN_PHYSICS,                    &
                             NoahmpIO%USE_WUDAPT_LCZ,                      &
                             .false.)   ! slucm_distributed_drag: not exposed
       urban_param_init_done = .true.

       ! ---------------------------------------------------------------
       ! Guard 3: the option set this port supports. TREEOPTION and GROPTION
       ! are each 0 or 1 (the NbS state is carried in NoahmpIO, see the module
       ! header). TREEOPTION == 1 is supported only with the multi-layer
       ! surface-temperature scheme (TS_SCHEME = 1, the shipped default): the
       ! upstream force-restore path for trees is marked unfinished ("to be
       ! fixed", 2026-01-21) and never updates the vegetated-ground state. The
       ! distributed-drag path needs lf_urb2d_s / z0_urb2d, which are not carried.
       ! ---------------------------------------------------------------
       if ( TREEOPTION /= 0 .and. TREEOPTION /= 1 ) then
          write(*,*) 'FATAL: URBPARM.TBL TREEOPTION must be 0 or 1, got ', TREEOPTION
          call NoahmpIO_abort()
       endif
       if ( groption /= 0 .and. groption /= 1 ) then
          write(*,*) 'FATAL: URBPARM.TBL GROPTION must be 0 or 1, got ', groption
          call NoahmpIO_abort()
       endif
       if ( TREEOPTION == 1 .and. TS_SCHEME_DATA /= 1 ) then
          write(*,*) 'FATAL: TREEOPTION = 1 requires TS_SCHEME = 1 in URBPARM.TBL, got ', TS_SCHEME_DATA
          call NoahmpIO_abort()
       endif
       if ( TREEOPTION == 1 .and. TTscheme /= 0 .and. TTscheme /= 1 ) then
          write(*,*) 'FATAL: URBPARM.TBL TTscheme must be 0 or 1, got ', TTscheme
          call NoahmpIO_abort()
       endif
       ! urban() divides by RTREE and by RTREE*LAI_TREE in the tree shortwave and
       ! longwave terms, and TRANSP/STOMATAL by LAI_VEG/LAI_TREE, before any of
       ! its later zero guards, so a zero entry gives 0/0 on that urban type.
       if ( TREEOPTION == 1 ) then
          ! written as .not.(x > 0) so a NaN entry is rejected too
          if ( .not. ( all(RTREE_TBL(1:ICATE) > 0.0) .and. all(LAI_TREE_TBL(1:ICATE) > 0.0) .and. &
                       all(LAI_VEG_TBL(1:ICATE) > 0.0) ) ) then
             write(*,*) 'FATAL: TREEOPTION = 1 needs finite RTREE, LAI_TREE, LAI_VEG > 0 for every'
             write(*,*) '       urban category in URBPARM.TBL; got RTREE = ', RTREE_TBL(1:ICATE)
             write(*,*) '       LAI_TREE = ', LAI_TREE_TBL(1:ICATE), ' LAI_VEG = ', LAI_VEG_TBL(1:ICATE)
             call NoahmpIO_abort()
          endif
       endif
       if ( distributed_aerodynamics_option ) then
          write(*,*) 'FATAL: slucm_distributed_drag is on, which this port does not support.'
          call NoahmpIO_abort()
       endif
    endif

    NoahmpIO%DZR(1:NSOIL) = DZR_CACHE(1:NSOIL)
    NoahmpIO%DZB(1:NSOIL) = DZB_CACHE(1:NSOIL)
    NoahmpIO%DZG(1:NSOIL) = DZG_CACHE(1:NSOIL)

    ! ------------------------------------------------------------------
    ! Per tile (NOT latched): derive UTYPE_URB2D from IVGTYP, apply the
    ! FRC_URB2D / morphology fallbacks and seed TR/TB/TG/TC + the layer
    ! temperatures. Latching this would leave every box after the first with
    ! uninitialised urban state.
    ! ------------------------------------------------------------------
    allocate(SMAP(ITS:ITE, 1:NMAP,  JTS:JTE, NSCR_MAP)) ; SMAP = 0.0
    allocate(S2D (ITS:ITE,          JTS:JTE, NSCR_2D )) ; S2D  = 0.0
    allocate(SK  (ITS:ITE, KMS:KME, JTS:JTE, NSCR_K  )) ; SK   = 0.0

    call urban_var_init(NoahmpIO%ISURBAN_TABLE,                                             & ! in
                        NoahmpIO%TSK, NoahmpIO%TSLB, NoahmpIO%TMN, NoahmpIO%IVGTYP,         & ! in
                        ITS, ITE, JTS, JTE, KMS, KME, NSOIL,                                & ! in
                        NoahmpIO%LCZ_1_TABLE,  NoahmpIO%LCZ_2_TABLE,  NoahmpIO%LCZ_3_TABLE, &
                        NoahmpIO%LCZ_4_TABLE,  NoahmpIO%LCZ_5_TABLE,  NoahmpIO%LCZ_6_TABLE, &
                        NoahmpIO%LCZ_7_TABLE,  NoahmpIO%LCZ_8_TABLE,  NoahmpIO%LCZ_9_TABLE, &
                        NoahmpIO%LCZ_10_TABLE, NoahmpIO%LCZ_11_TABLE,                       &
                        NoahmpIO%restart_flag, NoahmpIO%SF_URBAN_PHYSICS,                   & ! in
                        NoahmpIO%xxxr_urb2d, NoahmpIO%xxxb_urb2d,                           & ! inout
                        NoahmpIO%xxxg_urb2d, NoahmpIO%xxxc_urb2d,                           &
                        NoahmpIO%tr_urb2d, NoahmpIO%tb_urb2d, NoahmpIO%tg_urb2d,            &
                        NoahmpIO%tc_urb2d, NoahmpIO%qc_urb2d,                               &
                        NoahmpIO%trl_urb3d, NoahmpIO%tbl_urb3d, NoahmpIO%tgl_urb3d,         &
                        NoahmpIO%sh_urb2d, NoahmpIO%lh_urb2d,                               &
                        NoahmpIO%g_urb2d,  NoahmpIO%rn_urb2d,                               &
                        NoahmpIO%ts_urb2d,                                                  &
                        NMAP, NMAP, NMAP, NMAP, NMAP, NMAP, NMAP, NMAP, NMAP, NMAP, NMAP,   & ! num_urban_ndm + urban_map_*
                        NMAP,                                                               & ! num_urban_hi
                        SMAP(:,:,:, 1), SMAP(:,:,:, 2), SMAP(:,:,:, 3), SMAP(:,:,:, 4),     & ! trb/tw1/tw2/tgb_urb4d
                        SMAP(:,:,:, 5), SMAP(:,:,:, 6),                                     & ! tlev/qlev_urb3d
                        SMAP(:,:,:, 7), SMAP(:,:,:, 8),                                     & ! tw1lev/tw2lev_urb3d
                        SMAP(:,:,:, 9), SMAP(:,:,:,10),                                     & ! tglev/tflev_urb3d
                        NoahmpIO%sf_ac_urb3d, NoahmpIO%lf_ac_urb3d, NoahmpIO%cm_ac_urb3d,   &
                        NoahmpIO%sfvent_urb3d, NoahmpIO%lfvent_urb3d,                       &
                        SMAP(:,:,:,11), SMAP(:,:,:,12),                                     & ! sfwin1/sfwin2_urb3d
                        SMAP(:,:,:,13), SMAP(:,:,:,14), SMAP(:,:,:,15), SMAP(:,:,:,16),     & ! sfw1/sfw2/sfr/sfg_urb3d
                        S2D(:,:,1),     SMAP(:,:,:,17),                                     & ! ep_pv_urb3d, t_pv_urb3d
                        SMAP(:,:,:,18), SMAP(:,:,:,19), S2D(:,:,2), S2D(:,:,3),             & ! trv/qr_urb4d, qgr/tgr_urb3d
                        SMAP(:,:,:,20), S2D(:,:,4),     SMAP(:,:,:,21),                     & ! drain_urb4d, draingr, sfrv
                        SMAP(:,:,:,22), SMAP(:,:,:,23), SMAP(:,:,:,24),                     & ! lfrv/dgr/dg_urb3d
                        SMAP(:,:,:,25), SMAP(:,:,:,26),                                     & ! lfr/lfg_urb3d
                        NoahmpIO%SMOIS,                                                     &
                        NoahmpIO%lp_urb2d, SMAP(:,:,:,27), NoahmpIO%lb_urb2d,               & ! lp/hi/lb_urb2d
                        NoahmpIO%hgt_urb2d, NoahmpIO%mh_urb2d, NoahmpIO%stdh_urb2d,         &
                        NoahmpIO%lf_urb2d,                                                  &
                        NoahmpIO%cmcr_urb2d, NoahmpIO%tgr_urb2d,                            &
                        NoahmpIO%tgrl_urb3d, NoahmpIO%smr_urb3d,                            &
                        NoahmpIO%drelr_urb2d, NoahmpIO%drelb_urb2d, NoahmpIO%drelg_urb2d,   &
                        NoahmpIO%flxhumr_urb2d, NoahmpIO%flxhumb_urb2d,                     &
                        NoahmpIO%flxhumg_urb2d,                                             &
                        NoahmpIO%tvg_urb2d, NoahmpIO%xxxvg_urb2d,                           & ! in-canyon NbS state
                        NoahmpIO%tvgl_urb3d, NoahmpIO%smg_urb3d, NoahmpIO%tt_urb2d,         &
                        NoahmpIO%cmcg_urb2d, NoahmpIO%flxhumvg_urb2d,                       &
                        NoahmpIO%flxhumt_urb2d,                                             &
                        SK(:,:,:, 1), SK(:,:,:, 2), SK(:,:,:, 3), SK(:,:,:, 4),             & ! a_u/a_v/a_t/a_q_bep
                        SK(:,:,:, 5), SK(:,:,:, 6), SK(:,:,:, 7),                           & ! a_e/b_u/b_v_bep
                        SK(:,:,:, 8), SK(:,:,:, 9), SK(:,:,:,10), SK(:,:,:,11),             & ! b_t/b_q/b_e/dlg_bep
                        SK(:,:,:,12), SK(:,:,:,13), SK(:,:,:,14),                           & ! dl_u/sf/vl_bep
                        NoahmpIO%frc_urb2d, NoahmpIO%utype_urb2d, NoahmpIO%USE_WUDAPT_LCZ)

    deallocate(SMAP, S2D, SK)

    ! urban_var_init seeds the in-canyon NbS state on a cold start whatever
    ! TREEOPTION is. With trees off, put it back to the sentinel so outputs and
    ! restart files show it as absent rather than as a frozen cold-start value.
    if ( TREEOPTION /= 1 ) then
       NoahmpIO%tvg_urb2d      = undefined_real_neg
       NoahmpIO%tt_urb2d       = undefined_real_neg
       NoahmpIO%xxxvg_urb2d    = undefined_real_neg
       NoahmpIO%cmcg_urb2d     = undefined_real_neg
       NoahmpIO%flxhumvg_urb2d = undefined_real_neg
       NoahmpIO%flxhumt_urb2d  = undefined_real_neg
       NoahmpIO%tvgl_urb3d     = undefined_real_neg
       NoahmpIO%smg_urb3d      = undefined_real_neg
    else
       ! urban_var_init seeds the tree/vegetated-ground state on every cell,
       ! rural ones included. Cells urban() never visits keep the sentinel, so
       ! the plotted tree and vegetated-ground temperatures are absent off the
       ! urban tile rather than frozen at the cold-start skin temperature.
       do J = JTS, JTE
          do I = ITS, ITE
             if ( is_urban_vegtype(NoahmpIO, I, J) .and. &
                  NoahmpIO%frc_urb2d(I,J) > 0.0_kind_noahmp ) cycle
             NoahmpIO%tvg_urb2d(I,J)      = undefined_real_neg
             NoahmpIO%tt_urb2d(I,J)       = undefined_real_neg
             NoahmpIO%xxxvg_urb2d(I,J)    = undefined_real_neg
             NoahmpIO%cmcg_urb2d(I,J)     = undefined_real_neg
             NoahmpIO%flxhumvg_urb2d(I,J) = undefined_real_neg
             NoahmpIO%flxhumt_urb2d(I,J)  = undefined_real_neg
             NoahmpIO%tvgl_urb3d(I,:,J)   = undefined_real_neg
             NoahmpIO%smg_urb3d(I,:,J)    = undefined_real_neg
          enddo
       enddo
    endif

    ! urban_var_init sets QC_URB2D = 0.01 outside its own `IF (.not.restart)`
    ! guard, so on restart it would clobber the restored canyon humidity.
    ! ERF has no urban restart I/O yet (a named Phase-2 deliverable), so this is
    ! a no-op today; keep the note with the call site.
    ! (dev/plan-slucm-coupling.md risk 7.9)

    ! Lift the exchange coefficients off their sentinel so they are defined
    ! even if something reads them before the first NoahmpUrbanDriverMain call
    ! (which recomputes all three from CHXY/CHV2XY/CHB2XY every step).
    do J = JTS, JTE
       do I = ITS, ITE
          if ( NoahmpIO%chs (I,J) < CHS_FLOOR ) NoahmpIO%chs (I,J) = CHS_FLOOR
          if ( NoahmpIO%chs2(I,J) < CHS_FLOOR ) NoahmpIO%chs2(I,J) = CHS_FLOOR
          if ( NoahmpIO%cqs2(I,J) < CHS_FLOOR ) NoahmpIO%cqs2(I,J) = CHS_FLOOR
       enddo
    enddo

  end subroutine NoahmpUrbanInit

!==============================================================================
! Per-timestep urban tile.  Call AFTER the Noah-MP rural column loop: every
! blend below reads the rural value it overwrites.
!==============================================================================

  subroutine NoahmpUrbanDriverMain(NoahmpIO)

    implicit none

    type(NoahmpIO_type), intent(inout) :: NoahmpIO

    integer :: I, J, K, IB
    integer :: ITS, ITE, JTS, JTE, KTS, NSOIL, NUMRAD
    integer :: UTYPE_URB, JMONTH, JDAY

    ! --- rural-tile snapshot (blend inputs that are also blend targets) ------
    real(kind=kind_noahmp), allocatable :: HFX_RURAL(:,:), QFX_RURAL(:,:), LH_RURAL(:,:)
    real(kind=kind_noahmp), allocatable :: GRDFLX_RURAL(:,:), ALB_RURAL(:,:)
    real(kind=kind_noahmp), allocatable :: EMISS_RURAL(:,:), TSK_RURAL(:,:)
    real(kind=kind_noahmp), allocatable :: TAU_EW_RURAL(:,:), TAU_NS_RURAL(:,:)
    real(kind=kind_noahmp), allocatable :: ZNT_RURAL(:,:)

    ! --- inputs to urban() --------------------------------------------------
    real(kind=kind_noahmp) :: TA_URB, QA_URB, UA_URB, U1_URB, V1_URB
    real(kind=kind_noahmp) :: SSG_URB, SSGD_URB, SSGQ_URB, LLG_URB
    real(kind=kind_noahmp) :: RAIN_URB, RHOO_URB, ZA_URB, DELT_URB
    real(kind=kind_noahmp) :: XLAT_URB, COSZ_URB, OMG_URB, ZNT_URB
    real(kind=kind_noahmp) :: CHS_URB, CHS2_URB, ZO_CHECK
    logical                :: LSOLAR_URB

    ! --- prognostic urban state (column copies) -----------------------------
    real(kind=kind_noahmp) :: TR_URB, TB_URB, TG_URB, TC_URB, QC_URB, UC_URB
    real(kind=kind_noahmp) :: XXXR_URB, XXXB_URB, XXXG_URB, XXXC_URB
    real(kind=kind_noahmp) :: CMR_URB, CHR_URB, CMC_URB, CHC_URB, CMGR_URB, CHGR_URB
    real(kind=kind_noahmp) :: CMCR_URB, TGR_URB
    real(kind=kind_noahmp) :: DRELR_URB, DRELB_URB, DRELG_URB
    real(kind=kind_noahmp) :: FLXHUMR_URB, FLXHUMB_URB, FLXHUMG_URB
    real(kind=kind_noahmp), allocatable :: TRL_URB(:), TBL_URB(:), TGL_URB(:)
    real(kind=kind_noahmp), allocatable :: TGRL_URB(:), SMR_URB(:)

    ! --- in-canyon NbS state (TREEOPTION == 1; placeholders otherwise) -------
    real(kind=kind_noahmp) :: TVG_URB, TT_URB, XXXVG_URB, CMCG_URB
    real(kind=kind_noahmp) :: FLXHUMVG_URB, FLXHUMT_URB
    real(kind=kind_noahmp) :: NBS_DIAG(ERF_NBS_NDIAG)
    real(kind=kind_noahmp) :: LF_URB_S, Z0_URB, VEGFRAC
    real(kind=kind_noahmp), allocatable :: TVGL_URB(:), SMG_URB(:)

    ! --- NUDAPT morphology --------------------------------------------------
    real(kind=kind_noahmp) :: MH_URB, STDH_URB, LP_URB, HGT_URB, FRC_URB, LB_URB
    real(kind=kind_noahmp) :: LF_URB(4)

    ! --- outputs of urban() -------------------------------------------------
    real(kind=kind_noahmp) :: TS_URB, QS_URB, SH_URB, LH_URB, LH_KINEMATIC_URB
    real(kind=kind_noahmp) :: SW_URB, ALB_URB, LW_URB, G_URB, RN_URB
    real(kind=kind_noahmp) :: PSIM_URB, PSIH_URB, GZ1OZ0_URB
    real(kind=kind_noahmp) :: U10_URB, V10_URB, TH2_URB, Q2_URB, UST_URB

    ! --- blend workspace ----------------------------------------------------
    real(kind=kind_noahmp) :: FRC, EMISS_URB, EMISS_BLEND
    real(kind=kind_noahmp) :: RL_UP_URB, RL_UP_RURAL, RL_UP_TOT
    real(kind=kind_noahmp) :: TAU_EW_URB, TAU_NS_URB, ALB_BLEND
    real(kind=kind_noahmp) :: Z0_URB_EFF, ZDC_URB, Z_EFF_U, UST_PREV, SH_PREV
    real(kind=kind_noahmp) :: Z0_RUR, CD_RUR, CD_URB, CD_EFF, ZNT_EFF

    if ( NoahmpIO%SF_URBAN_PHYSICS /= 1 ) return

    ITS    = NoahmpIO%its ; ITE = NoahmpIO%ite
    JTS    = NoahmpIO%jts ; JTE = NoahmpIO%jte
    KTS    = NoahmpIO%kts
    NSOIL  = NoahmpIO%NSOIL
    NUMRAD = NoahmpIO%numrad

    ! ------------------------------------------------------------------
    ! Calendar / solar geometry.
    !
    ! JULIAN, YR and DECLIN are coupled scalars staged by the host every
    ! timestep (ERF_NOAHMP_Advance.cpp). SLUCM's whole shadow model keys off
    ! them, so refuse to run on the -9999 sentinel rather than silently casting
    ! shadows for 2000-01-01 (which is what this code would have done before the
    ! calendar was wired -- see dev/plan-slucm-coupling.md section 6, Phase 0).
    ! ------------------------------------------------------------------
    if ( NoahmpIO%JULIAN == undefined_real .or. NoahmpIO%YR == undefined_int .or. &
         NoahmpIO%DECLIN == undefined_real ) then
       write(*,*) 'FATAL: SF_URBAN_PHYSICS = 1 (SLUCM) requires a staged calendar; got'
       write(*,*) '       YR = ', NoahmpIO%YR, ' JULIAN = ', NoahmpIO%JULIAN, &
                  ' DECLIN = ', NoahmpIO%DECLIN
       write(*,*) '       The host must set NoahmpIO YR/JULIAN/DECLIN before DriverMain().'
       call NoahmpIO_abort()
    endif

    ! GMT and JULDAY stay Fortran-side; derive them from the staged JULIAN so
    ! they cannot drift from it (both are WRF-facing diagnostics only).
    NoahmpIO%JULDAY = int(NoahmpIO%JULIAN)
    NoahmpIO%GMT    = (NoahmpIO%JULIAN - real(int(NoahmpIO%JULIAN), kind_noahmp)) * 24.0

    allocate(HFX_RURAL   (ITS:ITE, JTS:JTE), QFX_RURAL   (ITS:ITE, JTS:JTE))
    allocate(LH_RURAL    (ITS:ITE, JTS:JTE), GRDFLX_RURAL(ITS:ITE, JTS:JTE))
    allocate(ALB_RURAL   (ITS:ITE, JTS:JTE), EMISS_RURAL (ITS:ITE, JTS:JTE))
    allocate(TSK_RURAL   (ITS:ITE, JTS:JTE))
    allocate(TAU_EW_RURAL(ITS:ITE, JTS:JTE), TAU_NS_RURAL(ITS:ITE, JTS:JTE))
    allocate(ZNT_RURAL   (ITS:ITE, JTS:JTE))

    allocate(TRL_URB(NSOIL), TBL_URB(NSOIL), TGL_URB(NSOIL))
    allocate(TGRL_URB(NSOIL), SMR_URB(NSOIL))
    allocate(TVGL_URB(NSOIL), SMG_URB(NSOIL))

    ! ------------------------------------------------------------------
    ! Rural snapshot. TAU_EW/TAU_NS and EMISS are ERF additions to the WRF
    ! block: EMISS and TSK feed the radiative-TSK inversion *and* are blend
    ! targets, and the stress blend needs the pre-blend rural stress.
    ! ------------------------------------------------------------------
    do J = JTS, JTE
       do I = ITS, ITE
          HFX_RURAL   (I,J) = NoahmpIO%HFX   (I,J)
          QFX_RURAL   (I,J) = NoahmpIO%QFX   (I,J)
          LH_RURAL    (I,J) = NoahmpIO%LH    (I,J)
          GRDFLX_RURAL(I,J) = NoahmpIO%GRDFLX(I,J)
          ALB_RURAL   (I,J) = NoahmpIO%ALBEDO(I,J)
          EMISS_RURAL (I,J) = NoahmpIO%EMISS (I,J)
          TSK_RURAL   (I,J) = NoahmpIO%TSK   (I,J)
          TAU_EW_RURAL(I,J) = NoahmpIO%TAU_EW(I,J)
          TAU_NS_RURAL(I,J) = NoahmpIO%TAU_NS(I,J)
          ZNT_RURAL   (I,J) = NoahmpIO%ZNT   (I,J)
       enddo
    enddo

    !--------------------------------------
    ! URBAN CANOPY MODEL START
    !--------------------------------------

    JLOOP : do J = JTS, JTE
    ILOOP : do I = ITS, ITE

      if ( is_urban_vegtype(NoahmpIO, I, J) ) then

        ! Preserve an explicit zero urban fraction without calling urban() or
        ! touching the rural tile outputs.
        if ( NoahmpIO%frc_urb2d(I,J) <= 0.0_kind_noahmp ) cycle

        UTYPE_URB = NoahmpIO%utype_urb2d(I,J)          ! urban type (low/high density, industrial)

        TA_URB    = NoahmpIO%T_PHY(I,1,J)                                     ! [K]
        QA_URB    = NoahmpIO%QV_CURR(I,1,J) / (1.0 + NoahmpIO%QV_CURR(I,1,J)) ! [kg/kg]
        UA_URB    = sqrt(NoahmpIO%U_PHY(I,1,J)**2 + NoahmpIO%V_PHY(I,1,J)**2)
        U1_URB    = NoahmpIO%U_PHY(I,1,J)
        V1_URB    = NoahmpIO%V_PHY(I,1,J)
        if ( UA_URB < 1.0 ) UA_URB = 1.0                                      ! [m/s]
        SSG_URB   = NoahmpIO%SWDOWN(I,J)                                      ! [W/m2]
        SSGD_URB  = 0.8 * NoahmpIO%SWDOWN(I,J)                                ! [W/m2]
        SSGQ_URB  = SSG_URB - SSGD_URB                                        ! [W/m2]
        LLG_URB   = NoahmpIO%GLW(I,J)                                         ! [W/m2]
        RAIN_URB  = NoahmpIO%RAINBL(I,J) / NoahmpIO%DTBL * 3600.0             ! [mm/hr]
        RHOO_URB  = (NoahmpIO%P8W(I,KTS+1,J) + NoahmpIO%P8W(I,KTS,J)) * 0.5 / &
                    (287.04 * TA_URB * (1.0 + 0.61 * QA_URB))                 ! [kg/m3]
        ZA_URB    = 0.5 * NoahmpIO%DZ8W(I,1,J)                                ! [m]
        DELT_URB  = NoahmpIO%DTBL                                             ! [s]
        ! urban() wants latitude in DEGREES (it does FAI = XLAT*PI/180. at
        ! module_sf_urban.F90:1107 and documents "XLAT [deg]" at :224).
        ! NoahmpIO%XLAT is read straight out of the wrfinput XLAT variable
        ! (NoahmpReadLandMod.F90:185), which WRF stores in degrees, and ERF
        ! never writes it -- so no conversion is needed here.
        ! (dev/plan-slucm-coupling.md section 4 says "ERF holds radians"; that is
        ! wrong for both NoahmpIO%XLAT and ERF's own lat_m, which is filled in
        ! degrees at ERF_InitFromWRFInput.cpp:753 and converted to radians only
        ! at the point of use. Only the contract comment in NoahmpIO.H-mc says
        ! "radians", and it is stale.)
        XLAT_URB  = NoahmpIO%XLAT(I,J)                                        ! [deg]
        COSZ_URB  = NoahmpIO%COSZEN(I,J)

        ! Solar hour angle. Nothing upstream produces one: ERF_OrbCosZenith.H
        ! only exposes the declination (orbital_decl's `delta`, staged into
        ! NoahmpIO%DECLIN), and the `h` inside orbital_avg_cos_zenith is the
        ! half-day length, not an hour angle. So derive it here from the wired
        ! calendar and the column longitude:
        !
        !     OMG = 2*pi*frac(JULIAN) + lon_rad - pi                [rad]
        !
        ! frac(JULIAN) is the UTC fraction of the day, so
        ! OMG*12/pi = UTC_hour + lon_deg/15 - 12 = local solar time - 12, and
        ! urban()'s tloc = mod(int(OMG/PI*180./15.+12.+0.5),24)
        ! (module_sf_urban.F90:784) is therefore local solar time rounded to the
        ! nearest hour -- 12 at local solar noon, which is the identity the
        ! anthropogenic-heat and irrigation diurnal profiles are indexed on.
        ! XLONG comes from the wrfinput in degrees (NoahmpReadLandMod.F90:187).
        ! Normalised to (-pi, pi]; every use inside urban() is either periodic
        ! (SIN/COS at :1111-1112) or already wrapped (the mod above).
        OMG_URB   = 2.0 * piconst * (NoahmpIO%JULIAN - real(int(NoahmpIO%JULIAN), kind_noahmp)) &
                  + NoahmpIO%XLONG(I,J) * piconst / 180.0 - piconst
        OMG_URB   = modulo(OMG_URB + piconst, 2.0*piconst) - piconst
        NoahmpIO%HRANG(I,J) = OMG_URB                                         ! hour angle [rad]
        ZNT_URB   = NoahmpIO%ZNT(I,J)

        LSOLAR_URB = .false.

        TR_URB = NoahmpIO%tr_urb2d(I,J)
        TB_URB = NoahmpIO%tb_urb2d(I,J)
        TG_URB = NoahmpIO%tg_urb2d(I,J)
        TC_URB = NoahmpIO%tc_urb2d(I,J)
        QC_URB = NoahmpIO%qc_urb2d(I,J)
        UC_URB = NoahmpIO%uc_urb2d(I,J)

        TGR_URB     = NoahmpIO%tgr_urb2d(I,J)
        CMCR_URB    = NoahmpIO%cmcr_urb2d(I,J)
        FLXHUMR_URB = NoahmpIO%flxhumr_urb2d(I,J)
        FLXHUMB_URB = NoahmpIO%flxhumb_urb2d(I,J)
        FLXHUMG_URB = NoahmpIO%flxhumg_urb2d(I,J)
        DRELR_URB   = NoahmpIO%drelr_urb2d(I,J)
        DRELB_URB   = NoahmpIO%drelb_urb2d(I,J)
        DRELG_URB   = NoahmpIO%drelg_urb2d(I,J)

        do K = 1, NSOIL
          TRL_URB (K) = NoahmpIO%trl_urb3d (I,K,J)
          TBL_URB (K) = NoahmpIO%tbl_urb3d (I,K,J)
          TGL_URB (K) = NoahmpIO%tgl_urb3d (I,K,J)
          SMR_URB (K) = NoahmpIO%smr_urb3d (I,K,J)
          TGRL_URB(K) = NoahmpIO%tgrl_urb3d(I,K,J)
        enddo

        XXXR_URB = NoahmpIO%xxxr_urb2d(I,J)
        XXXB_URB = NoahmpIO%xxxb_urb2d(I,J)
        XXXG_URB = NoahmpIO%xxxg_urb2d(I,J)
        XXXC_URB = NoahmpIO%xxxc_urb2d(I,J)

        ! In-canyon vegetation/tree state. With TREEOPTION == 1 it is
        ! prognostic and comes from NoahmpIO. Otherwise urban() still copies it
        ! into its *P prologue, so it must be *defined*: hand it the same
        ! placeholders as before the promotion (nothing downstream reads the
        ! results, which are discarded below), keeping TREEOPTION == 0 runs
        ! bit-identical.
        if ( TREEOPTION == 1 ) then
           TVG_URB      = NoahmpIO%tvg_urb2d     (I,J)
           TT_URB       = NoahmpIO%tt_urb2d      (I,J)
           XXXVG_URB    = NoahmpIO%xxxvg_urb2d   (I,J)
           CMCG_URB     = NoahmpIO%cmcg_urb2d    (I,J)
           FLXHUMVG_URB = NoahmpIO%flxhumvg_urb2d(I,J)
           FLXHUMT_URB  = NoahmpIO%flxhumt_urb2d (I,J)
           do K = 1, NSOIL
             TVGL_URB(K) = NoahmpIO%tvgl_urb3d(I,K,J)
             SMG_URB (K) = NoahmpIO%smg_urb3d (I,K,J)
           enddo
        else
           TVG_URB      = TG_URB
           TT_URB       = TC_URB
           XXXVG_URB    = XXXG_URB
           CMCG_URB     = 0.0
           FLXHUMVG_URB = 0.0
           FLXHUMT_URB  = 0.0
           do K = 1, NSOIL
             TVGL_URB(K) = TGL_URB(K)
             SMG_URB (K) = SMR_URB(K)
           enddo
        endif
        LF_URB_S = 0.0   ! distributed aerodynamics only
        Z0_URB   = 0.0   ! distributed aerodynamics only
        VEGFRAC  = NoahmpIO%VEGFRA(I,J) / 100.0

        ! Exchange coefficients. WRF's surface layer (SFCLAYREV, IZ0TLND=0) supplies
        ! CHS and CQS2 (= CHS2) to urban() from the thermal roughness formulation
        ! (ZL = 0.01 m, XKA = 2.4e-5 m2/s) with Jimenez et al. (2012) / Cheng &
        ! Brutsaert (2005) stability corrections. Using rural Noah-MP
        ! CHXY/CHV2XY/CHB2XY instead under-predicts CHS/CHS2 over rough urban tiles
        ! and inflates TH2_URB2D sensitivity by ~2.5-3x.
        !
        ! Approximation: ERF does not run WRF's standalone SFCLAYREV before Noah-MP,
        ! so ZOL is estimated from the previous urban step's friction velocity and
        ! sensible heat flux (lagged, dry-buoyancy-only estimate). Both fields are
        ! checkpointed in NoahmpWriteRestartMod/NoahmpReadRestartMod; on cold start
        ! or legacy checkpoints without them, we fall back to neutral initialisation.
        if ( UTYPE_URB >= 1 .and. UTYPE_URB <= ICATE ) then
           Z0_URB_EFF = max(Z0C_TBL(UTYPE_URB) * URBAN_Z0C_SCALE, 1.0e-3_kind_noahmp)
           ZDC_URB    = ZDC_TBL(UTYPE_URB)
        else
           Z0_URB_EFF = max(ZNT_URB, 0.1_kind_noahmp)
           ZDC_URB    = 0.0_kind_noahmp
        endif
        if ( ieee_is_finite(NoahmpIO%ust_urb2d(I,J)) .and. &
             NoahmpIO%ust_urb2d(I,J) > 0.0_kind_noahmp .and. &
             NoahmpIO%ust_urb2d(I,J) < 1.0e4_kind_noahmp ) then
           UST_PREV = NoahmpIO%ust_urb2d(I,J)
           if ( ieee_is_finite(NoahmpIO%sh_urb2d(I,J)) .and. &
                NoahmpIO%sh_urb2d(I,J) > -9990.0_kind_noahmp .and. &
                abs(NoahmpIO%sh_urb2d(I,J)) < 1.0e5_kind_noahmp ) then
              SH_PREV = NoahmpIO%sh_urb2d(I,J)
           else
              SH_PREV = 0.0_kind_noahmp
           endif
        else
           Z_EFF_U  = max(ZA_URB - ZDC_URB, Z0_URB_EFF + 0.1_kind_noahmp)
           UST_PREV = max(KARMAN * UA_URB / log(Z_EFF_U / Z0_URB_EFF), 0.1_kind_noahmp)
           SH_PREV  = 0.0_kind_noahmp
        endif
        call compute_sfclayrev_chs_chs2(ZA_URB, TA_URB, RHOO_URB, UST_PREV, SH_PREV, &
                                        CHS_URB, CHS2_URB)
        NoahmpIO%chs (I,J) = CHS_URB
        NoahmpIO%cqs2(I,J) = CHS2_URB
        NoahmpIO%chs2(I,J) = CHS2_URB     ! WRF passes CQS2 into CHS2

        CMR_URB  = NoahmpIO%cmr_sfcdif (I,J)
        CHR_URB  = NoahmpIO%chr_sfcdif (I,J)
        CMGR_URB = NoahmpIO%cmgr_sfcdif(I,J)
        CHGR_URB = NoahmpIO%chgr_sfcdif(I,J)
        CMC_URB  = NoahmpIO%cmc_sfcdif (I,J)
        CHC_URB  = NoahmpIO%chc_sfcdif (I,J)

        ! NUDAPT for SLUCM (absent here: urban_var_init zeroed these)
        MH_URB   = NoahmpIO%mh_urb2d  (I,J)
        STDH_URB = NoahmpIO%stdh_urb2d(I,J)
        LP_URB   = NoahmpIO%lp_urb2d  (I,J)
        HGT_URB  = NoahmpIO%hgt_urb2d (I,J)
        LF_URB   = 0.0
        do K = 1, 4
          LF_URB(K) = NoahmpIO%lf_urb2d(I,K,J)
        enddo
        FRC_URB  = NoahmpIO%frc_urb2d(I,J)
        LB_URB   = NoahmpIO%lb_urb2d (I,J)
        ! The WRF driver hard-codes a debug point here (IF (I.EQ.73.AND.J.EQ.125)
        ! CHECK = 1), which turns on urban()'s roughness/SVF diagnostics for one
        ! arbitrary grid index. Deleted.
        ZO_CHECK = 0

        call cal_mon_day(int(NoahmpIO%JULIAN), NoahmpIO%YR, JMONTH, JDAY)

        call urban(LSOLAR_URB,                                                            & ! I
              NSOIL, NSOIL, NSOIL,                                                        & ! C  num_roof/wall/road_layers
              NoahmpIO%DZR, NoahmpIO%DZB, NoahmpIO%DZG,                                   & ! C
              UTYPE_URB, TA_URB, QA_URB, UA_URB, U1_URB, V1_URB, SSG_URB,                 & ! I
              SSGD_URB, SSGQ_URB, LLG_URB, RAIN_URB, RHOO_URB,                            & ! I
              ZA_URB, NoahmpIO%DECLIN, COSZ_URB, OMG_URB,                                 & ! I
              XLAT_URB, DELT_URB, ZNT_URB,                                                & ! I
              CHS_URB, CHS2_URB,                                                          & ! I
              TR_URB, TB_URB, TG_URB, TC_URB, QC_URB, UC_URB,                             & ! H
              TRL_URB, TBL_URB, TGL_URB,                                                  & ! H
              XXXR_URB, XXXB_URB, XXXG_URB, XXXC_URB,                                     & ! H
              TS_URB, QS_URB, SH_URB, LH_URB, LH_KINEMATIC_URB,                           & ! O
              SW_URB, ALB_URB, LW_URB, G_URB, RN_URB, PSIM_URB, PSIH_URB,                 & ! O
              GZ1OZ0_URB,                                                                 & ! O
              CMR_URB, CHR_URB, CMC_URB, CHC_URB,                                         & ! I/O
              U10_URB, V10_URB, TH2_URB, Q2_URB,                                          & ! O
              UST_URB, MH_URB, STDH_URB, LF_URB, LP_URB,                                  & ! O
              HGT_URB, FRC_URB, LB_URB, ZO_CHECK, CMCR_URB, TGR_URB,                      & ! H
              TGRL_URB, SMR_URB, CMGR_URB, CHGR_URB, JMONTH,                              & ! H
              DRELR_URB, DRELB_URB,                                                       & ! H
              DRELG_URB, FLXHUMR_URB, FLXHUMB_URB, FLXHUMG_URB,                           &
              TVG_URB, TT_URB, XXXVG_URB, TVGL_URB, SMG_URB, CMCG_URB,                    &
              FLXHUMVG_URB, FLXHUMT_URB,                                                  &
              LF_URB_S, Z0_URB, VEGFRAC, NBS_DIAG)

        FRC = NoahmpIO%frc_urb2d(I,J)

        ! WRF-comparable diagnostic: TS_URB is a *flux* temperature,
        ! TA + FLXTH/CHS, not a radiative one. Keep it as-is here and derive the
        ! radiative TSK separately below.
        NoahmpIO%ts_urb2d(I,J) = TS_URB

        !----------------------------------------------------------------
        ! Blends carried over verbatim from the WRF SLUCM branch.
        !----------------------------------------------------------------
        NoahmpIO%HFX   (I,J) = FRC * SH_URB           + (1.0 - FRC) * HFX_RURAL   (I,J)  ! [W/m2]
        NoahmpIO%QFX   (I,J) = FRC * LH_KINEMATIC_URB + (1.0 - FRC) * QFX_RURAL   (I,J)  ! [kg/m2/s]
        NoahmpIO%LH    (I,J) = FRC * LH_URB           + (1.0 - FRC) * LH_RURAL    (I,J)  ! [W/m2]
        NoahmpIO%GRDFLX(I,J) = FRC * (G_URB*(-1.0))   + (1.0 - FRC) * GRDFLX_RURAL(I,J)  ! sign flip: positive downward
        NoahmpIO%QSFC  (I,J) = FRC * QS_URB           + (1.0 - FRC) * NoahmpIO%QSFC(I,J)
        NoahmpIO%UST   (I,J) = FRC * UST_URB          + (1.0 - FRC) * NoahmpIO%UST (I,J) ! [m/s], diagnostic in ERF

        !----------------------------------------------------------------
        ! ERF fix 1 -- momentum. UST is not a coupled field in ERF; SurfaceLayer
        ! reads tau13/tau23 from the LSM and back-derives u* = sqrt(|tau|).
        ! urban() returns UST = sqrt(FLXUV) with FLXUV = (R*CDR + RW*CDC)*UA^2,
        ! i.e. a kinematic stress; multiply by RHOO and project on the wind
        ! direction, using Noah-MP's sign convention (TAU_EW = -rho*Cm*|U|*u,
        ! src/SurfaceEnergyFluxBareGroundMod.F90:200).
        !----------------------------------------------------------------
        TAU_EW_URB = -RHOO_URB * UST_URB * UST_URB * (U1_URB / UA_URB)
        TAU_NS_URB = -RHOO_URB * UST_URB * UST_URB * (V1_URB / UA_URB)
        NoahmpIO%TAU_EW(I,J) = FRC * TAU_EW_URB + (1.0 - FRC) * TAU_EW_RURAL(I,J)
        NoahmpIO%TAU_NS(I,J) = FRC * TAU_NS_URB + (1.0 - FRC) * TAU_NS_RURAL(I,J)

        !----------------------------------------------------------------
        ! ERF fix 1b -- aerodynamic roughness length (Mason 1988 blending-height
        ! area-weighted neutral drag coefficient at ZA_URB, accounting for ZDC).
        ! urban() returns ZNT_URB = Z0C (already scaled by URBAN_Z0C_SCALE);
        ! updating ZNT/Z0 exports the urban roughness change into ERF's z0 field
        ! instead of leaving the rural natural-substitute value (0.14 m).
        !----------------------------------------------------------------
        if ( UTYPE_URB >= 1 .and. UTYPE_URB <= ICATE .and. &
             FRC > 0.0_kind_noahmp .and. ZNT_URB > 0.0_kind_noahmp ) then
           Z0_RUR  = min(max(ZNT_RURAL(I,J), 1.0e-4_kind_noahmp), 0.5_kind_noahmp * ZA_URB)
           Z_EFF_U = max(ZA_URB - ZDC_TBL(UTYPE_URB), ZNT_URB + 0.1_kind_noahmp)
           CD_RUR  = (KARMAN / log(ZA_URB / Z0_RUR))**2
           CD_URB  = (KARMAN / log(Z_EFF_U / ZNT_URB))**2
           CD_EFF  = FRC * CD_URB + (1.0_kind_noahmp - FRC) * CD_RUR
           ZNT_EFF = min(ZA_URB * exp(-KARMAN / sqrt(CD_EFF)), 0.5_kind_noahmp * ZA_URB)
           NoahmpIO%ZNT(I,J) = ZNT_EFF
           NoahmpIO%Z0 (I,J) = ZNT_EFF
        endif

        !----------------------------------------------------------------
        ! ERF fix 2 -- albedo. RRTMGP consumes the four banded albedos
        ! (dir/dif x vis/nir); NoahmpIO%ALBEDO is only ERF's diagnostic
        ! o_albedo. SLUCM's ALB_URB is broadband, so it is applied to all four
        ! bands; urban() zeroes ALB at night (ABS(SSG) <= 1e-4), so hold the
        ! rural albedo whenever there is no incoming shortwave.
        !----------------------------------------------------------------
        if ( NoahmpIO%SWDOWN(I,J) > 0.0 ) then
           ALB_BLEND = FRC * ALB_URB + (1.0 - FRC) * ALB_RURAL(I,J)
           NoahmpIO%ALBEDO(I,J) = ALB_BLEND
           do IB = 1, NUMRAD
              NoahmpIO%ALBSFCDIRXY(I,IB,J) = FRC * ALB_URB + &
                                             (1.0 - FRC) * NoahmpIO%ALBSFCDIRXY(I,IB,J)
              NoahmpIO%ALBSFCDIFXY(I,IB,J) = FRC * ALB_URB + &
                                             (1.0 - FRC) * NoahmpIO%ALBSFCDIFXY(I,IB,J)
           enddo
        else
           NoahmpIO%ALBEDO(I,J) = ALB_RURAL(I,J)
           ! banded albedos left at their rural values
        endif

        !----------------------------------------------------------------
        ! ERF fix 3 -- emissivity and a radiative TSK. Ported from the BEP/BEM
        ! epilogue of the WRF driver (lines 793-798 there), which WRF applies
        ! only for sf_urban_physics 2/3. LW_URB is the *total* upward longwave
        ! (emission plus reflection, including canyon trapping), so
        ! rl_up_urb = -LW_URB in the epilogue's sign convention.
        !
        ! EMISS_URB is the first-order canyon effective emissivity seen from
        ! above: roof over its plan fraction R, plus over the street fraction RW
        ! the road weighted by the sky view factor and the walls by (1 - SVF).
        ! Multiple reflections (which push the effective value toward 1) are not
        ! included, so this is a slight underestimate. The table values are the
        ! ones urban() itself used, because NUDAPT morphology is not supplied.
        !----------------------------------------------------------------
        if ( UTYPE_URB >= 1 .and. UTYPE_URB <= ICATE .and. FRC > 0.0 ) then
           EMISS_URB = R_TBL(UTYPE_URB) * EPSR_TBL(UTYPE_URB) +                 &
                       RW_TBL(UTYPE_URB) * ( SVF_TBL(UTYPE_URB) * EPSG_TBL(UTYPE_URB) + &
                                             (1.0 - SVF_TBL(UTYPE_URB)) * EPSB_TBL(UTYPE_URB) )
           EMISS_URB = min(max(EMISS_URB, 0.01_kind_noahmp), 1.0_kind_noahmp)

           RL_UP_URB   = -LW_URB
           RL_UP_RURAL = -EMISS_RURAL(I,J) * SIGMA_SB * (TSK_RURAL(I,J)**4) &
                         - (1.0 - EMISS_RURAL(I,J)) * LLG_URB
           RL_UP_TOT   = (1.0 - FRC) * RL_UP_RURAL + FRC * RL_UP_URB
           EMISS_BLEND = (1.0 - FRC) * EMISS_RURAL(I,J) + FRC * EMISS_URB
           EMISS_BLEND = min(max(EMISS_BLEND, 0.01_kind_noahmp), 1.0_kind_noahmp)

           NoahmpIO%EMISS(I,J) = EMISS_BLEND
           NoahmpIO%TSK  (I,J) = ( max(0.0_kind_noahmp,                                &
                                       (-RL_UP_TOT - (1.0 - EMISS_BLEND) * LLG_URB)    &
                                       / EMISS_BLEND / SIGMA_SB) )**0.25
        else
           ! No urban fraction, or an urban type outside the shipped table
           ! (URBPARM.TBL has 3 categories; LCZ vegtypes would ask for up to
           ! 11): leave the rural radiative surface untouched.
           NoahmpIO%EMISS(I,J) = EMISS_RURAL(I,J)
           NoahmpIO%TSK  (I,J) = TSK_RURAL (I,J)
        endif

        !----------------------------------------------------------------
        ! Renew urban state variables
        !----------------------------------------------------------------
        NoahmpIO%tr_urb2d(I,J) = TR_URB
        NoahmpIO%tb_urb2d(I,J) = TB_URB
        NoahmpIO%tg_urb2d(I,J) = TG_URB
        NoahmpIO%tc_urb2d(I,J) = TC_URB
        NoahmpIO%qc_urb2d(I,J) = QC_URB
        NoahmpIO%uc_urb2d(I,J) = UC_URB

        NoahmpIO%tgr_urb2d    (I,J) = TGR_URB
        NoahmpIO%cmcr_urb2d   (I,J) = CMCR_URB
        NoahmpIO%flxhumr_urb2d(I,J) = FLXHUMR_URB
        NoahmpIO%flxhumb_urb2d(I,J) = FLXHUMB_URB
        NoahmpIO%flxhumg_urb2d(I,J) = FLXHUMG_URB
        NoahmpIO%drelr_urb2d  (I,J) = DRELR_URB
        NoahmpIO%drelb_urb2d  (I,J) = DRELB_URB
        NoahmpIO%drelg_urb2d  (I,J) = DRELG_URB

        do K = 1, NSOIL
          NoahmpIO%trl_urb3d (I,K,J) = TRL_URB (K)
          NoahmpIO%tbl_urb3d (I,K,J) = TBL_URB (K)
          NoahmpIO%tgl_urb3d (I,K,J) = TGL_URB (K)
          NoahmpIO%smr_urb3d (I,K,J) = SMR_URB (K)
          NoahmpIO%tgrl_urb3d(I,K,J) = TGRL_URB(K)
        enddo

        if ( TREEOPTION == 1 ) then
           NoahmpIO%tvg_urb2d     (I,J) = TVG_URB
           NoahmpIO%tt_urb2d      (I,J) = TT_URB
           NoahmpIO%xxxvg_urb2d   (I,J) = XXXVG_URB
           NoahmpIO%cmcg_urb2d    (I,J) = CMCG_URB
           NoahmpIO%flxhumvg_urb2d(I,J) = FLXHUMVG_URB
           NoahmpIO%flxhumt_urb2d (I,J) = FLXHUMT_URB
           do K = 1, NSOIL
             NoahmpIO%tvgl_urb3d(I,K,J) = TVGL_URB(K)
             NoahmpIO%smg_urb3d (I,K,J) = SMG_URB (K)
           enddo
           ! Tree transpiration and vegetated-ground evapotranspiration as
           ! mass fluxes per unit urban-tile plan area: the tree and ground
           ! terms of urban()'s FLXHUM aggregation times air density, the same
           ! conversion urban() applies for LH_KINEMATIC (so they sum, with the
           ! roof/wall/road terms, to the tile's QFX contribution).
           NoahmpIO%et_tree_urb2d(I,J) = RHOO_URB * NBS_DIAG(ERF_NBS_QT)
           NoahmpIO%et_vg_urb2d  (I,J) = RHOO_URB * NBS_DIAG(ERF_NBS_QVG)
        endif

        NoahmpIO%xxxr_urb2d(I,J) = XXXR_URB
        NoahmpIO%xxxb_urb2d(I,J) = XXXB_URB
        NoahmpIO%xxxg_urb2d(I,J) = XXXG_URB
        NoahmpIO%xxxc_urb2d(I,J) = XXXC_URB

        NoahmpIO%sh_urb2d    (I,J) = SH_URB
        NoahmpIO%lh_urb2d    (I,J) = LH_URB
        NoahmpIO%g_urb2d     (I,J) = G_URB
        NoahmpIO%rn_urb2d    (I,J) = RN_URB
        NoahmpIO%psim_urb2d  (I,J) = PSIM_URB
        NoahmpIO%psih_urb2d  (I,J) = PSIH_URB
        NoahmpIO%GZ1OZ0_urb2d(I,J) = GZ1OZ0_URB
        NoahmpIO%u10_urb2d   (I,J) = U10_URB
        NoahmpIO%v10_urb2d   (I,J) = V10_URB
        NoahmpIO%th2_urb2d   (I,J) = TH2_URB
        NoahmpIO%q2_urb2d    (I,J) = Q2_URB
        NoahmpIO%ust_urb2d   (I,J) = UST_URB
        NoahmpIO%AKMS_URB2D  (I,J) = KARMAN * NoahmpIO%ust_urb2d(I,J) / &
                                     (NoahmpIO%GZ1OZ0_urb2d(I,J) - NoahmpIO%psim_urb2d(I,J))

        NoahmpIO%cmr_sfcdif (I,J) = CMR_URB
        NoahmpIO%chr_sfcdif (I,J) = CHR_URB
        NoahmpIO%cmgr_sfcdif(I,J) = CMGR_URB
        NoahmpIO%chgr_sfcdif(I,J) = CHGR_URB
        NoahmpIO%cmc_sfcdif (I,J) = CMC_URB
        NoahmpIO%chc_sfcdif (I,J) = CHC_URB

      endif   ! urban land use type block

    enddo ILOOP
    enddo JLOOP

    !--------------------------------------
    ! URBAN CANOPY MODEL END
    !--------------------------------------

    deallocate(HFX_RURAL, QFX_RURAL, LH_RURAL, GRDFLX_RURAL)
    deallocate(ALB_RURAL, EMISS_RURAL, TSK_RURAL, TAU_EW_RURAL, TAU_NS_RURAL, ZNT_RURAL)
    deallocate(TRL_URB, TBL_URB, TGL_URB, TGRL_URB, SMR_URB, TVGL_URB, SMG_URB)

  end subroutine NoahmpUrbanDriverMain

!==============================================================================
! WRF SFCLAYREV (IZ0TLND = 0, WRF v4.5.1/v4.5.2 module_sf_sfclayrev.F,
! Jimenez et al. 2012) exchange coefficients CHS and CHS2 (= CQS2) for SLUCM's
! diagnostic TS/TH2 calculation. Note that ZOL is supplied from lagged
! sensible-heat-only urban state (UST_IN, SH_IN) rather than WRF's iterative
! bulk-Richardson solver.
!==============================================================================

  ! The vegetation types the urban driver hands to urban(): the MODIS urban
  ! class and the eleven WUDAPT LCZ classes (frc_urb2d > 0 is tested apart).
  pure logical function is_urban_vegtype(NoahmpIO, I, J)
    type(NoahmpIO_type), intent(in) :: NoahmpIO
    integer,             intent(in) :: I, J
    is_urban_vegtype = ( NoahmpIO%IVGTYP(I,J) == NoahmpIO%ISURBAN_TABLE .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_1_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_2_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_3_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_4_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_5_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_6_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_7_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_8_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_9_TABLE   .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_10_TABLE  .or. &
                         NoahmpIO%IVGTYP(I,J) == NoahmpIO%LCZ_11_TABLE )
  end function is_urban_vegtype

  pure subroutine compute_sfclayrev_chs_chs2(ZA, TA, RHOO, UST_IN, SH_IN, CHS_OUT, CHS2_OUT)

    implicit none

    real(kind=kind_noahmp), intent(in)  :: ZA, TA, RHOO, UST_IN, SH_IN
    real(kind=kind_noahmp), intent(out) :: CHS_OUT, CHS2_OUT

    real(kind=kind_noahmp), parameter :: ZL  = 0.01_kind_noahmp
    real(kind=kind_noahmp), parameter :: XKA = 2.4e-5_kind_noahmp

    real(kind=kind_noahmp) :: UST_EFF, WTH, ZOL, ZOL2, ZOL_ZL
    real(kind=kind_noahmp) :: PQ, PQ2, DENOMQ, DENOMQ2

    UST_EFF = max(UST_IN, 1.0e-4_kind_noahmp)
    WTH     = SH_IN / (RHOO * CP)
    ZOL     = -KARMAN * GRAV_URB * ZA * WTH / (TA * UST_EFF**3)
    ZOL     = min(max(ZOL, -10.0_kind_noahmp), 2.0_kind_noahmp)
    ZOL2    = min(max(ZOL * (2.0_kind_noahmp / max(ZA, 2.0_kind_noahmp)), -10.0_kind_noahmp), 2.0_kind_noahmp)
    ZOL_ZL  = min(max(ZOL * (ZL / max(ZA, ZL)), -10.0_kind_noahmp), 2.0_kind_noahmp)

    ! WRF module_sf_sfclayrev.F (IZ0TLND=0 over land, Carlson & Boland 1978 +
    ! Jimenez et al. 2012): subtract the lower reference height ZL = 0.01 m.
    PQ  = sfclayrev_psih(ZOL)  - sfclayrev_psih(ZOL_ZL)
    PQ2 = sfclayrev_psih(ZOL2) - sfclayrev_psih(ZOL_ZL)

    DENOMQ  = max(log(KARMAN * UST_EFF * ZA / XKA + ZA / ZL) - PQ, 0.1_kind_noahmp)
    DENOMQ2 = max(log(KARMAN * UST_EFF * 2.0_kind_noahmp / XKA + 2.0_kind_noahmp / ZL) - PQ2, 0.1_kind_noahmp)

    CHS_OUT  = max(KARMAN * UST_EFF / DENOMQ,  CHS_FLOOR)
    CHS2_OUT = max(KARMAN * UST_EFF / DENOMQ2, CHS_FLOOR)

  end subroutine compute_sfclayrev_chs_chs2

  ! Exact analytic psih_unstable_full / psih_stable_full from WRF v4.5.1/v4.5.2
  ! phys/module_sf_sfclayrev.F (Cheng & Brutsaert 2005 for stable z > 0;
  ! Jimenez et al. 2012 Paulson/convective blend for unstable z < 0).
  pure function sfclayrev_psih(z) result(psih)

    implicit none

    real(kind=kind_noahmp), intent(in) :: z
    real(kind=kind_noahmp)             :: psih

    real(kind=kind_noahmp), parameter :: SQRT3 = 1.7320508075688772_kind_noahmp
    real(kind=kind_noahmp)            :: y, yc, psi_k, psi_c, z2

    if ( z < 0.0_kind_noahmp ) then
       y     = sqrt(1.0_kind_noahmp - 16.0_kind_noahmp * z)
       psi_k = 2.0_kind_noahmp * log(0.5_kind_noahmp * (1.0_kind_noahmp + y))
       yc    = (1.0_kind_noahmp - 34.0_kind_noahmp * z)**0.33_kind_noahmp
       psi_c = 1.5_kind_noahmp * log((yc*yc + yc + 1.0_kind_noahmp) / 3.0_kind_noahmp) &
             - SQRT3 * atan((2.0_kind_noahmp * yc + 1.0_kind_noahmp) / SQRT3)          &
             + piconst / SQRT3
       z2    = z * z
       psih  = (psi_k + z2 * psi_c) / (1.0_kind_noahmp + z2)
    else if ( z > 0.0_kind_noahmp ) then
       psih  = -5.3_kind_noahmp * log(z + (1.0_kind_noahmp + z**1.1_kind_noahmp)**(1.0_kind_noahmp / 1.1_kind_noahmp))
    else
       psih  = 0.0_kind_noahmp
    endif

  end function sfclayrev_psih

end module NoahmpUrbanDriverMainMod
