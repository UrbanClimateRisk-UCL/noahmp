module NoahmpWriteRestartMod

! Write the full NoahMP prognostic state to a NetCDF restart file for bit-exact
! ERF restart, using the collective per-block MPI-IO pattern of NoahmpWriteLandMod.
! State is serialized at working precision (NF90_DOUBLE when kind_noahmp==8, else
! NF90_REAL); ISNOWXY is NF90_INT (needed to interpret the negative-indexed
! snow-layer arrays). Companion reader: NoahmpReadRestartMod.
!
! When the SLUCM urban tile is active (SF_URBAN_PHYSICS == 1) the urban canopy
! prognostics are appended -- see dev/plan-slucm-coupling.md section 8.10. The
! whole urban block is gated on SF_URBAN_PHYSICS == 1, so a non-urban run's
! restart file is byte-for-byte what it was before urban restart I/O existed.

   use mpi
   use netcdf
   use Machine, only : kind_noahmp
   use NoahmpIOVarType
   use NoahmpFatalMod, only : check_nc, NoahmpIO_abort
   ! GROPTION is a URBPARM.TBL switch filled by urban_param_init, so it is
   ! defined by the time any restart is written (NoahmpUrbanInit runs during
   ! NoahmpInitMain). It gates the green-roof prognostics below; it is read only
   ! inside the SF_URBAN_PHYSICS == 1 branch, which is exactly when
   ! urban_param_init has run.
   use module_sf_urban, only : groption, TREEOPTION

   implicit none

   integer, save, private :: ncid

   ! varids -- soil
   integer, save, private :: id_tslb, id_smois, id_sh2o, id_smoiseq
   ! varids -- snowpack scalars
   integer, save, private :: id_snow, id_snowh, id_snowc, id_isnow, &
                             id_canwat, id_acsnom, id_acsnow
   ! varids -- snow layers (negative-indexed)
   integer, save, private :: id_tsno, id_zsnso, id_snice, id_snliq
   ! varids -- canopy / surface
   integer, save, private :: id_tv, id_tg, id_canice, id_canliq, id_eah, &
                             id_tah, id_cm, id_ch, id_fwet, id_qsfc, id_tsk, &
                             id_qsnow, id_qrain
   ! varids -- albedo history
   integer, save, private :: id_sneqvo, id_albold, id_tauss, id_albedo
   ! varids -- soil albedo (banded, carried across steps for night/SNICAR restart; #3446)
   integer, save, private :: id_albsoildir, id_albsoildif
   ! varids -- aquifer / groundwater
   integer, save, private :: id_zwt, id_wa, id_wt, id_smcwtd, id_deeprech, id_rech
   ! varids -- phenology
   integer, save, private :: id_lai, id_xsai
   ! varids -- accumulators / misc carried state
   integer, save, private :: id_sfcrunoff, id_udrunoff, id_smstav, id_smstot, &
                             id_emiss, id_grdflx
   ! varids -- optional carbon / lake
   integer, save, private :: id_lfmass, id_rtmass, id_stmass, id_wood, &
                             id_grain, id_gdd, id_wslake
   ! varids -- soil-cycle accumulators (carried across steps when SOIL_UPDATE_STEPS>1)
   integer, save, private :: id_acc_ssoil, id_acc_qinsur, id_acc_qseva, id_acc_dwater, &
                             id_acc_prcp, id_acc_ecan, id_acc_etran, id_acc_edir, &
                             id_acc_etrani, id_acc_glaflw
   ! varids -- optional-mode carried state (only defined when the mode is enabled)
   integer, save, private :: id_fastcp, id_stblcp, id_pgs, &                      ! carbon / crop
                             id_irnumsi, id_irnummi, id_irnumfi, &                ! irrigation counters
                             id_irwatsi, id_irwatmi, id_irwatfi, &                ! irrigation amounts
                             id_wsurf, id_fsat, &                                 ! wetland
                             id_snrds, id_bcphi, id_bcpho, id_ocphi, id_ocpho, &  ! SNICAR grain + carbon aerosol
                             id_dust1, id_dust2, id_dust3, id_dust4, id_dust5, &  ! SNICAR dust aerosol
                             id_snfr, id_mc_bcphi, id_mc_bcpho, id_mc_ocphi, &    ! SNICAR freeze rate +
                             id_mc_ocpho, id_mc_dust1, id_mc_dust2, &             ! mass concentrations
                             id_mc_dust3, id_mc_dust4, id_mc_dust5
   ! varids -- urban canopy (SLUCM, SF_URBAN_PHYSICS == 1). Defined only when
   ! the urban tile is on, so a non-urban run's restart file is byte-identical
   ! to what it was before urban restart I/O existed.
   ! Set per dev/plan-slucm-coupling.md section 8.10: everything urban() carries
   ! as INTENT(INOUT) with an unconditional `*P = *` prologue.
   integer, save, private :: id_tr_urb, id_tb_urb, id_tg_urb, id_tc_urb, &        ! facet/canyon temps + humidity
                             id_qc_urb, id_uc_urb, &
                             id_xxxr_urb, id_xxxb_urb, id_xxxg_urb, id_xxxc_urb, &! M-O stability params
                             id_trl_urb, id_tbl_urb, id_tgl_urb, &                ! thermal-storage memory
                             id_cmr_sfcdif, id_chr_sfcdif, &                      ! SFCDIF_URB iteration state
                             id_cmc_sfcdif, id_chc_sfcdif, &
                             id_flxhumr_urb, id_flxhumb_urb, id_flxhumg_urb, &    ! surface hydrology memory
                             id_drelr_urb, id_drelb_urb, id_drelg_urb, &
                             id_ust_urb, id_sh_urb, &                             ! lagged SFCLAYREV CHS/CHS2 inputs
                             id_cmcr_urb, id_tgr_urb, id_tgrl_urb, id_smr_urb, &  ! green roof (GROPTION == 1)
                             id_cmgr_sfcdif, id_chgr_sfcdif, &
                             id_tvg_urb, id_tt_urb, id_xxxvg_urb, id_cmcg_urb, &  ! in-canyon NbS (TREEOPTION == 1)
                             id_flxhumvg_urb, id_flxhumt_urb, id_tvgl_urb, id_smg_urb

contains

   subroutine NoahmpWriteRestart(NoahmpIO, dir, maxblocks)

      implicit none

      type(NoahmpIO_type), intent(inout) :: NoahmpIO
      character(len=*),    intent(in)    :: dir
      integer,             intent(in)    :: maxblocks

      integer :: ierr, start(2), count(2)
      integer :: nx, ny, nsoil_d, nsnow_d, nsnso_d, nrad_d
      integer :: rtype
      character(len=1)   :: lev_str
      character(len=512) :: filename
      logical :: ex
      logical :: do_urban, do_urban_gr, do_urban_nbs

      ! Match the NetCDF real type to the in-memory kind for a bit-exact round-trip.
      rtype = NF90_REAL
      if (kind_noahmp == 8) rtype = NF90_DOUBLE

      ! Urban tile (SLUCM). Gated so a non-urban run writes exactly the same file
      ! it wrote before urban restart I/O existed. The allocated() test guards
      ! against a NoahmpIO that never went through NoahmpIOVarInitDefault (unit
      ! test harnesses); NoahmpIOVarInitMod allocates the whole set under
      ! SF_URBAN_PHYSICS == 1.
      do_urban    = (NoahmpIO%SF_URBAN_PHYSICS == 1) .and. allocated(NoahmpIO%tr_urb2d)
      ! Green-roof prognostics exist only under GROPTION = 1; with GROPTION = 0
      ! urban() never touches them, so they stay at their sentinel and writing
      ! them would only bloat the file. Read groption only when the urban tile
      ! is on -- that is when urban_param_init has filled it.
      do_urban_gr = .false.
      if (do_urban) do_urban_gr = (groption == 1) .and. allocated(NoahmpIO%cmcr_urb2d)
      ! In-canyon trees and vegetated ground: same reasoning, under TREEOPTION = 1.
      do_urban_nbs = .false.
      if (do_urban) do_urban_nbs = (TREEOPTION == 1) .and. allocated(NoahmpIO%tvg_urb2d)

      if (NoahmpIO%blkid == 0) then
         write (lev_str, '(I1.1)') NoahmpIO%LEVEL

         inquire (file=trim(dir), exist=ex)
         if (.not. ex) then
            call execute_command_line("mkdir -p "//trim(dir), exitstat=ierr)
            if (ierr /= 0) then
               print *, "NoahmpWriteRestart: failed to create directory: ", trim(dir)
               call NoahmpIO_abort()
            end if
         end if

         filename = trim(dir)//"/Level_"//trim(lev_str)//".nc"
         call check_nc(nf90_create(trim(filename), IOR(NF90_CLOBBER, IOR(NF90_NETCDF4, NF90_MPIIO)), &
                       ncid, comm=NoahmpIO%comm, info=MPI_INFO_NULL), "create "//trim(filename))

         ! Dimensions
         call check_nc(nf90_def_dim(ncid, "NX",    NoahmpIO%xsglobal, nx),      "def_dim NX")
         call check_nc(nf90_def_dim(ncid, "NY",    NoahmpIO%ysglobal, ny),      "def_dim NY")
         call check_nc(nf90_def_dim(ncid, "NSOIL", NoahmpIO%NSOIL,    nsoil_d), "def_dim NSOIL")
         call check_nc(nf90_def_dim(ncid, "NSNOW", NoahmpIO%NSNOW,    nsnow_d), "def_dim NSNOW")
         call check_nc(nf90_def_dim(ncid, "NSNSO", NoahmpIO%NSNOW+NoahmpIO%NSOIL, nsnso_d), "def_dim NSNSO")
         call check_nc(nf90_def_dim(ncid, "NUMRAD", NoahmpIO%NUMRAD, nrad_d),      "def_dim NUMRAD")

         ! Layer counts as global attributes for the read-side assert.
         call check_nc(nf90_put_att(ncid, NF90_GLOBAL, "NSOIL", NoahmpIO%NSOIL), "put_att NSOIL")
         call check_nc(nf90_put_att(ncid, NF90_GLOBAL, "NSNOW", NoahmpIO%NSNOW), "put_att NSNOW")
         ! Which urban scheme produced this file. Written only when one is
         ! active, so a SF_URBAN_PHYSICS = 0 run's file keeps exactly the
         ! attribute set it had before urban restart I/O existed. The reader uses
         ! it to explain a missing urban set rather than to gate anything, and
         ! treats an absent attribute as 0.
         if (NoahmpIO%SF_URBAN_PHYSICS /= 0) &
            call check_nc(nf90_put_att(ncid, NF90_GLOBAL, "SF_URBAN_PHYSICS", NoahmpIO%SF_URBAN_PHYSICS), &
                          "put_att SF_URBAN_PHYSICS")

         ! --- soil (NX, NSOIL, NY)
         call check_nc(nf90_def_var(ncid, "TSLB",     rtype, (/nx, nsoil_d, ny/), id_tslb),  "def_var TSLB")
         call check_nc(nf90_def_var(ncid, "SMOIS",    rtype, (/nx, nsoil_d, ny/), id_smois), "def_var SMOIS")
         call check_nc(nf90_def_var(ncid, "SH2O",     rtype, (/nx, nsoil_d, ny/), id_sh2o),  "def_var SH2O")
         if (allocated(NoahmpIO%SMOISEQ)) &
            call check_nc(nf90_def_var(ncid, "SMOISEQ", rtype, (/nx, nsoil_d, ny/), id_smoiseq), "def_var SMOISEQ")

         ! --- snow layers (NX, NSNOW, NY) and snow+soil (NX, NSNSO, NY)
         ! soil albedo, banded (NX, NUMRAD, NY) -- carried state (#3446)
         call check_nc(nf90_def_var(ncid, "ALBSOILDIRXY", rtype, (/nx, nrad_d, ny/), id_albsoildir), "def_var ALBSOILDIRXY")
         call check_nc(nf90_def_var(ncid, "ALBSOILDIFXY", rtype, (/nx, nrad_d, ny/), id_albsoildif), "def_var ALBSOILDIFXY")
         call check_nc(nf90_def_var(ncid, "TSNOXY",  rtype, (/nx, nsnow_d, ny/), id_tsno),  "def_var TSNOXY")
         call check_nc(nf90_def_var(ncid, "SNICEXY", rtype, (/nx, nsnow_d, ny/), id_snice), "def_var SNICEXY")
         call check_nc(nf90_def_var(ncid, "SNLIQXY", rtype, (/nx, nsnow_d, ny/), id_snliq), "def_var SNLIQXY")
         call check_nc(nf90_def_var(ncid, "ZSNSOXY", rtype, (/nx, nsnso_d, ny/), id_zsnso), "def_var ZSNSOXY")

         ! --- snowpack scalars (NX, NY)
         call check_nc(nf90_def_var(ncid, "SNOW",    rtype,     (/nx, ny/), id_snow),   "def_var SNOW")
         call check_nc(nf90_def_var(ncid, "SNOWH",   rtype,     (/nx, ny/), id_snowh),  "def_var SNOWH")
         call check_nc(nf90_def_var(ncid, "SNOWC",   rtype,     (/nx, ny/), id_snowc),  "def_var SNOWC")
         call check_nc(nf90_def_var(ncid, "ISNOWXY", NF90_INT,  (/nx, ny/), id_isnow),  "def_var ISNOWXY")
         call check_nc(nf90_def_var(ncid, "CANWAT",  rtype,     (/nx, ny/), id_canwat), "def_var CANWAT")
         call check_nc(nf90_def_var(ncid, "ACSNOM",  rtype,     (/nx, ny/), id_acsnom), "def_var ACSNOM")
         call check_nc(nf90_def_var(ncid, "ACSNOW",  rtype,     (/nx, ny/), id_acsnow), "def_var ACSNOW")

         ! --- canopy / surface
         call check_nc(nf90_def_var(ncid, "TVXY",    rtype, (/nx, ny/), id_tv),     "def_var TVXY")
         call check_nc(nf90_def_var(ncid, "TGXY",    rtype, (/nx, ny/), id_tg),     "def_var TGXY")
         call check_nc(nf90_def_var(ncid, "CANICEXY",rtype, (/nx, ny/), id_canice), "def_var CANICEXY")
         call check_nc(nf90_def_var(ncid, "CANLIQXY",rtype, (/nx, ny/), id_canliq), "def_var CANLIQXY")
         call check_nc(nf90_def_var(ncid, "EAHXY",   rtype, (/nx, ny/), id_eah),    "def_var EAHXY")
         call check_nc(nf90_def_var(ncid, "TAHXY",   rtype, (/nx, ny/), id_tah),    "def_var TAHXY")
         call check_nc(nf90_def_var(ncid, "CMXY",    rtype, (/nx, ny/), id_cm),     "def_var CMXY")
         call check_nc(nf90_def_var(ncid, "CHXY",    rtype, (/nx, ny/), id_ch),     "def_var CHXY")
         call check_nc(nf90_def_var(ncid, "FWETXY",  rtype, (/nx, ny/), id_fwet),   "def_var FWETXY")
         call check_nc(nf90_def_var(ncid, "QSFC",    rtype, (/nx, ny/), id_qsfc),   "def_var QSFC")
         ! TSK, EMISS, WSLAKEXY use c_kind_noahmp == kind_noahmp, so rtype applies.
         call check_nc(nf90_def_var(ncid, "TSK",     rtype, (/nx, ny/), id_tsk),    "def_var TSK")
         call check_nc(nf90_def_var(ncid, "QSNOWXY", rtype, (/nx, ny/), id_qsnow),  "def_var QSNOWXY")
         call check_nc(nf90_def_var(ncid, "QRAINXY", rtype, (/nx, ny/), id_qrain),  "def_var QRAINXY")

         ! --- albedo history
         call check_nc(nf90_def_var(ncid, "SNEQVOXY",rtype, (/nx, ny/), id_sneqvo), "def_var SNEQVOXY")
         call check_nc(nf90_def_var(ncid, "ALBOLDXY",rtype, (/nx, ny/), id_albold), "def_var ALBOLDXY")
         call check_nc(nf90_def_var(ncid, "TAUSSXY", rtype, (/nx, ny/), id_tauss),  "def_var TAUSSXY")
         call check_nc(nf90_def_var(ncid, "ALBEDO",  rtype, (/nx, ny/), id_albedo), "def_var ALBEDO")

         ! --- aquifer / groundwater
         call check_nc(nf90_def_var(ncid, "ZWTXY",     rtype, (/nx, ny/), id_zwt),      "def_var ZWTXY")
         call check_nc(nf90_def_var(ncid, "WAXY",      rtype, (/nx, ny/), id_wa),       "def_var WAXY")
         call check_nc(nf90_def_var(ncid, "WTXY",      rtype, (/nx, ny/), id_wt),       "def_var WTXY")
         call check_nc(nf90_def_var(ncid, "SMCWTDXY",  rtype, (/nx, ny/), id_smcwtd),   "def_var SMCWTDXY")
         call check_nc(nf90_def_var(ncid, "DEEPRECHXY",rtype, (/nx, ny/), id_deeprech), "def_var DEEPRECHXY")
         call check_nc(nf90_def_var(ncid, "RECHXY",    rtype, (/nx, ny/), id_rech),     "def_var RECHXY")

         ! --- phenology
         call check_nc(nf90_def_var(ncid, "LAI",     rtype, (/nx, ny/), id_lai),  "def_var LAI")
         call check_nc(nf90_def_var(ncid, "XSAIXY",  rtype, (/nx, ny/), id_xsai), "def_var XSAIXY")

         ! --- accumulators / carried state
         call check_nc(nf90_def_var(ncid, "SFCRUNOFF",rtype, (/nx, ny/), id_sfcrunoff), "def_var SFCRUNOFF")
         call check_nc(nf90_def_var(ncid, "UDRUNOFF", rtype, (/nx, ny/), id_udrunoff),  "def_var UDRUNOFF")
         call check_nc(nf90_def_var(ncid, "SMSTAV",   rtype, (/nx, ny/), id_smstav),    "def_var SMSTAV")
         call check_nc(nf90_def_var(ncid, "SMSTOT",   rtype, (/nx, ny/), id_smstot),    "def_var SMSTOT")
         call check_nc(nf90_def_var(ncid, "EMISS",    rtype, (/nx, ny/), id_emiss),     "def_var EMISS")
         call check_nc(nf90_def_var(ncid, "GRDFLX",   rtype, (/nx, ny/), id_grdflx),    "def_var GRDFLX")

         ! --- soil-cycle accumulators (mid-cycle carry when SOIL_UPDATE_STEPS>1)
         call check_nc(nf90_def_var(ncid, "ACC_SSOILXY", rtype, (/nx, ny/), id_acc_ssoil),  "def_var ACC_SSOILXY")
         call check_nc(nf90_def_var(ncid, "ACC_QINSURXY",rtype, (/nx, ny/), id_acc_qinsur), "def_var ACC_QINSURXY")
         call check_nc(nf90_def_var(ncid, "ACC_QSEVAXY", rtype, (/nx, ny/), id_acc_qseva),  "def_var ACC_QSEVAXY")
         call check_nc(nf90_def_var(ncid, "ACC_DWATERXY",rtype, (/nx, ny/), id_acc_dwater), "def_var ACC_DWATERXY")
         call check_nc(nf90_def_var(ncid, "ACC_PRCPXY",  rtype, (/nx, ny/), id_acc_prcp),   "def_var ACC_PRCPXY")
         call check_nc(nf90_def_var(ncid, "ACC_ECANXY",  rtype, (/nx, ny/), id_acc_ecan),   "def_var ACC_ECANXY")
         call check_nc(nf90_def_var(ncid, "ACC_ETRANXY", rtype, (/nx, ny/), id_acc_etran),  "def_var ACC_ETRANXY")
         call check_nc(nf90_def_var(ncid, "ACC_EDIRXY",  rtype, (/nx, ny/), id_acc_edir),   "def_var ACC_EDIRXY")
         call check_nc(nf90_def_var(ncid, "ACC_ETRANIXY",rtype, (/nx, nsoil_d, ny/), id_acc_etrani), "def_var ACC_ETRANIXY")
         call check_nc(nf90_def_var(ncid, "ACC_GLAFLWXY",rtype, (/nx, ny/), id_acc_glaflw), "def_var ACC_GLAFLWXY")

         ! --- optional carbon / dveg (only if allocated)
         if (allocated(NoahmpIO%LFMASSXY)) &
            call check_nc(nf90_def_var(ncid, "LFMASSXY", rtype, (/nx, ny/), id_lfmass), "def_var LFMASSXY")
         if (allocated(NoahmpIO%RTMASSXY)) &
            call check_nc(nf90_def_var(ncid, "RTMASSXY", rtype, (/nx, ny/), id_rtmass), "def_var RTMASSXY")
         if (allocated(NoahmpIO%STMASSXY)) &
            call check_nc(nf90_def_var(ncid, "STMASSXY", rtype, (/nx, ny/), id_stmass), "def_var STMASSXY")
         if (allocated(NoahmpIO%WOODXY)) &
            call check_nc(nf90_def_var(ncid, "WOODXY",   rtype, (/nx, ny/), id_wood),   "def_var WOODXY")
         if (allocated(NoahmpIO%GRAINXY)) &
            call check_nc(nf90_def_var(ncid, "GRAINXY",  rtype, (/nx, ny/), id_grain),  "def_var GRAINXY")
         if (allocated(NoahmpIO%GDDXY)) &
            call check_nc(nf90_def_var(ncid, "GDDXY",    rtype, (/nx, ny/), id_gdd),    "def_var GDDXY")
         if (allocated(NoahmpIO%WSLAKEXY)) &
            call check_nc(nf90_def_var(ncid, "WSLAKEXY", rtype, (/nx, ny/), id_wslake), "def_var WSLAKEXY")

         ! --- optional-mode carried state (defined only when the mode is enabled)
         ! carbon pools / crop stage
         if (allocated(NoahmpIO%FASTCPXY)) &
            call check_nc(nf90_def_var(ncid, "FASTCPXY", rtype,    (/nx, ny/), id_fastcp), "def_var FASTCPXY")
         if (allocated(NoahmpIO%STBLCPXY)) &
            call check_nc(nf90_def_var(ncid, "STBLCPXY", rtype,    (/nx, ny/), id_stblcp), "def_var STBLCPXY")
         if (allocated(NoahmpIO%PGSXY)) &
            call check_nc(nf90_def_var(ncid, "PGSXY",    NF90_INT, (/nx, ny/), id_pgs),    "def_var PGSXY")
         ! irrigation: event counters (int) + water amounts to apply
         if (allocated(NoahmpIO%IRNUMSI)) &
            call check_nc(nf90_def_var(ncid, "IRNUMSI",  NF90_INT, (/nx, ny/), id_irnumsi), "def_var IRNUMSI")
         if (allocated(NoahmpIO%IRNUMMI)) &
            call check_nc(nf90_def_var(ncid, "IRNUMMI",  NF90_INT, (/nx, ny/), id_irnummi), "def_var IRNUMMI")
         if (allocated(NoahmpIO%IRNUMFI)) &
            call check_nc(nf90_def_var(ncid, "IRNUMFI",  NF90_INT, (/nx, ny/), id_irnumfi), "def_var IRNUMFI")
         if (allocated(NoahmpIO%IRWATSI)) &
            call check_nc(nf90_def_var(ncid, "IRWATSI",  rtype,    (/nx, ny/), id_irwatsi), "def_var IRWATSI")
         if (allocated(NoahmpIO%IRWATMI)) &
            call check_nc(nf90_def_var(ncid, "IRWATMI",  rtype,    (/nx, ny/), id_irwatmi), "def_var IRWATMI")
         if (allocated(NoahmpIO%IRWATFI)) &
            call check_nc(nf90_def_var(ncid, "IRWATFI",  rtype,    (/nx, ny/), id_irwatfi), "def_var IRWATFI")
         ! wetland: storage + saturated fraction
         if (allocated(NoahmpIO%WSURFXY)) &
            call check_nc(nf90_def_var(ncid, "WSURFXY",  rtype,    (/nx, ny/), id_wsurf), "def_var WSURFXY")
         if (allocated(NoahmpIO%FSATXY)) &
            call check_nc(nf90_def_var(ncid, "FSATXY",   rtype,    (/nx, ny/), id_fsat),  "def_var FSATXY")
         ! SNICAR: snow-layer grain radius + aerosol masses (NX, NSNOW, NY)
         if (allocated(NoahmpIO%SNRDSXY)) &
            call check_nc(nf90_def_var(ncid, "SNRDSXY",  rtype, (/nx, nsnow_d, ny/), id_snrds), "def_var SNRDSXY")
         if (allocated(NoahmpIO%BCPHIXY)) &
            call check_nc(nf90_def_var(ncid, "BCPHIXY",  rtype, (/nx, nsnow_d, ny/), id_bcphi), "def_var BCPHIXY")
         if (allocated(NoahmpIO%BCPHOXY)) &
            call check_nc(nf90_def_var(ncid, "BCPHOXY",  rtype, (/nx, nsnow_d, ny/), id_bcpho), "def_var BCPHOXY")
         if (allocated(NoahmpIO%OCPHIXY)) &
            call check_nc(nf90_def_var(ncid, "OCPHIXY",  rtype, (/nx, nsnow_d, ny/), id_ocphi), "def_var OCPHIXY")
         if (allocated(NoahmpIO%OCPHOXY)) &
            call check_nc(nf90_def_var(ncid, "OCPHOXY",  rtype, (/nx, nsnow_d, ny/), id_ocpho), "def_var OCPHOXY")
         if (allocated(NoahmpIO%DUST1XY)) &
            call check_nc(nf90_def_var(ncid, "DUST1XY",  rtype, (/nx, nsnow_d, ny/), id_dust1), "def_var DUST1XY")
         if (allocated(NoahmpIO%DUST2XY)) &
            call check_nc(nf90_def_var(ncid, "DUST2XY",  rtype, (/nx, nsnow_d, ny/), id_dust2), "def_var DUST2XY")
         if (allocated(NoahmpIO%DUST3XY)) &
            call check_nc(nf90_def_var(ncid, "DUST3XY",  rtype, (/nx, nsnow_d, ny/), id_dust3), "def_var DUST3XY")
         if (allocated(NoahmpIO%DUST4XY)) &
            call check_nc(nf90_def_var(ncid, "DUST4XY",  rtype, (/nx, nsnow_d, ny/), id_dust4), "def_var DUST4XY")
         if (allocated(NoahmpIO%DUST5XY)) &
            call check_nc(nf90_def_var(ncid, "DUST5XY",  rtype, (/nx, nsnow_d, ny/), id_dust5), "def_var DUST5XY")
         ! SNICAR: freeze rate + mass concentrations (recomputed each step from the
         ! above, but from cold-init values on the first post-restart step -- carry
         ! them so that step isn't wrong).
         if (allocated(NoahmpIO%SNFRXY)) &
            call check_nc(nf90_def_var(ncid, "SNFRXY", rtype, (/nx, nsnow_d, ny/), id_snfr), "def_var SNFRXY")
         if (allocated(NoahmpIO%MassConcBCPHIXY)) &
            call check_nc(nf90_def_var(ncid, "MassConcBCPHIXY", rtype, (/nx, nsnow_d, ny/), id_mc_bcphi), "def_var MassConcBCPHIXY")
         if (allocated(NoahmpIO%MassConcBCPHOXY)) &
            call check_nc(nf90_def_var(ncid, "MassConcBCPHOXY", rtype, (/nx, nsnow_d, ny/), id_mc_bcpho), "def_var MassConcBCPHOXY")
         if (allocated(NoahmpIO%MassConcOCPHIXY)) &
            call check_nc(nf90_def_var(ncid, "MassConcOCPHIXY", rtype, (/nx, nsnow_d, ny/), id_mc_ocphi), "def_var MassConcOCPHIXY")
         if (allocated(NoahmpIO%MassConcOCPHOXY)) &
            call check_nc(nf90_def_var(ncid, "MassConcOCPHOXY", rtype, (/nx, nsnow_d, ny/), id_mc_ocpho), "def_var MassConcOCPHOXY")
         if (allocated(NoahmpIO%MassConcDUST1XY)) &
            call check_nc(nf90_def_var(ncid, "MassConcDUST1XY", rtype, (/nx, nsnow_d, ny/), id_mc_dust1), "def_var MassConcDUST1XY")
         if (allocated(NoahmpIO%MassConcDUST2XY)) &
            call check_nc(nf90_def_var(ncid, "MassConcDUST2XY", rtype, (/nx, nsnow_d, ny/), id_mc_dust2), "def_var MassConcDUST2XY")
         if (allocated(NoahmpIO%MassConcDUST3XY)) &
            call check_nc(nf90_def_var(ncid, "MassConcDUST3XY", rtype, (/nx, nsnow_d, ny/), id_mc_dust3), "def_var MassConcDUST3XY")
         if (allocated(NoahmpIO%MassConcDUST4XY)) &
            call check_nc(nf90_def_var(ncid, "MassConcDUST4XY", rtype, (/nx, nsnow_d, ny/), id_mc_dust4), "def_var MassConcDUST4XY")
         if (allocated(NoahmpIO%MassConcDUST5XY)) &
            call check_nc(nf90_def_var(ncid, "MassConcDUST5XY", rtype, (/nx, nsnow_d, ny/), id_mc_dust5), "def_var MassConcDUST5XY")

         ! --- urban canopy (SLUCM, SF_URBAN_PHYSICS == 1) ------------------
         ! Without these a restarted run cold-starts the urban canopy from
         ! urban_var_init (facets seeded from TSK/TSLB) and diverges silently.
         if (do_urban) then
            ! Canyon/facet state: roof, wall, road, canyon-air temperature and
            ! canyon-air specific humidity.
            call check_nc(nf90_def_var(ncid, "TR_URB2D", rtype, (/nx, ny/), id_tr_urb), "def_var TR_URB2D")
            call check_nc(nf90_def_var(ncid, "TB_URB2D", rtype, (/nx, ny/), id_tb_urb), "def_var TB_URB2D")
            call check_nc(nf90_def_var(ncid, "TG_URB2D", rtype, (/nx, ny/), id_tg_urb), "def_var TG_URB2D")
            call check_nc(nf90_def_var(ncid, "TC_URB2D", rtype, (/nx, ny/), id_tc_urb), "def_var TC_URB2D")
            call check_nc(nf90_def_var(ncid, "QC_URB2D", rtype, (/nx, ny/), id_qc_urb), "def_var QC_URB2D")
            ! UC_URB2D is DIAGNOSTIC -- urban() recomputes it from UA before its
            ! first use. Written for plotfile/history continuity across the
            ! restart boundary only; it must not gate a bitwise comparison.
            call check_nc(nf90_def_var(ncid, "UC_URB2D", rtype, (/nx, ny/), id_uc_urb), "def_var UC_URB2D")

            ! Monin-Obukhov stability parameters carried between steps by the
            ! SFCDIF_URB iteration (roof, wall, road, canyon).
            call check_nc(nf90_def_var(ncid, "XXXR_URB2D", rtype, (/nx, ny/), id_xxxr_urb), "def_var XXXR_URB2D")
            call check_nc(nf90_def_var(ncid, "XXXB_URB2D", rtype, (/nx, ny/), id_xxxb_urb), "def_var XXXB_URB2D")
            call check_nc(nf90_def_var(ncid, "XXXG_URB2D", rtype, (/nx, ny/), id_xxxg_urb), "def_var XXXG_URB2D")
            call check_nc(nf90_def_var(ncid, "XXXC_URB2D", rtype, (/nx, ny/), id_xxxc_urb), "def_var XXXC_URB2D")

            ! Roof/wall/road layer temperatures -- the thermal-storage memory,
            ! i.e. the urban signal itself. NSOIL is forced to 4 for SLUCM
            ! (NoahmpUrbanInit aborts otherwise), so NSOIL == the hard-coded
            ! num_roof/wall/road_layers and the NSOIL dimension is exact.
            call check_nc(nf90_def_var(ncid, "TRL_URB3D", rtype, (/nx, nsoil_d, ny/), id_trl_urb), "def_var TRL_URB3D")
            call check_nc(nf90_def_var(ncid, "TBL_URB3D", rtype, (/nx, nsoil_d, ny/), id_tbl_urb), "def_var TBL_URB3D")
            call check_nc(nf90_def_var(ncid, "TGL_URB3D", rtype, (/nx, nsoil_d, ny/), id_tgl_urb), "def_var TGL_URB3D")

            ! SFCDIF_URB exchange-coefficient iteration state. Relaxed with
            ! WOLD = 0.15 against the previous step's value, so genuinely
            ! prognostic; cold-start resets them to 1.0e-4.
            call check_nc(nf90_def_var(ncid, "CMR_SFCDIF", rtype, (/nx, ny/), id_cmr_sfcdif), "def_var CMR_SFCDIF")
            call check_nc(nf90_def_var(ncid, "CHR_SFCDIF", rtype, (/nx, ny/), id_chr_sfcdif), "def_var CHR_SFCDIF")
            call check_nc(nf90_def_var(ncid, "CMC_SFCDIF", rtype, (/nx, ny/), id_cmc_sfcdif), "def_var CMC_SFCDIF")
            call check_nc(nf90_def_var(ncid, "CHC_SFCDIF", rtype, (/nx, ny/), id_chc_sfcdif), "def_var CHC_SFCDIF")

            ! Urban surface hydrology: previous-step evaporation and retained
            ! water depth per facet. Their `*P = *` prologue in urban() is
            ! unconditional, so they are prognostic at every option setting.
            call check_nc(nf90_def_var(ncid, "FLXHUMR_URB2D", rtype, (/nx, ny/), id_flxhumr_urb), "def_var FLXHUMR_URB2D")
            call check_nc(nf90_def_var(ncid, "FLXHUMB_URB2D", rtype, (/nx, ny/), id_flxhumb_urb), "def_var FLXHUMB_URB2D")
            call check_nc(nf90_def_var(ncid, "FLXHUMG_URB2D", rtype, (/nx, ny/), id_flxhumg_urb), "def_var FLXHUMG_URB2D")
            call check_nc(nf90_def_var(ncid, "DRELR_URB2D",   rtype, (/nx, ny/), id_drelr_urb),   "def_var DRELR_URB2D")
            call check_nc(nf90_def_var(ncid, "DRELB_URB2D",   rtype, (/nx, ny/), id_drelb_urb),   "def_var DRELB_URB2D")
            call check_nc(nf90_def_var(ncid, "DRELG_URB2D",   rtype, (/nx, ny/), id_drelg_urb),   "def_var DRELG_URB2D")
            ! Previous-step friction velocity and sensible heat flux carried into
            ! compute_sfclayrev_chs_chs2 for CHS/CHS2 and TS/TH2 diagnostics.
            call check_nc(nf90_def_var(ncid, "UST_URB2D",     rtype, (/nx, ny/), id_ust_urb),     "def_var UST_URB2D")
            call check_nc(nf90_def_var(ncid, "SH_URB2D",      rtype, (/nx, ny/), id_sh_urb),      "def_var SH_URB2D")
         end if

         ! --- urban green roof (GROPTION == 1 only) ------------------------
         if (do_urban_gr) then
            call check_nc(nf90_def_var(ncid, "CMCR_URB2D", rtype, (/nx, ny/),          id_cmcr_urb), "def_var CMCR_URB2D")
            call check_nc(nf90_def_var(ncid, "TGR_URB2D",  rtype, (/nx, ny/),          id_tgr_urb),  "def_var TGR_URB2D")
            call check_nc(nf90_def_var(ncid, "TGRL_URB3D", rtype, (/nx, nsoil_d, ny/), id_tgrl_urb), "def_var TGRL_URB3D")
            call check_nc(nf90_def_var(ncid, "SMR_URB3D",  rtype, (/nx, nsoil_d, ny/), id_smr_urb),  "def_var SMR_URB3D")
            ! green-roof SFCDIF_URB iteration state, the analogue of CMR/CHR_SFCDIF
            call check_nc(nf90_def_var(ncid, "CMGR_SFCDIF", rtype, (/nx, ny/),         id_cmgr_sfcdif), "def_var CMGR_SFCDIF")
            call check_nc(nf90_def_var(ncid, "CHGR_SFCDIF", rtype, (/nx, ny/),         id_chgr_sfcdif), "def_var CHGR_SFCDIF")
         end if

         ! --- urban in-canyon trees and vegetated ground (TREEOPTION == 1 only) --
         if (do_urban_nbs) then
            call check_nc(nf90_def_var(ncid, "TVG_URB2D",      rtype, (/nx, ny/),          id_tvg_urb),      "def_var TVG_URB2D")
            call check_nc(nf90_def_var(ncid, "TT_URB2D",       rtype, (/nx, ny/),          id_tt_urb),       "def_var TT_URB2D")
            call check_nc(nf90_def_var(ncid, "XXXVG_URB2D",    rtype, (/nx, ny/),          id_xxxvg_urb),    "def_var XXXVG_URB2D")
            call check_nc(nf90_def_var(ncid, "CMCG_URB2D",     rtype, (/nx, ny/),          id_cmcg_urb),     "def_var CMCG_URB2D")
            call check_nc(nf90_def_var(ncid, "FLXHUMVG_URB2D", rtype, (/nx, ny/),          id_flxhumvg_urb), "def_var FLXHUMVG_URB2D")
            call check_nc(nf90_def_var(ncid, "FLXHUMT_URB2D",  rtype, (/nx, ny/),          id_flxhumt_urb),  "def_var FLXHUMT_URB2D")
            call check_nc(nf90_def_var(ncid, "TVGL_URB3D",     rtype, (/nx, nsoil_d, ny/), id_tvgl_urb),     "def_var TVGL_URB3D")
            call check_nc(nf90_def_var(ncid, "SMG_URB3D",      rtype, (/nx, nsoil_d, ny/), id_smg_urb),      "def_var SMG_URB3D")
         end if

         call check_nc(nf90_enddef(ncid), "enddef")
      end if

      ! Hyperslab for this block within the global domain.
      start = (/NoahmpIO%xstart-NoahmpIO%xoffset+1, NoahmpIO%ystart-NoahmpIO%yoffset+1/)
      count = (/NoahmpIO%xend-NoahmpIO%xstart+1,    NoahmpIO%yend-NoahmpIO%ystart+1/)

      ! --- soil
      call check_nc(nf90_put_var(ncid, id_tslb,  NoahmpIO%TSLB,  start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var TSLB")
      call check_nc(nf90_put_var(ncid, id_smois, NoahmpIO%SMOIS, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var SMOIS")
      call check_nc(nf90_put_var(ncid, id_sh2o,  NoahmpIO%SH2O,  start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var SH2O")
      if (allocated(NoahmpIO%SMOISEQ)) &
         call check_nc(nf90_put_var(ncid, id_smoiseq, NoahmpIO%SMOISEQ, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var SMOISEQ")

      ! --- snow layers
      call check_nc(nf90_put_var(ncid, id_albsoildir, NoahmpIO%ALBSOILDIRXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NUMRAD,count(2)/)), "put_var ALBSOILDIRXY")
      call check_nc(nf90_put_var(ncid, id_albsoildif, NoahmpIO%ALBSOILDIFXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NUMRAD,count(2)/)), "put_var ALBSOILDIFXY")
      call check_nc(nf90_put_var(ncid, id_tsno,  NoahmpIO%TSNOXY,  start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var TSNOXY")
      call check_nc(nf90_put_var(ncid, id_snice, NoahmpIO%SNICEXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var SNICEXY")
      call check_nc(nf90_put_var(ncid, id_snliq, NoahmpIO%SNLIQXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var SNLIQXY")
      call check_nc(nf90_put_var(ncid, id_zsnso, NoahmpIO%ZSNSOXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW+NoahmpIO%NSOIL,count(2)/)), "put_var ZSNSOXY")

      ! --- snowpack scalars
      call check_nc(nf90_put_var(ncid, id_snow,   NoahmpIO%SNOW,    start=start, count=count), "put_var SNOW")
      call check_nc(nf90_put_var(ncid, id_snowh,  NoahmpIO%SNOWH,   start=start, count=count), "put_var SNOWH")
      call check_nc(nf90_put_var(ncid, id_snowc,  NoahmpIO%SNOWC,   start=start, count=count), "put_var SNOWC")
      call check_nc(nf90_put_var(ncid, id_isnow,  NoahmpIO%ISNOWXY, start=start, count=count), "put_var ISNOWXY")
      call check_nc(nf90_put_var(ncid, id_canwat, NoahmpIO%CANWAT,  start=start, count=count), "put_var CANWAT")
      call check_nc(nf90_put_var(ncid, id_acsnom, NoahmpIO%ACSNOM,  start=start, count=count), "put_var ACSNOM")
      call check_nc(nf90_put_var(ncid, id_acsnow, NoahmpIO%ACSNOW,  start=start, count=count), "put_var ACSNOW")

      ! --- canopy / surface
      call check_nc(nf90_put_var(ncid, id_tv,     NoahmpIO%TVXY,     start=start, count=count), "put_var TVXY")
      call check_nc(nf90_put_var(ncid, id_tg,     NoahmpIO%TGXY,     start=start, count=count), "put_var TGXY")
      call check_nc(nf90_put_var(ncid, id_canice, NoahmpIO%CANICEXY, start=start, count=count), "put_var CANICEXY")
      call check_nc(nf90_put_var(ncid, id_canliq, NoahmpIO%CANLIQXY, start=start, count=count), "put_var CANLIQXY")
      call check_nc(nf90_put_var(ncid, id_eah,    NoahmpIO%EAHXY,    start=start, count=count), "put_var EAHXY")
      call check_nc(nf90_put_var(ncid, id_tah,    NoahmpIO%TAHXY,    start=start, count=count), "put_var TAHXY")
      call check_nc(nf90_put_var(ncid, id_cm,     NoahmpIO%CMXY,     start=start, count=count), "put_var CMXY")
      call check_nc(nf90_put_var(ncid, id_ch,     NoahmpIO%CHXY,     start=start, count=count), "put_var CHXY")
      call check_nc(nf90_put_var(ncid, id_fwet,   NoahmpIO%FWETXY,   start=start, count=count), "put_var FWETXY")
      call check_nc(nf90_put_var(ncid, id_qsfc,   NoahmpIO%QSFC,     start=start, count=count), "put_var QSFC")
      call check_nc(nf90_put_var(ncid, id_tsk,    NoahmpIO%TSK,      start=start, count=count), "put_var TSK")
      call check_nc(nf90_put_var(ncid, id_qsnow,  NoahmpIO%QSNOWXY,  start=start, count=count), "put_var QSNOWXY")
      call check_nc(nf90_put_var(ncid, id_qrain,  NoahmpIO%QRAINXY,  start=start, count=count), "put_var QRAINXY")

      ! --- albedo history
      call check_nc(nf90_put_var(ncid, id_sneqvo, NoahmpIO%SNEQVOXY, start=start, count=count), "put_var SNEQVOXY")
      call check_nc(nf90_put_var(ncid, id_albold, NoahmpIO%ALBOLDXY, start=start, count=count), "put_var ALBOLDXY")
      call check_nc(nf90_put_var(ncid, id_tauss,  NoahmpIO%TAUSSXY,  start=start, count=count), "put_var TAUSSXY")
      call check_nc(nf90_put_var(ncid, id_albedo, NoahmpIO%ALBEDO,   start=start, count=count), "put_var ALBEDO")

      ! --- aquifer / groundwater
      call check_nc(nf90_put_var(ncid, id_zwt,      NoahmpIO%ZWTXY,      start=start, count=count), "put_var ZWTXY")
      call check_nc(nf90_put_var(ncid, id_wa,       NoahmpIO%WAXY,       start=start, count=count), "put_var WAXY")
      call check_nc(nf90_put_var(ncid, id_wt,       NoahmpIO%WTXY,       start=start, count=count), "put_var WTXY")
      call check_nc(nf90_put_var(ncid, id_smcwtd,   NoahmpIO%SMCWTDXY,   start=start, count=count), "put_var SMCWTDXY")
      call check_nc(nf90_put_var(ncid, id_deeprech, NoahmpIO%DEEPRECHXY, start=start, count=count), "put_var DEEPRECHXY")
      call check_nc(nf90_put_var(ncid, id_rech,     NoahmpIO%RECHXY,     start=start, count=count), "put_var RECHXY")

      ! --- phenology
      call check_nc(nf90_put_var(ncid, id_lai,    NoahmpIO%LAI,    start=start, count=count), "put_var LAI")
      call check_nc(nf90_put_var(ncid, id_xsai,   NoahmpIO%XSAIXY, start=start, count=count), "put_var XSAIXY")

      ! --- accumulators / carried state
      call check_nc(nf90_put_var(ncid, id_sfcrunoff, NoahmpIO%SFCRUNOFF, start=start, count=count), "put_var SFCRUNOFF")
      call check_nc(nf90_put_var(ncid, id_udrunoff,  NoahmpIO%UDRUNOFF,  start=start, count=count), "put_var UDRUNOFF")
      call check_nc(nf90_put_var(ncid, id_smstav,    NoahmpIO%SMSTAV,    start=start, count=count), "put_var SMSTAV")
      call check_nc(nf90_put_var(ncid, id_smstot,    NoahmpIO%SMSTOT,    start=start, count=count), "put_var SMSTOT")
      call check_nc(nf90_put_var(ncid, id_emiss,     NoahmpIO%EMISS,     start=start, count=count), "put_var EMISS")
      call check_nc(nf90_put_var(ncid, id_grdflx,    NoahmpIO%GRDFLX,    start=start, count=count), "put_var GRDFLX")

      ! --- soil-cycle accumulators
      call check_nc(nf90_put_var(ncid, id_acc_ssoil,  NoahmpIO%ACC_SSOILXY,  start=start, count=count), "put_var ACC_SSOILXY")
      call check_nc(nf90_put_var(ncid, id_acc_qinsur, NoahmpIO%ACC_QINSURXY, start=start, count=count), "put_var ACC_QINSURXY")
      call check_nc(nf90_put_var(ncid, id_acc_qseva,  NoahmpIO%ACC_QSEVAXY,  start=start, count=count), "put_var ACC_QSEVAXY")
      call check_nc(nf90_put_var(ncid, id_acc_dwater, NoahmpIO%ACC_DWATERXY, start=start, count=count), "put_var ACC_DWATERXY")
      call check_nc(nf90_put_var(ncid, id_acc_prcp,   NoahmpIO%ACC_PRCPXY,   start=start, count=count), "put_var ACC_PRCPXY")
      call check_nc(nf90_put_var(ncid, id_acc_ecan,   NoahmpIO%ACC_ECANXY,   start=start, count=count), "put_var ACC_ECANXY")
      call check_nc(nf90_put_var(ncid, id_acc_etran,  NoahmpIO%ACC_ETRANXY,  start=start, count=count), "put_var ACC_ETRANXY")
      call check_nc(nf90_put_var(ncid, id_acc_edir,   NoahmpIO%ACC_EDIRXY,   start=start, count=count), "put_var ACC_EDIRXY")
      call check_nc(nf90_put_var(ncid, id_acc_etrani, NoahmpIO%ACC_ETRANIXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var ACC_ETRANIXY")
      call check_nc(nf90_put_var(ncid, id_acc_glaflw, NoahmpIO%ACC_GLAFLWXY, start=start, count=count), "put_var ACC_GLAFLWXY")

      ! --- optional carbon / lake
      if (allocated(NoahmpIO%LFMASSXY)) call check_nc(nf90_put_var(ncid, id_lfmass, NoahmpIO%LFMASSXY, start=start, count=count), "put_var LFMASSXY")
      if (allocated(NoahmpIO%RTMASSXY)) call check_nc(nf90_put_var(ncid, id_rtmass, NoahmpIO%RTMASSXY, start=start, count=count), "put_var RTMASSXY")
      if (allocated(NoahmpIO%STMASSXY)) call check_nc(nf90_put_var(ncid, id_stmass, NoahmpIO%STMASSXY, start=start, count=count), "put_var STMASSXY")
      if (allocated(NoahmpIO%WOODXY))   call check_nc(nf90_put_var(ncid, id_wood,   NoahmpIO%WOODXY,   start=start, count=count), "put_var WOODXY")
      if (allocated(NoahmpIO%GRAINXY))  call check_nc(nf90_put_var(ncid, id_grain,  NoahmpIO%GRAINXY,  start=start, count=count), "put_var GRAINXY")
      if (allocated(NoahmpIO%GDDXY))    call check_nc(nf90_put_var(ncid, id_gdd,    NoahmpIO%GDDXY,    start=start, count=count), "put_var GDDXY")
      if (allocated(NoahmpIO%WSLAKEXY)) call check_nc(nf90_put_var(ncid, id_wslake, NoahmpIO%WSLAKEXY, start=start, count=count), "put_var WSLAKEXY")

      ! --- optional-mode carried state (written only when the mode is enabled)
      if (allocated(NoahmpIO%FASTCPXY)) call check_nc(nf90_put_var(ncid, id_fastcp,  NoahmpIO%FASTCPXY, start=start, count=count), "put_var FASTCPXY")
      if (allocated(NoahmpIO%STBLCPXY)) call check_nc(nf90_put_var(ncid, id_stblcp,  NoahmpIO%STBLCPXY, start=start, count=count), "put_var STBLCPXY")
      if (allocated(NoahmpIO%PGSXY))    call check_nc(nf90_put_var(ncid, id_pgs,     NoahmpIO%PGSXY,    start=start, count=count), "put_var PGSXY")
      if (allocated(NoahmpIO%IRNUMSI))  call check_nc(nf90_put_var(ncid, id_irnumsi, NoahmpIO%IRNUMSI,  start=start, count=count), "put_var IRNUMSI")
      if (allocated(NoahmpIO%IRNUMMI))  call check_nc(nf90_put_var(ncid, id_irnummi, NoahmpIO%IRNUMMI,  start=start, count=count), "put_var IRNUMMI")
      if (allocated(NoahmpIO%IRNUMFI))  call check_nc(nf90_put_var(ncid, id_irnumfi, NoahmpIO%IRNUMFI,  start=start, count=count), "put_var IRNUMFI")
      if (allocated(NoahmpIO%IRWATSI))  call check_nc(nf90_put_var(ncid, id_irwatsi, NoahmpIO%IRWATSI,  start=start, count=count), "put_var IRWATSI")
      if (allocated(NoahmpIO%IRWATMI))  call check_nc(nf90_put_var(ncid, id_irwatmi, NoahmpIO%IRWATMI,  start=start, count=count), "put_var IRWATMI")
      if (allocated(NoahmpIO%IRWATFI))  call check_nc(nf90_put_var(ncid, id_irwatfi, NoahmpIO%IRWATFI,  start=start, count=count), "put_var IRWATFI")
      if (allocated(NoahmpIO%WSURFXY))  call check_nc(nf90_put_var(ncid, id_wsurf,   NoahmpIO%WSURFXY,  start=start, count=count), "put_var WSURFXY")
      if (allocated(NoahmpIO%FSATXY))   call check_nc(nf90_put_var(ncid, id_fsat,    NoahmpIO%FSATXY,   start=start, count=count), "put_var FSATXY")
      if (allocated(NoahmpIO%SNRDSXY))  call check_nc(nf90_put_var(ncid, id_snrds, NoahmpIO%SNRDSXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var SNRDSXY")
      if (allocated(NoahmpIO%BCPHIXY))  call check_nc(nf90_put_var(ncid, id_bcphi, NoahmpIO%BCPHIXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var BCPHIXY")
      if (allocated(NoahmpIO%BCPHOXY))  call check_nc(nf90_put_var(ncid, id_bcpho, NoahmpIO%BCPHOXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var BCPHOXY")
      if (allocated(NoahmpIO%OCPHIXY))  call check_nc(nf90_put_var(ncid, id_ocphi, NoahmpIO%OCPHIXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var OCPHIXY")
      if (allocated(NoahmpIO%OCPHOXY))  call check_nc(nf90_put_var(ncid, id_ocpho, NoahmpIO%OCPHOXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var OCPHOXY")
      if (allocated(NoahmpIO%DUST1XY))  call check_nc(nf90_put_var(ncid, id_dust1, NoahmpIO%DUST1XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var DUST1XY")
      if (allocated(NoahmpIO%DUST2XY))  call check_nc(nf90_put_var(ncid, id_dust2, NoahmpIO%DUST2XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var DUST2XY")
      if (allocated(NoahmpIO%DUST3XY))  call check_nc(nf90_put_var(ncid, id_dust3, NoahmpIO%DUST3XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var DUST3XY")
      if (allocated(NoahmpIO%DUST4XY))  call check_nc(nf90_put_var(ncid, id_dust4, NoahmpIO%DUST4XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var DUST4XY")
      if (allocated(NoahmpIO%DUST5XY))  call check_nc(nf90_put_var(ncid, id_dust5, NoahmpIO%DUST5XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var DUST5XY")
      if (allocated(NoahmpIO%SNFRXY))          call check_nc(nf90_put_var(ncid, id_snfr,     NoahmpIO%SNFRXY,          start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var SNFRXY")
      if (allocated(NoahmpIO%MassConcBCPHIXY)) call check_nc(nf90_put_var(ncid, id_mc_bcphi, NoahmpIO%MassConcBCPHIXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcBCPHIXY")
      if (allocated(NoahmpIO%MassConcBCPHOXY)) call check_nc(nf90_put_var(ncid, id_mc_bcpho, NoahmpIO%MassConcBCPHOXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcBCPHOXY")
      if (allocated(NoahmpIO%MassConcOCPHIXY)) call check_nc(nf90_put_var(ncid, id_mc_ocphi, NoahmpIO%MassConcOCPHIXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcOCPHIXY")
      if (allocated(NoahmpIO%MassConcOCPHOXY)) call check_nc(nf90_put_var(ncid, id_mc_ocpho, NoahmpIO%MassConcOCPHOXY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcOCPHOXY")
      if (allocated(NoahmpIO%MassConcDUST1XY)) call check_nc(nf90_put_var(ncid, id_mc_dust1, NoahmpIO%MassConcDUST1XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcDUST1XY")
      if (allocated(NoahmpIO%MassConcDUST2XY)) call check_nc(nf90_put_var(ncid, id_mc_dust2, NoahmpIO%MassConcDUST2XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcDUST2XY")
      if (allocated(NoahmpIO%MassConcDUST3XY)) call check_nc(nf90_put_var(ncid, id_mc_dust3, NoahmpIO%MassConcDUST3XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcDUST3XY")
      if (allocated(NoahmpIO%MassConcDUST4XY)) call check_nc(nf90_put_var(ncid, id_mc_dust4, NoahmpIO%MassConcDUST4XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcDUST4XY")
      if (allocated(NoahmpIO%MassConcDUST5XY)) call check_nc(nf90_put_var(ncid, id_mc_dust5, NoahmpIO%MassConcDUST5XY, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSNOW,count(2)/)), "put_var MassConcDUST5XY")

      ! --- urban canopy (SLUCM); see the matching def_var block above --------
      if (do_urban) then
         call check_nc(nf90_put_var(ncid, id_tr_urb, NoahmpIO%tr_urb2d, start=start, count=count), "put_var TR_URB2D")
         call check_nc(nf90_put_var(ncid, id_tb_urb, NoahmpIO%tb_urb2d, start=start, count=count), "put_var TB_URB2D")
         call check_nc(nf90_put_var(ncid, id_tg_urb, NoahmpIO%tg_urb2d, start=start, count=count), "put_var TG_URB2D")
         call check_nc(nf90_put_var(ncid, id_tc_urb, NoahmpIO%tc_urb2d, start=start, count=count), "put_var TC_URB2D")
         call check_nc(nf90_put_var(ncid, id_qc_urb, NoahmpIO%qc_urb2d, start=start, count=count), "put_var QC_URB2D")
         call check_nc(nf90_put_var(ncid, id_uc_urb, NoahmpIO%uc_urb2d, start=start, count=count), "put_var UC_URB2D")

         call check_nc(nf90_put_var(ncid, id_xxxr_urb, NoahmpIO%xxxr_urb2d, start=start, count=count), "put_var XXXR_URB2D")
         call check_nc(nf90_put_var(ncid, id_xxxb_urb, NoahmpIO%xxxb_urb2d, start=start, count=count), "put_var XXXB_URB2D")
         call check_nc(nf90_put_var(ncid, id_xxxg_urb, NoahmpIO%xxxg_urb2d, start=start, count=count), "put_var XXXG_URB2D")
         call check_nc(nf90_put_var(ncid, id_xxxc_urb, NoahmpIO%xxxc_urb2d, start=start, count=count), "put_var XXXC_URB2D")

         call check_nc(nf90_put_var(ncid, id_trl_urb, NoahmpIO%trl_urb3d, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var TRL_URB3D")
         call check_nc(nf90_put_var(ncid, id_tbl_urb, NoahmpIO%tbl_urb3d, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var TBL_URB3D")
         call check_nc(nf90_put_var(ncid, id_tgl_urb, NoahmpIO%tgl_urb3d, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var TGL_URB3D")

         call check_nc(nf90_put_var(ncid, id_cmr_sfcdif, NoahmpIO%cmr_sfcdif, start=start, count=count), "put_var CMR_SFCDIF")
         call check_nc(nf90_put_var(ncid, id_chr_sfcdif, NoahmpIO%chr_sfcdif, start=start, count=count), "put_var CHR_SFCDIF")
         call check_nc(nf90_put_var(ncid, id_cmc_sfcdif, NoahmpIO%cmc_sfcdif, start=start, count=count), "put_var CMC_SFCDIF")
         call check_nc(nf90_put_var(ncid, id_chc_sfcdif, NoahmpIO%chc_sfcdif, start=start, count=count), "put_var CHC_SFCDIF")

         call check_nc(nf90_put_var(ncid, id_flxhumr_urb, NoahmpIO%flxhumr_urb2d, start=start, count=count), "put_var FLXHUMR_URB2D")
         call check_nc(nf90_put_var(ncid, id_flxhumb_urb, NoahmpIO%flxhumb_urb2d, start=start, count=count), "put_var FLXHUMB_URB2D")
         call check_nc(nf90_put_var(ncid, id_flxhumg_urb, NoahmpIO%flxhumg_urb2d, start=start, count=count), "put_var FLXHUMG_URB2D")
         call check_nc(nf90_put_var(ncid, id_drelr_urb,   NoahmpIO%drelr_urb2d,   start=start, count=count), "put_var DRELR_URB2D")
         call check_nc(nf90_put_var(ncid, id_drelb_urb,   NoahmpIO%drelb_urb2d,   start=start, count=count), "put_var DRELB_URB2D")
         call check_nc(nf90_put_var(ncid, id_drelg_urb,   NoahmpIO%drelg_urb2d,   start=start, count=count), "put_var DRELG_URB2D")
         call check_nc(nf90_put_var(ncid, id_ust_urb,     NoahmpIO%ust_urb2d,     start=start, count=count), "put_var UST_URB2D")
         call check_nc(nf90_put_var(ncid, id_sh_urb,      NoahmpIO%sh_urb2d,      start=start, count=count), "put_var SH_URB2D")
      end if

      if (do_urban_gr) then
         call check_nc(nf90_put_var(ncid, id_cmcr_urb, NoahmpIO%cmcr_urb2d, start=start, count=count), "put_var CMCR_URB2D")
         call check_nc(nf90_put_var(ncid, id_tgr_urb,  NoahmpIO%tgr_urb2d,  start=start, count=count), "put_var TGR_URB2D")
         call check_nc(nf90_put_var(ncid, id_tgrl_urb, NoahmpIO%tgrl_urb3d, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var TGRL_URB3D")
         call check_nc(nf90_put_var(ncid, id_smr_urb,  NoahmpIO%smr_urb3d,  start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var SMR_URB3D")
         call check_nc(nf90_put_var(ncid, id_cmgr_sfcdif, NoahmpIO%cmgr_sfcdif, start=start, count=count), "put_var CMGR_SFCDIF")
         call check_nc(nf90_put_var(ncid, id_chgr_sfcdif, NoahmpIO%chgr_sfcdif, start=start, count=count), "put_var CHGR_SFCDIF")
      end if

      if (do_urban_nbs) then
         call check_nc(nf90_put_var(ncid, id_tvg_urb,      NoahmpIO%tvg_urb2d,      start=start, count=count), "put_var TVG_URB2D")
         call check_nc(nf90_put_var(ncid, id_tt_urb,       NoahmpIO%tt_urb2d,       start=start, count=count), "put_var TT_URB2D")
         call check_nc(nf90_put_var(ncid, id_xxxvg_urb,    NoahmpIO%xxxvg_urb2d,    start=start, count=count), "put_var XXXVG_URB2D")
         call check_nc(nf90_put_var(ncid, id_cmcg_urb,     NoahmpIO%cmcg_urb2d,     start=start, count=count), "put_var CMCG_URB2D")
         call check_nc(nf90_put_var(ncid, id_flxhumvg_urb, NoahmpIO%flxhumvg_urb2d, start=start, count=count), "put_var FLXHUMVG_URB2D")
         call check_nc(nf90_put_var(ncid, id_flxhumt_urb,  NoahmpIO%flxhumt_urb2d,  start=start, count=count), "put_var FLXHUMT_URB2D")
         call check_nc(nf90_put_var(ncid, id_tvgl_urb, NoahmpIO%tvgl_urb3d, start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var TVGL_URB3D")
         call check_nc(nf90_put_var(ncid, id_smg_urb,  NoahmpIO%smg_urb3d,  start=(/start(1),1,start(2)/), count=(/count(1),NoahmpIO%NSOIL,count(2)/)), "put_var SMG_URB3D")
      end if

      if (NoahmpIO%blkid == (maxblocks-1)) then
         call check_nc(nf90_close(ncid), "close")
      end if

   end subroutine NoahmpWriteRestart

end module NoahmpWriteRestartMod
