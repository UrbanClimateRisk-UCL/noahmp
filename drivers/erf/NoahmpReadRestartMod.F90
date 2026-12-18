module NoahmpReadRestartMod

! Read the NoahMP prognostic state back into the NoahmpIO arrays on restart,
! overwriting cold-init state with the checkpointed values for a bitwise restart.
! Optional fields are read only if present in the file and allocated (a missing
! varid is skipped). Layer counts are asserted against the file.
!
! Urban canopy (SLUCM, SF_URBAN_PHYSICS == 1), dev/plan-slucm-coupling.md 8.10:
!
!   * Ordering makes this the *only* place the urban canopy is restored, and it
!     is also what neutralises plan risk 7.9. ERF's sequence is Init() (which
!     runs NoahmpInitMain -> NoahmpUrbanInit -> urban_var_init, deliberately
!     outside the restart_flag guard, NoahmpInitMainMod.F90:278-285) and only
!     THEN Read_Lsm_Restart (ERF_Checkpoint.cpp:1053-1058). urban_var_init
!     re-seeds QC_URB2D = 0.01 (module_sf_urban.F90:3876, outside its own
!     `IF (.not.restart)` guard at :3878) and likewise re-seeds TC/TR/TB/TG,
!     TS_URB2D and TRL/TBL/TGL/TGRL/SMR from TSK/TSLB (:3902-3959, also outside
!     the guard) -- but every one of those is read back below, so the clobber is
!     overwritten before the first Advance. This is exactly the "cold-init then
!     overwrite" invariant of dev/spec-noahmp-io.md section 4 item 2. The
!     corollary is a hard requirement on this file: any urban field that
!     urban_var_init writes unconditionally MUST be restored here, or it is
!     silently cold-started on every restart.
!   * Every urban read is optional and warns rather than aborting: a checkpoint
!     written before urban restart I/O existed has none of these variables, and
!     must still restart (the urban canopy then cold-starts, which the warning
!     says out loud).

   use mpi
   use netcdf
   use Machine, only : kind_noahmp, c_kind_noahmp, undefined_real_neg
   use NoahmpIOVarType
   use NoahmpFatalMod, only : check_nc, NoahmpIO_abort
   ! GROPTION comes from URBPARM.TBL via urban_param_init, which NoahmpUrbanInit
   ! has already run by the time any restart is read. Only referenced inside the
   ! SF_URBAN_PHYSICS == 1 branch below.
   use module_sf_urban, only : groption, TREEOPTION

   implicit none

   integer, save, private :: ncid

   ! SF_URBAN_PHYSICS recorded in the file being read (0 if the attribute is
   ! absent, i.e. a checkpoint that predates urban restart I/O). Set on block 0,
   ! which is always processed first, exactly like ncid above.
   integer, save, private :: file_sf_urban = 0

   ! Warn at most once per process about urban fields missing from the
   ! checkpoint; without this every block would repeat the same message.
   logical, save, private :: urban_missing_warned = .false.

contains

   subroutine NoahmpReadRestart(NoahmpIO, dir, maxblocks)

      implicit none

      type(NoahmpIO_type), intent(inout) :: NoahmpIO
      character(len=*),    intent(in)    :: dir
      integer,             intent(in)    :: maxblocks

      integer :: ierr, start(2), count(2)
      integer :: file_nsoil, file_nsnow
      integer :: nmiss
      logical :: do_urban, do_urban_gr, do_urban_nbs
      character(len=1)   :: lev_str
      character(len=512) :: filename
      ! cold-seeded in-canyon NbS state on entry (see the TREEOPTION block below)
      real(kind=kind_noahmp), allocatable :: s_tvg(:,:), s_tt(:,:), s_xxxvg(:,:), s_cmcg(:,:)
      real(kind=kind_noahmp), allocatable :: s_flxhumvg(:,:), s_flxhumt(:,:)
      real(kind=kind_noahmp), allocatable :: s_tvgl(:,:,:), s_smg(:,:,:)

      if (NoahmpIO%blkid == 0) then
         write (lev_str, '(I1.1)') NoahmpIO%LEVEL
         filename = trim(dir)//"/Level_"//trim(lev_str)//".nc"

         ierr = nf90_open(trim(filename), IOR(NF90_NOWRITE, NF90_MPIIO), &
                          ncid, comm=NoahmpIO%comm, info=MPI_INFO_NULL)
         if (ierr /= nf90_noerr) then
            print *, "NoahmpReadRestart: NetCDF open failed: ", trim(nf90_strerror(ierr))
            call NoahmpIO_abort()
         end if

         ! Assert the layer geometry matches; mismatch => corrupt restore.
         call check_nc(nf90_get_att(ncid, NF90_GLOBAL, "NSOIL", file_nsoil), "get_att NSOIL")
         call check_nc(nf90_get_att(ncid, NF90_GLOBAL, "NSNOW", file_nsnow), "get_att NSNOW")
         if (file_nsoil /= NoahmpIO%NSOIL .or. file_nsnow /= NoahmpIO%NSNOW) then
            print *, "NoahmpReadRestart: layer mismatch. file NSOIL/NSNOW=", &
                     file_nsoil, file_nsnow, " run=", NoahmpIO%NSOIL, NoahmpIO%NSNOW
            call NoahmpIO_abort()
         end if

         ! Which urban scheme wrote the file. Deliberately NOT check_nc'd and
         ! never fatal: pre-urban checkpoints have no such attribute, and a
         ! mismatch is a warning below, not an abort.
         ierr = nf90_get_att(ncid, NF90_GLOBAL, "SF_URBAN_PHYSICS", file_sf_urban)
         if (ierr /= nf90_noerr) file_sf_urban = 0
      end if

      start = (/NoahmpIO%xstart-NoahmpIO%xoffset+1, NoahmpIO%ystart-NoahmpIO%yoffset+1/)
      count = (/NoahmpIO%xend-NoahmpIO%xstart+1,    NoahmpIO%yend-NoahmpIO%ystart+1/)

      ! Urban gates -- mirror of the write side. allocated() covers a NoahmpIO
      ! that never went through NoahmpIOVarInitDefault (unit test harnesses).
      do_urban    = (NoahmpIO%SF_URBAN_PHYSICS == 1) .and. allocated(NoahmpIO%tr_urb2d)
      do_urban_gr = .false.
      if (do_urban) do_urban_gr = (groption == 1) .and. allocated(NoahmpIO%cmcr_urb2d)
      do_urban_nbs = .false.
      if (do_urban) do_urban_nbs = (TREEOPTION == 1) .and. allocated(NoahmpIO%tvg_urb2d)

      ! --- soil
      call get3d(ncid, "TSLB",  NoahmpIO%TSLB,  start, count, NoahmpIO%NSOIL, .true.)
      call get3d(ncid, "SMOIS", NoahmpIO%SMOIS, start, count, NoahmpIO%NSOIL, .true.)
      call get3d(ncid, "SH2O",  NoahmpIO%SH2O,  start, count, NoahmpIO%NSOIL, .true.)
      if (allocated(NoahmpIO%SMOISEQ)) &
         call get3d(ncid, "SMOISEQ", NoahmpIO%SMOISEQ, start, count, NoahmpIO%NSOIL, .false.)

      ! --- soil albedo, banded (carried state; .false. so pre-fix checkpoints still restart -> cold-init 0.0) (#3446)
      call get3d(ncid, "ALBSOILDIRXY", NoahmpIO%ALBSOILDIRXY, start, count, NoahmpIO%NUMRAD, .false.)
      call get3d(ncid, "ALBSOILDIFXY", NoahmpIO%ALBSOILDIFXY, start, count, NoahmpIO%NUMRAD, .false.)

      ! --- snow layers
      call get3d(ncid, "TSNOXY",  NoahmpIO%TSNOXY,  start, count, NoahmpIO%NSNOW, .true.)
      call get3d(ncid, "SNICEXY", NoahmpIO%SNICEXY, start, count, NoahmpIO%NSNOW, .true.)
      call get3d(ncid, "SNLIQXY", NoahmpIO%SNLIQXY, start, count, NoahmpIO%NSNOW, .true.)
      call get3d(ncid, "ZSNSOXY", NoahmpIO%ZSNSOXY, start, count, NoahmpIO%NSNOW+NoahmpIO%NSOIL, .true.)

      ! --- snowpack scalars
      call get2d (ncid, "SNOW",   NoahmpIO%SNOW,    start, count, .true.)
      call get2d (ncid, "SNOWH",  NoahmpIO%SNOWH,   start, count, .true.)
      call get2d (ncid, "SNOWC",  NoahmpIO%SNOWC,   start, count, .true.)
      call get2di(ncid, "ISNOWXY",NoahmpIO%ISNOWXY, start, count, .true.)
      call get2d (ncid, "CANWAT", NoahmpIO%CANWAT,  start, count, .true.)
      call get2d (ncid, "ACSNOM", NoahmpIO%ACSNOM,  start, count, .true.)
      call get2d (ncid, "ACSNOW", NoahmpIO%ACSNOW,  start, count, .true.)

      ! --- canopy / surface
      call get2d(ncid, "TVXY",    NoahmpIO%TVXY,     start, count, .true.)
      call get2d(ncid, "TGXY",    NoahmpIO%TGXY,     start, count, .true.)
      call get2d(ncid, "CANICEXY",NoahmpIO%CANICEXY, start, count, .true.)
      call get2d(ncid, "CANLIQXY",NoahmpIO%CANLIQXY, start, count, .true.)
      call get2d(ncid, "EAHXY",   NoahmpIO%EAHXY,    start, count, .true.)
      call get2d(ncid, "TAHXY",   NoahmpIO%TAHXY,    start, count, .true.)
      call get2d(ncid, "CMXY",    NoahmpIO%CMXY,     start, count, .true.)
      call get2d(ncid, "CHXY",    NoahmpIO%CHXY,     start, count, .true.)
      call get2d(ncid, "FWETXY",  NoahmpIO%FWETXY,   start, count, .true.)
      call get2d(ncid, "QSFC",    NoahmpIO%QSFC,     start, count, .true.)
      call get2dd(ncid, "TSK",    NoahmpIO%TSK,      start, count, .true.)  ! c_kind_noahmp
      call get2d(ncid, "QSNOWXY", NoahmpIO%QSNOWXY,  start, count, .true.)
      call get2d(ncid, "QRAINXY", NoahmpIO%QRAINXY,  start, count, .true.)

      ! --- albedo history
      call get2d(ncid, "SNEQVOXY",NoahmpIO%SNEQVOXY, start, count, .true.)
      call get2d(ncid, "ALBOLDXY",NoahmpIO%ALBOLDXY, start, count, .true.)
      call get2d(ncid, "TAUSSXY", NoahmpIO%TAUSSXY,  start, count, .true.)
      call get2d(ncid, "ALBEDO",  NoahmpIO%ALBEDO,   start, count, .true.)

      ! --- aquifer / groundwater
      call get2d(ncid, "ZWTXY",     NoahmpIO%ZWTXY,      start, count, .true.)
      call get2d(ncid, "WAXY",      NoahmpIO%WAXY,       start, count, .true.)
      call get2d(ncid, "WTXY",      NoahmpIO%WTXY,       start, count, .true.)
      call get2d(ncid, "SMCWTDXY",  NoahmpIO%SMCWTDXY,   start, count, .true.)
      call get2d(ncid, "DEEPRECHXY",NoahmpIO%DEEPRECHXY, start, count, .true.)
      call get2d(ncid, "RECHXY",    NoahmpIO%RECHXY,     start, count, .true.)

      ! --- phenology
      call get2d(ncid, "LAI",    NoahmpIO%LAI,    start, count, .true.)
      call get2d(ncid, "XSAIXY", NoahmpIO%XSAIXY, start, count, .true.)

      ! --- accumulators / carried state
      call get2d(ncid, "SFCRUNOFF",NoahmpIO%SFCRUNOFF, start, count, .true.)
      call get2d(ncid, "UDRUNOFF", NoahmpIO%UDRUNOFF,  start, count, .true.)
      call get2d(ncid, "SMSTAV",   NoahmpIO%SMSTAV,    start, count, .true.)
      call get2d(ncid, "SMSTOT",   NoahmpIO%SMSTOT,    start, count, .true.)
      call get2dd(ncid,"EMISS",    NoahmpIO%EMISS,     start, count, .true.)  ! c_kind_noahmp
      call get2d(ncid, "GRDFLX",   NoahmpIO%GRDFLX,    start, count, .true.)

      ! --- soil-cycle accumulators (mid-cycle carry when SOIL_UPDATE_STEPS>1); optional
      ! so a pre-fix checkpoint still restarts, leaving them at cold-init 0.
      call get2d(ncid, "ACC_SSOILXY",  NoahmpIO%ACC_SSOILXY,  start, count, .false.)
      call get2d(ncid, "ACC_QINSURXY", NoahmpIO%ACC_QINSURXY, start, count, .false.)
      call get2d(ncid, "ACC_QSEVAXY",  NoahmpIO%ACC_QSEVAXY,  start, count, .false.)
      call get2d(ncid, "ACC_DWATERXY", NoahmpIO%ACC_DWATERXY, start, count, .false.)
      call get2d(ncid, "ACC_PRCPXY",   NoahmpIO%ACC_PRCPXY,   start, count, .false.)
      call get2d(ncid, "ACC_ECANXY",   NoahmpIO%ACC_ECANXY,   start, count, .false.)
      call get2d(ncid, "ACC_ETRANXY",  NoahmpIO%ACC_ETRANXY,  start, count, .false.)
      call get2d(ncid, "ACC_EDIRXY",   NoahmpIO%ACC_EDIRXY,   start, count, .false.)
      call get3d(ncid, "ACC_ETRANIXY", NoahmpIO%ACC_ETRANIXY, start, count, NoahmpIO%NSOIL, .false.)
      call get2d(ncid, "ACC_GLAFLWXY", NoahmpIO%ACC_GLAFLWXY, start, count, .false.)

      ! --- optional carbon / lake (only if allocated; missing var is skipped)
      if (allocated(NoahmpIO%LFMASSXY)) call get2d(ncid, "LFMASSXY", NoahmpIO%LFMASSXY, start, count, .false.)
      if (allocated(NoahmpIO%RTMASSXY)) call get2d(ncid, "RTMASSXY", NoahmpIO%RTMASSXY, start, count, .false.)
      if (allocated(NoahmpIO%STMASSXY)) call get2d(ncid, "STMASSXY", NoahmpIO%STMASSXY, start, count, .false.)
      if (allocated(NoahmpIO%WOODXY))   call get2d(ncid, "WOODXY",   NoahmpIO%WOODXY,   start, count, .false.)
      if (allocated(NoahmpIO%GRAINXY))  call get2d(ncid, "GRAINXY",  NoahmpIO%GRAINXY,  start, count, .false.)
      if (allocated(NoahmpIO%GDDXY))    call get2d(ncid, "GDDXY",    NoahmpIO%GDDXY,    start, count, .false.)
      if (allocated(NoahmpIO%WSLAKEXY)) call get2dd(ncid, "WSLAKEXY", NoahmpIO%WSLAKEXY, start, count, .false.)  ! c_kind_noahmp

      ! --- optional-mode carried state (restored only if this run enabled the mode
      ! AND the checkpoint has it; pre-fix / mode-off checkpoints leave cold-init values).
      if (allocated(NoahmpIO%FASTCPXY)) call get2d (ncid, "FASTCPXY", NoahmpIO%FASTCPXY, start, count, .false.)
      if (allocated(NoahmpIO%STBLCPXY)) call get2d (ncid, "STBLCPXY", NoahmpIO%STBLCPXY, start, count, .false.)
      if (allocated(NoahmpIO%PGSXY))    call get2di(ncid, "PGSXY",    NoahmpIO%PGSXY,    start, count, .false.)
      if (allocated(NoahmpIO%IRNUMSI))  call get2di(ncid, "IRNUMSI",  NoahmpIO%IRNUMSI,  start, count, .false.)
      if (allocated(NoahmpIO%IRNUMMI))  call get2di(ncid, "IRNUMMI",  NoahmpIO%IRNUMMI,  start, count, .false.)
      if (allocated(NoahmpIO%IRNUMFI))  call get2di(ncid, "IRNUMFI",  NoahmpIO%IRNUMFI,  start, count, .false.)
      if (allocated(NoahmpIO%IRWATSI))  call get2d (ncid, "IRWATSI",  NoahmpIO%IRWATSI,  start, count, .false.)
      if (allocated(NoahmpIO%IRWATMI))  call get2d (ncid, "IRWATMI",  NoahmpIO%IRWATMI,  start, count, .false.)
      if (allocated(NoahmpIO%IRWATFI))  call get2d (ncid, "IRWATFI",  NoahmpIO%IRWATFI,  start, count, .false.)
      if (allocated(NoahmpIO%WSURFXY))  call get2d (ncid, "WSURFXY",  NoahmpIO%WSURFXY,  start, count, .false.)
      if (allocated(NoahmpIO%FSATXY))   call get2d (ncid, "FSATXY",   NoahmpIO%FSATXY,   start, count, .false.)
      if (allocated(NoahmpIO%SNRDSXY))  call get3d(ncid, "SNRDSXY", NoahmpIO%SNRDSXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%BCPHIXY))  call get3d(ncid, "BCPHIXY", NoahmpIO%BCPHIXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%BCPHOXY))  call get3d(ncid, "BCPHOXY", NoahmpIO%BCPHOXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%OCPHIXY))  call get3d(ncid, "OCPHIXY", NoahmpIO%OCPHIXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%OCPHOXY))  call get3d(ncid, "OCPHOXY", NoahmpIO%OCPHOXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%DUST1XY))  call get3d(ncid, "DUST1XY", NoahmpIO%DUST1XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%DUST2XY))  call get3d(ncid, "DUST2XY", NoahmpIO%DUST2XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%DUST3XY))  call get3d(ncid, "DUST3XY", NoahmpIO%DUST3XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%DUST4XY))  call get3d(ncid, "DUST4XY", NoahmpIO%DUST4XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%DUST5XY))  call get3d(ncid, "DUST5XY", NoahmpIO%DUST5XY, start, count, NoahmpIO%NSNOW, .false.)
      ! SNICAR freeze rate + mass concentrations: recomputed every step from the
      ! fields above, but only after this restart's first Advance -- restore them
      ! so that first step isn't wrong too.
      if (allocated(NoahmpIO%SNFRXY))          call get3d(ncid, "SNFRXY",          NoahmpIO%SNFRXY,          start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcBCPHIXY)) call get3d(ncid, "MassConcBCPHIXY", NoahmpIO%MassConcBCPHIXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcBCPHOXY)) call get3d(ncid, "MassConcBCPHOXY", NoahmpIO%MassConcBCPHOXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcOCPHIXY)) call get3d(ncid, "MassConcOCPHIXY", NoahmpIO%MassConcOCPHIXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcOCPHOXY)) call get3d(ncid, "MassConcOCPHOXY", NoahmpIO%MassConcOCPHOXY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcDUST1XY)) call get3d(ncid, "MassConcDUST1XY", NoahmpIO%MassConcDUST1XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcDUST2XY)) call get3d(ncid, "MassConcDUST2XY", NoahmpIO%MassConcDUST2XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcDUST3XY)) call get3d(ncid, "MassConcDUST3XY", NoahmpIO%MassConcDUST3XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcDUST4XY)) call get3d(ncid, "MassConcDUST4XY", NoahmpIO%MassConcDUST4XY, start, count, NoahmpIO%NSNOW, .false.)
      if (allocated(NoahmpIO%MassConcDUST5XY)) call get3d(ncid, "MassConcDUST5XY", NoahmpIO%MassConcDUST5XY, start, count, NoahmpIO%NSNOW, .false.)

      ! --- urban canopy (SLUCM, SF_URBAN_PHYSICS == 1) ----------------------
      ! Restores the state urban_var_init just cold-seeded (see the module
      ! header). Every read is optional and counted: a checkpoint written before
      ! urban restart I/O existed simply has none of these, and the run must
      ! still start -- loudly, from cold urban state, not by aborting.
      if (do_urban) then
         nmiss = 0

         call get2d(ncid, "TR_URB2D", NoahmpIO%tr_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "TB_URB2D", NoahmpIO%tb_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "TG_URB2D", NoahmpIO%tg_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "TC_URB2D", NoahmpIO%tc_urb2d, start, count, .false., nmiss)
         ! QC_URB2D specifically undoes urban_var_init's unconditional
         ! QC_URB2D = 0.01 (plan risk 7.9); see the module header.
         call get2d(ncid, "QC_URB2D", NoahmpIO%qc_urb2d, start, count, .false., nmiss)
         ! Diagnostic; restored only so a plotfile written before the first
         ! post-restart Advance is continuous. Never a bitwise criterion.
         call get2d(ncid, "UC_URB2D", NoahmpIO%uc_urb2d, start, count, .false., nmiss)

         call get2d(ncid, "XXXR_URB2D", NoahmpIO%xxxr_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "XXXB_URB2D", NoahmpIO%xxxb_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "XXXG_URB2D", NoahmpIO%xxxg_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "XXXC_URB2D", NoahmpIO%xxxc_urb2d, start, count, .false., nmiss)

         ! Thermal-storage memory -- the urban signal. NSOIL == 4 is enforced by
         ! NoahmpUrbanInit, and the file's NSOIL is already asserted above.
         call get3d(ncid, "TRL_URB3D", NoahmpIO%trl_urb3d, start, count, NoahmpIO%NSOIL, .false., nmiss)
         call get3d(ncid, "TBL_URB3D", NoahmpIO%tbl_urb3d, start, count, NoahmpIO%NSOIL, .false., nmiss)
         call get3d(ncid, "TGL_URB3D", NoahmpIO%tgl_urb3d, start, count, NoahmpIO%NSOIL, .false., nmiss)

         ! SFCDIF_URB iteration state (relaxed with WOLD = 0.15); cold start
         ! resets these to 1.0e-4 in NoahmpIOVarInitMod.
         call get2d(ncid, "CMR_SFCDIF", NoahmpIO%cmr_sfcdif, start, count, .false., nmiss)
         call get2d(ncid, "CHR_SFCDIF", NoahmpIO%chr_sfcdif, start, count, .false., nmiss)
         call get2d(ncid, "CMC_SFCDIF", NoahmpIO%cmc_sfcdif, start, count, .false., nmiss)
         call get2d(ncid, "CHC_SFCDIF", NoahmpIO%chc_sfcdif, start, count, .false., nmiss)

         call get2d(ncid, "FLXHUMR_URB2D", NoahmpIO%flxhumr_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "FLXHUMB_URB2D", NoahmpIO%flxhumb_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "FLXHUMG_URB2D", NoahmpIO%flxhumg_urb2d, start, count, .false., nmiss)
         call get2d(ncid, "DRELR_URB2D",   NoahmpIO%drelr_urb2d,   start, count, .false., nmiss)
         call get2d(ncid, "DRELB_URB2D",   NoahmpIO%drelb_urb2d,   start, count, .false., nmiss)
         call get2d(ncid, "DRELG_URB2D",   NoahmpIO%drelg_urb2d,   start, count, .false., nmiss)
         ! Previous-step friction velocity and sensible heat flux carried into
         ! compute_sfclayrev_chs_chs2. Optional so older checkpoints still restart
         ! cleanly (falling back to neutral initialisation on the first step).
         call get2d(ncid, "UST_URB2D",     NoahmpIO%ust_urb2d,     start, count, .false., nmiss)
         call get2d(ncid, "SH_URB2D",      NoahmpIO%sh_urb2d,      start, count, .false., nmiss)

         ! Green roof: only prognostic under GROPTION = 1 (module_sf_urban.F90:
         ! 1390-1395), and only written then.
         if (do_urban_gr) then
            call get2d(ncid, "CMCR_URB2D", NoahmpIO%cmcr_urb2d, start, count, .false., nmiss)
            call get2d(ncid, "TGR_URB2D",  NoahmpIO%tgr_urb2d,  start, count, .false., nmiss)
            call get3d(ncid, "TGRL_URB3D", NoahmpIO%tgrl_urb3d, start, count, NoahmpIO%NSOIL, .false., nmiss)
            call get3d(ncid, "SMR_URB3D",  NoahmpIO%smr_urb3d,  start, count, NoahmpIO%NSOIL, .false., nmiss)
            call get2d(ncid, "CMGR_SFCDIF", NoahmpIO%cmgr_sfcdif, start, count, .false., nmiss)
            call get2d(ncid, "CHGR_SFCDIF", NoahmpIO%chgr_sfcdif, start, count, .false., nmiss)
         end if

         ! In-canyon trees and vegetated ground: prognostic only under
         ! TREEOPTION = 1, and only written then. Optional like the rest of the
         ! urban set: a checkpoint from a TREEOPTION = 0 run (e.g. a shared
         ! spin-up branched into tree scenarios) restarts with the tree state
         ! cold-seeded by urban_var_init, and the warning below says so.
         if (do_urban_nbs) then
            ! On entry this state is urban_var_init's cold seed, already set to
            ! the sentinel by NoahmpUrbanInit on every cell this run does not
            ! treat as urban. Keep that copy: the checkpoint stores the
            ! sentinel on cells that were not urban when it was written, and
            ! must neither hand it to a cell that is urban now (land input
            ! changed between checkpoint and restart) nor restore tree state on
            ! a cell that no longer is. See nbs_keep_seed.
            s_tvg = NoahmpIO%tvg_urb2d ; s_tt = NoahmpIO%tt_urb2d
            s_xxxvg = NoahmpIO%xxxvg_urb2d ; s_cmcg = NoahmpIO%cmcg_urb2d
            s_flxhumvg = NoahmpIO%flxhumvg_urb2d ; s_flxhumt = NoahmpIO%flxhumt_urb2d
            s_tvgl = NoahmpIO%tvgl_urb3d ; s_smg = NoahmpIO%smg_urb3d
            call get2d(ncid, "TVG_URB2D",      NoahmpIO%tvg_urb2d,      start, count, .false., nmiss)
            call get2d(ncid, "TT_URB2D",       NoahmpIO%tt_urb2d,       start, count, .false., nmiss)
            call get2d(ncid, "XXXVG_URB2D",    NoahmpIO%xxxvg_urb2d,    start, count, .false., nmiss)
            call get2d(ncid, "CMCG_URB2D",     NoahmpIO%cmcg_urb2d,     start, count, .false., nmiss)
            call get2d(ncid, "FLXHUMVG_URB2D", NoahmpIO%flxhumvg_urb2d, start, count, .false., nmiss)
            call get2d(ncid, "FLXHUMT_URB2D",  NoahmpIO%flxhumt_urb2d,  start, count, .false., nmiss)
            call get3d(ncid, "TVGL_URB3D", NoahmpIO%tvgl_urb3d, start, count, NoahmpIO%NSOIL, .false., nmiss)
            call get3d(ncid, "SMG_URB3D",  NoahmpIO%smg_urb3d,  start, count, NoahmpIO%NSOIL, .false., nmiss)
            call nbs_keep_seed(NoahmpIO, s_tvg, s_tt, s_xxxvg, s_cmcg, s_flxhumvg, s_flxhumt, &
                               s_tvgl, s_smg)
         end if

         if (nmiss > 0 .and. .not. urban_missing_warned) then
            print *, "NoahmpReadRestart: WARNING: this run has SF_URBAN_PHYSICS = 1 but ", &
                     nmiss, " urban field(s) are absent from the checkpoint (the file"
            print *, "   reports SF_URBAN_PHYSICS =", file_sf_urban, "). Those fields keep their"
            print *, "   urban_var_init cold-start values, so the urban canopy restarts from a"
            print *, "   cold thermal-storage profile and the run will NOT be bitwise."
            urban_missing_warned = .true.
         end if
      end if

      if (NoahmpIO%blkid == (maxblocks-1)) then
         call check_nc(nf90_close(ncid), "close")
      end if

   end subroutine NoahmpReadRestart

   ! helpers

   ! Reconcile restored in-canyon NbS state with the cells this run treats as
   ! urban, cell by cell, using TVG_URB2D as the marker for all eight fields
   ! (they are written and masked together). s_* hold the cold seed on entry
   ! to NoahmpReadRestart, which is the sentinel exactly on non-urban cells.
   !  - not urban now               -> sentinel (no stale restored tree state)
   !  - urban now, sentinel in file -> keep the cold seed (cell became urban)
   !  - otherwise                   -> the restored value (unchanged)
   ! With an unchanged land mask neither branch fires, so restarts stay bitwise.
   subroutine nbs_keep_seed(NoahmpIO, s_tvg, s_tt, s_xxxvg, s_cmcg, s_flxhumvg, s_flxhumt, &
                            s_tvgl, s_smg)
      type(NoahmpIO_type),    intent(inout) :: NoahmpIO
      real(kind=kind_noahmp), intent(in)    :: s_tvg(:,:), s_tt(:,:), s_xxxvg(:,:), s_cmcg(:,:)
      real(kind=kind_noahmp), intent(in)    :: s_flxhumvg(:,:), s_flxhumt(:,:)
      real(kind=kind_noahmp), intent(in)    :: s_tvgl(:,:,:), s_smg(:,:,:)
      integer :: i, j, i0, j0, ii, jj
      i0 = lbound(NoahmpIO%tvg_urb2d, 1) - 1
      j0 = lbound(NoahmpIO%tvg_urb2d, 2) - 1
      do jj = 1, size(s_tvg, 2)
         do ii = 1, size(s_tvg, 1)
            i = i0 + ii ; j = j0 + jj
            if ( s_tvg(ii,jj) == undefined_real_neg ) then
               NoahmpIO%tvg_urb2d(i,j)      = undefined_real_neg
               NoahmpIO%tt_urb2d(i,j)       = undefined_real_neg
               NoahmpIO%xxxvg_urb2d(i,j)    = undefined_real_neg
               NoahmpIO%cmcg_urb2d(i,j)     = undefined_real_neg
               NoahmpIO%flxhumvg_urb2d(i,j) = undefined_real_neg
               NoahmpIO%flxhumt_urb2d(i,j)  = undefined_real_neg
               NoahmpIO%tvgl_urb3d(i,:,j)   = undefined_real_neg
               NoahmpIO%smg_urb3d(i,:,j)    = undefined_real_neg
            else if ( NoahmpIO%tvg_urb2d(i,j) == undefined_real_neg ) then
               NoahmpIO%tvg_urb2d(i,j)      = s_tvg(ii,jj)
               NoahmpIO%tt_urb2d(i,j)       = s_tt(ii,jj)
               NoahmpIO%xxxvg_urb2d(i,j)    = s_xxxvg(ii,jj)
               NoahmpIO%cmcg_urb2d(i,j)     = s_cmcg(ii,jj)
               NoahmpIO%flxhumvg_urb2d(i,j) = s_flxhumvg(ii,jj)
               NoahmpIO%flxhumt_urb2d(i,j)  = s_flxhumt(ii,jj)
               NoahmpIO%tvgl_urb3d(i,:,j)   = s_tvgl(ii,:,jj)
               NoahmpIO%smg_urb3d(i,:,j)    = s_smg(ii,:,jj)
            end if
         end do
      end do
   end subroutine nbs_keep_seed

   ! `nmiss`, where present, counts optional variables absent from the file and
   ! names each one once per process. Absent from every pre-existing call site,
   ! so their behaviour is unchanged.
   subroutine get2d(nc, name, arr, start, count, required, nmiss)
      integer,          intent(in)    :: nc
      character(len=*), intent(in)    :: name
      real(kind=kind_noahmp), intent(inout) :: arr(:,:)
      integer,          intent(in)    :: start(2), count(2)
      logical,          intent(in)    :: required
      integer, optional, intent(inout):: nmiss
      integer :: vid, ierr
      ierr = nf90_inq_varid(nc, name, vid)
      if (ierr /= nf90_noerr) then
         if (required) then
            print *, "NoahmpReadRestart: missing required var ", trim(name)
            call NoahmpIO_abort()
         end if
         call note_missing(name, nmiss)
         return
      end if
      ierr = nf90_get_var(nc, vid, arr, start=start, count=count)
      if (ierr /= nf90_noerr) then
         print *, "NoahmpReadRestart: read failed for ", trim(name), ": ", trim(nf90_strerror(ierr))
         call NoahmpIO_abort()
      end if
   end subroutine get2d

   ! Variant for C-boundary 2D fields (TSK, EMISS, WSLAKEXY) declared with the
   ! C-interop kind c_kind_noahmp (== kind_noahmp in every build).
   subroutine get2dd(nc, name, arr, start, count, required)
      integer,          intent(in)    :: nc
      character(len=*), intent(in)    :: name
      real(kind=c_kind_noahmp), intent(inout) :: arr(:,:)
      integer,          intent(in)    :: start(2), count(2)
      logical,          intent(in)    :: required
      integer :: vid, ierr
      ierr = nf90_inq_varid(nc, name, vid)
      if (ierr /= nf90_noerr) then
         if (required) then
            print *, "NoahmpReadRestart: missing required var ", trim(name)
            call NoahmpIO_abort()
         end if
         return
      end if
      ierr = nf90_get_var(nc, vid, arr, start=start, count=count)
      if (ierr /= nf90_noerr) then
         print *, "NoahmpReadRestart: read failed for ", trim(name), ": ", trim(nf90_strerror(ierr))
         call NoahmpIO_abort()
      end if
   end subroutine get2dd

   subroutine get2di(nc, name, arr, start, count, required)
      integer,          intent(in)    :: nc
      character(len=*), intent(in)    :: name
      integer,          intent(inout) :: arr(:,:)
      integer,          intent(in)    :: start(2), count(2)
      logical,          intent(in)    :: required
      integer :: vid, ierr
      ierr = nf90_inq_varid(nc, name, vid)
      if (ierr /= nf90_noerr) then
         if (required) then
            print *, "NoahmpReadRestart: missing required var ", trim(name)
            call NoahmpIO_abort()
         end if
         return
      end if
      ierr = nf90_get_var(nc, vid, arr, start=start, count=count)
      if (ierr /= nf90_noerr) then
         print *, "NoahmpReadRestart: read failed for ", trim(name), ": ", trim(nf90_strerror(ierr))
         call NoahmpIO_abort()
      end if
   end subroutine get2di

   subroutine get3d(nc, name, arr, start, count, nk, required, nmiss)
      integer,          intent(in)    :: nc
      character(len=*), intent(in)    :: name
      real(kind=kind_noahmp), intent(inout) :: arr(:,:,:)
      integer,          intent(in)    :: start(2), count(2), nk
      logical,          intent(in)    :: required
      integer, optional, intent(inout):: nmiss
      integer :: vid, ierr
      ierr = nf90_inq_varid(nc, name, vid)
      if (ierr /= nf90_noerr) then
         if (required) then
            print *, "NoahmpReadRestart: missing required var ", trim(name)
            call NoahmpIO_abort()
         end if
         call note_missing(name, nmiss)
         return
      end if
      ierr = nf90_get_var(nc, vid, arr, start=(/start(1),1,start(2)/), &
                                        count=(/count(1),nk,count(2)/))
      if (ierr /= nf90_noerr) then
         print *, "NoahmpReadRestart: read failed for ", trim(name), ": ", trim(nf90_strerror(ierr))
         call NoahmpIO_abort()
      end if
   end subroutine get3d

   ! Record an optional variable that the checkpoint does not carry. Silent
   ! (and a no-op) unless the caller opted in by passing a counter.
   subroutine note_missing(name, nmiss)
      character(len=*),  intent(in)    :: name
      integer, optional, intent(inout) :: nmiss
      if (.not. present(nmiss)) return
      nmiss = nmiss + 1
      if (.not. urban_missing_warned) &
         print *, "NoahmpReadRestart: absent from checkpoint, keeping cold-start value: ", trim(name)
   end subroutine note_missing

end module NoahmpReadRestartMod
