module NoahmpReadRestartMod

! Read the NoahMP prognostic state back into the NoahmpIO arrays on restart,
! overwriting cold-init state with the checkpointed values for a bitwise restart.
! Optional fields are read only if present in the file and allocated (a missing
! varid is skipped). Layer counts are asserted against the file.
!
! Active SLUCM state and instantaneous WriteLand diagnostics are required.
! Missing fields abort through the host's collective-safe fatal handler; never
! silently combine a restored rural column with a cold-start urban canopy.
! Green-roof state is required only with GROPTION == 1.

   use mpi
   use netcdf
   use Machine, only : kind_noahmp, c_kind_noahmp
   use NoahmpIOVarType
   use NoahmpFatalMod, only : check_nc, NoahmpIO_abort
   ! GROPTION comes from URBPARM.TBL via urban_param_init, which NoahmpUrbanInit
   ! has already run by the time any restart is read. Only referenced inside the
   ! SF_URBAN_PHYSICS == 1 branch below.
   use module_sf_urban, only : groption

   implicit none

   integer, save, private :: ncid

contains

   subroutine NoahmpReadRestart(NoahmpIO, dir, maxblocks)

      implicit none

      type(NoahmpIO_type), intent(inout) :: NoahmpIO
      character(len=*),    intent(in)    :: dir
      integer,             intent(in)    :: maxblocks

      integer :: ierr, start(2), count(2)
      integer :: file_nsoil, file_nsnow
      logical :: do_urban, do_urban_gr, strict_req
      character(len=1)   :: lev_str
      character(len=512) :: filename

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

      end if

      start = (/NoahmpIO%xstart-NoahmpIO%xoffset+1, NoahmpIO%ystart-NoahmpIO%yoffset+1/)
      count = (/NoahmpIO%xend-NoahmpIO%xstart+1,    NoahmpIO%yend-NoahmpIO%ystart+1/)

      strict_req = .true.
      if (associated(NoahmpIO%STRICT_RESTART)) then
         strict_req = (NoahmpIO%STRICT_RESTART /= 0)
      end if
      do_urban = (NoahmpIO%SF_URBAN_PHYSICS == 1)
      do_urban_gr = .false.
      if (do_urban) then
         if (.not. allocated(NoahmpIO%tr_urb2d)) then
            print *, "NoahmpReadRestart: active SLUCM state is not allocated"
            call NoahmpIO_abort()
         end if
         do_urban_gr = (groption == 1)
      end if

      ! --- soil
      call get3d(ncid, "TSLB",  NoahmpIO%TSLB,  start, count, NoahmpIO%NSOIL, .true.)
      call get3d(ncid, "SMOIS", NoahmpIO%SMOIS, start, count, NoahmpIO%NSOIL, .true.)
      call get3d(ncid, "SH2O",  NoahmpIO%SH2O,  start, count, NoahmpIO%NSOIL, .true.)
      if (allocated(NoahmpIO%SMOISEQ)) &
         call get3d(ncid, "SMOISEQ", NoahmpIO%SMOISEQ, start, count, NoahmpIO%NSOIL, strict_req)

      ! --- soil albedo, banded (required in strict mode; legacy fallback when STRICT_RESTART == 0) (#3446)
      call get3d(ncid, "ALBSOILDIRXY", NoahmpIO%ALBSOILDIRXY, start, count, NoahmpIO%NUMRAD, strict_req)
      call get3d(ncid, "ALBSOILDIFXY", NoahmpIO%ALBSOILDIFXY, start, count, NoahmpIO%NUMRAD, strict_req)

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

      ! --- soil-cycle accumulators (mid-cycle carry when SOIL_UPDATE_STEPS>1); required
      ! under strict restart, optional under STRICT_RESTART == 0 for legacy checkpoints.
      call get2d(ncid, "ACC_SSOILXY",  NoahmpIO%ACC_SSOILXY,  start, count, strict_req)
      call get2d(ncid, "ACC_QINSURXY", NoahmpIO%ACC_QINSURXY, start, count, strict_req)
      call get2d(ncid, "ACC_QSEVAXY",  NoahmpIO%ACC_QSEVAXY,  start, count, strict_req)
      call get2d(ncid, "ACC_DWATERXY", NoahmpIO%ACC_DWATERXY, start, count, strict_req)
      call get2d(ncid, "ACC_PRCPXY",   NoahmpIO%ACC_PRCPXY,   start, count, strict_req)
      call get2d(ncid, "ACC_ECANXY",   NoahmpIO%ACC_ECANXY,   start, count, strict_req)
      call get2d(ncid, "ACC_ETRANXY",  NoahmpIO%ACC_ETRANXY,  start, count, strict_req)
      call get2d(ncid, "ACC_EDIRXY",   NoahmpIO%ACC_EDIRXY,   start, count, strict_req)
      call get3d(ncid, "ACC_ETRANIXY", NoahmpIO%ACC_ETRANIXY, start, count, NoahmpIO%NSOIL, strict_req)
      call get2d(ncid, "ACC_GLAFLWXY", NoahmpIO%ACC_GLAFLWXY, start, count, strict_req)

      ! --- optional carbon / lake (required when allocated under strict restart)
      if (allocated(NoahmpIO%LFMASSXY)) call get2d(ncid, "LFMASSXY", NoahmpIO%LFMASSXY, start, count, strict_req)
      if (allocated(NoahmpIO%RTMASSXY)) call get2d(ncid, "RTMASSXY", NoahmpIO%RTMASSXY, start, count, strict_req)
      if (allocated(NoahmpIO%STMASSXY)) call get2d(ncid, "STMASSXY", NoahmpIO%STMASSXY, start, count, strict_req)
      if (allocated(NoahmpIO%WOODXY))   call get2d(ncid, "WOODXY",   NoahmpIO%WOODXY,   start, count, strict_req)
      if (allocated(NoahmpIO%GRAINXY))  call get2d(ncid, "GRAINXY",  NoahmpIO%GRAINXY,  start, count, strict_req)
      if (allocated(NoahmpIO%GDDXY))    call get2d(ncid, "GDDXY",    NoahmpIO%GDDXY,    start, count, strict_req)
      if (allocated(NoahmpIO%WSLAKEXY)) call get2dd(ncid, "WSLAKEXY", NoahmpIO%WSLAKEXY, start, count, strict_req)  ! c_kind_noahmp

      ! --- optional-mode carried state (required when allocated under strict restart;
      ! STRICT_RESTART == 0 allows legacy checkpoints to keep cold-init values).
      if (allocated(NoahmpIO%FASTCPXY)) call get2d (ncid, "FASTCPXY", NoahmpIO%FASTCPXY, start, count, strict_req)
      if (allocated(NoahmpIO%STBLCPXY)) call get2d (ncid, "STBLCPXY", NoahmpIO%STBLCPXY, start, count, strict_req)
      if (allocated(NoahmpIO%PGSXY))    call get2di(ncid, "PGSXY",    NoahmpIO%PGSXY,    start, count, strict_req)
      if (allocated(NoahmpIO%IRNUMSI))  call get2di(ncid, "IRNUMSI",  NoahmpIO%IRNUMSI,  start, count, strict_req)
      if (allocated(NoahmpIO%IRNUMMI))  call get2di(ncid, "IRNUMMI",  NoahmpIO%IRNUMMI,  start, count, strict_req)
      if (allocated(NoahmpIO%IRNUMFI))  call get2di(ncid, "IRNUMFI",  NoahmpIO%IRNUMFI,  start, count, strict_req)
      if (allocated(NoahmpIO%IRWATSI))  call get2d (ncid, "IRWATSI",  NoahmpIO%IRWATSI,  start, count, strict_req)
      if (allocated(NoahmpIO%IRWATMI))  call get2d (ncid, "IRWATMI",  NoahmpIO%IRWATMI,  start, count, strict_req)
      if (allocated(NoahmpIO%IRWATFI))  call get2d (ncid, "IRWATFI",  NoahmpIO%IRWATFI,  start, count, strict_req)
      if (allocated(NoahmpIO%WSURFXY))  call get2d (ncid, "WSURFXY",  NoahmpIO%WSURFXY,  start, count, strict_req)
      if (allocated(NoahmpIO%FSATXY))   call get2d (ncid, "FSATXY",   NoahmpIO%FSATXY,   start, count, strict_req)
      if (allocated(NoahmpIO%SNRDSXY))  call get3d(ncid, "SNRDSXY", NoahmpIO%SNRDSXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%BCPHIXY))  call get3d(ncid, "BCPHIXY", NoahmpIO%BCPHIXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%BCPHOXY))  call get3d(ncid, "BCPHOXY", NoahmpIO%BCPHOXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%OCPHIXY))  call get3d(ncid, "OCPHIXY", NoahmpIO%OCPHIXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%OCPHOXY))  call get3d(ncid, "OCPHOXY", NoahmpIO%OCPHOXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%DUST1XY))  call get3d(ncid, "DUST1XY", NoahmpIO%DUST1XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%DUST2XY))  call get3d(ncid, "DUST2XY", NoahmpIO%DUST2XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%DUST3XY))  call get3d(ncid, "DUST3XY", NoahmpIO%DUST3XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%DUST4XY))  call get3d(ncid, "DUST4XY", NoahmpIO%DUST4XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%DUST5XY))  call get3d(ncid, "DUST5XY", NoahmpIO%DUST5XY, start, count, NoahmpIO%NSNOW, strict_req)
      ! SNICAR freeze rate + mass concentrations: recomputed every step from the
      ! fields above, but only after this restart's first Advance -- restore them
      ! so that first step isn't wrong too.
      if (allocated(NoahmpIO%SNFRXY))          call get3d(ncid, "SNFRXY",          NoahmpIO%SNFRXY,          start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcBCPHIXY)) call get3d(ncid, "MassConcBCPHIXY", NoahmpIO%MassConcBCPHIXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcBCPHOXY)) call get3d(ncid, "MassConcBCPHOXY", NoahmpIO%MassConcBCPHOXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcOCPHIXY)) call get3d(ncid, "MassConcOCPHIXY", NoahmpIO%MassConcOCPHIXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcOCPHOXY)) call get3d(ncid, "MassConcOCPHOXY", NoahmpIO%MassConcOCPHOXY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcDUST1XY)) call get3d(ncid, "MassConcDUST1XY", NoahmpIO%MassConcDUST1XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcDUST2XY)) call get3d(ncid, "MassConcDUST2XY", NoahmpIO%MassConcDUST2XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcDUST3XY)) call get3d(ncid, "MassConcDUST3XY", NoahmpIO%MassConcDUST3XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcDUST4XY)) call get3d(ncid, "MassConcDUST4XY", NoahmpIO%MassConcDUST4XY, start, count, NoahmpIO%NSNOW, strict_req)
      if (allocated(NoahmpIO%MassConcDUST5XY)) call get3d(ncid, "MassConcDUST5XY", NoahmpIO%MassConcDUST5XY, start, count, NoahmpIO%NSNOW, strict_req)

      ! --- urban canopy (SLUCM, SF_URBAN_PHYSICS == 1) ----------------------
      ! Required under strict restart (STRICT_RESTART /= 0); legacy checkpoints
      ! can opt into fallback via STRICT_RESTART == 0.
      if (do_urban) then
         call get2d(ncid, "TR_URB2D", NoahmpIO%tr_urb2d, start, count, required=strict_req)
         call get2d(ncid, "TB_URB2D", NoahmpIO%tb_urb2d, start, count, required=strict_req)
         call get2d(ncid, "TG_URB2D", NoahmpIO%tg_urb2d, start, count, required=strict_req)
         call get2d(ncid, "TC_URB2D", NoahmpIO%tc_urb2d, start, count, required=strict_req)
         call get2d(ncid, "QC_URB2D", NoahmpIO%qc_urb2d, start, count, required=strict_req)
         ! Preserve diagnostics even before the first post-restart step.
         call get2d(ncid, "UC_URB2D", NoahmpIO%uc_urb2d, start, count, required=strict_req)

         call get2d(ncid, "XXXR_URB2D", NoahmpIO%xxxr_urb2d, start, count, required=strict_req)
         call get2d(ncid, "XXXB_URB2D", NoahmpIO%xxxb_urb2d, start, count, required=strict_req)
         call get2d(ncid, "XXXG_URB2D", NoahmpIO%xxxg_urb2d, start, count, required=strict_req)
         call get2d(ncid, "XXXC_URB2D", NoahmpIO%xxxc_urb2d, start, count, required=strict_req)

         ! Thermal-storage memory -- the urban signal. NSOIL == 4 is enforced by
         ! NoahmpUrbanInit, and the file's NSOIL is already asserted above.
         call get3d(ncid, "TRL_URB3D", NoahmpIO%trl_urb3d, start, count, NoahmpIO%NSOIL, required=strict_req)
         call get3d(ncid, "TBL_URB3D", NoahmpIO%tbl_urb3d, start, count, NoahmpIO%NSOIL, required=strict_req)
         call get3d(ncid, "TGL_URB3D", NoahmpIO%tgl_urb3d, start, count, NoahmpIO%NSOIL, required=strict_req)

         ! SFCDIF_URB iteration state (relaxed with WOLD = 0.15); cold start
         ! resets these to 1.0e-4 in NoahmpIOVarInitMod.
         call get2d(ncid, "CMR_SFCDIF", NoahmpIO%cmr_sfcdif, start, count, required=strict_req)
         call get2d(ncid, "CHR_SFCDIF", NoahmpIO%chr_sfcdif, start, count, required=strict_req)
         call get2d(ncid, "CMC_SFCDIF", NoahmpIO%cmc_sfcdif, start, count, required=strict_req)
         call get2d(ncid, "CHC_SFCDIF", NoahmpIO%chc_sfcdif, start, count, required=strict_req)

         call get2d(ncid, "FLXHUMR_URB2D", NoahmpIO%flxhumr_urb2d, start, count, required=strict_req)
         call get2d(ncid, "FLXHUMB_URB2D", NoahmpIO%flxhumb_urb2d, start, count, required=strict_req)
         call get2d(ncid, "FLXHUMG_URB2D", NoahmpIO%flxhumg_urb2d, start, count, required=strict_req)
         call get2d(ncid, "DRELR_URB2D",   NoahmpIO%drelr_urb2d,   start, count, required=strict_req)
         call get2d(ncid, "DRELB_URB2D",   NoahmpIO%drelb_urb2d,   start, count, required=strict_req)
         call get2d(ncid, "DRELG_URB2D",   NoahmpIO%drelg_urb2d,   start, count, required=strict_req)
         ! Previous-step friction velocity and sensible heat flux carried into
         ! compute_sfclayrev_chs_chs2; required to preserve the trajectory.
         call get2d(ncid, "UST_URB2D",     NoahmpIO%ust_urb2d,     start, count, required=strict_req)
         call get2d(ncid, "SH_URB2D",      NoahmpIO%sh_urb2d,      start, count, required=strict_req)
         call get2d(ncid, "AH_URB2D", NoahmpIO%ah_urb2d, start, count, required=strict_req)
         call get2d(ncid, "Q2_URB2D", NoahmpIO%q2_urb2d, start, count, required=strict_req)
         call get2d(ncid, "TH2_URB2D", NoahmpIO%th2_urb2d, start, count, required=strict_req)
         call get2d(ncid, "TS_URB2D", NoahmpIO%ts_urb2d, start, count, required=strict_req)
         call get2d(ncid, "G_URB2D", NoahmpIO%g_urb2d, start, count, required=strict_req)
         call get2d(ncid, "RN_URB2D", NoahmpIO%rn_urb2d, start, count, required=strict_req)
         call get2d(ncid, "LH_URB2D", NoahmpIO%lh_urb2d, start, count, required=strict_req)

         ! Green roof: only prognostic under GROPTION = 1 (module_sf_urban.F90:
         ! 1390-1395), and only written then.
         if (do_urban_gr) then
            call get2d(ncid, "CMCR_URB2D", NoahmpIO%cmcr_urb2d, start, count, required=strict_req)
            call get2d(ncid, "CHGR_SFCDIF", NoahmpIO%chgr_sfcdif, start, count, required=strict_req)
            call get2d(ncid, "CMGR_SFCDIF", NoahmpIO%cmgr_sfcdif, start, count, required=strict_req)
            call get2d(ncid, "TGR_URB2D",  NoahmpIO%tgr_urb2d,  start, count, required=strict_req)
            call get3d(ncid, "TGRL_URB3D", NoahmpIO%tgrl_urb3d, start, count, NoahmpIO%NSOIL, required=strict_req)
            call get3d(ncid, "SMR_URB3D",  NoahmpIO%smr_urb3d,  start, count, NoahmpIO%NSOIL, required=strict_req)
         end if

      end if

      if (NoahmpIO%blkid == (maxblocks-1)) then
         call check_nc(nf90_close(ncid), "close")
      end if

   end subroutine NoahmpReadRestart

   ! helpers

   subroutine get2d(nc, name, arr, start, count, required)
      integer,          intent(in)    :: nc
      character(len=*), intent(in)    :: name
      real(kind=kind_noahmp), intent(inout) :: arr(:,:)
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

   subroutine get3d(nc, name, arr, start, count, nk, required)
      integer,          intent(in)    :: nc
      character(len=*), intent(in)    :: name
      real(kind=kind_noahmp), intent(inout) :: arr(:,:,:)
      integer,          intent(in)    :: start(2), count(2), nk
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
      ierr = nf90_get_var(nc, vid, arr, start=(/start(1),1,start(2)/), &
                                        count=(/count(1),nk,count(2)/))
      if (ierr /= nf90_noerr) then
         print *, "NoahmpReadRestart: read failed for ", trim(name), ": ", trim(nf90_strerror(ierr))
         call NoahmpIO_abort()
      end if
   end subroutine get3d

end module NoahmpReadRestartMod
