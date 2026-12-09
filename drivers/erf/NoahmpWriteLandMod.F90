module NoahmpWriteLandMod

   use mpi
   use netcdf
   use NoahmpIOVarType
   use NoahmpFatalMod, only : check_nc, NoahmpIO_abort

   implicit none

   integer, save, private :: ncid, terrain, snowh, shbxy, evbxy, &
                             vegfra, gvfmin, gvfmax, tsk, emiss, &
                             albsfcdirxy, albsfcdifxy, &
                             savxy, sagxy, pahxy, firaxy, hfx, &
                             lh, grdflx, ghbxy, canhsxy, tslb, smois, &
                             tau_ew, tau_ns, &
                             ! core surface diagnostics
                             t2mvxy, t2mbxy, q2mvxy, q2mbxy, tradxy, &
                             fvegxy, tgvxy, tgbxy, shgxy, shcxy, &
                             evgxy, evcxy, trxy, runsfxy, runsbxy, &
                             ecanxy, edirxy, etranxy, fsaxy, rs, z0, znt, &
                             ! urban tile diagnostics (SF_URBAN_PHYSICS == 1)
                             sh_urb, lh_urb, g_urb, rn_urb, ts_urb, &
                             ust_urb, frc_urb, utype_urb, th2_urb, q2_urb, &
                             tr_urb, tb_urb, tg_urb, tc_urb, qc_urb, uc_urb, ah_urb, &
                             trl_urb, tbl_urb, tgl_urb

contains

   subroutine NoahmpWriteLand(NoahmpIO, filenum, maxblocks)

      implicit none

      type(NoahmpIO_type), intent(inout) :: NoahmpIO
      integer, intent(in) :: filenum, maxblocks

      ! local variables
      integer :: ierr, start(2), count(2), nx, ny, comp2d, nsoil
      character(len=32) :: ts_str   ! wide enough to avoid overflow for large step counts
      character(len=1) :: lev_str
      character(len=100) :: dir, filename
      logical :: ex

      if (NoahmpIO%blkid == 0) then
         write (ts_str, '(I12.5)') filenum   ! zero-pad to >=5 digits, grows for larger counts
         ts_str = adjustl(ts_str)            ! drop leading blanks, keep leading zeros
         write (lev_str, '(I1.1)') NoahmpIO%LEVEL

         dir = "lnd"//trim(ts_str)
         inquire (file=trim(dir), exist=ex)
         if (.not. ex) then
            call execute_command_line("mkdir -p "//trim(dir), exitstat=ierr)
            if (ierr /= 0) then
               print *, "Failed to create directory: ", trim(dir)
               call NoahmpIO_abort()
            end if
         end if

         filename = trim(dir)//"/Level_"//trim(lev_str)//".nc"
         call check_nc(nf90_create(trim(filename), IOR(NF90_CLOBBER, IOR(NF90_NETCDF4, NF90_MPIIO)), &
                       ncid, comm=NoahmpIO%comm, info=MPI_INFO_NULL), "create "//trim(filename))

         ! Define dimensions and variable
         call check_nc(nf90_def_dim(ncid, "NX", NoahmpIO%xsglobal, nx), "def_dim NX")
         call check_nc(nf90_def_dim(ncid, "NY", NoahmpIO%ysglobal, ny), "def_dim NY")
         call check_nc(nf90_def_dim(ncid, "COMP2D", 2, comp2d), "def_dim COMP2D")
         call check_nc(nf90_def_dim(ncid, "NSOIL", NoahmpIO%NSOIL, nsoil), "def_dim NSOIL")
         call check_nc(nf90_def_var(ncid, "TERRAIN", NF90_FLOAT, (/nx, ny/), terrain), "def_var TERRAIN")
         call check_nc(nf90_def_var(ncid, "SNOWH", NF90_FLOAT, (/nx, ny/), snowh), "def_var SNOWH")
         call check_nc(nf90_def_var(ncid, "SHBXY", NF90_FLOAT, (/nx, ny/), shbxy), "def_var SHBXY")
         call check_nc(nf90_def_var(ncid, "EVBXY", NF90_FLOAT, (/nx, ny/), evbxy), "def_var EVBXY")
         call check_nc(nf90_def_var(ncid, "VEGFRA", NF90_FLOAT, (/nx, ny/), vegfra), "def_var VEGFRA")
         call check_nc(nf90_def_var(ncid, "GVFMIN", NF90_FLOAT, (/nx, ny/), gvfmin), "def_var GVFMIN")
         call check_nc(nf90_def_var(ncid, "GVFMAX", NF90_FLOAT, (/nx, ny/), gvfmax), "def_var GVFMAX")
         call check_nc(nf90_def_var(ncid, "TSK", NF90_FLOAT, (/nx, ny/), tsk), "def_var TSK")
         call check_nc(nf90_def_var(ncid, "EMISS", NF90_FLOAT, (/nx, ny/), emiss), "def_var EMISS")
         call check_nc(nf90_def_var(ncid, "ALBSFCDIRXY", NF90_FLOAT, (/nx, comp2d, ny/), albsfcdirxy), "def_var ALBSFCDIRXY")
         call check_nc(nf90_def_var(ncid, "ALBSFCDIFXY", NF90_FLOAT, (/nx, comp2d, ny/), albsfcdifxy), "def_var ALBSFCDIFXY")
         call check_nc(nf90_def_var(ncid, "SAVXY", NF90_FLOAT, (/nx, ny/), savxy), "def_var SAVXY")
         call check_nc(nf90_def_var(ncid, "SAGXY", NF90_FLOAT, (/nx, ny/), sagxy), "def_var SAGXY")
         call check_nc(nf90_def_var(ncid, "PAHXY", NF90_FLOAT, (/nx, ny/), pahxy), "def_var PAHXY")
         call check_nc(nf90_def_var(ncid, "FIRAXY", NF90_FLOAT, (/nx, ny/), firaxy), "def_var FIRAXY")
         call check_nc(nf90_def_var(ncid, "HFX", NF90_FLOAT, (/nx, ny/), hfx), "def_var HFX")
         call check_nc(nf90_def_var(ncid, "LH", NF90_FLOAT, (/nx, ny/), lh), "def_var LH")
         call check_nc(nf90_def_var(ncid, "GRDFLX", NF90_FLOAT, (/nx, ny/), grdflx), "def_var GRDFLX")
         call check_nc(nf90_def_var(ncid, "GHBXY", NF90_FLOAT, (/nx, ny/), ghbxy), "def_var GHBXY")
         call check_nc(nf90_def_var(ncid, "CANHSXY", NF90_FLOAT, (/nx, ny/), canhsxy), "def_var CANHSXY")
         call check_nc(nf90_def_var(ncid, "TSLB", NF90_FLOAT, (/nx, nsoil, ny/), tslb), "def_var TSLB")
         call check_nc(nf90_def_var(ncid, "SMOIS", NF90_FLOAT, (/nx, nsoil, ny/), smois), "def_var SMOIS")
         call check_nc(nf90_def_var(ncid, "TAU_EW", NF90_FLOAT, (/nx, ny/), tau_ew), "def_var TAU_EW")
         call check_nc(nf90_def_var(ncid, "TAU_NS", NF90_FLOAT, (/nx, ny/), tau_ns), "def_var TAU_NS")
         ! core surface diagnostics
         call check_nc(nf90_def_var(ncid, "T2MVXY", NF90_FLOAT, (/nx, ny/), t2mvxy), "def_var T2MVXY")
         call check_nc(nf90_def_var(ncid, "T2MBXY", NF90_FLOAT, (/nx, ny/), t2mbxy), "def_var T2MBXY")
         call check_nc(nf90_def_var(ncid, "Q2MVXY", NF90_FLOAT, (/nx, ny/), q2mvxy), "def_var Q2MVXY")
         call check_nc(nf90_def_var(ncid, "Q2MBXY", NF90_FLOAT, (/nx, ny/), q2mbxy), "def_var Q2MBXY")
         call check_nc(nf90_def_var(ncid, "TRADXY", NF90_FLOAT, (/nx, ny/), tradxy), "def_var TRADXY")
         call check_nc(nf90_def_var(ncid, "FVEGXY", NF90_FLOAT, (/nx, ny/), fvegxy), "def_var FVEGXY")
         call check_nc(nf90_def_var(ncid, "TGVXY", NF90_FLOAT, (/nx, ny/), tgvxy), "def_var TGVXY")
         call check_nc(nf90_def_var(ncid, "TGBXY", NF90_FLOAT, (/nx, ny/), tgbxy), "def_var TGBXY")
         call check_nc(nf90_def_var(ncid, "SHGXY", NF90_FLOAT, (/nx, ny/), shgxy), "def_var SHGXY")
         call check_nc(nf90_def_var(ncid, "SHCXY", NF90_FLOAT, (/nx, ny/), shcxy), "def_var SHCXY")
         call check_nc(nf90_def_var(ncid, "EVGXY", NF90_FLOAT, (/nx, ny/), evgxy), "def_var EVGXY")
         call check_nc(nf90_def_var(ncid, "EVCXY", NF90_FLOAT, (/nx, ny/), evcxy), "def_var EVCXY")
         call check_nc(nf90_def_var(ncid, "TRXY", NF90_FLOAT, (/nx, ny/), trxy), "def_var TRXY")
         call check_nc(nf90_def_var(ncid, "RUNSFXY", NF90_FLOAT, (/nx, ny/), runsfxy), "def_var RUNSFXY")
         call check_nc(nf90_def_var(ncid, "RUNSBXY", NF90_FLOAT, (/nx, ny/), runsbxy), "def_var RUNSBXY")
         call check_nc(nf90_def_var(ncid, "ECANXY", NF90_FLOAT, (/nx, ny/), ecanxy), "def_var ECANXY")
         call check_nc(nf90_def_var(ncid, "EDIRXY", NF90_FLOAT, (/nx, ny/), edirxy), "def_var EDIRXY")
         call check_nc(nf90_def_var(ncid, "ETRANXY", NF90_FLOAT, (/nx, ny/), etranxy), "def_var ETRANXY")
         call check_nc(nf90_def_var(ncid, "FSAXY", NF90_FLOAT, (/nx, ny/), fsaxy), "def_var FSAXY")
         call check_nc(nf90_def_var(ncid, "RS", NF90_FLOAT, (/nx, ny/), rs), "def_var RS")
         call check_nc(nf90_def_var(ncid, "Z0", NF90_FLOAT, (/nx, ny/), z0), "def_var Z0")
         call check_nc(nf90_def_var(ncid, "ZNT", NF90_FLOAT, (/nx, ny/), znt), "def_var ZNT")

         ! Urban tile diagnostics. The blend in NoahmpUrbanDriverMainMod
         ! overwrites HFX/LH/GRDFLX/TSK with tile-weighted values but leaves
         ! FSAXY/FIRAXY as the rural tile's, so the surface energy balance
         ! cannot be closed on an urban cell from the blended fields alone.
         ! RN_URB/SH_URB/LH_URB/G_URB and applied AH_URB2D are urban()'s own
         ! budget terms; FRC_URB2D is the weight the blend used. Together they make
         ! the closure falsifiable -- see plan-slucm-coupling.md section 8.
         ! Guarded on SF_URBAN_PHYSICS == 1 because SLUCM-only arrays such as
         ! UST_URB2D are allocated under SF_URBAN_PHYSICS == 1 (NoahmpIOVarInitMod),
         ! and the value is a namelist global so every rank takes the same branch
         ! of this collective define.
         if ( NoahmpIO%SF_URBAN_PHYSICS == 1 ) then
            call check_nc(nf90_def_var(ncid, "SH_URB2D",  NF90_FLOAT, (/nx, ny/), sh_urb),  "def_var SH_URB2D")
            call check_nc(nf90_def_var(ncid, "LH_URB2D",  NF90_FLOAT, (/nx, ny/), lh_urb),  "def_var LH_URB2D")
            call check_nc(nf90_def_var(ncid, "G_URB2D",   NF90_FLOAT, (/nx, ny/), g_urb),   "def_var G_URB2D")
            call check_nc(nf90_def_var(ncid, "RN_URB2D",  NF90_FLOAT, (/nx, ny/), rn_urb),  "def_var RN_URB2D")
            call check_nc(nf90_def_var(ncid, "TS_URB2D",  NF90_FLOAT, (/nx, ny/), ts_urb),  "def_var TS_URB2D")
            call check_nc(nf90_def_var(ncid, "UST_URB2D", NF90_FLOAT, (/nx, ny/), ust_urb), "def_var UST_URB2D")
            call check_nc(nf90_def_var(ncid, "FRC_URB2D", NF90_FLOAT, (/nx, ny/), frc_urb), "def_var FRC_URB2D")
            call check_nc(nf90_def_var(ncid, "UTYPE_URB2D", NF90_INT, (/nx, ny/), utype_urb), "def_var UTYPE_URB2D")
            call check_nc(nf90_def_var(ncid, "TH2_URB2D", NF90_FLOAT, (/nx, ny/), th2_urb), "def_var TH2_URB2D")
            call check_nc(nf90_def_var(ncid, "Q2_URB2D",  NF90_FLOAT, (/nx, ny/), q2_urb),  "def_var Q2_URB2D")
            call check_nc(nf90_def_var(ncid, "TGL_URB3D", NF90_FLOAT, (/nx, nsoil, ny/), tgl_urb), "def_var TGL_URB3D")
            call check_nc(nf90_def_var(ncid, "TBL_URB3D", NF90_FLOAT, (/nx, nsoil, ny/), tbl_urb), "def_var TBL_URB3D")
            call check_nc(nf90_def_var(ncid, "TRL_URB3D", NF90_FLOAT, (/nx, nsoil, ny/), trl_urb), "def_var TRL_URB3D")
            call check_nc(nf90_def_var(ncid, "AH_URB2D", NF90_FLOAT, (/nx, ny/), ah_urb), "def_var AH_URB2D")
            call check_nc(nf90_put_att(ncid, ah_urb, "units", "W m-2"), "units AH_URB2D")
            call check_nc(nf90_def_var(ncid, "UC_URB2D", NF90_FLOAT, (/nx, ny/), uc_urb), "def_var UC_URB2D")
            call check_nc(nf90_def_var(ncid, "QC_URB2D", NF90_FLOAT, (/nx, ny/), qc_urb), "def_var QC_URB2D")
            call check_nc(nf90_def_var(ncid, "TC_URB2D", NF90_FLOAT, (/nx, ny/), tc_urb), "def_var TC_URB2D")
            call check_nc(nf90_def_var(ncid, "TG_URB2D", NF90_FLOAT, (/nx, ny/), tg_urb), "def_var TG_URB2D")
            call check_nc(nf90_def_var(ncid, "TB_URB2D", NF90_FLOAT, (/nx, ny/), tb_urb), "def_var TB_URB2D")
            call check_nc(nf90_def_var(ncid, "TR_URB2D", NF90_FLOAT, (/nx, ny/), tr_urb), "def_var TR_URB2D")
         end if

         call check_nc(nf90_enddef(ncid), "enddef")
      end if

      ! Select portion to write
      start = (/NoahmpIO%xstart-NoahmpIO%xoffset+1, NoahmpIO%ystart-NoahmpIO%yoffset+1/)
      count = (/NoahmpIO%xend-NoahmpIO%xstart+1, NoahmpIO%yend-NoahmpIO%ystart+1/)

      ! Write data
      call check_nc(nf90_put_var(ncid, terrain, NoahmpIO%TERRAIN, start=start, count=count), "put_var TERRAIN")
      call check_nc(nf90_put_var(ncid, snowh, NoahmpIO%SNOWH, start=start, count=count), "put_var SNOWH")
      call check_nc(nf90_put_var(ncid, shbxy, NoahmpIO%SHBXY, start=start, count=count), "put_var SHBXY")
      call check_nc(nf90_put_var(ncid, evbxy, NoahmpIO%EVBXY, start=start, count=count), "put_var EVBXY")
      call check_nc(nf90_put_var(ncid, vegfra, NoahmpIO%VEGFRA, start=start, count=count), "put_var VEGFRA")
      call check_nc(nf90_put_var(ncid, gvfmin, NoahmpIO%GVFMIN, start=start, count=count), "put_var GVFMIN")
      call check_nc(nf90_put_var(ncid, gvfmax, NoahmpIO%GVFMAX, start=start, count=count), "put_var GVFMAX")
      call check_nc(nf90_put_var(ncid, tsk, NoahmpIO%TSK, start=start, count=count), "put_var TSK")
      call check_nc(nf90_put_var(ncid, emiss, NoahmpIO%EMISS, start=start, count=count), "put_var EMISS")
      call check_nc(nf90_put_var(ncid, albsfcdirxy, NoahmpIO%ALBSFCDIRXY, start=(/start(1), 1, start(2)/), &
                                                                   count=(/count(1), 2, count(2)/)), "put_var ALBSFCDIRXY")
      call check_nc(nf90_put_var(ncid, albsfcdifxy, NoahmpIO%ALBSFCDIFXY, start=(/start(1), 1, start(2)/), &
                                                                   count=(/count(1), 2, count(2)/)), "put_var ALBSFCDIFXY")
      call check_nc(nf90_put_var(ncid, savxy, NoahmpIO%SAVXY, start=start, count=count), "put_var SAVXY")
      call check_nc(nf90_put_var(ncid, sagxy, NoahmpIO%SAGXY, start=start, count=count), "put_var SAGXY")
      call check_nc(nf90_put_var(ncid, pahxy, NoahmpIO%PAHXY, start=start, count=count), "put_var PAHXY")
      call check_nc(nf90_put_var(ncid, firaxy, NoahmpIO%FIRAXY, start=start, count=count), "put_var FIRAXY")
      call check_nc(nf90_put_var(ncid, hfx, NoahmpIO%HFX, start=start, count=count), "put_var HFX")
      call check_nc(nf90_put_var(ncid, lh, NoahmpIO%LH, start=start, count=count), "put_var LH")
      call check_nc(nf90_put_var(ncid, grdflx, NoahmpIO%GRDFLX, start=start, count=count), "put_var GRDFLX")
      call check_nc(nf90_put_var(ncid, ghbxy, NoahmpIO%GHBXY, start=start, count=count), "put_var GHBXY")
      call check_nc(nf90_put_var(ncid, canhsxy, NoahmpIO%CANHSXY, start=start, count=count), "put_var CANHSXY")
      call check_nc(nf90_put_var(ncid, tslb, NoahmpIO%TSLB, start=(/start(1), 1, start(2)/), &
                                                     count=(/count(1), NoahmpIO%NSOIL, count(2)/)), "put_var TSLB")
      call check_nc(nf90_put_var(ncid, smois, NoahmpIO%SMOIS, start=(/start(1), 1, start(2)/), &
                                                       count=(/count(1), NoahmpIO%NSOIL, count(2)/)), "put_var SMOIS")
      call check_nc(nf90_put_var(ncid, tau_ew, NoahmpIO%TAU_EW, start=start, count=count), "put_var TAU_EW")
      call check_nc(nf90_put_var(ncid, tau_ns, NoahmpIO%TAU_NS, start=start, count=count), "put_var TAU_NS")
      ! core surface diagnostics
      call check_nc(nf90_put_var(ncid, t2mvxy, NoahmpIO%T2MVXY, start=start, count=count), "put_var T2MVXY")
      call check_nc(nf90_put_var(ncid, t2mbxy, NoahmpIO%T2MBXY, start=start, count=count), "put_var T2MBXY")
      call check_nc(nf90_put_var(ncid, q2mvxy, NoahmpIO%Q2MVXY, start=start, count=count), "put_var Q2MVXY")
      call check_nc(nf90_put_var(ncid, q2mbxy, NoahmpIO%Q2MBXY, start=start, count=count), "put_var Q2MBXY")
      call check_nc(nf90_put_var(ncid, tradxy, NoahmpIO%TRADXY, start=start, count=count), "put_var TRADXY")
      call check_nc(nf90_put_var(ncid, fvegxy, NoahmpIO%FVEGXY, start=start, count=count), "put_var FVEGXY")
      call check_nc(nf90_put_var(ncid, tgvxy, NoahmpIO%TGVXY, start=start, count=count), "put_var TGVXY")
      call check_nc(nf90_put_var(ncid, tgbxy, NoahmpIO%TGBXY, start=start, count=count), "put_var TGBXY")
      call check_nc(nf90_put_var(ncid, shgxy, NoahmpIO%SHGXY, start=start, count=count), "put_var SHGXY")
      call check_nc(nf90_put_var(ncid, shcxy, NoahmpIO%SHCXY, start=start, count=count), "put_var SHCXY")
      call check_nc(nf90_put_var(ncid, evgxy, NoahmpIO%EVGXY, start=start, count=count), "put_var EVGXY")
      call check_nc(nf90_put_var(ncid, evcxy, NoahmpIO%EVCXY, start=start, count=count), "put_var EVCXY")
      call check_nc(nf90_put_var(ncid, trxy, NoahmpIO%TRXY, start=start, count=count), "put_var TRXY")
      call check_nc(nf90_put_var(ncid, runsfxy, NoahmpIO%RUNSFXY, start=start, count=count), "put_var RUNSFXY")
      call check_nc(nf90_put_var(ncid, runsbxy, NoahmpIO%RUNSBXY, start=start, count=count), "put_var RUNSBXY")
      call check_nc(nf90_put_var(ncid, ecanxy, NoahmpIO%ECANXY, start=start, count=count), "put_var ECANXY")
      call check_nc(nf90_put_var(ncid, edirxy, NoahmpIO%EDIRXY, start=start, count=count), "put_var EDIRXY")
      call check_nc(nf90_put_var(ncid, etranxy, NoahmpIO%ETRANXY, start=start, count=count), "put_var ETRANXY")
      call check_nc(nf90_put_var(ncid, fsaxy, NoahmpIO%FSAXY, start=start, count=count), "put_var FSAXY")
      call check_nc(nf90_put_var(ncid, rs, NoahmpIO%RS, start=start, count=count), "put_var RS")
      call check_nc(nf90_put_var(ncid, z0, NoahmpIO%Z0, start=start, count=count), "put_var Z0")
      call check_nc(nf90_put_var(ncid, znt, NoahmpIO%ZNT, start=start, count=count), "put_var ZNT")

      if ( NoahmpIO%SF_URBAN_PHYSICS == 1 ) then
         call check_nc(nf90_put_var(ncid, sh_urb,  NoahmpIO%sh_urb2d,  start=start, count=count), "put_var SH_URB2D")
         call check_nc(nf90_put_var(ncid, lh_urb,  NoahmpIO%lh_urb2d,  start=start, count=count), "put_var LH_URB2D")
         call check_nc(nf90_put_var(ncid, g_urb,   NoahmpIO%g_urb2d,   start=start, count=count), "put_var G_URB2D")
         call check_nc(nf90_put_var(ncid, rn_urb,  NoahmpIO%rn_urb2d,  start=start, count=count), "put_var RN_URB2D")
         call check_nc(nf90_put_var(ncid, ts_urb,  NoahmpIO%ts_urb2d,  start=start, count=count), "put_var TS_URB2D")
         call check_nc(nf90_put_var(ncid, ust_urb, NoahmpIO%ust_urb2d, start=start, count=count), "put_var UST_URB2D")
         call check_nc(nf90_put_var(ncid, frc_urb, NoahmpIO%frc_urb2d, start=start, count=count), "put_var FRC_URB2D")
         call check_nc(nf90_put_var(ncid, utype_urb, NoahmpIO%utype_urb2d, start=start, count=count), "put_var UTYPE_URB2D")
         call check_nc(nf90_put_var(ncid, th2_urb, NoahmpIO%th2_urb2d, start=start, count=count), "put_var TH2_URB2D")
         call check_nc(nf90_put_var(ncid, q2_urb,  NoahmpIO%q2_urb2d,  start=start, count=count), "put_var Q2_URB2D")
         call check_nc(nf90_put_var(ncid, tgl_urb, NoahmpIO%tgl_urb3d, start=(/start(1), 1, start(2)/), &
                       count=(/count(1), NoahmpIO%NSOIL, count(2)/)), "put_var TGL_URB3D")
         call check_nc(nf90_put_var(ncid, tbl_urb, NoahmpIO%tbl_urb3d, start=(/start(1), 1, start(2)/), &
                       count=(/count(1), NoahmpIO%NSOIL, count(2)/)), "put_var TBL_URB3D")
         call check_nc(nf90_put_var(ncid, trl_urb, NoahmpIO%trl_urb3d, start=(/start(1), 1, start(2)/), &
                       count=(/count(1), NoahmpIO%NSOIL, count(2)/)), "put_var TRL_URB3D")
         call check_nc(nf90_put_var(ncid, ah_urb, NoahmpIO%ah_urb2d, start=start, count=count), "put_var AH_URB2D")
         call check_nc(nf90_put_var(ncid, uc_urb, NoahmpIO%uc_urb2d, start=start, count=count), "put_var UC_URB2D")
         call check_nc(nf90_put_var(ncid, qc_urb, NoahmpIO%qc_urb2d, start=start, count=count), "put_var QC_URB2D")
         call check_nc(nf90_put_var(ncid, tc_urb, NoahmpIO%tc_urb2d, start=start, count=count), "put_var TC_URB2D")
         call check_nc(nf90_put_var(ncid, tg_urb, NoahmpIO%tg_urb2d, start=start, count=count), "put_var TG_URB2D")
         call check_nc(nf90_put_var(ncid, tb_urb, NoahmpIO%tb_urb2d, start=start, count=count), "put_var TB_URB2D")
         call check_nc(nf90_put_var(ncid, tr_urb, NoahmpIO%tr_urb2d, start=start, count=count), "put_var TR_URB2D")
      end if

      if (NoahmpIO%blkid == (maxblocks-1)) then
         call check_nc(nf90_close(ncid), "close")
      end if

   end subroutine NoahmpWriteLand

end module NoahmpWriteLandMod
