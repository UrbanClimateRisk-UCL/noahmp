! ===========================================================================
! test_io_restart_urban -- urban (SLUCM) checkpoint/restart round-trip.
!
! Covers the urban half of NoahmpWriteRestartMod / NoahmpReadRestartMod added
! for dev/plan-slucm-coupling.md section 6 Phase 2 item 9 / section 8.10.
! test_io_restart covers the Noah-MP set; this file covers what that one cannot,
! because io_setup_block leaves SF_URBAN_PHYSICS = 0:
!
!   * the urban prognostics round-trip BIT-EXACTLY;
!   * the whole urban block is GATED on SF_URBAN_PHYSICS == 1, so a non-urban
!     run's checkpoint is byte-for-byte what it was before urban restart I/O
!     existed (asserted by variable ABSENCE, not just by "it still works");
!   * the green-roof set (CMCR/TGR/TGRL/SMR) appears only under GROPTION == 1;
!   * missing active state or diagnostics abort through NoahmpIO_abort, including
!     legacy files with no urban state; inactive green-roof fields are optional.
!
! Selectors: roundtrip (default), greenroof, gate, qc_preserve; expected-fatal
! selectors legacy, missing, missing3d, missing_diag, missing_gr, missing_gr_coeff.
! Missing-field fixtures rename ONE variable in an otherwise complete file.
! Single-rank NetCDF; the linked test handler proves use of the host fatal path.
! ===========================================================================
program test_io_restart_urban

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
  use netcdf
  use Machine,               only : kind_noahmp
  use NoahmpIOVarType,       only : NoahmpIO_type
  use NoahmpIOVarInitMod,    only : NoahmpIOVarInitDefault
  use NoahmpWriteRestartMod, only : NoahmpWriteRestart
  use NoahmpReadRestartMod,  only : NoahmpReadRestart
  use NoahmpUrbanDriverMainMod, only : NoahmpUrbanInit
  use module_sf_urban,       only : groption
  use NoahmpTestIOSupport

  implicit none

  ! visit modes for the single-source-of-truth state list
  integer, parameter :: FILL = 1, ZERO = 2, CHECK = 3

  type(NoahmpIO_type), pointer :: blk
  integer :: comm, ncid, vid
  character(len=32) :: missing_var
  integer, parameter :: NX = 4, NY = 3, NSOIL = 4, NSNOW = 3
  character(len=32)  :: which
  character(len=64)  :: dir

  call get_command_argument(1, which)
  if (len_trim(which) == 0) which = "roundtrip"

  call tio_reset()
  call tio_mpi_init(comm)
  call io_setup_block(blk, level=0, blkid=0, nblocks=1, nx=NX, ny=NY, &
                      nsoil=NSOIL, nsnow=NSNOW, comm=comm)

  select case (trim(which))

  case ("roundtrip", "greenroof")
     if (trim(which) == "greenroof") then
        groption = 1
        dir      = "rst_urban_greenroof"
     else
        groption = 0
        dir      = "rst_urban_roundtrip"
     end if
     call enable_urban(blk)

     call visit_urban(blk, FILL)
     call NoahmpWriteRestart(blk, trim(dir), 1)

     ! File contract: the urban set is present, tagged, and the green-roof set
     ! tracks GROPTION.
     call expect_attr_i(trim(dir), "SF_URBAN_PHYSICS", 1)
     call expect_var(trim(dir), "TR_URB2D",      .true.)
     call expect_var(trim(dir), "TRL_URB3D",     .true.)
     call expect_var(trim(dir), "CHC_SFCDIF",    .true.)
     call expect_var(trim(dir), "DRELG_URB2D",   .true.)
     call expect_var(trim(dir), "UST_URB2D",     .true.)
     call expect_var(trim(dir), "SH_URB2D",      .true.)
     call expect_var(trim(dir), "AH_URB2D", .true.)
     call expect_var(trim(dir), "Q2_URB2D", .true.)
     call expect_var(trim(dir), "TH2_URB2D", .true.)
     call expect_var(trim(dir), "TS_URB2D", .true.)
     call expect_var(trim(dir), "G_URB2D", .true.)
     call expect_var(trim(dir), "RN_URB2D", .true.)
     call expect_var(trim(dir), "LH_URB2D", .true.)
     call expect_var(trim(dir), "CMCR_URB2D",    groption == 1)
     call expect_var(trim(dir), "SMR_URB3D",     groption == 1)
     call expect_var(trim(dir), "CHGR_SFCDIF", groption == 1)
     call expect_var(trim(dir), "CMGR_SFCDIF", groption == 1)

     ! Wipe, restore, require bit-exact recovery.
     call visit_urban(blk, ZERO)
     call NoahmpReadRestart(blk, trim(dir), 1)
     call visit_urban(blk, CHECK)

     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban ("//trim(which)//")")

  case ("gate")
     ! Urban arrays allocated but the scheme off: nothing urban may be written.
     dir = "rst_urban_gate"
     groption = 0
     call enable_urban(blk)
     blk%SF_URBAN_PHYSICS = 0

     call NoahmpWriteRestart(blk, trim(dir), 1)

     ! Byte-unchanged means the tag attribute is absent too, not just zero.
     call expect_attr_absent(trim(dir), "SF_URBAN_PHYSICS")
     call expect_var(trim(dir), "TR_URB2D",      .false.)
     call expect_var(trim(dir), "TB_URB2D",      .false.)
     call expect_var(trim(dir), "TG_URB2D",      .false.)
     call expect_var(trim(dir), "TC_URB2D",      .false.)
     call expect_var(trim(dir), "QC_URB2D",      .false.)
     call expect_var(trim(dir), "UC_URB2D",      .false.)
     call expect_var(trim(dir), "XXXC_URB2D",    .false.)
     call expect_var(trim(dir), "TRL_URB3D",     .false.)
     call expect_var(trim(dir), "TBL_URB3D",     .false.)
     call expect_var(trim(dir), "TGL_URB3D",     .false.)
     call expect_var(trim(dir), "CMR_SFCDIF",    .false.)
     call expect_var(trim(dir), "FLXHUMR_URB2D", .false.)
     call expect_var(trim(dir), "DRELR_URB2D",   .false.)
     call expect_var(trim(dir), "UST_URB2D",     .false.)
     call expect_var(trim(dir), "SH_URB2D",      .false.)
     call expect_var(trim(dir), "AH_URB2D", .false.)
     call expect_var(trim(dir), "Q2_URB2D", .false.)
     call expect_var(trim(dir), "TH2_URB2D", .false.)
     call expect_var(trim(dir), "TS_URB2D", .false.)
     call expect_var(trim(dir), "G_URB2D", .false.)
     call expect_var(trim(dir), "RN_URB2D", .false.)
     call expect_var(trim(dir), "LH_URB2D", .false.)
     call expect_var(trim(dir), "CMCR_URB2D",    .false.)
     ! ... and the Noah-MP set is of course still there.
     call expect_var(trim(dir), "TSLB",          .true.)

     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban (gate)")

  case ("legacy", "missing", "missing3d", "missing_diag", "missing_gr", "missing_gr_coeff")
     dir = "rst_urban_"//trim(which)
     groption = 0
     if (trim(which) == "missing_gr" .or. trim(which) == "missing_gr_coeff") groption = 1
     call enable_urban(blk)
     call visit_urban(blk, FILL)
     if (trim(which) == "legacy") blk%SF_URBAN_PHYSICS = 0
     call NoahmpWriteRestart(blk, trim(dir), 1)
     blk%SF_URBAN_PHYSICS = 1

     select case (trim(which))
     case ("legacy")
        missing_var = "TR_URB2D"
     case ("missing")
        missing_var = "TR_URB2D"
     case ("missing3d")
        missing_var = "TRL_URB3D"
     case ("missing_diag")
        missing_var = "LH_URB2D"
     case ("missing_gr")
        missing_var = "SMR_URB3D"
     case ("missing_gr_coeff")
        missing_var = "CMGR_SFCDIF"
     end select
     if (trim(which) /= "legacy") then
        call ncchk(nf90_open(trim(dir)//"/Level_0.nc", NF90_WRITE, ncid), "open missing-field fixture")
        call ncchk(nf90_redef(ncid), "redef fixture")
        call ncchk(nf90_inq_varid(ncid, trim(missing_var), vid), "find fixture variable")
        call ncchk(nf90_rename_var(ncid, vid, "REMOVED_"//trim(missing_var)), "rename fixture variable")
        call ncchk(nf90_enddef(ncid), "enddef fixture")
        call ncchk(nf90_close(ncid), "close fixture")
     endif
     call NoahmpReadRestart(blk, trim(dir), 1)
     write(0,'(A)') "test_io_restart_urban: missing required field did NOT abort"
     call tio_mpi_finalize()
     call exit(1)

  case ("legacy_nonstrict")
     ! With STRICT_RESTART == 0, legacy checkpoints lacking urban state and
     ! banded soil albedo are permitted to fall back to cold-init values.
     dir = "rst_urban_legacy_nonstrict"
     groption = 0
     call enable_urban(blk)
     blk%SF_URBAN_PHYSICS = 0
     call NoahmpWriteRestart(blk, trim(dir), 1)
     ! Also strip ALBSOILDIRXY to exercise non-urban legacy fallback.
     call ncchk(nf90_open(trim(dir)//"/Level_0.nc", NF90_WRITE, ncid), "open nonstrict fixture")
     call ncchk(nf90_redef(ncid), "redef nonstrict fixture")
     call ncchk(nf90_inq_varid(ncid, "ALBSOILDIRXY", vid), "find ALBSOILDIRXY")
     call ncchk(nf90_rename_var(ncid, vid, "REMOVED_ALBSOILDIRXY"), "rename ALBSOILDIRXY")
     call ncchk(nf90_enddef(ncid), "enddef nonstrict fixture")
     call ncchk(nf90_close(ncid), "close nonstrict fixture")
     blk%SF_URBAN_PHYSICS = 1
     blk%STRICT_RESTART = 0
     blk%tr_urb2d = 299.5_kind_noahmp
     call NoahmpReadRestart(blk, trim(dir), 1)
     call tio_expect(all(blk%tr_urb2d == 299.5_kind_noahmp), &
          "non-strict legacy restart preserves pre-existing cold-init TR_URB2D")
     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban (legacy_nonstrict)")

  case ("missing_albsoil")
     ! Under default STRICT_RESTART == 1, missing ALBSOILDIRXY must abort.
     dir = "rst_urban_missing_albsoil"
     groption = 0
     call enable_urban(blk)
     call visit_urban(blk, FILL)
     call NoahmpWriteRestart(blk, trim(dir), 1)
     call ncchk(nf90_open(trim(dir)//"/Level_0.nc", NF90_WRITE, ncid), "open albsoil fixture")
     call ncchk(nf90_redef(ncid), "redef albsoil fixture")
     call ncchk(nf90_inq_varid(ncid, "ALBSOILDIRXY", vid), "find ALBSOILDIRXY")
     call ncchk(nf90_rename_var(ncid, vid, "REMOVED_ALBSOILDIRXY"), "rename ALBSOILDIRXY")
     call ncchk(nf90_enddef(ncid), "enddef albsoil fixture")
     call ncchk(nf90_close(ncid), "close albsoil fixture")
     call NoahmpReadRestart(blk, trim(dir), 1)
     write(0,'(A)') "test_io_restart_urban: missing required field did NOT abort"
     call tio_mpi_finalize()
     call exit(1)

  case ("qc_preserve")
     ! Verify urban_var_init seeds QC_URB2D = 0.01 on cold start (restart=.false.,
     ! including overwriting NaN) and preserves restored QC_URB2D bit-exactly on
     ! restart (restart=.true.) across every cell in the tile.
     block
        integer :: ii, jj
        real(kind=kind_noahmp), parameter :: qc_cold = 0.01_kind_noahmp
        real(kind=kind_noahmp), parameter :: qc_rest = 0.0145_kind_noahmp
        logical :: ok_cold, ok_rest

        groption = 0
        call enable_urban(blk)
        allocate(blk%its, blk%ite, blk%jts, blk%jte)
        blk%its = blk%XSTART; blk%ite = blk%XEND
        blk%jts = blk%YSTART; blk%jte = blk%YEND
        blk%ISURBAN_TABLE = 13
        blk%USE_WUDAPT_LCZ = 0
        blk%urban_z0c_scale  = 1.0_kind_noahmp
        blk%urban_z0hc_scale = 1.0_kind_noahmp
        blk%IVGTYP = 13
        blk%TSK    = 300.0_kind_noahmp
        blk%TSLB   = 295.0_kind_noahmp
        blk%TMN    = 290.0_kind_noahmp
        blk%SMOIS  = 0.25_kind_noahmp
        blk%frc_urb2d = 0.6_kind_noahmp
        blk%hgt_urb2d = 0.0_kind_noahmp

        blk%restart_flag = .false.
        blk%qc_urb2d = ieee_value(0.0_kind_noahmp, ieee_quiet_nan)
        call NoahmpUrbanInit(blk)
        ok_cold = .true.
        do jj = blk%YSTART, blk%YEND
           do ii = blk%XSTART, blk%XEND
              if (.not. ieee_is_finite(blk%qc_urb2d(ii, jj)) .or. &
                  blk%qc_urb2d(ii, jj) /= qc_cold) ok_cold = .false.
           end do
        end do
        call tio_expect(ok_cold, "cold start seeds finite QC_URB2D=0.01 over all cells")

        blk%restart_flag = .true.
        blk%qc_urb2d = qc_rest
        call NoahmpUrbanInit(blk)
        ok_rest = .true.
        do jj = blk%YSTART, blk%YEND
           do ii = blk%XSTART, blk%XEND
              if (.not. ieee_is_finite(blk%qc_urb2d(ii, jj)) .or. &
                  blk%qc_urb2d(ii, jj) /= qc_rest) ok_rest = .false.
           end do
        end do
        call tio_expect(ok_rest, "restart preserves finite QC_URB2D bit-exactly over all cells")
     end block

     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban (qc_preserve)")

  case default
     write(0,'(A)') "test_io_restart_urban: unknown selector '"//trim(which)//"'"
     call exit(2)
  end select

contains

  ! Turn the urban tile on and let the production initialiser allocate the urban
  ! arrays with the production bounds.
  subroutine enable_urban(b)
    type(NoahmpIO_type), intent(inout) :: b
    b%SF_URBAN_PHYSICS = 1
    call NoahmpIOVarInitDefault(b)
    call tio_expect(allocated(b%tr_urb2d),   "urban 2-D state allocated")
    call tio_expect(allocated(b%trl_urb3d),  "urban 3-D state allocated")
    call tio_expect(allocated(b%cmr_sfcdif), "SFCDIF_URB state allocated")
    call tio_expect(allocated(b%cmcr_urb2d), "green-roof state allocated")
  end subroutine enable_urban

  ! Distinct per-(variable,index) tags: a writer/reader that transposes two
  ! variables fails, not just one that drops a value.
  pure function expr_r(tag, i, k, j) result(v)
    integer, intent(in) :: tag, i, k, j
    real(kind=kind_noahmp) :: v
    v = real(tag*100000 + i*1000 + k*100 + j, kind_noahmp)
  end function expr_r

  ! One list, three behaviors, so the set can never drift between fill and check.
  ! Mirrors the section 8.10 enumeration exactly; the green-roof tail is visited
  ! only under GROPTION == 1, matching the writer.
  subroutine visit_urban(b, mode)
    type(NoahmpIO_type), intent(inout) :: b
    integer,             intent(in)    :: mode

    call op2d(b%tr_urb2d,  201, mode, "tr_urb2d")
    call op2d(b%tb_urb2d,  202, mode, "tb_urb2d")
    call op2d(b%tg_urb2d,  203, mode, "tg_urb2d")
    call op2d(b%tc_urb2d,  204, mode, "tc_urb2d")
    call op2d(b%qc_urb2d,  205, mode, "qc_urb2d")
    call op2d(b%uc_urb2d,  206, mode, "uc_urb2d")     ! diagnostic; continuity only

    call op2d(b%xxxr_urb2d, 207, mode, "xxxr_urb2d")
    call op2d(b%xxxb_urb2d, 208, mode, "xxxb_urb2d")
    call op2d(b%xxxg_urb2d, 209, mode, "xxxg_urb2d")
    call op2d(b%xxxc_urb2d, 210, mode, "xxxc_urb2d")

    call op3d(b%trl_urb3d, 211, mode, "trl_urb3d")
    call op3d(b%tbl_urb3d, 212, mode, "tbl_urb3d")
    call op3d(b%tgl_urb3d, 213, mode, "tgl_urb3d")

    call op2d(b%cmr_sfcdif, 214, mode, "cmr_sfcdif")
    call op2d(b%chr_sfcdif, 215, mode, "chr_sfcdif")
    call op2d(b%cmc_sfcdif, 216, mode, "cmc_sfcdif")
    call op2d(b%chc_sfcdif, 217, mode, "chc_sfcdif")

    call op2d(b%flxhumr_urb2d, 218, mode, "flxhumr_urb2d")
    call op2d(b%flxhumb_urb2d, 219, mode, "flxhumb_urb2d")
    call op2d(b%flxhumg_urb2d, 220, mode, "flxhumg_urb2d")
    call op2d(b%drelr_urb2d,   221, mode, "drelr_urb2d")
    call op2d(b%drelb_urb2d,   222, mode, "drelb_urb2d")
    call op2d(b%drelg_urb2d,   223, mode, "drelg_urb2d")
    call op2d(b%ust_urb2d,     228, mode, "ust_urb2d")
    call op2d(b%sh_urb2d,      229, mode, "sh_urb2d")
    call op2d(b%lh_urb2d, 230, mode, "lh_urb2d")
    call op2d(b%rn_urb2d, 231, mode, "rn_urb2d")
    call op2d(b%g_urb2d, 232, mode, "g_urb2d")
    call op2d(b%ts_urb2d, 233, mode, "ts_urb2d")
    call op2d(b%th2_urb2d, 234, mode, "th2_urb2d")
    call op2d(b%q2_urb2d, 235, mode, "q2_urb2d")
    call op2d(b%ah_urb2d, 236, mode, "ah_urb2d")

    if (groption == 1) then
       call op2d(b%cmcr_urb2d, 224, mode, "cmcr_urb2d")
       call op2d(b%cmgr_sfcdif, 237, mode, "cmgr_sfcdif")
       call op2d(b%chgr_sfcdif, 238, mode, "chgr_sfcdif")
       call op2d(b%tgr_urb2d,  225, mode, "tgr_urb2d")
       call op3d(b%tgrl_urb3d, 226, mode, "tgrl_urb3d")
       call op3d(b%smr_urb3d,  227, mode, "smr_urb3d")
    end if
  end subroutine visit_urban

  subroutine op3d(arr, tag, mode, name)
    real(kind=kind_noahmp), intent(inout) :: arr(:,:,:)
    integer,      intent(in) :: tag, mode
    character(*), intent(in) :: name
    integer :: i, k, j
    do j = 1, size(arr,3)
       do k = 1, size(arr,2)
          do i = 1, size(arr,1)
             select case (mode)
             case (FILL);  arr(i,k,j) = expr_r(tag,i,k,j)
             case (ZERO);  arr(i,k,j) = 0.0_kind_noahmp
             case (CHECK)
                if (arr(i,k,j) /= expr_r(tag,i,k,j)) call fail3(name, i, k, j)
             end select
          end do
       end do
    end do
  end subroutine op3d

  subroutine op2d(arr, tag, mode, name)
    real(kind=kind_noahmp), intent(inout) :: arr(:,:)
    integer,      intent(in) :: tag, mode
    character(*), intent(in) :: name
    integer :: i, j
    do j = 1, size(arr,2)
       do i = 1, size(arr,1)
          select case (mode)
          case (FILL);  arr(i,j) = expr_r(tag,i,0,j)
          case (ZERO);  arr(i,j) = 0.0_kind_noahmp
          case (CHECK)
             if (arr(i,j) /= expr_r(tag,i,0,j)) call fail3(name, i, 0, j)
          end select
       end do
    end do
  end subroutine op2d

  subroutine fail3(name, i, k, j)
    character(*), intent(in) :: name
    integer,      intent(in) :: i, k, j
    call tio_expect(.false., "urban restart roundtrip mismatch: "//trim(name))
    write(0,'(A,A,A,I0,A,I0,A,I0,A)') "    (", trim(name), " at [", i, ",", k, ",", j, "])"
  end subroutine fail3

  ! Reopen the checkpoint serially and assert a variable's presence/absence.
  subroutine expect_var(d, name, want)
    character(*), intent(in) :: d, name
    logical,      intent(in) :: want
    integer :: ncid, vid, ierr
    logical :: got
    call ncchk(nf90_open(trim(d)//"/Level_0.nc", NF90_NOWRITE, ncid), "reopen checkpoint")
    ierr = nf90_inq_varid(ncid, name, vid)
    got  = (ierr == nf90_noerr)
    if (want) then
       call tio_expect(got, "checkpoint carries "//trim(name))
    else
       call tio_expect(.not. got, "checkpoint must NOT carry "//trim(name))
    end if
    call ncchk(nf90_close(ncid), "close checkpoint")
  end subroutine expect_var

  subroutine expect_attr_i(d, name, want)
    character(*), intent(in) :: d, name
    integer,      intent(in) :: want
    integer :: ncid, got
    call ncchk(nf90_open(trim(d)//"/Level_0.nc", NF90_NOWRITE, ncid), "reopen checkpoint")
    call ncchk(nf90_get_att(ncid, NF90_GLOBAL, name, got), "get "//trim(name)//" attr")
    call tio_expect_eq_i(got, want, "checkpoint "//trim(name)//" attribute")
    call ncchk(nf90_close(ncid), "close checkpoint")
  end subroutine expect_attr_i

  subroutine expect_attr_absent(d, name)
    character(*), intent(in) :: d, name
    integer :: ncid, got, ierr
    call ncchk(nf90_open(trim(d)//"/Level_0.nc", NF90_NOWRITE, ncid), "reopen checkpoint")
    ierr = nf90_get_att(ncid, NF90_GLOBAL, name, got)
    call tio_expect(ierr /= nf90_noerr, "checkpoint must NOT carry attribute "//trim(name))
    call ncchk(nf90_close(ncid), "close checkpoint")
  end subroutine expect_attr_absent

end program test_io_restart_urban
