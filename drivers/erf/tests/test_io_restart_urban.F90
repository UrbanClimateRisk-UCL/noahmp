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
!   * reading a checkpoint that predates urban restart I/O does NOT abort -- the
!     urban canopy keeps its cold-start values and the reader warns.
!
! Single-rank like test_io_restart, so one block's hyperslab spans the domain.
!
! The urban arrays are allocated by re-running NoahmpIOVarInitDefault after
! flipping SF_URBAN_PHYSICS to 1 (every allocate in it is `if (.not.
! allocated)`-guarded, so this is idempotent for the non-urban set and simply
! adds the urban set with the production bounds). GROPTION normally comes from
! URBPARM.TBL via urban_param_init; this test sets the module variable directly
! so both branches are reachable without the table.
!
! Selector argv(1):
!   roundtrip (default) -- GROPTION = 0. Fill/write/verify-metadata/zero/read
!       and require bit-exact recovery; assert the green-roof set is ABSENT.
!   greenroof           -- GROPTION = 1. Same, with the green-roof set PRESENT
!       and round-tripping.
!   nbs                 -- GROPTION = 1 and TREEOPTION = 1. Same, with the
!       green-roof set and the eight in-canyon tree/vegetated-ground arrays
!       (TVG/TT/XXXVG/CMCG/FLXHUMVG/FLXHUMT/TVGL/SMG) PRESENT and round-tripping.
!       The roundtrip and greenroof selectors assert that set ABSENT.
!   nbs_mask            -- TREEOPTION = 1, urban mask changed between checkpoint
!       and restart. A cell that was not urban when written (sentinel in the
!       file) but is urban now must keep its cold seed; a cell that was urban
!       but is not now must come back as the sentinel; every other cell is
!       restored from the file.
!   gate                -- SF_URBAN_PHYSICS = 0 with the urban arrays allocated:
!       the checkpoint must contain no urban variable at all.
!   legacy              -- write a non-urban checkpoint, then read it back as an
!       SF_URBAN_PHYSICS = 1 run. Must NOT abort, must leave the urban arrays
!       untouched, and must warn. (An abort would kill the process before
!       tio_finish prints PASS, so this is a plain must-pass case.)
! ===========================================================================
program test_io_restart_urban

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
  use netcdf
  use Machine,               only : kind_noahmp, undefined_real_neg
  use NoahmpIOVarType,       only : NoahmpIO_type
  use NoahmpIOVarInitMod,    only : NoahmpIOVarInitDefault
  use NoahmpWriteRestartMod, only : NoahmpWriteRestart
  use NoahmpReadRestartMod,  only : NoahmpReadRestart
  use NoahmpUrbanDriverMainMod, only : NoahmpUrbanInit
  use module_sf_urban,       only : groption, TREEOPTION
  use NoahmpTestIOSupport

  implicit none

  ! visit modes for the single-source-of-truth state list
  integer, parameter :: FILL = 1, ZERO = 2, CHECK = 3

  type(NoahmpIO_type), pointer :: blk
  integer :: comm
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

  case ("roundtrip", "greenroof", "nbs")
     TREEOPTION = 0
     if (trim(which) == "nbs") then
        groption   = 1
        TREEOPTION = 1
        dir        = "rst_urban_nbs"
     else if (trim(which) == "greenroof") then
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
     call expect_var(trim(dir), "CMCR_URB2D",    groption == 1)
     call expect_var(trim(dir), "SMR_URB3D",     groption == 1)
     call expect_var(trim(dir), "CHGR_SFCDIF",   groption == 1)
     call expect_var(trim(dir), "TVG_URB2D",      TREEOPTION == 1)
     call expect_var(trim(dir), "TT_URB2D",       TREEOPTION == 1)
     call expect_var(trim(dir), "FLXHUMT_URB2D",  TREEOPTION == 1)
     call expect_var(trim(dir), "TVGL_URB3D",     TREEOPTION == 1)
     call expect_var(trim(dir), "SMG_URB3D",      TREEOPTION == 1)

     ! Wipe, restore, require bit-exact recovery.
     call visit_urban(blk, ZERO)
     call NoahmpReadRestart(blk, trim(dir), 1)
     call visit_urban(blk, CHECK)

     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban ("//trim(which)//")")

  case ("nbs_mask")
     block
        integer :: ia, ib, ic, j0, k
        real(kind=kind_noahmp), parameter :: seed = 123.5_kind_noahmp
        groption   = 1
        TREEOPTION = 1
        dir        = "rst_urban_nbs_mask"
        call enable_urban(blk)
        ia = blk%XSTART ; ib = blk%XSTART + 1 ; ic = blk%XSTART + 2 ; j0 = blk%YSTART

        ! Checkpoint: cell A not urban (sentinel), B and C urban (tagged values).
        call visit_urban(blk, FILL)
        call set_nbs_cell(blk, ia, j0, undefined_real_neg)
        call NoahmpWriteRestart(blk, trim(dir), 1)

        ! Restarting run's cold seed: A is urban now, B no longer is.
        call visit_urban(blk, ZERO)
        call set_nbs_all(blk, seed)
        call set_nbs_cell(blk, ib, j0, undefined_real_neg)
        call NoahmpReadRestart(blk, trim(dir), 1)

        call tio_expect(nbs_cell_is(blk, ia, j0, seed), &
             "cell urban now but not in the checkpoint keeps its cold seed (no sentinel)")
        call tio_expect(nbs_cell_is(blk, ib, j0, undefined_real_neg), &
             "cell urban in the checkpoint but not now comes back as the sentinel")
        call tio_expect(blk%tvg_urb2d(ic, j0) == expr_r(232, ic-blk%XSTART+1, 0, 1), &
             "unchanged urban cell restores TVG_URB2D from the checkpoint")
        do k = 1, NSOIL
           call tio_expect(blk%smg_urb3d(ic, k, j0) == expr_r(239, ic-blk%XSTART+1, k, 1), &
                "unchanged urban cell restores SMG_URB3D from the checkpoint")
        end do
     end block

     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban (nbs_mask)")

  case ("gate")
     ! Urban arrays allocated but the scheme off: nothing urban may be written.
     dir = "rst_urban_gate"
     groption = 0
     TREEOPTION = 0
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
     call expect_var(trim(dir), "CMCR_URB2D",    .false.)
     call expect_var(trim(dir), "TVG_URB2D",     .false.)
     ! ... and the Noah-MP set is of course still there.
     call expect_var(trim(dir), "TSLB",          .true.)

     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban (gate)")

  case ("legacy")
     ! A checkpoint written before urban restart I/O existed: no urban variables
     ! and no SF_URBAN_PHYSICS = 1 tag. Restarting an urban run off it must warn
     ! and continue, not abort, leaving the cold-start urban state in place.
     dir = "rst_urban_legacy"
     groption = 0
     TREEOPTION = 0
     call enable_urban(blk)
     blk%SF_URBAN_PHYSICS = 0
     call NoahmpWriteRestart(blk, trim(dir), 1)
     call expect_var(trim(dir), "TR_URB2D", .false.)

     blk%SF_URBAN_PHYSICS = 1
     call visit_urban(blk, FILL)          ! stand-in for urban_var_init cold state
     call NoahmpReadRestart(blk, trim(dir), 1)
     ! Reaching here at all is the headline assertion: no abort. The cold-start
     ! values must survive untouched.
     call visit_urban(blk, CHECK)

     call tio_mpi_finalize()
     call tio_finish("test_io_restart_urban (legacy)")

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
    call tio_expect(allocated(b%tvg_urb2d),  "in-canyon NbS 2-D state allocated")
    call tio_expect(allocated(b%smg_urb3d),  "in-canyon NbS 3-D state allocated")
  end subroutine enable_urban

  ! The eight in-canyon NbS state arrays at one cell / everywhere.
  subroutine set_nbs_cell(b, i, j, v)
    type(NoahmpIO_type),    intent(inout) :: b
    integer,                intent(in)    :: i, j
    real(kind=kind_noahmp), intent(in)    :: v
    b%tvg_urb2d(i,j) = v ; b%tt_urb2d(i,j) = v ; b%xxxvg_urb2d(i,j) = v
    b%cmcg_urb2d(i,j) = v ; b%flxhumvg_urb2d(i,j) = v ; b%flxhumt_urb2d(i,j) = v
    b%tvgl_urb3d(i,:,j) = v ; b%smg_urb3d(i,:,j) = v
  end subroutine set_nbs_cell

  subroutine set_nbs_all(b, v)
    type(NoahmpIO_type),    intent(inout) :: b
    real(kind=kind_noahmp), intent(in)    :: v
    b%tvg_urb2d = v ; b%tt_urb2d = v ; b%xxxvg_urb2d = v
    b%cmcg_urb2d = v ; b%flxhumvg_urb2d = v ; b%flxhumt_urb2d = v
    b%tvgl_urb3d = v ; b%smg_urb3d = v
  end subroutine set_nbs_all

  logical function nbs_cell_is(b, i, j, v)
    type(NoahmpIO_type),    intent(in) :: b
    integer,                intent(in) :: i, j
    real(kind=kind_noahmp), intent(in) :: v
    nbs_cell_is = b%tvg_urb2d(i,j) == v .and. b%tt_urb2d(i,j) == v .and. &
                  b%xxxvg_urb2d(i,j) == v .and. b%cmcg_urb2d(i,j) == v .and. &
                  b%flxhumvg_urb2d(i,j) == v .and. b%flxhumt_urb2d(i,j) == v .and. &
                  all(b%tvgl_urb3d(i,:,j) == v) .and. all(b%smg_urb3d(i,:,j) == v)
  end function nbs_cell_is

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

    if (groption == 1) then
       call op2d(b%cmcr_urb2d, 224, mode, "cmcr_urb2d")
       call op2d(b%tgr_urb2d,  225, mode, "tgr_urb2d")
       call op3d(b%tgrl_urb3d, 226, mode, "tgrl_urb3d")
       call op3d(b%smr_urb3d,  227, mode, "smr_urb3d")
       call op2d(b%cmgr_sfcdif, 230, mode, "cmgr_sfcdif")
       call op2d(b%chgr_sfcdif, 231, mode, "chgr_sfcdif")
    end if

    if (TREEOPTION == 1) then
       call op2d(b%tvg_urb2d,      232, mode, "tvg_urb2d")
       call op2d(b%tt_urb2d,       233, mode, "tt_urb2d")
       call op2d(b%xxxvg_urb2d,    234, mode, "xxxvg_urb2d")
       call op2d(b%cmcg_urb2d,     235, mode, "cmcg_urb2d")
       call op2d(b%flxhumvg_urb2d, 236, mode, "flxhumvg_urb2d")
       call op2d(b%flxhumt_urb2d,  237, mode, "flxhumt_urb2d")
       call op3d(b%tvgl_urb3d,     238, mode, "tvgl_urb3d")
       call op3d(b%smg_urb3d,      239, mode, "smg_urb3d")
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
