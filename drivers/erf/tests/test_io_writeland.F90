! ===========================================================================
! test_io_writeland -- NetCDF land-output WRITE path (NoahmpWriteLandMod).
!
! NoahmpWriteLand serializes the diagnostic/coupling output subset to
! lnd<filenum>/Level_<L>.nc using the same collective parallel NetCDF-4 pattern
! as the restart writer (NF90_MPIIO, comm=NoahmpIO%comm), but at NF90_FLOAT
! (lossy output precision). The program creates its own MPI world and runs
! single-rank, so one block's hyperslab covers the whole domain.
!
! The test fills a few representative output fields, calls WriteLand, then
! REOPENS the produced file serially and asserts the dimensions and the written
! values round-trip (within float tolerance). Exit code 0 = pass.
! ===========================================================================
program test_io_writeland

  use netcdf
  use Machine,             only : kind_noahmp, c_kind_noahmp
  use NoahmpIOVarType,     only : NoahmpIO_type
  use NoahmpWriteLandMod,  only : NoahmpWriteLand
  use NoahmpIOVarInitMod,  only : NoahmpIOVarInitDefault
  use NoahmpTestIOSupport

  implicit none

  type(NoahmpIO_type), pointer :: blk
  integer :: comm
  integer, parameter :: NX = 4, NY = 3, NSOIL = 4, NSNOW = 3
  integer, parameter :: FILENUM = 1
  integer :: i, j, k
  character(len=64) :: fname

  call tio_reset()
  call tio_mpi_init(comm)
  call io_setup_block(blk, level=0, blkid=0, nblocks=1, nx=NX, ny=NY, &
                      nsoil=NSOIL, nsnow=NSNOW, comm=comm)

  ! Fill representative output fields with deterministic values (0-based grid).
  do j = 0, NY-1
     do i = 0, NX-1
        blk%TERRAIN(i,j) = wrf_terrain(i,j)
        blk%HFX(i,j)     = 10.0_c_kind_noahmp + 3.0_c_kind_noahmp*i + j  ! asymmetric: catches an i<->j transpose in the writer
        blk%TSK(i,j)     = wrf_tsk(i,j)
        do k = 1, NSOIL
           blk%TSLB(i,k,j) = 280.0_c_kind_noahmp + i + k + 10.0_c_kind_noahmp*j
        end do
     end do
  end do

  call NoahmpWriteLand(blk, FILENUM, 1)

  ! WriteLand builds "lnd" + zero-padded(>=5) filenum + "/Level_<L>.nc".
  fname = "lnd00001/Level_0.nc"
  call check_output(trim(fname))
  call check_urban_absent(trim(fname))

  blk%SF_URBAN_PHYSICS = 1
  call NoahmpIOVarInitDefault(blk)
  call visit_urban(.false.)
  call NoahmpWriteLand(blk, FILENUM+1, 1)
  call visit_urban(.true.)

  call tio_mpi_finalize()
  call tio_finish("test_io_writeland")

contains

  subroutine check_output(fpath)
    character(*), intent(in) :: fpath
    integer :: ncid, did, vid, dnx, dny, dns
    real(kind=kind_noahmp) :: r2(NX,NY), r3(NX,NSOIL,NY)

    call ncchk(nf90_open(fpath, NF90_NOWRITE, ncid), "reopen land output")

    ! ---- dimensions ----
    call ncchk(nf90_inq_dimid(ncid, "NX", did), "dimid NX")
    call ncchk(nf90_inquire_dimension(ncid, did, len=dnx), "len NX")
    call ncchk(nf90_inq_dimid(ncid, "NY", did), "dimid NY")
    call ncchk(nf90_inquire_dimension(ncid, did, len=dny), "len NY")
    call ncchk(nf90_inq_dimid(ncid, "NSOIL", did), "dimid NSOIL")
    call ncchk(nf90_inquire_dimension(ncid, did, len=dns), "len NSOIL")
    call tio_expect_eq_i(dnx, blk%xsglobal, "output NX = xsglobal")
    call tio_expect_eq_i(dny, blk%ysglobal, "output NY = ysglobal")
    call tio_expect_eq_i(dns, NSOIL,        "output NSOIL")

    ! ---- 2D field values (file element (i+1,j+1) == blk field at (i,j)) ----
    call ncchk(nf90_inq_varid(ncid, "TERRAIN", vid), "inq TERRAIN")
    call ncchk(nf90_get_var(ncid, vid, r2), "get TERRAIN")
    do j = 0, NY-1
       do i = 0, NX-1
          call tio_expect_close(real(r2(i+1,j+1), c_kind_noahmp), wrf_terrain(i,j), "out TERRAIN")
       end do
    end do

    call ncchk(nf90_inq_varid(ncid, "TSK", vid), "inq TSK")
    call ncchk(nf90_get_var(ncid, vid, r2), "get TSK")
    do j = 0, NY-1
       do i = 0, NX-1
          call tio_expect_close(real(r2(i+1,j+1), c_kind_noahmp), wrf_tsk(i,j), "out TSK")
       end do
    end do

    call ncchk(nf90_inq_varid(ncid, "HFX", vid), "inq HFX")
    call ncchk(nf90_get_var(ncid, vid, r2), "get HFX")
    do j = 0, NY-1
       do i = 0, NX-1
          call tio_expect_close(real(r2(i+1,j+1), c_kind_noahmp), &
               10.0_c_kind_noahmp + 3.0_c_kind_noahmp*i + j, "out HFX")
       end do
    end do

    ! ---- 3D soil field (NX, NSOIL, NY) ----
    call ncchk(nf90_inq_varid(ncid, "TSLB", vid), "inq TSLB")
    call ncchk(nf90_get_var(ncid, vid, r3), "get TSLB")
    do j = 0, NY-1
       do k = 1, NSOIL
          do i = 0, NX-1
             call tio_expect_close(real(r3(i+1,k,j+1), c_kind_noahmp), &
                  280.0_c_kind_noahmp + i + k + 10.0_c_kind_noahmp*j, "out TSLB")
          end do
       end do
    end do

    call ncchk(nf90_close(ncid), "close land output")
  end subroutine check_output


  subroutine check_urban_absent(fpath)
    character(*), intent(in) :: fpath
    integer :: ncid, vid, n
    character(len=16), parameter :: names(*) = [ character(len=16) :: &
       "SH_URB2D", "LH_URB2D", "G_URB2D", "RN_URB2D", &
       "TS_URB2D", "UST_URB2D", "FRC_URB2D", "TH2_URB2D", &
       "Q2_URB2D", "TR_URB2D", "TB_URB2D", "TG_URB2D", &
       "TC_URB2D", "QC_URB2D", "UC_URB2D", "AH_URB2D", &
       "UTYPE_URB2D", "TRL_URB3D", "TBL_URB3D", "TGL_URB3D" ]
    call ncchk(nf90_open(fpath, NF90_NOWRITE, ncid), "open non-urban output")
    do n = 1, size(names)
       call tio_expect(nf90_inq_varid(ncid, trim(names(n)), vid) == NF90_ENOTVAR, &
                       "non-urban output omits "//trim(names(n)))
    enddo
    call ncchk(nf90_close(ncid), "close non-urban output")
  end subroutine check_urban_absent

  ! Distinct exactly representable tags exercise every field and layer, catching
  ! wrong varids, swapped dimensions, and accidental reuse of another tile field.
  subroutine visit_urban(check)
    logical, intent(in) :: check
    integer :: ncid, vid, ii, jj
    integer :: itype(NX,NY)
    character(len=16) :: units
    ncid = -1
    if (check) call ncchk(nf90_open("lnd00002/Level_0.nc", NF90_NOWRITE, ncid), "open urban output")
    call field2(ncid, "SH_URB2D", blk%sh_urb2d, 1, check)
    call field2(ncid, "LH_URB2D", blk%lh_urb2d, 2, check)
    call field2(ncid, "G_URB2D", blk%g_urb2d, 3, check)
    call field2(ncid, "RN_URB2D", blk%rn_urb2d, 4, check)
    call field2(ncid, "TS_URB2D", blk%ts_urb2d, 5, check)
    call field2(ncid, "UST_URB2D", blk%ust_urb2d, 6, check)
    call field2(ncid, "FRC_URB2D", blk%frc_urb2d, 7, check)
    call field2(ncid, "TH2_URB2D", blk%th2_urb2d, 8, check)
    call field2(ncid, "Q2_URB2D", blk%q2_urb2d, 9, check)
    call field2(ncid, "TR_URB2D", blk%tr_urb2d, 10, check)
    call field2(ncid, "TB_URB2D", blk%tb_urb2d, 11, check)
    call field2(ncid, "TG_URB2D", blk%tg_urb2d, 12, check)
    call field2(ncid, "TC_URB2D", blk%tc_urb2d, 13, check)
    call field2(ncid, "QC_URB2D", blk%qc_urb2d, 14, check)
    call field2(ncid, "UC_URB2D", blk%uc_urb2d, 15, check)
    call field2(ncid, "AH_URB2D", blk%ah_urb2d, 16, check)
    call field3(ncid, "TRL_URB3D", blk%trl_urb3d, 21, check)
    call field3(ncid, "TBL_URB3D", blk%tbl_urb3d, 22, check)
    call field3(ncid, "TGL_URB3D", blk%tgl_urb3d, 23, check)
    if (check) then
       call ncchk(nf90_inq_varid(ncid, "UTYPE_URB2D", vid), "inq UTYPE_URB2D")
       call ncchk(nf90_get_var(ncid, vid, itype), "get UTYPE_URB2D")
       call tio_expect(all(itype == blk%utype_urb2d), "out UTYPE_URB2D")
       call ncchk(nf90_inq_varid(ncid, "AH_URB2D", vid), "inq AH_URB2D units")
       call ncchk(nf90_get_att(ncid, vid, "units", units), "get AH_URB2D units")
       call tio_expect(trim(units) == "W m-2", "applied AH units")
       call ncchk(nf90_close(ncid), "close urban output")
    else
       do jj = 0, NY-1
          do ii = 0, NX-1
             blk%utype_urb2d(ii,jj) = 1 + mod(ii+jj,3)
          enddo
       enddo
    endif
  end subroutine visit_urban

  subroutine field2(ncid, name, arr, tag, check)
    integer, intent(in) :: ncid, tag
    character(*), intent(in) :: name
    real(kind=kind_noahmp), intent(inout) :: arr(:,:)
    logical, intent(in) :: check
    real(kind=kind_noahmp) :: got(NX,NY)
    integer :: vid, ii, jj, ndims, xtype, dims(2), dlen
    if (check) then
       call ncchk(nf90_inq_varid(ncid, name, vid), "inq "//name)
       call ncchk(nf90_inquire_variable(ncid, vid, xtype=xtype, ndims=ndims), "metadata "//name)
       call tio_expect_eq_i(xtype, NF90_FLOAT, "float output "//name)
       call tio_expect_eq_i(ndims, 2, "rank "//name)
       call ncchk(nf90_inquire_variable(ncid, vid, dimids=dims), "dims "//name)
       call ncchk(nf90_inquire_dimension(ncid, dims(1), len=dlen), "NX "//name)
       call tio_expect_eq_i(dlen, NX, "NX "//name)
       call ncchk(nf90_inquire_dimension(ncid, dims(2), len=dlen), "NY "//name)
       call tio_expect_eq_i(dlen, NY, "NY "//name)
       call ncchk(nf90_get_var(ncid, vid, got), "get "//name)
       call tio_expect(all(got == arr), "out "//name)
    else
       do jj = 1, NY
          do ii = 1, NX
             arr(ii,jj) = real(tag*1000 + 10*ii + jj, kind_noahmp)
          enddo
       enddo
    endif
  end subroutine field2

  subroutine field3(ncid, name, arr, tag, check)
    integer, intent(in) :: ncid, tag
    character(*), intent(in) :: name
    real(kind=kind_noahmp), intent(inout) :: arr(:,:,:)
    logical, intent(in) :: check
    real(kind=kind_noahmp) :: got(NX,NSOIL,NY)
    integer :: vid, ii, jj, kk, ndims, dims(3), did
    if (check) then
       call ncchk(nf90_inq_varid(ncid, name, vid), "inq "//name)
       call ncchk(nf90_inquire_variable(ncid, vid, ndims=ndims), "rank "//name)
       call tio_expect_eq_i(ndims, 3, "rank "//name)
       call ncchk(nf90_inquire_variable(ncid, vid, dimids=dims), "dims "//name)
       call ncchk(nf90_inq_dimid(ncid, "NX", did), "NX dimid")
       call tio_expect_eq_i(dims(1), did, "first dim NX "//name)
       call ncchk(nf90_inq_dimid(ncid, "NSOIL", did), "NSOIL dimid")
       call tio_expect_eq_i(dims(2), did, "second dim NSOIL "//name)
       call ncchk(nf90_inq_dimid(ncid, "NY", did), "NY dimid")
       call tio_expect_eq_i(dims(3), did, "third dim NY "//name)
       call ncchk(nf90_get_var(ncid, vid, got), "get "//name)
       call tio_expect(all(got == arr), "out "//name)
    else
       do jj = 1, NY
          do kk = 1, NSOIL
             do ii = 1, NX
                arr(ii,kk,jj) = real(tag*1000 + 100*ii + 10*kk + jj, kind_noahmp)
             enddo
          enddo
       enddo
    endif
  end subroutine field3

end program test_io_writeland
