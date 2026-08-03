module NoahmpUrbanShimMod

!!! Shim supplying the handful of WRF framework symbols that the vendored
!!! single-layer urban canopy model (drivers/erf/module_sf_urban.F90) and the
!!! SLUCM tile driver (drivers/erf/NoahmpUrbanDriverMainMod.F90) expect from
!!! WRF's `module_wrf_error` and `module_model_constants`.
!!!
!!! Provided here:
!!!   wrf_message      (module_wrf_error)
!!!   wrf_error_fatal  (module_wrf_error)
!!!   piconst          (module_model_constants) -- used by module_sf_urban
!!!   KARMAN, CP, XLV  (module_model_constants) -- used by the tile driver
!!!
!!! DELIBERATELY *NOT* named `module_model_constants`: ERF already ships
!!! Source/Microphysics/Morrison/ERF_module_model_constants.F90, which declares
!!! a module of exactly that name with its own `piconst`. The GNU make path puts
!!! this submodule's include/ (which receives every .mod) on ERF's
!!! INCLUDE_LOCATIONS, so USE_MORR_FORT=TRUE + USE_NOAHMP=TRUE could otherwise
!!! resolve the wrong .mod file. See dev/plan-slucm-coupling.md Phase 2 item 2.
!!!
!!! NOTE: the file basename must equal the module name -- the Noah-MP Makefile
!!! dependency generator emits obj/<module-in-use-stmt>.o for every `use`.

  use Machine, only: kind_noahmp

  implicit none

  ! Values match WRF's share/module_model_constants.F so that a WRF <-> ERF
  ! single-column bit-comparison (plan section 8.6) is meaningful.
  real(kind=kind_noahmp), parameter :: piconst = 3.1415926535897932384626433_kind_noahmp ! [-]
  real(kind=kind_noahmp), parameter :: KARMAN  = 0.4_kind_noahmp                         ! von Karman constant [-]
  real(kind=kind_noahmp), parameter :: r_d     = 287.0_kind_noahmp                        ! dry air gas constant [J/kg/K]
  real(kind=kind_noahmp), parameter :: CP      = 7.0_kind_noahmp*r_d/2.0_kind_noahmp      ! dry air heat capacity [J/kg/K]
  real(kind=kind_noahmp), parameter :: XLV     = 2.5e6_kind_noahmp                        ! latent heat of vaporization [J/kg]

contains

  !> Informational message. WRF routes this through the framework's rank-aware
  !> logging; here it is a plain write to stdout.
  subroutine wrf_message(msg)
    implicit none
    character(len=*), intent(in) :: msg
    write(*,'(A)') trim(msg)
  end subroutine wrf_message

  !> Unrecoverable error. Mirrors WRF's contract: never returns.
  subroutine wrf_error_fatal(msg)
    implicit none
    character(len=*), intent(in) :: msg
    write(*,'(A)') '-------------- FATAL CALLED ---------------'
    write(*,'(A)') trim(msg)
    write(*,'(A)') '-------------------------------------------'
    flush(6)
    error stop 'NoahmpUrbanShimMod: wrf_error_fatal'
  end subroutine wrf_error_fatal

end module NoahmpUrbanShimMod
