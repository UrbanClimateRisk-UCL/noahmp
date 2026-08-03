module CalMonDayMod

!!! Convert a day-of-year (Julian day) plus a calendar year into month and
!!! day-of-month.
!!!
!!! Hoisted out of drivers/erf/NoahmpDriverMainMod.F90 so that the urban
!!! (SLUCM) tile driver can use it without creating a module cycle: the urban
!!! driver is called *by* NoahmpDriverMainMod, so it cannot `use` it.
!!! (See dev/plan-slucm-coupling.md risk 7.3.)
!!!
!!! NOTE: the file basename must equal the module name -- the Noah-MP Makefile
!!! dependency generator emits obj/<module-in-use-stmt>.o for every `use`.

  implicit none

contains

  subroutine CAL_MON_DAY(JULDAY, julyr, Jmonth, Jday)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: JULDAY, julyr
      INTEGER, INTENT(OUT) :: Jmonth, Jday
      LOGICAL :: LEAP, NOT_FIND_DATE
      INTEGER :: MONTH(12), itmpday, itmpmon, i
      DATA MONTH/31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31/
      NOT_FIND_DATE = .true.

      itmpday = JULDAY
      itmpmon = 1
      LEAP = .FALSE.
      IF (MOD(julyr, 4) .EQ. 0) THEN
         MONTH(2) = 29
         LEAP = .TRUE.
      END IF

      do i = 1, 12
         IF (itmpday .GT. MONTH(i)) THEN
            itmpday = itmpday-MONTH(i)
         ELSE
            Jday = itmpday
            Jmonth = i
            NOT_FIND_DATE = .false.
            exit
         END IF
      end do
      if (NOT_FIND_DATE) stop "CAL_MON_DAY: day-of-year out of valid range (1..YEARLEN)"

   end subroutine CAL_MON_DAY

end module CalMonDayMod
