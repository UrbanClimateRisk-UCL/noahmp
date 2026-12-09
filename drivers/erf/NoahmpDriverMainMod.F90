module NoahmpDriverMainMod

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use Machine
  use NoahmpVarType
  use NoahmpIOVarType
  use ConfigVarInitMod
  use EnergyVarInitMod
  use ForcingVarInitMod
  use WaterVarInitMod
  use BiochemVarInitMod
  use ConfigVarInTransferMod
  use EnergyVarInTransferMod
  use ForcingVarInTransferMod
  use WaterVarInTransferMod
  use BiochemVarInTransferMod
  use ConfigVarOutTransferMod
  use ForcingVarOutTransferMod
  use EnergyVarOutTransferMod
  use WaterVarOutTransferMod
  use BiochemVarOutTransferMod
  use NoahmpMainMod
  use NoahmpMainGlacierMod
  use CalMonDayMod,             only : CAL_MON_DAY
  use NoahmpUrbanDriverMainMod, only : NoahmpUrbanDriverMain

  implicit none
  
contains  

  subroutine NoahmpDriverMain(NoahmpIO)
  
! Code history: original Noah-MP subroutine noahmplsm (Niu et al. 2011);
! refactored by C. He, P. Valayamkunnath & team (He et al. 2023)
 
    implicit none 
    
    type(NoahmpIO_type), intent(inout)  :: NoahmpIO
    
    ! local variables
    type(noahmp_type)                   :: noahmp
    integer                             :: I
    integer                             :: J
    integer                             :: K
    integer                             :: JMONTH, JDAY
    real(kind=kind_noahmp)              :: SOLAR_TIME
    logical, allocatable                :: dz8w_fallback(:,:)
    logical, allocatable                :: sw_split_valid(:,:)

      ! ERF provides one atmospheric level; WRF physics expects two -- duplicate layer 1 into layer 2.
      NoahmpIO%P8W(:, 2, :) = NoahmpIO%P8W(:, 1, :)
      NoahmpIO%T_PHY(:, 2, :) = NoahmpIO%T_PHY(:, 1, :)
      NoahmpIO%U_PHY(:, 2, :) = NoahmpIO%U_PHY(:, 1, :)
      NoahmpIO%V_PHY(:, 2, :) = NoahmpIO%V_PHY(:, 1, :)
      NoahmpIO%QV_CURR(:, 2, :) = NoahmpIO%QV_CURR(:, 1, :)
      ! Zero the channels ERF lacks (convective, shallow) and unused SNOWBL.
      NoahmpIO%SNOWBL  = 0.0
      NoahmpIO%RAINCV  = 0.0
      NoahmpIO%RAINSHV = 0.0
      ! Prefer host-staged per-column DZ8W(:,1,:) when finite and positive; fall
      ! back to 2*ZLVL for standalone/offline callers that only set scalar ZLVL.
      allocate(dz8w_fallback(lbound(NoahmpIO%DZ8W,1):ubound(NoahmpIO%DZ8W,1), &
                             lbound(NoahmpIO%DZ8W,3):ubound(NoahmpIO%DZ8W,3)))
      dz8w_fallback = (.not. ieee_is_finite(NoahmpIO%DZ8W(:, 1, :)) .or. &
                       NoahmpIO%DZ8W(:, 1, :) <= 0.0_kind_noahmp)
      where (dz8w_fallback)
         NoahmpIO%DZ8W(:, 1, :) = 2.0_kind_noahmp * NoahmpIO%ZLVL
      end where
      NoahmpIO%DZ8W(:, 2, :) = NoahmpIO%DZ8W(:, 1, :)                  ! duplicate layer 1 into layer 2

      allocate(sw_split_valid(NoahmpIO%xstart:NoahmpIO%xend, NoahmpIO%ystart:NoahmpIO%yend))
      sw_split_valid = NoahmpIO%HAVE_SW_SPLIT == 1 .and. &
                       NoahmpIO%SWDDIR >= 0.0_kind_noahmp .and. NoahmpIO%SWDDIF >= 0.0_kind_noahmp
      ! Preserve valid supplied components, including nighttime zeros. Keep the
      ! original validity mask for SLUCM, whose legacy fallback differs.
      where (.not. sw_split_valid)
         NoahmpIO%SWDDIR = NoahmpIO%SWDOWN*0.7
         NoahmpIO%SWDDIF = NoahmpIO%SWDOWN*0.3
      end where

      IF (NoahmpIO%ITIMESTEP == 1) THEN
         if (NoahmpIO%rank == 0) write(*,'("Noah-MP ITIMESTEP == 1 setting initial guess for variables")')
         NoahmpIO%EAHXY = (NoahmpIO%P8W(:, 1, :)*NoahmpIO%QV_CURR(:, 1, :))/(0.622+NoahmpIO%QV_CURR(:, 1, :)) ! Initial guess only.
         NoahmpIO%TAHXY = NoahmpIO%T_PHY(:, 1, :)                                                         ! Initial guess only.
         NoahmpIO%CHXY = 0.1
         NoahmpIO%CMXY = 0.1
      END IF

      IF (NoahmpIO%ITIMESTEP > 0) THEN
         if (NoahmpIO%rank == 0) write(*,'("Noah-MP running physical processes")')
         ! Convective/shallow absent in ERF; MP_HAIL is ERF-supplied (not set here).
         NoahmpIO%MP_RAINC = NoahmpIO%RAINCV
         NoahmpIO%MP_SHCV = NoahmpIO%RAINSHV

    !  Treatment of Noah-MP soil timestep
    NoahmpIO%CALCULATE_SOIL    = .false.
    NoahmpIO%SOIL_UPDATE_STEPS = nint(NoahmpIO%SOILTSTEP / NoahmpIO%DTBL)
    NoahmpIO%SOIL_UPDATE_STEPS = max(NoahmpIO%SOIL_UPDATE_STEPS,1)

    if ( NoahmpIO%SOIL_UPDATE_STEPS == 1 ) then
       NoahmpIO%ACC_SSOILXY  = 0.0
       NoahmpIO%ACC_QINSURXY = 0.0
       NoahmpIO%ACC_QSEVAXY  = 0.0
       NoahmpIO%ACC_ETRANIXY = 0.0
       NoahmpIO%ACC_DWATERXY = 0.0
       NoahmpIO%ACC_PRCPXY   = 0.0
       NoahmpIO%ACC_ECANXY   = 0.0
       NoahmpIO%ACC_ETRANXY  = 0.0
       NoahmpIO%ACC_EDIRXY   = 0.0
       NoahmpIO%ACC_GLAFLWXY = 0.0
    endif

    if ( NoahmpIO%SOIL_UPDATE_STEPS > 1 ) then
       if ( mod(NoahmpIO%ITIMESTEP, NoahmpIO%SOIL_UPDATE_STEPS) == 1 ) then
          NoahmpIO%ACC_SSOILXY  = 0.0
          NoahmpIO%ACC_QINSURXY = 0.0
          NoahmpIO%ACC_QSEVAXY  = 0.0
          NoahmpIO%ACC_ETRANIXY = 0.0
          NoahmpIO%ACC_DWATERXY = 0.0
          NoahmpIO%ACC_PRCPXY   = 0.0
          NoahmpIO%ACC_ECANXY   = 0.0
          NoahmpIO%ACC_ETRANXY  = 0.0
          NoahmpIO%ACC_EDIRXY   = 0.0
          NoahmpIO%ACC_GLAFLWXY = 0.0
       end if
    endif

    ! Set directly (not in the if above) to avoid stale calculate_soil across cpu threads
    NoahmpIO%CALCULATE_SOIL = mod(NoahmpIO%ITIMESTEP, NoahmpIO%SOIL_UPDATE_STEPS) == 0

    !  Prepare Noah-MP driver

    ! find length of year for phenology (also S Hemisphere)
    NoahmpIO%YEARLEN = 365
    if (mod(NoahmpIO%YR,4) == 0)then
       NoahmpIO%YEARLEN = 366
       if (mod(NoahmpIO%YR,100) == 0)then
          NoahmpIO%YEARLEN = 365
          if (mod(NoahmpIO%YR,400) == 0)then
             NoahmpIO%YEARLEN = 366
          endif
       endif
    endif

    ! depth to soil interfaces (<0) [m]
    NoahmpIO%ZSOIL(1) = -NoahmpIO%DZS(1)
    do K = 2, NoahmpIO%NSOIL
       NoahmpIO%ZSOIL(K) = -NoahmpIO%DZS(K) + NoahmpIO%ZSOIL(K-1)
    enddo
    
    JLOOP : do J = NoahmpIO%JTS, NoahmpIO%JTE

       NoahmpIO%J = J
       if ( NoahmpIO%ITIMESTEP == 1 ) then
          do I = NoahmpIO%ITS, NoahmpIO%ITE
             if ( (NoahmpIO%XLAND(I,J)-1.5) >= 0.0 ) then  ! Open water point
                if ( NoahmpIO%XICE(I,J) == 1.0 ) print*,' sea-ice at water point, I=',I,'J=',J
                NoahmpIO%SMSTAV(I,J) = 1.0
                NoahmpIO%SMSTOT(I,J) = 1.0
                do K = 1, NoahmpIO%NSOIL
                   NoahmpIO%SMOIS(I,K,J) = 1.0
                   NoahmpIO%TSLB(I,K,J)  = 273.16
                enddo
             else
                if ( NoahmpIO%XICE(I,J) == 1.0 ) then      ! Sea-ice case
                   NoahmpIO%SMSTAV(I,J) = 1.0
                   NoahmpIO%SMSTOT(I,J) = 1.0
                   do K = 1, NoahmpIO%NSOIL
                      NoahmpIO%SMOIS(I,K,J) = 1.0
                   enddo
                endif
             endif
          enddo
       endif  ! end of initialization over ocean

       ILOOP : do I = NoahmpIO%ITS, NoahmpIO%ITE

          NoahmpIO%I = I
          if ( NoahmpIO%XICE(I,J) >= NoahmpIO%XICE_THRESHOLD ) then  ! Sea-ice point
             NoahmpIO%ICE                        = 1
             NoahmpIO%SH2O(I,1:NoahmpIO%NSOIL,J) = 1.0
             NoahmpIO%LAI (I,J)                  = 0.01
             cycle ILOOP                                             ! Skip any sea-ice points
          else
             if ( (NoahmpIO%XLAND(I,J)-1.5) >= 0.0 ) cycle ILOOP     ! Skip any open water points

             !  Initialize data types and transfer inputs from 2-D to 1-D column variables
             call ConfigVarInitDefault  (noahmp)
             call ConfigVarInTransfer   (noahmp, NoahmpIO)
             call ForcingVarInitDefault (noahmp)
             call ForcingVarInTransfer  (noahmp, NoahmpIO)
             call EnergyVarInitDefault  (noahmp)
             call EnergyVarInTransfer   (noahmp, NoahmpIO)
             call WaterVarInitDefault   (noahmp)
             call WaterVarInTransfer    (noahmp, NoahmpIO)
             call BiochemVarInitDefault (noahmp)
             call BiochemVarInTransfer  (noahmp, NoahmpIO)

             !  Urban vegetation hydrology: irrigate only in urban area, MAY-SEP, 9-11pm.
             !  TODO: separate urban-specific logic out of the Noah-MP driver.
             if ( (NoahmpIO%IVGTYP(I,J) == NoahmpIO%ISURBAN_TABLE) .or. &
                  (NoahmpIO%IVGTYP(I,J) > NoahmpIO%URBTYPE_beg) ) then
                if ( (NoahmpIO%SF_URBAN_PHYSICS > 0) .and. (NoahmpIO%IRI_URBAN == 1) ) then
                   SOLAR_TIME = (NoahmpIO%JULIAN - int(NoahmpIO%JULIAN))*24 + NoahmpIO%XLONG(I,J)/15.0
                   if ( SOLAR_TIME < 0.0 ) SOLAR_TIME = SOLAR_TIME + 24.0
                   call CAL_MON_DAY(int(NoahmpIO%JULIAN), NoahmpIO%YR, JMONTH, JDAY)
                   if ( (SOLAR_TIME >= 21.0) .and. (SOLAR_TIME <= 23.0) .and. &
                        (JMONTH >= 5) .and. (JMONTH <= 9) ) then
                       noahmp%water%state%SoilMoisture(1) = &
                              max(noahmp%water%state%SoilMoisture(1),noahmp%water%param%SoilMoistureFieldCap(1))
                       noahmp%water%state%SoilMoisture(2) = &
                              max(noahmp%water%state%SoilMoisture(2),noahmp%water%param%SoilMoistureFieldCap(2))
                   endif
                endif
             endif

             !  Call 1D Noah-MP LSM

             ! glacier ice
             if (noahmp%config%domain%VegType == noahmp%config%domain%IndexIcePoint ) then
                 noahmp%config%domain%IndicatorIceSfc = -1  ! Land-ice point      
                 noahmp%forcing%TemperatureSoilBottom = min(noahmp%forcing%TemperatureSoilBottom,263.15) ! set deep glaicer temp to >= -10C
                 call NoahmpMainGlacier(noahmp)
             ! non-glacier land
             else
                 noahmp%config%domain%IndicatorIceSfc = 0   ! land soil point.
                 call NoahmpMain(noahmp)
             endif ! glacial split ends

             !  Transfer 1-D Noah-MP column variables to 2-D output variables
             call ConfigVarOutTransfer (noahmp, NoahmpIO)
             call ForcingVarOutTransfer(noahmp, NoahmpIO)
             call EnergyVarOutTransfer (noahmp, NoahmpIO)
             call WaterVarOutTransfer  (noahmp, NoahmpIO)
             call BiochemVarOutTransfer(noahmp, NoahmpIO) 

          endif     ! land-sea split ends

       enddo ILOOP  ! I loop
    enddo  JLOOP    ! J loop

    ! Urban tile. Must run *after* the rural column loop: every blend inside
    ! reads the Noah-MP (rural) value it then overwrites. SLUCM only --
    ! sf_urban_physics 2/3 (BEP, BEP+BEM) are multi-layer schemes that inject
    ! drag and TKE at several levels and do not belong in an LSM tile.
    if ( NoahmpIO%SF_URBAN_PHYSICS == 1 ) call NoahmpUrbanDriverMain(NoahmpIO, sw_split_valid)

    end if

    ! Restore fallback-populated columns to undefined_real so callers that only
    ! update scalar ZLVL across steps do not stay frozen at step 1's ZLVL.
    where (dz8w_fallback)
       NoahmpIO%DZ8W(:, 1, :) = undefined_real
       NoahmpIO%DZ8W(:, 2, :) = undefined_real
    end where

  end subroutine NoahmpDriverMain

! CAL_MON_DAY moved to utility/CalMonDayMod.F90 so that the urban tile driver
! (which this module calls) can use it without a module cycle.
! See dev/plan-slucm-coupling.md risk 7.3.

end module NoahmpDriverMainMod
