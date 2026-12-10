
!###########################################################

SUBROUTINE InterpolateTTPathKet(numTTDefs, time_in, temp_in, numTTNodes, time_out, temp_out,numTTNodes_init,&
            Temp_crit, status)
  ! Code translated from the c routine of Ketcham et al. (1999) by Maxime Bernard
  ! Date: 12/09/2025

  ! InterpolateTTPathKet
  ! Takes the time-temperature path specification and subdivides it for
  ! calculation in isothermal intervals.
  ! Does it based on model of Ketcham et al., in review.
  ! It is calibrated to facilitate 0.5% accuracy for end-member F-apatite by
  ! having a maximum temperature step of 3.5 degrees C when the model
  ! temperature is within 10 C of the total annealing temperature.  Before this
  ! cutoff the maximum temperature step required is 8 C.  If the overall model
  ! time steps are too large, these more distant requirements may not be met.
    
  IMPLICIT NONE
  ! Inputs
  integer numTTDefs,numTTNodes  !numTTNodes = MAX_NUM_TIME_STEP
  double precision time_in(numTTDefs),temp_in(numTTDefs),time_out(numTTNodes),temp_out(numTTNodes)
  real*4 pctPerTimeStep
  real*4 NEAR_ANNEAL_CUTOFF_KET 
  real*4 MAX_TEMP_STEP_NEAR_TA_KET 
  real*4 MAX_TEMP_STEP_KET 
  real*4 KELVINS_AT_0C 
  real*4 SECS_PER_MA
  real*4 Temp_crit ! Critical temperature to decrease time step (depends on thermochronometer)

  ! Outputs
  integer numTTNodes_init 
  integer status  ! return 1 = success, 0 = failure

  ! Locals
  integer dN, n
  real*8 rate, absRate
  real*8 maxTMult, maxTemp
  real*8 nearAnnealTemp, timeStep
  real*8 defTimeStep, tempPerTimeStep
  real*8 currDefTimeStep, altTimeStep
  real*8 endTemp, min_dt

  ! Initialize
  numTTNodes_init = 1
  status = 1
  altTimeStep = 0.0
  pctPerTimeStep = 0.2 ! Needed for He rhov - Minimum time step (Myr)
  NEAR_ANNEAL_CUTOFF_KET = 10.0
  MAX_TEMP_STEP_NEAR_TA_KET = 3.5
  MAX_TEMP_STEP_KET = 8.0
  KELVINS_AT_0C = 273.15
  SECS_PER_MA = 3.15576E13

  temp_out(1) = temp_in(numTTDefs) + KELVINS_AT_0C
  time_out(1) = time_in(numTTDefs) 
  defTimeStep = time_in(numTTDefs) * pctPerTimeStep / 100.0
  min_dt = 0.2 ! Needed for He rhov - Minimum time step (Myr)

  ! Loop through segments (backward)
  do dN = numTTDefs, 2, -1
    rate = (temp_in(dN) - temp_in(dN-1)) / &
          (time_in(dN) - time_in(dN-1) + 1.0E-4)
    absRate = ABS(rate)
    tempPerTimeStep = absRate * defTimeStep

    if (tempPerTimeStep <= MAX_TEMP_STEP_KET) then
      currDefTimeStep = defTimeStep
    elseif (temp_in(dN-1) < Temp_crit) then ! if we passed below critical temperature
      currDefTimeStep = min_dt
    else
      currDefTimeStep = MAX_TEMP_STEP_KET / absRate
    endif

    if (rate > 0.0) then
      maxTMult = 0.0
    else
      maxTMult = -1.0
    endif
    endTemp = temp_in(dN-1) + KELVINS_AT_0C

    ! Near anneal temp
    if (absRate < 0.1) then
      nearAnnealTemp = 1000.0
    else
      nearAnnealTemp = 3.7767 * absRate**0.019837 - NEAR_ANNEAL_CUTOFF_KET
      altTimeStep = MAX_TEMP_STEP_NEAR_TA_KET / absRate
    endif

    ! While loop: subdivide segment
    do while (time_out(numTTNodes_init) > time_in(dN-1))
      if (numTTNodes_init + 1 > numTTNodes) then
        status = 0
        temp_out = temp_out - KELVINS_AT_0C
        return
      endif

      maxTemp = temp_out(numTTNodes_init) + defTimeStep * rate * maxTMult
      if ((rate < 0.0) .and. (maxTemp > endTemp)) maxTemp = endTemp

      timeStep = currDefTimeStep
      if (maxTemp > nearAnnealTemp) then
        if (altTimeStep < defTimeStep) timeStep = altTimeStep
      endif

      ! Final step check
      if (timeStep + 0.001 > time_out(numTTNodes_init) - time_in(dN-1)) then
        time_out(numTTNodes_init+1) = time_in(dN-1)
        temp_out(numTTNodes_init+1) = endTemp
      else
        time_out(numTTNodes_init+1) = time_out(numTTNodes_init) - timeStep
        temp_out(numTTNodes_init+1) = temp_out(numTTNodes_init) - rate * timeStep
      endif

      numTTNodes_init = numTTNodes_init + 1
    enddo
  enddo

  ! Convert Ma → seconds
  do n = 1, numTTNodes_init
    time_out(n) = time_out(n) !* SECS_PER_MA
    temp_out(n) = temp_out(n) - KELVINS_AT_0C
  enddo

end subroutine InterpolateTTPathKet

