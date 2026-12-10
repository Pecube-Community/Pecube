
!----------------------------------------------------------------------------------------------------
subroutine Compute_rmr0(rmr0, kinID)
 ! calculate rmr0 from Dpar, Cl, or OH values
 double precision rmr0
 integer kinID
 
 if (kinID.eq.0) then ! from Dpar
      if (rmr0.le.1.75) then
        rmr0 = 0.84
      elseif (rmr0.ge.4.58) then
        rmr0 = 0.0
      else 
        rmr0 = 1.0-exp(0.647*(rmr0-1.75)-1.834)
      endif
 elseif (kinID.eq.1) then ! from Cl apfu
    if (abs(rmr0-1.0).le.0.130) then
        rmr0 = 0.0
    else
        rmr0 = 1.0-exp(2.107*(1.0-abs(rmr0-1.0))-1.834);
    endif
 elseif (kinID.eq.2) then ! from OH apfu
    rmr0 = 0.84*(1.0-(1.0-abs(rmr0-1.0))**4.5);
 elseif (kinID.eq.3) then ! Cl (wt %)
    rmr0 = rmr0 *0.2978
    if (abs(rmr0-1.0).le.0.130) then
        rmr0 = 0.0
    else
        rmr0 = 1.0-exp(2.107*(1.0-abs(rmr0-1.0))-1.834);
    endif
elseif (kinID.eq.4) then ! from rmr0
    rmr0 = rmr0
endif

 end subroutine Compute_rmr0
