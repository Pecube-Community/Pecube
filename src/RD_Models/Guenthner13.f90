


!-------------------------------------------------------------------------------------------
subroutine Guenthner13(ntime,time,temperature,damage,dtf)

  ! Damage annealing model for Zircon - Guenthner et al. 2013
  ! provided by William Guenthner - University of Illinois
  
  implicit none
  
  integer ntime, i, j
  double precision time(ntime),temperature(ntime)
  double precision damage(ntime,ntime),temp,teq,rcb2(ntime,ntime),t
  double precision c0,c1,c2,c3,alpha,eqTotAnnLen,last_rs,dtf(ntime)
  
  ! Fitting coefficients of Yamada data
  c0 = 6.24534
  c1 = -0.11977
  c2 = -314.937
  c3 = -14.2868
  alpha = - 0.05721
  
  ! Create damage array to hold tracks
  rcb2 = 0.
  do i=2,ntime
     temp = (temperature(i-1)+temperature(i))/2 +273.15
     rcb2(i,i) = 1./( (c0+c1*(log(dtf(i))-c2) / (log(1/temp)-c3))**(1/alpha)+1)
  enddo

  do i=3,ntime
      temp = (temperature(i-1)+temperature(i))/2+273.15
      do j=2,i-1
          last_rs = rcb2(j,i-1)
          teq = exp(c2 + ((log(1/temp)-c3)/c1)*((((1/last_rs)-1)**alpha)-c0))
          rcb2(j,i) = 1/( (c0 + c1* (log(dtf(j)+teq)-c2) / ((log(1./temp))-c3) )**(1./alpha) + 1 )
      enddo
   enddo

  ! Volume conversion
  damage(:,:) = 1.25*(rcb2(:,:) - 0.2)
  
  ! Suppress situations where damage < equivalent total annealing length
  eqTotAnnLen = 0.36/1.25 + 0.2
  do i=1,ntime
     do j=1,ntime
         if (damage(i,j).lt.eqTotAnnLen) then
             damage(i,j) = 0.
         endif
     enddo
   enddo
   !print *, 'damages = ', damage

    
end subroutine Guenthner13
