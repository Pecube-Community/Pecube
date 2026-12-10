!----------------------------------------------------------------------------------------------------
subroutine FissionTrackAge(time, ztemp,ntime, rho_red,ageAFT, Pecube,rhoST,rmr0,fdist)

 !Compute AFT ages of each grain
 !Rho_r is normalized fission-track density
 
 real rho_std, ageAFT,ts,rho_red(ntime)
 integer ntime, rr,Pecube
 double precision rho_r(ntime,ntime), time(ntime),dtf(ntime),time_interp(ntime),temp_interp(ntime)
 double precision ztemp(ntime), fdist(200),temp_interp2(ntime)
 double precision rmr0
 double precision rhoST
 
 !Estimated fission track density reduction for durango apatite
 !spontaneous mean track length = 14.47 µm
 !mean induced track length = 16.21 µm

 rho_red = 0.
 !Time step
 dtf(2:ntime) = abs(time(2:ntime)-time(1:ntime-1))
 ts = 1e6*365.25*24*3600 !time in s
 time_interp =0.
 temp_interp = 0.
 time_interp(1:ntime-1) = time(1:ntime-1)-dtf(2:ntime)/2

 !interpolate temperature onto grid
 call interpolate(ztemp,temp_interp,time,time_interp,ntime)
 temp_interp2(3:ntime) = temp_interp(2:ntime-1)
 temp_interp = temp_interp2
 temp_interp(2) = (ztemp(1)+ztemp(2))/2
 
 call RD09(time_interp,temp_interp,ntime,rho_r,dtf*ts,rmr0)

 do rr=2,ntime !See Ketcham (2005)
    rho_red(rr) = rho_red(rr-1) + sum(rho_r(2:rr,rr))/(rr-2+1)*dtf(rr)
 enddo

 !AFT age 
 ageAFT =  rho_red(ntime)/rhoST

 if (Pecube.eq.0) then
     write (*,*) 'AFT age (Ma) = ', ageAFT
 endif
 
 
end subroutine FissionTrackAge
