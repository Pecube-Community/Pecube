subroutine GOK_FAD_model(tim, temp, nstep, ddot, D0, a, Trap_depth, s, b,&
 rhop,imax, nnf_array,age_array, nb_observation, iobs)

! function to compute the relative trap content from a given time-temperature
! history (tim-temp) of length nstep, given a set of kinetic parameters 
! General order kinetic model with fading (GOK_FAD)
! see Guralnik et al. (2015)


implicit none

integer nstep, nrp, nb_observation, iobs, ntime
double precision tim(nstep), temp(nstep)

double precision, dimension(:), allocatable :: nNf, rprime, pr, inv_tauath, inv_tauth, xkd, xk, T
double precision, dimension(:), allocatable :: nN_temp,Df
double precision, dimension(:,:), allocatable :: nN
double precision Ma, ddot, D0, a, Trap_depth,s, b, rhop, agemax
double precision ddot_out, s_out, rhop_out
double precision kb, Hs, magic_ratio, dt, npr, imax
double precision Temperature, rate
double precision nnf_array(nstep,nb_observation), age_array(nstep,nb_observation)
double precision T1, T2, time1, time2, delta_time, delta_temp, dtemp_max, max_dt
integer i, j, nsub

Ma = 3600*24*365*1.d6
! print *, 'Sample_dose_rate = ',ddot
! print *, 'D0 = ',D0
! print *, 's = ',s
! print *, 'Trap_depth = ',Trap_depth
! print *, 'a = ',a
! print *, 'b = ', b
! print *, 'imax = ',imax
! print *, 'rhop = ',rhop

! Extract parameters
ddot_out = ddot/(1.d3*365.d0*24.d0*3600.d0)!  % Gy/ka to Gy/seconds
s_out = 10.d0**s
rhop_out = 10.d0**rhop
dtemp_max = 1.0d0 ! 1°C maximum temperature change per time step
max_dt = 0.01d0 ! minimum time step for gok
nsub = 1

! Define constants
kb = 8.617343d-5 ! Boltzman constant
Hs = 3.d15 !s value after Huntley (2006) J. Phys. D.
magic_ratio = ddot_out/D0
nrp = 100

! Define rprime range and tau athermic
allocate (rprime(nrp), pr(nrp), inv_tauath(nrp), inv_tauth(nrp))

do i=1,nrp
  rprime(i)= 2.5d0*float(i-1)/(nrp-1)
enddo
pr = 3.d0*rprime**2.d0*exp(-rprime**3.d0)
npr = sum(pr)

inv_tauath = (Hs*exp(-(rhop_out**(-1.d0/3.d0))*rprime))

allocate (T(nstep), nNf(nstep), Df(nstep))
T = temp+273.15d0

! computes nN for a Tt path
allocate (nN(nrp,nstep), nN_temp(nrp), xk(nrp), xkd(nrp))
nN=0.d0
nNf=0.d0
nN_temp =0.d0
dt = 0.d0
do i = 2,nstep
  T1 = T(i-1)
  T2 = T(i)
  time1 = tim(i-1)
  time2 = tim(i)
  delta_time = time1 - time2
  rate = (T2 - T1) / (delta_time * Ma)

  if (temp(i-1).lt.300) then ! We decrease time step for temperature lower than 200°C

    ! first max time step
    if (delta_time.gt.max_dt) then
        ntime = max(1, ceiling(delta_time/ max_dt))
        dt = (delta_time / dble(ntime)) * Ma ! time step in seconds
        
        ! then check for maximum temperature change within one time step
        delta_temp = abs(T2 - T1) / dble(ntime)
        nsub = max(1, ceiling(delta_temp/ dtemp_max))
        ntime = ntime * nsub
        dt = dt / nsub ! time step in seconds
    endif

  else
        dt = delta_time * Ma
        ntime = 1
  endif

  nN_temp = nN(:,i-1)
  do j = 1,ntime
    Temperature = T1 + rate * (dt*(j-0.5)) !Mid-point
    ! Calculate inverse thermal lifetime
    inv_tauth = s_out*exp(-Trap_depth/(kb*Temperature))
    ! Derivatives for integration
    xkd = -a*magic_ratio*(1.d0-nN_temp)**(a-1)-b*(nN_temp)**(b-1)*inv_tauth-inv_tauath
    xk = magic_ratio*(1.d0-nN_temp)**a-(nN_temp)**b*inv_tauth-inv_tauath*nN_temp
    nN_temp = nN_temp+xk*dt/(1.-dt*xkd)
  enddo
  nN(:,i) = nN_temp
  nNf(i) = sum(nN(:,i)*pr)
end do
nNf = nNf/npr
   
  ! Calculate equivalent dose
  Df = 0.d0
  do i = 2,nstep
    if (nNf(i).ge.imax) then
        Df(i) = abs( D0 * log(1 - 0.9999))
    else
        Df(i) = abs( D0 * log(1 - nNf(i)/imax))
    endif
  enddo

  ! Save results to output arrays
  nnf_array(:,iobs) = nNf
  agemax = (2*D0)/ddot/1000 ! Max age in Ma

  do i = 2,nstep
    age_array(i,iobs) = (Df(i)/ddot_out)/Ma
    if (age_array(i,iobs).ge.agemax) then
        age_array(i,iobs) = agemax
    endif
  enddo

! Cleanup
deallocate (rprime, pr, inv_tauath, inv_tauth, T, nN, xk, xkd, nNf,nN_temp, Df)

return

end subroutine GOK_FAD_model
