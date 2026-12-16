

!#######################################################################################################################
subroutine GOK_model(tim, temp, nstep, ddot, D0, a, Trap_depth, s, b,&
 imax, nnf_array, ageESR_array, nb_observation, iobs)

! function to compute the relative trap content from a given time-temperature
! history (tim-temp) of length nstep, given a set of kinetic parameters 
! The rate equation uses the general order kinetic model (Guralnik et al., 2015)
! without fading.

implicit none

! Inputs
integer nstep, nb_observation, iobs
double precision tim(nstep), temp(nstep)
double precision ddot, D0, a, Trap_depth, s, b, imax

! Outputs
double precision nnf_array(nstep,nb_observation), ageESR_array(nstep,nb_observation)

! Local parameters
double precision, dimension(:), allocatable :: nNf, T
double precision, dimension(:), allocatable :: Df, nN
double precision Temperature, rate, nN_temp, inv_tauth, xkd, xk

double precision Ma, Ma_inv, agemax
double precision ddot_out, s_out
double precision kb, magic_ratio, dt

integer i, istep, ntime, nsub
double precision T1, T2, time1, time2, delta_time, delta_temp, dtemp_max,max_dt

! Constants
kb = 8.617343d-5 ! Boltzman constant eV/K
Ma = 3600.d0*24.d0*365.d0*1.d6 ! Million year to second
Ma_inv = 1.d0 / Ma
dtemp_max = 1.0d0 ! 1°C maximum temperature change per time step
max_dt = 0.01d0 ! max time step for GOK
nsub = 1
! print *, 'Sample_dose_rate = ',ddot, ddot_out 
! print *, 'D0 = ',D0
! print *, 's = ',s, s_out
! print *, 'Trap_depth = ',Trap_depth
! print *, 'a = ',a
! print *, 'b = ', b
! print *, 'imax = ',imax

! Extract parameters
ddot_out = ddot/(1.d3*365.d0*24.d0*3600.d0) ! Gy/ka to Gy/seconds
s_out = 10.d0**s
magic_ratio = ddot_out/D0

! Allocate arrays
allocate (T(nstep), nNf(nstep), Df(nstep))
allocate (nN(nstep))

! Convert temperature to Kelvin
T = temp+273.15d0
! Initialize arrays
nN=0.d0
nNf=0.d0
nN_temp = 0.d0
dt = 0.d0
! Time integration
do i = 2,nstep
  T1 = T(i-1)
  T2 = T(i)
  time1 = tim(i-1)
  time2 = tim(i)
  delta_time = time1 - time2
  delta_temp = abs(T2 - T1)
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

    ! Start with previous step nN values
    nN_temp = nN(i-1)

    ! Sub-time stepping loop
    do istep = 1, ntime
        Temperature = T1 + rate * (dt*(istep-0.5)) !Mid-point
        ! Calculate inverse thermal lifetime
        inv_tauth = s_out * exp(-Trap_depth / (kb*Temperature))
        ! Derivatives for integration
        xkd = -a*magic_ratio*(1.d0-nN_temp)**(a-1)-b*(nN_temp)**(b-1)*inv_tauth
        xk = magic_ratio*(1.d0-nN_temp)**a - (nN_temp)**b*inv_tauth
        ! Update trap occupancy using implicit Euler method
        nN_temp = nN_temp + xk*dt / (1.-dt*xkd)
    enddo
    ! Save current trap occupancy
    nN(i) = nN_temp
    nNf(i) = nN(i)
    ! print *, 'nN = ',nN(i), Temperature

  end do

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
    ageESR_array(i,iobs) = (Df(i)/ddot_out)/Ma
    if (ageESR_array(i,iobs).ge.agemax) then
        ageESR_array(i,iobs) = agemax
    endif
enddo

! Cleanup
deallocate ( T, nN, nNf, Df)

return

end subroutine GOK_model