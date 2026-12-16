



!#########################################################################################
subroutine SSE_Gauss_model(tim, temp, nstep, ddot, D0, s, Trap_depth, sigmaEt,&
imax,nnf_array, ageESR_array, nb_observation, iobs)

! function to compute the relative trap content from a given time-temperature
! history (tim-temp) of length nstep, given a set of parameters provided by TL
! experiment (code loosely translated from Rabiul's matlab code)
! trapping_Gauss_Fad (but no FAD for ESR) for Single Saturation Exponential (SSE) model

implicit none

integer nstep, nb_observation, iobs
double precision tim(nstep), temp(nstep)

double precision, dimension(:), allocatable :: nNf, T,Df
double precision, dimension(:), allocatable :: Ea, pEa, inv_tauth, alpha, alpha2
double precision, dimension(:), allocatable :: nN_temp
double precision, dimension(:,:), allocatable :: nN, D_array
double precision Temperature, rate

double precision Ma, ddot, D0, Trap_depth, s, sigmaEt, agemax
double precision ddot_out, s_out, imax
double precision kb, magic_ratio, dEa, dt, pi, npEa
double precision nnf_array(nstep,nb_observation), ageESR_array(nstep,nb_observation)
double precision T1, T2, time1, time2, delta_time, delta_temp, dtemp_max, max_dt
integer i, nEa,istep,ntime,nsub

Ma = 3600*24*365*1.d6
! Extract parameters
ddot_out = ddot*1000/Ma ! Gy/s
!ddot = params(1)
s_out = 10.d0**s
dtemp_max = 1.0d0 ! 1°C maximum temperature change per time step
max_dt = 0.01 ! maximum time step is 10 000 years
nsub = 1
! print *, 'Sample_dose_rate = ',ddot, ddot_out 
! print *, 'D0 = ',D0
! print *, 's = ',s, s_out
! print *, 'Trap_depth = ',Trap_depth
! print *, 'sigmaEt = ',sigmaEt
! print *, 'imax = ',imax

! Define constants
kb = 8.617343d-5 
magic_ratio = ddot_out/D0
dEa = 0.01d0 

! Create variables for GAUSS model Lambert et al (Submitted)
nEa = 100
allocate (Ea(nEa), pEa(nEa))
Ea =  (/((5.d0*i)/nEa, i=1,nEa)/)
nEa = size(Ea)
pi = 4.d0*atan(1.d0)
pEa = exp(-0.5d0*((Ea-Trap_depth)/sigmaEt)**2)/(sigmaEt*sqrt(2.d0*pi))
npEa = sum(pEa)

allocate (T(nstep), nNf(nstep), Df(nstep))
T = temp+273.15d0

! computes nN for the random Tt path
allocate (nN(nea,nstep),inv_tauth(nEa),alpha(nEa),alpha2(nEa),D_array(nea,nstep))
allocate (nN_temp(nEa))
nN=0.d0
nNf=0.d0
nN_temp = 0.d0
dt = 0.d0
do i = 2,nstep
  T1 = T(i-1)
  T2 = T(i)
  time1 = tim(i-1)
  time2 = tim(i)
  delta_time = time1 - time2
 rate = (T2 - T1) / (delta_time * Ma)

  if (temp(i-1).lt.250) then ! We decrease time step for temperature lower than 200°C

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
    do istep = 1, ntime
        Temperature = T1 + rate * (dt*(istep-0.5)) !Mid-point
        inv_tauth = s_out*exp(-Ea/(kb*Temperature))
        alpha = magic_ratio + inv_tauth
        ! alpha2 = ddot_out + D0*inv_tauth
        nN_temp = (nN_temp+magic_ratio*dt)*(1.d0/(1.d0+dt*alpha))
        ! D_array(:,i) = (D_array(:,i-1)+dt*ddot_out)*((dt*ddot_out)/((dt*ddot_out)+dt*alpha))
        ! D_array(:,i) = (D_array(:,i-1)+dt*ddot_out)*(1.d0/(1.d0+dt*alpha))
        ! Df(i) = dot_product(pEa,D_array(:,i))
    enddo
    nN(:,i) = nN_temp
    nNf(i) = dot_product(pEa, nN_temp)
end do

nNf = nNf/npEa
! Calculate equivalent dose
Df = 0.d0
do i = 2,nstep
    if (nNf(i).ge.imax) then
        Df(i) = abs( D0 * log(1 - 0.9999))
    else
        Df(i) = abs( D0 * log(1 - nNf(i)/imax))
    endif
enddo
 ! print *, 'nnf = ', nNf(nstep), imax, D0, Df(nstep), ddot_out, npEa
! print *, 'nnf = ', nNf
! ESRModel = nNf(nstep)
 nnf_array(:,iobs) = nNf
 agemax = (2*D0)/ddot/1000 ! in Ma
 do i = 2,nstep
    ageESR_array(i,iobs) = (Df(i)/ddot_out)/Ma
    if (ageESR_array(i,iobs).ge.agemax) then
        ageESR_array(i,iobs) = agemax
    endif
enddo
! ageESR_array(:,iobs) = -1/(ddot/D0) * log(1 - nNf) / 1000 ! Ma
deallocate (Ea, pEa, T, nN, nNf, inv_tauth, alpha, alpha2,Df,D_array)

return
end subroutine SSE_Gauss_model
