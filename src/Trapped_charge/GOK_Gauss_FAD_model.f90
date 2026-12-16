

!#########################################################################################
subroutine GOK_Gauss_FAD_model(tim, temp, nstep, age_array,ddot, D0, s, Trap_depth, sigmaEt,rhop,&
                            a,imax,nnf_array, nb_observation, iobs)

! function to compute the relative trap content from a given time-temperature
! history (tim-temp) of length nstep, given a set of kinetic parameters 
! trapping GOK Gauss model with fading (athermal detrapping) 
implicit none

integer nstep, nrp, nb_observation, iobs, ntime
double precision tim(nstep), temp(nstep), inv_tauth

double precision, dimension(:), allocatable :: nNf, T,Df
double precision, dimension(:), allocatable :: Ea, pEa,rprime, pr, inv_tauath,xkd, xk
double precision, dimension(:), allocatable :: nN_temp2
double precision, dimension(:,:), allocatable :: nN2, nN_temp
double precision, dimension(:,:,:), allocatable :: nN
double precision Temperature, rate, nN_temp3

double precision Ma, ddot, D0, Trap_depth, s, sigmaEt, rhop, agemax
double precision ddot_out, s_out, rhop_out, a, Hs, imax
double precision kb, magic_ratio, dt, pi, npEa, npr
double precision nnf_array(nstep,nb_observation), age_array(nstep,nb_observation)
integer i,j,k, nEa,istep, nsub
double precision T1, T2, time1, time2, delta_time, delta_temp, dtemp_max,max_dt

Ma = 3600*24*365*1.d6
! Extract parameters
ddot_out = ddot*1000/Ma ! Gy/s
!ddot = params(1)
s_out = 10.d0**s
rhop_out = 10.d0**rhop
if (rhop_out.lt.0) rhop_out = 0.d0
dtemp_max = 1.0d0 ! 1°C maximum temperature change per time step
max_dt = 0.01 ! maximum time step is 10 000 years
nsub = 1
! print *, 'Sample_dose_rate = ',ddot, ddot_out 
! print *, 'D0 = ',D0
! print *, 's = ',s, s_out
! print *, 'Trap_depth = ',Trap_depth
! print *, 'sigmaEt = ',sigmaEt
! print *, 'a = ',a
! print *, 'rhop = ',rhop
! print *, 'imax = ', imax
! Define constants
kb = 8.617343d-5 
Hs = 3.d15 !s value after Huntley (2006) J. Phys. D.
magic_ratio = ddot_out/D0
nrp = 100

! Define rprime range and tau athermic
allocate (rprime(nrp), pr(nrp), inv_tauath(nrp))
  do i=1,nrp
  rprime(i)= 2.5d0*float(i-1)/(nrp-1)
  enddo
pr = 3.d0*rprime**2.d0*exp(-rprime**3.d0)
npr = sum(pr)

inv_tauath = (Hs*exp(-(rhop_out**(-1.d0/3.d0))*rprime))

! Create variables for GAUSS model Lambert et al (Submitted)
nEa = 100
allocate (Ea(nEa), pEa(nEa))
Ea =  (/((5.d0*i)/nEa, i=1,nEa)/)
pi = 4.d0*atan(1.d0)
pEa = exp(-0.5d0*((Ea-Trap_depth)/sigmaEt)**2)/(sigmaEt*sqrt(2.d0*pi))
npEa = sum(pEa)

allocate (T(nstep), nNf(nstep), Df(nstep))
T = temp+273.15d0


! computes nN for the random Tt path
allocate (nN(nrp,nEa,nstep), nN2(nrp,nstep), xk(nrp), xkd(nrp))
allocate (nN_temp(nrp,nEa), nN_temp2(nrp))
nN=0.d0
nNf=0.d0
nN_temp=0.d0
nN_temp3 = 0.d0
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

    nN_temp = nN(:,:,i-1)
    nN_temp2 = 0.d0
    do istep = 1,ntime
      Temperature = T(i-1) + rate * (dt*(istep-0.5)) !Mid-point
      do j=1,nEa
        inv_tauth = s_out*exp(-Ea(j)/(kb*Temperature))
        xkd = -a*magic_ratio*(1.d0-nN_temp(:,j))**(a-1)-inv_tauth-inv_tauath
        xk = magic_ratio*(1.d0-nN_temp(:,j))**a-(nN_temp(:,j))*inv_tauth-inv_tauath*nN_temp(:,j)
        nN_temp(:,j) = (nN_temp(:,j)+xk*dt/(1.-dt*xkd))
    enddo

    do k=1,nrp
        nN_temp2(k) = sum(nN_temp(k,:)*pEa)/npEa
    enddo

    nN_temp3 =  sum(nN_temp2(:)*pr)/npr

    enddo
    nN(:,:,i) = nN_temp
    nNf(i) = nN_temp3
end do

Df = 0.d0
do i = 2,nstep
    if (nNf(i).ge.imax) then
        Df(i) = abs( D0 * log(1 - 0.9999))
    else
        Df(i) = abs( D0 * log(1 - nNf(i)/imax))
    endif
enddo


nnf_array(:,iobs) = nNf

! The age is modelled from the calculated n/N value and by calculating an equivalent dose df, this is to remain as close as possible to the definition of observed ages
 agemax = (2*D0)/ddot/1000 ! in Ma
 do i = 2,nstep
    age_array(i,iobs) = (Df(i)/ddot_out)/Ma
    if (age_array(i,iobs).ge.agemax) then
        age_array(i,iobs) = agemax
    endif
enddo


deallocate (rprime, pr, inv_tauath, Ea, pEa, T, nN, nNf,xkd, xk, Df)
deallocate (nN_temp,nN_temp2)

return
end subroutine GOK_Gauss_FAD_model
