


!#########################################################################################
subroutine SSE_BTS_FAD_model(tim, temp, nstep,age_array, ddot, D0, Trap_depth, s,&
 rhop, Eu, nnf_array,imax, nb_observation, iobs)

! function to compute the relative trap content from a given time-temperature
! history (tim-temp) of length nstep, given a set of kinetic parameters 
! the rate equation uses the single saturating exponential growth and
! the band-tail state model for decay (Li and Li (2013))

implicit none

integer nstep, nrp,neb, nb_observation, iobs
double precision tim(nstep), temp(nstep)

double precision, dimension(:), allocatable :: nNf, rprime, pr, T, eb,peb,Df
double precision, dimension(:), allocatable :: inv_tauath,inv_tauth, alpha1
double precision, dimension(:), allocatable :: nN_temp2
double precision, dimension(:,:), allocatable :: nN_temp
double precision, dimension(:,:,:), allocatable :: nN
double precision Temperature, rate

double precision Ma, ddot, D0, Trap_depth,s, rhop, Eu
double precision ddot_out, s_out, rhop_out, imax, agemax
double precision kb, Hs, magic_ratio, dt, npr,npeb,inv_tauth1
double precision nnf_array(nstep,nb_observation), age_array(nstep,nb_observation)
integer i,j,istep,ntime,nsub
double precision T1, T2, time1, time2, delta_time, delta_temp, dtemp_max, max_dt

Ma = 3600*24*365*1.d6
! Extract parameters
ddot_out = ddot*1000/Ma ! Gy/ka to Gy/Ma (in seconds)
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
! print *, 'Eu = ',Eu
! print *, 'rhop = ',rhop, rhop_out
! print *, 'imax = ',imax

! Define constants
kb = 8.617343d-5 ! Boltzman constant
Hs = 3.d15 !s value after Huntley (2006) J. Phys. D.
magic_ratio = ddot_out/D0
nrp = 100
neb = 100

! Define rprime range and tau athermic
allocate (rprime(nrp), pr(nrp), inv_tauath(nrp), inv_tauth(nrp),eb(neb))
allocate (peb(neb))
do i=1,nrp
  rprime(i)= 2.5d0*float(i-1)/(nrp-1)
  inv_tauath(i) = Hs*exp(-(rhop_out**-(1./3))*rprime(i))
enddo
pr = 3.d0*rprime**2.d0*exp(-rprime**3.d0)
npr = sum(pr)

! Distribution of band-tail states
do j=1,neb
 eb(j)=Trap_depth*(j-1)/float(neb-1)
 peb(j)=exp(-eb(j)/Eu)
enddo
npeb=sum(peb)

allocate (T(nstep), nNf(nstep),Df(nstep))
T = temp+273.15d0

! computes nN for a Tt path
allocate (nN(neb,nrp,nstep),nN_temp2(neb),nN_temp(neb,nrp),alpha1(nrp))
nN=0.d0
nNf=0.d0
nN_temp = 0.d0
nN_temp2 = 0.d0
dt = 0.d0
do i = 2,nstep

  T1 = T(i-1)
  T2 = T(i)
  time1 = tim(i-1)
  time2 = tim(i)
  delta_time = time1 - time2
  rate = (T2 - T1) / (delta_time * Ma)

  if (temp(i-1).lt.150) then ! We decrease time step for temperature lower than 200°C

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
    do istep = 1, ntime
        Temperature = T(i-1) + rate * (dt*(istep-0.5)) ! Mid-point
        do j = 1,neb
            inv_tauth1 = s_out*exp(-(Trap_depth-eb(j))/(kb*Temperature));
            alpha1=magic_ratio+inv_tauth1+inv_tauath;
            nN_temp(j,:) = (nN_temp(j,:)+magic_ratio*dt)*(1/(1+dt*alpha1));
            nN_temp2(j) = sum(nN_temp(j,:) * pr);
        enddo
    enddo
    nN_temp2 = peb * nN_temp2;
    nN(:,:,i) = nN_temp;
    nNf(i) = sum(nN_temp2)
enddo

nNf = nNf/(npeb*npr)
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


deallocate (rprime, pr, inv_tauath, inv_tauth, T, nN, peb,eb,nNf,Df)
deallocate (nN_temp2,nN_temp)

return
end subroutine SSE_BTS_FAD_model
