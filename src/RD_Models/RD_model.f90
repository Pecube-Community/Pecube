!----------------------------------------------------------------------------------------------------
subroutine RD_model(diffusivities,rhov,RDmodel,ntime,D0,Ea,rho_r,temperature,time,He_flag,&
                    Uppm_array,Thppm_array,nrad,data_ADAM_array,grainsize,eU)

! This subroutine computes diffusivities from diffusion/radiation damage models.
! Radiation model <5 for apatite, >= 5 for zircon
! time in years

! Set variables
integer nrad, He_flag,RDmodel
real*4 lambda235, lambda238, lambda232, lambdaf, R
real,dimension(:),allocatable:: annealedDam
real*4 ETrap, psi, omega, etaq, Letch
real*4 t1, t2, trapDiff, temp, qfac, cfac, Eb, eU
real diffusivities(ntime), rhov(ntime)
real Uppm_array(nrad), Thppm_array(nrad)
double precision time(ntime),temperature(ntime)
real *8 D0, Ea
double precision rho_r(ntime,ntime)
double precision,dimension(3,1000000)::data_ADAM_array
real *4 grainsize
real U235atom(nrad),U238atom(nrad),TH232atom(nrad), alphae(ntime)
double precision fa, Ba, DI, lint, tort,SV,Dtort,dtf(ntime)
real*4 D01, E1,DN17,DN17a2
real lint_lattice,ts

! Decay constants
lambda232 = 4.948e-11
lambda238 = 1.511e-10
lambda235 = 9.849e-10
lambdaf = 8.46e-17
! Parameters
psi = 1.0e-13
omega = 1e-22
ETrap = 34 !Activation Energy for traps (kJ/mol)
etaq = 0.91 !For Durango
c = 3e-7 !(ppm/Ma)
Eb = 31.4 !kJ/mol
Letch = 8.15e-4 !Half of total etchable FT length
R = 0.008314472 ! kj/mol.k
! Zircon
Ba = 5.48e-19 ! g amorphized per alpha event
SV = 1.669 ! nm^-1 track surface to volume ratio
lint_lattice = 45920 ! nm, extrapolated to a zircon with 1e14 alphas/g
D01 = 193188 ! cm^2/s
E1 = 165 !KJ/mol
cfac = 3e-7 !1/(ppm.Ma)

! debug
!print *, 'Parameters RD_models: ', RDmodel,ntime,D0,Ea,He_flag,Uppm_array(nrad),Thppm_array(nrad),nrad,grainsize,eU

! Get diffusivity
! Compute effective track density
allocate(annealedDam(ntime))
annealedDam = 0.
alphae = 0.

if (RDmodel.eq.3) then !Flowers - Apatite --------------------------------------------------------
    do i=2,ntime
        annealedDam(i) = sum(rho_r(2:i,i)*(lambdaf/lambda238)*rhov(i)*etaq*Letch)
    enddo

    ! Get diffusivities
    do i=1,ntime-1
        temp = (temperature(i)+273.15 + temperature(i+1)+273.15) / 2 ! average temperature
        trapDiff = psi * annealedDam(i+1) + omega * annealedDam(i+1)**3
        diffusivities(i) = (D0*exp(-Ea/(R*temp)))/(1+ ( trapDiff*exp(ETrap/(R*temp)) ))*1e8 !µm²/s
    enddo

elseif (RDmodel.eq.2) then ! means Gautheron et al.(2009) ----------------------------------------
    
    ! Get diffusivities
    do i=2,ntime
        annealedDam(i) = sum(rho_r(2:i,i))*(time(i-1)-time(i))/(maxval(time)-time(i))
    enddo
    
    do i=1,ntime-1
        temp = (temperature(i)+273.15 + temperature(i+1)+273.15) / 2
        qfac = cfac * eU * annealedDam(i+1) * (maxval(time)-time(i))
        diffusivities(i) = (D0*exp(-Ea/(R*temp)))/(1+qfac*exp(Eb/(R*temp)))*1e8 !µm²/s
    enddo
    
elseif (RDmodel.eq.4) then !Willett et al. (2017) ------------------------------------------------
    call RD17(time,temperature,ntime,nrad,Uppm_array,Thppm_array,grainsize*1e-4,&
    D0/(grainsize*1e-4)**2,He_flag,diffusivities,rhov(ntime),data_ADAM_array)
    diffusivities(:) = (/diffusivities(2:size(diffusivities)),0./)

elseif (RDmodel.eq.6) then ! Guenthner et al. 2013 - Zircon --------------------------------------

    rhor_r = 0.d0
    dtf(2:ntime) = abs(time(2:ntime)-time(1:ntime-1))
    ts = 1e6*365.25*24*3600 !time in s

    call Guenthner13(ntime,time,temperature,rho_r,dtf*ts)
    ! Compute alpha dose - parent concentration in atoms/g
    U235atom = ((Uppm_array/1e6)*0.007204/238.02891)*6.02214179e23
    U238atom = ((Uppm_array/1e6)*0.992745/238.02891)*6.02214179e23
    TH232atom = ((Thppm_array/1e6)/232.03805)*6.02214179e23
    do i=1,ntime-1
      alphae(i) = 8*U238atom(1)*(exp(lambda238*time(i)*1e6)-exp(lambda238*time(i+1)*1e6)) &
        + 7*U235atom(1)*(exp(lambda235*time(i)*1e6)-exp(lambda235*time(i+1)*1e6)) &
        + 6*TH232atom(1)*(exp(lambda232*time(i)*1e6)-exp(lambda232*time(i+1)*1e6)) 
    enddo
    ! Equivalent alpha dose
    do i=1,ntime-1
        annealedDam(i) = annealedDam(i) + alphae(i)*sum(rho_r(2:i+1,i+1))
    enddo
    do i=1,ntime-1
        temp = (temperature(i)+273.15 + temperature(i+1)+273.15) / 2
        fa = 1 - exp(-Ba * annealedDam(i))
        DI = 1 - exp(-Ba * annealedDam(i)*3)
        lint = 4.2 / (fa*SV) - 2.5
        tort = (lint_lattice/lint)**2
        Dtort = (1/tort)*D01*exp(-E1/(R*temp)) ! cm^2/s
        Dtorta2 = Dtort / (grainsize*(1/1e4)*(1-DI))**2 ! 1/s
        DN17 = D0 * exp(-Ea/(R*temp)) !cm^2/s
        DN17a2 = DN17/(grainsize*(1/1e4)*DI)**2 ! 1/s
        diffusivities(i) = (DI/DN17a2+(1-DI)/Dtorta2)**(-1) ! cm^2/s
        diffusivities(i) = diffusivities(i)*(grainsize)**2! um^2/s
    enddo
  
else ! No radiation damage model ------------------------------------------------------------------
      do i=1,ntime-1
          temp = (temperature(i)+273.15 + temperature(i)+273.15) /2
          if (He_flag.eq.1) then
              temp = temperature(i)+273.15
          endif
          diffusivities(i) = D0*exp(-Ea/(R*temp))*1e8; !µm²/s
      enddo
endif
  

deallocate (annealedDam)

end subroutine RD_model
