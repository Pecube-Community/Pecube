
program calculate_ages_specific
!-------------------------------------------------------------------------------
! % This script computes (U-Th)/He ages and FT on apatite and zircon, and simulates degassing experiments to predict
! % 4He/3He profiles. It can be called after a Pecube run to calculate ages, if the thermal paths
! % are unchanged. The routine to calculate thermochronometer ages are shared with Pecube.
! %
! % It includes alpha ejection models and alpha stopping distances from:
! %  Farley et al. (1996)
! %  Ketcham et al. (2011)
! % 
! % It also includes radiation damage models from
! %  Flowers et al. (2009)
! %  Gautheron et al. (2009)
! %  Willett et al. (2017)
! %
! %

! % Last updates: 12/03/2026
! % Author: Maxime Bernard

!################### Initiate variables ####################

implicit none

character*5 run
integer :: io,numarg,ngrains,i,nsamples,TotGrains,j,nstep,istep,ntemp,rr
character*9 arg
double precision,dimension(:),allocatable::time
double precision time_step_array(1000),temp_step_array(1000)
integer, dimension(:), allocatable:: ngrains_array
! 4He/3He thermochronometer parameters
double precision,dimension(:),allocatable::He_ratio,TotHe3_released,He_ratioEjec
double precision,dimension(:,:),allocatable::TotHe3_released_array,He_ratioEjec_array,He_ratio_array
double precision,dimension(:,:),allocatable::temperature_samples,Heating_schedule,temperature_samples_temp
double precision, dimension(:,:), allocatable :: Step_duration,Step_temperature,RsRb,dRsRb,Sum3He,dSum3He 
integer :: nstep_He43,nsteps_He43_array(50),col_Heating,row_Heating,He43_flag, nb_He43, nb_step_max
integer :: khe, cnt_43
double precision,dimension(:),allocatable:: He43obs,SF3Heobs
real, dimension(:), allocatable :: UPPM43,THPPM43,RMR043,age43,dage43,size43, age43_obs
character(len=20), dimension(:), allocatable :: sample_list_He43
! Other parameters
integer :: ntime,kg,ks,cnt,ntime_temp,Graincounter
integer :: AHe_flag, AFT_flag, ZHe_flag,KAr_flag,BAr_flag,MAr_flag,HAr_flag,nb_ADAM_data
integer :: THL_flag, OSL_flag, ESR_flag
real,dimension(:,:),allocatable::ageAHe_array,ageAFT_array,ageZHe_array
real,dimension(:,:),allocatable::ageKAr_array,ageBAr_array,ageMAr_array,ageHAr_array
real,dimension(:,:),allocatable::MFTL_array, DMFTL_array
real,dimension(:),allocatable::ageTime
double precision,dimension(:,:),allocatable::rho_r
double precision data_ADAM_array(3,1000000)
real *4 Ug, Thg
real *4 gsize,grainsize,dt0
real *8 D0,Ea
real *8 D0z,Eaz !Zircon
real *8 D0k,Eak !Feldspar
real *8 D0b,Eab !Biotite
real *8 D0m,Eam !Muscovite
real *8 D0h,Eah !Hornblende
character*4 c(9999)
character*20 sample_name(300)
character*3 grain_ID
character*12 cdummy
integer sample_temp_flag, irec
character*20 dataFolder
real,dimension(:),allocatable::AHEOBS,THLOBS,OSLOBS,ESROBS
real,dimension(:),allocatable::AFTOBS,ZHEOBS,ZFTOBS
real,dimension(:),allocatable::KAROBS,BAROBS,MAROBS
real,dimension(:),allocatable::HAROBS,FT01OBS,FT02OBS
real,dimension(:),allocatable::FT03OBS,FT04OBS,FT05OBS
real,dimension(:),allocatable::FT06OBS,FT07OBS,FT08OBS
real,dimension(:),allocatable::FT09OBS,FT10OBS,FT11OBS,FT12OBS
real,dimension(:),allocatable::FT13OBS,FT14OBS,FT15OBS,FT16OBS
real,dimension(:),allocatable::FT17OBS,FT18OBS,FT19OBS,FT20OBS
real,dimension(:),allocatable::gsize_array,gsizez_array,Ug_array,Thg_array,Ugz_array,Thgz_array
double precision, dimension(:), allocatable:: KINAFT, KINAHE
integer,dimension(:),allocatable::AFT_Obs, AHE_Obs, ZHE_Obs, ThL_Obs, OSL_Obs, ESR_Obs
integer,dimension(:),allocatable::KAR_Obs, BAR_Obs, MAR_Obs, HAR_Obs
real,dimension(:),allocatable::rho_red
double precision, dimension(:), allocatable:: dtf
double precision,dimension(:),allocatable::time_interp,temp_interp
! AFT
double precision oldest_age,final_age, predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist,Init_FTL_value
double precision fdist(200)
integer Init_FTL_Model, kinFTLID
double precision ts, rhoST
logical is_unix

!##################### Input Parameters ####################
! The input parameters are read from the samples_settings.txt file created by 
! PecubeGUI
 
! Alpha_Flag = To account for alpha ejection (0:no computation, 1: Ejection, 2:Redistribution (not yet available))
! Alpha_Ejec_Flag = alpha ejection stopping distances to consider (0:no computation, 1:Farley, 2: Ketcham)
! RDmodel = Radiation Damage model (0:no RD model, 1:Flowers 2009, 2: Willett 2017) 
! ztime = time vector of a thermal history (Ma)
! ztemp = temperature vector of a thermal history (°C)
! ztime_heating = duration vector of a heating schedule (hours) - 4He/3He 
! ztemp_heating = temperature vector of a heating schedule (°C) - 4He/3He 
 
! Flags
integer Alpha_flag
integer RDmodel, Alpha_Ejec_flag, dummy
integer DiffzModel,AnnModel
real dummyReal
 
! Thermal Scenarios
double precision,dimension(:),allocatable::ztime_double,ztemp_double
real, dimension(:),allocatable:: ztemp_real,ztime_real
double precision,dimension(:),allocatable:: ztime_heating,ztemp_heating
real*4,dimension(:),allocatable::ztime,ztemp


! Ages
real age
 
write (*,*) '-------------------------------------------------------------'
write (*,*) '--------------- Computing Samples specific ------------------'
write (*,*) '-------------------------------------------------------------'

! Get the folder name (Pecube project)
numarg=command_argument_count()
if (numarg.eq.0) then
write (*,*) 'You need to specify a run directory (i.e. RUN00 for example)'
stop 'End of run'
else
   call getarg (1,arg)
   run = arg
endif

! Initiate writing file number 
do i = 1, 9999
write (c(i),'(i4)') i
if (i.lt.10) c(i)(1:3)='000'
if (i.lt.100) c(i)(1:2)='00'
if (i.lt.1000) c(i)(1:1)='0'
enddo
      
! Check Os system
call GetOperatingSystem(is_unix)
!---------------------------------------------
!--------- Read samples specific file --------
!---------------------------------------------
! To retrieve the flags and parameters for age computation
! ngrains_array = array with the number of grain per sample
! gsize_array = grain size for each grain (µm)
! Ug_array = Uranium concentration for each grain (ppm) - assumed to be uniform
! Thg_array = Thorium concentration for each grain (ppm) - assumed to be uniform

! Open and read the input file Samples_settings.txt
if (is_unix) then
    open (52,file=run//'/data/Samples_settings.txt',status='old',action='read',err=991)
    goto 992
    991 write (*,*) 'Cant open '//run//'/data/Samples_settings.txt'
    stop
else 
    open (52,file=run//'\data\Samples_settings.txt',status='old',action='read',err=999)
    goto 992
    999 write (*,*) 'Cant open '//run//'\data\Samples_settings.txt'
    stop
endif
992 continue

read (52,*) dataFolder
read (52,*) nsamples
read (52,*) TotGrains
!---------------------------------------------
!----- Read observation from data file -----
!---------------------------------------------
allocate  (AHEOBS(TotGrains), THLOBS(TotGrains), OSLOBS(TotGrains), ESROBS(TotGrains),&
    AFTOBS(TotGrains),ZHEOBS(TotGrains),&
    ZFTOBS(TotGrains),KAROBS(TotGrains),BAROBS(TotGrains),&
    MAROBS(TotGrains),HAROBS(TotGrains),FT01OBS(TotGrains),&
    FT02OBS(TotGrains),FT03OBS(TotGrains),FT04OBS(TotGrains),&
    FT05OBS(TotGrains),FT06OBS(TotGrains),&
    FT07OBS(TotGrains),FT08OBS(TotGrains),FT09OBS(TotGrains),&
    FT10OBS(TotGrains),FT11OBS(TotGrains),&
    FT12OBS(TotGrains),FT13OBS(TotGrains),FT14OBS(TotGrains),&
    FT15OBS(TotGrains),FT16OBS(TotGrains),&
    FT17OBS(TotGrains),FT18OBS(TotGrains),FT19OBS(TotGrains),&
    FT20OBS(TotGrains),gsize_array(TotGrains),Ug_array(TotGrains),Thg_array(TotGrains),&
    gsizez_array(TotGrains),Ugz_array(TotGrains),Thgz_array(TotGrains))
allocate (ThL_Obs(TotGrains),OSL_Obs(TotGrains),ESR_Obs(TotGrains))
allocate (AFT_Obs(TotGrains),AHE_Obs(TotGrains),ZHE_Obs(TotGrains))
allocate (KAR_Obs(TotGrains),BAR_Obs(TotGrains),MAR_Obs(TotGrains),HAR_Obs(TotGrains))
allocate (KINAFT(TotGrains), KINAHE(TotGrains))

ThL_Obs = -9999
OSL_Obs = -9999
ESR_Obs = -9999
AFT_Obs = -9999
AHE_Obs = -9999
ZHE_Obs = -9999
KAR_Obs = -9999
BAR_Obs = -9999
MAR_Obs = -9999
HAR_Obs = -9999
KINAHE = -9999
KINAFT = -9999
call read_observations(run,dataFolder,TotGrains,nsamples,&
        gsize_array,Ug_array,Thg_array,KINAHE,KINAFT,gsizez_array,Ugz_array,Thgz_array,&
        AFT_Obs,AHE_Obs,ZHE_Obs,KAR_Obs,BAR_Obs,MAR_Obs,HAR_Obs,is_unix)
        
!-----------------------------------------------
read (52,*) AHe_flag,ZHe_flag,AFT_flag,KAr_flag,BAr_flag,MAr_flag,HAr_flag,THL_flag,&
            OSL_flag, ESR_flag
read (52,*) He43_flag
 ! Zonation not considered (yet)
read (52,*) dummy
! sample names
do i=1,nsamples
    read (52,*) sample_name(i),dummyReal,dummyReal,dummyReal
enddo

! Read the number of grain for each sample
allocate (ngrains_array(nsamples))
do i=1,nsamples
    read (52,*) ngrains_array(i)
enddo

! Read other flags
read (52,*) Alpha_flag,Alpha_Ejec_Flag,RDModel,D0,Ea ! Apatite He
read (52,*) DiffzModel,D0z,Eaz ! Zircon He
read (52,*) kinFTLID,Init_FTL_Model,AnnModel,rhoST,Init_FTL_value ! Apatite Fission track
read (52,*) D0k, Eak ! KAr
read (52,*) D0b, Eab ! BAr
read (52,*) D0m, Eam ! MAr
read (52,*) D0h, Eah ! HAr

if (He43_flag.eq.1) then
    !Read number of 4He/3He profiles
    call get_number_43He (dataFolder, nb_He43, is_unix, run, nsteps_He43_array)

    ! allocate arrays
    allocate (sample_list_He43(nb_He43))
    allocate (size43(nb_He43),age43(nb_He43),dage43(nb_He43),UPPM43(nb_He43),age43_obs(nb_He43))
    allocate (THPPM43(nb_He43), RMR043(nb_He43))

    ! Read 4He/3He observations
    nb_step_max = maxval(nsteps_He43_array) ! take max number of heating step across spectra
    allocate (Step_duration(nb_step_max,nb_He43),Step_temperature(nb_step_max,nb_He43),RsRb(nb_step_max,nb_He43))
    allocate (dRsRb(nb_step_max,nb_He43),Sum3He(nb_step_max,nb_He43),dSum3He(nb_step_max,nb_He43))

    call read_data_files_for_43He_age_specific (dataFolder, nb_He43, is_unix,run, sample_list_He43,&
    size43,age43_obs,dage43,UPPM43, THPPM43, RMR043, nb_step_max, Step_temperature,Step_duration,&
    Sum3He,dSum3He,RsRb,dRsRb)

endif
close (52)

!Print within the console
write(*,*) 'Number of samples =' ,nsamples
write(*,*) 'Number of grains =', TotGrains
write(*,*) 'Thermochronometers to predict:'
if (AHe_flag.eq.1) then
    write(*,*) 'Apatite He: '
    if (Alpha_Ejec_Flag.eq.1) then
        write(*,*) '    Alpha stopping distances: ', 'Farley et al. (1996)'
    elseif (Alpha_Ejec_Flag.eq.2) then 
        write(*,*) '    Alpha stopping distances: ', 'Ketcham et al. (2011)'
    else
        write(*,*) '    Alpha stopping distances: ', 'no'
    endif

    if (RDModel.eq.0) then
        write(*,*) '    Diffusion model: ', 'Farley et al. (2000)'
    elseif (RDModel.eq.1) then
        write(*,*) '    Diffusion model: ', 'Shuster et al. (2006)'
    elseif (RDModel.eq.2) then
        write(*,*) '    Diffusion model: ', 'Gautheron et al. (2009)'
    elseif (RDModel.eq.3) then
        write(*,*) '    Diffusion model: ', 'Flowers et al. (2009) - RDAAM'
    elseif (RDModel.eq.4) then
        write(*,*) '    Diffusion model: ', 'Willett et al. (2017) - ADAM'
    endif

    write(*,*) '    D0 = ', D0, ' cm2/s'
    write(*,*) '    Ea = ', Ea, ' kJ/mol'
endif

if (He43_flag.eq.0) then
    write(*,*) 'Predict 4He/3He profiles: ', 'no'
else
    write(*,*) 'Predict 4He/3He profiles: ', 'yes'
endif

if (AFT_flag.eq.1) then
	write(*,*) 'Apatite FT: '
	if (kinFTLID.eq.0) then 
		write(*,*) '    kinetic annealing on: Dpar'
	elseif (kinFTLID.eq.1) then
	    write(*,*) '    kinetic annealing on: cl (apfu)'
	elseif (kinFTLID.eq.2) then
		write(*,*) '    kinetic annealing on: OH (apfu)'
	elseif (kinFTLID.eq.3) then
		write(*,*) '    kinetic annealing on: Cl (wt %)'
	elseif (kinFTLID.eq.4) then
		write(*,*) '    kinetic annealing on: rmr0'
	endif
	
	if (Init_FTL_Model.eq.0) then
		write(*,*) '    Initial track length from: single value'
	elseif (Init_FTL_Model.eq.1) then
		write(*,*) '    Initial track length from: kinetic parameter' 
	else
		write(*,*) ' Initial track length from: wrong input value'
	endif
	
	write (*,*) '    Initial FT length: ', Init_FTL_value
	
	if (AnnModel.eq.0) then
		write(*,*) '    FT annealing model: depreciated (use 2: ketcham et al., 2007)'
	elseif (AnnModel.eq.1) then
		write(*,*) '    FT annealing model: depreciated (use 2: ketcham et al., 2007)'
	elseif (AnnModel.eq.2) then
		write(*,*) '    FT annealing model: Ketcham et al. (2007)'
	else
		write(*,*) '    FT annealing model: wrong value (use 2: ketcham et al., 2007)'
	endif
	
	write(*,*) '    Density reduction in standard: ', rhoST
	
endif

if (ZHe_flag.eq.1) then
  write(*,*) 'Zircon He: '
   write(*,*) '     D0 = ', D0z,  ' cm2/s'
   write(*,*) '     Ea = ', Eaz, ' kJ/mol'
   if (DiffzModel.eq.5) then
       write(*,*) '    Diffusion model: ', 'Reiners et al. (2004)'
   elseif (DiffzModel.eq.6) then
       write(*,*) '    Diffusion model: ',  'Guenthner et al. (2013)'
   endif
endif
if (KAr_flag.eq.1) then
  write(*,*) 'Feldspar Ar: '
   write(*,*) '     D0 = ', D0k,  ' cm2/s'
   write(*,*) '     Ea = ', Eak,  ' kJ/mol'
endif
if (BAr_flag.eq.1) then
  write(*,*) 'Biotite Ar: '
   write(*,*) '     D0 = ', D0b,  ' cm2/s'
   write(*,*) '     Ea = ', Eab,  ' kJ/mol'
endif
if (MAr_flag.eq.1) then
  write(*,*) 'Muscovite Ar: '
   write(*,*) '     D0 = ', D0m,  ' cm2/s'
   write(*,*) '     Ea = ', Eam,  ' kJ/mol'
endif
if (HAr_flag.eq.1) then
  write(*,*) 'Hornblende Ar: '
   write(*,*) '     D0 = ', D0h,  ' cm2/s'
   write(*,*) '     Ea = ', Eah,  ' kJ/mol'
endif
if (THL_flag.eq.1) then
  write(*,*) 'ThermoLuminescence: '
endif
if (OSL_flag.eq.1) then
  write(*,*) 'OSL: '
endif
if (ESR_flag.eq.1) then
  write(*,*) 'ESR: '
endif
write(*,*) '-------------------------------------------------'

! !!! ro read from file !!!
! Init_FTL_Model = 0
! kinFTLID = 4
! Init_FTL_value = 16.3

! name of directory where data are stored 
dataFolder = trim(dataFolder)

!---------------------------------------------
!----- Read Tt paths of specific samples -----
!---------------------------------------------
! First read file to have the number of ntime
if (is_unix) then
    open (77,file=run//'/output/TimeTemperaturePaths.csv',status='old',action='read',IOSTAT=io)
else
    open (77,file=run//'\output\TimeTemperaturePaths.csv',status='old',action='read',IOSTAT=io)
endif
ntime = 0
do
    read (77,*,END=10)
    if (io.gt.0) then
        write (*,*) "Error happened when reading 'TimeTemperaturePaths.csv' - in CalcAge.f90"
    elseif (io.lt.0) then
        exit
    else
        ntime = ntime + 1
    endif
enddo
rewind (77)
10 close(77)

!----------------------------------------------------------------------------------
!Get number of Tt paths (to handle nsamples vs ngrains)
ntime = ntime -1 !one line counts for headers,another for blank line and the end of the file
allocate (temperature_samples_temp(ntime,nsamples))
allocate (time(ntime),temperature_samples(ntime,TotGrains))

sample_temp_flag = 1
if (is_unix) then
    open (77,file=run//'/output/TimeTemperaturePaths.csv',status='old',action='read',IOSTAT=io)
else
    open (77,file=run//'\output\TimeTemperaturePaths.csv',status='old',action='read',IOSTAT=io)
endif
rewind (77)
read (77,*) !skip first line
do i=1,ntime
    read (77,*, iostat=io) time(i), temperature_samples_temp(i,:)
    if (io.lt.0.or.io.gt.0) then
        sample_temp_flag = 0
        exit
    endif
enddo
rewind (77)
11 close(77)

if (sample_temp_flag.eq.1) then !The number of Tt paths is equal to the number of samples not grains
    deallocate (temperature_samples)
    allocate (temperature_samples(ntime,nsamples))
    temperature_samples = temperature_samples_temp
    deallocate (temperature_samples_temp)
else
    call read_Pecube_file (run,TotGrains,ntime,time,temperature_samples)
endif

!----------------------------------------------------------------------------------
ntime_temp = ntime
! ! Open file to write ages
! if (AHe_flag.eq.1) then
!   open (82,file=run//'/output/TimeAgeAHe.csv',status='unknown',action='write')
!   write (82, '(a)',advance='no') "Time"
!   do ks=1,nsamples !loop through samples
!       ngrains = ngrains_array(ks)
!       do i=1,ngrains
!           write (82,'(",",a)',advance='no') "Age"//trim(sample_name(ks))//"_"//c(i)
!       enddo
!   enddo
! write (82,*) 
! endif
allocate (ageAHe_array(ntime,TotGrains+1),ageAFT_array(ntime,TotGrains+1),&
            ageZHe_array(ntime,TotGrains+1),ageTime(ntime),rho_red(ntime),&
            ageKAr_array(ntime,TotGrains+1),ageBAr_array(ntime,TotGrains+1),&
            ageMAr_array(ntime,TotGrains+1),ageHAr_array(ntime,TotGrains+1),&
            MFTL_array(ntime,TotGrains+1),DMFTL_array(ntime,TotGrains+1))
ageAHe_array = -9999
ageAFT_array = -9999
ageZHe_array = -9999
ageKAr_array = -9999
ageBAr_array = -9999
ageMAr_array = -9999
ageHAr_array = -9999
MFTL_array = -9999
DMFTL_array = -9999
ageAHe_array(:,1) = time
ageAFT_array(:,1) = time
ageZHe_array(:,1) = time
ageKAr_array(:,1) = time
ageBAr_array(:,1) = time
ageMAr_array(:,1) = time
ageHAr_array(:,1) = time
MFTL_array(:,1) = time
DMFTL_array(:,1) = time
ageTime(:) = 0.0

! ! Open file for AFT
! if (AFT_flag.eq.1) then
! open (83,file=run//'/output/TimeAgeAFT.csv',status='unknown',action='write')
! write (83, '(a)',advance='no') "Time"
! do ks=1,nsamples !loop through samples
!       ngrains = ngrains_array(ks)
!       do i=1,ngrains
!           write (83,'(",",a)',advance='no') "Age"//trim(sample_name(ks))//"_"//c(i)
!       enddo
!   enddo
! write (83,*) 
! endif

! ! Open file for ZHe
! if (ZHe_flag.eq.1) then
! open (84,file=run//'/output/TimeAgeZHe.csv',status='unknown',action='write')
! write (84, '(a)',advance='no') "Time"
! do ks=1,nsamples !loop through samples
!       ngrains = ngrains_array(ks)
!       do i=1,ngrains
!           write (84,'(",",a)',advance='no') "Age"//trim(sample_name(ks))//"_"//c(i)
!       enddo
!   enddo
! write (84,*) 
! endif

! Do we want to compute 4He/3He predictions?
allocate (He_ratio(nb_step_max),TotHe3_released_array(nb_step_max,Totgrains),&
    He_ratioEjec(nb_step_max),TotHe3_released(nb_step_max),&
    He_ratio_array(nb_step_max,TotGrains),He_ratioEjec_array(nb_step_max,TotGrains))
TotHe3_released = 0.
TotHe3_released_array = 0.
He_ratio = 0.
He_ratio_array = 0.
He_ratioEjec = 0.
He_ratioEjec_array = 0.

! For Radiation damage model if you of ADAM model, read data once
if (RDModel.eq.4) then
    open (17, file='src/Willett_data.txt',status='old',action='read')
    !First row = EDD; Second row = Ea, third row = ln(D0/a²)
    read (17,*) data_ADAM_array
    close (17)
endif


!----------------------------------------------
!---- Loop through grains characteristics -----
!----------------------------------------------
! Here we compute for each grain the (U-Th)/He ages for apatite, and if
! specified we predict 4He/3He profile.
! If we want to predict 4He/3He profiles, the geological model (i.e., AHe age computation)
! is first run, and the 4He profile is stored in a vector at the end of the computation. Then,
! The diffusion model is run starting from the 4He concentration of the geological model, and uses
! the heating schedule provided by the user. 

cnt = 1
cnt_43 = 1
GrainCounter = 1
do ks=1,nsamples !loop through samples
    ngrains = ngrains_array(ks)
    
    !#################### Thermal Scenarios #############################
    allocate (ztime(ntime), ztemp(ntime),ztime_double(ntime),ztemp_double(ntime))
    allocate (ztime_real(ntime), ztemp_real(ntime))
    ztime = time
    ztime_double = time
 
    !Iterate through grains in samples
    do kg=1,ngrains
        
        allocate (ztime_heating(10),ztemp_heating(10))
        allocate (He43obs(10),SF3Heobs(10))

        print '(/,"Doing grain ",i2,1x,"of",1x,i2)',GrainCounter,TotGrains
        !Works iwe change the number of grain without running Pecube again and if all
        !samples have the same number of grains
        if (sample_temp_flag.eq.1) then
            ztemp = temperature_samples(:,ks)
        else
            ztemp = temperature_samples(:,GrainCounter)
        endif
        ztemp_double = ztemp
        gsize = gsize_array(GrainCounter)
        Ug = Ug_array(GrainCounter)
        Thg = Thg_array(GrainCounter)
         
         
        !------------ Compute AFT age? ----------------------------------------
         
        if (AFT_Obs(GrainCounter).eq.1.and.AnnModel.eq.2) then
            ! reverse time and temperature array (from 0 to x Ma)
            do irec=1,ntime
                ztime_real(irec)=ztime_double(ntime-irec+1) 
                if (ztemp_double(ntime-irec+1).gt.500) ztemp_double(ntime-irec+1) = 500
                ztemp_real(irec)=ztemp_double(ntime-irec+1) 
            enddo
          
            final_age = 0.0
            predicted_mean_fissiontrack_length = 0.0
            predicted_std_fissiontrack_dist = 0.0
            oldest_age  = 0.0
            
            if (KINAFT(kg).ne.-9999) then
                call ketch_main(ntime,ztime_real,ztemp_real,AnnModel,rhoST,Init_FTL_Model,KINAFT(kg),&
                kinFTLID,Init_FTL_value,final_age,oldest_age,predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist,fdist)

                if (final_age.le.1e-4) then
                    final_age = 1e-4
                endif
        
                ageAFT_array(:,cnt+1)=real(final_age,4)
                MFTL_array(:,cnt+1) = predicted_mean_fissiontrack_length
                DMFTL_array(:,cnt+1) = predicted_std_fissiontrack_dist
            endif
            ! call FissionTrackAge(ztime_double,ztemp_double,ntime,rho_red,dummyReal,0,rhoST,FTLKIN(GrainCounter))
            ! do rr=2,ntime !See Ketcham (2005)
            !   ageAFT_array(rr,cnt+1) = rho_red(rr)/rhoST
            ! enddo
                
        endif
        !--------------------- End AFT ----------------------------------------

        age = 0.
        !-------------- Compute AHe age? --------------------------------------
        if (AHE_Obs(GrainCounter).eq.1) then

             ! Do we want 4He/3He profile ?
             if (He43_flag.eq.1) then 
                 ! find corresponding 4He/3He spectra by comparing sample names
                if (kg.le.9) then
                    write (grain_ID, '(I1)') kg
                elseif (kg.gt.9) then
                    write (grain_ID, '(I2)') kg
                else
                    write (grain_ID, '(I3)') kg
                endif
                 do khe = 1,nb_He43
                    print *, trim(sample_name(ks))//"_"//trim(grain_ID), trim(sample_list_He43(khe)), nb_He43
                    if (trim(sample_name(ks))//"_"//trim(grain_ID).eq.trim(sample_list_He43(khe))) then

                     print *, 'Predict 4He/3He spectrum for sample: ', trim(sample_name(ks))//"_"//trim(grain_ID)  

                     deallocate (ztime_heating,ztemp_heating)
                     deallocate (He43obs,SF3Heobs)

                     allocate (ztime_heating(nsteps_He43_array(khe)),ztemp_heating(nsteps_He43_array(khe)))
                     allocate (He43obs(nsteps_He43_array(khe)),SF3Heobs(nsteps_He43_array(khe)))

                     ! Get Heating schedule
                     ztime_heating = 0.d0
                     ztemp_heating = 0.d0
                     ztime_heating = Step_duration(1:nsteps_He43_array(ks),ks)
                     ztemp_heating = Step_temperature(1:nsteps_He43_array(ks),ks)

                     ! Compute age
                     call Hediff(ztime_double, ztemp_double, ntime, ztime_heating,ztemp_heating,&
                     nsteps_He43_array(ks), age43(khe), size43(khe),Alpha_Ejec_Flag, RDmodel,Uppm43(khe),THPPM43(khe),&
                     D0,Ea,KINAHE(GrainCounter),ageTime,&
                     He43_flag,He_ratio_array(1:nsteps_He43_array(ks),cnt_43),&
                     TotHe3_released_array(1:nsteps_He43_array(ks),cnt_43),He_ratioEjec_array(1:nsteps_He43_array(ks),cnt_43),&
                     RsRb,Sum3He,0,data_ADAM_array,1,0)

                     cnt_43 = cnt_43 +1 ! count 4He/3He profiles
                    !  go to 907

                    endif
                 enddo

             else
                ! Compute age
                print*, "No 4He/3He calculation"
                call Hediff(ztime_double, ztemp_double, ntime, ztime_heating,ztemp_heating,nstep_He43, age, gsize,&
                Alpha_Ejec_Flag, RDmodel,Ug,Thg,D0,Ea,KINAHE(GrainCounter),ageTime,0,He_ratio(1:nstep_He43),&
                TotHe3_released(1:nstep_He43),He_ratioEjec,He43obs,SF3Heobs,0,data_ADAM_array,0,0)
             endif
            
            ! 907 continue 
            
            ageAHe_array(:,cnt+1) = ageTime(:)
            
        endif
        !--------------------- End AHe ----------------------------------------
       
        ntime = ntime_temp

        !--------------------- Compute ZHe age? -------------------------------
        age = 0.
        if (ZHE_Obs(GrainCounter).eq.1) then
            call Hediff(ztime_double, ztemp_double, ntime,ztime_heating,ztemp_heating,nstep_He43, age, gsizez_array(GrainCounter),&
            Alpha_Ejec_Flag, DiffzModel, Ugz_array(GrainCounter),Thgz_array(GrainCounter),D0z,Eaz,KINAHE(GrainCounter),ageTime,&
            0,He_ratio(1:nstep_He43),TotHe3_released(1:nstep_He43),He_ratioEjec,He43obs,SF3Heobs,0,&
            data_ADAM_array,0,1)
            ageZHe_array(:,cnt+1) =  ageTime(:)
        endif
        !--------------------- End ZHe ----------------------------------------

        !--------------------- Compute KAr age? -------------------------------
        age = 0.
        if (KAR_Obs(GrainCounter).eq.1) then
            call Mad_He (ztime,ztemp,ntime,age,3,grainsize,D0k,Eak)
            ageKAr_array(ntime,cnt+1) = age
        endif
        !--------------------- End KAr ----------------------------------------

        !--------------------- Compute BAr age? -------------------------------
        age = 0.
        if (BAR_Obs(GrainCounter).eq.1) then
            call Mad_He (ztime,ztemp,ntime,age,4,grainsize,D0b,Eab)
            ageBAr_array(ntime,cnt+1) = age
        endif
        !--------------------- End BAr ----------------------------------------

        !--------------------- Compute MAr age? -------------------------------
        age = 0.
        if (MAR_Obs(GrainCounter).eq.1) then
            call Mad_He (ztime,ztemp,ntime,age,5,grainsize,D0m,Eam)
            ageMAr_array(ntime,cnt+1) = age
        endif
        !--------------------- End MAr ----------------------------------------

        !--------------------- Compute HAr age? -------------------------------
        age = 0.
        if (HAR_Obs(GrainCounter).eq.1) then
            call Mad_He (ztime,ztemp,ntime,age,6,grainsize,D0h,Eah)
            ageHAr_array(ntime,cnt+1) = age
        endif
        !--------------------- End HAr ----------------------------------------
        
        cnt = cnt +1
        GrainCounter = GrainCounter + 1
        
        
        deallocate (ztime_heating,ztemp_heating)
        deallocate (He43obs,SF3Heobs)
        
    enddo ! End of grains iteration
    deallocate (ztime, ztemp,ztime_double,ztemp_double,ztime_real,ztemp_real)
enddo ! End of samples iteration

! Write AHe ages in file
call write_ages(run,ntime,TotGrains,ageAHe_array(ntime,2:),ageAFT_array(ntime,2:),&
    ageZHe_array(ntime,2:),AHe_flag,AFT_flag,KAr_flag,BAr_flag,MAr_flag,HAr_flag,&
    AnnModel,ZHe_flag,ageKAr_array(ntime,2:),ageBAr_array(ntime,2:),&
    ageMAr_array(ntime,2:),ageHAr_array(ntime,2:),MFTL_array(ntime,2:),DMFTL_array(ntime,2:),is_unix)

! Write 4He/3He prediction in file 'Compare43HE.csv'
if (He43_flag.eq.1) then 
    call write_files_for_43He_age_specific (nb_He43, is_unix, run, sample_list_He43,&
    age43_obs, age43, nsteps_He43_array, nb_step_max,RsRb,He_ratio_array,Sum3He,&
    TotHe3_released_array,He_ratioEjec_array)
endif

 
write(*,*) '------------------------------------------------'
write(*,*) '------- End of Compute specific ages -----------'
write(*,*) '------------------------------------------------'
 
deallocate (time,temperature_samples,He_ratio,He_ratioEjec,TotHe3_released)
deallocate (ageAHe_array,ageZHe_array,ageAFT_array,ageKAr_array,ageBAr_array)
deallocate (ageMAr_array, MFTL_array,DMFTL_array)
deallocate (gsizez_array,Ugz_array,Thgz_array,ageTime,TotHe3_released_array)
deallocate (He_ratioEjec_array,KINAHE,KINAFT,rho_red)
deallocate (AFT_Obs,AHE_Obs,ZHE_Obs,KAR_Obs,BAR_Obs,MAR_Obs,HAR_obs)
if (He43_flag.eq.1) then
  deallocate (sample_list_He43)
  deallocate (size43,age43,dage43,UPPM43,THPPM43, RMR043,age43_obs)
  deallocate (Step_duration,Step_temperature,RsRb)
  deallocate (dRsRb,Sum3He,dSum3He)
endif
deallocate (AHEOBS,AFTOBS,ZHEOBS,ZFTOBS,KAROBS,BAROBS,&
    MAROBS,HAROBS,FT01OBS,FT02OBS,FT03OBS,FT04OBS,&
    FT05OBS,FT06OBS,FT07OBS,FT08OBS,FT09OBS,&
    FT10OBS,FT11OBS,FT12OBS,FT13OBS,FT14OBS,&
    FT15OBS,FT16OBS,FT17OBS,FT18OBS,FT19OBS,FT20OBS,&
    gsize_array,Ug_array,Thg_array)
    
end program calculate_ages_specific
