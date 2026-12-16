      
!--------------------------------------------------------------------------------------------

!subroutine forwardp (nb_inverted_parameters, par, misfit)

!use Pecube

!implicit none

!type (parameters) :: p
!integer nb_inverted_parameters
!real*4 par(nb_inverted_parameters), misfit
!real*4 range(2,1024)

!nb_inverted_parameters=0
!call read_input_file ('Pecube.in', 0, p, nb_inverted_parameters, range, par)

! here I should be able to run Pecube using a single line such as:
! call Pecube (p, nb_inverted_parameters, misfit)
! that would take the input parameters stored in p and return a misfit

!return
!end

!--------------------------------------------------------------------------------------------

subroutine forward (nb_inverted_parameters,param,misfit,run, iproc)

  use Pecube

 !      implicit real*8 (a-h,o-z)
  implicit none

  type (version) :: vers
  type (parameters) p

  integer,dimension(:,:),allocatable :: icon
  integer,dimension(:),allocatable :: proc,ice
  real*4,dimension(:),allocatable :: t2,t2p,t3,t4,t5
  integer nproc,iproc,ilog,iterative,interpol

  ! Grid ---------------------------------------------------
  double precision,dimension(:),allocatable :: x,y,z,xp,yp,zp
  double precision xlonmin,xlonmax,xlatmin,xlatmax,xxx,yyy,zzz,vx,vy,vz,dxxx,dyyy,dzzz
  double precision xmin,xmax,ymin,ymax,zmax
  integer nz,nnode,inp
  ! Surface nodes grid
  double precision,dimension(:),allocatable :: xsurf,ysurf,zsurf,zsurfp
  double precision,dimension(:,:),allocatable :: xdepth,ydepth,zdepth
  double precision,dimension(:),allocatable:: we1,we2,we3,we4,zinit,xinit,yinit
  integer nelem,ie,iesurf
  ! Time variables
  double precision timesurf,timesurfp,tfinal,dtimesurf,dt,time
  double precision,dimension(:),allocatable :: t,tp,f
  integer nstep,nsurf,iout,istatic,ntime
  ! Interpolation time factor for node elevation between two time steps
  double precision current_ftime,previous_ftime
  double precision x1,x2,x3,x4,x5,alpha,zsurfmax,fact,tsurf,zh,tprevious,tfake
  double precision eps,crust_thickness,zsurf1,zsurf2
  double precision tempsurf1,tempsurf2 !by VKP
  double precision tau,xstep,ystep
  ! End of grid ---------------------------------------------------
  
  
  ! Finite elements ---------------------------------------------------
  double precision,dimension(:,:,:),allocatable :: ael
  double precision,dimension(:,:),allocatable :: bel
  double precision, dimension(:,:),allocatable::lsf,lsfn,lsfx,lsfy,lsfxn,lsfyn
  ! iconsurf: connectivity matrix describing the 2D surface elements
  integer, dimension(:),allocatable :: kfix,ielsurf,ieo
  integer,dimension(:,:),allocatable :: iconsurf,neighbour
  integer npe,mpe,nelemsurf,nelemloc
  double precision x1f,x2f,y1f,y2f,def,dif

  ! End Finite elements

  ! Thermal ---------------------------------------------------
  double precision,dimension(:),allocatable :: surface_temperature,previous_surface_temperature !by VKP
  real *4, dimension(:,:), allocatable :: ttpath_time,ttpath_temperature,errortemphist,predicted_ttpath_temperature
  integer, dimension(:), allocatable :: nb_tt_paths
  double precision,dimension(:,:),allocatable :: previous_sample_temperature
  double precision,dimension(:),allocatable :: sample_temperature
  double precision basal_temperature, sealevel_temperature, temperature_lapserate
  ! End of Thermal


  ! Tectonics ---------------------------------------------------
  type (faulttype),dimension(:),allocatable::fault,faultp
  double precision,dimension(:),allocatable :: rock_advection_rate,previous_rock_advection_rate
  double precision, dimension(:,:),allocatable:: xexhumation,yexhumation,zexhumation
  double precision, dimension(:),allocatable:: xexhumationo,yexhumationo,zexhumationo
  double precision,dimension(:),allocatable :: u,up !by VKP
  real*4,dimension(:),allocatable::vxx,vyy,vzz,exhumation
  integer fltflag, nfault
  ! End Tectonics

  ! Heat production ---------------------------------------------------
  integer heat_production_flag
  double precision,dimension(:),allocatable:: heatproduction_value
  double precision EFOLDING_depth !Maxime
  double precision heatproduction
  external hinterpolate,heat_production
  double precision hinterpolate,heat_production,dummy
  ! End heat production

  ! Thermal diffusivity ---------------------------------------------------
  double precision,dimension(:),allocatable:: thermaldiffusivity_value
  double precision diffusivity,thermal_diffusivity
  external thermal_diffusivity
  ! End thermal diffusivity ---------------------------------------------------

  ! Isostasy ---------------------------------------------------
  double precision,dimension(:),allocatable :: previous_topo_isostasy,current_topo_isostasy,rebound_isostasy,rebound
  double precision density_crust,density_mantle,young,poisson,elastic_thickness
  integer isostasy_flag,nx,ny,nxiso,nyiso,niteradvec
  ! End Isostasy

  ! Counters ---------------------------------------------------
  integer istep,kstep,i1,i2,i3,i4
  integer i,j,k,kk,je
  real*4 t1
  integer irec,jrec,in,itime,ij,iu,ic,ieobs,iobs,krec,ktime,niter

  ! End of Counters ---------------------------------------------------

  ! General variable on samples ------------------------------------------
  double precision,dimension(:),allocatable :: sample_depth_x,sample_depth_y,sample_depth_z,sample_elevation,previous_sample_elevation

  ! End of general variable on samples -----------------------------------
 
  character run*5,cstep*3

  real*4 times(1000)
  ! Thermochronometry -----------------------------------------------------------------------------
  ! age_AHe = Apatite helium age
  ! age_AFT = Apatite fission track age
  ! age_ZHe = Zircon helium age
  ! age_ZFT = Zircon fission track age
  ! age_KAr = K-Ar age
  ! age_BAr = Biotite Ar age
  ! age_MAr = Muscovite Ar age
  ! age_HAr = Hornblende Ar age
  real*4,dimension(:),allocatable :: age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har,grainsize,grainobs
  integer, parameter :: sp = selected_real_kind(6) ! ~6 digits single precision
  integer, parameter :: dp = selected_real_kind(15)
  integer nb_observation,nb_observation_thermochronometers,nb_observation_tt_paths,nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr !VKP
  integer ftlflag,mftflag
  double precision xlonobs,xlatobs,tnow,observed_mean_fissiontrack_length,observed_std_fissiontrack_dist
  double precision,dimension(:,:),allocatable::fissiontrack_dist,observed_fissiontrack_dist
  double precision,dimension(:),allocatable :: mean_fissiontrack_length,std_fissiontrack_dist, predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist
  real *4 MFTL_unc,MFTL_std_unc
  real *4 ageheobs,dageheobs
  real *4 ageftobs,dageftobs
  real *4 ageheZobs,dageheZobs
  real *4 ageftZobs,dageftZobs
  real *4 agearKobs,dagearKobs
  real *4 agearBobs,dagearBobs
  real *4 agearMobs,dagearMobs
  real *4 agearHobs,dagearHobs
  double precision tlobs(20),length(20)
  real*4,dimension(:),allocatable::ageft,agehe,ageheZ,ageftZ,agearK,agearB,agearM,agearH,hei,nNtl,nNosl,nNesr
  real*4,dimension(:),allocatable::ageESR, ageOSL
  real*4,dimension(:),allocatable::lonobs,latobs
  double precision wobs1,wobs2,wobs3,wobs4
  double precision observed_sample_elevation,friction
  real*4,dimension(:),allocatable::aheoreg,hheoreg,ahepreg
  real*4,dimension(:),allocatable::aftoreg,hftoreg,aftpreg
  real*4,dimension(:),allocatable::aheZoreg,hheZoreg,aheZpreg
  real*4,dimension(:),allocatable::aftZoreg,hftZoreg,aftZpreg
  real*4,dimension(:),allocatable::aarKoreg,harKoreg,aarKpreg
  real*4,dimension(:),allocatable::aarBoreg,harBoreg,aarBpreg
  real*4,dimension(:),allocatable::aarMoreg,harMoreg,aarMpreg
  real*4,dimension(:),allocatable::aarHoreg,harHoreg,aarHpreg
  real*4,dimension(:),allocatable::hpreg
  integer nhe,nft,nheZ,nftZ,narK,narB,narM,narH,ageflag(9),ageflagp(9)
  real*4 aheom,hheom,heoi,heos
  real*4 aftom,hftom,ftoi,ftos
  real*4 aheZom,hheZom,heZoi,heZos
  real*4 aftZom,hftZom,ftZoi,ftZos
  real*4 aarKom,harKom,arKoi,arKos
  real*4 aarBom,harBom,arBoi,arBos
  real*4 aarMom,harMom,arMoi,arMos
  real*4 aarHom,harHom,arHoi,arHos
  real*4 ahepm,hhepm,hepi,heps
  real*4 aftpm,hftpm,ftpi,ftps
  real*4 aheZpm,hheZpm,heZpi,heZps
  real*4 aftZpm,hftZpm,ftZpi,ftZps
  real*4 aarKpm,harKpm,arKpi,arKps
  real*4 aarBpm,harBpm,arBpi,arBps
  real*4 aarMpm,harMpm,arMpi,arMps
  real*4 aarHpm,harHpm,arHpi,arHps
  integer agecomput!Maxime
  ! Maxime Helium thermochronometry
  real*4,dimension(:),allocatable :: AUppm, AThppm, ASize !Maxime
  real*4,dimension(:),allocatable :: ZUppm, ZThppm, ZSize !Maxime
  real*4,dimension(:),allocatable :: EdgeAge !Maxime
  double precision rhoST !Maxime
  real *8 D0_spec, Ea_spec, D0z, Eaz !Maxime
  real *8 D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah
  integer Init_FTL_Model, kinFTLID
  integer RDmodel,RDmodelz, Alpha_Ejec_Flag !Maxime
  double precision Init_FTL_value
  double precision, dimension(:), allocatable :: kinFTL_AFT, kinFTL_AHe 
  ! Maxime - 4He/3He thermochronometer parameters
  real *4, dimension(:), allocatable :: age43He,dage43He, Uppm43_array, Thppm43_array, dummy43
  double precision, dimension(:), allocatable :: rmr043_array
  real *4, dimension(:), allocatable :: size43He_array, ageTimeAHe
  real*4 size43He, Thppm43, Uppm43, age43Hep
  double precision  rmr043
  double precision, dimension(:,:), allocatable :: theating,duration
  double precision, dimension(:,:), allocatable :: released,dreleased,agereleased,dagereleased
  double precision, dimension(:,:), allocatable :: time43He,temperature43He
  double precision, dimension(:), allocatable :: releasedp,agereleasedp,He43_Ejec
  double precision, dimension(:), allocatable :: StepAgeObs,StepAgePred,relError
  double precision :: maxStepAgeObs,maxStepAgePred
  integer He43_flag, He43_inv_flag, nb_heating
  integer, dimension(:), allocatable :: nb_heatingsteps
  ! End of 4He/3He thermochronometry

  ! Trapped-charge thermochronometry (tc)
  external Luminescence
  double precision, dimension(:), allocatable :: sample_dose_rate,d0,grain_radius,trap_depth,logs,b,logrho,eu,sigmaet,observed_sample_elevation_tc,a_coef
  double precision, dimension(:), allocatable :: GOK_a, GOK_b
  double precision, dimension(:,:), allocatable :: nnf_array,ageESR_array,ageOSL_array
  real*4, dimension(:), allocatable :: tc_signal_nn, tc_signal_nn_uncertainty
  double precision, dimension(:,:), allocatable :: timeTSL,temperatureTSL
  double precision, dimension(:,:), allocatable :: timeOSL,temperatureOSL
  double precision, dimension(:,:), allocatable :: timeESR,temperatureESR
  real*4,dimension(:),allocatable::ztimep,ztempp !Maxime
  double precision,dimension(:,:),allocatable::memp !Maxime
  real*4 zjunkp,timenowp
  real*4, dimension(:),allocatable:: ageESRf,ageOSLf !Maxime
  real*4 error_pred, nnf
  integer ESRmisfitTarget, OSLmisfitTarget
  double precision, dimension(:), allocatable :: imax
 ! end of trapped-charge thermochronometry

  logical is_unix
      
  logical interpol_success,vivi,saveTt,saveCr !Maxime (saveCr)
  double precision,dimension(3,1000000)::data_ADAM_array ! Maxime
  character*50 :: sampleID !Maxime
  character*50,dimension(:),allocatable :: sampleID_array !Maxime
  double precision durationHeating(20),temp_heat(20)

  ! Misfit -------------------------------------------------------------
  integer nb_inverted_parameters,nmisfit,nmisfit1,nmisfit2,nmisfit3,nmisfit4,nmisfit5,nmisfit6,nmisfit1a,nmisfit3a
  real*4 param(nb_inverted_parameters)
  real*4 misfit, datascore
  real*4 range(2,1024)
  real*4 misfit1, misfit2, misfit3, misfit4,misfit5,misfit6,misfit1a,misfit3a,datafit,rand_num
  real*4 misfitAHE, misfitAFT, misfitZHE, misfitZFT,misfitKAR,misfitBAR,misfitMAR,misfitHAR,misfitres
  real*4 misfitMFTL, misfitDMFTL
  real*4 LL_results
  real*4 LL_total,LL_AHE, LL_AFT, LL_ZHE, LL_ZFT,LL_KAR,LL_BAR,LL_MAR,LL_HAR,LL_ThL,LL_OSL,LL_ESR
  real*4 LL_MFTL,LL_DMFTL
  integer nmisfitAHE,nmisfitAFT,nmisfitZHE,nmisfitZFT,nmisfitKAR,nmisfitBAR,nmisfitMAR,nmisfitHAR,misfitflag
  integer nmisfitMFTL
  ! End of Misfit ------------------------------------------------------

  double precision volume_eroded(10000),surf_element,time_eroded(10000)
  integer nvolume
  double precision element_surface,volume_total
  integer check
 !       external element_surface
  character*10000 line    
  integer counter

  call cpu_time (times(1))
  nproc=1
  misfit = 9999.d0

  eps=tiny(eps)

  do i=1,17
    length(i)=i
  enddo

 ! Pecube is a Finite Element solver of the 3D, transient heat transfer
 ! equation that allows for conduction, vertical advection and production of
 ! heat. Pecube also allows for the surface geometry to vary with time.

 ! This version is an improvement (we hope) of the original version
 ! available by download from the author's website in that it reads an
 ! input (topography) file as well as a set of cooling ages (He and FT in
 ! apatite of known location and calculates synthetic ages at the same
 ! locations for comparison.

 ! A flexural isostatic model has also been included to
 ! calculate the effect of isostasy in amplifying the exhumation caused
 ! by erosional unloading.

 ! Two dimensional faults have also been included; they can be orientated
 ! in any direction; more than one can be active at any given time and
 ! they advect each other (this only works for simple scenario)

 ! To understand how this version works, read the information in the file
 ! README

 ! comment this line out if you want Pecube to read your own input file
 ! (named Pecube.in)

  nb_inverted_parameters=0
  check = 0
  ! Get Priject name
  p%run_name = run
  ! Read Pecube input file
  call read_input_file (run//'/input/Pecube.in', 0, p, nb_inverted_parameters, range, param)
 
  if (nb_inverted_parameters.ne.0 .and. iproc.eq.0 .and. p%echo_input_file.gt.0 .and. p%inversion_mode.lt.1) then
    ! If flag parameter 'inversion_mode' is set to 1, Pecube runs in inversion mode
    ! The inversion mode is handled by the NA algorithm, and run multiple Pecube models in parallel.
    ! Values for targeted input parameters are randomly drawn within specified ranges.
   write (*,*) '---------------------------------------------------------------------------------'
   write (*,*) '------------------------Pecube inversion mode------------------------------------'
   write (*,*) '---------------------------------------------------------------------------------'
   write (*,*) 'Number of model parameters:',nb_inverted_parameters
      
    elseif (nb_inverted_parameters.ne.0 .and. iproc.eq.0 .and. p%echo_input_file.gt.0 .and. p%inversion_mode.eq.2) then
     ! If flag parameter 'inversion_mode' is set to 2, Pecube runs in batch mode
     ! The batch mode is handled by the NA algorithm, and run multiple Pecube models sequentially.
     write (*,*) '---------------------------------------------------------------------------------'
     write (*,*) '------------------------Pecube batch mode----------------------------------------'
     write (*,*) '---------------------------------------------------------------------------------'
  endif

  ! Number of faults 
  nfault = p%nfault
  if (nfault.eq.0) nfault=1 ! nfault=1 for bloc uplift


  if (nfault.gt.0) allocate (fault(nfault),faultp(nfault))

  ! Check operating system
  call GetOperatingSystem(is_unix)
  ! Read Pecube input parameters
  call create_pecube_in (fault,nfault,nb_inverted_parameters,range,param,run,iproc)

  call cpu_time (times(2))

 ! opens input files 

  rewind (7)

 ! read in general information

 ! first line:
 ! run: 5 character string that will determine the name of the folder where the input file
 !      will be copied to and where the output files (Pecube.ou and Pecube.ptt) will be stored.

  read (7,'(a)') run

 ! second line
 ! npe: number of nodes per surface (2D) elements (3 = triangular elements - 4 = rectangular elements)
 ! nsurf: number of nodes defining the surface geometry
 ! nz: number of nodes in the vertical direction
 ! nelemsurf: number of surface 2D elements
 ! crust_thickness: thickness of crustal layer (= depth at which temperature is fixed) (in km)
 ! diffusivity: thermal diffusivity (in km^2/Myr)
 ! heatproduction: heat production (in degC/Myr)

  read (7,*) npe,nsurf,nz,nelemsurf,crust_thickness,diffusivity,heatproduction,friction,heat_production_flag
  vivi=.FALSE.
  if (nsurf.lt.0) then
    nsurf=-nsurf
    vivi=.TRUE.
  endif
  mpe=2*npe

 ! second line:
 ! basal_temperature: basal temperature (at z=-crust_thickness) (in degC)
 ! sealevel_temperature: temperature at mean sea level (z=0) (in degC)
 ! temperature_lapserate: atmospheric lapse rate (in degC/km) - how fast temperature changes with elevation
 ! nstep: number of stages (the surface topo and exhumatoin rate can be specified at each time stage)
 ! ilog: redundant (dont use)
 ! iterative: iterative solver method (1 = Gauss Siedel with overrelaxation - 2 = Conjugate gradient)
 ! interpol: interpolation used (1 = linear - 2 = quadratic, not recommended)
 ! EFOLDING_depth: e-folding depth

  read (7,*) basal_temperature,sealevel_temperature,temperature_lapserate,nstep,ilog,iterative,interpol,tprevious,ftlflag,mftflag,fltflag,EFOLDING_depth
  read (7,*) isostasy_flag,tau,density_crust,density_mantle
  read (7,*) nx,ny,nxiso,nyiso
  read (7,*) xstep,ystep,young,poisson,elastic_thickness

  allocate (iconsurf(npe,nelemsurf),ielsurf(nsurf))
  allocate (neighbour(npe,nelemsurf))
  allocate (xsurf(nsurf),ysurf(nsurf),zsurf(nsurf),zsurfp(nsurf))
  allocate (rock_advection_rate(nsurf),previous_rock_advection_rate(nsurf),surface_temperature(nsurf),previous_surface_temperature(nsurf)) !VKP
  allocate (previous_topo_isostasy(nsurf),current_topo_isostasy(nsurf),rebound_isostasy(nsurf))
  allocate (previous_sample_temperature(nsurf,nstep))
  allocate (xdepth(nsurf,nstep),ydepth(nsurf,nstep),zdepth(nsurf,nstep))
  allocate (xexhumation(nsurf,nstep),yexhumation(nsurf,nstep),zexhumation(nsurf,nstep))
  allocate (lsf(nsurf,nz),lsfx(nsurf,nz),lsfy(nsurf,nz))

  previous_sample_temperature=0.d0
  rock_advection_rate=0.d0 !VKP
  previous_rock_advection_rate=0.d0 !VKP
  surface_temperature=0.d0 !VKP
  previous_surface_temperature=0.d0 !VKP

  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) open (9,file=run//'/LOG/Pecube.log',status='unknown')
  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'This is Pecube version ',vers%str
  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Reading Geometry'

  !-----------------------------------------------------------------------------
  ! Read in surface and element geometry
  !-----------------------------------------------------------------------------
 ! read in nodal geometry

  read (7,*) xlonmin,xlonmax,xlatmin,xlatmax

 ! xsurf, ysurf: x- and y-locations of the surface nodes


  read (7,*) (xsurf(i),ysurf(i),i=1,nsurf)
  read (7,*) ((iconsurf(i,j),i=1,npe),j=1,nelemsurf)

    ! ! read new parameters for sample-specific predictions - Maxime Bernard 2021
    read (7,*) agecomput,saveCr
    read (7,*) D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,D0z,Eaz,RDmodelz
        
  zmax=0.d0
  do kstep=0,nstep
    read (7,*) timesurfp,iout
    read (7,*) (zsurfp(i),i=1,nsurf)
    zmax=max(maxval(zsurfp),zmax)
    if (vivi) read (7,*) (previous_rock_advection_rate(i),i=1,nsurf)  !VKP
    if (vivi) read (7,*) (previous_surface_temperature(i),i=1,nsurf)  !VKP
  enddo
      

  !-----------------------------------------------------------------------------
  ! Advect rocks and initialize surface parameters
  !-----------------------------------------------------------------------------
  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Advecting rocks'

  xmin=minval(xsurf)
  xmax=maxval(xsurf)
  ymin=minval(ysurf)
  ymax=maxval(ysurf)

  do k=1,nsurf
    lsfx(k,:)=xsurf(k)
    lsfy(k,:)=ysurf(k)
  enddo

  do k=1,nz
    lsf(:,k)=crust_thickness-(crust_thickness+zmax)*float(k-1)/(nz-1)
  enddo

  nvolume=0
        
 ! go through the input file a first time to determine the depth of the
 ! points that will end up at the surface at the end of the model run
  if (p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then !Maxime
   write (*,*) '---------------------------------------------------------------------------------'
   write (*,*) '-------------------Backward advecting surface nodes------------------------------'
   write (*,*) '---------------------------------------------------------------------------------'
  endif
  niteradvec=3

  do istep=1,nstep
    xexhumation(1:nsurf,istep)=xsurf
    yexhumation(1:nsurf,istep)=ysurf
    zexhumation(1:nsurf,istep)=crust_thickness
  enddo

  ! Loop backward in time ----------------------------------------------------------
  do istep=nstep,1,-1
    if (iproc.eq.0.and.nb_inverted_parameters.eq.0.and.p%echo_input_file.gt.0) write (6,*) 'Time interval ',istep
    timesurfp=0.
    rewind (7)
    read (7,*)
    read (7,*) i1,i2,i3,i4,x1,x2,x3,x4
    read (7,*) x1,x2,x3,i1,i2,i3,i4,x1,i2,i3,i4
    read (7,*) i1,x1,x2,x3
    read (7,*) i1,i2,i3,i4
    read (7,*) x1,x2,x3,x4,x5
    read (7,*) x1,x2,x3,x4
    read (7,*) (xsurf(i),ysurf(i),i=1,nsurf)
    read (7,*) ((iconsurf(i,j),i=1,npe),j=1,nelemsurf)
    read (7,*) agecomput,saveCr!Maxime
    read (7,*) D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,D0z,Eaz,RDmodelz
    ! For each topography evolution step
    do kstep=0,istep-1
      read (7,*) timesurfp,iout
      read (7,*) (zsurfp(i),i=1,nsurf)
      if (vivi) read (7,*) (previous_rock_advection_rate(i),i=1,nsurf)  !VKP
      if (vivi) read (7,*) (previous_surface_temperature(i),i=1,nsurf)  !VKP
    enddo
    ! read last topography (present-day)
    read (7,*) timesurf,iout
    read (7,*) (zsurf(i),i=1,nsurf)
    if (vivi) read (7,*) (rock_advection_rate(i),i=1,nsurf) !VKP
    if (vivi) read (7,*) (surface_temperature(i),i=1,nsurf) !VKP
    if (istep.eq.nstep) then
      read (7,*) nb_observation_thermochronometers,nb_observation_tt_paths,nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr
      saveTt=.FALSE.
      if (nb_observation_thermochronometers.lt.0.and.nb_inverted_parameters.eq.0) then
        saveTt=.TRUE.
      endif
      if (nb_observation_thermochronometers.lt.0) nb_observation_thermochronometers=-nb_observation_thermochronometers
      if (nb_observation_tt_paths.lt.0) nb_observation_tt_paths=-nb_observation_tt_paths
      if (nb_observation_he43.lt.0) nb_observation_he43=-nb_observation_he43
      if (nb_observation_tl.lt.0) nb_observation_tl=-nb_observation_tl
      nb_observation=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr

      ! Allocate arrays
      allocate (sample_depth_x(nb_observation),sample_depth_y(nb_observation),sample_depth_z(nb_observation))
      allocate (sample_elevation(nb_observation),previous_sample_elevation(nb_observation))
      allocate (xexhumationo(nb_observation),yexhumationo(nb_observation),zexhumationo(nb_observation),grainobs(nb_observation))
      ! allocate (ASize(nsurf),AUppm(nsurf),AThppm(nsurf),rmr0(nsurf),ZUppm(nsurf),ZThppm(nsurf),ZSize(nsurf))
      allocate (sample_temperature(nb_observation),ieo(nb_observation),we1(nb_observation),we2(nb_observation),we3(nb_observation),we4(nb_observation))
      allocate (nb_tt_paths(nb_observation),ttpath_time(1024,nb_observation),ttpath_temperature(1024,nb_observation),errortemphist(1024,nb_observation))
      allocate (nb_heatingsteps(nb_observation),theating(1024,nb_observation),released(1024,nb_observation),dreleased(1024,nb_observation),duration(1024,nb_observation))
      allocate (agereleased(1024,nb_observation),dagereleased(1024,nb_observation))
      allocate (size43He_array(nb_observation),age43He(nb_observation),dage43He(nb_observation),Uppm43_array(nb_observation),Thppm43_array(nb_observation),&
         dummy43(nb_observation),rmr043_array(nb_observation))
      allocate (sample_dose_rate(nb_observation),d0(nb_observation),grain_radius(nb_observation),trap_depth(nb_observation),logs(nb_observation),b(nb_observation))
      allocate (logrho(nb_observation),tc_signal_nn(nb_observation),tc_signal_nn_uncertainty(nb_observation),eu(nb_observation),sigmaet(nb_observation),observed_sample_elevation_tc(nb_observation),sampleID_array(nsurf),imax(nb_observation),&
            a_coef(nb_observation),GOK_a(nb_observation), GOK_b(nb_observation))

      ! Initialize arrays
      size43He_array = 0.d0;age43He = 0.d0;dage43He = 0.d0;Uppm43_array = 0.d0;Thppm43_array = 0.d0
      dummy43 = 0.d0;rmr043_array = 0.d0
      xexhumationo = 0.d0;yexhumationo = 0.d0;zexhumationo = 0.d0
      we1 = 0.d0;we2 = 0.d0;we3 = 0.d0;we4 = 0.d0
      eu = 0.d0; trap_depth=0.d0;
      errortemphist = 0.0; duration=0.d0
      ! Get predicted position and elevation of samples from surface topography (input are elevation of samples, even from tunnel of tunnel sample)
      ! Loop through therchonometers (Observations)
      do i=1,nb_observation_thermochronometers
        read (7,*) sampleID,xlonobs,xlatobs,ageheobs,dageheobs,ageftobs,dageftobs, & ! By Xav
                    ageheZobs,dageheZobs,ageftZobs,dageftZobs,agearKobs,dagearKobs, &
                    agearBobs,dagearBobs,agearMobs,dagearMobs,agearHobs,dagearHobs, &
                    tlobs,observed_sample_elevation,observed_mean_fissiontrack_length,observed_std_fissiontrack_dist,grainobs(i),ieo(i),we1(i),we2(i),we3(i),we4(i)
        xexhumationo(i)=we1(i)*xsurf(iconsurf(1,ieo(i))) &
                        +we2(i)*xsurf(iconsurf(2,ieo(i))) &
                        +we3(i)*xsurf(iconsurf(3,ieo(i))) &
                        +we4(i)*xsurf(iconsurf(npe,ieo(i)))
        yexhumationo(i)=we1(i)*ysurf(iconsurf(1,ieo(i))) &
                        +we2(i)*ysurf(iconsurf(2,ieo(i))) &
                        +we3(i)*ysurf(iconsurf(3,ieo(i))) &
                        +we4(i)*ysurf(iconsurf(npe,ieo(i)))
        zexhumationo(i)=we1(i)*zsurf(iconsurf(1,ieo(i))) &
                        +we2(i)*zsurf(iconsurf(2,ieo(i))) &
                        +we3(i)*zsurf(iconsurf(3,ieo(i))) &
                        +we4(i)*zsurf(iconsurf(npe,ieo(i)))
                if (observed_sample_elevation.lt.0.d0) then
                  ! for negative elevation (i.e., borehole/tunnel samples), substract depth below surface 
                zexhumationo(i)= zexhumationo(i) - &
                (zexhumationo(i) +min(0.d0,observed_sample_elevation/1.e3))
              endif
               zexhumationo(i)= zexhumationo(i) + crust_thickness
      enddo

      ! Loop through observed time-temperature histories (if provided)
      do i=nb_observation_thermochronometers+1,nb_observation_thermochronometers+nb_observation_tt_paths
        read (7,*) xlonobs,xlatobs,nb_tt_paths(i),(ttpath_time(j,i),ttpath_temperature(j,i),errortemphist(j,i),j=1,nb_tt_paths(i)), &
                       observed_sample_elevation,ieo(i),we1(i),we2(i),we3(i),we4(i)   ! By Xav
        xexhumationo(i)=we1(i)*xsurf(iconsurf(1,ieo(i))) &
                        +we2(i)*xsurf(iconsurf(2,ieo(i))) &
                        +we3(i)*xsurf(iconsurf(3,ieo(i))) &
                        +we4(i)*xsurf(iconsurf(npe,ieo(i)))
        yexhumationo(i)=we1(i)*ysurf(iconsurf(1,ieo(i))) &
                        +we2(i)*ysurf(iconsurf(2,ieo(i))) &
                        +we3(i)*ysurf(iconsurf(3,ieo(i))) &
                        +we4(i)*ysurf(iconsurf(npe,ieo(i)))
        zexhumationo(i)=we1(i)*zsurf(iconsurf(1,ieo(i))) &
                        +we2(i)*zsurf(iconsurf(2,ieo(i))) &
                        +we3(i)*zsurf(iconsurf(3,ieo(i))) &
                        +we4(i)*zsurf(iconsurf(npe,ieo(i)))
              if (observed_sample_elevation.lt.0.d0) then
                  zexhumationo(i)= zexhumationo(i) - &
                  (zexhumationo(i) +min(0.d0,observed_sample_elevation/1.e3))
              endif
              zexhumationo(i)= zexhumationo(i) + crust_thickness
      enddo
      ! Loop through observed 4He/3He data (if provided)
      do i=nb_observation_thermochronometers+nb_observation_tt_paths+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43
        read (7,*) sampleID_array(i),xlonobs,xlatobs,size43He_array(i),age43He(i),dage43He(i),nb_heatingsteps(i), &
                  Uppm43_array(i),Thppm43_array(i),rmr043_array(i),(theating(j,i),duration(j,i),&
                  released(j,i),dreleased(j,i), &
                  agereleased(j,i),dagereleased(j,i),j=1,nb_heatingsteps(i)), &
                  observed_sample_elevation,ieo(i),we1(i),we2(i),we3(i),we4(i)   ! By Xav and Maxime
        xexhumationo(i)=we1(i)*xsurf(iconsurf(1,ieo(i))) &
                    +we2(i)*xsurf(iconsurf(2,ieo(i))) &
                    +we3(i)*xsurf(iconsurf(3,ieo(i))) &
                    +we4(i)*xsurf(iconsurf(npe,ieo(i)))
        yexhumationo(i)=we1(i)*ysurf(iconsurf(1,ieo(i))) &
                    +we2(i)*ysurf(iconsurf(2,ieo(i))) &
                    +we3(i)*ysurf(iconsurf(3,ieo(i))) &
                    +we4(i)*ysurf(iconsurf(npe,ieo(i)))
        zexhumationo(i)=we1(i)*zsurf(iconsurf(1,ieo(i))) &
                    +we2(i)*zsurf(iconsurf(2,ieo(i))) &
                    +we3(i)*zsurf(iconsurf(3,ieo(i))) &
                    +we4(i)*zsurf(iconsurf(npe,ieo(i))) 
              if (observed_sample_elevation.lt.0.d0) then
                  zexhumationo(i)= zexhumationo(i) - &
                  (zexhumationo(i) +min(0.d0,observed_sample_elevation/1.e3))
        endif
              zexhumationo(i)= zexhumationo(i) + crust_thickness
      enddo

      ! ! Loop through observed ThermoLuminescence data (if provided)
      do i=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl
        read (7,*) sampleID_array(i),xlonobs,xlatobs, &
                  sample_dose_rate(i),d0(i),grain_radius(i),trap_depth(i), &
                  logs(i),b(i),logrho(i),tc_signal_nn(i),tc_signal_nn_uncertainty(i), &
                  observed_sample_elevation,ieo(i),we1(i),we2(i),we3(i),we4(i)   ! By Xav
        xexhumationo(i)=we1(i)*xsurf(iconsurf(1,ieo(i))) &
                    +we2(i)*xsurf(iconsurf(2,ieo(i))) &
                    +we3(i)*xsurf(iconsurf(3,ieo(i))) &
                    +we4(i)*xsurf(iconsurf(npe,ieo(i)))
        yexhumationo(i)=we1(i)*ysurf(iconsurf(1,ieo(i))) &
                    +we2(i)*ysurf(iconsurf(2,ieo(i))) &
                    +we3(i)*ysurf(iconsurf(3,ieo(i))) &
                    +we4(i)*ysurf(iconsurf(npe,ieo(i)))
        zexhumationo(i)=we1(i)*zsurf(iconsurf(1,ieo(i))) &
                    +we2(i)*zsurf(iconsurf(2,ieo(i))) &
                    +we3(i)*zsurf(iconsurf(3,ieo(i))) &
                    +we4(i)*zsurf(iconsurf(npe,ieo(i)))
              if (observed_sample_elevation.lt.0.d0) then
                  zexhumationo(i)= zexhumationo(i) - &
                  (zexhumationo(i) +min(0.d0,observed_sample_elevation/1.e3))
              endif
              zexhumationo(i)= zexhumationo(i) + crust_thickness
      enddo
      ! Loop through observed Optical Stimulated Luminescence data (if provided)
            do i=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl
        read (7,*) sampleID_array(i),xlonobs,xlatobs, &
                  sample_dose_rate(i),d0(i),trap_depth(i), &
                  logs(i),logrho(i),eu(i),tc_signal_nn(i),tc_signal_nn_uncertainty(i),a_coef(i),imax(i), &
                  observed_sample_elevation,ieo(i),we1(i),we2(i),we3(i),we4(i)   ! By Xav
        xexhumationo(i)=we1(i)*xsurf(iconsurf(1,ieo(i))) &
                    +we2(i)*xsurf(iconsurf(2,ieo(i))) &
                    +we3(i)*xsurf(iconsurf(3,ieo(i))) &
                    +we4(i)*xsurf(iconsurf(npe,ieo(i)))
        yexhumationo(i)=we1(i)*ysurf(iconsurf(1,ieo(i))) &
                    +we2(i)*ysurf(iconsurf(2,ieo(i))) &
                    +we3(i)*ysurf(iconsurf(3,ieo(i))) &
                    +we4(i)*ysurf(iconsurf(npe,ieo(i)))
        zexhumationo(i)=we1(i)*zsurf(iconsurf(1,ieo(i))) &
                    +we2(i)*zsurf(iconsurf(2,ieo(i))) &
                    +we3(i)*zsurf(iconsurf(3,ieo(i))) &
                    +we4(i)*zsurf(iconsurf(npe,ieo(i)))
                if (observed_sample_elevation.lt.0.d0) then
                  zexhumationo(i)= zexhumationo(i) - &
                  (zexhumationo(i) +min(0.d0,observed_sample_elevation/1.e3))
              endif
              zexhumationo(i)= zexhumationo(i) + crust_thickness
      enddo
      ! Loop through observed Electron Spin Resonance data (if provided)
      do i=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr
        read (7,*) sampleID_array(i),xlonobs,xlatobs, &
                  sample_dose_rate(i),d0(i), &
                  logs(i),trap_depth(i),sigmaet(i),tc_signal_nn(i),tc_signal_nn_uncertainty(i),GOK_a(i),GOK_b(i),&
                  imax(i),observed_sample_elevation,ieo(i),we1(i),we2(i),we3(i),we4(i) 
        xexhumationo(i)=we1(i)*xsurf(iconsurf(1,ieo(i))) &
                      +we2(i)*xsurf(iconsurf(2,ieo(i))) &
                      +we3(i)*xsurf(iconsurf(3,ieo(i))) &
                      +we4(i)*xsurf(iconsurf(npe,ieo(i)))
        yexhumationo(i)=we1(i)*ysurf(iconsurf(1,ieo(i))) &
                      +we2(i)*ysurf(iconsurf(2,ieo(i))) &
                      +we3(i)*ysurf(iconsurf(3,ieo(i))) &
                      +we4(i)*ysurf(iconsurf(npe,ieo(i)))
        zexhumationo(i)=we1(i)*zsurf(iconsurf(1,ieo(i))) &
                      +we2(i)*zsurf(iconsurf(2,ieo(i))) &
                      +we3(i)*zsurf(iconsurf(3,ieo(i))) &
                      +we4(i)*zsurf(iconsurf(npe,ieo(i)))
                if (observed_sample_elevation.lt.0.d0) then
                  zexhumationo(i)= zexhumationo(i) - &
                   (zexhumationo(i) +min(0.d0,observed_sample_elevation/1.e3))
              endif
              zexhumationo(i)= zexhumationo(i) + crust_thickness
      enddo  

      read (7,*) ageflag
          ! print *, 'zsurf = ', zexhumationo
    endif
          
        
   ! Calculate isostatic rebound
    previous_topo_isostasy=zsurfp
    current_topo_isostasy=zsurf
    if (isostasy_flag.eq.1) then
      call isostatic_rebound (previous_topo_isostasy,current_topo_isostasy,xsurf,ysurf,nsurf,rebound_isostasy, &
                              density_crust,density_mantle,nx,ny,nxiso,nyiso, &
                              xstep,ystep,young,poisson,elastic_thickness)
    else
      rebound_isostasy=0.
    endif
    ! End of isostatic rebound

    ! Initiate exhumation 
    zexhumation(1:nsurf,istep)=zexhumation(1:nsurf,istep)+zsurf
    if (istep.eq.nstep) tfinal=timesurf

    ! Find maximum time step (dt)
    call find_dt (crust_thickness,diffusivity,nsurf,zsurf,zsurfp, &
                  nz,timesurf,timesurfp,istep,eps,ilog,nb_inverted_parameters, &
                  dt,ntime,istatic,fault,nfault,rock_advection_rate,p%min_dt)

    if (nb_inverted_parameters.eq.0 .and. p%echo_input_file.gt.0) write (*,*) ntime,'time steps required'

    ! Loop through times provided by user and get rock exhumation history
    do ktime=1,ntime
      time=timesurf-dt*ktime
      !time=max(time,1.d-6)
      do kstep=istep,nstep
        do i=1,nsurf
          xxx=xexhumation(i,kstep)
          yyy=yexhumation(i,kstep)
          zzz=zexhumation(i,kstep)
          do k=1,niteradvec
            call find_velo (xxx,yyy,zzz,time,-dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.true.)
            dxxx=xexhumation(i,kstep)-dt*vx/2.-xxx
            dyyy=yexhumation(i,kstep)-dt*vy/2.-yyy
            dzzz=zexhumation(i,kstep)-dt*vz/2.-zzz
            xxx=xxx+dxxx
            yyy=yyy+dyyy
            zzz=zzz+dzzz
          enddo
          xexhumation(i,kstep)=xexhumation(i,kstep)-dt*vx
          yexhumation(i,kstep)=yexhumation(i,kstep)-dt*vy
          zexhumation(i,kstep)=zexhumation(i,kstep)-dt*vz-rebound_isostasy(i)/ntime-dt*rock_advection_rate(i) !VKP
        enddo
      enddo

       ! lines to compute volume eroded
        ! nvolume=nvolume+1
        ! if (nvolume.gt.10000) stop 'nvolume > 10000'
        ! volume_eroded(nvolume)=0.d0
          ! do i=1,nsurf
          ! surf_element=element_surface(npe,iconsurf,xsurf,ysurf,nsurf)
          ! dtimesurf=timesurf-timesurfp
          ! if (dtimesurf.gt.0.d0) volume_eroded=volume_eroded-(zsurf(i)-zsurfp(i))/dtimesurf*surf_element
          ! call find_velo (xsurf(i),ysurf(i),crust_thickness+zsurf(i),time,dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.true.)
          ! volume_eroded(nvolume)=volume_eroded(nvolume)+(vz+rebound_isostasy(i)/dtimesurf+rock_advection_rate(i))*surf_element
          ! enddo
        ! time_eroded(nvolume)=tfinal-time
       ! end lines to compute volume eroded

      ! Loop through observations
      do i=1,nb_observation
        xxx=xexhumationo(i)
        yyy=yexhumationo(i)
        zzz=zexhumationo(i)
        ! Calculate rock advection for observation points
        do k=1,niteradvec
          call find_velo (xxx,yyy,zzz,time,-dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.true.)
          dxxx=xexhumationo(i)-dt*vx/2.-xxx
          dyyy=yexhumationo(i)-dt*vy/2.-yyy
          dzzz=zexhumationo(i)-dt*vz/2.-zzz
          xxx=xxx+dxxx
          yyy=yyy+dyyy
          zzz=zzz+dzzz
        enddo
        xexhumationo(i)=xexhumationo(i)-dt*vx
        yexhumationo(i)=yexhumationo(i)-dt*vy
        zexhumationo(i)=zexhumationo(i)-dt*vz-we1(i)*(rebound_isostasy(iconsurf(1,ieo(i)))/ntime+dt*rock_advection_rate(iconsurf(1,ieo(i)))) &
                        -we2(i)*(rebound_isostasy(iconsurf(2,ieo(i)))/ntime+dt*rock_advection_rate(iconsurf(2,ieo(i)))) &
                        -we3(i)*(rebound_isostasy(iconsurf(3,ieo(i)))/ntime+dt*rock_advection_rate(iconsurf(3,ieo(i)))) &
                        -we4(i)*(rebound_isostasy(iconsurf(npe,ieo(i)))/ntime+dt*rock_advection_rate(iconsurf(npe,ieo(i))))
      enddo

      if (fltflag.eq.1) call move_fault (fault,faultp,nfault,-dt,time,xmin,xmax,ymin,ymax)
    enddo
        ! print *, 'zsample = ', zexhumationo, vz, dt, nb_observation
    zsurfp=zsurf
    timesurfp=timesurf
  enddo
  ! End Loop backward in time ----------------------------------------------------------

  if (p%save_eroded_volume.eq.1) then
    open (43,file=run//'/output/VolumeEroded.csv',status='unknown')
    write (43,'(a)') 'Interval_start,Interval_End,Flux,Accumulated_Volume'
    volume_total=0.d0
    do i=nvolume,2,-1
      volume_total=volume_total+volume_eroded(i)*(time_eroded(i)-time_eroded(i-1))
      write (43,'(g12.6,",",g12.6,",",g12.6,",",g12.6)') time_eroded(i),time_eroded(i-1),volume_eroded(i),volume_total
    enddo
    volume_total=volume_total+volume_eroded(1)*time_eroded(1)
    write (43,'(g12.6,",",g12.6,",",g12.6,",",g12.6)') time_eroded(1),0.d0,volume_eroded(1),volume_total
    close (43)
  endif
    
  ! depth is the initial depth of the rocks that end up at the location of the
  ! surface nodes at the end of the model experiment
  xdepth=xexhumation
  ydepth=yexhumation
  zdepth=zexhumation
  sample_depth_x=xexhumationo
  sample_depth_y=yexhumationo
  sample_depth_z=zexhumationo
      ! print *, 'initial depth = ',zexhumationo(1:nb_observation)

  if (nb_inverted_parameters.eq.0 .and. p%echo_input_file.gt.0) then
    write (*,*) '---------------------------------------------------------------------------------'
  endif

  ! reset the input file to its proper position
  ! read new parameters for sample-specific predictions - Maxime Bernard 2021

  if (nb_inverted_parameters.eq.0 .and. p%echo_input_file.gt.0) write (*,*) ''

  rewind (7)
  read (7,'(a)') run
  read (7,*) npe,nsurf,nz,nelemsurf,crust_thickness,diffusivity,heatproduction,friction,heat_production_flag
  nsurf=iabs(nsurf)
  read (7,*) basal_temperature,sealevel_temperature,temperature_lapserate,nstep,ilog,iterative,interpol,tprevious,ftlflag,mftflag,fltflag,EFOLDING_depth
  nstep=abs(nstep)
  read (7,*) isostasy_flag,tau,density_crust,density_mantle
  read (7,*) nx,ny,nxiso,nyiso
  read (7,*) xstep,ystep,young,poisson,elastic_thickness
  read (7,*) xlonmin,xlonmax,xlatmin,xlatmax
  read (7,*) (xsurf(i),ysurf(i),i=1,nsurf)
  read (7,*) ((iconsurf(i,j),i=1,npe),j=1,nelemsurf)
      
  ! ! read new parameters for sample-specific predictions - Maxime Bernard 2021
  read (7,*) agecomput,saveCr
  read (7,*) D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,D0z,Eaz,RDmodelz

  ! Number of nodes in the 3D mesh
  nnode=nsurf*nz
  nelem=nelemsurf*(nz-1)
  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'nnode/nelem= ',nnode,nelem

  ! opens output files

  ! Pecube.out contains the temperature field at the end of each stage

  if (iproc.eq.0.and.nb_inverted_parameters.eq.0) open (8,file=run//'/output/Pecube.out',status='unknown',access='direct', &
            recl=4*(4+12*nnode+mpe*nelem))

  ! Ages.out contains the ages at the end of each stage

  if (iproc.eq.0.and.nb_inverted_parameters.eq.0) open (11,file=run//'/output/Ages.out',status='unknown',access='direct', &
        recl=4*(5+17*nsurf+npe*nelemsurf))

  ! Pecube.ptt contains the depth-temperture-paths of all surface nodes
    if (iproc.eq.0.and.saveCr) open (1192,status='scratch',access='direct', &
                 recl=4*(1+nsurf*4))
            
  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Start of time stepping'
      
  do istep=1,nstep
    open (100+istep,status='scratch',access='direct', &
            recl=4*(1+nsurf*4))
  enddo

  open (500,status='scratch',access='direct', &
        recl=4*(1+nb_observation*4))

  allocate (x(nnode),y(nnode),z(nnode),t(nnode))
  allocate (u(nnode)) !VKP
  allocate (xp(nnode),yp(nnode),zp(nnode),tp(nnode))
  allocate (up(nnode)) !VKP
  allocate (icon(mpe,nelem))
  allocate (kfix(nnode))
  allocate (f(nnode),rebound(nnode))

  u=0.d0
  up=0.d0

  ! build 3D element connectivity
  ie=0
  do iesurf=1,nelemsurf
    do k=1,(nz-1)
      ie=ie+1
      do kk=1,npe
        icon(kk,ie)=(iconsurf(kk,iesurf)-1)*nz+k
        icon(kk+npe,ie)=icon(kk,ie)+1
      enddo
    enddo
  enddo

  if (ie.ne.nelem) then
    stop 'nelem mismatch'
  endif

  ! finds processor topology

  allocate (proc(nnode))
  proc=0
  nelemloc = nelem

  allocate (ael(mpe,mpe,nelemloc),bel(mpe,nelemloc),ice(nelemloc))

  je=0
  do ie=1,nelem
    je=je+1
    ice(je)=ie
  enddo

  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) then
    write (9,*) 'icon'
    do ie=1,nelem
      write (9,*) (icon(k,ie),k=1,mpe)
      enddo
  endif

  ! finds neighbour conectivity matrix

  call find_neighbours (iconsurf,neighbour,npe,nelemsurf,nsurf)
      ielsurf=1

  ! initialize global parameters
  ! alpha is the time integration parameter

  alpha=0.5
  time=0.
  timesurf=0.
  irec=0
  jrec=0

  ! If use of ADAM Radiation damage model, load data. Maxime
  data_ADAM_array = 0.d0
  if (RDModel.eq.4) then
      open (17, file='src/Willett_data.txt',status='old',action='read')
      !First row = EDD; Second row = Ea, third row = ln(D0/a²)
      read (17,*) data_ADAM_array
      close (17)
  endif

  if (p%Echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
    write (*,*) '-----------------------------Time stepping---------------------------------------'
    write (*,*) '---------------------------------------------------------------------------------'
  endif

  !-----------------------------------------------------------------------------
  ! Loop forward in time - Start solving 3D heat transfer equation
  !-----------------------------------------------------------------------------

  ! beginning of surface stepping (stageing)
  do istep=0,nstep

    if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'istep= ',istep

    if (nb_inverted_parameters.eq.0.and.p%echo_input_file.gt.0) write (6,*) 'Interval : ',istep,' of ',nstep

    if (istep.ne.0) then
       zsurfp=zsurf
       previous_rock_advection_rate=rock_advection_rate !VKP
       previous_surface_temperature=surface_temperature !VKP
    endif
    timesurfp=timesurf

    ! read the step information

    if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Reading step information'

    ! timesurf is the time since the beginning of the experiment
    ! Peclet is the exhumation velocity since the end of the last stage
    ! iout indicates if the T information is to be saved at the end of the stage

    read (7,*) timesurf,iout
    if (istep.eq.0) then
      if (timesurf.gt.eps.and.iproc.eq.0.and.p%echo_input_file.gt.0) then
        write (6,*) 'timesurf= ',timesurf
        write (6,*) 'first topography record must be at time zero ...'
        stop
      endif
    endif

    read (7,*) (zsurf(i),i=1,nsurf)

    if (vivi) then
      read (7,*) (rock_advection_rate(i),i=1,nsurf) !VKP
      read (7,*) (surface_temperature(i),i=1,nsurf) !VKP
    endif
      
    ! initial (or zeroth) step

    if (istep.eq.0) then
      zsurfp=zsurf
      previous_rock_advection_rate=rock_advection_rate !VKP
      previous_surface_temperature=surface_temperature !VKP

      zsurfmax=maxval(zsurf)
      in=0
      do i=1,nsurf
        do k=1,nz
          in=in+1
          fact=float(k-1)/float(nz-1)
          if (interpol.eq.2.and.fact.gt.eps) fact=sqrt(fact)
          !  Elevation from the base of the crust
          zh=zsurf(i)+crust_thickness
          zp(in)=zh*fact ! Depth from the surface

          xp(in)=xsurf(i)
          x(in)=xp(in)
          yp(in)=ysurf(i)
          y(in)=yp(in)
          up(in)=rock_advection_rate(i)
          u(in)=up(in)
          kfix(in)=0
          if (k.eq.1 .or. k.eq.nz) kfix(in)=1
        enddo
      enddo

      ! calculates initial temperature

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Calculating initial temperature'

      do i=1,nsurf
        tsurf=-zsurf(i)*temperature_lapserate+sealevel_temperature
        ! If from spm 
        if (vivi) tsurf = surface_temperature(i) ! get surface temperature
        do k=1,nz
          in=(i-1)*nz+k
          zh=zsurf(i)+crust_thickness
          ! interploate temperature up to the base of the crust
          tp(in)=tsurf+(basal_temperature-tsurf)*(zh-zp(in))/zh
        enddo
      enddo
      ! profile of temperature at depth for point i
      t=tp

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) then
        write (9,*) 'Nodal geometry'
        do i=1,nnode
          write (9,*) i,xp(i),yp(i),zp(i),tp(i),kfix(i)
        enddo
      endif

    endif

    if (nb_inverted_parameters.eq.0) then
      print *, ''
      print '(A18,F6.3,A2,F6.3,A5)', '  time interval = ', tfinal-timesurfp,&
          ' -',tfinal-timesurf, ' Myrs'
    endif

      ! print *, 'timesurf = ', timesurf, timesurfp
    call find_dt (crust_thickness,diffusivity,nsurf,zsurf,zsurfp, &
                  nz,timesurf,timesurfp,istep,eps,ilog,nb_inverted_parameters, &
                  dt,ntime,istatic,fault,nfault,rock_advection_rate,p%min_dt)
        ! print *, 'dt = ', dt

    ! beginning of time stepping ---------------------------------------------------------------------
    if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Beginning of time stepping'

    do itime=1,ntime
      call cpu_time (times(3))
      time=time+dt
      current_ftime=float(itime)/float(ntime)
      previous_ftime=float(itime-1)/float(ntime)
      ! Mod made by Jean on 15/3/2010
      ! now one should use tau=0 to indicate a linear change in topography
      ! a positive value for a change late in the time step
      ! a negative value for a change early in the time step (most meaningful geomorphologically)
      if (tau.ne.0.d0) then
        current_ftime=(1.-exp(-current_ftime*tau/(timesurf-timesurfp)))/(1.-exp(-tau/(timesurf-timesurfp)))
        previous_ftime=(1.-exp(-previous_ftime*tau/(timesurf-timesurfp)))/(1.-exp(-tau/(timesurf-timesurfp)))
      endif

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'itime,time= ',itime,time

      ! build new node geometry

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Build new node geometry'

      z=zp
      ! Get temperature below surface
      do i=1,nsurf
        in=i*nz
        inp=i*nz-1
        zsurf1=zsurfp(i)+(zsurf(i)-zsurfp(i))*current_ftime+crust_thickness
        zsurf2=zsurfp(i)+(zsurf(i)-zsurfp(i))*previous_ftime+crust_thickness
        previous_topo_isostasy(i)=zsurf2
        current_topo_isostasy(i)=zsurf1
        z(in)=z(in)+zsurf1-zsurf2
        z(inp)=z(inp)+(zsurf1-zsurf2)/2.
        ! Mod made by Jean on 23/3/2010
        ! This insures that the surface temperature follows the lapse rate at every time step
        ! not just at t=0
        tp(in)=-(zsurfp(i)+(zsurf(i)-zsurfp(i))*previous_ftime)*temperature_lapserate+sealevel_temperature
        t(in)=-(zsurfp(i)+(zsurf(i)-zsurfp(i))*current_ftime)*temperature_lapserate+sealevel_temperature

        if (vivi) then !VKP
          tempsurf1 = previous_surface_temperature(i) + (surface_temperature(i)-previous_surface_temperature(i))*current_ftime !VKP
          tempsurf2 = previous_surface_temperature(i) + (surface_temperature(i)-previous_surface_temperature(i))*previous_ftime !VKP
          ! t(in) = t(in) + tempsurf1 - tempsurf2 !VKP
          tp(in)=tempsurf2
          t(in)=tempsurf1
        endif !VKP
      enddo

      in=0
      do i=1,nsurf !VKP
        do k=1,nz !VKP
          in=in+1 !VKP
          u(in)=rock_advection_rate(i) !VKP
        enddo !VKP
      enddo !VKP

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Isostatic rebound'
      ! compute isostasy
      if (isostasy_flag.eq.1) then
        call isostatic_rebound (previous_topo_isostasy,current_topo_isostasy,xsurf,ysurf,nsurf,rebound_isostasy, &
                          density_crust,density_mantle,nx,ny,nxiso,nyiso, &
                          xstep,ystep,young,poisson,elastic_thickness)
      else
        rebound_isostasy=0.
      endif

      do i=1,nsurf
        do k=1,nz
          rebound(k+(i-1)*nz)=rebound_isostasy(i)
        enddo
      enddo

      if (in.ne.nnode) then
        stop 'nnode mismatch'
      endif

      ! build local FE matrices

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Building matrix'

      call cpu_time (times(7))
      je=0
      do je=1,nelemloc
        ie=ice(je)
        call make_matrix (mpe,ael(1,1,je),bel(1,je),icon(1,ie), &
                          x,y,z,u,xp,yp,zp,up, & !VKP
                          kfix,diffusivity,heatproduction,heat_production_flag,EFOLDING_depth, &
                          x1f,y1f,x2f,y2f,def,dif, &
                          alpha,dt,time,tp,nnode,istatic, &
                          fault,nfault,rebound, &
                          xmin,xmax,ymin,ymax,0.d0,crust_thickness+zmax,friction, &
                          lsf,lsfx,lsfy,nx,ny,nz,tfinal,check)
        if (check.eq.1) then 
            misfit = 9999
            print *, "check make_matrix"
            goto 333
        endif
      enddo
      call cpu_time (times(8))

      ! build global RHS vector

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Building RHS vector'

      f=0.d0
      do je=1,nelemloc
        ie=ice(je)
        do k=1,mpe
          ic=icon(k,ie)
          f(ic)=f(ic)+bel(k,je)
        enddo
      enddo

      ! solve global FE equations


      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Solving matrix'

      call cpu_time (times(5))
      if (iterative.eq.1) then
        call solve_iterative (mpe,1,ael,f,t,kfix,icon, &
                              nnode,nelemloc,niter,proc,ice)
        if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) niter,' iterations'
      elseif (iterative.eq.2) then
        stop 'solution strategy not implemented'
      else
        stop 'solution strategy not implemented'
      endif
      
      call cpu_time (times(6))

      if (iproc.eq.0.and.nb_inverted_parameters.eq.0) call screen_counter (itime,ntime,niter)

      ! stretch old grid

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Stretch old grid'

      do i=1,nsurf
        do k=1,nz
          in=(i-1)*nz+k
          fact=float(k-1)/float(nz-1)
          if (interpol.eq.2.and.fact.gt.eps) fact=sqrt(fact)
          zsurf1=zsurfp(i)+(zsurf(i)-zsurfp(i))*current_ftime
          zh=zsurf1+crust_thickness
          zp(in)=zh*fact
        enddo
      enddo

      ! update fault geometry

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Update fault geometry'

      if (fltflag.eq.1) call move_fault (fault,faultp,nfault,dt,time,xmin,xmax,ymin,ymax)

      ! interpolate result onto undeformed mesh

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Interpolate onto undeformed mesh'

      do i=1,nsurf
        ij=(i-1)*nz+1
        call interpolate (t(ij),tp(ij),z(ij),zp(ij),nz)
      enddo

      ! update ptt

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Update PTT'

      sample_elevation=we1*zsurf(iconsurf(1,ieo))+we2*zsurf(iconsurf(2,ieo))+ &
            we3*zsurf(iconsurf(4,ieo))+we4*zsurf(iconsurf(4,ieo))
      previous_sample_elevation=we1*zsurfp(iconsurf(1,ieo))+we2*zsurfp(iconsurf(2,ieo))+ &
            we3*zsurfp(iconsurf(4,ieo))+we4*zsurfp(iconsurf(4,ieo))

      ! For prediction at all surface nodes
      do kstep=max(1,istep),nstep
        do i=1,nsurf
        ! Jean unchanged the position of the following lines after the computations for the Temperature
        ! as it appeared that the depth (and thus ages) where offset by one time step
          xxx=xdepth(i,kstep)
          yyy=ydepth(i,kstep)
          zzz=zdepth(i,kstep)
          do k=1,niteradvec
            call find_velo (xxx,yyy,zzz,time,dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.true.)
            dxxx=xdepth(i,kstep)+dt*vx/2.-xxx
            dyyy=ydepth(i,kstep)+dt*vy/2.-yyy
            dzzz=zdepth(i,kstep)+dt*vz/2.-zzz
            xxx=xxx+dxxx
            yyy=yyy+dyyy
            zzz=zzz+dzzz
          enddo
          xdepth(i,kstep)=xdepth(i,kstep)+vx*dt
          ydepth(i,kstep)=ydepth(i,kstep)+vy*dt
          zdepth(i,kstep)=zdepth(i,kstep)+vz*dt+rebound_isostasy(i)+dt*rock_advection_rate(i) ! VKP
          call find_element (xdepth(i,kstep),ydepth(i,kstep),zdepth(i,kstep),tnow,x,y,z,t, &
                    xsurf,ysurf,zsurf,ielsurf(i),neighbour, &
                    iconsurf,icon,nelemsurf,nelem, &
                    nsurf,nz,nnode,npe,mpe, &
                    interpol_success)
          if (interpol_success) then
              previous_sample_temperature(i,kstep)=tnow
          else
            if (zdepth(i,kstep).ge.crust_thickness) then
              previous_sample_temperature(i,kstep)=(crust_thickness-zdepth(i,kstep))*temperature_lapserate+sealevel_temperature
            elseif (zdepth(i,kstep).lt.0.d0) then
              previous_sample_temperature(i,kstep)=basal_temperature
            else
            ! previous_sample_temperature(i,kstep)=basal_temperature-basal_temperature*zdepth(i,kstep)/crust_thickness
              previous_sample_temperature(i,kstep)=basal_temperature-basal_temperature*zdepth(i,kstep)/(crust_thickness+zsurfp(i)+(zsurf(i)-zsurfp(i))*current_ftime)
            endif
          endif
        enddo
      enddo

      ! If prediction at sample-specific locations
      do i=1,nb_observation
        ! Jean unchanged the position of the following lines after the computations for the Temperature
        ! as it appeared that the depth (and thus ages) where offset by one time step
        xxx=sample_depth_x(i)
        yyy=sample_depth_y(i)
        zzz=sample_depth_z(i)
        do k=1,niteradvec
          call find_velo (xxx,yyy,zzz,time,dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.true.)
          dxxx=sample_depth_x(i)+dt*vx/2.-xxx
          dyyy=sample_depth_y(i)+dt*vy/2.-yyy
          dzzz=sample_depth_z(i)+dt*vz/2.-zzz
          xxx=xxx+dxxx
          yyy=yyy+dyyy
          zzz=zzz+dzzz
        enddo
        sample_depth_x(i)=sample_depth_x(i)+vx*dt
        sample_depth_y(i)=sample_depth_y(i)+vy*dt
        sample_depth_z(i)=sample_depth_z(i)+vz*dt+we1(i)*(rebound_isostasy(iconsurf(1,ieo(i)))+dt*rock_advection_rate(iconsurf(1,ieo(i)))) &
                        +we2(i)*(rebound_isostasy(iconsurf(2,ieo(i)))+dt*rock_advection_rate(iconsurf(2,ieo(i)))) &
                        +we3(i)*(rebound_isostasy(iconsurf(3,ieo(i)))+dt*rock_advection_rate(iconsurf(3,ieo(i)))) &
                        +we4(i)*(rebound_isostasy(iconsurf(npe,ieo(i)))+dt*rock_advection_rate(iconsurf(npe,ieo(i))))
        call find_element (sample_depth_x(i),sample_depth_y(i),sample_depth_z(i),tnow,x,y,z,t, &
                        xsurf,ysurf,zsurf,ielsurf(i),neighbour, &
                        iconsurf,icon,nelemsurf,nelem, &
                        nsurf,nz,nnode,npe,mpe, &
                        interpol_success)
        if (interpol_success) then
            sample_temperature(i)=tnow
        else
          if (sample_depth_z(i).ge.crust_thickness) then ! Means that sample is at the surface ? assume it is (Maxime)
            sample_temperature(i)=(crust_thickness-sample_depth_z(i))*temperature_lapserate+sealevel_temperature
          elseif (sample_depth_z(i).lt.0.d0) then
            sample_temperature(i)=basal_temperature
          else
            !  sample_temperature(i)=basal_temperature-basal_temperature*sample_depth_z(i)/crust_thickness
            sample_temperature(i)=basal_temperature-basal_temperature*sample_depth_z(i)/(crust_thickness+previous_sample_elevation(i)+(sample_elevation(i)-previous_sample_elevation(i))*current_ftime)
          endif
        endif
      enddo

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Update Level Set Functions'

      allocate (lsfn(nsurf,nz),lsfxn(nsurf,nz),lsfyn(nsurf,nz))
      do k=1,nz
        do i=1,nsurf
          xxx=xsurf(i)
          yyy=ysurf(i)
          zzz=(crust_thickness+zmax)*float(k-1)/(nz-1)
          call find_velo (xxx,yyy,zzz,time,dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.false.)
          xxx=xxx-vx*dt
          yyy=yyy-vy*dt
          zzz=zzz-vz*dt-rebound_isostasy(i)-dt*rock_advection_rate(i)
          lsfxn(i,k)=hinterpolate(lsfx,xxx,yyy,zzz,xmin,xmax,ymin,ymax,0.d0,crust_thickness+zmax,nx,ny,nz)
          lsfyn(i,k)=hinterpolate(lsfy,xxx,yyy,zzz,xmin,xmax,ymin,ymax,0.d0,crust_thickness+zmax,nx,ny,nz)
          lsfn(i,k)=hinterpolate(lsf,xxx,yyy,zzz,xmin,xmax,ymin,ymax,0.d0,crust_thickness+zmax,nx,ny,nz)
        enddo
      enddo
      lsf=lsfn
      lsfx=lsfxn
      lsfy=lsfyn
      deallocate (lsfn,lsfxn,lsfyn)

      ! saves tt and pt

      if (nb_inverted_parameters.eq.0.and.ilog.eq.1) write (9,*) 'Save Time-Temperature paths'

      jrec=jrec+1
      tfake=tfinal-time
      if (jrec.eq.1) tfake=tprevious-time
      do kstep=max(1,istep),nstep
        
        write (100+kstep,rec=jrec) sngl(tfake),sngl(previous_sample_temperature(1:nsurf,kstep)), &
          sngl(crust_thickness+zsurfp(1:nsurf)+(zsurf(1:nsurf)-zsurfp(1:nsurf))*current_ftime-zdepth(1:nsurf,kstep)), &
         sngl(xdepth(1:nsurf,kstep)),sngl(ydepth(1:nsurf,kstep))
            if (saveCr) then
              write (1192,rec=jrec) sngl(tfake),sngl(previous_sample_temperature(1:nsurf,kstep)), &
              sngl(crust_thickness+zsurfp(1:nsurf)+(zsurf(1:nsurf)-zsurfp(1:nsurf))*current_ftime-zdepth(1:nsurf,kstep)) !Maxime
        endif
          enddo

      write (500,rec=jrec) sngl(tfake),sngl(sample_temperature(1:nb_observation)), &
            sngl(crust_thickness+previous_sample_elevation(1:nb_observation)+(sample_elevation(1:nb_observation)-previous_sample_elevation(1:nb_observation))*current_ftime-sample_depth_z(1:nb_observation)), &
            sngl(sample_depth_x(1:nb_observation)),sngl(sample_depth_y(1:nb_observation))
        
      call cpu_time (times(4))

    enddo ! end of time stepping

    ! clean up

    if (istep.ne.0) then

      allocate(t2(nsurf),t2p(nsurf),t3(nsurf),t4(nsurf),t5(nsurf))
      t2p=0.
      do krec=jrec,1,-1
        read (100+istep,rec=krec) t1,t2,t3,t4,t5
        do i=1,nsurf
          if (t2(i).lt.0.) t2(i)=t2p(i)
          t2p(i)=t2(i)
        enddo
        write (100+istep,rec=krec) t1,t2,t3,t4,t5
      enddo
      deallocate (t2,t2p,t3,t4,t5)

      write (100+istep,rec=jrec+1) sngl(-1.d0),sngl(previous_sample_temperature(1:nsurf,istep)), &
           sngl(crust_thickness+zsurfp+(zsurf-zsurfp)*current_ftime-zdepth(1:nsurf,istep)), &
           sngl(xdepth(1:nsurf,istep)),sngl(ydepth(1:nsurf,istep))
    endif

    ! calculates ages

    if (nb_inverted_parameters.eq.0.and.ilog.eq.1.and.agecomput.eq.1) write (9,*) 'Calculate ages' !Maxime

    if (istep.eq.0) then 
	
      allocate (age_ahe(nsurf),age_zhe(nsurf),age_aft(nsurf),age_zft(nsurf),age_kar(nsurf),nNtl(nsurf),nNosl(nsurf),nNesr(nsurf))
      allocate (ageESR(nsurf), ageOSL(nsurf))
      allocate (age_bar(nsurf),age_mar(nsurf),age_har(nsurf),fissiontrack_dist(20,nsurf),grainsize(nsurf),mean_fissiontrack_length(nsurf),std_fissiontrack_dist(nsurf))
      allocate (AUppm(nsurf),AThppm(nsurf),kinFTL_AFT(nsurf),kinFTL_AHe(nsurf)) !Maxime
	   allocate (ASize(nsurf),ZUppm(nsurf),ZThppm(nsurf),ZSize(nsurf),EdgeAge(nsurf)) !Maxime
	  
      age_ahe=real(tprevious, kind=sp);age_zhe=real(tprevious, kind=sp);age_aft=real(tprevious, kind=sp);
      age_zft=real(tprevious, kind=sp);age_kar=real(tprevious, kind=sp);age_bar=real(tprevious, kind=sp);
      age_mar=real(tprevious, kind=sp);age_har=real(tprevious, kind=sp);
      fissiontrack_dist=0.;nNtl=0.0;nNosl=0.0;nNesr=0.0;ageESR=0.0;mean_fissiontrack_length=0.0
      ageOSL=0.
          std_fissiontrack_dist = 0.
      EdgeAge = 0.0 !Maxime

    elseif (agecomput.eq.1) then !Compute the ages for all nodes in the model - Maxime
      if (nb_inverted_parameters.eq.0.and.p%echo_input_file.gt.0) then
        write (6,*) ''
        write (6,*) 'Calculating ages'
      endif
      grainsize = real(p%grainradius, kind=sp) !Maxime
      AUppm = real(p%AUPPM, kind=sp) !Maxime
      AThppm = real(p%AThPPM, kind=sp) !Maxime
      kinFTL_AFT = p%Kinetic_FTL_Parameter_value_AFT !Maxime
      kinFTL_AHe = p%Kinetic_FTL_Parameter_value_AHe !Maxime
      kinFTLID = p%Kinetic_FTL_Parameter !Maxime
      Init_FTL_Model = p%Init_FTL_Model !Maxime
      Init_FTL_value = p%Init_FTL_value !Maxime
      rhoST = p%rhoST ! Maxime
      D0_spec = p%D0_AHe!Maxime
      Ea_spec = p%Ea_AHe    !Maxime
      RDmodel = p%RDmodel !Maxime
      ASize = real(p%ASize, kind=sp) 
      D0z = p%D0_ZHe
      Eaz = p%Ea_ZHe
      RDmodelz = p%RDmodelz
      ZSize = real(p%ZSize, kind=sp)
      ZThppm = real(p%ZThppm, kind=sp)
      ZUppm = real(p%ZUppm, kind=sp)
      D0k = p%D0_KAr
      Eak = p%Ea_KAr
      D0b = p%D0_BAr
      Eab = p%Ea_BAr
      D0m = p%D0_MAr
      Eam = p%Ea_MAr
      D0h = p%D0_HAr
      Eah = p%Ea_HAr
      Alpha_Ejec_Flag = p%Alpha_Ejec_Flag !Maxime
      durationHeating = p%duration
      temp_heat = p%theating
      He43_flag = p%He43_flag
      ! Calculate thermochon ages for all surface nodes
      call calculate_ages (jrec,nsurf,nz,istep,age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har, &
              fissiontrack_dist,mean_fissiontrack_length,std_fissiontrack_dist,tprevious,ftlflag,ageflag,iproc,nb_inverted_parameters,.FALSE.,grainsize,&
              ASize,AUppm,AThppm,kinFTL_AFT,kinFTL_AHe,Init_FTL_Model,Init_FTL_value,kinFTLID,rhoST,&
              D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,data_ADAM_array,&
              D0z,Eaz,RDmodelz,ZUppm,ZThppm,ZSize,sampleID,EdgeAge,durationHeating,&
              temp_heat,He43_flag,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah)
                             
      ! Thermoluminescence calculation
      if (nb_inverted_parameters.eq.0.and.p%age_TL_flag.ne.0.and.p%echo_input_file.gt.0) then
        write (6,*) ''
        write (6,*) 'Calculating TL'
        call calculate_TL (jrec,nsurf,nz,istep,nNtl,p%TL_doser,p%TL_D0,p%TL_a,p%TL_b,p%TL_Et,p%TL_logs,p%TL_logrho,p%TL_Model)
      endif
          ! OSL calculation
          if (nb_inverted_parameters.eq.0.and.p%age_OSL_flag.ne.0.and.p%echo_input_file.gt.0) then
        write (6,*) ''
        write (6,*) 'Calculating OSL'
        call calculate_OSL (jrec,nsurf,nz,istep,nNosl,ageOSL,p%OSL_doser,p%OSL_D0,p%OSL_Et,p%OSL_Eu,p%OSL_logs,&
                            p%OSL_logrho,p%OSL_Lmax,p%OSL_a,p%OSL_Model)
        if (p%OSL_misfit_Target.eq.0) then
            nNosl = ageOSL
        endif
      endif
          ! ESR calculation
          if (nb_inverted_parameters.eq.0.and.p%age_ESR_flag.ne.0.and.p%echo_input_file.gt.0) then
        write (6,*) ''
        write (6,*) 'Calculating ESR'
        call calculate_ESR (jrec,nsurf,nz,istep,nNesr,ageESR,p%ESR_doser,p%ESR_D0,p%ESR_logs,p%ESR_Et,&
            p%ESR_sigmaEt,p%ESR_Lmax,p%ESR_a,p%ESR_b,p%ESR_Model)

        if (p%ESR_misfit_Target.eq.0) then
            nNesr = ageESR
        endif
      endif                                      
    endif

    ! write output

    if (iout.eq.1) then

      if (iproc.eq.0.and.nb_inverted_parameters.eq.0.and.p%echo_input_file.gt.0) then
       write (6,*) 'Saving at step ',istep
      endif
      irec=irec+1

      allocate (vxx(nnode),vyy(nnode),vzz(nnode),thermaldiffusivity_value(nnode),heatproduction_value(nnode),zinit(nnode),xinit(nnode),yinit(nnode))
      ij=0
      iu=0 !VKP
      do i=1,nsurf
        iu=iu+1 !VKP
        do k=1,nz
          ij=ij+1
          call find_velo (x(ij),y(ij),z(ij),time,dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.true.)
          vxx(ij)=real(vx, kind=sp); vyy(ij)=real(vy, kind=sp); vzz(ij)=real(vz+rock_advection_rate(iu), kind=sp)

          if (dt.gt.tiny(dt)) vzz(ij)= real(vzz(ij)+rebound(ij)/dt, kind=sp) !VKP

          xinit(ij)=hinterpolate (lsfx,x(ij),y(ij),z(ij),xmin,xmax,ymin,ymax,0.d0,crust_thickness+zmax,nx,ny,nz)
          yinit(ij)=hinterpolate (lsfy,x(ij),y(ij),z(ij),xmin,xmax,ymin,ymax,0.d0,crust_thickness+zmax,nx,ny,nz)
          zinit(ij)=hinterpolate (lsf,x(ij),y(ij),z(ij),xmin,xmax,ymin,ymax,0.d0,crust_thickness+zmax,nx,ny,nz)

          if (heat_production_flag.eq.1) then ! e-folding
            heatproduction_value(ij)=heat_production(xinit(ij),yinit(ij),zinit(ij),t(ij),tfinal-time,heatproduction,EFOLDING_depth)
          elseif (heat_production_flag.eq.0) then ! vertically and spatially uniform
            heatproduction_value(ij)=heatproduction
          endif
          if (diffusivity.lt.0.d0) then
            thermaldiffusivity_value(ij)=thermal_diffusivity(xinit(ij),yinit(ij),zinit(ij),t(ij),tfinal-time)
          else
            thermaldiffusivity_value(ij)=diffusivity
          endif
        enddo
      enddo

      if (nb_inverted_parameters.eq.0) write (8,rec=irec) nnode,nelem,mpe,sngl(tfinal-time),sngl(x),sngl(y),sngl(z),sngl(t), &
            vxx,vyy,vzz,sngl(xinit),sngl(yinit),sngl(zinit),sngl(thermaldiffusivity_value),sngl(heatproduction_value),((icon(j,i),j=1,mpe),i=1,nelem)

      deallocate (vxx,vyy,vzz,thermaldiffusivity_value,heatproduction_value,xinit,yinit,zinit)

      ! Retrieve and store exhumation rates
      allocate (exhumation(nsurf))

      exhumation=0.d0
      do i=1,nsurf ! Loop on topographic nodes
        dtimesurf=timesurf-timesurfp
        if (dtimesurf.gt.0.d0) exhumation(i)= real(-(zsurf(i)-zsurfp(i))/dtimesurf, kind=sp)

        call find_velo (xsurf(i),ysurf(i),crust_thickness+zsurf(i),time,dt,fault,nfault,vx,vy,vz,xmin,xmax,ymin,ymax,.true.)
        
          exhumation(i)= real(exhumation(i)+vz+rock_advection_rate(i)+rebound_isostasy(i)/dtimesurf, kind=sp) !VKP - Maxime added isostatic rebound
      enddo

      if (nb_inverted_parameters.eq.0) write (11,rec=irec) nsurf,nelemsurf,npe,agecomput,sngl(tfinal-time),sngl(xsurf),sngl(ysurf),&
                      sngl(crust_thickness+zsurf), &
                      exhumation,age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har,EdgeAge, &
                      (sngl(sum(length*fissiontrack_dist(:,j))),j=1,nsurf),nNtl,nNosl,nNesr,iconsurf

      deallocate (exhumation)

      ! end store exhumation rates

      write (cstep,'(i3)') istep
      if (istep.lt.10) cstep(1:2)='00'
      if (istep.lt.100) cstep(1:1)='0'
      if (nb_inverted_parameters.eq.0.and.agecomput.eq.1) then
        open (12,file=run//'/output/Ages'//cstep//'.csv',status='unknown')
        write (12,'(a)') 'Longitude,Latitude,Height,HeApatite,HeZircon,FTApatite,' &
              //'FTZircon,ArKFeldspar,ArBiotite,ArMuscovite,ArHornblend,' &
              //'EdgeAge,FTApMeanTL,nNtl,nNosl,nNesr'
        do i=1,nsurf
          xxx=xlonmin+(xlonmax-xlonmin)*(xsurf(i)-xmin)/(xmax-xmin)
          yyy=xlatmin+(xlatmax-xlatmin)*(ysurf(i)-ymin)/(ymax-ymin)
          write (12,'(g12.6,15(",",g12.6))') xxx,yyy,zsurf(i)*1000,age_ahe(i),age_zhe(i),age_aft(i),age_zft(i),age_kar(i), &
                  age_bar(i),age_mar(i),age_har(i),EdgeAge(i),sngl(sum(length*fissiontrack_dist(:,i))),nNtl(i),nNosl(i),nNesr(i)
        enddo
        close (12)
        !call vtkp (lsf,nx,ny,nz,xmax-xmin,ymax-ymin,crust_thickness+zmax,istep)
      endif
    endif

    ! if (istep.ne.nstep) then
      ! deallocate (age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har,fissiontrack_dist,grainsize,AUppm,AThppm,kinFTL_AFT,&
                  ! kinFTL_AHe,nNtl,nNosl,nNesr)
          ! deallocate (ageESR,ageOSL,mean_fissiontrack_length,std_fissiontrack_dist)
      ! deallocate (ASize,ZUppm,ZThppm,ZSize,EdgeAge)
    ! endif

    ! end of surface stepping

    if (istep.ne.0) close (100+istep)
      
  enddo

  !-----------------------------------------------------------------------------
  ! End loop forward in time 
  !-----------------------------------------------------------------------------
  

  !-----------------------------------------------------------------------------------
  ! Predict thermochronological data at sample-specific locations and calculate misfits
  !-----------------------------------------------------------------------------------

  if (p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
    write (*,*) '---------------------------------------------------------------------------------'
    write (*,*) '------------------Computing misfit and writing output----------------------------'
    write (*,*) '---------------------------------------------------------------------------------'
  endif


  sample_elevation=we1*zsurf(iconsurf(1,ieo))+we2*zsurf(iconsurf(2,ieo))+ &
      we3*zsurf(iconsurf(4,ieo))+we4*zsurf(iconsurf(4,ieo))
  previous_sample_elevation=we1*zsurfp(iconsurf(1,ieo))+we2*zsurfp(iconsurf(2,ieo))+ &
      we3*zsurfp(iconsurf(4,ieo))+we4*zsurfp(iconsurf(4,ieo))

  write (500,rec=jrec+1) sngl(-1.d0),sngl(sample_temperature(1:nb_observation)), &
      sngl(crust_thickness+previous_sample_elevation(1:nb_observation)+(sample_elevation(1:nb_observation)-previous_sample_elevation(1:nb_observation))*current_ftime-sample_depth_z(1:nb_observation)), &
      sngl(sample_depth_x(1:nb_observation)),sngl(sample_depth_y(1:nb_observation))

  if (iproc.eq.0.and.nb_inverted_parameters.eq.0) then
    close (8)
    open (8,file=run//'/output/Pecube.out',status='unknown',access='direct', recl=4)
    write (8,rec=irec*(4+12*nnode+mpe*nelem)+1) -1
    close (8)
  endif

  if (iproc.eq.0.and.nb_inverted_parameters.eq.0) then
    close (11)
    open (11,file=run//'/output/Ages.out',status='unknown',access='direct', recl=4)
    write (11,rec=irec*(5+17*nsurf+npe*nelemsurf)+1) -1
    close (11)
  endif

  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) close (9)

  ! calculate misfit
  ! added by Jean to change misfit to slope rather than exact ages
  ! (4/6/2008)
  if (nb_inverted_parameters.eq.0.and.nb_observation_thermochronometers.gt.0) open (13,file=run//'/output/CompareAGE.csv',status='unknown')
  misfit = 9999.d0
  nmisfit1=0
  misfit1 = 0.d0
  nhe=0
  nft=0
  nheZ=0
  nftZ=0
  narK=0
  narB=0
  narM=0
  narH=0
  ! Read observations
  read (7,*) nb_observation_thermochronometers,nb_observation_tt_paths,nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr
  if (nb_observation_thermochronometers.lt.0) nb_observation_thermochronometers=-nb_observation_thermochronometers
  if (nb_observation_tt_paths.lt.0) nb_observation_tt_paths=-nb_observation_tt_paths
  if (nb_observation_he43.lt.0) nb_observation_he43=-nb_observation_he43
  if (nb_observation_tl.lt.0) nb_observation_tl=-nb_observation_tl

  ! Total number of observations
  ! nb_observation_thermochronometers: ages, nb_observation_tt_paths: Tt, nb_observation_he43: 43He, nb_observation_tl: TSL
  nb_observation=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr
  allocate (lonobs(nb_observation),latobs(nb_observation))
  allocate (aheoreg(nb_observation),ahepreg(nb_observation),hheoreg(nb_observation))
  allocate (aftoreg(nb_observation),aftpreg(nb_observation),hftoreg(nb_observation))
  allocate (aheZoreg(nb_observation),aheZpreg(nb_observation),hheZoreg(nb_observation))
  allocate (aftZoreg(nb_observation),aftZpreg(nb_observation),hftZoreg(nb_observation))
  allocate (aarKoreg(nb_observation),aarKpreg(nb_observation),harKoreg(nb_observation))
  allocate (aarBoreg(nb_observation),aarBpreg(nb_observation),harBoreg(nb_observation))
  allocate (aarMoreg(nb_observation),aarMpreg(nb_observation),harMoreg(nb_observation))
  allocate (aarHoreg(nb_observation),aarHpreg(nb_observation),harHoreg(nb_observation))
  allocate (hpreg(nb_observation))
  allocate (hei(nb_observation),agehe(nb_observation),ageheZ(nb_observation),ageft(nb_observation),ageftZ(nb_observation), &
        agearB(nb_observation),agearK(nb_observation),agearM(nb_observation),agearH(nb_observation),observed_fissiontrack_dist(20,nb_observation), &
        predicted_ttpath_temperature(1024,nb_observation),predicted_mean_fissiontrack_length(nb_observation),predicted_std_fissiontrack_dist(nb_observation))
  
  agehe = -9999
  ageheZ = -9999
  ageft = -9999
  ageftZ = -9999
  agearB = -9999
  agearK = -9999
  agearM = -9999
  agearH = -9999
  predicted_mean_fissiontrack_length = -9999
  predicted_std_fissiontrack_dist = -9999

  if (nb_inverted_parameters.eq.0.and.nb_observation_thermochronometers.gt.0) write (13,'(a,64(",",a))') 'SAMPLE','LON','LAT','HEIGHTOBS','HEIGHTPRED', &
        'AHEOBS','AHEPRED','AFTOBS','AFTPRED','ZHEOBS','ZHEPRED','ZFTOBS','ZFTPRED', &
        'KAROBS','KARPRED','BAROBS','BARPRED','MAROBS','MARPRED','HAROBS','HARPRED',& 
        'MFTLOBS','MFTLPRED','DMFTLOBS','DMFTLPRED',&
        'FT01OBS','FT01PRED','FT02OBS','FT02PRED','FT03OBS','FT03PRED','FT04OBS','FT04PRED', &
        'FT05OBS','FT05PRED','FT06OBS','FT06PRED','FT07OBS','FT07PRED','FT08OBS','FT08PRED', &
        'FT09OBS','FT09PRED','FT10OBS','FT10PRED','FT11OBS','FT11PRED','FT12OBS','FT12PRED', &
        'FT13OBS','FT13PRED','FT14OBS','FT14PRED','FT15OBS','FT15PRED','FT16OBS','FT16PRED', &
        'FT17OBS','FT17PRED','FT18OBS','FT18PRED','FT19OBS','FT19PRED','FT20OBS','FT20PRED'

  if (saveTt.and.nb_inverted_parameters.eq.0) open (82,file=run//'/output/TimeTemperaturePaths.csv',status='unknown')
    ageflagp=1

   ! Read some sample characteristic for the prediction of thermochronometric data
    do iobs=1,nb_observation_thermochronometers
      read (7,*) sampleID_array(iobs),dummy,dummy,dummy,dummy,dummy,dummy, &
        dummy,dummy,dummy,dummy,dummy,dummy, &
        dummy,dummy,dummy,dummy,dummy,dummy, &
        (dummy,i=1,20),dummy,observed_mean_fissiontrack_length,observed_std_fissiontrack_dist,grainsize(iobs),ieobs,wobs1,wobs2,wobs3,wobs4,ASize(iobs),AUppm(iobs),& 
        AThppm(iobs),kinFTL_AFT(iobs),kinFTL_AHe(iobs),ZUppm(iobs),ZThppm(iobs),ZSize(iobs)!Maxime
    enddo

    do iobs=1,nb_observation_thermochronometers
      backspace (7)
    enddo

    ! Set kinetic parameters values from input
    rhoST = p%rhoST
    ftlflag = p%FT_code_flag
    kinFTLID = p%Kinetic_FTL_Parameter !Maxime
    Init_FTL_Model = p%Init_FTL_Model !Maxime
    Init_FTL_value = p%Init_FTL_value !Maxime
    D0k = p%D0_KAr
    Eak = p%Ea_KAr
    D0b = p%D0_BAr
    Eab = p%Ea_BAr
    D0m = p%D0_MAr
    Eam = p%Ea_MAr
    D0h = p%D0_HAr
    Eah = p%Ea_HAr

    ! Predict the ages (thermochronometers: Ahe, Aft, zhe, zft, kar, bar, mar, har)
    call calculate_ages (jrec,nb_observation_thermochronometers,nz,400,agehe,ageheZ,ageft,ageftZ,agearK,agearB,agearM,agearH, &
              observed_fissiontrack_dist,predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist,tprevious,ftlflag,ageflag,iproc,nb_inverted_parameters,saveTt,grainsize,&
              ASize,AUppm,AThppm,kinFTL_AFT,kinFTL_AHe,Init_FTL_Model,Init_FTL_value,kinFTLID,rhoST,&
              D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,data_ADAM_array,&
              D0z,Eaz,RDmodelz,ZUppm,ZThppm,ZSize,sampleID_array,EdgeAge,durationHeating,&
              temp_heat,0,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah)  
                       
    if (saveTt) close (82)
        
    ! Save PTT path for all surface nodes, to compute cooling rates - Maxime
      if (saveCr) then
          open (15,file=run//'/output/CoolingRates.csv',status='unknown')
          allocate (ztimep(jrec),ztempp(jrec))
          allocate (memp(jrec,0:nsurf)) 
      do i=1,nsurf
              if (iproc.eq.0.and.nb_inverted_parameters.eq.0) call screen_counter (i,nsurf,0)
              ij=(i-1)*nz+1
        do irec=1,jrec
                  read (1192,rec=irec) ztimep(irec), (zjunkp, k=1, i-1), ztempp(irec)
        enddo
              timenowp=ztimep(jrec)
              ztimep=ztimep-timenowp
              memp(:,i)=ztempp
              memp(:,0)=ztimep
            enddo
             
            do ij=1,jrec
              write (15,'(g12.6,100000(",",g12.6))') (memp(ij,i),i=0,nsurf)
            enddo
      deallocate (ztimep,ztempp)
      close (15)
      close (1192) !Maxime
        endif
       
    ! compute misfit for ages
    nmisfit1 = 0
    misfit1 = 0.
    misfitAHE = 0.
    nmisfitAHE = 0
    misfitAFT = 0.
    nmisfitAFT = 0
    misfitZHE = 0.
    nmisfitZHE = 0
    misfitZFT = 0.
    nmisfitZFT = 0
    misfitKAR = 0.
    nmisfitKAR = 0
    misfitBAR = 0.
    nmisfitBAR = 0
    misfitMAR = 0.
    nmisfitMAR = 0
    misfitHAR = 0.
    nmisfitHAR = 0
    misfitMFTL = 0.
    nmisfitMFTL = 0
    misfitDMFTL = 0.
    misfitres = 0.
    LL_ThL = 0.
    LL_OSL = 0.
    LL_ESR = 0.
    LL_AHE = 0.
    LL_AFT = 0.
    LL_ZHE = 0.
    LL_ZFT = 0.
    LL_KAR = 0.
    LL_BAR = 0.
    LL_MAR = 0.
    LL_HAR = 0.
    LL_MFTL = 0.
    LL_DMFTL = 0.
    LL_total = 0.
    
    ! ------------------------------------------------------------------------------------------------
    ! Read observed thermocrhonological ages
    ! ------------------------------------------------------------------------------------------------  
    do iobs=1,nb_observation_thermochronometers
      ! Read observed ages with errors
      read (7,*) sampleID,xlonobs,xlatobs,ageheobs,dageheobs,ageftobs,dageftobs, & ! By Xav
          ageheZobs,dageheZobs,ageftZobs,dageftZobs,agearKobs,dagearKobs, &
          agearBobs,dagearBobs,agearMobs,dagearMobs,agearHobs,dagearHobs, &
          tlobs,observed_sample_elevation,observed_mean_fissiontrack_length,observed_std_fissiontrack_dist,dummy,ieobs,wobs1,wobs2,wobs3,wobs4   ! By Xav
      ! Observed elevation on input DEM
      hei(iobs)= real(wobs1*zsurf(iconsurf(1,ieobs)) &
          +wobs2*zsurf(iconsurf(2,ieobs)) &
          +wobs3*zsurf(iconsurf(3,ieobs)) &
          +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      if (observed_sample_elevation.lt.0.0) then
        hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation)), kind=sp)
      endif
      lonobs(iobs)= real(xlonobs, kind=sp)
      latobs(iobs)= real(xlatobs, kind=sp)
      if (ageheobs.gt.0.) then
        nhe=nhe+1
        ahepreg(nhe)=agehe(iobs)
        aheoreg(nhe)=ageheobs
        hheoreg(nhe)=hei(iobs)
      endif
      if (ageftobs.gt.0.) then
        nft=nft+1
        aftpreg(nft)=ageft(iobs)
        aftoreg(nft)=ageftobs
        hftoreg(nft)=hei(iobs)
      endif
      if (ageheZobs.gt.0.) then
        nheZ=nheZ+1
        aheZpreg(nheZ)=ageheZ(iobs)
        aheZoreg(nheZ)=ageheZobs
        hheZoreg(nheZ)=hei(iobs)
      endif
      if (ageftZobs.gt.0.) then
        nftZ=nftZ+1
        aftZpreg(nftZ)=ageftZ(iobs)
        aftZoreg(nftZ)=ageftZobs
        hftZoreg(nftZ)=hei(iobs)
      endif
      if (agearKobs.gt.0.) then
        narK=narK+1
        aarKpreg(narK)=agearK(iobs)
        aarKoreg(narK)=agearKobs
        harKoreg(narK)=hei(iobs)
      endif
      if (agearBobs.gt.0.) then
        narB=narB+1
        aarBpreg(narB)=agearB(iobs)
        aarBoreg(narB)=agearBobs
        harBoreg(narB)=hei(iobs)
      endif
      if (agearMobs.gt.0.) then
        narM=narM+1
        aarMpreg(narM)=agearM(iobs)
        aarMoreg(narM)=agearMobs
        harMoreg(narM)=hei(iobs)
      endif
      if (agearHobs.gt.0.) then
        narH=narH+1
        aarHpreg(narH)=agearH(iobs)
        aarHoreg(narH)=agearHobs
        harHoreg(narH)=hei(iobs)
      endif
      
      hpreg(iobs)=hei(iobs)
      ! Write observed and predicted ages
      if (p%lon0.lt.0) xlonobs = xlonobs - 360 
      if (nb_inverted_parameters.eq.0.and.nb_observation_thermochronometers.gt.0) write (13,'(A,",",g12.6,63(",",g12.6))') trim(sampleID),xlonobs,xlatobs,observed_sample_elevation,hei(iobs), &
            ageheobs,agehe(iobs),ageftobs,ageft(iobs),ageheZobs,ageheZ(iobs), &
            ageftZobs,ageftZ(iobs), &
            agearKobs,agearK(iobs),agearBobs,agearB(iobs),agearMobs,agearM(iobs),agearHobs,agearH(iobs),&
            observed_mean_fissiontrack_length,predicted_mean_fissiontrack_length(iobs),observed_std_fissiontrack_dist,predicted_std_fissiontrack_dist(iobs),(tlobs(i),observed_fissiontrack_dist(i,iobs),i=1,20)
              
      ! ------------------------------------------------------------------------------------------------
      ! Compute misfit for each thermochronometer
      ! ------------------------------------------------------------------------------------------------

      datafit = 0
      misfitflag = p%misfit_function
      error_pred = real(p%error_predictions, kind=sp)
      ! AHE
      if (ageheobs.gt.0.) then
          call misfit_calculation (misfitflag,ageheobs,agehe(iobs),dageheobs,misfitres,error_pred,datafit)
          misfitAHE = misfitAHE+misfitres
          misfit1=misfit1+misfitres
          call LL_calculation (misfitflag,ageheobs,agehe(iobs),dageheobs,LL_results,error_pred)
          LL_AHE = LL_AHE + LL_results
          nmisfit1=nmisfit1+1
          nmisfitAHE = nmisfitAHE +1
      endif
          ! AFT
      if (ageftobs.gt.0.) then
          call misfit_calculation (misfitflag,ageftobs,ageft(iobs),dageftobs,misfitres,error_pred,datafit)
          misfitAFT=misfitAFT+misfitres
          misfit1=misfit1+misfitres
          call LL_calculation (misfitflag,ageftobs,ageft(iobs),dageftobs,LL_results,error_pred)
          LL_AFT = LL_AFT + LL_results
          nmisfitAFT = nmisfitAFT +1
          nmisfit1=nmisfit1+1
          ! on MFTL ?
          if (ageflag(9).eq.1.and.observed_mean_fissiontrack_length.gt.0.) then
        ! print *, 'MFTL obs = ', observed_mean_fissiontrack_length, observed_std_fissiontrack_dist, predicted_mean_fissiontrack_length(iobs)+1e-6, predicted_std_fissiontrack_dist(iobs)
            MFTL_unc = real(p%MFTL_error) * real(observed_mean_fissiontrack_length)
            MFTL_std_unc = real(p%MFTL_std_error) * real(observed_std_fissiontrack_dist)
            call misfit_calculation (misfitflag,real(observed_mean_fissiontrack_length),real(predicted_mean_fissiontrack_length(iobs))+1e-6,&
                                          MFTL_unc,misfitres,error_pred,datafit)
            misfitMFTL=misfitMFTL+misfitres
            misfit1=misfit1+misfitres
           call misfit_calculation (misfitflag,real(observed_std_fissiontrack_dist),real(predicted_std_fissiontrack_dist(iobs))+1e-6,&
                                          MFTL_std_unc,misfitres,error_pred,datafit)
            misfitDMFTL=misfitDMFTL+misfitres
            misfit1=misfit1+misfitres
            nmisfitMFTL = nmisfitMFTL + 1
                
                call LL_calculation (misfitflag,real(observed_mean_fissiontrack_length),real(predicted_mean_fissiontrack_length(iobs))+1e-6,&
                                       MFTL_unc,LL_results,error_pred)
                LL_MFTL = LL_MFTL + LL_results
                call LL_calculation (misfitflag,real(observed_std_fissiontrack_dist),real(predicted_std_fissiontrack_dist(iobs))+1e-6,&
                                         MFTL_std_unc,LL_results,error_pred)
                LL_DMFTL = LL_DMFTL + LL_results
                nmisfit1=nmisfit1+2
              endif
      endif
          !ZHE
      if (ageheZobs.gt.0.) then
        call misfit_calculation (misfitflag,ageheZobs,ageheZ(iobs),dageheZobs,misfitres,error_pred,datafit)
        misfitZHE=misfitZHE+misfitres
        misfit1=misfit1+misfitres
        call LL_calculation (misfitflag,ageheZobs,ageheZ(iobs),dageheZobs,LL_results,error_pred)
        LL_ZHE = LL_ZHE + LL_results
        nmisfit1=nmisfit1+1
        nmisfitZHE = nmisfitZHE +1
      endif
      !ZFT
      if (ageftZobs.gt.0.) then
        call misfit_calculation (misfitflag,ageftZobs,ageftZ(iobs),dageftZobs,misfitres,error_pred,datafit)
        misfitZFT=misfitZFT+misfitres
        misfit1=misfit1+misfitres
        call LL_calculation (misfitflag,ageftZobs,ageftZ(iobs),dageftZobs,LL_results,error_pred)
        LL_ZFT = LL_ZFT + LL_results
        nmisfit1=nmisfit1+1
        nmisfitZFT = nmisfitZFT +1
      endif
      ! KAR
      if (agearKobs.gt.0.) then
        call misfit_calculation (misfitflag,agearKobs,agearK(iobs),dagearKobs,misfitres,error_pred,datafit)
        misfitKAR=misfitKAR+misfitres
        misfit1=misfit1+misfitres
        call LL_calculation (misfitflag,agearKobs,agearK(iobs),dagearKobs,LL_results,error_pred)
        LL_KAR = LL_KAR + LL_results
        nmisfit1=nmisfit1+1
        nmisfitKAR = nmisfitKAR +1
      endif
      if (agearBobs.gt.0.) then
        call misfit_calculation (misfitflag,agearBobs,agearB(iobs),dagearBobs,misfitres,error_pred,datafit)
        misfitBAR=misfitBAR+misfitres
        misfit1=misfit1+misfitres
        call LL_calculation (misfitflag,agearBobs,agearB(iobs),dagearBobs,LL_results,error_pred)
        LL_BAR = LL_BAR + LL_results
        nmisfit1=nmisfit1+1
        nmisfitBAR = nmisfitBAR +1
      endif
      if (agearMobs.gt.0.) then
        call misfit_calculation (misfitflag,agearMobs,agearM(iobs),dagearMobs,misfitres,error_pred,datafit)
        misfitMAR=misfitMAR+misfitres
        misfit1=misfit1+misfitres
        call LL_calculation (misfitflag,agearMobs,agearM(iobs),dagearMobs,LL_results,error_pred)
        LL_MAR = LL_MAR + LL_results
        nmisfit1=nmisfit1+1
        nmisfitMAR = nmisfitMAR +1
      endif
      if (agearHobs.gt.0.) then
        call misfit_calculation (misfitflag,agearHobs,agearH(iobs),dagearHobs,misfitres,error_pred,datafit)
        misfitHAR=misfitHAR+misfitres
        misfit1=misfit1+misfitres
        call LL_calculation (misfitflag,agearHobs,agearH(iobs),dagearHobs,LL_results,error_pred)
        LL_HAR = LL_HAR + LL_results
        nmisfit1=nmisfit1+1
        nmisfitHAR = nmisfitHAR +1
      endif
        
      !############### Misfit for Track length distribution ##############################
      nmisfit1a=0
      misfit1a=0.
      if (tlobs(1).gt.-1.d-3) then
        do j=1,20
          misfit1a= real(misfit1a+(tlobs(j)-observed_fissiontrack_dist(j,iobs))**2, kind=sp)
          nmisfit1a=nmisfit1a+1
        enddo
      endif
    enddo

    LL_total = LL_AHE + LL_AFT + LL_ZHE + LL_ZFT + LL_KAR + LL_MAR + LL_BAR + LL_HAR + LL_MFTL + LL_DMFTL

    ! ------------------------------------------------------------------------------------------------
    ! Misfit calculation for age-elevation relationships
    ! ------------------------------------------------------------------------------------------------
    ! if the flag mftflag is set, misfit1 is replaced by a misfit on the slope of the age-elevation relationship for each chronometer

    if (mftflag.eq.1) then
      nmisfit1=0
      misfit1=0.
      if (nhe.gt.1) call regression (aheoreg,hheoreg,nhe,aheom,hheom,heoi,heos)
      if (nft.gt.1) call regression (aftoreg,hftoreg,nft,aftom,hftom,ftoi,ftos)
      if (nheZ.gt.1) call regression (aheZoreg,hheZoreg,nheZ,aheZom,hheZom,heZoi,heZos)
      if (nftZ.gt.1) call regression (aftZoreg,hftZoreg,nftZ,aftZom,hftZom,ftZoi,ftZos)
      if (narK.gt.1) call regression (aarKoreg,harKoreg,narK,aarKom,harKom,arKoi,arKos)
      if (narB.gt.1) call regression (aarBoreg,harBoreg,narB,aarBom,harBom,arBoi,arBos)
      if (narM.gt.1) call regression (aarMoreg,harMoreg,narM,aarMom,harMom,arMoi,arMos)
      if (narH.gt.1) call regression (aarHoreg,harHoreg,narH,aarHom,harHom,arHoi,arHos)
      if (nb_observation.gt.1) call regression (ahepreg,hpreg,nb_observation,ahepm,hhepm,hepi,heps)
      if (nb_observation.gt.1) call regression (aftpreg,hpreg,nb_observation,aftpm,hftpm,ftpi,ftps)
      if (nb_observation.gt.1) call regression (aheZpreg,hpreg,nb_observation,aheZpm,hheZpm,heZpi,heZps)
      if (nb_observation.gt.1) call regression (aftZpreg,hpreg,nb_observation,aftZpm,hftZpm,ftZpi,ftZps)
      if (nb_observation.gt.1) call regression (aarKpreg,hpreg,nb_observation,aarKpm,harKpm,arKpi,arKps)
      if (nb_observation.gt.1) call regression (aarBpreg,hpreg,nb_observation,aarBpm,harBpm,arBpi,arBps)
      if (nb_observation.gt.1) call regression (aarMpreg,hpreg,nb_observation,aarMpm,harMpm,arMpi,arMps)
      if (nb_observation.gt.1) call regression (aarHpreg,hpreg,nb_observation,aarHpm,harHpm,arHpi,arHps)
      misfit = 9999.d0
      if (nhe.gt.1) then
        misfitAHE = real(misfitAHE+(abs(heos-heps)**2/abs(heos)**2+abs(aheom-ahepm)**2/abs(aheom)**2), kind=sp)
        misfit1= real(misfit1+(abs(heos-heps)**2/abs(heos)**2+abs(aheom-ahepm)**2/abs(aheom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
      if (nft.gt.1) then
        misfitAFT = real(misfitAFT+(abs(ftos-ftps)**2/abs(ftos)**2+abs(aftom-aftpm)**2/abs(aftom)**2), kind=sp)
        misfit1=real(misfit1+(abs(ftos-ftps)**2/abs(ftos)**2+abs(aftom-aftpm)**2/abs(aftom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
      if (nheZ.gt.1) then
        misfitZHE = real(misfitZHE+(abs(heZos-heZps)**2/abs(heZos)**2+abs(aheZom-aheZpm)**2/abs(aheZom)**2), kind=sp)
        misfit1=real(misfit1+(abs(heZos-heZps)**2/abs(heZos)**2+abs(aheZom-aheZpm)**2/abs(aheZom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
      if (nftZ.gt.1) then
        misfitZFT = real(misfitZFT+(abs(ftZos-ftZps)**2/abs(ftZos)**2+abs(aftZom-aftZpm)**2/abs(aftZom)**2), kind=sp)
        misfit1=real(misfit1+(abs(ftZos-ftZps)**2/abs(ftZos)**2+abs(aftZom-aftZpm)**2/abs(aftZom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
      if (narK.gt.1) then
        misfitKAR = real(misfitKAR+(abs(arKos-arKps)**2/abs(arKos)**2+abs(aarKom-aarKpm)**2/abs(aarKom)**2), kind=sp)
        misfit1=real(misfit1+(abs(arKos-arKps)**2/abs(arKos)**2+abs(aarKom-aarKpm)**2/abs(aarKom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
      if (narB.gt.1) then
        misfitBAR = real(misfitBAR+(abs(arBos-arBps)**2/abs(arBos)**2+abs(aarBom-aarBpm)**2/abs(aarBom)**2), kind=sp)
        misfit1=real(misfit1+(abs(arBos-arBps)**2/abs(arBos)**2+abs(aarBom-aarBpm)**2/abs(aarBom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
      if (narM.gt.1) then
        misfitMAR = real(misfitMAR+(abs(arMos-arMps)**2/abs(arMos)**2+abs(aarMom-aarMpm)**2/abs(aarMom)**2), kind=sp)
        misfit1=real(misfit1+(abs(arMos-arMps)**2/abs(arMos)**2+abs(aarMom-aarMpm)**2/abs(aarMom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
      if (narH.gt.1) then
        misfitHAR = real(misfitHAR+(abs(arHos-arHps)**2/abs(arHos)**2+abs(aarHom-aarHpm)**2/abs(aarHom)**2), kind=sp)
        misfit1=real(misfit1+(abs(arHos-arHps)**2/abs(arHos)**2+abs(aarHom-aarHpm)**2/abs(aarHom)**2), kind=sp)
        nmisfit1=nmisfit1+2
      endif
    endif
    ! ------------------------------------------------------------------------------------------------
    ! End misfit calculation for age-elevation relationships
    ! ------------------------------------------------------------------------------------------------

    if (nb_inverted_parameters.eq.0.and.nb_observation_thermochronometers.gt.0) close (13)

    ! ------------------------------------------------------------------------------------------------
    ! Compute misfit for observed thermal histories (if provided)
    ! ------------------------------------------------------------------------------------------------

    if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) then
      open (13,file=run//'/output/CompareTT.csv',status='unknown')
      write (13,'(a,4(",",a))') 'LON','LAT','TIME','TEMP','TEMPPRED'
    endif

    nb_tt_paths=0
    do iobs=nb_observation_thermochronometers+1,nb_observation_thermochronometers+nb_observation_tt_paths
      read (7,*) xlonobs,xlatobs,nb_tt_paths(iobs),(ttpath_time(j,iobs),ttpath_temperature(j,iobs),errortemphist(j,iobs),j=1,nb_tt_paths(iobs)), &
                   observed_sample_elevation,ieobs,wobs1,wobs2,wobs3,wobs4   ! By Xav
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                 +wobs2*zsurf(iconsurf(2,ieobs)) &
                 +wobs3*zsurf(iconsurf(3,ieobs)) &
                 +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) *1000.
      if (observed_sample_elevation.lt.0.0) then
        hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation)), kind=sp)
      endif
      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo

    call calculate_ttpath (jrec,nb_observation,nz,400,nb_tt_paths,ttpath_time,predicted_ttpath_temperature,iproc,nb_inverted_parameters)

    nmisfit2 = 0
    misfit2 = 0.
    do iobs=nb_observation_thermochronometers+1,nb_observation_thermochronometers+nb_observation_tt_paths
      if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) write (13,'(g15.9,",",g15.9)') lonobs(iobs),latobs(iobs)
      do j=1,nb_tt_paths(iobs)
        if (predicted_ttpath_temperature(j,iobs).gt.-9998.d0) then
          call misfit_calculation (misfitflag,ttpath_temperature(j,iobs),predicted_ttpath_temperature(j,iobs),errortemphist(j,iobs),misfitres,&
                                    error_pred,datafit)
          misfit2=misfit2+misfitres
          nmisfit2=nmisfit2+1
        endif
        if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) write (13,'(g15.9,2(",",g15.9))') ttpath_time(j,iobs),ttpath_temperature(j,iobs),predicted_ttpath_temperature(j,iobs)
      enddo
    enddo

    if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) close (13)

    ! ------------------------------------------------------------------------------------------------
    ! Compute misfit for 43He thermochronometers (if provided)
    ! ------------------------------------------------------------------------------------------------

    if (nb_inverted_parameters.eq.0.and.nb_observation_he43.gt.0) then
      open (133,file=run//'/output/Compare43HE.csv',status='unknown')
      write (133,'(128(a,","))') 'SAMPLE','AGE43OBS','AGE43PRED','RELEASED',&
      'RELEASEDPRED','AGERELEASED','AGERELEASEDPRED','ARELEJEC'
    endif

    nb_heatingsteps=0
    ! Loop over 4He/3He data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43
      read (7,*) sampleID_array(iobs),xlonobs,xlatobs,size43He_array(iobs),age43He(iobs),dage43He(iobs),nb_heatingsteps(iobs), &
                  Uppm43_array(iobs),Thppm43_array(iobs),rmr043_array(iobs),(theating(j,iobs),duration(j,iobs),released(j,iobs), &
                  dreleased(j,iobs),agereleased(j,iobs),dagereleased(j,iobs),j=1,nb_heatingsteps(iobs)), &
                   observed_sample_elevation,ieobs,wobs1,wobs2,wobs3,wobs4   ! By Xav and Maxime added Uppm43 and Thppm43
      
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                 +wobs2*zsurf(iconsurf(2,ieobs)) &
                 +wobs3*zsurf(iconsurf(3,ieobs)) &
                 +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      if (observed_sample_elevation.lt.0.0) then
        hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation)), kind=sp)
      endif

      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo
    allocate (time43He(jrec,nb_observation),temperature43He(jrec,nb_observation))
    ! Extract Tt path at sample location
    call extract_ttpath (jrec,nb_observation,nz,400,time43He,temperature43He,iproc,nb_inverted_parameters)

    nmisfit3 = 0
    misfit3 = 0.
    nmisfit3a = 0
    misfit3a = 0.
    ! Loop over 4He/3He data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43
      nb_heating = nb_heatingsteps(iobs) 
      allocate (releasedp(nb_heating),agereleasedp(nb_heating),He43_Ejec(nb_heating),ageTimeAHe(jrec))
      rmr043 = rmr043_array(iobs)
      size43He = size43He_array(iobs)
      Thppm43 = Thppm43_array(iobs)
      Uppm43 = Uppm43_array(iobs)
      kinFTL_AHe = p%Kinetic_FTL_Parameter_value_AHe
      if (ageflag(1).eq.1) then ! If AHe prediction
          He43_inv_flag = p%He43_inv_flag
          He43_flag = p%He43_flag

          call Compute_rmr0(rmr043, kinFTLID)
          ! print *, 'print values'
          ! print *, age43He(iobs), dage43He(iobs)
          ! print *, rmr043
          ! print *, size43He
          ! print *, Thppm43
          ! print *, Uppm43
          ! print *, jrec, nb_heating
          ! print *, 'end print values'
          call Hediff(time43He(:,iobs), temperature43He(:,iobs), jrec, duration(1:nb_heating,iobs), &
                theating(1:nb_heating,iobs), nb_heating,age43Hep, size43He, Alpha_Ejec_Flag,&
                RDmodel,Uppm43,Thppm43,D0_spec,Ea_spec,rmr043,ageTimeAHe,He43_flag,agereleasedp,releasedp,&
                He43_Ejec,agereleased(1:nb_heating,iobs),released(1:nb_heating,iobs),&
                He43_inv_flag,data_ADAM_array,1,0)
      else ! Farley et al. (2000)
          call Diffusion1D (time43He(1,iobs),temperature43He(1,iobs),jrec,theating(1,iobs),duration(1,iobs),nb_heating, &
                          age43Hep,releasedp,agereleasedp,size43He)
      endif !Maxime     
     
      ! If want to calculate misfit on Normalized step age, compute step age
      if (He43_inv_flag.eq.1) then 
        allocate (StepAgeObs(nb_heating),StepAgePred(nb_heating),relError(nb_heating))
        do i=1,nb_heating
          StepAgeObs(i) = agereleased(i,iobs)/He43_Ejec(i)*age43He(iobs)
          StepAgePred(i) = agereleasedp(i)/He43_Ejec(i)*age43Hep
          relError(i) = dagereleased(i,iobs)/agereleased(i,iobs)
        enddo
        maxStepAgeObs = maxval(StepAgeObs(:))
        maxStepAgePred = maxval(StepAgePred(:))
      endif
          
      ! Compute misfit for each heating step
      ! open (71,file=run//'/NA/He43.csv',status='old',position='append', action='write')
      do i=1,nb_heating
        if (He43_inv_flag.eq.0) then ! Compute misfit on Rstep/Rbulk spectrum
          call misfit_calculation_DP (misfitflag,agereleasedp(i),agereleased(i,iobs),dagereleased(i,iobs),&
                                            real(misfitres, kind=dp))
        elseif (He43_inv_flag.eq.1) then ! Compute misfit on normalized step age
          StepAgeObs(i) = StepAgeObs(i)/age43He(iobs)
          StepAgePred(i) = StepAgePred(i)/age43Hep
          relError(i) = relError(i)*StepAgeObs(i)
          call misfit_calculation_DP (misfitflag,StepAgePred(i),StepAgeObs(i),relError(i),real(misfitres, kind=dp))
        endif
        misfitres = real(misfitres, kind=sp)
        misfit3=misfit3+misfitres
        nmisfit3=nmisfit3+1
        if (nb_inverted_parameters.eq.0.and.nb_observation_he43.gt.0) write (133,'(a,7(",",g12.6))') trim(sampleID_array(iobs)),age43He(iobs),age43Hep,&
                    released(i,iobs),releasedp(i), agereleased(i,iobs),agereleasedp(i),He43_Ejec(i)
        
        ! write (71,'(a,7(",",g12.6))') trim(sampleID_array(iobs)),age43He(iobs),age43Hep,&
        !             released(i,iobs),releasedp(i), agereleased(i,iobs),agereleasedp(i),He43_Ejec(i)
        
      enddo
      ! close (71)
        
      if (He43_inv_flag.eq.1) then
        deallocate (StepAgeObs,StepAgePred,relError)
      endif

      deallocate (releasedp,agereleasedp,He43_Ejec,ageTimeAHe)
    enddo

    deallocate (time43He,nb_heatingsteps,temperature43He,duration,theating)


    
    if (nb_inverted_parameters.eq.0.and.nb_observation_he43.gt.0) close (133)

    ! ------------------------------------------------------------------------------------------------
    ! Compute misfit for Thermo-luminescence (if provided)
    ! ------------------------------------------------------------------------------------------------

    if (nb_inverted_parameters.eq.0.and.nb_observation_tl.gt.0) then
      open (134,file=run//'/output/CompareTL.csv',status='unknown')
      write (134,'(A,6(",",a))') 'SAMPLE','LON','LAT','OBSERVED_SAMPLE_ELEVATION','HEIGHTPRED','NNOBS','NNPRED'
    endif

   
    ! Loop over TL data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl
      read (7,*) sampleID_array(iobs),xlonobs,xlatobs, &
                sample_dose_rate(iobs),d0(iobs),grain_radius(iobs),trap_depth(iobs), &
                logs(iobs),b(iobs),logrho(iobs),tc_signal_nn(iobs),tc_signal_nn_uncertainty(iobs), &
                observed_sample_elevation_tc(iobs),ieobs,wobs1,wobs2,wobs3,wobs4   ! By Xav
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                  +wobs2*zsurf(iconsurf(2,ieobs)) &
                  +wobs3*zsurf(iconsurf(3,ieobs)) &
                  +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      if (observed_sample_elevation_tc(iobs).lt.0.0) then
          hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation_tc(iobs))), kind=sp)
      endif
      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo

    allocate (timeTSL(jrec,nb_observation),temperatureTSL(jrec,nb_observation),nnf_array(jrec,nb_observation))
    call extract_ttpath (jrec,nb_observation,nz,400,timeTSL,temperatureTSL,iproc,nb_inverted_parameters)
      
    misfit4 = 0.
    nmisfit4 = 0
    ! Loop over TL data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl
      ! Calculate n/N or age
          if (p%TL_Model.eq.0) then
               call GOK_FAD_model (timeTSL(:,iobs), temperatureTSL(:,iobs), jrec, sample_dose_rate(iobs), d0(iobs), &
                grain_radius(iobs),trap_depth(iobs),logs(iobs),b(iobs),logrho(iobs),b(iobs), nnf_array, nnf_array, nb_observation, iobs)
          !!! To change b(iobs) to imax and nnf_array to age_array!!!!
          endif
          nnf = real(nnf_array(jrec,iobs), kind=sp)
          error_pred = real(p%error_predictions, kind=sp)
      ! Calculate misfit
      call misfit_calculation (misfitflag,tc_signal_nn(iobs),nnf,tc_signal_nn_uncertainty(iobs),misfitres,error_pred,datafit)
      misfit4=misfit4+misfitres
      nmisfit4=nmisfit4+1
      if (nb_inverted_parameters.eq.0.and.nb_observation_tl.gt.0) write (134,'(a,6(",",g15.9))') & 
          trim(sampleID_array(iobs)),lonobs(iobs),latobs(iobs),observed_sample_elevation_tc(iobs),hei(iobs),tc_signal_nn(iobs),nnf
    enddo

        ! Write time evolution of n/N
        line = ''
        if (nb_inverted_parameters.eq.0.and.nb_observation_tl.gt.0) then
          open (14,file=run//'/output/TLTime.csv',status='unknown')
          write (line,'(A,1023(",",a))') 'TIME',(trim(sampleID_array(k)),&
                    k=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl)
          write (14,'(a)') line(:len(trim(line))-1) 
          do i=1,jrec
              write (line,'(g12.6,1023(",",g12.6))') timeTSL(i,1), (nnf_array(i,iobs),&
                         iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl)
              write (14,'(a)') line(:len(trim(line))-1)
          enddo
          close (14)
        endif
        
            
    deallocate (timeTSL,temperatureTSL,nnf_array)

    if (nb_inverted_parameters.eq.0.and.nb_observation_tl.gt.0) close (134)


    ! ------------------------------------------------------------------------------------------------
    ! Compute misfit for OSL (if provided)
    ! ------------------------------------------------------------------------------------------------

    if (nb_inverted_parameters.eq.0.and.nb_observation_osl.gt.0) then
      open (135,file=run//'/output/CompareOSL.csv',status='unknown')
      write (135,'(A,6(",",a))') 'SAMPLE','LON','LAT','OBSERVED_SAMPLE_ELEVATION','HEIGHTPRED','OSLOBS','OSLPRED'
    endif
        
        allocate (ageOSLf(nb_observation))
        ageOSLf(:) = -9999
    
    ! Loop over OSL data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl
      read (7,*) sampleID_array(iobs),xlonobs,xlatobs, &
                sample_dose_rate(iobs),d0(iobs),trap_depth(iobs), &
                logs(iobs),logrho(iobs),eu(iobs),tc_signal_nn(iobs),tc_signal_nn_uncertainty(iobs),a_coef(iobs),imax(iobs), &
                observed_sample_elevation_tc(iobs),ieobs,wobs1,wobs2,wobs3,wobs4
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                +wobs2*zsurf(iconsurf(2,ieobs)) &
                +wobs3*zsurf(iconsurf(3,ieobs)) &
                +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      if (observed_sample_elevation_tc(iobs).lt.0.0) then
          hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation_tc(iobs))), kind=sp)
      endif
      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo
  
    allocate (timeOSL(jrec,nb_observation),temperatureOSL(jrec,nb_observation),nnf_array(jrec,nb_observation),ageOSL_array(jrec,nb_observation))
    call extract_ttpath (jrec,nb_observation,nz,400,timeOSL,temperatureOSL,iproc,nb_inverted_parameters)
  
    misfit5 = 0.
    nmisfit5 = 0
        ageOSL_array = 0.
        counter = 0
    ! Lopp over OSL data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl
          counter = counter +1
      ! Compute n/N or ages
          if (p%OSL_Model.eq.0) then

            call SSE_BTS_FAD_model (timeOSL(:,iobs), temperatureOSL(:,iobs), jrec,ageOSL_array,&
                                     sample_dose_rate(iobs), d0(iobs),trap_depth(iobs),logs(iobs),logrho(iobs),&
                                     eu(iobs),nnf_array,imax(iobs), nb_observation, iobs)

          elseif (p%OSL_Model.eq.1) then
            call GOK_Gauss_FAD_model (timeOSL(:,iobs), temperatureOSL(:,iobs), jrec,ageOSL_array,&
                                       sample_dose_rate(iobs), d0(iobs), logs(iobs),trap_depth(iobs), eu(iobs),&
                                       logrho(iobs),a_coef(iobs),imax(iobs),nnf_array, nb_observation, iobs)

      elseif (p%OSL_Model.eq.2) then ! GOK Fad model - eu is gok_b
            call GOK_FAD_model (timeOSL(:,iobs), temperatureOSL(:,iobs), jrec, sample_dose_rate(iobs), d0(iobs),&
                                a_coef(iobs), trap_depth(iobs),logs(iobs),  eu(iobs), logrho(iobs), imax(iobs),&
                                nnf_array, ageOSL_array, nb_observation, iobs)
      
      elseif (p%OSL_Model.eq.3) then ! Gauss FAD model (to test)
        call SSE_Gauss_FAD_model (timeOSL(:,iobs), temperatureOSL(:,iobs), jrec, ageOSL_array,&
                                  sample_dose_rate(iobs), d0(iobs), logs(iobs),trap_depth(iobs), eu(iobs), logrho(iobs),&
                                  imax(iobs),nnf_array,nb_observation, iobs)

          endif
          ageOSLf(counter) = real(ageOSL_array(jrec,iobs), kind=sp)
          nnf = real(nnf_array(jrec,iobs), kind=sp)
          error_pred = real(p%error_predictions, kind=sp)
          
          OSLmisfitTarget = p%OSL_misfit_Target
          if (OSLmisfitTarget.eq.0) then ! calculate misfit on Age
                    call misfit_calculation (misfitflag,tc_signal_nn(iobs),ageOSLf(counter),tc_signal_nn_uncertainty(iobs),misfitres,error_pred,datafit) ! Use Ages
                else ! Calculate misfit on n/N values
                    call misfit_calculation (misfitflag,tc_signal_nn(iobs),nnf,tc_signal_nn_uncertainty(iobs),misfitres,error_pred,datafit) ! use n/N value
                    ageOSLf(counter) = nnf
            endif
            misfit5=misfit5+misfitres
            nmisfit5=nmisfit5+1
                
      if (nb_inverted_parameters.eq.0.and.nb_observation_osl.gt.0) write (135,'(a,6(",",g15.9))') & 
        trim(sampleID_array(iobs)),lonobs(iobs),latobs(iobs),observed_sample_elevation_tc(iobs),hei(iobs),tc_signal_nn(iobs),ageOSLf(counter)
    enddo
         
        ! Write time evolution of n/N
        line = ''
        if (nb_inverted_parameters.eq.0.and.nb_observation_osl.gt.0) then
          open (14,file=run//'/output/OSLTime.csv',status='unknown')
          write (line,'(A,1023(",",a))') 'TIME',(trim(sampleID_array(k)),k=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,&
                                            nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl)
          write (14,'(a)') line(:len(trim(line))-1) 
          do i=1,jrec
            if (OSLmisfitTarget.eq.0) then ! calculate misfit on Age
                  write (line,'(g12.6,1023(",",g12.6))') timeOSL(i,1), (ageOSL_array(i,iobs),&
                                iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl)
            else ! Calculate misfit on n/N values
                  write (line,'(g12.6,1023(",",g12.6))') timeOSL(i,1), (nnf_array(i,iobs),&
                                iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl)
            endif       
            write (14,'(a)') line(:len(trim(line))-1)
          enddo
          close (14)
        endif
        
  
    deallocate (timeOSL,temperatureOSL,nnf_array)
  
    if (nb_inverted_parameters.eq.0.and.nb_observation_osl.gt.0) close (135)
        


    ! ------------------------------------------------------------------------------------------------
    ! Compute misfit for ESR (if provided)
    ! ------------------------------------------------------------------------------------------------

    if (nb_inverted_parameters.eq.0.and.nb_observation_esr.gt.0) then
      open (136,file=run//'/output/CompareESR.csv',status='unknown')
      write (136,'(A,6(",",a))') 'SAMPLE','LON','LAT','OBSERVED_SAMPLE_ELEVATION','HEIGHTPRED','ESROBS','ESRPRED'
    endif
        allocate (ageESRf(nb_observation))
        ageESRf(:) = -9999

    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr
        read (7,*) sampleID_array(iobs),xlonobs,xlatobs, &
                  sample_dose_rate(iobs),d0(iobs), &
                  logs(iobs),trap_depth(iobs),sigmaet(iobs),tc_signal_nn(iobs),tc_signal_nn_uncertainty(iobs),GOK_a(iobs),GOK_b(iobs),imax(iobs), &
                  observed_sample_elevation_tc(iobs),ieobs,wobs1,wobs2,wobs3,wobs4  
        hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                +wobs2*zsurf(iconsurf(2,ieobs)) &
                +wobs3*zsurf(iconsurf(3,ieobs)) &
                +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
        if (observed_sample_elevation_tc(iobs).lt.0.0) then
          hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation_tc(iobs))), kind=sp)
        endif
        lonobs(iobs)=real(xlonobs, kind=sp)
        latobs(iobs)=real(xlatobs, kind=sp)
    enddo           
          
    allocate (timeESR(jrec,nb_observation),temperatureESR(jrec,nb_observation),nnf_array(jrec,nb_observation),ageESR_array(jrec,nb_observation))
    call extract_ttpath (jrec,nb_observation,nz,400,timeESR,temperatureESR,iproc,nb_inverted_parameters)
    
    misfit6 = 0.
    nmisfit6 = 0
    ageESR_array = 0.
    counter = 0
    ! loop over data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr
      counter = counter +1

      ! Calculate ESR n/N or age
      if (p%ESR_Model.eq.0) then ! SSE_Gauss
        call SSE_Gauss_model (timeESR(:,iobs), temperatureESR(:,iobs), jrec, sample_dose_rate(iobs), d0(iobs),&
        logs(iobs),trap_depth(iobs),sigmaet(iobs),imax(iobs),nnf_array,ageESR_array, nb_observation, iobs)

      elseif (p%ESR_Model.eq.1) then ! GOK-GOK
        call GOK_model (timeESR(:,iobs), temperatureESR(:,iobs), jrec, sample_dose_rate(iobs), d0(iobs), GOK_a(iobs),&
               trap_depth(iobs), logs(iobs), GOK_b(iobs), imax(iobs),nnf_array,ageESR_array, nb_observation, iobs)
      endif
      nnf = real(nnf_array(jrec,iobs), kind=sp)
      ageESRf(counter) = real(ageESR_array(jrec,iobs), kind=sp)
            
      ESRmisfitTarget = p%ESR_misfit_Target
      error_pred = real(p%error_predictions, kind=sp)

      ! Calculate misfit for ESR
      if (nb_observation_esr.gt.0) then
        if (ESRmisfitTarget.eq.0) then ! calculate misfit on Age
          call misfit_calculation (misfitflag,tc_signal_nn(iobs),ageESRf(counter),tc_signal_nn_uncertainty(iobs),misfitres,error_pred,datafit) ! Use Ages
        else ! Calculate misfit on n/N values
          call misfit_calculation (misfitflag,tc_signal_nn(iobs),nnf,tc_signal_nn_uncertainty(iobs),misfitres,error_pred,datafit) ! use n/N value
          ageESRf(counter) = nnf
        endif
        misfit6=misfit6+misfitres+1e-3
        nmisfit6=nmisfit6+1
      endif

      if (nb_inverted_parameters.eq.0.and.nb_observation_esr.gt.0) write (136,'(a,6(",",g15.9))') & 
        trim(sampleID_array(iobs)),lonobs(iobs),latobs(iobs),observed_sample_elevation_tc(iobs),hei(iobs),tc_signal_nn(iobs),ageESRf(counter)

    enddo

        ! Write time evolution of n/N or age
        line = ''
        if (nb_inverted_parameters.eq.0.and.nb_observation_esr.gt.0) then

            open (14,file=run//'/output/ESRTime.csv',status='unknown')
            write (line,'(A,1023(",",a))') 'TIME',(trim(sampleID_array(k)),k=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,&
                                                        nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr)
            write (14,'(a)') line(:len(trim(line))-1)   
      ! loop over data
            do i=1,jrec
                if (ESRmisfitTarget.eq.0) then ! calculate misfit on ages
                    write (line,'(g12.6,1023(",",g12.6))') timeESR(i,1), (ageESR_array(i,iobs),&
                            iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr)
                else ! Calculate misfit on n/N values
                    write (line,'(g12.6,1023(",",g12.6))') timeESR(i,1), (nnf_array(i,iobs),&
                            iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr)
                endif       
                write (14,'(a)') line(:len(trim(line))-1)
            enddo

            close (14)
        endif
        
    
    deallocate (timeESR,temperatureESR,nnf_array)
          
    ! ------------------------------------------------------------------------------------------------
    ! End ESR misfit computation
    ! ------------------------------------------------------------------------------------------------
    
    if (nb_inverted_parameters.eq.0.and.nb_observation_esr.gt.0) close (136)
    deallocate (lonobs,latobs)

    ! Calculate total misfit
        misfit = real((misfit4*p%misfit_weight_TL+ misfit5*p%misfit_weight_OSL + misfit6*p%misfit_weight_ESR +&
              misfitAHE*p%misfit_weight_AHE + MisfitZHE*p%misfit_weight_ZHE + misfitAFT*p%misfit_weight_AFT + &
              misfitZFT*p%misfit_weight_ZFT + misfitBAR*p%misfit_weight_BAR + misfitMAR*p%misfit_weight_MAR + &
              misfitHAR*p%misfit_weight_HAR + misfitKAR*p%misfit_weight_KAR) + misfitMFTL*p%misfit_weight_FTLD + &
              misfitDMFTL* p%misfit_weight_FTLD + misfit1a * p%misfit_weight_FTLD + misfit2*p%misfit_weight_TH + &
              (misfit3 + misfit3a)*p%misfit_weight_43HE , kind=sp)
        
    ! Sum number of data
        nmisfit = nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6
          
        ! Apply L2-norm
        if (p%misfit_function.eq.3) then
            misfit = sqrt(misfit/(nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6))
        endif
     
    ! If misfit chi-squared corrected of L1-norm corrected
    if (p%misfit_function.eq.2.or.p%misfit_function.eq.5) then
      ! check if the denominator is higher than the number of data
      if (nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6 - nb_inverted_parameters -1 .gt. 0) then
        misfit = misfit/(nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6 - nb_inverted_parameters - 1)
      else
        misfit = 9999.d0
        if (iproc.eq.0) then
          write (*,*) 'Warning - Pecube will not correct the misfit (misfit_corrected = 1) when the total number'
          write (*,*) 'of data points is smaller than the number of parameters being inverted  + 1'
          write (*,*) 'Currently it is:',nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6
          write (*,*) 'and the number of parameters is ',nb_inverted_parameters
        endif
      endif
    endif
        
        ! Score model with data ? (experimental - can be removed)
        rand_num = 0
        call random_number(rand_num)
            datascore = (1 - (datafit / (nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6) +&
                        rand_num/100))* (nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6)
        if (p%score_with_data.eq.1) then
            datascore = misfit
            misfit = (1 - (datafit / (nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6) +&
                        rand_num/100))* (nmisfit1 + nmisfit1a + nmisfit2 + nmisfit3 + nmisfit3a + nmisfit4 + nmisfit5 + nmisfit6)
        endif
        
    ! Write misfits in file
    if (nb_inverted_parameters.ne.0) then
        
      ! Open file according to the operating system
          if (is_unix) then
              open (71,file=run//'/NA/NA_int_res.csv',status='old',position='append',action='write')
          else
              open (71,file=run//'\NA\NA_int_res.csv',status='old',position='append',action='write')
          endif
      ! Write misfit values in file
      ! write (71,'(g15.9,99(a1,g15.9))') misfit,(",",param(i),i=1,nb_inverted_parameters),",",datascore
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",param(i),i=1,nb_inverted_parameters)
      close (71)
    endif


    if (nb_inverted_parameters.eq.0.and.p%echo_input_file.gt.0.and.agecomput.eq.2) then
        write (6,*) 'Misfit T.Lum.: ',misfit4
        write (6,*) 'Misfit OSL: ',misfit5
        write (6,*) 'Misfit ESR: ',misfit6
        write (6,*) 'Misfit AHE: ',misfitAHE
        write (6,*) 'Misfit AFT : ',misfitAFT
        write (6,*) 'Misfit ZHE : ',misfitZHE
        write (6,*) 'Misfit ZFT : ',misfitZFT
        write (6,*) 'Misfit KAR : ',misfitKAR
        write (6,*) 'Misfit BAR : ',misfitBAR
        write (6,*) 'Misfit MAR : ',misfitMAR
        write (6,*) 'Misfit HAR : ',misfitHAR
            write (6,*) 'Misfit MFTL : ',misfitMFTL
            write (6,*) 'Misfit DMFTL : ',misfitDMFTL
        write (6,*) 'Misfit 4He/3He : ',misfit3
        write (6,*) 'Total misfit : ',misfit
    endif

    ! write sumamry misfit by thermochronometer in file (forward mode)  
    if (nb_inverted_parameters.eq.0.and.agecomput.eq.2) then
          open (71,file=run//'/output/Misfit_forward.csv',status='unknown',position='append')
          write (71,'(a,14(",",a))') 'Parameter','Total Misfit','THL','OSL','ESR','AHE','AFT','ZHE','ZFT','KAR','BAR','MAR','HAR',&
                                        'MFTL','DMFTL'
          ! First write number of observation
          write (71,*) "N observation,",nmisfit,",",nmisfit4,",",nmisfit5,",",nmisfit6,",",nmisfitAHE,",",&
           nmisfitAFT,",",nmisfitZHE,",",nmisfitZFT,",",nmisfitKAR,",", nmisfitBAR, ",", nmisfitMAR,",",nmisfitHAR,&
           ",",nmisfitMFTL,",",nmisfitMFTL
           ! Second is chi squared
           write (71,*) "misfit,",misfit,",",misfit4,",",misfit5,",",misfit6,",",misfitAHE,",",misfitAFT,",",&
           misfitZHE,",",misfitZFT,",",misfitKAR,",", misfitBAR, ",", misfitMAR,",",misfitHAR, ",",&
           misfitMFTL,",",misfitDMFTL
           ! Third is Log likelihood
           write (71,*) "Log likelihood,",LL_total,",",LL_ThL,",",LL_OSL,",",LL_ESR,",",LL_AHE,",",LL_AFT,",",&
                LL_ZHE,",",LL_ZFT,",",LL_KAR,",", LL_BAR, ",", LL_MAR,",",LL_HAR,",",LL_MFTL,",",LL_DMFTL
           close (71)     
    endif

    ! If in batch mode 
    if (p%inversion_mode.eq.2) then
        ! ! write elevations
        ! open (71,file=run//'/NA/ElevationPredicted.csv',status='old',position='append', action='write')
        ! write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hei(i),i=1,nhe+nmisfit6+nft+nheZ+nftZ+narK+narB+&
        !                                               narM+narH)
        ! close (71)

        ! write Ages
        ! if (p%age_ESR_flag.ne.0.) then
        !   open (71,file=run//'/NA/AgeESR.csv',status='old',position='append', action='write')
        !   write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hei(i),i=1,nmisfit6)
        !   write (71,'(g15.9,99(a1,g15.9))') misfit,(",",ageESRf(i),i=1,nmisfit6)
        !   close (71)
        ! endif
        if (p%age_AHe_flag.ne.0.) then
          open (71,file=run//'/NA/AgeApatiteHelium.csv',status='old',position='append', action='write')
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hheoreg(i),i=1,nhe)
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",ahepreg(i),i=1,nhe)
          close (71)
        endif
        if (p%age_AFT_flag.ne.0.) then
          open (71,file=run//'/NA/AgeApatiteFT.csv',status='old',position='append', action='write')   
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hftoreg(i),i=1,nft) 
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aftpreg(i),i=1,nft)
          close (71)
        endif
         if (p%age_ZHe_flag.ne.0.) then
          open (71,file=run//'/NA/AgeZirconHelium.csv',status='old',position='append', action='write')
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hheZoreg(i),i=1,nhez)
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aheZpreg(i),i=1,nhez)
          close (71)
        endif
        if (p%age_ZFT_flag.ne.0.) then
          open (71,file=run//'/NA/AgeZirconFT.csv',status='old',position='append', action='write')
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hftZoreg(i),i=1,nftz)
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aftZpreg(i),i=1,nftz)
          close (71)
        endif
        if (p%age_KAr_flag.ne.0.) then
          open (71,file=run//'/NA/AgeKSparArgon.csv',status='old',position='append', action='write')
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harKoreg(i),i=1,narK)
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarKpreg(i),i=1,narK)
          close (71)
        endif
        if (p%age_BAr_flag.ne.0.) then
          open (71,file=run//'/NA/AgeBiotiteArgon.csv',status='old',position='append', action='write')
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harBoreg(i),i=1,narB)
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarBpreg(i),i=1,narB)
          close (71)
        endif
        if (p%age_MAr_flag.ne.0.) then
          open (71,file=run//'/NA/AgeMuscoviteArgon.csv',status='old',position='append', action='write')
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harMoreg(i),i=1,narM)
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarMpreg(i),i=1,narM)
          close (71)
        endif
        if (p%age_HAr_flag.ne.0.) then
          open (71,file=run//'/NA/AgeHornblendeArgon.csv',status='old',position='append', action='write')
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harHoreg(i),i=1,narH)
          write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarHpreg(i),i=1,narH)
          close (71)
        endif                                 
    endif

    if (nb_inverted_parameters.ne.0.and.p%echo_input_file.gt.0) write (*,*) 'Misfit:',misfit,misfit1,misfit2,misfit3,&
                misfit4,misfit5,misfit6,' - Params',param(1:nb_inverted_parameters)
    !close (13)
    
   ! added by Jean to change misfit to slope rather than exact ages
   ! (4/6/2008)

    deallocate (rmr043_array)
    deallocate (age43He)
    deallocate (size43He_array)
    deallocate (Uppm43_array)
    deallocate (Thppm43_array)
    deallocate (dage43He)
    deallocate (dummy43)
    deallocate (aheoreg,ahepreg,hheoreg)
    deallocate (aftoreg,aftpreg,hftoreg)
    deallocate (aheZoreg,aheZpreg,hheZoreg)
    deallocate (aftZoreg,aftZpreg,hftZoreg)
    deallocate (aarKoreg,aarKpreg,harKoreg)
    deallocate (aarBoreg,aarBpreg,harBoreg)
    deallocate (aarMoreg,aarMpreg,harMoreg)
    deallocate (aarHoreg,aarHpreg,harHoreg)
    deallocate (hei,agehe,ageheZ,ageft,ageftZ,agearB,agearK,agearM,agearH,observed_fissiontrack_dist,ageESRf,ageOSLf,predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist)
    deallocate (hpreg,sampleID_array)
    deallocate (age_ahe,age_zhe,age_aft,age_zft,age_kar,age_bar,age_mar,age_har,grainsize,AUppm,AThppm,kinFTL_AFT,kinFTL_AHe) !Maxime
    deallocate (ZSize,ZUppm,ZThppm)
	
    deallocate (fissiontrack_dist,nNtl,nNosl,nNesr)
    deallocate (ageESR,ageOSL,mean_fissiontrack_length,std_fissiontrack_dist)
    deallocate (ASize,EdgeAge)
    

    333   continue
    deallocate (iconsurf,ielsurf,neighbour)
    deallocate (xsurf,ysurf,zsurf,zsurfp)
    deallocate (previous_topo_isostasy,current_topo_isostasy,rebound_isostasy,rebound)
    deallocate (xdepth,ydepth,zdepth,previous_sample_temperature)
    deallocate (xexhumation,yexhumation,zexhumation)
    deallocate (x,y,z,t)
    deallocate (xp,yp,zp,tp)
    deallocate (icon,ael,bel)
    deallocate (kfix)
    deallocate (f)
    deallocate (proc,ice)

    call cpu_time (times(9))

      close (10)
    if (p%echo_input_file.gt.0) then
      if (nb_inverted_parameters.eq.0) write (*,*) '---------------------------------------------------------------------------------'
    endif

    if (iproc.eq.0.and.nb_inverted_parameters.eq.0) write (6,*) 'Total compute time : ',times(9)-times(1),' sec'

    close (7)

    if (p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
      write (*,*) '---------------------------------------------------------------------------------'
      write (*,*) '-------------------------End of Pecube run---------------------------------------'
      write (*,*) '---------------------------------------------------------------------------------'
    endif

      close (500) ! Maxime

  !return

end subroutine forward
