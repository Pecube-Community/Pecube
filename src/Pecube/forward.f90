      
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

subroutine forward (nb_inverted_parameters,param,run,iproc,thermal_histories,postprocessing_state)

  ! Load modules
  ! Pecube module store default input parameters and their default values
  ! Thermal_history_module handle storage of rock thermal histories
  ! postprocessing_state_module handles storage and reading of variable generated in forward to be read
  ! in post process in age and misfit calculations.
  use Pecube
  use thermal_history_module, only: surface_stage_history_data,thermal_history_data, &
                                    capture_surface_stage_history,capture_thermal_histories
  use postprocessing_state_module, only: postprocessing_state_data,read_sample_observations,read_tt_observations,read_he43_observations
  use postprocessing_state_module, only: read_tl_observations,read_osl_observations,read_esr_observations

 !      implicit real*8 (a-h,o-z)
  implicit none

  type (version) :: vers
  type (parameters) p
  type (thermal_history_data), intent(out) :: thermal_histories
  type (postprocessing_state_data), intent(out) :: postprocessing_state
  type (surface_stage_history_data), allocatable :: surface_stages(:)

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
 
  character run*5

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
  real*4,dimension(:),allocatable :: grainobs
  integer, parameter :: sp = selected_real_kind(6) ! ~6 digits single precision
  integer, parameter :: dp = selected_real_kind(15)
  integer nb_observation,nb_observation_thermochronometers,nb_observation_tt_paths,nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr !VKP
  integer ftlflag,mftflag
  double precision xlonobs,xlatobs,tnow,observed_mean_fissiontrack_length,observed_std_fissiontrack_dist
  double precision,dimension(:,:),allocatable::observed_fissiontrack_dist
  double precision,dimension(:),allocatable :: predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist
  real *4 ageheobs,dageheobs
  real *4 ageftobs,dageftobs
  real *4 ageheZobs,dageheZobs
  real *4 ageftZobs,dageftZobs
  real *4 agearKobs,dagearKobs
  real *4 agearBobs,dagearBobs
  real *4 agearMobs,dagearMobs
  real *4 agearHobs,dagearHobs
  double precision tlobs(20)
  real*4,dimension(:),allocatable::ageft,agehe,ageheZ,ageftZ,agearK,agearB,agearM,agearH,hei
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
  integer agecomput!Maxime
  ! Maxime Helium thermochronometry
  real *8 D0_spec, Ea_spec, D0z, Eaz !Maxime
  integer RDmodel,RDmodelz, Alpha_Ejec_Flag !Maxime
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
  double precision,allocatable :: data_ADAM_array(:,:) ! Maxime
  character*50 :: sampleID !Maxime
  character*50,dimension(:),allocatable :: sampleID_array !Maxime

  ! Misfit -------------------------------------------------------------
  integer nb_inverted_parameters,nmisfit,nmisfit1,nmisfit2,nmisfit3,nmisfit4,nmisfit5,nmisfit6,nmisfit1a,nmisfit3a
  real*4 param(nb_inverted_parameters)
  real*4 datascore
  real*4 range(2,1024)
  real*4 misfit1, misfit2, misfit3, misfit4,misfit5,misfit6,misfit1a,misfit3a,datafit,rand_num
  real*4 misfitAHE, misfitAFT, misfitZHE, misfitZFT,misfitKAR,misfitBAR,misfitMAR,misfitHAR,misfitres
  real*4 misfitMFTL, misfitDMFTL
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

  eps=tiny(eps)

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
  allocate (surface_stages(0:nstep))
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
  allocate (data_ADAM_array(3,1000000))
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
            print *, "check make_matrix"
            do kstep=1,nstep
              close (100+kstep)
            enddo
            if (iproc.eq.0.and.saveCr) close (1192)
            if (iproc.eq.0.and.nb_inverted_parameters.eq.0) then
              close (8)
            endif
            if (nb_inverted_parameters.eq.0.and.ilog.eq.1) close (9)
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

    if (istep.eq.0) then
      call capture_surface_stage_history(0,nsurf,istep,iout,tfinal-time,xsurf,ysurf,zsurf,surface_stages(istep))
    else
      call capture_surface_stage_history(jrec,nsurf,istep,iout,tfinal-time,xsurf,ysurf,zsurf,surface_stages(istep))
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

      surface_stages(istep)%exhumation=exhumation
      deallocate (exhumation)
    endif

    ! end of surface stepping

    if (istep.eq.nstep.and.istep.ne.0) then
      call capture_thermal_histories(jrec,nsurf,nb_observation,istep,xsurf,ysurf,zsurf, &
                                     sample_depth_x,sample_depth_y,sample_depth_z,thermal_histories)
      call move_alloc(surface_stages,thermal_histories%surface_stages)
    endif
    if (istep.ne.0) close (100+istep)
      
  enddo

  if (.not.thermal_histories%complete) error stop 'Final surface thermal histories were not captured'

  !-----------------------------------------------------------------------------
  ! End loop forward in time 
  !-----------------------------------------------------------------------------
  

  !-----------------------------------------------------------------------------------
  ! Finalize solver output and buffer observations for postprocessing
  !-----------------------------------------------------------------------------------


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

  if (nb_inverted_parameters.eq.0.and.ilog.eq.1) close (9)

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

       
  ! Read observations for post-processing
  read (7,*) nb_observation_thermochronometers,nb_observation_tt_paths,nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr
  if (nb_observation_thermochronometers.lt.0) nb_observation_thermochronometers=-nb_observation_thermochronometers
  if (nb_observation_tt_paths.lt.0) nb_observation_tt_paths=-nb_observation_tt_paths
  if (nb_observation_he43.lt.0) nb_observation_he43=-nb_observation_he43
  if (nb_observation_tl.lt.0) nb_observation_tl=-nb_observation_tl

  call read_sample_observations(7,nb_observation_thermochronometers,postprocessing_state%sample_observations)
  call read_tt_observations(7,nb_observation_tt_paths,postprocessing_state%tt_observations)
  call read_he43_observations(7,nb_observation_he43,postprocessing_state%he43_observations)
  call read_tl_observations(7,nb_observation_tl,postprocessing_state%tl_observations)
  call read_osl_observations(7,nb_observation_osl,postprocessing_state%osl_observations)
  call read_esr_observations(7,nb_observation_esr,postprocessing_state%esr_observations)

  ! Save relevant variables for post-processing calculations of ages and misfits
  ! Total number of observations
  ! nb_observation_thermochronometers: ages, nb_observation_tt_paths: Tt, nb_observation_he43: 43He, nb_observation_tl: TSL
  nb_observation=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr
  postprocessing_state%p=p
  postprocessing_state%nb_observation=nb_observation
  postprocessing_state%nb_observation_thermochronometers=nb_observation_thermochronometers
  postprocessing_state%nb_observation_tt_paths=nb_observation_tt_paths
  postprocessing_state%nb_observation_he43=nb_observation_he43
  postprocessing_state%nb_observation_tl=nb_observation_tl
  postprocessing_state%nb_observation_osl=nb_observation_osl
  postprocessing_state%nb_observation_esr=nb_observation_esr
  postprocessing_state%ageflag=ageflag
  postprocessing_state%jrec=jrec
  postprocessing_state%nz=nz
  postprocessing_state%npe=npe
  postprocessing_state%ftlflag=ftlflag
  postprocessing_state%iconsurf=iconsurf
  postprocessing_state%tprevious=tprevious
  postprocessing_state%crust_thickness=crust_thickness
  postprocessing_state%xlonmin=xlonmin
  postprocessing_state%xlonmax=xlonmax
  postprocessing_state%xlatmin=xlatmin
  postprocessing_state%xlatmax=xlatmax
  postprocessing_state%xmin=xmin
  postprocessing_state%xmax=xmax
  postprocessing_state%ymin=ymin
  postprocessing_state%ymax=ymax
  postprocessing_state%saveTt=saveTt
  postprocessing_state%agecomput=agecomput
  postprocessing_state%start_time=times(1)
  postprocessing_state%D0_spec=D0_spec
  postprocessing_state%Ea_spec=Ea_spec
  postprocessing_state%D0z=D0z
  postprocessing_state%Eaz=Eaz
  postprocessing_state%RDmodel=RDmodel
  postprocessing_state%RDmodelz=RDmodelz
  postprocessing_state%Alpha_Ejec_Flag=Alpha_Ejec_Flag
  postprocessing_state%durationHeating=p%duration
  postprocessing_state%temp_heat=p%theating
  call move_alloc(data_ADAM_array,postprocessing_state%data_ADAM_array)
  postprocessing_state%ready=.true.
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
    if (.not.postprocessing_state%ready) then
      if (p%echo_input_file.gt.0) then
        if (nb_inverted_parameters.eq.0) write (*,*) '---------------------------------------------------------------------------------'
      endif
      if (iproc.eq.0.and.nb_inverted_parameters.eq.0) write (6,*) 'Total compute time : ',times(9)-times(1),' sec'
    endif

    close (7)

    if (.not.postprocessing_state%ready.and.p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
      write (*,*) '---------------------------------------------------------------------------------'
      write (*,*) '-------------------------End of Pecube run---------------------------------------'
      write (*,*) '---------------------------------------------------------------------------------'
    endif

      close (500) ! Maxime

  !return

end subroutine forward 

