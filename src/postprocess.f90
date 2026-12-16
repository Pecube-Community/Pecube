
! Predicts surface and observed ages and signals after the forward model.
subroutine age_calculation(nb_inverted_parameters,run,iproc,thermal_histories,postprocessing_state)
  use Pecube
  use thermal_history_module, only: thermal_history_data
  use thermal_history_module, only: calculate_ttpath_from_histories,extract_ttpath_from_histories
  use surface_age_module, only: postprocess_surface_ages
  use sample_age_module, only: predict_sample_ages
  use he43_age_module, only: predict_he43_ages
  use osl_age_module, only: predict_osl_ages
  use esr_age_module, only: predict_esr_ages
  use tl_signal_module, only: predict_tl_signal
  use postprocessing_state_module, only: postprocessing_state_data
  implicit none
  real*4 :: times(1000)
  type (parameters)  p
  type (thermal_history_data), intent(in) :: thermal_histories
  type (postprocessing_state_data), intent(inout) :: postprocessing_state
  integer  iproc
  integer  nz
  integer  nsurf
  double precision  tprevious
  real *4, dimension(:,:), allocatable :: ttpath_time,ttpath_temperature,errortemphist,predicted_ttpath_temperature
  integer, dimension(:), allocatable :: nb_tt_paths
  integer  i,j,k
  integer  jrec,ieobs,iobs
  character  run*5
  integer, parameter :: sp = selected_real_kind(6)
  integer  nb_observation,nb_observation_thermochronometers,nb_observation_tt_paths,nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr
  double precision  xlonobs,xlatobs,observed_mean_fissiontrack_length,observed_std_fissiontrack_dist
  double precision,dimension(:,:),allocatable:: observed_fissiontrack_dist
  double precision,dimension(:),allocatable :: predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist
  real *4  ageheobs,dageheobs
  real *4  ageftobs,dageftobs
  real *4  ageheZobs,dageheZobs
  real *4  ageftZobs,dageftZobs
  real *4  agearKobs,dagearKobs
  real *4  agearBobs,dagearBobs
  real *4  agearMobs,dagearMobs
  real *4  agearHobs,dagearHobs
  double precision  tlobs(20)
  real*4,dimension(:),allocatable:: ageft,agehe,ageheZ,ageftZ,agearK,agearB,agearM,agearH,hei
  real*4,dimension(:),allocatable:: lonobs,latobs
  double precision  wobs1,wobs2,wobs3,wobs4
  double precision  observed_sample_elevation
  real*4,dimension(:),allocatable:: aheoreg,hheoreg,ahepreg
  real*4,dimension(:),allocatable:: aftoreg,hftoreg,aftpreg
  real*4,dimension(:),allocatable:: aheZoreg,hheZoreg,aheZpreg
  real*4,dimension(:),allocatable:: aftZoreg,hftZoreg,aftZpreg
  real*4,dimension(:),allocatable:: aarKoreg,harKoreg,aarKpreg
  real*4,dimension(:),allocatable:: aarBoreg,harBoreg,aarBpreg
  real*4,dimension(:),allocatable:: aarMoreg,harMoreg,aarMpreg
  real*4,dimension(:),allocatable:: aarHoreg,harHoreg,aarHpreg
  real*4,dimension(:),allocatable:: hpreg
  integer  nhe,nft,nheZ,nftZ,narK,narB,narM,narH,ageflag(9),ageflagp(9)
  integer  agecomput
  real *8  D0_spec,Ea_spec,D0z,Eaz
  integer  kinFTLID
  integer  RDmodel,RDmodelz,Alpha_Ejec_Flag
  double precision, dimension(:), allocatable :: kinFTL_AHe
  real *4, dimension(:), allocatable :: age43He,dage43He,Uppm43_array,Thppm43_array,dummy43
  double precision, dimension(:), allocatable :: rmr043_array
  real *4, dimension(:), allocatable :: size43He_array,ageTimeAHe
  real*4  size43He,Thppm43,Uppm43,age43Hep
  double precision   rmr043
  double precision, dimension(:,:), allocatable :: theating,duration
  double precision, dimension(:,:), allocatable :: released,dreleased,agereleased,dagereleased
  double precision, dimension(:,:), allocatable :: time43He,temperature43He
  double precision, dimension(:), allocatable :: releasedp,agereleasedp,He43_Ejec
  integer  He43_flag,He43_inv_flag,nb_heating
  integer, dimension(:), allocatable :: nb_heatingsteps
  double precision, dimension(:), allocatable :: sample_dose_rate,d0,grain_radius,trap_depth,logs,b,logrho,eu,sigmaet,observed_sample_elevation_tc,a_coef
  double precision, dimension(:), allocatable :: GOK_a,GOK_b
  double precision, dimension(:,:), allocatable :: nnf_array,ageESR_array,ageOSL_array
  real*4, dimension(:), allocatable :: tc_signal_nn,tc_signal_nn_uncertainty
  double precision, dimension(:,:), allocatable :: timeTSL,temperatureTSL
  double precision, dimension(:,:), allocatable :: timeOSL,temperatureOSL
  double precision, dimension(:,:), allocatable :: timeESR,temperatureESR
  real*4, dimension(:),allocatable:: ageESRf,ageOSLf
  real*4  nnf
  integer  ESRmisfitTarget,OSLmisfitTarget
  double precision, dimension(:), allocatable :: imax
  logical  is_unix
  logical  saveTt
  double precision,allocatable :: data_ADAM_array(:,:)
  character*50 :: sampleID
  character*50,dimension(:),allocatable :: sampleID_array
  double precision  durationHeating(20),temp_heat(20)
  integer  nb_inverted_parameters
  character*10000  line
  integer  counter

  if (.not.thermal_histories%complete.or..not.postprocessing_state%ready) &
    error stop 'Age calculation input is incomplete'
  if (postprocessing_state%ages_calculated.or.postprocessing_state%complete) &
    error stop 'Age calculation has already run'
  call GetOperatingSystem(is_unix)
  p=postprocessing_state%p
  nb_observation=postprocessing_state%nb_observation
  nb_observation_thermochronometers=postprocessing_state%nb_observation_thermochronometers
  nb_observation_tt_paths=postprocessing_state%nb_observation_tt_paths
  nb_observation_he43=postprocessing_state%nb_observation_he43
  nb_observation_tl=postprocessing_state%nb_observation_tl
  nb_observation_osl=postprocessing_state%nb_observation_osl
  nb_observation_esr=postprocessing_state%nb_observation_esr
  ageflag=postprocessing_state%ageflag
  jrec=postprocessing_state%jrec
  nz=postprocessing_state%nz
  nsurf=size(thermal_histories%zsurf)
  tprevious=postprocessing_state%tprevious
  saveTt=postprocessing_state%saveTt
  agecomput=postprocessing_state%agecomput
  call move_alloc(postprocessing_state%data_ADAM_array,data_ADAM_array)
  call postprocess_surface_ages(thermal_histories,postprocessing_state,iproc,nb_inverted_parameters,run,data_ADAM_array)
  D0_spec=postprocessing_state%D0_spec
  Ea_spec=postprocessing_state%Ea_spec
  D0z=postprocessing_state%D0z
  Eaz=postprocessing_state%Eaz
  RDmodel=postprocessing_state%RDmodel
  RDmodelz=postprocessing_state%RDmodelz
  Alpha_Ejec_Flag=postprocessing_state%Alpha_Ejec_Flag
  durationHeating=postprocessing_state%durationHeating
  temp_heat=postprocessing_state%temp_heat
  allocate (kinFTL_AHe(nsurf))
  if (p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
    write (*,*) '---------------------------------------------------------------------------------'
    write (*,*) '------------------Predicting ages and writing outputs----------------------------'
    write (*,*) '---------------------------------------------------------------------------------'
  endif
  if (nb_inverted_parameters.eq.0.and.nb_observation_thermochronometers.gt.0) &
    open (13,file=run//'/output/CompareAGE.csv',status='unknown')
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
      eu = 0.d0; trap_depth=0.d0;
      errortemphist = 0.0; duration=0.d0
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

    ageflagp=1

    call predict_sample_ages(p,jrec,nz,nb_observation_thermochronometers,iproc,nb_inverted_parameters, &
                             tprevious,saveTt,run,ageflag,thermal_histories,postprocessing_state%sample_observations, &
                             postprocessing_state%sample_predictions,kinFTLID,D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag, &
                             data_ADAM_array,D0z,Eaz,RDmodelz,durationHeating,temp_heat)

    associate (sample_predictions => postprocessing_state%sample_predictions)
      agehe(1:nb_observation_thermochronometers)=sample_predictions%agehe
      ageheZ(1:nb_observation_thermochronometers)=sample_predictions%ageheZ
      ageft(1:nb_observation_thermochronometers)=sample_predictions%ageft
      ageftZ(1:nb_observation_thermochronometers)=sample_predictions%ageftZ
      agearK(1:nb_observation_thermochronometers)=sample_predictions%agearK
      agearB(1:nb_observation_thermochronometers)=sample_predictions%agearB
      agearM(1:nb_observation_thermochronometers)=sample_predictions%agearM
      agearH(1:nb_observation_thermochronometers)=sample_predictions%agearH
      observed_fissiontrack_dist(:,1:nb_observation_thermochronometers)=sample_predictions%observed_fissiontrack_dist
      predicted_mean_fissiontrack_length(1:nb_observation_thermochronometers)=sample_predictions%predicted_mean_fissiontrack_length
      predicted_std_fissiontrack_dist(1:nb_observation_thermochronometers)=sample_predictions%predicted_std_fissiontrack_dist
    end associate
                       
    ! ------------------------------------------------------------------------------------------------
    ! Read observed thermocrhonological ages
    ! ------------------------------------------------------------------------------------------------  
    do iobs=1,nb_observation_thermochronometers
      associate (obs => postprocessing_state%sample_observations(iobs))
        sampleID=obs%sampleID
        xlonobs=obs%xlonobs
        xlatobs=obs%xlatobs
        ageheobs=obs%ageheobs
        dageheobs=obs%dageheobs
        ageftobs=obs%ageftobs
        dageftobs=obs%dageftobs
        ageheZobs=obs%ageheZobs
        dageheZobs=obs%dageheZobs
        ageftZobs=obs%ageftZobs
        dageftZobs=obs%dageftZobs
        agearKobs=obs%agearKobs
        dagearKobs=obs%dagearKobs
        agearBobs=obs%agearBobs
        dagearBobs=obs%dagearBobs
        agearMobs=obs%agearMobs
        dagearMobs=obs%dagearMobs
        agearHobs=obs%agearHobs
        dagearHobs=obs%dagearHobs
        tlobs=obs%tlobs
        observed_sample_elevation=obs%observed_sample_elevation
        observed_mean_fissiontrack_length=obs%observed_mean_fissiontrack_length
        observed_std_fissiontrack_dist=obs%observed_std_fissiontrack_dist
        ieobs=obs%ieobs
        wobs1=obs%wobs1
        wobs2=obs%wobs2
        wobs3=obs%wobs3
        wobs4=obs%wobs4
      end associate
      ! Observed elevation on input DEM
      associate (iconsurf => postprocessing_state%iconsurf, npe => postprocessing_state%npe, zsurf => thermal_histories%zsurf)
      hei(iobs)= real(wobs1*zsurf(iconsurf(1,ieobs)) &
          +wobs2*zsurf(iconsurf(2,ieobs)) &
          +wobs3*zsurf(iconsurf(3,ieobs)) &
          +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      end associate
      if (observed_sample_elevation.lt.0.0) then
        hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation)), kind=sp)
      endif
      lonobs(iobs)= real(xlonobs, kind=sp)
      latobs(iobs)= real(xlatobs, kind=sp)
      ! Write observed and predicted ages
      if (p%lon0.lt.0) xlonobs = xlonobs - 360 
      if (nb_inverted_parameters.eq.0.and.nb_observation_thermochronometers.gt.0) write (13,'(A,",",g12.6,63(",",g12.6))') trim(sampleID),xlonobs,xlatobs,observed_sample_elevation,hei(iobs), &
            ageheobs,agehe(iobs),ageftobs,ageft(iobs),ageheZobs,ageheZ(iobs), &
            ageftZobs,ageftZ(iobs), &
            agearKobs,agearK(iobs),agearBobs,agearB(iobs),agearMobs,agearM(iobs),agearHobs,agearH(iobs),&
            observed_mean_fissiontrack_length,predicted_mean_fissiontrack_length(iobs),observed_std_fissiontrack_dist,predicted_std_fissiontrack_dist(iobs),(tlobs(i),observed_fissiontrack_dist(i,iobs),i=1,20)
              
    enddo

    if (nb_inverted_parameters.eq.0.and.nb_observation_thermochronometers.gt.0) close (13)

    ! ------------------------------------------------------------------------------------------------
    ! Predict observed thermal histories (if provided)
    ! ------------------------------------------------------------------------------------------------

    nb_tt_paths=0
    do iobs=nb_observation_thermochronometers+1,nb_observation_thermochronometers+nb_observation_tt_paths
      associate (obs => postprocessing_state%tt_observations(iobs-nb_observation_thermochronometers))
        xlonobs=obs%xlonobs
        xlatobs=obs%xlatobs
        nb_tt_paths(iobs)=obs%nb_tt_paths
        ttpath_time(1:nb_tt_paths(iobs),iobs)=obs%ttpath_time
        ttpath_temperature(1:nb_tt_paths(iobs),iobs)=obs%ttpath_temperature
        errortemphist(1:nb_tt_paths(iobs),iobs)=obs%errortemphist
        observed_sample_elevation=obs%observed_sample_elevation
        ieobs=obs%ieobs
        wobs1=obs%wobs1
        wobs2=obs%wobs2
        wobs3=obs%wobs3
        wobs4=obs%wobs4
      end associate
      associate (iconsurf => postprocessing_state%iconsurf, npe => postprocessing_state%npe, zsurf => thermal_histories%zsurf)
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                 +wobs2*zsurf(iconsurf(2,ieobs)) &
                 +wobs3*zsurf(iconsurf(3,ieobs)) &
                 +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) *1000.
      end associate
      if (observed_sample_elevation.lt.0.0) then
        hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation)), kind=sp)
      endif
      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo

    call calculate_ttpath_from_histories(thermal_histories,nb_tt_paths,ttpath_time,predicted_ttpath_temperature, &
                                          iproc,nb_inverted_parameters)

    allocate (postprocessing_state%tt_predictions(nb_observation_tt_paths))
    do iobs=nb_observation_thermochronometers+1,nb_observation_thermochronometers+nb_observation_tt_paths
      associate (tt_predictions => postprocessing_state%tt_predictions(iobs-nb_observation_thermochronometers))
        tt_predictions%predicted_ttpath_temperature=predicted_ttpath_temperature(1:nb_tt_paths(iobs),iobs)
      end associate
    enddo

    ! ------------------------------------------------------------------------------------------------
    ! Predict 4He/3He ages and release data (if provided)
    ! ------------------------------------------------------------------------------------------------

    nb_heatingsteps=0
    ! Loop over 4He/3He data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43
      associate (obs => postprocessing_state%he43_observations(iobs-nb_observation_thermochronometers-nb_observation_tt_paths))
        sampleID_array(iobs)=obs%sampleID_array
        xlonobs=obs%xlonobs
        xlatobs=obs%xlatobs
        size43He_array(iobs)=obs%size43He_array
        age43He(iobs)=obs%age43He
        dage43He(iobs)=obs%dage43He
        nb_heatingsteps(iobs)=obs%nb_heatingsteps
        Uppm43_array(iobs)=obs%Uppm43_array
        Thppm43_array(iobs)=obs%Thppm43_array
        rmr043_array(iobs)=obs%rmr043_array
        theating(1:nb_heatingsteps(iobs),iobs)=obs%theating
        duration(1:nb_heatingsteps(iobs),iobs)=obs%duration
        released(1:nb_heatingsteps(iobs),iobs)=obs%released
        dreleased(1:nb_heatingsteps(iobs),iobs)=obs%dreleased
        agereleased(1:nb_heatingsteps(iobs),iobs)=obs%agereleased
        dagereleased(1:nb_heatingsteps(iobs),iobs)=obs%dagereleased
        observed_sample_elevation=obs%observed_sample_elevation
        ieobs=obs%ieobs
        wobs1=obs%wobs1
        wobs2=obs%wobs2
        wobs3=obs%wobs3
        wobs4=obs%wobs4
      end associate
      
      associate (iconsurf => postprocessing_state%iconsurf, npe => postprocessing_state%npe, zsurf => thermal_histories%zsurf)
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                 +wobs2*zsurf(iconsurf(2,ieobs)) &
                 +wobs3*zsurf(iconsurf(3,ieobs)) &
                 +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      end associate
      if (observed_sample_elevation.lt.0.0) then
        hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation)), kind=sp)
      endif

      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo
    allocate (time43He(jrec,nb_observation),temperature43He(jrec,nb_observation))
    ! Extract Tt path at sample location
    call extract_ttpath_from_histories(thermal_histories,time43He,temperature43He,iproc,nb_inverted_parameters)

    allocate (postprocessing_state%he43_predictions(nb_observation_he43))
    ! Loop over 4He/3He data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43
      nb_heating = nb_heatingsteps(iobs) 
      allocate (releasedp(nb_heating),agereleasedp(nb_heating),He43_Ejec(nb_heating),ageTimeAHe(jrec))
      rmr043 = rmr043_array(iobs)
      size43He = size43He_array(iobs)
      Thppm43 = Thppm43_array(iobs)
      Uppm43 = Uppm43_array(iobs)
      kinFTL_AHe = p%Kinetic_FTL_Parameter_value_AHe
      call predict_he43_ages(p,jrec,nb_heating,ageflag,time43He(:,iobs),temperature43He(:,iobs), &
                             duration(1:nb_heating,iobs),theating(1:nb_heating,iobs),age43Hep,size43He, &
                             Alpha_Ejec_Flag,RDmodel,Uppm43,Thppm43,D0_spec,Ea_spec,rmr043,kinFTLID, &
                             ageTimeAHe,He43_flag,agereleasedp,releasedp,He43_Ejec,agereleased(1:nb_heating,iobs), &
                             released(1:nb_heating,iobs),He43_inv_flag,data_ADAM_array)
      associate (prediction => postprocessing_state%he43_predictions(iobs-nb_observation_thermochronometers- &
                                                                       nb_observation_tt_paths))
        prediction%age43Hep=age43Hep
        prediction%He43_inv_flag=He43_inv_flag
        prediction%agereleasedp=agereleasedp
        prediction%releasedp=releasedp
        prediction%He43_Ejec=He43_Ejec
        prediction%released=released(1:nb_heating,iobs)
      end associate

      deallocate (releasedp,agereleasedp,He43_Ejec,ageTimeAHe)
    enddo

    deallocate (time43He,nb_heatingsteps,temperature43He,duration,theating)


    
    ! ------------------------------------------------------------------------------------------------
    ! Predict thermoluminescence signals (if provided)
    ! ------------------------------------------------------------------------------------------------

   
    ! Loop over TL data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl
      associate (obs => postprocessing_state%tl_observations(iobs-nb_observation_thermochronometers-nb_observation_tt_paths-nb_observation_he43))
        sampleID_array(iobs)=obs%sampleID_array
        xlonobs=obs%xlonobs
        xlatobs=obs%xlatobs
        sample_dose_rate(iobs)=obs%sample_dose_rate
        d0(iobs)=obs%d0
        grain_radius(iobs)=obs%grain_radius
        trap_depth(iobs)=obs%trap_depth
        logs(iobs)=obs%logs
        b(iobs)=obs%b
        logrho(iobs)=obs%logrho
        tc_signal_nn(iobs)=obs%tc_signal_nn
        tc_signal_nn_uncertainty(iobs)=obs%tc_signal_nn_uncertainty
        observed_sample_elevation_tc(iobs)=obs%observed_sample_elevation_tc
        ieobs=obs%ieobs
        wobs1=obs%wobs1
        wobs2=obs%wobs2
        wobs3=obs%wobs3
        wobs4=obs%wobs4
      end associate
      associate (iconsurf => postprocessing_state%iconsurf, npe => postprocessing_state%npe, zsurf => thermal_histories%zsurf)
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                  +wobs2*zsurf(iconsurf(2,ieobs)) &
                  +wobs3*zsurf(iconsurf(3,ieobs)) &
                  +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      end associate
      if (observed_sample_elevation_tc(iobs).lt.0.0) then
          hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation_tc(iobs))), kind=sp)
      endif
      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo

    allocate (timeTSL(jrec,nb_observation),temperatureTSL(jrec,nb_observation),nnf_array(jrec,nb_observation))
    call extract_ttpath_from_histories(thermal_histories,timeTSL,temperatureTSL,iproc,nb_inverted_parameters)
      
    allocate (postprocessing_state%tl_predictions%nnf(nb_observation_tl))
    counter = 0
    ! Predict TL observations before scoring
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl
          counter = counter + 1
          call predict_tl_signal(p%TL_Model,jrec,nb_observation,iobs,timeTSL(:,iobs),temperatureTSL(:,iobs), &
                                 sample_dose_rate(iobs),d0(iobs),grain_radius(iobs),trap_depth(iobs),logs(iobs), &
                                 b(iobs),logrho(iobs),nnf_array,nnf)
          postprocessing_state%tl_predictions%nnf(counter)=nnf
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


    ! ------------------------------------------------------------------------------------------------
    ! Predict OSL ages and signals (if provided)
    ! ------------------------------------------------------------------------------------------------

        allocate (ageOSLf(nb_observation))
        ageOSLf(:) = -9999
    allocate (postprocessing_state%osl_predictions%ageOSLf(nb_observation_osl), &
              postprocessing_state%osl_predictions%nnf(nb_observation_osl))
    
    ! Loop over OSL data
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl
      associate (obs => postprocessing_state%osl_observations(iobs-nb_observation_thermochronometers-nb_observation_tt_paths-nb_observation_he43-nb_observation_tl))
        sampleID_array(iobs)=obs%sampleID_array
        xlonobs=obs%xlonobs
        xlatobs=obs%xlatobs
        sample_dose_rate(iobs)=obs%sample_dose_rate
        d0(iobs)=obs%d0
        trap_depth(iobs)=obs%trap_depth
        logs(iobs)=obs%logs
        logrho(iobs)=obs%logrho
        eu(iobs)=obs%eu
        tc_signal_nn(iobs)=obs%tc_signal_nn
        tc_signal_nn_uncertainty(iobs)=obs%tc_signal_nn_uncertainty
        a_coef(iobs)=obs%a_coef
        imax(iobs)=obs%imax
        observed_sample_elevation_tc(iobs)=obs%observed_sample_elevation_tc
        ieobs=obs%ieobs
        wobs1=obs%wobs1
        wobs2=obs%wobs2
        wobs3=obs%wobs3
        wobs4=obs%wobs4
      end associate
      associate (iconsurf => postprocessing_state%iconsurf, npe => postprocessing_state%npe, zsurf => thermal_histories%zsurf)
      hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                +wobs2*zsurf(iconsurf(2,ieobs)) &
                +wobs3*zsurf(iconsurf(3,ieobs)) &
                +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      end associate
      if (observed_sample_elevation_tc(iobs).lt.0.0) then
          hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation_tc(iobs))), kind=sp)
      endif
      lonobs(iobs)=real(xlonobs, kind=sp)
      latobs(iobs)=real(xlatobs, kind=sp)
    enddo
  
    allocate (timeOSL(jrec,nb_observation),temperatureOSL(jrec,nb_observation),nnf_array(jrec,nb_observation),ageOSL_array(jrec,nb_observation))
    call extract_ttpath_from_histories(thermal_histories,timeOSL,temperatureOSL,iproc,nb_inverted_parameters)
  
        ageOSL_array = 0.
        OSLmisfitTarget = p%OSL_misfit_Target
        counter = 0
    ! Predict OSL observations before scoring
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl
          counter = counter +1
          call predict_osl_ages(p%OSL_Model,jrec,nb_observation,iobs,timeOSL(:,iobs),temperatureOSL(:,iobs), &
                                ageOSL_array,sample_dose_rate(iobs),d0(iobs),trap_depth(iobs),logs(iobs), &
                                logrho(iobs),eu(iobs),nnf_array,imax(iobs),a_coef(iobs),ageOSLf(counter),nnf)
          postprocessing_state%osl_predictions%ageOSLf(counter)=ageOSLf(counter)
          postprocessing_state%osl_predictions%nnf(counter)=nnf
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
  


    ! ------------------------------------------------------------------------------------------------
    ! Predict ESR ages and signals (if provided)
    ! ------------------------------------------------------------------------------------------------

        allocate (ageESRf(nb_observation))
        ageESRf(:) = -9999
    allocate (postprocessing_state%esr_predictions%ageESRf(nb_observation_esr), &
              postprocessing_state%esr_predictions%nnf(nb_observation_esr))

    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr
      associate (obs => postprocessing_state%esr_observations(iobs-nb_observation_thermochronometers-nb_observation_tt_paths-nb_observation_he43-nb_observation_tl-nb_observation_osl))
        sampleID_array(iobs)=obs%sampleID_array
        xlonobs=obs%xlonobs
        xlatobs=obs%xlatobs
        sample_dose_rate(iobs)=obs%sample_dose_rate
        d0(iobs)=obs%d0
        logs(iobs)=obs%logs
        trap_depth(iobs)=obs%trap_depth
        sigmaet(iobs)=obs%sigmaet
        tc_signal_nn(iobs)=obs%tc_signal_nn
        tc_signal_nn_uncertainty(iobs)=obs%tc_signal_nn_uncertainty
        GOK_a(iobs)=obs%GOK_a
        GOK_b(iobs)=obs%GOK_b
        imax(iobs)=obs%imax
        observed_sample_elevation_tc(iobs)=obs%observed_sample_elevation_tc
        ieobs=obs%ieobs
        wobs1=obs%wobs1
        wobs2=obs%wobs2
        wobs3=obs%wobs3
        wobs4=obs%wobs4
      end associate
      associate (iconsurf => postprocessing_state%iconsurf, npe => postprocessing_state%npe, zsurf => thermal_histories%zsurf)
        hei(iobs)=real(wobs1*zsurf(iconsurf(1,ieobs)) &
                +wobs2*zsurf(iconsurf(2,ieobs)) &
                +wobs3*zsurf(iconsurf(3,ieobs)) &
                +wobs4*zsurf(iconsurf(npe,ieobs)), kind=sp) * 1000.
      end associate
        if (observed_sample_elevation_tc(iobs).lt.0.0) then
          hei(iobs)= real(hei(iobs)- (hei(iobs)+min(0.d0,observed_sample_elevation_tc(iobs))), kind=sp)
        endif
        lonobs(iobs)=real(xlonobs, kind=sp)
        latobs(iobs)=real(xlatobs, kind=sp)
    enddo           
          
    allocate (timeESR(jrec,nb_observation),temperatureESR(jrec,nb_observation),nnf_array(jrec,nb_observation),ageESR_array(jrec,nb_observation))
    call extract_ttpath_from_histories(thermal_histories,timeESR,temperatureESR,iproc,nb_inverted_parameters)
    
    ageESR_array = 0.
    ESRmisfitTarget = p%ESR_misfit_Target
    counter = 0
    ! Predict ESR observations before scoring
    do iobs=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+1,nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+nb_observation_osl+nb_observation_esr
      counter = counter +1

      call predict_esr_ages(p%ESR_Model,jrec,nb_observation,iobs,timeESR(:,iobs),temperatureESR(:,iobs), &
                            sample_dose_rate(iobs),d0(iobs),logs(iobs),trap_depth(iobs),sigmaet(iobs), &
                            imax(iobs),GOK_a(iobs),GOK_b(iobs),nnf_array,ageESR_array,nnf,ageESRf(counter))
      postprocessing_state%esr_predictions%ageESRf(counter)=ageESRf(counter)
      postprocessing_state%esr_predictions%nnf(counter)=nnf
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
    ! End ESR predictions
    ! ------------------------------------------------------------------------------------------------
    
    deallocate (lonobs,latobs)

  postprocessing_state%ages_calculated=.true.
end subroutine age_calculation

! Scores the predictions produced by age_calculation.
subroutine calculate_model_misfit(nb_inverted_parameters,param,misfit,run,iproc,thermal_histories,postprocessing_state)
  use Pecube
  use thermal_history_module, only: thermal_history_data
  use sample_misfit_module, only: calculate_sample_misfit
  use age_elevation_misfit_module, only: calculate_age_elevation_misfit
  use thermal_history_misfit_module, only: calculate_thermal_history_misfit
  use he43_misfit_module, only: calculate_he43_misfit
  use tl_misfit_module, only: calculate_tl_misfit
  use osl_misfit_module, only: calculate_osl_misfit
  use esr_misfit_module, only: calculate_esr_misfit
  use postprocessing_state_module, only: postprocessing_state_data
  implicit none

  integer, intent(in) :: nb_inverted_parameters,iproc
  real*4, intent(in) :: param(nb_inverted_parameters)
  real*4, intent(out) :: misfit
  character*5, intent(in) :: run
  type(thermal_history_data), intent(in) :: thermal_histories
  type(postprocessing_state_data), target, intent(inout) :: postprocessing_state
  integer, parameter :: sp = selected_real_kind(6)
  type(parameters) :: p
  integer :: nb_observation,nb_observation_thermochronometers,nb_observation_tt_paths
  integer :: nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr
  integer :: i,j,k,iobs,counter,ieobs,nhe,nft,nheZ,nftZ,narK,narB,narM,narH
  integer :: nmisfit,nmisfit1,nmisfit1a,nmisfit2,nmisfit3,nmisfit3a,nmisfit4,nmisfit5,nmisfit6
  integer :: nmisfitAHE,nmisfitAFT,nmisfitZHE,nmisfitZFT,nmisfitKAR,nmisfitBAR,nmisfitMAR,nmisfitHAR
  integer :: nmisfitMFTL,misfitflag,mftflag,nb_heating,He43_inv_flag,OSLmisfitTarget,ESRmisfitTarget
  integer, allocatable :: nb_tt_paths(:)
  integer, allocatable :: nb_heatingsteps(:)
  real*4 :: ageheobs,dageheobs,ageftobs,dageftobs,ageheZobs,dageheZobs,ageftZobs,dageftZobs
  real*4 :: agearKobs,dagearKobs,agearBobs,dagearBobs,agearMobs,dagearMobs,agearHobs,dagearHobs
  real*4 :: error_pred,misfitres,datafit,rand_num,datascore
  real*4 :: misfit1,misfit1a,misfit2,misfit3,misfit3a,misfit4,misfit5,misfit6
  real*4 :: misfitAHE,misfitAFT,misfitZHE,misfitZFT,misfitKAR,misfitBAR,misfitMAR,misfitHAR
  real*4 :: misfitMFTL,misfitDMFTL,nnf,ageOSLf,ageESRf
  real*4 :: LL_total,LL_AHE,LL_AFT,LL_ZHE,LL_ZFT,LL_KAR,LL_BAR,LL_MAR,LL_HAR,LL_ThL,LL_OSL,LL_ESR
  real*4 :: LL_MFTL,LL_DMFTL
  double precision :: observed_mean_fissiontrack_length,observed_std_fissiontrack_dist
  real*4, allocatable :: agehe(:),ageheZ(:),ageft(:),ageftZ(:),agearK(:),agearB(:),agearM(:),agearH(:)
  real*4, allocatable :: hei(:),lonobs(:),latobs(:),aheoreg(:),hheoreg(:),ahepreg(:)
  real*4, allocatable :: aftoreg(:),hftoreg(:),aftpreg(:),aheZoreg(:),hheZoreg(:),aheZpreg(:)
  real*4, allocatable :: aftZoreg(:),hftZoreg(:),aftZpreg(:),aarKoreg(:),harKoreg(:),aarKpreg(:)
  real*4, allocatable :: aarBoreg(:),harBoreg(:),aarBpreg(:),aarMoreg(:),harMoreg(:),aarMpreg(:)
  real*4, allocatable :: aarHoreg(:),harHoreg(:),aarHpreg(:),hpreg(:),age43He(:)
  real*4, allocatable :: tc_signal_nn(:),tc_signal_nn_uncertainty(:)
  real*4, allocatable :: ttpath_time(:,:),ttpath_temperature(:,:),errortemphist(:,:)
  real*4, allocatable :: predicted_ttpath_temperature(:,:)
  double precision, allocatable :: observed_fissiontrack_dist(:,:),predicted_mean_fissiontrack_length(:)
  double precision, allocatable :: predicted_std_fissiontrack_dist(:),agereleased(:,:),dagereleased(:,:),released(:,:)
  double precision, allocatable :: agereleasedp(:),releasedp(:),He43_Ejec(:)
  double precision :: tlobs(20),observed_sample_elevation,observed_sample_elevation_tc
  double precision :: wobs1,wobs2,wobs3,wobs4
  double precision :: xlonobs,xlatobs
  double precision :: times(1000)
  character*50, allocatable :: sampleID_array(:)
  character*50 :: sampleID
  logical :: is_unix
  type(postprocessing_state_data), pointer :: state

  if (.not.thermal_histories%complete.or..not.postprocessing_state%ready) &
    error stop 'Misfit calculation input is incomplete'
  if (.not.postprocessing_state%ages_calculated) error stop 'Age calculation has not run'
  if (postprocessing_state%complete) error stop 'Misfit calculation has already run'

  state => postprocessing_state
  p=state%p
  nb_observation=state%nb_observation
  nb_observation_thermochronometers=state%nb_observation_thermochronometers
  nb_observation_tt_paths=state%nb_observation_tt_paths
  nb_observation_he43=state%nb_observation_he43
  nb_observation_tl=state%nb_observation_tl
  nb_observation_osl=state%nb_observation_osl
  nb_observation_esr=state%nb_observation_esr
  misfitflag=p%misfit_function
  mftflag=p%misfit_slope
  error_pred=real(p%error_predictions,kind=sp)
  call GetOperatingSystem(is_unix)

  allocate (agehe(nb_observation_thermochronometers),ageheZ(nb_observation_thermochronometers), &
            ageft(nb_observation_thermochronometers),ageftZ(nb_observation_thermochronometers), &
            agearK(nb_observation_thermochronometers),agearB(nb_observation_thermochronometers), &
            agearM(nb_observation_thermochronometers),agearH(nb_observation_thermochronometers), &
            observed_fissiontrack_dist(20,nb_observation_thermochronometers), &
            predicted_mean_fissiontrack_length(nb_observation_thermochronometers), &
            predicted_std_fissiontrack_dist(nb_observation_thermochronometers))
  if (nb_observation_thermochronometers.gt.0) then
    agehe=state%sample_predictions%agehe
    ageheZ=state%sample_predictions%ageheZ
    ageft=state%sample_predictions%ageft
    ageftZ=state%sample_predictions%ageftZ
    agearK=state%sample_predictions%agearK
    agearB=state%sample_predictions%agearB
    agearM=state%sample_predictions%agearM
    agearH=state%sample_predictions%agearH
    observed_fissiontrack_dist=state%sample_predictions%observed_fissiontrack_dist
    predicted_mean_fissiontrack_length=state%sample_predictions%predicted_mean_fissiontrack_length
    predicted_std_fissiontrack_dist=state%sample_predictions%predicted_std_fissiontrack_dist
  endif

  allocate (hei(nb_observation),lonobs(nb_observation),latobs(nb_observation), &
            aheoreg(nb_observation),hheoreg(nb_observation),ahepreg(nb_observation), &
            aftoreg(nb_observation),hftoreg(nb_observation),aftpreg(nb_observation), &
            aheZoreg(nb_observation),hheZoreg(nb_observation),aheZpreg(nb_observation), &
            aftZoreg(nb_observation),hftZoreg(nb_observation),aftZpreg(nb_observation), &
            aarKoreg(nb_observation),harKoreg(nb_observation),aarKpreg(nb_observation), &
            aarBoreg(nb_observation),harBoreg(nb_observation),aarBpreg(nb_observation), &
            aarMoreg(nb_observation),harMoreg(nb_observation),aarMpreg(nb_observation), &
            aarHoreg(nb_observation),harHoreg(nb_observation),aarHpreg(nb_observation),hpreg(nb_observation))

  misfit=9999.d0
  misfit1=0.
  misfit1a=0.
  misfit2=0.
  misfit3=0.
  misfit3a=0.
  misfit4=0.
  misfit5=0.
  misfit6=0.
  misfitAHE=0.
  misfitAFT=0.
  misfitZHE=0.
  misfitZFT=0.
  misfitKAR=0.
  misfitBAR=0.
  misfitMAR=0.
  misfitHAR=0.
  misfitMFTL=0.
  misfitDMFTL=0.
  misfitres=0.
  datafit=0.
  nmisfit1=0
  nmisfit1a=0
  nmisfit2=0
  nmisfit3=0
  nmisfit3a=0
  nmisfit4=0
  nmisfit5=0
  nmisfit6=0
  nmisfitAHE=0
  nmisfitAFT=0
  nmisfitZHE=0
  nmisfitZFT=0
  nmisfitKAR=0
  nmisfitBAR=0
  nmisfitMAR=0
  nmisfitHAR=0
  nmisfitMFTL=0
  LL_ThL=0.
  LL_OSL=0.
  LL_ESR=0.
  LL_AHE=0.
  LL_AFT=0.
  LL_ZHE=0.
  LL_ZFT=0.
  LL_KAR=0.
  LL_BAR=0.
  LL_MAR=0.
  LL_HAR=0.
  LL_MFTL=0.
  LL_DMFTL=0.
  nhe=0
  nft=0
  nheZ=0
  nftZ=0
  narK=0
  narB=0
  narM=0
  narH=0
  if (p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
    write (*,*) '---------------------------------------------------------------------------------'
    write (*,*) '------------------Computing misfit and writing output----------------------------'
    write (*,*) '---------------------------------------------------------------------------------'
  endif

  do iobs=1,nb_observation_thermochronometers
    associate (obs => state%sample_observations(iobs))
      ageheobs=obs%ageheobs
      dageheobs=obs%dageheobs
      ageftobs=obs%ageftobs
      dageftobs=obs%dageftobs
      ageheZobs=obs%ageheZobs
      dageheZobs=obs%dageheZobs
      ageftZobs=obs%ageftZobs
      dageftZobs=obs%dageftZobs
      agearKobs=obs%agearKobs
      dagearKobs=obs%dagearKobs
      agearBobs=obs%agearBobs
      dagearBobs=obs%dagearBobs
      agearMobs=obs%agearMobs
      dagearMobs=obs%dagearMobs
      agearHobs=obs%agearHobs
      dagearHobs=obs%dagearHobs
      tlobs=obs%tlobs
      observed_mean_fissiontrack_length=obs%observed_mean_fissiontrack_length
      observed_std_fissiontrack_dist=obs%observed_std_fissiontrack_dist
      observed_sample_elevation=obs%observed_sample_elevation
      ieobs=obs%ieobs
      wobs1=obs%wobs1
      wobs2=obs%wobs2
      wobs3=obs%wobs3
      wobs4=obs%wobs4
      xlonobs=obs%xlonobs
      xlatobs=obs%xlatobs
    end associate
    hei(iobs)=real(wobs1*thermal_histories%zsurf(state%iconsurf(1,ieobs)) + &
                   wobs2*thermal_histories%zsurf(state%iconsurf(2,ieobs)) + &
                   wobs3*thermal_histories%zsurf(state%iconsurf(3,ieobs)) + &
                   wobs4*thermal_histories%zsurf(state%iconsurf(state%npe,ieobs)),kind=sp)*1000.
    if (observed_sample_elevation.lt.0.) &
      hei(iobs)=real(hei(iobs)-(hei(iobs)+min(0.d0,observed_sample_elevation)),kind=sp)
    hpreg(iobs)=hei(iobs)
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
    call calculate_sample_misfit(p,state%ageflag,iobs,j,ageheobs,dageheobs,ageftobs,dageftobs, &
                                 ageheZobs,dageheZobs,ageftZobs,dageftZobs,agearKobs,dagearKobs, &
                                 agearBobs,dagearBobs,agearMobs,dagearMobs,agearHobs,dagearHobs, &
                                 agehe,ageft,ageheZ,ageftZ,agearK,agearB,agearM,agearH, &
                                 observed_mean_fissiontrack_length,observed_std_fissiontrack_dist, &
                                 predicted_mean_fissiontrack_length,predicted_std_fissiontrack_dist, &
                                 tlobs,observed_fissiontrack_dist,misfitflag,error_pred,datafit,misfitres, &
                                 misfit1,misfitAHE,misfitAFT,misfitZHE,misfitZFT,misfitKAR,misfitBAR, &
                                 misfitMAR,misfitHAR,misfitMFTL,misfitDMFTL,misfit1a, &
                                 nmisfit1,nmisfitAHE,nmisfitAFT,nmisfitZHE,nmisfitZFT,nmisfitKAR, &
                                 nmisfitBAR,nmisfitMAR,nmisfitHAR,nmisfitMFTL,nmisfit1a, &
                                 LL_AHE,LL_AFT,LL_ZHE,LL_ZFT,LL_KAR,LL_BAR,LL_MAR,LL_HAR,LL_MFTL,LL_DMFTL)
  enddo
  LL_total=LL_AHE+LL_AFT+LL_ZHE+LL_ZFT+LL_KAR+LL_MAR+LL_BAR+LL_HAR+LL_MFTL+LL_DMFTL

  if (mftflag.eq.1) then
    call calculate_age_elevation_misfit(nb_observation,nhe,nft,nheZ,nftZ,narK,narB,narM,narH, &
                                        aheoreg,hheoreg,aftoreg,hftoreg,aheZoreg,hheZoreg,aftZoreg,hftZoreg, &
                                        aarKoreg,harKoreg,aarBoreg,harBoreg,aarMoreg,harMoreg,aarHoreg,harHoreg, &
                                        ahepreg,aftpreg,aheZpreg,aftZpreg,aarKpreg,aarBpreg,aarMpreg,aarHpreg,hpreg, &
                                        misfit,misfit1,nmisfit1,misfitAHE,misfitAFT,misfitZHE,misfitZFT, &
                                        misfitKAR,misfitBAR,misfitMAR,misfitHAR)
  endif

  allocate (nb_tt_paths(nb_observation),ttpath_time(1024,nb_observation), &
            ttpath_temperature(1024,nb_observation),errortemphist(1024,nb_observation), &
            predicted_ttpath_temperature(1024,nb_observation))
  nb_tt_paths=0
  do iobs=1,nb_observation_tt_paths
    k=nb_observation_thermochronometers+iobs
    associate (obs => state%tt_observations(iobs))
      nb_tt_paths(k)=obs%nb_tt_paths
      ttpath_time(1:obs%nb_tt_paths,k)=obs%ttpath_time
      ttpath_temperature(1:obs%nb_tt_paths,k)=obs%ttpath_temperature
      errortemphist(1:obs%nb_tt_paths,k)=obs%errortemphist
      predicted_ttpath_temperature(1:obs%nb_tt_paths,k)=state%tt_predictions(iobs)%predicted_ttpath_temperature
      lonobs(k)=real(obs%xlonobs,kind=sp)
      latobs(k)=real(obs%xlatobs,kind=sp)
    end associate
  enddo
  if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) then
    open (13,file=run//'/output/CompareTT.csv',status='unknown')
    write (13,'(a,4(",",a))') 'LON','LAT','TIME','TEMP','TEMPPRED'
  endif
  call calculate_thermal_history_misfit(nb_inverted_parameters,nb_observation_thermochronometers, &
                                        nb_observation_tt_paths,nb_tt_paths,lonobs,latobs,ttpath_time, &
                                        ttpath_temperature,predicted_ttpath_temperature,errortemphist, &
                                        misfitflag,error_pred,datafit,misfitres,misfit2,nmisfit2,iobs,j)
  if (nb_inverted_parameters.eq.0.and.nb_observation_tt_paths.gt.0) close (13)

  allocate (nb_heatingsteps(nb_observation),age43He(nb_observation),sampleID_array(nb_observation), &
            agereleased(1024,nb_observation),dagereleased(1024,nb_observation),released(1024,nb_observation))
  nb_heatingsteps=0
  age43He=0.
  do iobs=1,nb_observation_he43
    k=nb_observation_thermochronometers+nb_observation_tt_paths+iobs
    associate (obs => state%he43_observations(iobs))
      nb_heatingsteps(k)=obs%nb_heatingsteps
      age43He(k)=obs%age43He
      sampleID_array(k)=obs%sampleID_array
      agereleased(1:obs%nb_heatingsteps,k)=obs%agereleased
      dagereleased(1:obs%nb_heatingsteps,k)=obs%dagereleased
      released(1:obs%nb_heatingsteps,k)=state%he43_predictions(iobs)%released
      hei(k)=real(obs%wobs1*thermal_histories%zsurf(state%iconsurf(1,obs%ieobs)) + &
                  obs%wobs2*thermal_histories%zsurf(state%iconsurf(2,obs%ieobs)) + &
                  obs%wobs3*thermal_histories%zsurf(state%iconsurf(3,obs%ieobs)) + &
                  obs%wobs4*thermal_histories%zsurf(state%iconsurf(state%npe,obs%ieobs)),kind=sp)*1000.
      if (obs%observed_sample_elevation.lt.0.) &
        hei(k)=real(hei(k)-(hei(k)+min(0.d0,obs%observed_sample_elevation)),kind=sp)
    end associate
  enddo
  if (nb_inverted_parameters.eq.0.and.nb_observation_he43.gt.0) then
    open (133,file=run//'/output/Compare43HE.csv',status='unknown')
    write (133,'(128(a,","))') 'SAMPLE','AGE43OBS','AGE43PRED','RELEASED', &
      'RELEASEDPRED','AGERELEASED','AGERELEASEDPRED','ARELEJEC'
  endif
  misfit3=0.
  nmisfit3=0
  do iobs=1,nb_observation_he43
    k=nb_observation_thermochronometers+nb_observation_tt_paths+iobs
    nb_heating=nb_heatingsteps(k)
    allocate (agereleasedp(nb_heating),releasedp(nb_heating),He43_Ejec(nb_heating))
    agereleasedp=state%he43_predictions(iobs)%agereleasedp
    releasedp=state%he43_predictions(iobs)%releasedp
    He43_Ejec=state%he43_predictions(iobs)%He43_Ejec
    He43_inv_flag=state%he43_predictions(iobs)%He43_inv_flag
    call calculate_he43_misfit(nb_heating,He43_inv_flag,misfitflag,k,i,age43He, &
                               state%he43_predictions(iobs)%age43Hep,agereleased,dagereleased, &
                               agereleasedp,released,releasedp,He43_Ejec,sampleID_array, &
                               nb_inverted_parameters,nb_observation_he43,misfitres,misfit3,nmisfit3)
    deallocate (agereleasedp,releasedp,He43_Ejec)
  enddo
  if (nb_inverted_parameters.eq.0.and.nb_observation_he43.gt.0) close (133)

  allocate (tc_signal_nn(nb_observation),tc_signal_nn_uncertainty(nb_observation))
  if (nb_inverted_parameters.eq.0.and.nb_observation_tl.gt.0) then
    open (134,file=run//'/output/CompareTL.csv',status='unknown')
    write (134,'(A,6(",",a))') 'SAMPLE','LON','LAT','OBSERVED_SAMPLE_ELEVATION','HEIGHTPRED','NNOBS','NNPRED'
  endif
  misfit4=0.
  nmisfit4=0
  do iobs=1,nb_observation_tl
    k=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+iobs
    associate (obs => state%tl_observations(iobs))
      tc_signal_nn(k)=obs%tc_signal_nn
      tc_signal_nn_uncertainty(k)=obs%tc_signal_nn_uncertainty
      hei(k)=real(obs%wobs1*thermal_histories%zsurf(state%iconsurf(1,obs%ieobs)) + &
                  obs%wobs2*thermal_histories%zsurf(state%iconsurf(2,obs%ieobs)) + &
                  obs%wobs3*thermal_histories%zsurf(state%iconsurf(3,obs%ieobs)) + &
                  obs%wobs4*thermal_histories%zsurf(state%iconsurf(state%npe,obs%ieobs)),kind=sp)*1000.
      if (obs%observed_sample_elevation_tc.lt.0.) &
        hei(k)=real(hei(k)-(hei(k)+min(0.d0,obs%observed_sample_elevation_tc)),kind=sp)
      lonobs(k)=real(obs%xlonobs,kind=sp)
      latobs(k)=real(obs%xlatobs,kind=sp)
      observed_sample_elevation_tc=obs%observed_sample_elevation_tc
      sampleID=obs%sampleID_array
    end associate
    counter=iobs
    nnf=state%tl_predictions%nnf(counter)
    call calculate_tl_misfit(misfitflag,tc_signal_nn(k),nnf,tc_signal_nn_uncertainty(k), &
                             misfitres,error_pred,datafit,misfit4,nmisfit4)
    if (nb_inverted_parameters.eq.0.and.nb_observation_tl.gt.0) &
      write (134,'(a,6(",",g15.9))') trim(sampleID),lonobs(k),latobs(k),observed_sample_elevation_tc, &
                                    hei(k),tc_signal_nn(k),nnf
  enddo
  if (nb_inverted_parameters.eq.0.and.nb_observation_tl.gt.0) close (134)

  if (nb_inverted_parameters.eq.0.and.nb_observation_osl.gt.0) then
    open (135,file=run//'/output/CompareOSL.csv',status='unknown')
    write (135,'(A,6(",",a))') 'SAMPLE','LON','LAT','OBSERVED_SAMPLE_ELEVATION','HEIGHTPRED','OSLOBS','OSLPRED'
  endif
  misfit5=0.
  nmisfit5=0
  OSLmisfitTarget=p%OSL_misfit_Target
  do iobs=1,nb_observation_osl
    k=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+nb_observation_tl+iobs
    associate (obs => state%osl_observations(iobs))
      tc_signal_nn(k)=obs%tc_signal_nn
      tc_signal_nn_uncertainty(k)=obs%tc_signal_nn_uncertainty
      hei(k)=real(obs%wobs1*thermal_histories%zsurf(state%iconsurf(1,obs%ieobs)) + &
                  obs%wobs2*thermal_histories%zsurf(state%iconsurf(2,obs%ieobs)) + &
                  obs%wobs3*thermal_histories%zsurf(state%iconsurf(3,obs%ieobs)) + &
                  obs%wobs4*thermal_histories%zsurf(state%iconsurf(state%npe,obs%ieobs)),kind=sp)*1000.
      if (obs%observed_sample_elevation_tc.lt.0.) &
        hei(k)=real(hei(k)-(hei(k)+min(0.d0,obs%observed_sample_elevation_tc)),kind=sp)
      lonobs(k)=real(obs%xlonobs,kind=sp)
      latobs(k)=real(obs%xlatobs,kind=sp)
      observed_sample_elevation_tc=obs%observed_sample_elevation_tc
      sampleID=obs%sampleID_array
    end associate
    ageOSLf=state%osl_predictions%ageOSLf(iobs)
    nnf=state%osl_predictions%nnf(iobs)
    call calculate_osl_misfit(misfitflag,OSLmisfitTarget,tc_signal_nn(k),ageOSLf,nnf, &
                              tc_signal_nn_uncertainty(k),misfitres,error_pred,datafit,misfit5,nmisfit5)
    if (nb_inverted_parameters.eq.0.and.nb_observation_osl.gt.0) &
      write (135,'(a,6(",",g15.9))') trim(sampleID),lonobs(k),latobs(k),observed_sample_elevation_tc, &
                                    hei(k),tc_signal_nn(k),ageOSLf
  enddo
  if (nb_inverted_parameters.eq.0.and.nb_observation_osl.gt.0) close (135)

  if (nb_inverted_parameters.eq.0.and.nb_observation_esr.gt.0) then
    open (136,file=run//'/output/CompareESR.csv',status='unknown')
    write (136,'(A,6(",",a))') 'SAMPLE','LON','LAT','OBSERVED_SAMPLE_ELEVATION','HEIGHTPRED','ESROBS','ESRPRED'
  endif
  misfit6=0.
  nmisfit6=0
  ESRmisfitTarget=p%ESR_misfit_Target
  do iobs=1,nb_observation_esr
    k=nb_observation_thermochronometers+nb_observation_tt_paths+nb_observation_he43+ &
      nb_observation_tl+nb_observation_osl+iobs
    associate (obs => state%esr_observations(iobs))
      tc_signal_nn(k)=obs%tc_signal_nn
      tc_signal_nn_uncertainty(k)=obs%tc_signal_nn_uncertainty
      hei(k)=real(obs%wobs1*thermal_histories%zsurf(state%iconsurf(1,obs%ieobs)) + &
                  obs%wobs2*thermal_histories%zsurf(state%iconsurf(2,obs%ieobs)) + &
                  obs%wobs3*thermal_histories%zsurf(state%iconsurf(3,obs%ieobs)) + &
                  obs%wobs4*thermal_histories%zsurf(state%iconsurf(state%npe,obs%ieobs)),kind=sp)*1000.
      if (obs%observed_sample_elevation_tc.lt.0.) &
        hei(k)=real(hei(k)-(hei(k)+min(0.d0,obs%observed_sample_elevation_tc)),kind=sp)
      lonobs(k)=real(obs%xlonobs,kind=sp)
      latobs(k)=real(obs%xlatobs,kind=sp)
      observed_sample_elevation_tc=obs%observed_sample_elevation_tc
      sampleID=obs%sampleID_array
    end associate
    ageESRf=state%esr_predictions%ageESRf(iobs)
    nnf=state%esr_predictions%nnf(iobs)
    call calculate_esr_misfit(misfitflag,ESRmisfitTarget,tc_signal_nn(k),ageESRf,nnf, &
                              tc_signal_nn_uncertainty(k),misfitres,error_pred,datafit,misfit6,nmisfit6)
    if (nb_inverted_parameters.eq.0.and.nb_observation_esr.gt.0) &
      write (136,'(a,6(",",g15.9))') trim(sampleID),lonobs(k),latobs(k),observed_sample_elevation_tc, &
                                    hei(k),tc_signal_nn(k),ageESRf
  enddo
  if (nb_inverted_parameters.eq.0.and.nb_observation_esr.gt.0) close (136)

  misfit=real((misfit4*p%misfit_weight_TL+misfit5*p%misfit_weight_OSL+misfit6*p%misfit_weight_ESR+ &
       misfitAHE*p%misfit_weight_AHE+misfitZHE*p%misfit_weight_ZHE+misfitAFT*p%misfit_weight_AFT+ &
       misfitZFT*p%misfit_weight_ZFT+misfitBAR*p%misfit_weight_BAR+misfitMAR*p%misfit_weight_MAR+ &
       misfitHAR*p%misfit_weight_HAR+misfitKAR*p%misfit_weight_KAR)+misfitMFTL*p%misfit_weight_FTLD+ &
       misfitDMFTL*p%misfit_weight_FTLD+misfit1a*p%misfit_weight_FTLD+misfit2*p%misfit_weight_TH+ &
       (misfit3+misfit3a)*p%misfit_weight_43HE,kind=sp)
  nmisfit=nmisfit1+nmisfit1a+nmisfit2+nmisfit3+nmisfit3a+nmisfit4+nmisfit5+nmisfit6
  if (p%misfit_function.eq.3) &
    misfit=sqrt(misfit/real(nmisfit1+nmisfit1a+nmisfit2+nmisfit3+nmisfit3a+nmisfit4+nmisfit5+nmisfit6,kind=sp))
  if (p%misfit_function.eq.2.or.p%misfit_function.eq.5) then
    if (nmisfit-nb_inverted_parameters-1.gt.0) then
      misfit=misfit/real(nmisfit-nb_inverted_parameters-1,kind=sp)
    else
      misfit=9999.d0
      if (iproc.eq.0) then
        write (*,*) 'Warning - Pecube will not correct the misfit (misfit_corrected = 1) when the total number'
        write (*,*) 'of data points is smaller than the number of parameters being inverted  + 1'
        write (*,*) 'Currently it is:',nmisfit
        write (*,*) 'and the number of parameters is ',nb_inverted_parameters
      endif
    endif
  endif

  rand_num=0.
  call random_number(rand_num)
  datascore=(1-(datafit/real(nmisfit,kind=sp)+rand_num/100))*nmisfit
  if (p%score_with_data.eq.1) then
    datascore=misfit
    misfit=(1-(datafit/real(nmisfit,kind=sp)+rand_num/100))*nmisfit
  endif
  if (nb_inverted_parameters.ne.0) then
    if (is_unix) then
      open (71,file=run//'/NA/NA_int_res.csv',status='old',position='append',action='write')
    else
      open (71,file=run//'\NA\NA_int_res.csv',status='old',position='append',action='write')
    endif
    write (71,'(g15.9,99(a1,g15.9))') misfit,(",",param(i),i=1,nb_inverted_parameters)
    close (71)
  endif
  if (nb_inverted_parameters.eq.0.and.p%echo_input_file.gt.0.and.state%agecomput.eq.2) then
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
  if (nb_inverted_parameters.eq.0.and.state%agecomput.eq.2) then
    open (71,file=run//'/output/Misfit_forward.csv',status='unknown',position='append')
    write (71,'(a,14(",",a))') 'Parameter','Total Misfit','THL','OSL','ESR','AHE','AFT','ZHE','ZFT','KAR','BAR','MAR','HAR', &
                                  'MFTL','DMFTL'
    write (71,*) "N observation,",nmisfit,",",nmisfit4,",",nmisfit5,",",nmisfit6,",",nmisfitAHE,",", &
      nmisfitAFT,",",nmisfitZHE,",",nmisfitZFT,",",nmisfitKAR,",",nmisfitBAR,",",nmisfitMAR,",",nmisfitHAR,",", &
      nmisfitMFTL,",",nmisfitMFTL
    write (71,*) "misfit,",misfit,",",misfit4,",",misfit5,",",misfit6,",",misfitAHE,",",misfitAFT,",", &
      misfitZHE,",",misfitZFT,",",misfitKAR,",",misfitBAR,",",misfitMAR,",",misfitHAR,",",misfitMFTL,",",misfitDMFTL
    write (71,*) "Log likelihood,",LL_total,",",LL_ThL,",",LL_OSL,",",LL_ESR,",",LL_AHE,",",LL_AFT,",", &
      LL_ZHE,",",LL_ZFT,",",LL_KAR,",",LL_BAR,",",LL_MAR,",",LL_HAR,",",LL_MFTL,",",LL_DMFTL
    close (71)
  endif
  if (p%inversion_mode.eq.2) then
    if (p%age_AHe_flag.ne.0.) then
      open (71,file=run//'/NA/AgeApatiteHelium.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hheoreg(i),i=1,nhe)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",ahepreg(i),i=1,nhe)
      close (71)
    endif
    if (p%age_AFT_flag.ne.0.) then
      open (71,file=run//'/NA/AgeApatiteFT.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hftoreg(i),i=1,nft)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aftpreg(i),i=1,nft)
      close (71)
    endif
    if (p%age_ZHe_flag.ne.0.) then
      open (71,file=run//'/NA/AgeZirconHelium.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hheZoreg(i),i=1,nheZ)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aheZpreg(i),i=1,nheZ)
      close (71)
    endif
    if (p%age_ZFT_flag.ne.0.) then
      open (71,file=run//'/NA/AgeZirconFT.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",hftZoreg(i),i=1,nftZ)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aftZpreg(i),i=1,nftZ)
      close (71)
    endif
    if (p%age_KAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeKSparArgon.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harKoreg(i),i=1,narK)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarKpreg(i),i=1,narK)
      close (71)
    endif
    if (p%age_BAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeBiotiteArgon.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harBoreg(i),i=1,narB)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarBpreg(i),i=1,narB)
      close (71)
    endif
    if (p%age_MAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeMuscoviteArgon.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harMoreg(i),i=1,narM)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarMpreg(i),i=1,narM)
      close (71)
    endif
    if (p%age_HAr_flag.ne.0.) then
      open (71,file=run//'/NA/AgeHornblendeArgon.csv',status='old',position='append',action='write')
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",harHoreg(i),i=1,narH)
      write (71,'(g15.9,99(a1,g15.9))') misfit,(",",aarHpreg(i),i=1,narH)
      close (71)
    endif
  endif
  if (nb_inverted_parameters.ne.0.and.p%echo_input_file.gt.0) &
    write (*,*) 'Misfit:',misfit,misfit1,misfit2,misfit3,misfit4,misfit5,misfit6,' - Params',param(1:nb_inverted_parameters)

  postprocessing_state%complete=.true.
  call cpu_time(times(9))
  if (p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) write (*,*) '---------------------------------------------------------------------------------'
  if (iproc.eq.0.and.nb_inverted_parameters.eq.0) &
    write (6,*) 'Total compute time : ',times(9)-postprocessing_state%start_time,' sec'
  if (p%echo_input_file.gt.0.and.nb_inverted_parameters.eq.0) then
    write (*,*) '---------------------------------------------------------------------------------'
    write (*,*) '-------------------------End of Pecube run---------------------------------------'
    write (*,*) '---------------------------------------------------------------------------------'
  endif
end subroutine calculate_model_misfit