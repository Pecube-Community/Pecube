! Defines buffered observations, model state and predictions for postprocessing.
module postprocessing_state_module
  use Pecube, only: parameters
  implicit none

  ! Stores variables for observation points (samples) and thermochronometers
  type sample_observation_data
    character*50 :: sampleID
    double precision :: xlonobs,xlatobs,tlobs(20),observed_sample_elevation
    double precision :: observed_mean_fissiontrack_length,observed_std_fissiontrack_dist
    double precision :: wobs1,wobs2,wobs3,wobs4,kinFTL_AFT,kinFTL_AHe
    real*4 :: ageheobs,dageheobs,ageftobs,dageftobs,ageheZobs,dageheZobs,ageftZobs,dageftZobs
    real*4 :: agearKobs,dagearKobs,agearBobs,dagearBobs,agearMobs,dagearMobs,agearHobs,dagearHobs
    real*4 :: grainsize,ASize,AUppm,AThppm,ZUppm,ZThppm,ZSize
    integer :: ieobs
  end type sample_observation_data

  ! Stores observed Thermal histories at sample locations (if provided - input from user)
  type tt_observation_data
    double precision :: xlonobs,xlatobs,observed_sample_elevation,wobs1,wobs2,wobs3,wobs4
    integer :: nb_tt_paths,ieobs
    real*4, allocatable :: ttpath_time(:),ttpath_temperature(:),errortemphist(:)
  end type tt_observation_data

  ! Stores observed (He-4/3) thermochronometer data at sample locations (if provided - input from user)
  type he43_observation_data
    character*50 :: sampleID_array
    double precision :: xlonobs,xlatobs,rmr043_array,observed_sample_elevation,wobs1,wobs2,wobs3,wobs4
    real*4 :: size43He_array,age43He,dage43He,Uppm43_array,Thppm43_array
    integer :: nb_heatingsteps,ieobs
    double precision, allocatable :: theating(:),duration(:),released(:),dreleased(:),agereleased(:),dagereleased(:)
  end type he43_observation_data

  ! Stores observed (TL) thermochronometer data at sample locations (if provided - input from user)
  type tl_observation_data
    character*50 :: sampleID_array
    double precision :: xlonobs,xlatobs,sample_dose_rate,d0,grain_radius,trap_depth,logs,b,logrho
    double precision :: observed_sample_elevation_tc,wobs1,wobs2,wobs3,wobs4
    real*4 :: tc_signal_nn,tc_signal_nn_uncertainty
    integer :: ieobs
  end type tl_observation_data

  ! Stores observed (OSL) thermochronometer data at sample locations (if provided - input from user)
  type osl_observation_data
    character*50 :: sampleID_array
    double precision :: xlonobs,xlatobs,sample_dose_rate,d0,trap_depth,logs,logrho,eu,a_coef,imax
    double precision :: observed_sample_elevation_tc,wobs1,wobs2,wobs3,wobs4
    real*4 :: tc_signal_nn,tc_signal_nn_uncertainty
    integer :: ieobs
  end type osl_observation_data

  ! Stores observed (ESR) thermochronometer data at sample locations (if provided - input from user)
  type esr_observation_data
    character*50 :: sampleID_array
    double precision :: xlonobs,xlatobs,sample_dose_rate,d0,logs,trap_depth,sigmaet,GOK_a,GOK_b,imax
    double precision :: observed_sample_elevation_tc,wobs1,wobs2,wobs3,wobs4
    real*4 :: tc_signal_nn,tc_signal_nn_uncertainty
    integer :: ieobs
  end type esr_observation_data

  ! Stores predicted thermochronometer data at sample locations (if provided - output from model)
  type sample_prediction_data
    real*4, allocatable :: agehe(:),ageheZ(:),ageft(:),ageftZ(:),agearK(:),agearB(:),agearM(:),agearH(:)
    double precision, allocatable :: observed_fissiontrack_dist(:,:)
    double precision, allocatable :: predicted_mean_fissiontrack_length(:),predicted_std_fissiontrack_dist(:)
  end type sample_prediction_data

  ! Stores predicted TT paths at sample locations (if provided - output from model)
  ! This is to compare with provided thermal histories
  type tt_prediction_data
    real*4, allocatable :: predicted_ttpath_temperature(:)
  end type tt_prediction_data

  ! Stores predicted (TL) thermochronometer data at sample locations (if provided - output from model)
  type tl_prediction_data
    real*4, allocatable :: nnf(:)
  end type tl_prediction_data

  ! Stores predicted (He-4/3) thermochronometer data at sample locations (if provided - output from model)
  type he43_prediction_data
    integer :: He43_inv_flag=0
    real*4 :: age43Hep=0.
    double precision, allocatable :: agereleasedp(:),releasedp(:),He43_Ejec(:),released(:)
  end type he43_prediction_data

  ! Stores predicted (OSL) thermochronometer data at sample locations (if provided - output from model)
  type osl_prediction_data
    real*4, allocatable :: ageOSLf(:),nnf(:)
  end type osl_prediction_data

  ! Stores predicted (ESR) thermochronometer data at sample locations (if provided - output from model)
  type esr_prediction_data
    real*4, allocatable :: ageESRf(:),nnf(:)
  end type esr_prediction_data

  ! Stores predicted thermochronometer data at sample locations (if provided - output from model)
  ! as well as the properties of each thermochronometer
  type postprocessing_state_data
    logical :: complete = .false., ready = .false., ages_calculated = .false.
    type(parameters) :: p
    integer :: agecomput,RDmodel,RDmodelz,Alpha_Ejec_Flag
    real*4 :: start_time
    double precision :: D0_spec,Ea_spec,D0z,Eaz,durationHeating(20),temp_heat(20)
    double precision, allocatable :: data_ADAM_array(:,:)
    integer :: nb_observation,nb_observation_thermochronometers,nb_observation_tt_paths
    integer :: nb_observation_he43,nb_observation_tl,nb_observation_osl,nb_observation_esr
    integer :: ageflag(9),jrec,nz,npe,ftlflag
    integer, allocatable :: iconsurf(:,:)
    double precision :: tprevious
    double precision :: crust_thickness,xlonmin,xlonmax,xlatmin,xlatmax,xmin,xmax,ymin,ymax
    logical :: saveTt
    type(sample_observation_data), allocatable :: sample_observations(:)
    type(tt_observation_data), allocatable :: tt_observations(:)
    type(he43_observation_data), allocatable :: he43_observations(:)
    type(tl_observation_data), allocatable :: tl_observations(:)
    type(osl_observation_data), allocatable :: osl_observations(:)
    type(esr_observation_data), allocatable :: esr_observations(:)
    type(sample_prediction_data) :: sample_predictions
    type(tt_prediction_data), allocatable :: tt_predictions(:)
    type(he43_prediction_data), allocatable :: he43_predictions(:)
    type(tl_prediction_data) :: tl_predictions
    type(osl_prediction_data) :: osl_predictions
    type(esr_prediction_data) :: esr_predictions
  end type postprocessing_state_data

contains

  ! Reads thermochronometer observations into typed records.
  subroutine read_sample_observations(unit,nb_observation_thermochronometers,sample_observations)
    integer, intent(in) :: unit,nb_observation_thermochronometers
    type(sample_observation_data), allocatable, intent(out) :: sample_observations(:)
    integer :: iobs

    allocate (sample_observations(nb_observation_thermochronometers))
    do iobs=1,nb_observation_thermochronometers
      associate (obs => sample_observations(iobs))
        read (unit,*) obs%sampleID,obs%xlonobs,obs%xlatobs,obs%ageheobs,obs%dageheobs,obs%ageftobs,obs%dageftobs, &
          obs%ageheZobs,obs%dageheZobs,obs%ageftZobs,obs%dageftZobs,obs%agearKobs,obs%dagearKobs, &
          obs%agearBobs,obs%dagearBobs,obs%agearMobs,obs%dagearMobs,obs%agearHobs,obs%dagearHobs, &
          obs%tlobs,obs%observed_sample_elevation,obs%observed_mean_fissiontrack_length, &
          obs%observed_std_fissiontrack_dist,obs%grainsize,obs%ieobs,obs%wobs1,obs%wobs2,obs%wobs3,obs%wobs4, &
          obs%ASize,obs%AUppm,obs%AThppm,obs%kinFTL_AFT,obs%kinFTL_AHe,obs%ZUppm,obs%ZThppm,obs%ZSize
      end associate
    enddo
  end subroutine read_sample_observations

  ! Reads observed time-temperature paths and their uncertainties.
  subroutine read_tt_observations(unit,nb_observation_tt_paths,tt_observations)
    integer, intent(in) :: unit,nb_observation_tt_paths
    type(tt_observation_data), allocatable, intent(out) :: tt_observations(:)
    integer :: iobs,j
    real*4 :: ttpath_time(1024),ttpath_temperature(1024),errortemphist(1024)

    allocate (tt_observations(nb_observation_tt_paths))
    do iobs=1,nb_observation_tt_paths
      associate (obs => tt_observations(iobs))
        read (unit,*) obs%xlonobs,obs%xlatobs,obs%nb_tt_paths, &
          (ttpath_time(j),ttpath_temperature(j),errortemphist(j),j=1,obs%nb_tt_paths), &
          obs%observed_sample_elevation,obs%ieobs,obs%wobs1,obs%wobs2,obs%wobs3,obs%wobs4
        obs%ttpath_time=ttpath_time(1:obs%nb_tt_paths)
        obs%ttpath_temperature=ttpath_temperature(1:obs%nb_tt_paths)
        obs%errortemphist=errortemphist(1:obs%nb_tt_paths)
      end associate
    enddo
  end subroutine read_tt_observations

  ! Reads 4He/3He heating steps, releases and sample metadata.
  subroutine read_he43_observations(unit,nb_observation_he43,he43_observations)
    integer, intent(in) :: unit,nb_observation_he43
    type(he43_observation_data), allocatable, intent(out) :: he43_observations(:)
    integer :: iobs,j
    double precision :: theating(1024),duration(1024),released(1024),dreleased(1024),agereleased(1024),dagereleased(1024)

    allocate (he43_observations(nb_observation_he43))
    do iobs=1,nb_observation_he43
      associate (obs => he43_observations(iobs))
        read (unit,*) obs%sampleID_array,obs%xlonobs,obs%xlatobs,obs%size43He_array,obs%age43He,obs%dage43He, &
          obs%nb_heatingsteps,obs%Uppm43_array,obs%Thppm43_array,obs%rmr043_array, &
          (theating(j),duration(j),released(j),dreleased(j),agereleased(j),dagereleased(j),j=1,obs%nb_heatingsteps), &
          obs%observed_sample_elevation,obs%ieobs,obs%wobs1,obs%wobs2,obs%wobs3,obs%wobs4
        obs%theating=theating(1:obs%nb_heatingsteps)
        obs%duration=duration(1:obs%nb_heatingsteps)
        obs%released=released(1:obs%nb_heatingsteps)
        obs%dreleased=dreleased(1:obs%nb_heatingsteps)
        obs%agereleased=agereleased(1:obs%nb_heatingsteps)
        obs%dagereleased=dagereleased(1:obs%nb_heatingsteps)
      end associate
    enddo
  end subroutine read_he43_observations

  ! Reads thermoluminescence observation parameters and measurements.
  subroutine read_tl_observations(unit,nb_observation_tl,tl_observations)
    integer, intent(in) :: unit,nb_observation_tl
    type(tl_observation_data), allocatable, intent(out) :: tl_observations(:)
    integer :: iobs

    allocate (tl_observations(nb_observation_tl))
    do iobs=1,nb_observation_tl
      associate (obs => tl_observations(iobs))
        read (unit,*) obs%sampleID_array,obs%xlonobs,obs%xlatobs,obs%sample_dose_rate,obs%d0,obs%grain_radius, &
          obs%trap_depth,obs%logs,obs%b,obs%logrho,obs%tc_signal_nn,obs%tc_signal_nn_uncertainty, &
          obs%observed_sample_elevation_tc,obs%ieobs,obs%wobs1,obs%wobs2,obs%wobs3,obs%wobs4
      end associate
    enddo
  end subroutine read_tl_observations

  ! Reads optically stimulated luminescence observation data.
  subroutine read_osl_observations(unit,nb_observation_osl,osl_observations)
    integer, intent(in) :: unit,nb_observation_osl
    type(osl_observation_data), allocatable, intent(out) :: osl_observations(:)
    integer :: iobs

    allocate (osl_observations(nb_observation_osl))
    do iobs=1,nb_observation_osl
      associate (obs => osl_observations(iobs))
        read (unit,*) obs%sampleID_array,obs%xlonobs,obs%xlatobs,obs%sample_dose_rate,obs%d0,obs%trap_depth, &
          obs%logs,obs%logrho,obs%eu,obs%tc_signal_nn,obs%tc_signal_nn_uncertainty,obs%a_coef,obs%imax, &
          obs%observed_sample_elevation_tc,obs%ieobs,obs%wobs1,obs%wobs2,obs%wobs3,obs%wobs4
      end associate
    enddo
  end subroutine read_osl_observations

  ! Reads ESR observation parameters and measurements.
  subroutine read_esr_observations(unit,nb_observation_esr,esr_observations)
    integer, intent(in) :: unit,nb_observation_esr
    type(esr_observation_data), allocatable, intent(out) :: esr_observations(:)
    integer :: iobs

    allocate (esr_observations(nb_observation_esr))
    do iobs=1,nb_observation_esr
      associate (obs => esr_observations(iobs))
        read (unit,*) obs%sampleID_array,obs%xlonobs,obs%xlatobs,obs%sample_dose_rate,obs%d0,obs%logs, &
          obs%trap_depth,obs%sigmaet,obs%tc_signal_nn,obs%tc_signal_nn_uncertainty,obs%GOK_a,obs%GOK_b,obs%imax, &
          obs%observed_sample_elevation_tc,obs%ieobs,obs%wobs1,obs%wobs2,obs%wobs3,obs%wobs4
      end associate
    enddo
  end subroutine read_esr_observations
end module postprocessing_state_module
