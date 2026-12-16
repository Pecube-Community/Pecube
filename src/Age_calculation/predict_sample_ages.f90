! Predicts thermochronometer ages for targeted sample location from buffered observation histories.
module sample_age_module
  use Pecube, only: parameters
  use thermal_history_module, only: thermal_history_data
  use age_calculation_module, only: calculate_ages_impl
  use postprocessing_state_module, only: sample_observation_data,sample_prediction_data
  implicit none

contains

  ! Calculates sample ages and fission-track statistics in observation order.
  subroutine predict_sample_ages(p,jrec,nz,nb_observation_thermochronometers,iproc,nb_inverted_parameters, &
                                 tprevious,saveTt,run,ageflag,thermal_histories,sample_observations,sample_predictions, &
                                 kinFTLID,D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,data_ADAM_array, &
                                 D0z,Eaz,RDmodelz,durationHeating,temp_heat)
    type(parameters), intent(in) :: p
    integer, intent(in) :: jrec,nz,nb_observation_thermochronometers,iproc,nb_inverted_parameters,ageflag(9)
    double precision, intent(in) :: tprevious
    logical, intent(in) :: saveTt
    character*5, intent(in) :: run
    type(thermal_history_data), intent(in) :: thermal_histories
    type(sample_observation_data), intent(in) :: sample_observations(:)
    type(sample_prediction_data), intent(out) :: sample_predictions
    integer, intent(inout) :: kinFTLID,RDmodel,Alpha_Ejec_Flag,RDmodelz
    double precision, intent(inout) :: D0_spec,Ea_spec,D0z,Eaz
    double precision, intent(inout) :: data_ADAM_array(3,1000000),durationHeating(20),temp_heat(20)
    integer :: iobs,ftlflag,Init_FTL_Model
    real*4, allocatable :: grainsize(:),ASize(:),AUppm(:),AThppm(:),ZUppm(:),ZThppm(:),ZSize(:),EdgeAge(:)
    double precision, allocatable :: kinFTL_AFT(:),kinFTL_AHe(:)
    character*50, allocatable :: sampleID_array(:)
    double precision :: rhoST,Init_FTL_value,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah

    if (.not.thermal_histories%complete) error stop 'Sample age thermal histories are incomplete'
    if (.not.allocated(thermal_histories%time).or..not.allocated(thermal_histories%sample_temperature)) &
      error stop 'Sample age thermal histories are missing'

    allocate (grainsize(nb_observation_thermochronometers),ASize(nb_observation_thermochronometers), &
      AUppm(nb_observation_thermochronometers),AThppm(nb_observation_thermochronometers), &
      ZUppm(nb_observation_thermochronometers),ZThppm(nb_observation_thermochronometers), &
      ZSize(nb_observation_thermochronometers),EdgeAge(nb_observation_thermochronometers), &
      kinFTL_AFT(nb_observation_thermochronometers),kinFTL_AHe(nb_observation_thermochronometers), &
      sampleID_array(nb_observation_thermochronometers))
    allocate (sample_predictions%agehe(nb_observation_thermochronometers), &
      sample_predictions%ageheZ(nb_observation_thermochronometers),sample_predictions%ageft(nb_observation_thermochronometers), &
      sample_predictions%ageftZ(nb_observation_thermochronometers),sample_predictions%agearK(nb_observation_thermochronometers), &
      sample_predictions%agearB(nb_observation_thermochronometers),sample_predictions%agearM(nb_observation_thermochronometers), &
      sample_predictions%agearH(nb_observation_thermochronometers), &
      sample_predictions%observed_fissiontrack_dist(20,nb_observation_thermochronometers), &
      sample_predictions%predicted_mean_fissiontrack_length(nb_observation_thermochronometers), &
      sample_predictions%predicted_std_fissiontrack_dist(nb_observation_thermochronometers))
    sample_predictions%predicted_mean_fissiontrack_length=-9999
    sample_predictions%predicted_std_fissiontrack_dist=-9999

    do iobs=1,nb_observation_thermochronometers
      sampleID_array(iobs) = sample_observations(iobs)%sampleID
      grainsize(iobs) = sample_observations(iobs)%grainsize
      ASize(iobs) = sample_observations(iobs)%ASize
      AUppm(iobs) = sample_observations(iobs)%AUppm
      AThppm(iobs) = sample_observations(iobs)%AThppm
      kinFTL_AFT(iobs) = sample_observations(iobs)%kinFTL_AFT
      kinFTL_AHe(iobs) = sample_observations(iobs)%kinFTL_AHe
      ZUppm(iobs) = sample_observations(iobs)%ZUppm
      ZThppm(iobs) = sample_observations(iobs)%ZThppm
      ZSize(iobs) = sample_observations(iobs)%ZSize
    enddo

    rhoST = p%rhoST
    ftlflag = p%FT_code_flag
    kinFTLID = p%Kinetic_FTL_Parameter
    Init_FTL_Model = p%Init_FTL_Model
    Init_FTL_value = p%Init_FTL_value
    D0k = p%D0_KAr
    Eak = p%Ea_KAr
    D0b = p%D0_BAr
    Eab = p%Ea_BAr
    D0m = p%D0_MAr
    Eam = p%Ea_MAr
    D0h = p%D0_HAr
    Eah = p%Ea_HAr

    if (saveTt.and.nb_inverted_parameters.eq.0) open (82,file=run//'/output/TimeTemperaturePaths.csv',status='unknown')

    associate (agehe => sample_predictions%agehe, ageheZ => sample_predictions%ageheZ, &
               ageft => sample_predictions%ageft, ageftZ => sample_predictions%ageftZ, &
               agearK => sample_predictions%agearK, agearB => sample_predictions%agearB, &
               agearM => sample_predictions%agearM, agearH => sample_predictions%agearH, &
               observed_fissiontrack_dist => sample_predictions%observed_fissiontrack_dist, &
               predicted_mean_fissiontrack_length => sample_predictions%predicted_mean_fissiontrack_length, &
               predicted_std_fissiontrack_dist => sample_predictions%predicted_std_fissiontrack_dist)
    call calculate_ages_impl (jrec,nb_observation_thermochronometers,nz,400,agehe,ageheZ,ageft,ageftZ, &
              agearK,agearB,agearM,agearH,observed_fissiontrack_dist,predicted_mean_fissiontrack_length, &
              predicted_std_fissiontrack_dist,tprevious,ftlflag,ageflag,iproc,nb_inverted_parameters,saveTt,grainsize, &
              ASize,AUppm,AThppm,kinFTL_AFT,kinFTL_AHe,Init_FTL_Model,Init_FTL_value,kinFTLID,rhoST, &
              D0_spec,Ea_spec,RDmodel,Alpha_Ejec_Flag,data_ADAM_array, &
              D0z,Eaz,RDmodelz,ZUppm,ZThppm,ZSize,sampleID_array,EdgeAge,durationHeating, &
              temp_heat,0,D0k,Eak,D0b,Eab,D0m,Eam,D0h,Eah, &
              thermal_histories%time,thermal_histories%sample_temperature)
    end associate
    if (saveTt) close (82)
  end subroutine predict_sample_ages
end module sample_age_module
