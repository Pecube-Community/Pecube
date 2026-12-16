! Provides OSL age and normalized-signal predictions from a thermal path.
module osl_age_module
  implicit none

contains

  ! Runs the selected OSL model and returns its final age and signal.
  subroutine predict_osl_ages(OSL_Model,jrec,nb_observation,iobs,timeOSL,temperatureOSL,ageOSL_array, &
                              sample_dose_rate,d0,trap_depth,logs,logrho,eu,nnf_array,imax,a_coef,ageOSLf,nnf)
    integer, intent(in) :: OSL_Model,jrec,nb_observation,iobs
    double precision, intent(inout) :: timeOSL(jrec),temperatureOSL(jrec)
    double precision, intent(inout) :: ageOSL_array(jrec,nb_observation),nnf_array(jrec,nb_observation)
    double precision, intent(inout) :: sample_dose_rate,d0,trap_depth,logs,logrho,eu,imax,a_coef
    real*4, intent(out) :: ageOSLf,nnf
    integer, parameter :: sp = selected_real_kind(6)

    if (OSL_Model.eq.0) then
      call SSE_BTS_FAD_model(timeOSL,temperatureOSL,jrec,ageOSL_array, &
                             sample_dose_rate,d0,trap_depth,logs,logrho,eu,nnf_array,imax,nb_observation,iobs)
    elseif (OSL_Model.eq.1) then
      call GOK_Gauss_FAD_model(timeOSL,temperatureOSL,jrec,ageOSL_array, &
                               sample_dose_rate,d0,logs,trap_depth,eu,logrho,a_coef,imax,nnf_array,nb_observation,iobs)
    elseif (OSL_Model.eq.2) then ! eu is gok_b
      call GOK_FAD_model(timeOSL,temperatureOSL,jrec,sample_dose_rate,d0,a_coef,trap_depth,logs,eu,logrho,imax, &
                         nnf_array,ageOSL_array,nb_observation,iobs)
    elseif (OSL_Model.eq.3) then
      call SSE_Gauss_FAD_model(timeOSL,temperatureOSL,jrec,ageOSL_array, &
                               sample_dose_rate,d0,logs,trap_depth,eu,logrho,imax,nnf_array,nb_observation,iobs)
    endif
    ageOSLf = real(ageOSL_array(jrec,iobs),kind=sp)
    nnf = real(nnf_array(jrec,iobs),kind=sp)
  end subroutine predict_osl_ages
end module osl_age_module
