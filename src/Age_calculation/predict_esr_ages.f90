! Provides ESR age and normalized-signal predictions from a thermal path.
module esr_age_module
  implicit none

contains

  ! Runs the selected ESR model and returns its final age and signal.
  subroutine predict_esr_ages(ESR_Model,jrec,nb_observation,iobs,timeESR,temperatureESR, &
                              sample_dose_rate,d0,logs,trap_depth,sigmaet,imax,GOK_a,GOK_b, &
                              nnf_array,ageESR_array,nnf,ageESRf)
    integer, intent(in) :: ESR_Model,jrec,nb_observation,iobs
    double precision, intent(inout) :: timeESR(jrec),temperatureESR(jrec)
    double precision, intent(inout) :: sample_dose_rate,d0,logs,trap_depth,sigmaet,imax,GOK_a,GOK_b
    double precision, intent(inout) :: nnf_array(jrec,nb_observation),ageESR_array(jrec,nb_observation)
    real*4, intent(out) :: nnf,ageESRf
    integer, parameter :: sp = selected_real_kind(6)

    if (ESR_Model.eq.0) then
      call SSE_Gauss_model(timeESR,temperatureESR,jrec,sample_dose_rate,d0,logs,trap_depth,sigmaet,imax, &
                           nnf_array,ageESR_array,nb_observation,iobs)
    elseif (ESR_Model.eq.1) then
      call GOK_model(timeESR,temperatureESR,jrec,sample_dose_rate,d0,GOK_a,trap_depth,logs,GOK_b,imax, &
                     nnf_array,ageESR_array,nb_observation,iobs)
    endif
    nnf = real(nnf_array(jrec,iobs),kind=sp)
    ageESRf = real(ageESR_array(jrec,iobs),kind=sp)
  end subroutine predict_esr_ages
end module esr_age_module
