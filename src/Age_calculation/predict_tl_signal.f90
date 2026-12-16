! Provides normalized thermoluminescence predictions for sample histories.
module tl_signal_module
  implicit none

contains

  ! Runs the selected TL model and returns its final normalized signal.
  subroutine predict_tl_signal(TL_Model,jrec,nb_observation,iobs,timeTSL,temperatureTSL, &
                               sample_dose_rate,d0,grain_radius,trap_depth,logs,b,logrho,nnf_array,nnf)
    integer, intent(in) :: TL_Model,jrec,nb_observation,iobs
    double precision, intent(inout) :: timeTSL(jrec),temperatureTSL(jrec)
    double precision, intent(inout) :: sample_dose_rate,d0,grain_radius,trap_depth,logs,b,logrho
    double precision, intent(inout) :: nnf_array(jrec,nb_observation)
    real*4, intent(out) :: nnf
    integer, parameter :: sp = selected_real_kind(6)

    if (TL_Model.eq.0) then
      ! Preserve the existing reuse of b and nnf_array for both model arguments.
      call GOK_FAD_model(timeTSL,temperatureTSL,jrec,sample_dose_rate,d0,grain_radius,trap_depth,logs,b, &
                         logrho,b,nnf_array,nnf_array,nb_observation,iobs)
    endif
    nnf = real(nnf_array(jrec,iobs),kind=sp)
  end subroutine predict_tl_signal
end module tl_signal_module
